"""显式传 50，目标路径由采集日期和会话名称确定。"""

from datetime import datetime
import inspect
from pathlib import Path
import re
import shlex
import subprocess

import manifest


HOST = "ad@192.168.10.50"
ROOT = "/home/ad/gj_ws/rosbag"
SSH = ["ssh", "-o", "BatchMode=yes", "-o", "StrictHostKeyChecking=yes", "-o", "ForwardAgent=no"]
SECRET = re.compile(
    rb"-----BEGIN [^-\n]*PRIVATE KEY-----|(?:password|passwd|secret|token|authorization|"
    rb"api[_-]?key|access[_-]?key|private[_-]?key|credential)[\"']?\s*[:=]|"
    rb"://[^/\s:@]+:[^/\s@]+@|(?:ssh-rsa|ssh-ed25519)\s+[a-z0-9+/]{24,}", re.I)


def _remote_stage(request):
    """在目标端用系统 Python 执行。只接收文件名、大小、摘要和已检查的清单。"""
    import fcntl
    import hashlib
    import os
    from pathlib import Path
    import subprocess

    folder = Path(request["folder"])
    if folder.resolve() != folder:
        raise ValueError("目标日期目录经过符号链接")
    folder.mkdir(parents=True, exist_ok=True)
    # 与 rsync 互斥，校验和改名期间不允许另一个传输写入临时目录。
    lock = os.open(folder, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        final = folder / request["name"]
        if os.path.lexists(final):
            raise FileExistsError(f"已有同名录包，拒绝覆盖 {final}")
        temp = folder / (".incoming_" + final.name)
        if temp.is_symlink() or temp.resolve() != temp:
            raise ValueError("目标临时路径经过符号链接")
        if temp.is_mount():
            raise ValueError("临时目录是独立挂载点，无法在目标分区内原子改名")
        sums = temp / "SHA256SUMS"
        sizes = request["sizes"]
        seen = {}
        dirs = {p for name in sizes for p in (temp / name).parents if temp in p.parents}
        if temp.exists():
            for path in temp.rglob("*"):
                if path.is_symlink():
                    raise ValueError(f"临时目录存在符号链接 {path}")
                if path in dirs and path.is_dir():
                    continue
                key = path.relative_to(temp).as_posix()
                if key not in sizes or not path.is_file() or path.stat().st_nlink != 1:
                    raise ValueError(f"临时目录存在未授权文件 {key}")
                seen[key] = path.stat().st_size
            if (seen.get("SHA256SUMS") != sizes["SHA256SUMS"] or
                    hashlib.sha256(sums.read_bytes()).hexdigest() != request["seal"]):
                raise ValueError("同名临时目录与源清单不符，拒绝续传")
        if request["phase"] == "prepare":
            if "zstd" not in subprocess.check_output(["rsync", "--version"], text=True):
                raise ValueError("目标端 rsync 不支持 zstd")
            fs = os.statvfs(folder)
            # 续传时 rsync 先写新文件，再替换临时目录中的已有片段。
            needed = sum(max(0, size - seen.get(key, 0)) for key, size in sizes.items())
            needed += max(seen.values(), default=0)
            if fs.f_bavail * fs.f_frsize < needed or (
                    fs.f_files and fs.f_favail < len(sizes) - len(seen) + len(dirs) + 2):
                raise ValueError("目标分区空间或可用 inode 不足")
            if not temp.exists():
                temp.mkdir(mode=0o700)
                sums.write_bytes(request["sums"].encode("ascii"))
            return
        if seen != sizes:
            raise ValueError("目标文件数、名称或大小与源文件不符")
        subprocess.run(["sha256sum", "--strict", "-c", "SHA256SUMS"], cwd=temp, check=True)
        subprocess.run(["sha256sum", "--strict", "-c", "-"], cwd=temp, check=True,
                       input=request["reports"], text=True)
        subprocess.run(["mv", "-nT", "--", temp, final], check=True)
        if temp.exists():
            raise FileExistsError(f"正式目录已存在，保留临时目录 {temp}")
    finally:
        os.close(lock)


def _remote(request):
    # 将函数源码经标准输入发送，不把文件名或元数据拼进 shell 命令。
    program = inspect.getsource(_remote_stage) + f"\n_remote_stage({request!r})\n"
    subprocess.run([*SSH, HOST, "python3 -I -"], input=program, text=True, check=True,
                   stdout=subprocess.DEVNULL)


def transfer(session, dry_run):
    session = Path(session).absolute()
    match = re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*_(\d{8}_\d{6})", session.name, re.ASCII)
    if not match:
        raise ValueError("请使用原始会话名 <用途>_YYYYMMDD_HHMMSS")
    try:
        day = datetime.strptime(match[1], "%Y%m%d_%H%M%S").date().isoformat()
    except ValueError as exc:
        raise ValueError("会话名内的采集日期或时间无效") from exc
    folder = f"{ROOT}/{day}"
    temp = f"{HOST}:{folder}/.incoming_{session.name}/"
    report = manifest.read_object(session, "quality.json")
    if report.get("mode") not in ("quick", "full") or report.get("passed") is not True:
        raise ValueError("质检未通过，停止传输")
    info, _ = manifest.bag_files(session)
    hashes = manifest.verified(session, info)
    sizes = {}
    for key in hashes:
        path = manifest.regular(session, key)
        if path.stat().st_nlink != 1:
            raise ValueError(f"拒绝传输硬链接 {key}")
        sizes[key] = path.stat().st_size
        if not key.endswith(".mcap"):
            with path.open("rb") as stream:
                if any(SECRET.search(line) for line in stream):
                    raise ValueError(f"检测到疑似凭据，拒绝传输 {key}")
    # 目标端先保存封存清单供续传时比对。rsync 仅接收逐个核准的相对路径。
    files = [name for name in hashes if name != "SHA256SUMS"]
    command = ["rsync", "-avz", "--zc=zstd", "--zl=1", "--partial", "--checksum",
               "--no-links", "--no-devices", "--no-specials", "--from0", "--files-from=-",
               "-e", shlex.join(SSH), f"--rsync-path=flock -n {folder} rsync",
               "--", str(session) + "/", temp]
    result = {"dry_run": dry_run, "target": f"{HOST}:{folder}/{session.name}/",
              "rsync": command, "files": files, "bytes": sum(sizes.values()), "verified": False}
    if dry_run:
        return result
    request = dict(name=session.name, folder=folder, sizes=sizes, seal=hashes["SHA256SUMS"],
                   sums=(session / "SHA256SUMS").read_text(encoding="ascii"),
                   reports="".join(f"{hashes[name]}  {name}\n" for name in manifest.REPORTS))
    try:
        if "zstd" not in subprocess.check_output(["rsync", "--version"], text=True):
            raise ValueError("源端 rsync 不支持 zstd")
        _remote(dict(request, phase="prepare"))
        subprocess.run(command, input="\0".join(files) + "\0", text=True, check=True,
                       stdout=subprocess.DEVNULL)
        _remote(dict(request, phase="verify"))
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(f"传输或校验失败，保留源包，请检查 {temp}，退出码 {exc.returncode}") from exc
    result["verified"] = True
    return result
