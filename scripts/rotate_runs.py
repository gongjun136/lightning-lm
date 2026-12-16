#!/usr/bin/env python3
"""只轮转 runs/loc 下完整的历史单次运行目录，绝不碰运行中或 .keep 目录。"""
import argparse
from contextlib import ExitStack
import fcntl
import os
from pathlib import Path
import shutil
import stat
import sys
import time

GIB = 1 << 30
LOCKS = ('.run.lock', 'results/incidents/.capture.lock',
         'match_failures/.capture.lock', 'overlap_observations/.capture.lock')


def active_runs(root):
    """兼容旧版无运行锁的进程及仍在写入的子进程。仅读取路径。"""
    prefix = str(root) + '/'
    active = set()

    def remember(path):
        if path.startswith(prefix):
            active.add(path[len(prefix):].split('/', 1)[0])

    for proc in Path('/proc').glob('[0-9]*'):
        localization = False
        try:
            if int(proc.name) == os.getpid():
                continue
            local_user = proc.stat().st_uid == os.getuid()
            localization = (proc / 'comm').read_bytes().strip() in (b'run_loc_online', b'loc_executor', b'ros2')
            if local_user and not localization:
                try:
                    exe = os.readlink(proc / 'exe').removesuffix(' (deleted)')
                    localization = os.path.basename(exe) == 'run_loc_online'
                except (FileNotFoundError, PermissionError):
                    pass
            if localization:
                for arg in (proc / 'cmdline').read_bytes().split(b'\0'):
                    remember(os.fsdecode(arg).split('=', 1)[-1])
            if not local_user:
                continue
            for link in [proc / 'cwd', *(proc / 'fd').iterdir()]:
                try:
                    remember(os.readlink(link))
                except FileNotFoundError:
                    continue
        except (FileNotFoundError, ProcessLookupError):
            continue
        except PermissionError:
            if localization:
                return None
    return active


def measure(path):
    size = 0
    protected = False
    pending = [path]
    while pending:
        directory = pending.pop()
        try:
            for entry in directory.iterdir():
                info = entry.lstat()
                if entry.name == '.keep':
                    protected = True
                if stat.S_ISDIR(info.st_mode):
                    if entry.is_mount():
                        protected = True
                    else:
                        pending.append(entry)
                elif stat.S_ISREG(info.st_mode):
                    size += info.st_size
        except FileNotFoundError:
            protected = True
    return size, protected


def remove_if_idle(path, identity, dry_run):
    with ExitStack() as stack:
        for name in LOCKS:
            lock = path / name
            if not os.path.lexists(lock):
                continue
            if lock.resolve() != lock or not lock.is_file():
                return False
            handle = stack.enter_context(lock.open('rb'))
            try:
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                return False
        active = active_runs(path.parent)
        if (active is None or path.name in active or path.resolve() != path or
                not os.path.samestat(identity, path.lstat()) or os.path.lexists(path / '.keep')):
            return False
        if not dry_run:
            shutil.rmtree(path)
        print('拟清理' if dry_run else '已清理', path, file=sys.stderr)
        return True


def rotate(root, *, count, max_bytes, days, warning, emergency, dry_run=False, before=False):
    if root.resolve() != root:
        raise ValueError('运行路径含软链，停止清理')
    root.mkdir(parents=True, exist_ok=True)
    fd = os.open(root, os.O_DIRECTORY | os.O_NOFOLLOW)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        runs = []
        for path in root.glob('sany_lidar_*'):
            info = path.lstat()
            if not stat.S_ISDIR(info.st_mode) or info.st_uid != os.getuid() or path.is_mount():
                continue
            size, protected = measure(path)
            runs.append((info.st_mtime, path, info, size, protected))
        total = sum(item[3] for item in runs)
        remaining = len(runs)
        free = shutil.disk_usage(root).free
        if free < warning:
            level = '紧急告警' if free < emergency else '告警'
            print(f'{level}：定位磁盘仅剩 {free / GIB:.1f} GiB，优先清理旧运行。', file=sys.stderr)
        cutoff = time.time() - days * 86400
        newest = max(runs)[1] if runs else None
        for mtime, path, info, size, protected in sorted(runs):
            # 受保护的旧目录不能代替最近一次运行。水位触发时明确按路径保护最新目录。
            if free < warning and path == newest:
                continue
            if protected or not (remaining + int(before) > count or total > max_bytes or
                                 mtime < cutoff or free < warning):
                continue
            if remove_if_idle(path, info, dry_run):
                remaining -= 1
                total -= size
                free = free + size if dry_run else shutil.disk_usage(root).free
        if remaining + int(before) > count or total > max_bytes or free < warning:
            print('告警：轮转后仍有超限项，已保留受保护的运行。', file=sys.stderr)
    finally:
        os.close(fd)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--before-launch', action='store_true')
    parser.add_argument('--dry-run', action='store_true')
    parser.add_argument('--runs-root', help='指定定位运行目录，默认取 $LIGHTNING_LOC_ROOT/runs/loc')
    args = parser.parse_args()
    if args.runs_root:
        root = Path(args.runs_root)
    else:
        loc_root = os.environ.get('LIGHTNING_LOC_ROOT')
        if not loc_root:
            sys.exit('缺少 LIGHTNING_LOC_ROOT 或 --runs-root')
        root = Path(loc_root) / 'runs/loc'
    if not root.is_absolute() or root.parent.parent == Path('/'):
        sys.exit('定位运行目录无效')
    rotate(root, count=30, max_bytes=120 * GIB, days=14, warning=300 * GIB, emergency=100 * GIB,
           dry_run=args.dry_run, before=args.before_launch and os.getenv('LOCALIZATION_MODE', 'lidar') == 'lidar')


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError) as exc:
        sys.exit(f'运行目录轮转失败，已停止清理。{exc}')
