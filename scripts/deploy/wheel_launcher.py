"""定位主机入口。进程锁不随日志目录、ROS 域或发布包变化。"""
import argparse
import errno
import hashlib
import os
import json
from pathlib import Path
import shlex
import signal
import socket
import subprocess
import sys
import time

import yaml


def vehicle():
    path = Path(os.environ.get('SANY_VEHICLE_CONFIG', '/opt/conf/vehicle_config.yaml'))
    cfg = yaml.safe_load(path.read_bytes())
    if not isinstance(cfg, dict) or not isinstance(cfg.get('VIN'), str) or not cfg['VIN'].strip():
        raise ValueError('车辆配置缺少 VIN')
    domain = str(os.environ.get('ROS_DOMAIN_ID') or cfg.get('ROS_DOMAIN_ID', ''))
    if not domain.isascii() or not domain.isdecimal() or not 0 <= int(domain) <= 232:
        raise ValueError('请明确指定本车的 ROS_DOMAIN_ID')
    os.environ['ROS_DOMAIN_ID'] = str(int(domain))
    return cfg


def running(proc=Path('/proc')):
    """只匹配本机真实主程序，排除重定位 worker 和诊断进程。"""
    for entry in proc.glob('[0-9]*'):
        exe = entry / 'exe'
        try:
            if Path(os.readlink(exe).removesuffix(' (deleted)')).name != 'run_loc_online':
                continue
            args = (exe.parent / 'cmdline').read_bytes().split(b'\0')[1:]
            if any(b'worker' in arg.split(b'=')[0] for arg in args):
                continue
            return exe.parent.name
        except (FileNotFoundError, PermissionError, ProcessLookupError, NotADirectoryError):
            continue
    return None


def app_lock():
    # Linux 抽象套接字由内核自动释放，跨进程 exec 保留。
    sock = socket.socket(socket.AF_UNIX)
    try:
        sock.bind('\0wheel_loader.localization')
    except OSError as exc:
        sock.close()
        if exc.errno == errno.EADDRINUSE:
            return None
        raise
    sock.set_inheritable(True)
    return sock


def run_loc(args):
    lock = app_lock()
    pid = running()
    if lock is None or pid:
        print('定位已运行或正在启动，保留已有进程并跳过。', pid or '', flush=True)
        return 0
    vehicle()
    share = Path(os.environ['LIGHTNING_LM_REPO_DIR'])
    scripts = share / 'scripts'
    mode = os.environ['LOCALIZATION_MODE']
    if mode == 'ins_only':
        site = Path(os.environ.get('SANY_INS_SITE_CONFIG', ''))
        if not (site.is_absolute() and site.is_file()):
            raise ValueError('纯惯导定位需要指定有效的 SANY_INS_SITE_CONFIG')
        args = [str(site), *args]
    else:
        check_map()
        if not Path(os.environ['SANY_VEHICLE_CALIBRATION']).is_file():
            raise ValueError('缺少本车标定文件')
    script = scripts / ('run_sany_lidar_loc.sh' if mode == 'lidar' else 'run_sany_ins_only.sh')
    # 两种内层入口均先加载 ROS 基础环境，再加载本组件 local_setup。
    os.environ['SANY_ROS_BASE'] = os.environ.get('LIGHTNING_LM_ROS_SETUP', '/opt/ros/humble/setup.bash')
    os.environ['LIGHTNING_LM_ROS_SETUP'] = str(share / 'deploy/env.bash')
    subprocess.run([sys.executable, str(scripts / 'rotate_runs.py'), '--before-launch'], check=True)
    os.execv(script, [str(script), *args])


def check_map():
    root = Path(os.environ.get('SANY_WS', '/home/nvidia/Sany')) / 'maps'
    path = Path(os.environ.get('SANY_MAP_PATH', ''))
    if not path.is_absolute() or not path.is_dir() or not path.resolve().is_relative_to(root.resolve()):
        raise ValueError('SANY_MAP_PATH 必须指定本车 maps 下的地图绝对路径')
    if not (path / 'map_manifest.yaml').is_file():
        raise ValueError('所选地图缺少 map_manifest.yaml')


def remote(cfg):
    # 连接固定主从链路，验证远端身份。SSH 仅传递必要且已校验的变量。
    vin_hash = hashlib.sha256(cfg['VIN'].strip().encode()).hexdigest()
    check = ("import hashlib,socket,yaml,sys;"
             "v=yaml.safe_load(open('/opt/conf/vehicle_config.yaml'));"
             "sys.exit(0 if socket.gethostname()=='ubuntuS' and "
             "hashlib.sha256(v['VIN'].strip().encode()).hexdigest()==sys.argv[1] else 1)")
    command = shlex.join(['/usr/bin/python3', '-B', '-c', check, vin_hash]) + ' && exec ' + shlex.join([
        'env', 'ROS_DOMAIN_ID=' + os.environ['ROS_DOMAIN_ID'], 'SANY_LIDAR_LAYOUT=MASTER AND SLAVE',
        '/home/nvidia/wheel_loader/drivers/cgi430/install/bin/run_all.sh', '--ssh'])
    return ['ssh', '-T', '-oBatchMode=yes', '-oStrictHostKeyChecking=yes', '-oConnectTimeout=6',
            '-oServerAliveInterval=5', '-oServerAliveCountMax=3', 'nvidia@192.168.44.101', command]


def supervise(commands):
    stopping = False

    def stop(*_):
        nonlocal stopping
        stopping = True

    children = []
    for sig in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, stop)
    try:
        for name, argv in commands:
            if stopping:
                break
            print('启动', name, flush=True)
            child = subprocess.Popen(argv, start_new_session=True,
                                     stdin=subprocess.PIPE if name == '从机' else subprocess.DEVNULL)
            children.append((name, child))
        while children and not stopping:
            for item in list(children):
                name, child = item
                rc = child.poll()
                if rc is None:
                    continue
                if rc:
                    print(f'{name}退出，状态码 {rc}', file=sys.stderr)
                    return rc if rc > 0 else 128 - rc
                # 重复启动时子入口返回成功，其他前台进程保持托管。
                children.remove(item)
            time.sleep(.1)
        return 0
    finally:
        for _, child in reversed(children):
            if child.stdin:
                child.stdin.close()  # 远端入口监听 EOF，只停止其自行启动的节点
            elif child.poll() is None:
                child.terminate()
            try:
                child.wait(timeout=45)
            except subprocess.TimeoutExpired:
                print(f'等待子进程 {child.pid} 退出超时，请检查状态。', file=sys.stderr)


def rear_on_master():
    # 1 号车的三路定位配置可能临时声明主从布线。物理后雷达仍在主机，不访问从机。
    try:
        data = subprocess.check_output(['ip', '-j', '-4', 'addr', 'show', 'dev', 'eth11'],
                                       stderr=subprocess.DEVNULL, timeout=3)
    except (subprocess.CalledProcessError, FileNotFoundError):
        return False
    return any(a.get('local') == '192.168.4.100' for link in json.loads(data)
               for a in link.get('addr_info', []))


def run_all(args):
    parser = argparse.ArgumentParser(description='主机联合启动，默认仅本机')
    parser.add_argument('--vehicle', action='store_true', help='主从分布时同时调用从机入口')
    opts = parser.parse_args(args)
    cfg = vehicle()
    root = Path(os.environ.get('SANY_WHEEL_ROOT', '/home/nvidia/wheel_loader'))
    layout = os.environ.get('SANY_LIDAR_LAYOUT') or cfg.get('LIDAR')
    if layout not in ('MASTER', 'MASTER AND SLAVE'):
        raise ValueError('雷达接入拓扑无效')
    if rear_on_master():
        layout = os.environ['SANY_LIDAR_LAYOUT'] = 'MASTER'
    mode = os.environ.get('LOCALIZATION_MODE', 'lidar')
    if mode not in ('lidar', 'ins_only'):
        raise ValueError('定位模式无效')
    if mode == 'lidar' and not running():
        check_map()
        if os.environ.get('SANY_LOC_LIDAR_COUNT', '3') not in ('3', '4'):
            raise ValueError('定位输入须为 3 或 4 路')
        if not Path(os.environ.get('SANY_VEHICLE_CALIBRATION', '/opt/conf/vehicle_calibration.yaml')).is_file():
            raise ValueError('缺少本车标定文件')
    if mode == 'ins_only' and layout == 'MASTER' and opts.vehicle:
        raise ValueError('本车没有组合导航')
    commands = []
    if opts.vehicle and layout == 'MASTER AND SLAVE':
        commands.append(('从机', remote(cfg)))
    if mode == 'lidar':
        commands.append(('雷达', [str(root / 'drivers/Livox/install/bin/run_lidar.sh')]))
    # 定位入口在创建算法进程前等待并校验实际点云与 IMU 数据。
    commands.append(('定位', [str(root / 'runnable/localization/install/bin/run_loc.sh')]))
    return supervise(commands)


if __name__ == '__main__':
    try:
        sys.exit((run_loc if sys.argv[1] == 'loc' else run_all)(sys.argv[2:]))
    except (OSError, ValueError, yaml.YAMLError, subprocess.CalledProcessError) as exc:
        sys.exit('启动失败：' + str(exc))
