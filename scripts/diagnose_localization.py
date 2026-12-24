#!/usr/bin/env python3
"""Field diagnosis with optional cached figures; no ROS node or localization changes."""
from translation_diagnostics import (describe_translation, extract_translation_evidence,
                                     needs_translation_finding, translation_latch_attribution)

import argparse
from collections import Counter, deque
import csv
import datetime as dt
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import time

import compute_profile_report
import diagnostic_summary
from overlap_diagnostics import describe_overlap

from localization_log_events import any_event, has_event, BOUNDARY_EVENTS, CONTEXT_EVENTS

MIB = 1024 * 1024
PROC = Path('/proc')
ALIASES = dict(raw='raw_runstate', published='published_runstate',
               selected='selected_runstate', strict='strict_runstate',
               consistency='localization_consistency', uncertainty='localization_uncertainty',
               unobservable='pose_unobservable', yaw_sigma='yaw_sigma_rad')
LIMITS = ('major_sigma_limit_m', 'lateral_sigma_limit_m', 'yaw_sigma_limit_deg',
          'longitudinal_tolerance_m', 'lateral_tolerance_m', 'yaw_tolerance_deg',
          'distance_tolerance_ratio', 'angle_tolerance_ratio', 'max_input_gap_sec',
          'consistency_unknown_grace_sec', 'match_failure_grace_sec', 'output_timeout_sec', 'startup_grace_sec',
          'motion_window_sec', 'evaluation_timeout_sec', 'config_version',
          'localization_output_max_lidar_age_sec', 'lost_frame_threshold', 'degraded_continuous_output_sec',
          'radar_frame_warning_sec', 'radar_frame_timeout_sec', 'radar_frame_recovery_frames')
FAULT_CODES = (2, 4, -9)
CONFIRMED_LOSS_POLICY = 'localization-dtc-v5-confirmed-loss'
FRAME_SUPPLY_POLICY = 'localization-dtc-v6-radar-input'
MOTION_UNKNOWN_POLICY = 'localization-dtc-v7-motion-unknown'
YAW_NATIVE_IMU_POLICY = 'localization-dtc-v8-yaw-native-imu'
MATCH_FAILURE_GRACE_POLICY = 'localization-dtc-v9-match-grace'
MOTION_UNKNOWN_POLICIES = (MOTION_UNKNOWN_POLICY, YAW_NATIVE_IMU_POLICY, MATCH_FAILURE_GRACE_POLICY)
FRAME_SUPPLY_POLICIES = (FRAME_SUPPLY_POLICY, *MOTION_UNKNOWN_POLICIES)
MODERN_POLICIES = (CONFIRMED_LOSS_POLICY, *FRAME_SUPPLY_POLICIES)
YAW_EVIDENCE_FIELDS = ('yaw_evidence_available', 'yaw_comparison', 'yaw_raw_independent',
    'yaw_from_stamp', 'yaw_to_stamp', 'yaw_gyro_delta_rad', 'yaw_gyro_turn_rad', 'yaw_limit_rad',
    'yaw_published_delta_rad', 'yaw_raw_delta_rad', 'yaw_published_error_rad', 'yaw_raw_error_rad',
    'yaw_imu_segments', 'yaw_max_source_gap_sec', 'yaw_held_sec')
CONTRACT_PATH = Path(__file__).with_name('diagnose_contract.json')
LAUNCH_LOGS = ('map_manifest.log', 'input_check.log', 'config_resolution.log',
               'launcher.log', 'launch.log', 'launch_compute_config.log')


def color_enabled(mode='auto', stream=None, env=None):
    stream = sys.stdout if stream is None else stream
    env = os.environ if env is None else env
    if mode != 'auto':
        return mode == 'always'
    return stream.isatty() and 'NO_COLOR' not in env and env.get('TERM') != 'dumb'


def row_ns(row):
    # Keep integer nanoseconds, especially for coverage boundaries.
    for key in ('_wall_ns', 'wall_ns'):
        try:
            return int(row[key])
        except (KeyError, TypeError, ValueError, OverflowError):
            pass
    return None


def read_text(path, limit=MIB):
    with Path(path).open('rb') as f:
        return f.read(limit).decode('utf-8', errors='replace')


def key_values(path):
    try:
        return dict(line.split('=', 1) for line in read_text(path).splitlines() if '=' in line)
    except OSError:
        return {}


def number(value):
    try:
        n = float(value)
        return n if math.isfinite(n) else None
    except (ValueError, TypeError):
        return None


def fields(text):
    result = {}
    for key, value in re.findall(r'([A-Za-z_]\w*)=([^\s,]+)', text):
        n = number(value)
        result[key] = n if n is not None else value
    return result


def cpu_set(text):
    values = set()
    for item in text.strip().split(','):
        if item:
            ends = [int(x) for x in item.split('-')]
            values.update(range(ends[0], ends[-1] + 1))
    return values


def low_impact():
    result = {}
    try:
        os.nice(max(0, 10 - os.getpriority(os.PRIO_PROCESS, 0)))
        result['nice'] = os.getpriority(os.PRIO_PROCESS, 0)
        isolated = cpu_set(read_text('/sys/devices/system/cpu/isolated'))
        allowed = os.sched_getaffinity(0)
        shared = allowed - isolated
        if not shared:
            raise RuntimeError('诊断脚本仅允许使用隔离核；请从普通终端运行，以免干扰定位。')
        os.sched_setaffinity(0, shared)
        result.update(cpus=sorted(shared), isolated=sorted(isolated))
    except (AttributeError, OSError) as exc:
        result['note'] = '调度限制未完全应用: ' + str(exc)
    return result


def argument(args, name):
    for i, arg in enumerate(args):
        if arg.startswith(name + '='):
            return arg.split('=', 1)[1]
        if arg == name and i + 1 < len(args):
            return args[i + 1]
    return ''


def find_processes(proc=PROC):
    """Linux comm is loc_executor after pthread_setname_np; never match comm."""
    found = []
    if not proc.is_dir():
        return found
    try:
        boot = int(re.search(r'^btime (\d+)$', read_text(proc / 'stat'), re.M)[1])
    except (OSError, TypeError, ValueError):
        boot = 0
    for entry in proc.iterdir():
        if not entry.name.isdigit():
            continue
        try:
            exe = os.readlink(entry / 'exe').removesuffix(' (deleted)')
            if Path(exe).name != 'run_loc_online':
                continue  # excludes ros2 run, taskset, shells and this analyzer
            args = (entry / 'cmdline').read_bytes().decode(errors='replace').split('\0')
            if '--relocalization-worker' in args:
                continue  # 子进程复用同一可执行文件，不是第二个在线实例。
            cwd = Path(os.readlink(entry / 'cwd'))
            def resolved(flag):
                value = argument(args, flag)
                return str((cwd / value).resolve()) if value else ''
            config, tum = resolved('--config'), resolved('--output_tum')
            archive = resolved('--incident_dir') or (str(Path(tum).parent / 'incidents') if tum else '')
            log = os.readlink(entry / 'fd/2')
            log = log if Path(log).is_file() else ''
            run = str(Path(config).parent) if config else (str(Path(log).parent.parent) if log else '')
            # Start ticks distinguish restarted processes when selecting an instance.
            start_ticks = int(read_text(entry / 'stat').rsplit(')', 1)[1].split()[19])
            found.append(dict(pid=int(entry.name), comm=read_text(entry / 'comm').strip(),
                              exe=exe, config=config, log=log, run=run, archive=archive,
                              match_failure_root=resolved('--match_failure_dir'),
                              start_ticks=start_ticks,
                              start_wall_ns=int((boot + start_ticks / os.sysconf('SC_CLK_TCK')) * 1e9) if boot else 0))
        except (OSError, ValueError, IndexError):
            continue  # process exited or inaccessible; no root required
    return sorted(found, key=lambda p: p['start_ticks'], reverse=True)


def workspace_config(env=None, home=None):
    env = dict(os.environ if env is None else env)
    home = Path.home() if home is None else Path(home)
    # Parse only literal exports/variable references, never execute a config file.
    config = dict(HOME=str(home))
    try:
        for line in read_text(home / '.config/sany/workspace.bash').splitlines():
            match = re.match(r'^export\s+(\w+)=(.+?)\s*$', line)
            if match:
                value = match[2].strip('"\'')
                value = re.sub(r'\$\{(\w+)\}|\$(\w+)',
                               lambda m: config.get(m[1] or m[2], m[0]), value)
                if '$' not in value and '`' not in value:
                    config[match[1]] = value
    except OSError:
        pass
    config.update(env)
    return config


def default_roots(env=None, home=None):
    home = Path.home() if home is None else Path(home)
    config = workspace_config(env, home)
    roots = [config.get('LIGHTNING_LM_OUT_ROOT')]
    for key in ('SANY_WS', 'LIGHTNING_LM_WS'):
        if config.get(key):
            roots.append(str(Path(config[key]) / 'runs'))
    roots += [str(home / 'Sany/runs'), '/home/nvidia/project/gj_ws/runs']
    return list(dict.fromkeys(Path(p).expanduser().resolve() for p in roots if p))


def find_driver_diagnostic(env=None, home=None, script=None):
    """Check known install/source locations only; no ROS discovery or recursive scan."""
    config = workspace_config(env, home)
    script = Path(__file__ if script is None else script).resolve()
    prefixes = [Path(p) for p in config.get('AMENT_PREFIX_PATH', '').split(os.pathsep) if p]
    if config.get('LIGHTNING_LM_INSTALL_SETUP'):
        setup = Path(config['LIGHTNING_LM_INSTALL_SETUP']).expanduser()
        prefixes += [setup.parent, setup.parent.parent]
    for key in ('SANY_WS', 'LIGHTNING_LM_WS'):
        if config.get(key):
            workspace = Path(config[key]).expanduser()
            prefixes += [workspace / 'lightning_lm_ws/install', workspace / 'install']
    prefixes += [script.parents[2], script.parents[2].parent, script.parents[1] / 'install']
    relative = Path('lib/livox_ros_driver2_core/diagnose_lidar.py')
    candidates = [p / suffix for p in prefixes for suffix in (relative, Path('livox_ros_driver2_core') / relative)]
    candidates.append(script.parents[2] / 'sdk/livox_sdk/src/livox_ros_driver2/scripts/diagnose_lidar.py')
    return next((p.resolve() for p in candidates if p.is_file()), None)


def driver_diagnosis(root=None):
    """Delegate driver rules; exit 0/has_evidence means evidence, never health."""
    script = find_driver_diagnostic()
    if script is None:
        return dict(status='unavailable', message='未找到独立雷达诊断脚本；上游状态未检查。')
    result = dict(script=str(script))
    command = [sys.executable, '-B', str(script), '--json', '--no-refresh']
    if root:
        command += ['--root', str(root)]
    try:
        def reject_nonfinite(value):
            raise ValueError('雷达报告包含非有限数值: ' + value)
        completed = subprocess.run(command, capture_output=True, text=True, encoding='utf-8',
                                   errors='replace', timeout=10, check=False)
        data = json.loads(completed.stdout, parse_constant=reject_nonfinite)
        if not isinstance(data, dict) or data.get('schema') != 1 or data.get('kind') != 'livox_driver_diagnosis':
            return dict(result, status='unsupported', message='雷达诊断接口版本不兼容；请更新独立雷达诊断脚本。')
        if data.get('error'):
            return dict(result, status='unavailable', message='雷达诊断未取得证据: ' + str(data['error']))
        if (completed.returncode not in (0, 2) or not isinstance(data.get('active'), bool)
                or not isinstance(data.get('has_evidence'), bool)
                or not isinstance(data.get('findings'), list) or not isinstance(data.get('warnings'), list)
                or not all(isinstance(f, dict) for f in data['findings'])
                or not isinstance(data.get('roles'), list)
                or not all(isinstance(r, dict) and isinstance(r.get('device'), dict) for r in data['roles'])
                or (completed.returncode == 2 and data['has_evidence'])):
            return dict(result, status='failed', message='雷达诊断返回了不完整或不一致的结果；上游状态未知。')
        return dict(result, status='available' if data['has_evidence'] else 'no_evidence', report=data,
                    message='独立雷达诊断仅读取本机已有证据（--no-refresh），未刷新设备状态；与定位包未建立同次采集关联。')
    except (OSError, ValueError, subprocess.TimeoutExpired) as exc:
        return dict(result, status='failed', message='雷达诊断调用失败或接口不可读，上游状态未知: ' + str(exc))


def render_driver_diagnosis(upstream):
    lines = ['上游雷达独立诊断: ' + upstream['message']]
    data = upstream.get('report')
    if not data:
        return lines
    scope = '当前驱动运行实例（设备证据未刷新）' if data['active'] else '历史驱动包（当前未发现雷达 worker）'
    lines += ['  范围: ' + scope, '  雷达数据包: ' + str(data.get('selected'))]
    for role in data.get('roles', []):
        device = role.get('device', {})
        lines.append(f'  {role.get("role")}: 设备证据={device.get("evidence_scope", "未知")}，'
                     f'采集={device.get("collected_at")}，距采集={device.get("age_sec")} 秒')
    findings = data['findings']
    history = [f for f in findings if f.get('stage') == 'device_history']
    other = [f for f in findings if f.get('stage') != 'device_history']
    # Retain each device's history/coverage summary even when lifecycle and
    # startup failures fill the ordinary ten-item summary.
    for finding in other[:10] + history:
        lines.append(f'  [{finding.get("severity", "未知")}] {finding.get("role") or "生命周期"}: {finding.get("message", "未知判据")}')
        evidence = finding.get('evidence', [])
        if finding.get('stage') == 'device_history':
            locations = []
            for item in evidence:
                if isinstance(item, dict) and item.get('path'):
                    position = (f':line={item["line"]}' if item.get('line') is not None
                                else f':byte={item["byte_offset"]}' if item.get('byte_offset') is not None else '')
                    locations.append(str(item['path']) + position + (' @ ' + str(item['time']) if item.get('time') else ''))
            lines.append('    证据: ' + ' | '.join(dict.fromkeys(locations)))
        else:
            lines.append('    证据: ' + json.dumps(evidence, ensure_ascii=False))
    if len(other) > 10:
        lines.append(f'  共 {len(findings)} 条雷达记录；普通判据展示前 10 条，设备历史摘要单独保留；--json 保留完整独立报告。')
    elif not findings:
        lines.append('  已读取证据中没有列出雷达异常；不能据此确认当前设备或数据流正常。')
    lines += ['  雷达提示: ' + str(w) for w in data['warnings']]
    return lines


def summary_at(path):
    try:
        value = json.loads(read_text(path / 'summary.json'))
        return value if isinstance(value, dict) else {}
    except (OSError, ValueError):
        return {}


def stamp(path):
    summary = summary_at(path)
    if number(summary.get('trigger_wall_ns')) is not None:
        return int(summary['trigger_wall_ns'])
    meta = key_values(path / 'run_metadata.txt')
    try:
        return int(dt.datetime.fromisoformat(meta['started_at']).timestamp() * 1e9)
    except (KeyError, ValueError):
        # Before preflight succeeds, the launcher has not written metadata yet.
        # Its standard directory name records launch time, unlike copy/mtime.
        match = re.fullmatch(r'sany_lidar_(\d{8}_\d{6})', path.name)
        if match:
            try:
                return int(dt.datetime.strptime(match[1], '%Y%m%d_%H%M%S').astimezone().timestamp() * 1e9)
            except ValueError:
                pass
        return path.stat().st_mtime_ns


def is_run_directory(path):
    return path.is_dir() and ((path / 'logs/run_loc_online.stderr.log').is_file() or
        any((path / 'logs' / name).is_file() for name in LAUNCH_LOGS) or
        (re.fullmatch(r'sany_lidar_\d{8}_\d{6}', path.name) is not None and (path / 'logs').is_dir()))


def launch_failures(run, warnings):
    """Explain recorded preflight errors without assuming every tool error is a bad map."""
    findings = []
    for name in LAUNCH_LOGS:
        path = run / 'logs' / name
        if not path.is_file():
            continue
        try:
            with path.open('rb') as stream:
                size = path.stat().st_size
                stream.seek(max(0, size - 256 * 1024))
                if size > 256 * 1024:
                    stream.readline()
                    warnings.append(f'启动日志 {name} 仅读取末尾 256 KiB。')
                while stream.tell() < size:
                    offset = stream.tell()
                    line = stream.readline(min(65536, size - offset)).decode(errors='replace').strip()
                    key = title = advice = None
                    layer = 'map_preflight' if name == 'map_manifest.log' else 'input_preflight' if name == 'input_check.log' else 'launcher'
                    missing = re.search(r'error while loading shared libraries:\s*([^:\s]+):', line)
                    if missing:
                        key, layer = 'shared_library_missing', 'runtime_loader'
                        title = f'启动工具动态库加载失败: {missing[1]}'
                        advice = '检查安装空间、动态库搜索路径和工具链接配置；此错误发生在工具执行前，不能据此判断地图损坏或传感器故障。'
                    elif 'Map manifest rejected:' in line:
                        key, title = 'map_preflight_rejected', '地图预检工具校验未通过'
                        advice = '按原始拒绝原因检查地图清单或运行配置；工具拒绝不等于地图文件损坏。'
                    elif 'ERROR: sensor delivery check timed out' in line:
                        key, title = 'input_check_timeout', '定位输入检查超时，算法尚未通过启动输入门槛'
                        advice = '核对 input_check.log 的各 topic 接收计数及本次 DDS 环境；接收缺失不能单独区分设备停流与订阅环境问题。'
                    elif 'ERROR: sensor delivery check:' in line:
                        key, title = 'input_check_error', '定位输入检查执行失败'
                        advice = '按原始错误检查检查器参数或运行环境，不将执行失败直接解释为传感器故障。'
                    elif 'SANY vehicle configuration rejected:' in line or 'vehicle configuration resolution failed' in line:
                        key, title = 'configuration_rejected', '车辆/定位配置解析未通过'
                        advice = '按原始错误检查所选车辆配置与必填字段；缺少详细原因时不猜测具体配置项。'
                    elif '[ros2run]: Process exited with failure' in line or 'map manifest validation failed;' in line:
                        key, title = 'preflight_tool_failed', '启动预检工具失败，现有记录未确定具体原因'
                        advice = '核对同一日志中更早的错误和工具运行环境；不能仅凭日志名称认定地图有问题。'
                    if key:
                        findings.append(dict(key=key, stage=layer, title=title, advice=advice,
                                             source=f'{path}:byte={offset}', evidence=line))
                        break  # The first explicit error is more specific than a trailing ros2run status.
        except OSError as error:
            warnings.append(f'启动日志读取失败 {path}: {error}')
    return findings


def same_run(event, run, pid=None):
    meta = key_values(event / 'run_metadata.txt')
    if meta.get('run_dir'):
        return Path(meta['run_dir']).resolve() == Path(run).resolve()
    # Older/manual captures lack metadata. Require both PID and config identity.
    if pid and event.name.endswith('_' + str(pid)):
        try:
            return (event / 'config.yaml').read_bytes() == (Path(run) / 'config.yaml').read_bytes()
        except OSError:
            pass
    return False


def events_in(root):
    if not root.is_dir():
        return []
    return [p for p in root.glob('event_*') if p.is_dir() and
            ((p / 'summary.json').is_file() or (p / 'timeline.csv').is_file())]


def choose_path(path, run=None, pid=None, start_wall_ns=0, preserve_run=False):
    path = Path(path).expanduser().resolve()
    if not path.exists():
        raise ValueError('路径不存在: ' + str(path))
    if path.is_file() and path.name in ('summary.json', 'summary.html', 'timeline.csv', 'metadata.yaml'):
        path = path.parent
    if path.name.startswith('segment_') and (path.parent / 'summary.json').is_file():
        path = path.parent
    if path.is_file() or (path / 'summary.json').is_file() or (path / 'timeline.csv').is_file():
        return path
    candidates = events_in(path) + events_in(path / 'incidents')
    if is_run_directory(path):
        if preserve_run:
            return path
        candidates += [e for e in events_in(path.parent / 'incidents') if same_run(e, path, pid)]
        candidates += events_in(path / 'results/incidents')
        candidates = [e for e in candidates if same_run(e, path, pid)]
        return max(candidates, key=stamp) if candidates else path
    if run:
        candidates = [p for p in candidates if same_run(p, run, pid) and stamp(p) >= start_wall_ns]
    else:
        runs = {p.parent for p in path.glob('*/run_metadata.txt') if is_run_directory(p.parent)}
        runs.update(p.parent.parent for name in LAUNCH_LOGS for p in path.glob('*/logs/' + name))
        runs.update(p for p in path.glob('sany_lidar_*') if is_run_directory(p))
        candidates += list(runs)
    if candidates:
        return max(candidates, key=stamp)
    if (path / 'metadata.yaml').is_file() or list(path.glob('*.mcap')) or list(path.glob('*.db3')):
        return path
    raise ValueError('没有找到事件包或定位运行包: ' + str(path))


def select(args, processes=None, roots=None):
    if args.path:
        return choose_path(args.path, preserve_run=True), None, '指定路径', []
    processes = find_processes() if processes is None else processes
    if args.pid:
        processes = [p for p in processes if p['pid'] == args.pid]
        if not processes:
            raise ValueError('指定 PID 不是可读取的定位实例；通过 exe 识别，不依赖线程名。')
    if processes:
        p = processes[0]
        warnings = [f'发现 {len(processes)} 个定位实例，选择启动最晚的 PID {p["pid"]}；可用 --pid 指定。'] if len(processes) > 1 else []
        try:
            chosen = choose_path(p['archive'], p['run'], p['pid'], p.get('start_wall_ns', 0)) if p['archive'] else None
        except ValueError:
            chosen = None
        if chosen is None:
            chosen = Path(p['run'])
            warnings.append('当前定位实例尚无匹配事件包，分析本次运行日志；未使用历史实例的事件。')
        return chosen, p, '运行中的定位实例', warnings
    roots = [Path(args.root).expanduser().resolve()] if args.root else (default_roots() if roots is None else roots)
    for root in roots:
        try:
            return choose_path(root), None, '无定位进程，默认目录最新包', []
        except ValueError:
            pass
    raise ValueError('未找到定位进程或数据包。检查过: ' + ', '.join(map(str, roots)) + '；也可直接传入包路径。')


def thresholds(config):
    """Only diagnostics scalar values are needed; no PyYAML/ROS dependency."""
    result = {}
    try:
        active = False
        for line in read_text(config).splitlines():
            if line.startswith('diagnostics:'):
                active = True
            elif line and not line[0].isspace() and not line.startswith('#'):
                active = False
            if active:
                match = re.match(r'^  (\w+):\s*([^#]+)', line)
                if match and match[1] in LIMITS:
                    value = match[2].strip().strip('"\'')
                    result[match[1]] = number(value) if number(value) is not None else value
    except OSError:
        pass
    return result


def matching_thresholds(config):
    """Read explicit scalar paths only; do not invent missing YAML defaults."""
    scalars, parents = {}, []
    try:
        for line in read_text(config).splitlines():
            match = re.match(r'^( *)(\w+):\s*([^#]*)', line)
            if not match:
                continue
            indent, key, value = len(match[1]), match[2], match[3].strip().strip('"\'')
            while parents and parents[-1][0] >= indent:
                parents.pop()
            path = tuple(p[1] for p in parents) + (key,)
            if not value:
                parents.append((indent, key))
            else:
                scalars[path] = value
    except OSError:
        return {}
    backend = scalars.get(('relocalization', 'backend'))
    overlap_path = ('relocalization', backend, 'map_min_overlap_ratio')
    if overlap_path not in scalars:
        overlap_path = ('relocalization', 'map_min_overlap_ratio')
    return dict(source=str(config), backend=backend,
                map_overlap_check_enabled={'true': True, 'yes': True, 'on': True, '1': True,
                                           'false': False, 'no': False, 'off': False, '0': False}.get(
                    str(scalars.get(('lidar_loc', 'map_overlap_check_enabled'), '')).lower()),
                map_min_overlap_ratio=number(scalars.get(overlap_path)) if backend else None,
                overlap_key='.'.join(overlap_path),
                min_tracking_confidence=number(scalars.get(('lidar_loc', 'min_tracking_confidence'),
                                                           scalars.get(('lidar_loc', 'min_init_confidence')))))


def record_runtime_protection(protections, key, line, row):
    """Aggregate protection markers without retaining an unbounded row list."""
    if key == 'stale_lidar_correction':
        title = '过期 LIO 校正被丢弃'
        evidence = {k: row[k] for k in ('age', 'hard_deadline') if k in row}
    elif key == 'raw_motion_rejected':
        title = '原始地图匹配与激光里程计运动一致性检查未通过'
        evidence = {k: row[k] for k in ('raw_motion_error_m', 'limit_m') if k in row}
        # fields() 会把数值转成浮点数，纳秒时间戳须直接从日志取整。
        stamp = re.search(r'\bsensor_stamp_ns=(\d+)\b', line)
        if stamp:
            evidence['sensor_stamp_ns'] = int(stamp[1])
    elif key == 'lidar_preprocess_failed':
        title = '已接收的雷达帧预处理失败（抽样日志，累计值截至记录时）'
        evidence = {}
        for field, minimum in (('lidar_id', 0), ('failures_total', 1)):
            value = number(row.get(field))
            if value is not None and value.is_integer() and value >= minimum:
                evidence[field] = int(value)
        stamp = number(row.get('timestamp'))
        if stamp is not None and stamp > 0:
            evidence['timestamp'] = stamp
    else:
        title = '自适应雷达负载级别变化'
        evidence = {k: row[k] for k in ('processing_ms', 'latency_ms', 'tracking_healthy') if k in row}
        steps = [number(row.get(k)) for k in ('from_step', 'to_step')]
        if all(step is not None and step >= 0 and step.is_integer() for step in steps):
            evidence.update(from_step=int(steps[0]), to_step=int(steps[1]))
        else:
            transition = re.search(r'adaptive lidar load step (\d+)\s*->\s*(\d+)', line)
            if transition:
                evidence.update(from_step=int(transition[1]), to_step=int(transition[2]))
    entry = protections.setdefault(key, dict(key=key, title=title, count=0,
        first_time=row['_time'], first_ns=row_ns(row), first_source=row['_source']))
    entry['count'] += 1
    entry.update(last_time=row['_time'], last_ns=row_ns(row), evidence=evidence,
                 text=line.strip(), source=row['_source'])


def is_boundary_context(text):
    return any_event(text, BOUNDARY_EVENTS)


def input_timing_event(row, timezone=None):
    """只解释同一对源时间/回调时间；不把订阅缺口定性为硬件停发。"""
    kind = row.get('kind')
    if row.get('schema') != 1 or kind not in ('start', 'interval', 'silence', 'summary') or not row.get('topic'):
        return None
    result = dict(row, time=row['_time'], source=row['_source'])
    if kind == 'summary':
        result.update(category='summary', title='输入间隔累计统计')
    elif kind == 'silence':
        result.update(category='callback_silence', title='接收回调静默，等待后续源时间判断缺口或延迟', resolved=False)
    elif kind == 'start':
        result.update(category='start', title='已开始记录输入源时间和回调到达间隔')
    else:
        stamp, previous = number(row.get('source_stamp_sec')), number(row.get('previous_source_stamp_sec'))
        source_gap, arrival_gap, threshold = (number(row.get(k)) for k in ('source_gap_sec', 'arrival_gap_sec', 'threshold_sec'))
        if None in (source_gap, arrival_gap, threshold) or threshold <= 0:
            return None
        if stamp is None or previous is None or stamp <= 0 or previous <= 0:
            category, title = 'invalid_source_stamp', '回调已到达，但源时间无效或缺少可比较的前一条时间'
        elif source_gap < 0:
            category, title = 'source_rollback', '源时间戳回退，不能当作正常连续输入'
        elif source_gap == 0:
            category, title = 'duplicate_source_stamp', '回调仍到达，但源时间戳重复'
        elif source_gap > threshold:
            category, title = 'source_gap', '源时间间隔超出取证阈值：停发、链路丢弃或跳时仍需上游证据区分'
        elif arrival_gap > threshold:
            category, title = 'delivery_delay', '源间隔未超阈值而回调间隔超限：有延迟交付线索，不保证逐帧无缺样'
        else:
            category, title = 'interval', '输入相邻时间间隔记录'
        result.update(category=category, title=title)
        result['source_within_threshold'] = source_gap is not None and 0 < source_gap <= threshold
        result['relative_delivery_change_sec'] = arrival_gap - source_gap if category in ('delivery_delay', 'source_gap', 'interval') else None
    emitted, arrived = number(row.get('emitted_steady_sec')), number(row.get('arrival_steady_sec'))
    if row_ns(row) is not None and emitted is not None and arrived is not None and 0 < arrived <= emitted:
        result['observed_wall_ns'] = row_ns(row) - int((emitted - arrived) * 1e9)
        result['time'] = dt.datetime.fromtimestamp(result['observed_wall_ns'] / 1e9, timezone).strftime('%m-%d %H:%M:%S.%f')
    return result


def collect_input_timing(store, event):
    topic = event['topic']
    store['observed_records'] += 1
    sequence = number(event.get('event_seq'))
    if sequence is not None:
        previous = store['last_event_sequence'].get(topic)
        if previous is not None and sequence > previous + (0 if event['kind'] == 'summary' else 1):
            store['event_sequence_gaps'][topic] = store['event_sequence_gaps'].get(topic, 0) + sequence - previous - (0 if event['kind'] == 'summary' else 1)
        store['last_event_sequence'][topic] = sequence
    for old in reversed(store['events']):
        if old['topic'] == topic and old['category'] == 'callback_silence' and not old['resolved']:
            if number(event.get('sample_seq')) is not None and event['sample_seq'] > old.get('sample_seq', 0):
                old.update(resolved=True, title='曾出现接收回调静默，后续样本已到达',
                           recovery_category=event['category'])
            break
    if event['kind'] == 'summary':
        store['streams'][topic] = event
    else:
        store['counts'][event['category']] = store['counts'].get(event['category'], 0) + 1
        store['events'].append(event)
        if len(store['events']) > 512:
            store['events'].pop(0)
            store['truncated_events'] += 1
    if number(event.get('events_lost')):
        store['lost_by_topic'][topic] = max(store['lost_by_topic'].get(topic, 0), event['events_lost'])


def runtime_dtc_record(line, source):
    """只解读本次心跳的四条新增自报，不推断引擎确认或整车动作。"""
    row = fields(line)
    codes = {'self_check': '0x20490385', 'map_failed': '0x104A797E',
             'coverage_missing': '0x30811814', 'match_timeout': '0x20480321'}
    checks = {'map_ready': '地图', 'tracking_ok': '激光匹配', 'pose_fresh': '位姿输出'}
    if any(row.get(k) not in (0, 1) for k in (*codes, *checks)):
        return None
    return dict(active=sorted(code for key, code in codes.items() if row[key]),
                not_ready=[label for key, label in checks.items() if not row[key]],
                match_limit_ms=row.get('match_limit_ms'), source=source)


def record_trajectory_event(config, line, source):
    """Keep cumulative queue loss separate from sampled disk error messages."""
    line = line.partition(' detail=')[0]
    final = has_event(line, 'LOC_TRAJECTORY_SAVED') and 'last_comm_seq=' in line
    if final or has_event(line, 'LOC_TUM_QUEUE_OVERFLOW'):
        row = fields(line)
        if final:  # 旧的内部轨迹也用 LOC_TRAJECTORY_SAVED，但没有发布序号。
            config['_trajectory_final'] = row
        count = number(row.get('queue_overflow'))
        if count is not None and count.is_integer() and count >= 0:
            trajectory = config.setdefault('_trajectory', {})
            if count > trajectory.get('queue_overflow', -1):
                trajectory.update(queue_overflow=int(count), queue_overflow_source=source)
    elif any_event(line, ('LOC_TUM_WRITE_FAILED', 'LOC_TUM_FLUSH_FAILED', 'LOC_TUM_CLOSE_FAILED')):
        trajectory = config.setdefault('_trajectory', {})
        trajectory['disk_error_log_count'] = trajectory.get('disk_error_log_count', 0) + 1
        trajectory['last_disk_error_source'] = source


def record_imu_static_check(config, line, source):
    """启动窗口单独有界保存，避免长时间运行后被最近的跟踪日志挤出。"""
    if not has_event(line, 'IMU_INIT_STATIC_CHECK'):
        return
    row = fields(line.partition(' detail=')[0])
    match = re.search(r'\b\w(\d{4})\s+([\d:.]+)', line)
    time = f'{match[1][:2]}-{match[1][2:]} {match[2]}' if match else None
    evidence = {k: number(row.get(k)) for k in ('gyro_peak_rad_s', 'acc_peak_g', 'imu_stable',
                'planes', 'observable', 'offset_m', 'angle_rad', 'rms_m')}
    passed = row.get('passed') if row.get('passed') in (0, 1) else None
    if evidence['imu_stable'] == 0:
        # 未执行几何检查时日志中的零值为占位，不能按零位移解释。
        for key in ('planes', 'observable', 'offset_m', 'angle_rad', 'rms_m'):
            evidence[key] = None
    elif evidence['observable'] != 1:
        for key in ('offset_m', 'angle_rad', 'rms_m'):
            evidence[key] = None
    record = dict(time=time, source=source, passed=bool(passed) if passed is not None else None,
                  evidence=evidence)
    checks = config.setdefault('_imu_static_check', dict(records=[], observed_count=0, rejected_count=0))
    checks['observed_count'] += 1
    checks['rejected_count'] += int(passed == 0)
    checks['latest'] = record
    checks['records'] = (checks['records'] + [record])[-12:]


def log_rows(path, budget, warnings, reference=None, context=None,
             protections=None, protection_window=None, input_timing=None):
    """Bounded tail, original byte offsets as evidence; does not slurp the log."""
    result, config = [], {}
    if not path or not Path(path).is_file():
        return result, config
    recent_context = deque(context, maxlen=1000) if context is not None else None
    boundary_context = [c for c in context or [] if is_boundary_context(c['text'])]
    boundary_truncated = len(boundary_context) > 128
    boundary_context = boundary_context[:128]
    context_truncated = False
    path = Path(path)
    try:
        with path.open('rb') as f:
            # Runtime config is near startup; read at most 1 MiB independently.
            head = f.read(MIB)
            size = os.fstat(f.fileno()).st_size
            start = max(0, size - budget)
            head_offset = 0
            for raw in head.splitlines(keepends=True):
                line = raw.decode(errors='replace')
                # 尾部读取会跳过 start 所在行，头尾重叠时同一记录只计一次。
                if start and head_offset <= start and b'event=IMU_INIT_STATIC_CHECK ' in raw and raw.endswith(b'\n'):
                    record_imu_static_check(config, line, f'{path}:byte={head_offset}')
                head_offset += len(raw)
                if 'LOCALIZATION_DTC_CONFIG' in line:
                    config.update(fields(line))
                if 'LOCALIZATION_DIAGNOSTIC_BUILD' in line:
                    config['_build'] = fields(line)
                if '_QOS ' in line:
                    for event, key in (('LOC_IMU_QOS', '_imu_qos'), ('LOC_LIDAR_QOS', '_lidar_qos'),
                                       ('LOC_WHEEL_SPEED_QOS', '_wheel_speed_qos')):
                        if not has_event(line, event):
                            continue
                        qos = fields(line)
                        depth = qos.get('depth')
                        if (qos.get('reliability') in ('reliable', 'best_effort') and
                                isinstance(depth, float) and depth.is_integer() and depth > 0):
                            config[key] = dict(reliability=qos['reliability'], depth=int(depth))
                            actual = qos.get('actual_depth')
                            if isinstance(actual, float) and actual.is_integer() and actual > 0:
                                config[key]['actual_depth'] = int(actual)
                if 'event=LOC_OUTPUT_SCHEDULE ' in line and has_event(line, 'LOC_OUTPUT_SCHEDULE'):
                    schedule = fields(line)
                    values = [schedule.get(k) for k in ('pose_min_ms', 'safety_min_ms')]
                    if (all(isinstance(v, float) and v.is_integer() and v > 0 for v in values)
                            and schedule.get('safety_rearm') == 'after_publish'):
                        config['_output_schedule'] = dict(pose_min_ms=int(values[0]), safety_min_ms=int(values[1]),
                                                         safety_rearm='after_publish')
                if 'event=LOC_IMPLEMENT_CONFIG ' in line and has_event(line, 'LOC_IMPLEMENT_CONFIG'):
                    echo = config.setdefault('_implement_echo', {})
                    echo['mode'] = fields(line).get('mode')
                    echo['vehicle_model'] = fields(line).get('vehicle_model', 'none')
                if 'event=LOC_DUAL_CORE ' in line:
                    affinity = dict(re.findall(r'([A-Za-z_]\w*)=([^\s,]+)', line))
                    # 仅核对启动声明。实际线程和优先级由 verify_localization_affinity 读回。
                    if 'lio_match_threads' in affinity:
                        expected = {'1': 'off', '2': '11'}.get(affinity['lio_match_threads'])
                        if not expected or affinity.get('lio_match_worker') != expected:
                            affinity['lio_match_error'] = 'LIO 近邻搜索线程数与辅助核声明不一致'
                    config['_tracking_affinity'] = affinity
                if 'event=LOC_LIO_SERIAL_FALLBACK ' in line:
                    config.setdefault('_tracking_affinity', {})['lio_serial_fallback_seen'] = True
                if 'event=LOC_MAP_CONSISTENCY_CONFIG ' in line:
                    config['_map_overlap_policy'] = dict(re.findall(r'([A-Za-z_]\w*)=([^\s,]+)', line))
                if 'event=LOC_TUM_RECORDING ' in line and has_event(line, 'LOC_TUM_RECORDING'):
                    config['_trajectory'] = fields(line)
                if 'loc_livox_point_time_scale=' in line and has_event(line, 'LIDAR_TYPE'):
                    scale = number(fields(line).get('loc_livox_point_time_scale'))
                    if scale is not None and scale > 0:
                        config['_loc_livox_point_time_scale'] = scale
                if 'event=LOC_COMPUTE_CONFIG ' in line and has_event(line, 'LOC_COMPUTE_CONFIG'):
                    config['_ndt_point_budget_policy'] = {k: v for k, v in fields(line).items()
                        if k in ('ndt_max_points', 'ndt_retry_max_points')}
                if 'event=LIO_POINT_BUDGET_CONFIG ' in line:
                    config['_lio_point_budget_policy'] = fields(line)
            f.seek(start)
            if start:
                f.readline()
                warnings.append(f'日志仅检查末尾 {budget // MIB} MiB；更早的故障未覆盖，可增大 --log-mb。')
            while f.tell() < size:
                offset = f.tell()
                line = f.readline(min(128 * 1024, size - offset)).decode(errors='replace')
                # glog 彩色输出可能把上一行的复位码写到下一条时间戳前。保留原始字节偏移。
                if '\x1b[' in line:
                    line = re.sub(r'\x1b\[[0-9;]*m', '', line)
                if 'event=IMU_INIT_STATIC_CHECK ' in line:
                    record_imu_static_check(config, line, f'{path}:byte={offset}')
                if 'event=LOC_IMPLEMENT_FILTER ' in line and has_event(line, 'LOC_IMPLEMENT_FILTER'):
                    # 日志按帧抽样，仅报告实际观察到的记录，不外推全程剔除率。
                    echo = config.setdefault('_implement_echo', {})
                    observed = fields(line)
                    echo['samples'] = echo.get('samples', 0) + 1
                    if 'mechanism' in observed:
                        states = echo.setdefault('mechanism_samples', {})
                        state = str(observed['mechanism'])
                        states[state] = states.get(state, 0) + 1
                    echo['last'] = {k: observed[k] for k in ('reason', 'candidates', 'supported', 'removed',
                                    'mechanism', 'model_hits', 'predicted_support', 'added_support',
                                    'angle_age_s', 'steering_age_s',
                                    'background_matches', 'background_tests', 'background_gain_m',
                                    'ndt_points', 'accepted') if k in observed}
                if 'event=LOC_RUNTIME_DTC ' in line and has_event(line, 'LOC_RUNTIME_DTC'):
                    record = runtime_dtc_record(line, f'{path}:byte={offset}')
                    if record:
                        config['_runtime_dtc'] = record
                modern = 'SAFETY_DIAGNOSTIC' in line
                if '_DISK_BUDGET' in line:
                    for code, label in (('INCIDENT_DISK_BUDGET', '事件'),
                                        ('MATCH_CAPTURE_DISK_BUDGET', '匹配失败'),
                                        ('OVERLAP_OBSERVATION_DISK_BUDGET', '重合率观察')):
                        if has_event(line, code):
                            # 目录满时可能连状态文件也无法更新，保留日志中第一处独立证据。
                            limits = config.setdefault('_capture_disk_limits', {})
                            if code not in limits:
                                limits[code] = f'{path}:byte={offset}'
                                warnings.append(f'所扫描运行日志中有{label}采集受磁盘限制的记录，'
                                                f'不代表定位故障或当前仍超限。见 {limits[code]}')
                if 'event=LOC_TRAJECTORY_SAVED ' in line or 'event=LOC_TUM_' in line:
                    record_trajectory_event(config, line, f'{path}:byte={offset}')
                timing = input_timing is not None and 'INPUT_TIMING ' in line
                protection_key = None
                if protections is not None:
                    if has_event(line, 'LIO_STALE_CORRECTION_DROPPED'):
                        protection_key = 'stale_lidar_correction'
                    elif has_event(line, 'LIO_ADAPTIVE_LOAD_CHANGED'):
                        protection_key = 'adaptive_lidar_load_step'
                    elif has_event(line, 'LOC_LIDAR_PREPROCESS_FAILED'):
                        protection_key = 'lidar_preprocess_failed'
                    elif has_event(line, 'LOC_RAW_MOTION_REJECTED'):
                        protection_key = 'raw_motion_rejected'
                contextual = context is not None and (
                    any_event(line, CONTEXT_EVENTS) or
                    any(marker in line for marker in ('GLOBAL_RELOCALIZATION[', 'SOLID_KISS_REJECT')))
                if not modern and 'SAFETY_TIME_SYNC_SHADOW' not in line and not contextual and not protection_key and not timing:
                    continue
                # 预处理异常的第三方 detail 正文不参与机器字段解析。
                row = fields(line.partition(' detail=')[0] if protection_key == 'lidar_preprocess_failed' else line)
                if not modern:
                    row['raw_runstate'] = row.get('published_runstate')
                match = re.match(r'\w(\d{4})\s+([\d:.]+)', line)
                row['_time'] = f'{match[1][:2]}-{match[1][2:]} {match[2]}' if match else '时间未知'
                if match and reference:
                    try:
                        dates = [dt.datetime.strptime(f'{y}{match[1]} {match[2]}', '%Y%m%d %H:%M:%S.%f').replace(tzinfo=reference.tzinfo)
                                 for y in (reference.year - 1, reference.year, reference.year + 1)]
                        closest = min(dates, key=lambda d: abs((d - reference).total_seconds()))
                        row['_wall_ns'] = int(closest.timestamp() * 1e9)
                    except ValueError:
                        pass
                row['_source'] = f'{path}:byte={offset}'
                row['_scope'] = '运行日志（有界尾部）' if modern else '旧日志上报码（原始码未知）'
                if timing:
                    event = input_timing_event(row, reference.tzinfo if reference else None)
                    if event is None:
                        warning = '输入时序记录不完整或版本不支持，未据此判断断流或延迟。'
                        if warning not in warnings: warnings.append(warning)
                        continue
                    observed = event.get('observed_wall_ns', row_ns(row))
                    if protection_window is not None and (not protection_window or observed is None or
                            not protection_window[0] <= observed <= protection_window[1]):
                        continue
                    collect_input_timing(input_timing, event)
                    continue
                if protection_key and not modern:
                    if protection_window is not None:
                        stamp = row_ns(row)
                        if stamp is None:
                            warning = '保护日志缺少可解析时间戳，未计入指定事件窗口。'
                            if warning not in warnings:
                                warnings.append(warning)
                            continue
                        if not protection_window or not protection_window[0] <= stamp <= protection_window[1]:
                            continue
                    record_runtime_protection(protections, protection_key, line, row)
                    if not contextual:
                        continue
                if contextual and not modern:
                    # Retain the latest bounded set of actual log clues, never infer a
                    # hardware cause solely from a matching keyword.
                    if len(recent_context) == recent_context.maxlen:
                        context_truncated = True
                    clue = dict(time=row['_time'], wall_ns=row.get('_wall_ns'),
                                source=row['_source'], byte_offset=offset, text=line.strip()[:1200])
                    recent_context.append(clue)
                    if is_boundary_context(clue['text']):
                        if len(boundary_context) < 128:
                            boundary_context.append(clue)
                        else:
                            boundary_truncated = True
                    continue
                if number(row.get('raw_runstate')) is None:
                    warning = '忽略缺少有效故障码的日志记录；可能存在格式变化或未写完的行。'
                    if warning not in warnings:
                        warnings.append(warning)
                    continue
                result.append(row)
    except OSError as exc:
        warnings.append('日志读取失败: ' + str(exc))
    if context is not None:
        merged = {c['source']: c for c in boundary_context + list(recent_context)}
        context[:] = sorted(merged.values(), key=lambda c: (c.get('wall_ns') or 0, c.get('byte_offset', 0)))
    if context_truncated:
        warnings.append('关联日志超过 1000 条，仅保留已检查日志范围内最新 1000 条，并额外保留最多 128 条最早关键边界线索；其他较早线索可能未覆盖。')
    if boundary_truncated:
        warnings.append('关键边界线索超过 128 条，额外缓存仅保留最早 128 条；其余仅在最近 1000 条关联日志内保留，部分故障起点可能未覆盖。')
    # Avoid double-counting shadow and unconditional diagnostics from the same run.
    if any(r['_scope'] == '运行日志（有界尾部）' for r in result):
        result = [r for r in result if r['_scope'] == '运行日志（有界尾部）']
    # Safety sequence belongs to the diagnostic record; optional legacy async_seq
    # is transport metadata and cannot replace missing Safety evidence.
    gaps = sum(1 for a, b in zip(result, result[1:])
               if number(a.get('sequence')) is not None and number(b.get('sequence')) is not None
               and b['sequence'] != a['sequence'] + 1)
    if gaps:
        warnings.append(f'Safety 日志序号有 {gaps} 处不连续；缺口期间的短暂故障和恢复过程无法保证覆盖。')
    return result, config


def timeline_rows(path, warnings):
    result = []
    if not path.is_file():
        return result
    try:
        with path.open(newline='') as f:
            for line, row in enumerate(csv.DictReader(f), 2):
                if line > 30000:
                    warnings.append('时间线超过 30000 行，仅检查前 30000 行。')
                    break
                if number(row.get('raw')) is None or not row.get('wall_ns') or None in row or None in row.values():
                    warnings.append('忽略时间线尚未写完/格式损坏的一行。')
                    continue
                clean = {ALIASES.get(k, k): (number(v) if number(v) is not None else v) for k, v in row.items()}
                clean['_wall_ns'] = int(row['wall_ns'])
                clean['_time'] = wall_time(row.get('wall_ns'))
                clean['_source'] = f'{path}:{line}'
                clean['_scope'] = '事件时间线'
                result.append(clean)
    except (OSError, csv.Error, ValueError) as exc:
        warnings.append('时间线读取失败: ' + str(exc))
    return result


def wall_time(ns):
    try:
        return dt.datetime.fromtimestamp(int(ns) / 1e9).astimezone().isoformat(timespec='milliseconds')
    except (ValueError, TypeError, OSError, OverflowError):
        return '时间未知'


import math

_TRUE = (True, 1, '1', 'true', 'True')

def _flag(fields, key):
    return fields.get(key) in _TRUE

def _num(fields, key):
    try:
        return float(fields.get(key))  # accepts 'inf' / 'nan'
    except (TypeError, ValueError):
        return float('nan')

def classify_match_failure_grace(fields):
    if not _flag(fields, 'match_failure_grace_suppressed'):
        return None  # existing classification applies, including match_rejected_unconfirmed
    age = _num(fields, 'match_failure_grace_age_sec')
    consistent = (
        _num(fields, 'raw_runstate') == 4 and _num(fields, 'selected_runstate') == 0 and _num(fields, 'published_runstate') == 0
        and _flag(fields, 'match_failure_grace_active')
        and _num(fields, 'output_gate_open') == 0
        and _num(fields, 'latest_match_valid') == 0
        and not _flag(fields, 'partial_radar_suppressed')
        and math.isfinite(age) and 0.0 <= age < 0.2)
    return 'match_rejected_grace_suppressed' if consistent else 'match_failure_grace_inconsistent'

def recent_context_clues(clues, limit):
    selected = []
    for marker in ('SOLID_KISS_REJECT', 'GLOBAL_RELOCALIZATION['):
        clue = next((c for c in reversed(clues) if marker in c['text']), None)
        if clue is not None and clue not in selected:
            selected.append(clue)
    selected = selected[-limit:]
    selected += [c for c in reversed(clues) if c not in selected][:max(0, limit - len(selected))]
    return [c for c in clues if c in selected]


def classify(row, limits):
    """Mirror Safety decision precedence; never equate UNKNOWN with FAIL."""
    code = number(row.get('raw_runstate'))
    causes = []
    def add(key, title, evidence, advice, confidence='判据已确认'):
        values = {k: row[k] for k in evidence if k in row}
        if key == 'frame_supply':
            values.update({k: v for k, v in row.items() if k.startswith('radar_rx_')})
        values.update({k: row[k] for k in ('policy_version', 'strict_runstate', 'selected_runstate',
                      'partial_radar_suppressed', 'partial_radar_suppression_reason', 'localization_healthy_for_degraded') if k in row})
        if row.get('policy_version') in MODERN_POLICIES:
            values.update({k: limits[k] for k in ('output_timeout_sec', 'startup_grace_sec',
                          'localization_output_max_lidar_age_sec', 'lost_frame_threshold') if k in limits})
        causes.append(dict(code=int(code), key=key, title=title, evidence=values,
                           advice=advice, confidence=confidence, time=row.get('_time'),
                           source=row.get('_source'), scope=row.get('_scope'),
                           published=row.get('published_runstate')))
    modern = row.get('policy_version') in MODERN_POLICIES
    frame_policy = row.get('policy_version') in FRAME_SUPPLY_POLICIES
    motion_unknown_advisory = row.get('policy_version') in MOTION_UNKNOWN_POLICIES
    if row.get('policy_version') not in (None, '', *MODERN_POLICIES) and code in FAULT_CODES:
        add('unsupported_policy', '未知 Safety 策略版本，不能沿用旧版故障含义', ['policy_version', 'raw_runstate'],
            '核对运行合同并同步诊断脚本；原始码保留，但不猜测该版本的具体判据。', '规则缺失')
        return causes
    grace_class = classify_match_failure_grace(row)
    if grace_class is not None:
        add(grace_class, '单帧匹配被拒绝，200 ms 内暂缓对外报4' if grace_class == 'match_rejected_grace_suppressed' else
            '短暂拒绝容忍字段不一致，不能视为匹配恢复',
            ['raw_runstate', 'selected_runstate', 'published_runstate', 'output_gate_open', 'latest_match_valid',
             'match_failure_grace_active', 'match_failure_grace_age_sec', 'match_failure_grace_suppressed'],
            '原始拒绝和失败快照仍保留；位姿输出暂停。第二个拒绝帧、到期或独立故障立即停止容忍。')
        causes[-1]['phase'] = 'runtime'
    if frame_policy and code == 2:
        evidence = ['lidar_frame_started', 'lidar_frame_seen', 'lidar_frame_warning', 'lidar_frame_fault',
                    'lidar_frame_age_sec', 'lidar_frame_recovery_count', 'lidar_frame_accepted', 'lidar_frame_rejected']
        if row.get('lidar_frame_fault') == 1:
            recovering = number(row.get('lidar_frame_recovery_count')) or 0
            title = ('启动宽限结束仍未收到合格雷达输入组帧' if row.get('lidar_frame_seen') == 0 else
                     '雷达输入组帧连续不可用') if not recovering else '雷达输入组帧故障仍保持，正在确认恢复'
            add('frame_supply', title, evidence,
                '检查原始雷达输入的非空条件、主雷达、最低来源数、时间桶及同桶跨度；算法排队/处理/匹配耗时不参与 2，设备 DTC 仅作对照。')
            causes[-1]['evidence'].update({k: limits[k] for k in
                ('radar_frame_warning_sec', 'radar_frame_timeout_sec', 'radar_frame_recovery_frames', 'startup_grace_sec') if k in limits})
        else:
            add('policy_state_incomplete', '新版记录为 2，但缺少雷达输入组帧故障依据', evidence,
                '核对看门狗状态及运行合同，不能按历史雷达 DTC 含义解释。', '证据不足')
        return causes
    if modern and code in (4, -9):
        state_fields = ['policy_version', 'startup_pending', 'startup_expired', 'startup_age_sec',
                        'confirmed_tracking_lost', 'localization_lost', 'output_gate_open',
                        'output_stale', 'output_age_sec', 'match_stale', 'valid_match_age_sec',
                        'latest_match_valid', 'lost_frames', 'radar_all_failed', 'last_published_pose', 'last_valid_match']
        if code == -9:
            if row.get('startup_expired') == 1 and (not frame_policy or row.get('lidar_frame_seen') == 1):
                add('startup_expired', '初始定位仍未成功，已超过启动等待期限', state_fields,
                    '检查本轮初始位姿/全局重定位证据的阶段、候选缺失或拒绝原因；不是运行中输出超时的同义词。')
                causes[-1]['phase'] = 'startup'
            if row.get('confirmed_tracking_lost') == 1 or row.get('localization_lost') == 1:
                add('confirmed_tracking_lost', '运行中已确认定位失锁', state_fields,
                    '定位从跟踪转为确认失锁；检查最早连续匹配拒绝与全局重定位阶段，门控关闭本身不是确认失锁证据。')
                causes[-1]['phase'] = 'runtime'
            if not frame_policy and row.get('radar_all_failed') == 1:
                add('radar_all_failed', '所有必需雷达均不可用', state_fields,
                    '检查各雷达原始诊断和输入，不将单台雷达异常等同全部不可用。')
            if not causes:
                missing = '有效输入后的启动超时/确认失锁' if frame_policy else '启动超时/确认失锁/全部雷达失败'
                add('policy_state_incomplete', f'新版记录为 -9，但缺少{missing}的依据', state_fields,
                    '核对运行合同及完整字段；新版运行输出超时或匹配陈旧单独应归为 4，不能沿用旧版 -9 解释。', '证据不足')
            return causes
        if row.get('startup_pending') == 1:
            add('startup_pending', '初始定位尚未成功，处于启动等待期', state_fields,
                '检查本轮初始定位/全局重定位候选及拒绝原因；在等待期内为降级 4，不能据此判为运行中失锁。')
            causes[-1]['phase'] = 'startup'
            return causes
        if row.get('output_stale') == 1:
            first_output_missing = (row.get('startup_pending') == 0 and
                                    number(row.get('last_published_pose')) == 0 and
                                    str(row.get('output_age_sec')).lower() == 'inf')
            add('output_stale_degraded', '匹配已初始化，但尚未完成首次有效位姿发布' if first_output_missing else
                '定位输出超过新鲜度期限，降级为 4', state_fields,
                '检查输入、处理队列和发布阶段；输出超时尚不等于已确认失锁。')
            if first_output_missing:
                causes[-1]['evidence']['first_valid_output_missing'] = True
                causes[-1]['advice'] = ('检查 PGO 静止输出缓存，以及 LOC_OUTPUT_RESULT_INVALID 的 valid、timestamp、is_parking；'
                    '对照准备结果到 publish_begin 的链路。新日志的 PGO_STATIC_HOLD_SNAPSHOT_RECOVERED 表示已补全缺失缓存；'
                    '匹配成功不等于业务位姿已经发布。')
        if row.get('match_stale') == 1:
            add('match_stale_degraded', '有效匹配结果陈旧，尚未确认失锁，降级为 4', state_fields,
                '检查有效匹配年龄和处理积压；不能把陈旧结果直接解释成已确认失锁。')
        if row.get('output_gate_open') == 0 and row.get('latest_match_valid') == 0 and row.get('confirmed_tracking_lost') == 0:
            add('match_rejected_unconfirmed', '匹配被拒绝，输出门控关闭，尚未达到确认失锁条件', state_fields,
                '查看对应失败帧的真实拒绝项、候选位姿和地图重合图；单帧拒绝不能证明车辆出图。')
        if causes:
            for cause in causes:
                cause['phase'] = 'runtime'
            return causes
    if code == 4:
        uncertainty = number(row.get('localization_uncertainty'))
        if row.get('pose_unobservable') == 1:
            add('unobservable', '定位被判为不可观测', ['pose_unobservable', 'covariance_valid'], '检查匹配约束与重定位前后状态。')
        else:
            for metric, limit, factor in [('major_sigma', 'major_sigma_limit_m', 1),
                                           ('lateral_sigma', 'lateral_sigma_limit_m', 1),
                                           ('yaw_sigma_rad', 'yaw_sigma_limit_deg', 180 / math.pi)]:
                value, boundary = number(row.get(metric)), number(limits.get(limit))
                if row.get('covariance_valid') == 1 and value is not None and boundary is not None and value * factor > boundary:
                    add(metric, f'不确定度超限: {metric}={value * factor:.6g} > {boundary:g}' + ('°' if factor != 1 else ' m'),
                        [metric, 'covariance_valid', 'localization_uncertainty'], '检查协方差与实际误差证据，不能仅凭轨迹连续判误报。')
            if uncertainty == 0:
                add('uncertainty_unknown', '不确定度检查为 UNKNOWN（无有效结论）', ['localization_uncertainty', 'covariance_valid'], '检查协方差是否有效，以及启动/重定位状态。')
            elif uncertainty == 2 and not causes:
                add('uncertainty_fail', '不确定度检查失败，现有字段不足以还原超限项', ['localization_uncertainty', 'covariance_valid', 'major_sigma', 'lateral_sigma', 'yaw_sigma_rad'], '需要本次实际配置和更完整判据。')
        for key, title, evidence in [('yaw_condition', '航向运动一致性检查失败', ['yaw_condition', 'error_yaw_rad']),
                                     ('translation_condition', '平移运动一致性检查失败', ['translation_condition', 'error_x', 'error_y'])]:
            if row.get(key) == 2 or (key == 'translation_condition' and needs_translation_finding(row)):
                add(key, title, evidence, '比较位姿增量与 IMU/CAN 积分；运动阈值包含增量比例项，不是不确定度阈值。')
                if key == 'translation_condition':
                    causes[-1]['evidence'].update(extract_translation_evidence(row))
                    causes[-1]['translation_detail'] = diagnostic_summary.clean(describe_translation(row))
                    causes[-1]['advice'] = '按记录的实际分支、区间和动态阈值解释；逐轴最大残差不用于反推触发项。'
                    if translation_latch_attribution(row) is True and row.get(key) != 2:
                        causes[-1]['title'] = '平移失败尚未恢复（保留历史触发证据）'
                if key == 'yaw_condition':
                    causes[-1]['advice'] = '比较位姿航向增量与 IMU 机体系 z 角速度积分；CAN 用于平移检查。旧字段缺少累计转角 turn 及窗口/位姿分支，无法重建确切动态阈值；这不是协方差不确定度阈值。'
                    if number(row.get('error_yaw_rad')) is not None:
                        causes[-1]['evidence']['error_yaw_deg'] = row['error_yaw_rad'] * 180 / math.pi
                    if row.get('yaw_evidence_available') == 1:
                        detail = causes[-1]['evidence']
                        detail.update({k: row[k] for k in YAW_EVIDENCE_FIELDS if k in row})
                        for k in YAW_EVIDENCE_FIELDS:
                            if k.endswith('_rad') and number(row.get(k)) is not None:
                                detail[k[:-4] + '_deg'] = row[k] * 180 / math.pi
                        boundary = number(row.get('yaw_limit_rad'))
                        branches = [label for label, k in [('发布', 'yaw_published_error_rad'), ('未平滑', 'yaw_raw_error_rad')]
                                    if boundary is not None and number(row.get(k)) is not None and row[k] > boundary]
                        causes[-1]['advice'] = ('比较所选相邻/窗口两端位姿航向增量与原生源时间 IMU 机体系 z 角速度积分；'
                            '逐段积分不扣 ESKF 零偏。实际阈值已含累计绝对转角的比例项，单位为弧度；CAN 用于平移检查。'
                            + (' 超限分支：' + '、'.join(branches) + '。' if branches else ''))
                        if row.get('yaw_raw_independent') == 0:
                            causes[-1]['advice'] += ' 未平滑两端至少一端回退为发布位姿，不能视为独立分支证据。'
        if row.get('localization_consistency') == 2 and row.get('yaw_condition') != 2 and row.get('translation_condition') != 2:
            add('consistency_fail', '运动一致性检查失败，缺少平移/航向细分状态', ['localization_consistency'], '需要同次运行的细分判据或完整事件。')
        latched = (row.get('confirmed_failure') == 1 and row.get('localization_consistency') != 2
                   and uncertainty != 2 and translation_latch_attribution(row) is not True)
        if latched:
            add('latched_failure', '先前确认的失败尚未重新通过', ['confirmed_failure', 'localization_consistency', 'localization_uncertainty'], '向前检查首次 FAIL；UNKNOWN 不会清除已确认失败。')
        if not motion_unknown_advisory and not latched and row.get('localization_consistency') == 0 and row.get('unknown_tolerated') == 0 and row.get('optional_can_unavailable') == 0:
            add('consistency_unknown', '运动一致性证据不足，未满足 UNKNOWN 宽容条件',
                ['localization_consistency', 'yaw_condition', 'translation_condition', 'yaw_pass_age_sec',
                 'output_age_sec', 'imu_arrival_age_sec', 'imu_stamp_lag_sec', 'unknown_tolerated'],
                '检查 IMU 时间区间覆盖、时间戳跳变与输出间隔；当前 IMU 到达新鲜也不证明历史积分区间完整。')
            window = number(limits.get('motion_window_sec'))
            if window is not None:
                causes[-1]['evidence']['motion_window_sec'] = window
            if (str(row.get('yaw_pass_age_sec')) == 'inf' and uncertainty == 1 and
                    row.get('covariance_valid') == 1 and number(row.get('output_age_sec')) is not None):
                causes[-1]['advice'] = '尚无可用航向 PASS，核查是否处于运动评估窗口建立/重建阶段；也可能是 IMU 历史区间覆盖不足，不能仅凭当前新鲜判定根因。'
            grace = number(limits.get('consistency_unknown_grace_sec'))
            age = number(row.get('yaw_pass_age_sec'))
            if grace is not None and age is not None and age > grace:
                causes[-1]['title'] += f'；最近航向 PASS 已过去 {age:.6g}s > {grace:g}s'
            gap, imu_age = number(limits.get('max_input_gap_sec')), number(row.get('imu_arrival_age_sec'))
            if gap is not None and imu_age is not None and imu_age > gap:
                causes[-1]['title'] += f'；主 IMU 有效证据年龄 {imu_age:.6g}s > {gap:g}s'
        if str(row.get('output_age_sec')) == 'inf':
            for cause in causes:
                if cause['key'] in ('uncertainty_unknown', 'consistency_unknown'):
                    cause['phase'] = 'startup'
                    cause['title'] = '启动后尚无有效定位输出；' + cause['title']
                    cause['evidence']['output_age_sec'] = row['output_age_sec']
                    cause['advice'] = '先核对初始位姿、全局重定位候选拒绝原因及接受时间，再核对首个有效定位输出。'
        if motion_unknown_advisory and row.get('localization_consistency') == 0 and not causes:
            add('policy_state_incomplete', '新版记录为 4，但运动 UNKNOWN 本身不触发 4，缺少其他故障依据',
                ['localization_consistency', 'localization_uncertainty', 'confirmed_failure',
                 'output_stale', 'output_gate_open', 'latest_match_valid'],
                '核对完整 Safety 状态和运行合同；不能把 IMU/CAN 证据不足重新解释为已确认运动失败。', '证据不足')
    elif code == -9:
        for key, title in [('output_stale', '定位输出超时'), ('localization_lost', '定位输出门控关闭/定位丢失'), ('radar_all_failed', '所有必需雷达均不可用')]:
            if row.get(key) == 1:
                startup = key == 'output_stale' and str(row.get('output_age_sec')) == 'inf'
                if startup:
                    title = '启动后尚无有效定位输出，超过启动宽限期'
                add(key, title, [key, 'output_age_sec', 'imu_arrival_age_sec', 'can_arrival_age_sec',
                                'imu_stamp_lag_sec', 'can_stamp_lag_sec', 'match_stale', 'match_age_sec', 'lost_frames'],
                    '检查初始位姿及全局重定位接受时间。' if startup else '沿输入、处理队列、匹配、发布时间线检查最早异常。')
                causes[-1]['phase'] = 'startup' if startup else 'runtime'
                ages = [number(row.get(k)) for k in ('imu_arrival_age_sec', 'can_arrival_age_sec')]
                gap = number(limits.get('max_input_gap_sec'))
                if not startup and gap is not None and all(a is not None and a > gap for a in ages):
                    causes[-1]['advice'] = 'IMU 与 CAN 证据同时变旧；优先检查共享回调调度和输入链路，现有证据不能确定 DDS 或硬件根因。'
        if not causes and number(row.get('publish_end_age')) is not None and row['publish_end_age'] > 0.5:
            add('publish_gap', '同时观测到发布完成间隔增大', ['publish_end_age', 'publishing', 'imu_callback_age', 'lidar_callback_age', 'sensor_pending', 'localization_pending'], '需 Safety 详细判据确认 -9 分支；发布返回不等于 DDS 下游收到。', '相关线索')
    elif code == 2:
        mask = number(row.get('time_sync_fault_mask'))
        if mask:
            blocking = int(mask)
            if row.get('bounded_policy_enabled') == 1:
                blocking &= ~int(number(row.get('bounded_sync_warning_mask')) or 0)
            roles = [name for bit, name in enumerate(('front', 'rear', 'left', 'right')) if blocking & (1 << bit)]
            for role in roles:
                add('radar_time_sync', '雷达时间同步诊断未通过: ' + role,
                    ['time_sync_fault_mask', 'bounded_sync_warning_mask', 'bounded_policy_enabled', 'non_sync_fault', 'non_sync_all_pass'],
                    '查看对应雷达 diagnostic_state 的原生 DTC 和 PTP 证据；同步判据失败不等于偏差数值一定超限。')
                causes[-1]['device'] = role
        if row.get('non_sync_fault') == 1 or row.get('non_sync_all_pass') == 0:
            add('radar_other', '雷达非时间同步诊断失败或证据未齐', ['non_sync_fault', 'non_sync_all_pass'], '检查各必需雷达的状态与 HMS 证据。')
    if code in (2, 4, -9) and not causes:
        add('missing_details', '记录了故障码，但缺少判据字段，无法确定具体触发分支',
            ['raw_runstate', 'published_runstate', 'major_sigma', 'lateral_sigma', 'yaw_sigma_rad', 'covariance_valid'],
            '补充同次运行日志或升级后生成的完整事件；不能直接认定误报。', '证据不足')
    elif code is not None and code not in (0, 2, 4, -9):
        add('unknown_code', '发现未支持的 Safety 码，诊断规则需要同步', ['raw_runstate', 'published_runstate'],
            '检查运行库版本与故障码定义，并更新诊断规则；不能按正常状态处理。', '规则缺失')
    return causes


def bag_rows(path, byte_limit, warnings):
    """Fallback for bare bags. Filter diagnostic topics, never deserialize clouds."""
    result = []
    files = ([path] if path.is_file() and path.suffix in ('.mcap', '.db3') else
             list(path.glob('*.mcap')) + list(path.glob('*.db3')) if path.is_dir() else [])
    if not files:
        if path.is_dir() and (path / 'metadata.yaml').is_file():
            warnings.append('找到 rosbag 元数据但缺少 .mcap/.db3 数据文件，未打开存储插件。')
        return result
    if sum(p.stat().st_size for p in files) > byte_limit:
        warnings.append(f'裸 bag 大于 {byte_limit // MIB} MiB 扫描预算；未扫描。可用 --bag-mb 增大，或提供事件/运行目录。')
        return result
    try:
        import rosbag2_py
        from rclpy.serialization import deserialize_message
        from rosidl_runtime_py.utilities import get_message
    except ImportError as exc:
        warnings.append('裸 rosbag 需要 ROS 2 及消息环境；请使用 diagnose_localization.sh。' + str(exc))
        return result
    try:
        storage = 'sqlite3' if any(p.suffix == '.db3' for p in files) else 'mcap'
        reader = rosbag2_py.SequentialReader()
        reader.open(rosbag2_py.StorageOptions(uri=str(path), storage_id=storage), rosbag2_py.ConverterOptions('', ''))
        topics = {t.name: t.type for t in reader.get_all_topics_and_types()}
        selected = [t for t, typ in topics.items() if typ.endswith('/Safety')]
        if not selected:
            warnings.append('裸 bag 不包含 Safety 消息；无法重建原始故障判据。')
            return result
        reader.set_filter(rosbag2_py.StorageFilter(topics=selected))
        classes = {t: get_message(topics[t]) for t in selected}
        deadline = time.monotonic() + 15
        last = {}
        while reader.has_next():
            if time.monotonic() > deadline or len(result) >= 30000:
                warnings.append('裸 bag 达到 15 秒/30000 状态变化预算，结果不完整。')
                break
            topic, data, ns = reader.read_next()
            state = int(deserialize_message(data, classes[topic]).runstate)
            if last.get(topic) == state:
                continue
            last[topic] = state
            # The bag contains the reported code only; masked raw faults are unknowable.
            result.append(dict(raw_runstate=state, published_runstate=state, _time=wall_time(ns),
                               _wall_ns=int(ns), _source=f'{path}:{topic}@{ns}', _scope='裸 bag 上报码（原始码未知）'))
        warnings.append('裸 bag 的 Safety 只有上报码，不包含细分判据；关闭上报时不能据此推断原始故障。')
    except Exception as exc:
        warnings.append('rosbag 离线读取失败: ' + str(exc))
    return result


def cause_key(finding):
    return (finding['code'], finding['key'], finding.get('device'), finding.get('phase'))


def link_radar_input_evidence(rows, logdata):
    """给同次运行的事件时间线补充严格匹配的日志快照，不更改其故障字段。

    仅接受 50 ms 内且帧年龄/状态/恢复计数吻合的唯一 Safety 日志记录。
    日志年龄默认六位有效数字，比较只容忍该格式舍入；多候选不猜测。
    """
    from bisect import bisect_left, bisect_right
    candidates = sorted((r for r in logdata if r.get('radar_rx_schema') == 1 and
                         r.get('radar_rx_available') == 1 and row_ns(r) is not None), key=row_ns)
    times = [row_ns(r) for r in candidates]
    result = []
    state = ('policy_version', 'raw_runstate', 'lidar_frame_seen', 'lidar_frame_fault', 'lidar_frame_recovery_count')
    for row in rows:
        stamp, age = row_ns(row), number(row.get('lidar_frame_age_sec'))
        if row.get('raw_runstate') != 2 or row.get('radar_rx_schema') is not None or stamp is None or age is None or not math.isfinite(age):
            result.append(row)
            continue
        nearby = candidates[bisect_left(times, stamp - 50_000_000):bisect_right(times, stamp + 50_000_000)]
        matched = [r for r in nearby if all(k in row and k in r and row[k] == r[k] for k in state)
                   and number(r.get('lidar_frame_age_sec')) is not None
                   and math.isclose(age, number(r['lidar_frame_age_sec']), rel_tol=5e-6, abs_tol=5e-7)]
        if len(matched) == 1:
            source = matched[0]
            row = dict(row, **{k:v for k,v in source.items() if k.startswith('radar_rx_')})
            row.update(radar_rx_link_source=source.get('_source'), radar_rx_link_time=source.get('_time'),
                       radar_rx_link_offset_sec=(row_ns(source) - stamp) / 1e9)
        elif matched or nearby:
            row = dict(row, radar_rx_link_status='ambiguous' if matched else 'no_match',
                       radar_rx_link_candidates=len(matched or nearby))
        result.append(row)
    return result


def fault_episodes(rows, limits):
    """Keep every selected-predicate interval and device, including brief faults."""
    episodes, scopes = [], {}
    for row in rows:
        scopes.setdefault(row.get('_scope'), []).append(row)
    metrics = ('error_x', 'error_y', 'error_yaw_rad', 'output_age_sec',
               'imu_arrival_age_sec', 'major_sigma', 'lateral_sigma', 'yaw_sigma_rad')
    def score(finding):
        return max((abs(number(finding['evidence'].get(k)) or 0) for k in metrics), default=0)
    for scope_rows in scopes.values():
        active = {}
        previous = None
        for row in scope_rows:
            if previous and number(previous.get('sequence')) is not None and number(row.get('sequence')) is not None and row['sequence'] != previous['sequence'] + 1:
                for episode in active.values():
                    episode['state'] = 'observation_gap'
                active = {}
            previous = row
            current = {cause_key(f): f for f in classify(row, limits)}
            for key in list(active):
                if key not in current:
                    episode = active.pop(key)
                    episode['end_time'] = row.get('_time')
                    episode['end_source'] = row.get('_source')
                    episode['end_ns'] = row_ns(row)
                    episode['next_raw'] = row.get('raw_runstate')
                    episode['end_localization_lost'] = row.get('localization_lost')
                    episode['state'] = 'recovered' if row.get('raw_runstate') == 0 else 'predicate_changed'
                    if episode['start_ns'] is not None and episode['end_ns'] is not None:
                        episode['observed_duration_sec'] = max(0, (episode['end_ns'] - episode['start_ns']) / 1e9)
            for key, finding in current.items():
                if key not in active:
                    episode = dict(finding, samples=0, first_time=finding['time'],
                                   start_ns=row_ns(row), last_ns=row_ns(row), end_ns=None,
                                   end_time=None, state='open', onset_evidence=finding['evidence'],
                                   onset_source=finding['source'], onset_advice=finding['advice'],
                                   onset_title=finding.get('title'))
                    active[key] = episode
                    episodes.append(episode)
                episode = active[key]
                episode['samples'] += 1
                episode['last_time'] = finding['time']
                episode['last_ns'] = row_ns(row)
                # Preserve a representative worst sample, not a healthy-looking
                # last sample after input recovered but output is still stale.
                if score(finding) >= score(episode):
                    episode.update(finding)
    return episodes


def context_bounds(finding, rows):
    start = finding['start_ns']
    if start is None:
        return None, None
    end = finding.get('end_ns') or finding.get('last_ns') or start
    lower, upper = start - 2e9, end + 2e9
    previous = None
    for row in rows:
        stamp = row_ns(row)
        if stamp is None:
            continue
        gap = (previous is not None and number(previous.get('sequence')) is not None and
               number(row.get('sequence')) is not None and row['sequence'] != previous['sequence'] + 1)
        if number(row.get('raw_runstate')) == 0 or gap:
            if stamp < start or (gap and stamp == start):
                lower = max(lower, stamp)
            elif stamp >= start:
                upper = min(upper, (row_ns(previous) or start) if gap else stamp)
        previous = row
    return lower, upper


MATCH_REJECTION_TITLES = {
    'ndt_target_unavailable': 'NDT 目标地图不可用',
    'ndt_transform_nonfinite': 'NDT 变换包含非有限数值',
    'ndt_confidence_nonfinite': 'NDT 分数不是有限数值',
    'ndt_not_converged': 'NDT 未达到收敛条件',
    'ndt_numerical_failure': 'NDT 数值计算异常，已中止本次配准',
    'ndt_confidence_below_threshold': 'NDT 分数低于接受阈值',
    'ndt_rotation_invalid': '配准旋转无效',
    'raw_odometry_disagreement': '原始配准与激光里程计增量差超限',
    'map_bounds': '地图水平范围内点比例不足',
    'map_overlap': '静态地图重合率不足',
    'map_gravity': '地图重力方向一致性不足',
    'map_scan_unavailable': '地图检查缺少有效扫描',
    'map_odometry_unavailable': '地图检查缺少当前激光里程计位姿',
    'map_target_unavailable': '地图检查缺少静态地图',
    'map_index_unavailable': '地图检查缺少近邻索引',
    'map_no_valid_points': '地图检查没有有效评估点',
}


def matching_rejection(clue):
    values = fields(clue['text'])
    reason = values.get('rejection_reason')
    stamp = re.search(r'\bsensor_stamp_ns=(\d+)', clue['text'])
    score = re.search(r'\bscore:\s*([^\s,]+)', clue['text'])
    title = MATCH_REJECTION_TITLES.get(reason,
                '未记录具体拒绝码，不能仅凭迭代次数确认未收敛' if reason is None else '未识别拒绝码，保留原始记录')
    if reason == 'raw_odometry_disagreement' and values.get('raw_motion_rejected') in (0, 1):
        # 两项检查共用拒绝码。旧日志缺少标志时保留原有解释，不根据默认数值猜测。
        if values['raw_motion_rejected'] == 1:
            title = '以上次通过验收的原始地图位姿为基准，运动一致性检查未通过'
            error, limit = number(values.get('raw_motion_error_m')), number(values.get('raw_motion_limit_m'))
        else:
            title = '以上一帧输出为基准，原始配准与激光里程计增量不一致'
            error, limit = number(values.get('raw_odom_delta')), number(values.get('raw_odom_limit'))
        # 非有限输入也会触发保护，且误差可能仍为默认零值。
        if error is not None and limit is not None and error > limit > 0:
            title += f'（水平偏差 {error:g} m，限值 {limit:g} m）'
        else:
            title += '（日志数值不足以确认水平偏差超限）'
    if reason == 'map_overlap' and values.get('map_overlap_check_enabled') == 0:
        title = '证据矛盾：重合率检查已关闭，但记录的拒绝项仍为 map_overlap'
    return dict(reason_code=reason, title=title,
                time=clue['time'], wall_ns=clue.get('wall_ns'), source=clue.get('source'),
                sensor_stamp_ns=int(stamp[1]) if stamp else None,
                confidence=number(score[1]) if score else None,
                evidence={k: values[k] for k in ('registration_reason', 'min_confidence', 'iterations',
                          'ndt_metrics_available', 'ndt_converged', 'ndt_max_iterations', 'ndt_epsilon',
                          'ndt_budget_exhausted', 'ndt_numerical_failure', 'ndt_transform_finite', 'ndt_confidence_finite',
                          'ndt_point_limit', 'ndt_input_points', 'ndt_retry',
                          'raw_odom_valid', 'raw_odom_delta', 'raw_odom_limit',
                          'raw_motion_rejected', 'raw_motion_error_m', 'raw_motion_limit_m',
                          'consecutive_rejected_matches', 'lost_frame_threshold',
                          'map_checked', 'map_overlap_check_enabled', 'map_overlap', 'map_min_overlap',
                          'snapshot_recorder_present', 'snapshot_capture_admitted') if k in values},
                snapshots=[], relation='故障起点附近的实际匹配拒绝；不等于物理根因')


def match_snapshot_records(context, run, window=None):
    """Saved logs prove past completion; current files require same-run identity."""
    import match_failure_birdseye as bird
    meta = key_values(run / 'run_metadata.txt')
    identities = {str(run), meta.get('run_dir')}
    roots = [run / 'match_failures', run / 'results/match_failures', run.parent / 'match_failures']
    declared = meta.get('match_failure_dir')
    if declared and Path(declared).is_absolute(): roots.insert(0, Path(declared))
    roots = list(dict.fromkeys(roots))
    records, seen = [], set()
    for clue in context:
        if not has_event(clue['text'], 'MATCH_CAPTURE_SAVED'): continue
        found = re.search(r'\bsaved=("(?:\\.|[^"\\])*"|\S+)', clue['text'])
        stamp = re.search(r'\bsensor_stamp_ns=(\d+)', clue['text'])
        if not found or not stamp: continue
        try:
            saved = json.loads(found[1]) if found[1].startswith('"') else found[1].rstrip(',')
        except ValueError:
            continue
        name = saved.replace('\\', '/').rsplit('/', 1)[-1]
        identity = re.fullmatch(r'match_failure_(\d+)_(\d+)_(\d+)', name)
        if not identity: continue
        if window is not None and (not window or not window[0] <= int(identity[1]) <= window[1]): continue
        key = (saved, int(stamp[1]))
        if key in seen: continue
        seen.add(key)
        record = dict(saved_path=saved, sensor_stamp_ns=int(stamp[1]), capture_wall_ns=int(identity[1]),
                      pid=int(identity[2]), saved_log_time=clue['time'], source=clue['source'],
                      status_at_log='saved', current_status='not_found_here', current_path=None)
        for root in roots:
            candidate = root / name
            if not candidate.is_dir(): continue
            try:
                summary = bird.read_summary(candidate)
                if (summary.get('run_dir') not in identities or summary.get('pid') != record['pid'] or
                        summary.get('sensor_stamp_ns') != record['sensor_stamp_ns']):
                    record['current_status'] = 'identity_mismatch'
                    continue
                complete = all((candidate / f).is_file() for f in ('scan.bin', 'map_local.bin'))
                record.update(current_status='available' if complete else 'files_missing',
                              current_path=str(candidate), rejection_reason=summary.get('rejection_reason'))
                if complete: break
            except (OSError, ValueError, TypeError):
                record['current_status'] = 'unreadable_or_incomplete'
        records.append(record)
    return dict(records=records, retained_saved_logs=len(records),
                limitation='saved 日志表示当时已完成写入；当前只核对摘要身份和文件存在，未在此处复算点云校验和。入队不等于写入成功，外部目录未导出或当前不可访问也不代表当时未保存。')


def matching_summary(clue, matching, prefix='首次失锁前匹配记录'):
    values = fields(clue['text'])
    text = f'{prefix}: {clue["time"]}，map_checked={values.get("map_checked", "未知")}，map_overlap={values.get("map_overlap", "未知")}，raw_odom_valid={values.get("raw_odom_valid", "未知")}。'
    rejection = matching_rejection(clue)
    text += ' 拒绝判据: ' + rejection['title'] + ('（' + str(rejection['reason_code']) + '）' if rejection['reason_code'] else '') + '。'
    overlap_enabled = values.get('map_overlap_check_enabled')
    if overlap_enabled == 0:
        text += ' 地图重合率检查已关闭；重合率仅统计，不参与拒绝。'
    elif overlap_enabled == 1:
        text += ' 地图重合率检查已开启。'
    if values.get('ndt_metrics_available') == 1:
        text += (f' NDT 收敛={values.get("ndt_converged", "未知")}，迭代={values.get("iterations", "未知")}/'
                 f'{values.get("ndt_max_iterations", "未知")}，epsilon={values.get("ndt_epsilon", "未知")}；'
                 f'分数={rejection["confidence"]}，接受阈值={values.get("min_confidence", "未知")}。')
        if values.get('ndt_numerical_failure') == 1:
            text += ' 数值异常不属于迭代预算耗尽，不进入单帧上报容忍。'
        elif values.get('ndt_budget_exhausted') == 1:
            text += ' 已耗尽本次迭代预算，仍未达到收敛条件。'
    elif values.get('ndt_metrics_available') == 0:
        text += ' 本次未执行 NDT，不将默认的收敛标志解释为未收敛。'
    if values.get('snapshot_capture_admitted') == 1:
        text += ' 本帧快照已入队；是否完成写入须看 saved 记录或完整摘要。'
    elif values.get('snapshot_capture_admitted') == 0:
        text += ' 本帧未入队，不等于该故障段从未保存快照；检查采集器状态、同段抑制和预算。'
    points, overlap = number(values.get('map_points')), number(values.get('map_overlap'))
    if values.get('map_checked') != 1:
        return text + ' 地图一致性未确认执行，不判断其失败项。', False
    if points == 0:
        return text + ' 地图一致性有效评估点数为 0，未获得可用比例证据。', False
    if not (points is not None and points > 0) and not ('map_points' not in values and overlap is not None and overlap > 0):
        return text + ' 缺少有效评估点证据，不从默认比例归因。', False
    comparisons, failed, config_used = [], [], False
    for metric, limit in (('map_inside_xy', 'map_min_inside_xy'),
                          ('map_overlap', 'map_min_overlap'),
                          ('map_gravity_cos', 'map_min_gravity_cos')):
        if metric == 'map_overlap' and overlap_enabled == 0:
            continue
        value, threshold = number(values.get(metric)), number(values.get(limit))
        basis = '运行日志判据'
        if threshold is None and metric == 'map_overlap' and limit not in values:
            threshold = matching.get('map_min_overlap_ratio')
            limit = matching.get('overlap_key', limit)
            basis = '运行配置判据'
        minimum = -1 if metric == 'map_gravity_cos' else 0
        if value is None or threshold is None or not minimum <= threshold <= 1:
            continue
        config_used |= basis == '运行配置判据'
        relation = '<' if value < threshold else '>='
        comparisons.append(f'{basis}: {metric}={value:g} {relation} {limit}={threshold:g}')
        if value < threshold:
            failed.append(metric)
    if comparisons:
        text += ' ' + '；'.join(comparisons) + '。'
        text += ' 已证实未满足项: ' + '、'.join(failed) + '。' if failed else ' 已记录的这些判据未见超限；其他未记录条件不作判断。'
    text += ' 不据此推断车辆出图或其他物理原因。'
    return text, config_used


def priority_summary(findings, matching):
    """A short evidence chain; proximity never establishes a physical cause."""
    findings = [f for f in findings if f['scope'] == '运行日志（有界尾部）'] or findings
    summary = []
    def add(text, source):
        summary.append(dict(text=text, source=source))
    yaw_failures = [f for f in findings if f['key'] == 'yaw_condition' and f['evidence'].get('yaw_condition') == 2]
    if yaw_failures:
        last = max(yaw_failures, key=lambda f: f['start_ns'] or 0)
        error = number(last['evidence'].get('error_yaw_deg'))
        residual = f'{error:.6g}°' if error is not None else '未记录'
        recovery = ('已观测到原始码 0: ' + last['end_time']) if last.get('state') == 'recovered' else (
            '后续存在观测缺口，恢复时刻未知' if last.get('state') == 'observation_gap' else '未观测到本段恢复为 0')
        kind = '日志判据段' if last['scope'] == '运行日志（有界尾部）' else '判据段'
        add(f'航向运动一致性 FAIL: 已读取 {len(yaw_failures)} 个{kind}（不等于物理故障次数）；'
            f'最近段 {last["first_time"]}，残差 {residual}（样例 {last["time"]}）；{recovery}。', last['source'])
    startup = next((f for f in findings if f.get('phase') == 'startup'), None)
    modern_states = [f for f in findings if f['key'] in ('output_stale_degraded', 'match_stale_degraded',
                    'match_rejected_unconfirmed', 'confirmed_tracking_lost', 'frame_supply')]
    for key in dict.fromkeys(f['key'] for f in modern_states):
        latest_state = max((f for f in modern_states if f['key'] == key), key=lambda f: f.get('start_ns') or 0)
        add(f'新版判据 [{latest_state["code"]}]: {latest_state["title"]}；最近段 {latest_state["first_time"]}。', latest_state['onset_source'])
        clue = next((c for c in latest_state.get('onset_context', []) if has_event(c['text'], 'LOC_MATCH_FAILED')), None)
        if clue:
            text, config_used = matching_summary(clue, matching, '该判据起点附近匹配记录')
            add(text, clue['source'] + ('；配置: ' + matching['source'] if config_used else ''))
    severe = [f for f in findings if f['code'] == -9 and f['start_ns'] is not None]
    if severe:
        first_severe = min(severe, key=lambda f: f['start_ns'])
        initial = [f['title'] for f in severe if f['start_ns'] == first_severe['start_ns']]
        add(f'首次已观测 -9: {first_severe["first_time"]}；当时判据: {"、".join(initial)}。', first_severe['onset_source'])
        seen_queue = set()
        for finding in sorted(severe, key=lambda f: f['start_ns']):
            queue = next((c for c in finding.get('onset_context', []) if has_event(c['text'], 'LOC_SENSOR_QUEUE_LAG')), None)
            if queue is None or queue['source'] in seen_queue:
                continue
            lag = re.search(r'sensor queue lag reached\s+([\d.eE+-]+)\s+sec', queue['text'])
            lag_sec = number(fields(queue['text']).get('lag_sec'))
            if lag_sec is None and lag:
                lag_sec = number(lag[1])
            if lag_sec is None:
                continue
            seen_queue.add(queue['source'])
            text = (f'与 -9 起点 {finding["first_time"]} 相近的处理链线索: {queue["time"]} '
                    f'处理进度落后 {lag_sec:g}s（最新入队与最新处理的传感器时间差）。')
            source = queue['source']
            stale = next((c for c in finding.get('onset_context', []) if has_event(c['text'], 'LIO_STALE_CORRECTION_DROPPED')), None)
            if stale:
                values = fields(stale['text'])
                text += (f' {stale["time"]} 过期 LIO 校正被丢弃，age={values.get("age", "未知")}s，'
                         f'hard_deadline={values.get("hard_deadline", "未知")}s。')
                source += '；' + stale['source']
            text += ' 这是时间相近的相关证据，不证明最早物理根因；不能据此断定 CPU 阻塞、DDS 故障或全部雷达硬件故障。'
            add(text, source)
    losses = [f for f in findings if f['key'] == 'localization_lost' and f['start_ns'] is not None]
    if losses:
        first = min(losses, key=lambda f: f['start_ns'])
        add(f'首次已观测门控关闭: {first["first_time"]}，localization_lost=1；'
            f'output_age_sec={first["onset_evidence"].get("output_age_sec", "未知")}。', first['onset_source'])
        clue = next((c for c in first.get('onset_context', []) if has_event(c['text'], 'LOC_MATCH_FAILED')), None)
        if clue:
            text, config_used = matching_summary(clue, matching)
            add(text, clue['source'] + ('；配置: ' + matching['source'] if config_used else ''))
        longest = max(losses, key=lambda f: (f.get('end_ns') or f.get('last_ns') or f['start_ns']) - f['start_ns'])
        if longest is not first:
            next_raw = number(longest.get('next_raw'))
            if longest.get('state') == 'recovered':
                state = '门控关闭判据已解除，且同条记录原始码为 0'
            elif longest.get('state') == 'predicate_changed':
                cleared = (longest.get('end_localization_lost') == 0 or next_raw in (0, 2, 4))
                state = ('门控关闭判据已解除' if cleared else '门控关闭判据不再出现，解除状态缺字段确认')
                state += f'；该时刻原始码仍为 {next_raw:g}' if next_raw is not None else '；该时刻原始码未知'
            elif longest.get('state') == 'observation_gap':
                state = '后续存在观测缺口，门控判据解除时刻未知'
            else:
                state = '截至该段末保留记录，尚未观测到门控关闭判据解除'
            recovery = [f for f in findings if f.get('state') == 'recovered' and f.get('end_ns') is not None and
                        f['end_ns'] >= (longest.get('end_ns') or longest.get('last_ns') or longest['start_ns'])]
            if longest.get('state') != 'recovered' and recovery:
                state += '；后续已观测到原始码 0: ' + min(recovery, key=lambda f: f['end_ns'])['end_time']
            add(f'最长已观测门控关闭段: {longest["first_time"]} → {longest.get("end_time") or longest.get("last_time")}；{state}。', longest['onset_source'])
        for marker, title in (('SOLID_KISS_REJECT', '该段最近保留的重定位拒绝'), ('LOC_RELOCALIZATION_ACCEPTED', '该段重定位接受')):
            clue = next((c for c in reversed(longest.get('context', [])) if has_event(c['text'], marker)), None)
            if clue:
                values = fields(clue['text'])
                detail = ', '.join(f'{k}={values[k]}' for k in ('candidate', 'inliers', 'reason', 'overlap') if k in values)
                add(f'{title}: {clue["time"]}，{detail}。', clue['source'])
    sync = [f for f in findings if f['code'] == 2 and f['key'] == 'radar_time_sync']
    for role in sorted({f.get('device', '未知') for f in sync}):
        episodes = [f for f in sync if f.get('device', '未知') == role]
        last = max(episodes, key=lambda f: f['start_ns'] or 0)
        if last.get('state') == 'recovered':
            ending = '已观测到原始码 0: ' + last['end_time']
        elif last.get('state') == 'predicate_changed':
            ending = '同步判据段结束: ' + last['end_time'] + '；当时未恢复为原始码 0'
        elif last.get('state') == 'observation_gap':
            ending = '后续存在观测缺口，恢复时刻未知'
        else:
            ending = '尚未观测到该段恢复'
        add(f'雷达同步故障 2: {role}，已读取 {len(episodes)} 个判据段；最近段 {last["first_time"]}；{ending}。', last['onset_source'])
    if startup:
        add(f'启动无有效定位输出: {startup["first_time"]} → {startup.get("end_time") or "尚未见结束"}。', startup['onset_source'])
    motion = [f for f in findings if f['key'] == 'consistency_unknown' and
              number(f['onset_evidence'].get('output_age_sec')) is not None and
              str(f['onset_evidence'].get('yaw_pass_age_sec')) == 'inf']
    if motion:
        last = max(motion, key=lambda f: f['start_ns'] or 0)
        ending = (' → ' + last['end_time'] + ' 已观测到原始码 0') if last.get('state') == 'recovered' else '；未据此确认恢复'
        add(f'有定位输出后的运动证据 UNKNOWN: {last["first_time"]}{ending}；尚无可用航向 PASS，窗口建立/重建与历史 IMU 覆盖仍需区分。', last['onset_source'])
    return summary


def capture_windows(path, run, process, summary, rows, warnings):
    """Summary envelopes show possible coverage, never message completeness."""
    candidates = [path] if summary else []
    if process:
        root = Path(process['archive']) if process.get('archive') else run / 'results/incidents'
        candidates += [p for p in events_in(root) if same_run(p, run, process['pid'])]
    elif not summary and run.is_dir():
        candidates += [p for root in (run / 'results/incidents', run.parent / 'incidents')
                       for p in events_in(root) if same_run(p, run)]
    candidates = list(dict.fromkeys(candidates))
    if len(candidates) > 256:
        candidates = sorted(candidates, key=stamp, reverse=True)[:256]
        warnings.append('保留事件超过 256 个，仅核查最近 256 个摘要的覆盖范围。')
    windows = []
    for event in candidates:
        s = summary if event == path else summary_at(event)
        trigger = number(s.get('trigger_wall_ns'))
        if trigger is None:
            continue
        # Diagnose the overlap using the recorded Safety stream, not a cloud
        # stream whose range may be longer while diagnostics were omitted.
        ranges = [(stream.get('first_relative_sec'), stream.get('last_relative_sec'))
                  for stream in s.get('streams', [])
                  if str(stream.get('type', '')).endswith('/Safety') and stream.get('written', 0)]
        for first, last in ranges:
            if number(first) is not None and number(last) is not None:
                windows.append(dict(path=str(event), start_ns=int(trigger + float(first) * 1e9),
                                    end_ns=int(trigger + float(last) * 1e9), status=s.get('status'),
                                    evidence='Safety 首末记录范围，中间完整性未验证'))
        if event == path and rows:
            times = [row_ns(r) for r in rows if row_ns(r) is not None]
            if times:
                windows.append(dict(path=str(event), start_ns=min(times), end_ns=max(times),
                                    status=s.get('status'), evidence='时间线首末记录范围，中间完整性未验证'))
    return windows


def match_failure_collector(report):
    """Only a live process can authorize reading its current collector status."""
    process = report.get('process')
    if not process or report.get('evidence_scope') in ('explicit', 'historical'):
        return dict(status='not_requested', message='历史/指定包未拼接当前采集器状态。')
    run = Path(process['run'])
    roots = [run / 'match_failures', run / 'results/match_failures', run.parent / 'match_failures']
    declared_root = key_values(run / 'run_metadata.txt').get('match_failure_dir')
    if declared_root:
        roots.insert(0, Path(declared_root))
    if process.get('match_failure_root'):
        roots.insert(0, Path(process['match_failure_root']))
    for root in dict.fromkeys(roots):
        path = root / 'collector_status.json'
        if root.is_symlink() or path.is_symlink() or not path.is_file():
            continue
        try:
            if path.stat().st_size > MIB:
                continue
            value = json.loads(read_text(path))
            if not isinstance(value, dict) or value.get('schema') not in (1, 2) or value.get('kind') != 'lightning_match_failure_collector':
                continue
            if value.get('pid') != process['pid'] or not value.get('run_dir') or Path(value['run_dir']).resolve() != run.resolve():
                continue
            if int(value.get('session_start_wall_ns', 0)) < process.get('start_wall_ns', 0):
                continue
            counters = {}
            for key in ('received', 'admitted', 'saved', 'suppressed', 'dropped_busy', 'dropped_queue',
                        'dropped_oversize', 'rejected_disk', 'rejected_map', 'writer_errors'):
                count = number(value.get(key))
                if count is not None and count >= 0:
                    counters[key] = int(count)
            age = (time.time_ns() - path.stat().st_mtime_ns) / 1e9
            latest = value.get('latest_observation', {})
            latest = {k: latest[k] for k in ('wall_ns', 'sensor_stamp_ns', 'phase', 'stage', 'rejection_reason',
                      'candidate_available', 'candidate_id', 'retrieval_score', 'map_evaluated', 'map_overlap') if k in latest} if isinstance(latest, dict) else {}
            episode = value.get('episode', {})
            episode = {k: episode[k] for k in ('id', 'admitted', 'limit', 'suppressed_at_limit') if k in episode} if isinstance(episode, dict) else {}
            json.dumps([latest, episode], allow_nan=False)
            return dict(status='observed', source=str(path), running=value.get('running') is True,
                        status_age_sec=round(age, 3), fresh=0 <= age <= 10, counters=counters,
                        last_error=str(value.get('last_error', ''))[:1024],
                        protection_days=number(value.get('protection_days')), disk_mb=number(value.get('disk_mb')),
                        latest_observation=latest, episode=episode,
                        limitation='采集器进程累计计数，不代表所选快照损坏；rejected_disk 含配额/剩余空间不足。')
        except (OSError, ValueError, TypeError, OverflowError):
            continue
    # This is a declared setting, not a claim that a missing writer is healthy.
    config = Path(process.get('config') or run / 'config.yaml')
    try:
        section = False
        level = None
        for line in read_text(config).splitlines():
            stripped = line.strip()
            indent = len(line) - len(line.lstrip())
            if stripped == 'match_failure_capture:':
                section, level = True, indent
                continue
            if section and stripped and not stripped.startswith('#') and indent <= level:
                section = False
            if section and re.fullmatch(r'enabled:\s*(false|False|FALSE|0)(\s*#.*)?', stripped):
                return dict(status='configured_disabled', source=str(config), message='运行配置快照关闭了失败匹配采集；未找到同次采集器状态。')
    except OSError:
        pass
    return dict(status='unavailable', message='未找到与当前运行/PID/启动时间匹配的采集器状态，无法确认是否启用或写入成功。')


def match_failure_image(report, explicit=None, output_dir=None, enabled=True):
    result = _match_failure_image(report, explicit, output_dir, enabled)
    if not enabled and result.get('status') == 'not_found':
        result.update(status='disabled', message='已跳过失败匹配俯视图；' + result.get('message', ''))
    result['collector'] = match_failure_collector(report)
    return result


def _match_failure_image(report, explicit=None, output_dir=None, enabled=True):
    """Select one complete, same-run frame; rendering is bounded and optional."""
    import match_failure_birdseye as bird
    chosen = Path(report['selected']) if report.get('selected') else None
    process = report.get('process')
    run = Path(report.get('resolved_run') or process.get('run')) if (report.get('resolved_run') or process) else None
    direct = Path(explicit).expanduser() if explicit else chosen
    if direct and direct.name == 'summary.json':
        direct = direct.parent
    evidence = None
    selection = 'explicit_frame' if explicit else 'selected_frame'
    if direct and bird.is_evidence(direct):
        evidence = direct
    elif explicit:
        return dict(status='unavailable', message='指定路径不是完整的失败匹配证据包: ' + str(direct))
    elif run:
        # A copied run can retain its original absolute identity in metadata.
        # Never associate merely by directory basename or reused PID.
        run_meta = key_values(run / 'run_metadata.txt')
        identities = {str(run.resolve())}
        if run_meta.get('run_dir'):
            identities.add(str(Path(run_meta['run_dir']).resolve()))
        window = None
        if chosen and chosen != run and not process:
            windows = [w for w in report.get('capture_windows', []) if Path(w['path']).resolve() == chosen.resolve()]
            if not windows:
                return dict(status='unavailable', message='指定事件缺少时间范围，未使用同次运行其他时刻的匹配图。')
            window = (min(w['start_ns'] for w in windows), max(w['end_ns'] for w in windows))
        roots = [run / 'match_failures', run / 'results/match_failures', run.parent / 'match_failures']
        if run_meta.get('match_failure_dir'):
            roots.insert(0, Path(run_meta['match_failure_dir']))
        if chosen and chosen != run:
            roots.insert(0, chosen / 'match_failures')
        if process and process.get('match_failure_root'):
            roots.insert(0, Path(process['match_failure_root']))
        candidates, checked, invalid = [], 0, 0
        for root in dict.fromkeys(roots):
            if not root.is_dir() or root.is_symlink():
                continue
            # Names contain creation timestamps; cap discovery before reading
            # JSON, and report truncation instead of silently claiming coverage.
            directories = sorted((p for p in root.iterdir() if p.is_dir() and not p.is_symlink()),
                                 key=lambda p: p.name, reverse=True)
            for item in directories[:bird.MAX_CANDIDATES - checked]:
                checked += 1
                try:
                    summary = bird.read_summary(item)
                    if summary.get('synthetic_fixture') is True:
                        continue
                    if not summary.get('run_dir') or str(Path(summary['run_dir']).resolve()) not in identities:
                        continue
                    wall = int(summary['wall_ns'])
                    if process and (summary.get('pid') != process['pid'] or wall < process.get('start_wall_ns', 0)):
                        continue
                    if window and not window[0] <= wall <= window[1]:
                        continue
                    candidates.append((wall, item))
                except (OSError, ValueError, TypeError, KeyError):
                    invalid += 1
            if checked >= bird.MAX_CANDIDATES:
                break
        if candidates:
            _, evidence = max(candidates, key=lambda pair: pair[0])
            selection = 'latest_same_run_frame_in_event' if window else 'latest_same_run_frame'
        else:
            return dict(status='not_found', checked=checked, unreadable_or_incomplete=invalid,
                        discovery_limited=checked >= bird.MAX_CANDIDATES,
                        message='未找到所选运行/事件范围内完整的失败匹配点云证据；日志和轨迹不能重建当时动态物体。')
    if evidence is None:
        return dict(status='not_found', message='没有可关联的失败匹配证据。')
    try:
        evidence_summary = bird.read_summary(evidence)
    except (OSError, ValueError, TypeError) as exc:
        return dict(status='unavailable', evidence=str(evidence), message='所选失败快照已不可读，文字诊断继续: ' + str(exc))
    failure_observation = {k: evidence_summary.get(k) for k in
        ('phase', 'stage', 'reason', 'rejection_reason', 'candidate_available', 'candidate_id',
         'retrieval_score', 'refinement_backend', 'registration', 'criterion', 'query', 'plane_icp', 'episode', 'wall_ns', 'sensor_stamp_ns')}
    failure_observation['phase'] = evidence_summary.get('phase', 'tracking')
    failure_observation['stage'] = evidence_summary.get('stage', 'tracking_acceptance')
    if not enabled:
        return dict(status='disabled', evidence=str(evidence), selection=selection,
                    failure_observation=failure_observation, message='已读取快照摘要，跳过俯视图绘制。')
    # Avoid user-site NumPy shadowing the distro SciPy/matplotlib ABI on Orin.
    command = [sys.executable, '-s', str(Path(__file__).with_name('match_failure_birdseye.py')), str(evidence)]
    if output_dir:
        command += ['--output-dir', str(output_dir)]
    environment = dict(os.environ)
    environment.update(PYTHONNOUSERSITE='1', PYTHONIOENCODING='utf-8', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1')
    try:
        completed = subprocess.run(command, capture_output=True, text=True, encoding='utf-8', errors='replace',
                                   timeout=30, env=environment)
        if len(completed.stdout) > MIB:
            raise ValueError('绘图返回内容超过限制')
        result = json.loads(completed.stdout)
        if not isinstance(result, dict) or result.get('status') not in ('generated', 'cached', 'unavailable', 'dependency_missing'):
            raise ValueError('绘图返回格式无效')
        result['selection'] = selection
        result['failure_observation'] = failure_observation
        return result
    except subprocess.TimeoutExpired:
        return dict(status='timeout', evidence=str(evidence), failure_observation=failure_observation,
                    message='俯视图计算超过 30 秒，已终止绘图；故障诊断结果保留。')
    except (OSError, ValueError, TypeError) as exc:
        return dict(status='unavailable', evidence=str(evidence), failure_observation=failure_observation,
                    message='俯视图生成失败，诊断继续: ' + str(exc))


def runtime_contract(logged_limits, warnings):
    built = logged_limits.get('_build', {})
    try:
        expected = json.loads(read_text(CONTRACT_PATH))['contract_id']
    except (OSError, ValueError, KeyError):
        expected = None
        warnings.append('诊断合同文件缺失或无效，无法检查脚本与运行库的兼容性。')
    if not built:
        status = 'unverified'
        warnings.append('运行日志没有编译版本标记，无法确认新采集修复已生效；run_metadata 的 git_commit 只代表启动时源码。')
    elif expected is None or built.get('contract_id') != expected or number(built.get('schema')) != 2:
        status = 'mismatch'
        warnings.append('运行库与脚本的诊断合同不匹配；结果按现有字段解释，不能视为最新版完整验收。')
    else:
        status = 'matched'
    return dict(status=status, expected_contract=expected, compiled=built)


def relocalization_acceptance_report(context):
    """确认与暂缓只按显式记录解释，不把候选收敛当作接受或位姿真值。"""
    codes = ('LOC_RELOCALIZATION_DECISION_DEFERRED', 'LOC_RELOCALIZATION_CONFIRMATION_RESET',
             'LOC_RELOCALIZATION_TRUNCATED', 'LOC_RELOCALIZATION_HYPOTHESIS', 'LOC_RELOCALIZATION_COMPARISON',
             'LOC_RELOCALIZATION_CONFIRMING', 'LOC_RELOCALIZATION_ACCEPTED',
             'LOC_RELOCALIZATION_WORKER_FAILED', 'LOC_RELOCALIZATION_WORKER_START',
             'LOC_RELOCALIZATION_WORKER_READY', 'LOC_RELOCALIZATION_ODOMETRY_VETO')
    records = []
    for clue in context:
        text = clue.get('text', '')
        event = next((c for c in codes if has_event(text, c)), None)
        if event is None: continue
        values = dict(re.findall(r'([A-Za-z_]\w*)=([^\s,]+)', text))
        reason = values.get('reason') or values.get('relocalization_reason')
        if event == 'LOC_RELOCALIZATION_ODOMETRY_VETO' and not reason:
            reason = 'lio_motion_conflict'
        records.append(dict(time=clue.get('time'), source=clue.get('source'), event=event, reason=reason,
                            candidate_source=values.get('source'),
                            confirmation_source=values.get('confirmation_source'),
                            accepted=event == 'LOC_RELOCALIZATION_ACCEPTED',
                            values={k: number(values.get(k)) for k in
                                    ('candidate', 'confirmations', 'distinct_passed', 'selected', 'truncated',
                                     'fresh_candidates', 'precheck_overlap', 'overlap', 'age_sec', 'confirmation_age_sec',
                                     'attempt_ms', 'refinement_ms', 'budget_deferred',
                                     'age_s', 'path_m', 'xy_m', 'rotation_deg', 'max_xy_m', 'max_rotation_deg',
                                     'retained_hypotheses', 'pending_confirmations', 'region_exclusions',
                                     'motion_available', 'motion_rejected', 'unresolved', 'rival', 'sectors',
                                     'region_wins', 'region_losses', 'regional_margin', 'overlap_gap',
                                     'regional_excluded', 'unreachable', 'support_mask', 'win_mask', 'lidar_mask')}))
    vetoes = [r for r in records if r['event'] == 'LOC_RELOCALIZATION_ODOMETRY_VETO']
    return dict(records=records[-20:], latest=records[-1] if records else None,
                latest_odometry_veto=vetoes[-1] if vetoes else None,
                retained_counts=dict(Counter(r['reason'] or r['event'] for r in records)),
                limitation='只统计保留日志。新检索支持不等于外部真值；推进假设不是新检索。暂缓接受不等于跟踪故障。')


def static_hold_report(context):
    """仅解释已记录的状态切换，不从旧日志推断新守卫已启用。"""
    records = []
    for clue in context:
        text = clue.get('text', '')
        entering = has_event(text, 'LOC_STATIC_HOLD_ENTER')
        if not entering and not has_event(text, 'LOC_STATIC_HOLD_EXIT'):
            continue
        values = dict(re.findall(r'([A-Za-z_]\w*)=([^\s,]+)', text))
        records.append(dict(time=clue.get('time'), source=clue.get('source'),
                            entering=entering, reason=values.get('reason', 'unrecorded'),
                            evidence={key: number(values.get(key)) for key in
                                ('timestamp', 'bias_valid', 'guard_angle_deg', 'guard_distance_m',
                                 'lio_age', 'loc_age', 'lio_speed', 'dwell_sec', 'lio_updates',
                                 'lio_speed_median')}))
    return dict(records=records[-12:], retained_log_count=len(records),
                latest=records[-1] if records else None,
                limitation='只覆盖已读取日志中的切换；没有切换记录不能证明全程静止或无运动误保持。')


def overlap_observation_report(startup, context, run, process):
    """独立观察证据；不加入任何故障判据或次数。"""
    policy_row = {'map_overlap_check_enabled': startup.get('tracking_map_overlap_check_enabled')}
    state = describe_overlap(policy_row)['gate']
    policy = dict(map_overlap_check_enabled={'enabled': True, 'disabled': False}.get(state),
                  map_min_overlap_ratio=number(startup.get('map_min_overlap')),
                  map_consistency_enabled=startup.get('map_consistency_enabled'), source='startup_log' if startup else 'unknown')
    # 只从该运行的启动日志取值；历史记录缺失时保持未知，不读取新默认值补齐。
    for key in ('tracking_map_max_gravity_angle_deg', 'tracking_map_min_gravity_cos',
                'initialization_map_min_gravity_cos', 'relocalization_map_min_gravity_cos'):
        policy[key] = number(startup.get(key))
    records = []
    for clue in context:
        if not has_event(clue['text'], 'LOC_TRACKING_LOW_OVERLAP'):
            continue
        # 新观察字段保留原始字符串，避免大计数器经过浮点转换丢失精度。
        row = dict(re.findall(r'([A-Za-z_]\w*)=([^\s,]+)', clue['text']))
        records.append(dict(time=clue.get('time'), source=clue.get('source'), evidence=describe_overlap(row)))
    collector = {'status': 'unavailable', 'counters': {}}
    roots = [run / 'overlap_observations']
    if process and process.get('match_failure_root'):
        roots.insert(0, Path(process['match_failure_root']).parent / 'overlap_observations')
    for root in roots:
        path = root / 'collector_status.json'
        try:
            if not path.is_file() or path.stat().st_size > MIB:
                continue
            value = json.loads(read_text(path))
            if value.get('kind') != 'tracking_overlap_observation_collector' or value.get('schema') != 1:
                continue
            if process and value.get('pid') != process.get('pid'):
                continue
            keys = ('received','admitted','saved','suppressed','dropped_busy','dropped_queue',
                    'dropped_oversize','rejected_disk','rejected_map','writer_errors')
            counters = {k: value[k] for k in keys if type(value.get(k)) is int and value[k] >= 0}
            collector = dict(status='available', source=str(path), running=value.get('running'),
                             counters=counters, disk_mb=value.get('disk_mb'), latest=value.get('latest_observation'))
            break
        except (OSError, ValueError, TypeError):
            continue
    return dict(policy=policy, latest=records[-1] if records else None, records=records[-12:],
                retained_log_count=len(records), collector=collector,
                limitation='观察行已限频，不是逐帧记录；未保存数和写入丢弃数需要一并查看。无观察日志不等于已证明重合率正常。')


def analyze(path, process, selection, warnings, log_mb=32, bag_mb=128):
    warnings = list(warnings)
    summary = summary_at(path) if path.is_dir() else {}
    meta = key_values(path / 'run_metadata.txt') if path.is_dir() else {}
    run = path
    if process:
        run = Path(process['run'])
    elif not is_run_directory(path) and (meta.get('run_dir') or summary.get('kind') == 'lightning_match_failure' and summary.get('run_dir')):
        declared_run = meta.get('run_dir') or summary['run_dir']
        original = Path(declared_run)
        # A self-contained copied package keeps the original full identity in metadata.
        normalize = lambda value: str(value).replace('\\', '/').rstrip('/')
        enclosing = next((p for p in path.parents if is_run_directory(p) and
                          normalize(key_values(p / 'run_metadata.txt').get('run_dir') or p.resolve()) ==
                          normalize(declared_run)), None)
        relocated = path.parent.parent / original.name
        run = enclosing or (relocated if (relocated / 'logs/run_loc_online.stderr.log').is_file() else original)
    config = path / 'config.yaml' if path.is_dir() else path.parent / 'config.yaml'
    launch_findings = launch_failures(run, warnings) if run == path and not summary else []
    limits = thresholds(config)
    matching = matching_thresholds(config)
    log = process.get('log') if process else str(run / 'logs/run_loc_online.stderr.log')
    try:
        reference = dt.datetime.fromisoformat(meta['started_at'])
    except (KeyError, ValueError):
        reference = dt.datetime.fromtimestamp(int(summary.get('trigger_wall_ns', time.time_ns())) / 1e9).astimezone()
    rows = timeline_rows(path / 'timeline.csv', warnings) if path.is_dir() else []
    protection_window = None
    protection_scope = '已扫描运行日志（有界尾部，不代表整个运行）'
    if not process and path.is_dir() and ((path / 'summary.json').is_file() or (path / 'timeline.csv').is_file()):
        times = [row_ns(r) for r in rows if row_ns(r) is not None]
        protection_window = (min(times), max(times)) if times else ()
        protection_scope = '指定事件时间线首末范围内已扫描日志（不扩展窗口）'
        if not times:
            warnings.append('缺少指定事件时间线范围，未统计运行保护线索；不使用窗口外日志补充次数。')
    context, protections = [], {}
    input_timing = dict(observed_records=0, streams={}, events=[], counts={}, truncated_events=0, lost_by_topic={},
                        last_event_sequence={}, event_sequence_gaps={})
    logdata, logged_limits = log_rows(log, int(log_mb * MIB), warnings, reference, context,
                                      protections, protection_window, input_timing)
    for key in ('imu_qos', 'wheel_speed_qos', 'lidar_qos'):
        if '_' + key in logged_limits:
            input_timing[key] = logged_limits['_' + key]
    input_timing['status'] = 'available' if input_timing['observed_records'] else 'unavailable'
    input_timing['limitation'] = '观察点为本进程订阅回调；源时间缺口不等于已证实硬件停发，单调时钟不跨进程比较，墙钟事件时间按排出延迟估算。'
    if input_timing['lost_by_topic'] or input_timing['truncated_events'] or input_timing['event_sequence_gaps']:
        warnings.append('输入时序异常缓存或诊断保留列表存在丢弃，缺口内不能保证覆盖全部异常，见 input_timing。')
    if not limits:
        limits = {k: v for k, v in logged_limits.items() if k in LIMITS}
        warnings.append('缺少配置快照，使用能找到的运行配置日志；未知阈值不作超限判断。')
    else:
        runtime_limits = {k: v for k, v in logged_limits.items() if k in LIMITS}
        if any(key in limits and limits[key] != value for key, value in runtime_limits.items()):
            warnings.append('配置快照与运行时阈值记录有差异；已优先采用本次运行日志中明确记录的生效值。')
        limits.update(runtime_limits)
    build = runtime_contract(logged_limits, warnings)
    compute_profile = compute_profile_report.inspect(run, live=bool(process))
    if compute_profile['enabled'] and compute_profile['status'] in ('missing', 'incomplete', 'unverified'):
        warnings.append('逐帧性能证据缺失、不完整或尚未校验；不能据此排除未记录阶段的问题。请检查 ' +
                        str(run / compute_profile['path']) + ' 和 results/compute_profile_status.json。')
    if rows and not all(k in rows[-1] for k in ('translation_condition', 'yaw_condition', 'output_stale', 'time_sync_fault_mask')):
        warnings.append('事件时间线是旧格式或缺少细分字段；需同次运行日志补充，不能仅凭包头源码版本认定已升级。')
    if summary and not process:
        times = [number(r.get('wall_ns')) for r in rows if number(r.get('wall_ns')) is not None]
        if times:
            logdata = [r for r in logdata if min(times) - 1e9 <= r.get('_wall_ns', -1) <= max(times) + 1e9]
        else:
            logdata = []
        if not logdata:
            warnings.append('未找到与指定事件时间窗口对应的详细运行日志；只使用包内证据。')
    if (not rows and not logdata and not launch_findings and
            summary.get('kind') != 'lightning_match_failure'):
        rows = bag_rows(path, int(bag_mb * MIB), warnings)
    if summary:
        if summary.get('status') != 'complete':
            warnings.append('事件状态 ' + str(summary.get('status')) + '；采集中/采集缺失不等于算法故障。')
        if summary.get('error'):
            warnings.append('采集错误: ' + summary['error'])
        if summary.get('disk_limited') is True:
            warnings.append('事件采集受目录配额或磁盘余量限制，缺失消息不能作为传感器断流的证据。')
        if summary.get('capture_loss_seen'):
            warnings.append('capture_loss_seen 是进程累计采集丢弃标记，不等于本事件全部丢失。')
        if 'startup_without_output' in summary.get('reasons', []):
            ages = [number(r.get('publish_end_age')) for r in rows]
            if any(a is not None and a >= 0 for a in ages):
                warnings.append('startup_without_output 与窗口内已有发布完成记录并存；旧版并发时间采样可误触发此标签，不能据此认定启动无输出。')
        if process:
            warnings.append('同时显示本事件和当前运行日志尾部的故障；日志中的较早故障不一定属于此事件，见每项时间与来源。')
    rows = link_radar_input_evidence(rows, logdata)
    findings = fault_episodes(rows + logdata, limits)
    snapshots = match_snapshot_records(context, run, protection_window)
    for finding in findings:
        start, end = finding.get('start_ns'), finding.get('end_ns') or finding.get('last_ns')
        finding['input_timing_evidence'] = [event for event in input_timing['events']
            if event['category'] != 'start' and start is not None and end is not None and
            event.get('observed_wall_ns') is not None and start - int(1e9) <= event['observed_wall_ns'] <= end + int(1e9)]
    scope_rows = {}
    for row in rows + logdata:
        scope_rows.setdefault(row.get('_scope'), []).append(row)
    windows = capture_windows(path, run, process, summary, rows, warnings)
    for finding in findings:
        start = finding['start_ns']
        finding['event_paths'] = sorted(set(w['path'] for w in windows
            if start is not None and w['start_ns'] <= start <= w['end_ns']))
        finding['capture_coverage'] = ('range_overlap' if finding['event_paths'] else
                                     'no_retained_overlap' if start is not None else 'unknown_time')
        finding['capture_coverage_basis'] = 'episode_start'
        # Nearby facts are corroboration, not a claim about the physical root cause.
        lower, upper = context_bounds(finding, scope_rows.get(finding['scope'], []))
        nearby_context = [c for c in context if start is not None and c['wall_ns'] is not None
                          and lower <= c['wall_ns'] <= upper]
        onset_context = []
        for marker in ('LOC_MATCH_FAILED', 'LOC_INIT_MATCH_FAILED', 'LOC_OUTPUT_DISABLED'):
            candidates = [c for c in nearby_context if c['wall_ns'] <= start + 2e9 and has_event(c['text'], marker)]
            before = [c for c in candidates if c['wall_ns'] <= start]
            after = [c for c in candidates if c['wall_ns'] > start]
            clue = (before[-1] if before else None) if marker in ('LOC_MATCH_FAILED', 'LOC_INIT_MATCH_FAILED') else (after[0] if after else before[-1] if before else None)
            if clue is not None:
                onset_context.append(clue)
        if finding['code'] == -9:
            for marker in ('LOC_SENSOR_QUEUE_LAG', 'LIO_STALE_CORRECTION_DROPPED'):
                candidates = [c for c in nearby_context if c['wall_ns'] <= start + 2e9 and has_event(c['text'], marker)]
                if candidates:
                    onset_context.append(min(candidates, key=lambda c: c['wall_ns']))
        finding['onset_context'] = [c for c in nearby_context if c in onset_context]
        rejected = next((c for c in onset_context if any_event(c['text'], ('LOC_MATCH_FAILED', 'LOC_INIT_MATCH_FAILED'))), None)
        if rejected:
            detail = matching_rejection(rejected)
            for saved in snapshots['records']:
                exact = detail['sensor_stamp_ns'] is not None and detail['sensor_stamp_ns'] == saved['sensor_stamp_ns']
                nearby = (detail['sensor_stamp_ns'] is None and detail['wall_ns'] is not None and
                          abs(saved['capture_wall_ns'] - detail['wall_ns']) <= 50_000_000)
                if exact or nearby:
                    detail['snapshots'].append(dict(saved, association='sensor_stamp_exact' if exact else 'capture_time_nearby'))
            finding['matching_rejection'] = detail
        finding['context'] = recent_context_clues([c for c in nearby_context if c not in onset_context], 6)
    absent = sum(f['capture_coverage'] == 'no_retained_overlap' for f in findings if f['scope'] == '运行日志（有界尾部）')
    if absent:
        warnings.append(f'{absent} 个日志判据段的起始时刻未找到保留事件范围覆盖；可能尚在写入、触发被抑制或已轮转，不代表从未采集。')
    if not rows and not logdata:
        warnings.append('未产生算法 Safety 判据；已单独解释启动前失败日志。' if launch_findings else
                        '没有可解析的 Safety 判据记录；此次不能给出故障原因。')
        if is_run_directory(path) and not launch_findings:
            warnings.append('所选运行目录尚无算法判据和明确入口错误；可能仍在启动或提前退出，不能只凭文件缺失认定故障。')
    all_rows = rows + logdata
    coexisting_radar = {}
    for row in all_rows:
        if number(row.get('raw_runstate')) != -9:
            continue
        mask = int(number(row.get('time_sync_fault_mask')) or 0)
        if row.get('bounded_policy_enabled') == 1:
            mask &= ~int(number(row.get('bounded_sync_warning_mask')) or 0)
        conditions = [('radar_time_sync', role) for bit, role in enumerate(('front', 'rear', 'left', 'right'))
                      if mask & (1 << bit)]
        if row.get('non_sync_fault') == 1:
            conditions.append(('radar_other', None))
        for key, device in conditions:
            previous = coexisting_radar.get((key, device))
            if previous and (previous['last_ns'] or 0) > (row_ns(row) or 0):
                continue
            coexisting_radar[key, device] = dict(
                key=key, device=device, raw_runstate=-9, last_ns=row_ns(row),
                last_time=row.get('_time'), source=row.get('_source'), scope=row.get('_scope'),
                evidence={k: row[k] for k in ('time_sync_fault_mask', 'bounded_policy_enabled',
                          'bounded_sync_warning_mask', 'non_sync_fault') if k in row})
    latest = max(enumerate(all_rows), key=lambda pair: (row_ns(pair[1]) or 0, pair[0]))[1] if all_rows else {}
    suppressed_radar = {}
    for row in all_rows:
        if row.get('policy_version') != CONFIRMED_LOSS_POLICY or row.get('partial_radar_suppressed') != 1:
            continue
        scope = row.get('_scope')
        if scope in suppressed_radar and (suppressed_radar[scope]['wall_ns'] or 0) > (row_ns(row) or 0):
            continue
        suppressed_radar[scope] = dict(time=row.get('_time'), wall_ns=row_ns(row), scope=scope, source=row.get('_source'),
            evidence={k: row[k] for k in ('raw_runstate', 'strict_runstate', 'selected_runstate', 'published_runstate',
                'time_sync_fault_mask', 'non_sync_fault', 'non_sync_all_pass', 'partial_radar_suppressed',
                'partial_radar_suppression_reason',
                'localization_healthy_for_degraded', 'output_continuous', 'output_age_sec', 'valid_match_age_sec',
                'latest_match_valid', 'localization_consistency', 'localization_uncertainty') if k in row})
    latest_ns = row_ns(latest)
    age = (time.time_ns() - latest_ns) / 1e9 if process and latest_ns else None
    if age is not None and age > 5:
        warnings.append(f'最新诊断记录已过去 {age:.1f} 秒，不能作为当前实时状态。')
    elif age is not None and age < 0:
        warnings.append(f'最新诊断记录时间比本机晚 {-age:.1f} 秒（未来时间/时钟异常），不能作为当前实时状态。')
    dropped = [number(r.get('collector_dropped')) for r in rows]
    dropped = [v for v in dropped if v is not None]
    current_findings = classify(latest, limits)
    for current in current_findings:
        retained = [f for f in findings if f['key'] == current['key'] and f['code'] == current['code'] and
                    f.get('last_ns') == row_ns(latest) and f.get('matching_rejection')]
        if retained: current['matching_rejection'] = retained[-1]['matching_rejection']
    return dict(schema=2, selected=str(path), resolved_run=str(run), selection=selection, process=process,
                has_match_evidence=summary.get('kind') == 'lightning_match_failure' and summary.get('status') == 'complete',
                event_status=summary.get('status'), trigger_time=wall_time(summary.get('trigger_wall_ns')),
                trigger_reasons=summary.get('reasons', []), thresholds=limits,
                latest=dict({k: latest.get(k) for k in ('_time', 'raw_runstate', 'strict_runstate', 'selected_runstate',
                       'published_runstate', 'partial_radar_suppressed', 'policy_version', '_source', '_scope',
                       'lidar_frame_started', 'lidar_frame_seen', 'lidar_frame_warning', 'lidar_frame_fault',
                       'lidar_frame_age_sec', 'lidar_frame_recovery_count')}, _wall_ns=row_ns(latest)),
                latest_age_sec=age, current_findings=current_findings, runtime_build=build,
                match_snapshots=snapshots,
                static_hold=static_hold_report(context),
                imu_static_check=logged_limits.get('_imu_static_check', {}),
                relocalization_acceptance=relocalization_acceptance_report(context),
                runtime_dtc=logged_limits.get('_runtime_dtc'),
                output_schedule=dict(logged_limits.get('_output_schedule', {})),
                loc_livox_point_time_scale=logged_limits.get('_loc_livox_point_time_scale'),
                lio_point_budget_policy=dict(logged_limits.get('_lio_point_budget_policy', {})),
                ndt_point_budget_policy=dict(logged_limits.get('_ndt_point_budget_policy', {})),
                overlap_observations=overlap_observation_report(logged_limits.get('_map_overlap_policy', {}), context, run, process),
                implement_echo=logged_limits.get('_implement_echo', {}),
                tracking_affinity=logged_limits.get('_tracking_affinity', {}),
                compute_profile=compute_profile, input_timing=input_timing, motion_evidence=motion_evidence(latest),
                trajectory_recording=dict(logged_limits.get('_trajectory', {}),
                                          final=logged_limits.get('_trajectory_final', {})),
                capture_windows=windows, collector_totals=summary.get('collector_totals', {}),
                incident_disk_limited=summary.get('disk_limited'),
                capture_disk_limit_evidence=logged_limits.get('_capture_disk_limits', {}),
                window_collector_drop_delta=max(dropped) - min(dropped) if dropped else None,
                event_samples=dict(Counter(str(int(r['raw_runstate'])) for r in rows if number(r.get('raw_runstate')) is not None)),
                log_samples=len(logdata), findings=findings, warnings=warnings,
                priority_summary=priority_summary(findings, matching), matching_thresholds=matching,
                runtime_protections=list(protections.values()), runtime_protection_scope=protection_scope,
                coexisting_radar_conditions=list(coexisting_radar.values()),
                partial_radar_suppressions=list(suppressed_radar.values()),
                launch_findings=launch_findings, has_launch_evidence=bool(launch_findings),
                has_safety_evidence=bool(rows or logdata),
                limitation='输出的是故障判据及相关线索，不是已证明的物理根因；日志/时间线样本数不是故障次数或时间占比。')


def motion_evidence(row):
    condition = number(row.get('localization_consistency'))
    names = {0: 'UNKNOWN', 1: 'PASS', 2: 'FAIL'}
    advisory = condition == 0 and row.get('policy_version') in MOTION_UNKNOWN_POLICIES
    return dict(status=names.get(condition, 'unavailable'), unknown_advisory=advisory,
                confirmed_failure=row.get('confirmed_failure'),
                evidence={k: row[k] for k in ('policy_version', 'translation_condition', 'yaw_condition',
                          'imu_arrival_age_sec', 'can_arrival_age_sec', 'imu_stamp_lag_sec',
                          'can_stamp_lag_sec', 'yaw_pass_age_sec', 'unknown_tolerated', '_time', '_source') if k in row},
                explanation=('运动一致性 UNKNOWN：证据不足，仅作诊断，不单独触发故障码 4；先前已确认失败仍须对应检查恢复。'
                             if advisory else '运动检查状态按该记录的策略解释；UNKNOWN 不等于 PASS。'))


def render(report, color=False, all_events=False):
    def paint(text, style):
        return f'\033[{style}m{text}\033[0m' if color else text
    lines = [paint('定位现场自动诊断', '1;36'), f'选择: {report["selection"]}', f'数据包: {report["selected"]}']
    if report['process']:
        p = report['process']
        lines.append(f'定位: PID {p["pid"]}, 线程名 {p["comm"]}, exe={p["exe"]}')
    lines.append(f'检查器调度: {report.get("scheduling", {})}')
    if report.get('runtime_dtc'):
        evidence = report['runtime_dtc']
        lines.append('新增自诊断四项最后一条记录  ' + (', '.join(evidence['active']) or '未报故障') +
                     '  未就绪项 ' + ('、'.join(evidence['not_ready']) or '无') +
                     '  记录位置 ' + evidence['source'])
    if report.get('implement_echo'):
        lines.append('作业装置回波过滤（抽样） ' + str(report['implement_echo']))
    if report.get('tracking_affinity'):
        lines.append('定位双核配置记录 ' + str(report['tracking_affinity']))
    profile = report.get('compute_profile', {})
    if profile and profile.get('status') != 'legacy_unverified':
        lines.append('逐帧性能采样: ' + profile['status'] + '；文件=' + str(Path(report['resolved_run']) / profile['path']))
        if profile.get('footer'):
            lines.append('  采集计数: ' + json.dumps(profile['footer'], ensure_ascii=False))
    if report.get('evidence_scope') == 'historical':
        lines.append('定位证据范围: 历史包；当前未发现定位进程，包内状态码不代表当前状态。')
    elif report.get('evidence_scope') == 'explicit':
        lines.append('定位证据范围: 指定包（离线）。')
    for finding in report.get('launch_findings', []):
        prefix = ('入口阻断证据' if not report.get('has_safety_evidence') and not report.get('process') else
                  '启动预检历史失败记录（也存在算法实例或判据，不据此认定当前仍阻断）')
        lines += [paint(f'{prefix}: {finding["title"]}；层级={finding["stage"]}', '1;31'),
                  '  原始错误: ' + finding['evidence'], '  证据: ' + finding['source'],
                  '  定位方向: ' + finding['advice']]
    if report.get('upstream_lidar'):
        lines += render_driver_diagnosis(report['upstream_lidar'])
    if report.get('output_schedule'):
        schedule = report['output_schedule']
        lines.append(f"位姿配置的最小发布间隔为 {schedule['pose_min_ms']} ms，"
                     f"Safety 发布完成后重新计时 {schedule['safety_min_ms']} ms。实际间隔需检查发布记录。")
    timing = report.get('input_timing', {})
    for key, label in (('imu_qos', 'IMU'), ('wheel_speed_qos', '轮速'), ('lidar_qos', '点云')):
        if key in timing:
            qos = timing[key]
            actual = f"，实际深度为 {qos['actual_depth']}" if 'actual_depth' in qos else ''
            lines.append(f"{label} 订阅 QoS 为 {qos['reliability']}，配置深度为 {qos['depth']}{actual}。")
    trajectory = report.get('trajectory_recording', {})
    if trajectory.get('sample_policy') == 'all_pose_vel':
        lines.append('后轴 TUM: 逐条记录 pose_vel 发布位姿，保留 ROS 头精确时间；周期缓冲刷新，不等于下游实收。')
    if trajectory.get('final'):
        final = trajectory['final']
        lines.append(f'后轴 TUM 收尾写入数={final.get("count")}，最后发布序号={final.get("last_comm_seq")}，写入错误={final.get("write_errors")}。')
    if trajectory.get('queue_overflow'):
        lines.append(f'后轴 TUM 队列溢出，累计未记录 {trajectory["queue_overflow"]} 条位姿，收尾时计入写入错误。'
                     f'证据见 {trajectory["queue_overflow_source"]}')
    if trajectory.get('disk_error_log_count'):
        lines.append(f'后轴 TUM 在检查范围内有 {trajectory["disk_error_log_count"]} 条写盘错误日志，日志条数不能推算丢失位姿数。'
                     f'最近证据见 {trajectory["last_disk_error_source"]}')
    if timing.get('status') == 'available':
        lines.append('上游输入时序: 已记录源时间戳间隔和回调到达间隔（不计入 Safety 故障次数）')
        lines.append('  分类累计: ' + json.dumps(timing['counts'], ensure_ascii=False))
        for topic, summary in timing['streams'].items():
            lines.append(f'  {topic} 累计回调={summary.get("sample_seq")}，源间隔超限={summary.get("source_gaps")}，'
                         f'到达间隔超限={summary.get("arrival_gaps")}；最大源间隔={summary.get("max_source_gap_sec")} s，'
                         f'最大回调间隔={summary.get("max_arrival_gap_sec")} s（累计值可能早于本次日志读取窗口）')
        for event in (timing['events'] if all_events else timing['events'][-12:]):
            lines.append(f'  {event["time"]} {event.get("stream")} {event["topic"]}: {event["title"]}；'
                         f'源间隔={event.get("source_gap_sec")} s，回调间隔={event.get("arrival_gap_sec")} s；证据={event["source"]}')
        if timing['lost_by_topic'] or timing['truncated_events'] or timing['event_sequence_gaps']:
            lines.append('  时序证据存在丢弃或序号缺口: ' + json.dumps(dict(runtime=timing['lost_by_topic'], retained=timing['truncated_events'], sequence_gaps=timing['event_sequence_gaps'])))
    else:
        lines.append('上游输入时序: 当前日志缺少配对间隔证据，无法仅凭接收龄期区分源缺口和延迟交付。')
    observation = report.get('overlap_observations', {})
    if observation:
        lines.append('低重合率观察（独立于故障判据）: ' + observation.get('limitation', ''))
        latest_observation = observation.get('latest') or {}
        if latest_observation:
            lines.append('  最近观察记录时间: ' + str(latest_observation.get('time')))
            info = latest_observation.get('evidence', {})
            lines.extend('  ' + line for line in info.get('lines', []) + info.get('warnings', []))
        lines.append('  观察采集器: ' + json.dumps(observation.get('collector', {}), ensure_ascii=False, allow_nan=False))
    snapshots = report.get('match_snapshots', {})
    if snapshots.get('records'):
        lines.append('匹配快照保存记录: ' + str(snapshots['retained_saved_logs']) + ' 条（已读取日志范围）')
        for saved in (snapshots['records'] if all_events else snapshots['records'][-6:]):
            status = {'available': '当前找到同运行摘要和点云文件', 'not_found_here': '当前可访问位置未找到原文件',
                      'identity_mismatch': '同名文件身份不符，未关联', 'files_missing': '摘要存在，点云文件不齐',
                      'unreadable_or_incomplete': '文件不可读或尚未完整'}.get(saved['current_status'], saved['current_status'])
            lines.append(f'  日志确认当时已保存: {saved["saved_path"]}；{status}；源时间戳={saved["sensor_stamp_ns"]}')
        lines.append('  ' + snapshots['limitation'])
    match_image = report.get('match_failure_image', {})
    if match_image:
        lines.append(paint('定位失败证据与俯视图: ' + str(match_image.get('status')), '1;36'))
        collector = match_image.get('collector', {})
        if collector.get('status') == 'observed':
            lines.append('  失败证据采集器: ' + ('运行标记为 true' if collector.get('running') else '运行标记为 false') +
                         f'；状态文件距今 {collector.get("status_age_sec")} 秒；累计计数=' + json.dumps(collector.get('counters', {}), ensure_ascii=False))
            lines.append('  ' + collector['limitation'])
            lines.append('  采集状态证据: ' + collector['source'])
            if not collector.get('fresh'):
                lines.append(paint('  采集器状态文件已陈旧，不能视为当前实时状态。', '33'))
            if collector.get('counters', {}).get('rejected_disk', 0):
                lines.append(paint('  曾因配额/剩余空间不足拒绝保存；保护期内旧证据不会为新事件让位，缺图不能解释为没有匹配失败。', '33'))
            if collector.get('last_error'):
                lines.append(paint('  采集器最近错误: ' + collector['last_error'], '33'))
            if collector.get('latest_observation'):
                current_observation = collector['latest_observation']
                lines.append('  采集器最后观察（不是下方保留快照）: ' + wall_time(current_observation.get('wall_ns')) + '；' +
                             json.dumps(current_observation, ensure_ascii=False))
                lines.append('  这是最后一次可记录观察，不保证覆盖每次尝试；map_evaluated=false 时不解释 map_overlap。')
            if collector.get('episode'):
                lines.append('  当前采集轮次: ' + json.dumps(collector['episode'], ensure_ascii=False) + '；admitted 是入队数，不是已保存数。')
        elif collector.get('status') in ('configured_disabled', 'unavailable'):
            lines.append('  ' + collector.get('message', ''))
        observation = match_image.get('failure_observation') or match_image
        if observation.get('phase'):
            phase = {'tracking': '运行跟踪', 'startup': '初始定位', 'global_relocalization': '全局重定位'}.get(observation['phase'], observation['phase'])
            lines.append(f'  保留快照阶段: {phase} / {observation.get("stage")}；拒绝原因: ' + str(observation.get('rejection_reason') or observation.get('recorded_reason') or observation.get('reason')))
            reason = observation.get('rejection_reason') or observation.get('recorded_reason') or observation.get('reason')
            if reason in MATCH_REJECTION_TITLES:
                lines.append('  拒绝判据: ' + MATCH_REJECTION_TITLES[reason])
            lines.append('  候选位姿可用: ' + str(observation.get('candidate_available')) + '；候选 ID: ' + str(observation.get('candidate_id')) + '；检索分数: ' + str(observation.get('retrieval_score')))
            lines.append('  配准质量记录: ' + json.dumps(observation.get('registration', {}), ensure_ascii=False))
            registration = observation.get('registration') or {}
            if registration.get('ndt_metrics_available'):
                lines.append(f'  NDT 收敛={registration.get("ndt_converged")}；迭代={registration.get("iterations")}/'
                             f'{registration.get("ndt_max_iterations")}；epsilon={registration.get("ndt_epsilon")}')
                if registration.get('ndt_budget_exhausted'):
                    lines.append('  已耗尽本次迭代预算，仍未达到收敛条件。')
            criterion = observation.get('criterion')
            criterion = criterion if isinstance(criterion, dict) else {}
            if criterion.get('evaluated') is True and (number(criterion.get('points')) or 0) > 0:
                lines.append('  地图一致性原始判据: ' + json.dumps({k: criterion[k] for k in
                    ('points', 'overlap', 'min_overlap', 'inside_xy', 'min_inside_xy', 'gravity_cos', 'min_gravity_cos')
                    if k in criterion}, ensure_ascii=False))
                gravity = number(criterion.get('gravity_cos'))
                minimum = number(criterion.get('min_gravity_cos'))
                if gravity is not None and minimum is not None and -1 <= gravity <= 1 and -1 <= minimum <= 1:
                    angle, limit = math.degrees(math.acos(gravity)), math.degrees(math.acos(minimum))
                    lines.append(f'  重力方向夹角（地图↔里程计）: {angle:.6g}°；允许最大 {limit:.6g}°；'
                                 f'cos={gravity:.9g}，要求 >= {minimum:.9g}；通过={gravity >= minimum}')
                    lines.append('  此角度不是 yaw，也不等同车辆相对水平面的坡度。')
                elif reason == 'map_gravity':
                    lines.append('  快照缺少有效重力余弦或门限，无法还原实际重力方向夹角。')
            elif reason == 'map_gravity':
                lines.append('  快照未记录已执行且含有效样本的地图检查，不能用默认数值还原重力拒绝依据。')
            if observation.get('query'):
                lines.append('  查询规模/耗时: ' + json.dumps(observation['query'], ensure_ascii=False))
            if observation.get('plane_icp'):
                lines.append('  Plane ICP 质量记录: ' + json.dumps(observation['plane_icp'], ensure_ascii=False))
            if observation['phase'] == 'global_relocalization':
                lines.append('  此包保存一个代表性失败候选，不代表所有 TopK 候选或全部尝试。')
            if observation.get('episode'):
                lines.append('  采样轮次: ' + json.dumps(observation['episode'], ensure_ascii=False) + '；保留样本数不等于尝试次数。')
        if match_image.get('image'):
            scope = {'explicit_frame': '明确指定的失败帧', 'selected_frame': '所选失败帧',
                     'latest_same_run_frame_in_event': '指定事件时间范围内最新失败帧',
                     'latest_same_run_frame': '同次运行最新保留失败帧'}.get(match_image.get('selection'), '未知')
            lines += ['  采集时间: ' + wall_time(match_image.get('wall_ns')) + '；扫描时间: ' + wall_time(match_image.get('sensor_stamp_ns')),
                      '  失败原因: ' + str(match_image.get('reason')),
                      '  范围: ' + scope + '；这是保留帧，不保证对应最新 Safety 故障。',
                      '  原始证据: ' + str(match_image.get('evidence')),
                      '  图片: ' + match_image['image'], '  可离线打开: ' + match_image['html']]
            if match_image.get('visualization_mode') == 'sensor_only':
                lines.append('  无候选位姿：仅展示传感器坐标系扫描，不叠加地图、不计算地图重合率，不能据此判断是否在图内。')
                lines.append('  候选缺失本身不能区分地图外、场景差异或点云输入不足；物理原因需要进一步证据。')
            else:
                lines.append('  仅展示真实可用的候选位姿；按三维最近邻计分后俯视投影，红点不等于动态物体。')
            if match_image.get('synthetic_fixture'):
                lines.append(paint('  合成测试数据，不是现场事故证据。', '33'))
            for name, title in (('guess', '初值'), ('ndt', 'NDT 结果'), ('check', '实际检查位姿')):
                value = match_image.get('comparison', {}).get(name, {})
                if not value:
                    continue
                if name == 'ndt' and match_image.get('refinement_backend') == 'plane_icp':
                    title = 'Plane ICP 精配候选'
                if value.get('candidate_status') == 'unconfirmed':
                    title = 'NDT 尝试（结果未确认）' if name == 'ndt' else '接受候选（未取得有效重合率检查）'
                lines.append(f'  {title}: 命中={value.get("hit_points")}/{value.get("validation_points")}，重合率={value.get("overlap")}')
            if match_image.get('check_score_matches_recorded') is False:
                lines.append(paint('  注意: 重算检查分数与记录不一致，不能视为精确复现；请核查证据/版本。', '33'))
            elif match_image.get('visualization_mode') == 'sensor_only':
                pass
            elif match_image.get('original_sample_replay_available') is False:
                lines.append(paint('  原判据未执行或无有效样本；图中比分仅针对保存的显示样本，不能视为原判据复现。', '33'))
            else:
                lines.append('  原检查重合率: ' + str(match_image.get('original_check_overlap')) + '；复算对照: ' + str(match_image.get('check_score_matches_recorded')))
        elif match_image.get('message'):
            lines.append('  ' + match_image['message'])
    if report.get('localization_error'):
        lines.append('定位证据不可用: ' + report['localization_error'])
        return '\n'.join(lines)
    if report.get('has_match_evidence'):
        lines.append('本次指定定位失败快照；候选位姿不代表独立真值，动态物体需结合连续帧判断。')
        return '\n'.join(lines)
    if report.get('launch_findings') and not report.get('has_safety_evidence'):
        lines.append('本包没有可解析的算法 Safety 记录；以上为启动入口失败，不是运行中 2/4/-9 判据。')
        lines += [paint('注意: ' + w, '33') for w in report['warnings']]
        return '\n'.join(lines)
    if report['event_status']:
        lines.append(f'事件: {report["trigger_time"]}, {report["event_status"]}, 触发={report["trigger_reasons"]}')
    latest = report['latest']
    age = report.get('latest_age_sec')
    fresh = diagnostic_summary.is_fresh_live(report)
    raw = number(latest['raw_runstate'])
    style = '1;31' if fresh and raw is not None and raw != 0 else '1;32' if fresh and raw == 0 else '1;33'
    lines.append(paint(f'最新已读取状态: {latest["_time"]}, 原始={latest["raw_runstate"]}, 上报={latest["published_runstate"]}', style))
    if latest.get('policy_version') in FRAME_SUPPLY_POLICIES:
        lines.append('雷达输入组帧策略: 2 依据原始输入组帧中断/恢复确认；算法处理滞后不参与，雷达 DTC 仅作对照。')
        lines.append('  状态: ' + json.dumps({k: latest.get(k) for k in ('lidar_frame_started', 'lidar_frame_seen',
                     'lidar_frame_warning', 'lidar_frame_fault', 'lidar_frame_age_sec', 'lidar_frame_recovery_count')}, ensure_ascii=False))
    elif latest.get('policy_version') == CONFIRMED_LOSS_POLICY:
        lines.append(f'新版策略: 严格原始={latest.get("strict_runstate")} → 策略选择={latest.get("selected_runstate")} → 上报={latest.get("published_runstate")}')
    motion = report.get('motion_evidence', {})
    if motion.get('unknown_advisory'):
        lines.append('运动证据提示: ' + motion['explanation'])
        lines.append('  观测: ' + json.dumps(motion['evidence'], ensure_ascii=False))
    for suppressed in report.get('partial_radar_suppressions', []):
        lines.append(paint('部分雷达诊断曾由定位综合健康策略抑制（原始原因仍保留，不等于雷达故障已修复）', '33'))
        lines += ['  时间: ' + str(suppressed['time']) + '；范围: ' + str(suppressed['scope']),
                  '  原因与健康证据: ' + json.dumps(suppressed['evidence'], ensure_ascii=False),
                  '  证据: ' + str(suppressed['source'])]
    if raw == 0:
        lines.append('最新记录为 0，不代表整个运行无故障；下方保留历史证据。')
    if report.get('priority_summary'):
        lines.append(paint('优先结论 / 问题链（已读取证据，不是物理根因）', '1;36'))
        for item in report['priority_summary']:
            lines.append('  ' + item['text'])
            lines.append('    证据: ' + item['source'])
    build = report.get('runtime_build', {})
    compiled = build.get('compiled', {})
    status = {'matched': '诊断合同匹配', 'unverified': '缺少编译标记，尚未核实',
              'mismatch': '诊断合同不匹配'}.get(build.get('status'), '未知')
    lines.append(paint(f'运行库版本核对: {status}；提交={compiled.get("source_revision", "未知")}；'
                       f'源码含改动={compiled.get("source_dirty", "未知")}；编译={compiled.get("built_at", "未知")}',
                       '36' if build.get('status') == 'matched' else '33'))
    for finding in report.get('current_findings', []):
        lines.append(paint(f'最近记录判据 [{finding["code"]}] {finding["title"]}', '1;31' if fresh else '33'))
        lines.append('  定位方向: ' + finding['advice'])
    if report.get('runtime_protections'):
        lines.append(paint('运行保护线索（独立于 Safety 故障判据，不计入故障段，不等于定位失败）', '33'))
        lines.append('  统计范围: ' + report['runtime_protection_scope'])
        for clue in report['runtime_protections']:
            lines += [f'  {clue["title"]}: {clue["count"]} 条；首末记录: {clue["first_time"]} → {clue["last_time"]}',
                      '  最近读取数值: ' + json.dumps(clue['evidence'], ensure_ascii=False),
                      '  首条位置: ' + clue['first_source'],
                      f'  最近原始日志: {clue["text"]}\n    位置: {clue["source"]}']
    if report.get('coexisting_radar_conditions'):
        lines.append(paint('检查范围内曾与 -9 并存的较低优先级雷达诊断条件（对应记录原始码为 -9；不代表当前仍异常，不计入故障段，不能据此认定启动失败原因）', '33'))
        for clue in report['coexisting_radar_conditions']:
            title = '时间同步诊断未通过: ' + clue['device'] if clue['key'] == 'radar_time_sync' else '非时间同步诊断失败'
            lines += [f'  {title}；最近并存观测: {clue["last_time"]}；来源: {clue["scope"]}',
                      '  数值: ' + json.dumps(clue['evidence'], ensure_ascii=False),
                      '  证据: ' + str(clue['source'])]
    lines.append('生效阈值: ' + json.dumps(report['thresholds'], ensure_ascii=False))
    findings = sorted(report['findings'], key=lambda f: f.get('start_ns') or 0, reverse=True)
    lines.append(paint(f'故障判据段: 共 {len(findings)} 段（不同证据来源分别统计，不等于物理故障次数）', '1;36'))
    groups = Counter((f['code'], f['key'], f.get('device', ''), f.get('phase', '')) for f in findings)
    for (code, key, device, phase), count in groups.items():
        example = next(f for f in findings if (f['code'], f['key'], f.get('device', ''), f.get('phase', '')) == (code, key, device, phase))
        lines.append(f'  [{code}] {example["title"]}: {count} 段')
    shown = findings if all_events else findings[:12]
    if len(shown) < len(findings):
        lines.append(paint(f'以下显示最近 {len(shown)} 段；--all 显示全部，--json 始终包含全部已分析判据段。', '33'))
    for f in shown:
        ended = f.get('end_time') or f.get('last_time') or '时间未知'
        state = '检查范围结束，未见后续状态（不等于已恢复）'
        if f.get('state') == 'observation_gap':
            state = '后续存在观测缺口，结束或恢复时刻未知'
        elif f.get('state') == 'recovered':
            state = '已观测到原始码恢复为 0'
        elif f.get('state') == 'predicate_changed':
            next_code = number(f.get('next_raw'))
            next_label = f'{next_code:g}' if next_code is not None else '未知'
            state = ('判据已变化，原始码仍为 ' if next_code == f['code'] else '原始码切换为 ') + next_label + '（未恢复为 0）'
        lines += [paint(f'历史记录 [{f["code"]}] {f["title"]}（{f["confidence"]}；{f["scope"]}）', '33'),
                  f'  时间段: {f["first_time"]} → {ended}；判据样本={f["samples"]}；样例上报码={f["published"]}',
                  '  时段状态: ' + state,
                  f'  样例时间: {f["time"]}；数值: ' + json.dumps(f['evidence'], ensure_ascii=False),
                  f'  证据: {f["source"]}']
        if f['onset_evidence'] != f['evidence']:
            lines.append('  首次异常数值: ' + json.dumps(f['onset_evidence'], ensure_ascii=False))
        if f['onset_advice'] != f['advice']:
            lines.append('  首次异常定位方向: ' + f['onset_advice'])
        coverage = ('起始时刻落在保留事件范围内（不保证整段覆盖或中间完整）' if f['event_paths'] else
                    '起始时刻未找到保留事件范围覆盖（不代表整段未采集），需核对写入/抑制/轮转' if f['capture_coverage'] == 'no_retained_overlap' else '起始时间证据不足')
        lines.append(paint('  故障起点数据覆盖: ' + coverage, '36' if f['event_paths'] else '33'))
        rejection = f.get('matching_rejection')
        if rejection:
            lines.append('  匹配拒绝判据: ' + rejection['title'] + '；原因码=' + str(rejection['reason_code']))
            for snapshot in rejection['snapshots']:
                lines.append('  关联的快照保存日志: ' + snapshot['saved_path'] + '；当前状态=' + snapshot['current_status'])
        for clue in f.get('onset_context', []):
            lines.append(f'  起点附近日志（相关线索）: {clue["text"]}\n    位置: {clue["source"]}')
        for clue in recent_context_clues(f['context'], 2):
            lines.append(f'  关联日志: {clue["text"]}\n    位置: {clue["source"]}')
        lines.append('  定位方向: ' + f['advice'])
    if report.get('collector_totals'):
        lines.append('采集器累计统计: ' + json.dumps(report['collector_totals'], ensure_ascii=False))
        lines.append(f'所选时间线窗口内采集丢弃增量: {report.get("window_collector_drop_delta")}（采集丢弃不等于输入丢失）')
    lines += [paint('注意: ' + w, '33') for w in report['warnings']]
    lines.append(report['limitation'])
    return '\n'.join(lines)


LIVE_REFRESH_BUDGET = 192 * 1024
LIVE_IDENTITY_KEYS = ('pid', 'start_ticks', 'exe', 'run', 'log')
STALE_WARNING_PREFIXES = ('最新诊断记录已过去', '最新诊断记录时间比本机晚')


def _live_identity_mismatch(original, procs):
    if any(all(str(p.get(k)) == str(original.get(k)) for k in LIVE_IDENTITY_KEYS) for p in procs):
        return None
    pid_hits = [p for p in procs if str(p.get('pid')) == str(original.get('pid'))]
    if not pid_hits:
        return '原定位进程已退出'
    if any(str(p.get('start_ticks')) != str(original.get('start_ticks')) for p in pid_hits):
        return 'PID 已被复用或进程已重启'
    return '运行目录/日志/可执行文件已切换'


def refresh_live_status(report, proc=None, budget=LIVE_REFRESH_BUDGET, now_ns=None):
    '''耗时分析结束后，对同一运行实例日志尾部做一次有界补读。

    只读 /proc、日志头部配置及尾部 budget 字节；不订阅、不等待；不改历史 findings/时序/快照。
    任何身份或时间异常都记录原因并令当前状态未知，不用旧记录冒充新记录。
    '''
    meta = {'attempted': False, 'status': 'skipped', 'reason': '', 'budget_bytes': budget, 'limitations': []}
    report['live_status_refresh'] = meta
    original = report.get('process')
    if report.get('evidence_scope') != 'live_run' or not isinstance(original, dict):
        meta['reason'] = '非在线运行范围或无运行进程，不补读'
        return report
    meta['attempted'] = True

    def fail(reason):
        meta.update(status='failed', reason=reason)
        report.setdefault('warnings', []).append('分析后实时补读失败：%s；当前状态未知（历史分析仍为原快照）。' % reason)
        return report

    missing = [k for k in LIVE_IDENTITY_KEYS if original.get(k) in (None, '')]
    if missing:
        return fail('原进程缺少身份字段 ' + ','.join(missing))
    source = PROC if proc is None else proc
    refresh_warnings = []
    try:
        mismatch = _live_identity_mismatch(original, find_processes(source))
        if mismatch:
            return fail(mismatch + '（补读前）')
        reference = dt.datetime.fromtimestamp(
            (original.get('start_wall_ns') or time.time_ns()) / 1e9).astimezone()
        rows, logged_limits = log_rows(Path(original['log']), budget, refresh_warnings, reference)
        mismatch = _live_identity_mismatch(original, find_processes(source))
    except Exception as exc:  # 只读失败也只影响当前状态判断
        return fail('补读异常：%s' % exc)
    meta['limitations'] = [w for w in refresh_warnings if not w.startswith('日志仅检查末尾 ')]
    if mismatch:
        return fail(mismatch + '（补读后）')
    rows = [row for row in rows or [] if isinstance(row, dict)]
    if not rows:
        return fail('补读尾部未得到 Safety 记录')
    latest = rows[-1]
    latest_ns = row_ns(latest)
    if latest_ns is None:
        return fail('补读末条记录缺少有效时间')
    now = time.time_ns() if now_ns is None else now_ns
    age = (now - latest_ns) / 1e9
    if age < 0:
        return fail('补读末条记录时间比本机晚 %.3f 秒（未来时间/时钟异常）' % -age)
    previous = report.get('latest')
    previous_ns = row_ns(previous) if isinstance(previous, dict) and previous else None
    if previous_ns is not None and latest_ns < previous_ns:
        return fail('补读末条记录早于分析快照记录')
    limits = dict(report.get('thresholds') or {})
    limits.update({k: v for k, v in (logged_limits or {}).items() if k in LIMITS})
    report['analyzed_latest'] = {'latest': previous, 'latest_age_sec': report.get('latest_age_sec'),
                                 'current_findings': report.get('current_findings'),
                                 'motion_evidence': report.get('motion_evidence'),
                                 'thresholds': report.get('thresholds')}
    report['latest'] = latest
    report['latest_age_sec'] = age
    report['has_safety_evidence'] = True
    report['thresholds'] = limits
    report['current_findings'] = classify(latest, limits)
    report['motion_evidence'] = motion_evidence(latest)
    # 未产生新记录时，保留已核实的同条记录匹配拒绝；不把旧拒绝带到新记录。
    if previous_ns == latest_ns:
        for current in report['current_findings']:
            for old in report['analyzed_latest']['current_findings'] or []:
                if (old.get('key'), old.get('code')) == (current.get('key'), current.get('code')) and old.get('matching_rejection'):
                    current['matching_rejection'] = old['matching_rejection']
                    break
    meta.update(status='refreshed', reason='分析结束后补读同一实例日志尾部', record_wall_ns=latest_ns,
                previous_record_wall_ns=previous_ns, refreshed_at_ns=now, rows_read=len(rows))
    if 0 <= age <= 5:
        report['warnings'] = [('历史分析快照：' + w + '（分析后补读已取得新记录，见 live_status_refresh）')
                              if isinstance(w, str) and w.startswith(STALE_WARNING_PREFIXES) else w
                              for w in report.get('warnings') or []]
    return report


def main(argv=None):
    if hasattr(sys.stdout, 'reconfigure'):
        sys.stdout.reconfigure(encoding='utf-8')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('path', nargs='?', help='指定事件、运行目录或 rosbag 路径；省略则自动查找')
    parser.add_argument('--pid', type=int, help='选择指定的运行中定位实例')
    parser.add_argument('--root', help='无定位进程时使用的导出根目录')
    parser.add_argument('--json', action='store_true', help='输出结构化 JSON')
    parser.add_argument('--color', choices=('auto', 'always', 'never'), default='auto', help='终端颜色；auto 尊重 NO_COLOR，重定向不着色')
    parser.add_argument('--all', action='store_true', help='文本先显示简洁摘要，再显示旧版全部判据段与完整证据索引；默认只显示简洁中文摘要')
    parser.add_argument('--log-mb', type=int, default=32, help='最多检查日志尾部 MiB，默认 32')
    parser.add_argument('--bag-mb', type=int, default=128, help='裸 bag 最大扫描大小 MiB，默认 128')
    parser.add_argument('--match-evidence', help='指定失败匹配证据包；默认仅绘制所选运行/事件范围内最新一帧')
    parser.add_argument('--match-output-dir', help='俯视图输出目录；默认失败证据包内 birdseye')
    parser.add_argument('--no-match-image', action='store_true', help='跳过失败匹配俯视图，保留文字诊断')
    args = parser.parse_args(argv)
    if args.match_evidence:
        if args.path:
            parser.error('path 与 --match-evidence 二选一，避免混合两个证据范围')
        args.path = args.match_evidence
    if not 1 <= args.log_mb <= 1024 or not 1 <= args.bag_mb <= 8192:
        parser.error('log-mb 必须为 1..1024，bag-mb 必须为 1..8192')
    try:
        scheduling = low_impact()
        try:
            path, process, selection, warnings = select(args)
        except (OSError, ValueError) as exc:
            if args.path or args.pid:
                raise
            report = dict(schema=2, selected=None, process=None, selection='未找到可读取的定位包',
                          evidence_scope='unavailable', localization_error=str(exc), has_safety_evidence=False)
        else:
            report = analyze(path, process, selection, warnings, args.log_mb, args.bag_mb)
            report['evidence_scope'] = 'explicit' if args.path else 'live_run' if process else 'historical'
        report['match_failure_image'] = match_failure_image(report, args.match_evidence, args.match_output_dir, not args.no_match_image)
        report['upstream_lidar'] = (dict(status='not_requested', message='指定定位历史包，未拼接本机当前雷达结果；没有已关联的同次驱动证据。')
                                    if args.path else driver_diagnosis(args.root))
        report['scheduling'] = scheduling
        refresh_live_status(report)
        if args.json:
            report['diagnostic_summary'] = diagnostic_summary.build_summary(report)
            print(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False))
        elif args.all:
            use_color = color_enabled(args.color)
            diag_summary = diagnostic_summary.build_summary(report)
            print(diagnostic_summary.render_text(diag_summary, use_color))
            print()
            print(render(report, use_color, True))
            print()
            print(diagnostic_summary.render_index(diag_summary))
        else:
            print(diagnostic_summary.render_summary(report, color_enabled(args.color)))
        has_driver = report['upstream_lidar'].get('report', {}).get('has_evidence') is True
        return 0 if report['has_safety_evidence'] or report.get('has_launch_evidence') or report.get('has_match_evidence') or has_driver or report.get('input_timing', {}).get('status') == 'available' else 2
    except (OSError, ValueError, RuntimeError) as exc:
        print(json.dumps(dict(error=str(exc)), ensure_ascii=False) if args.json else '无法完成诊断: ' + str(exc))
        return 2


if __name__ == '__main__':
    sys.exit(main())
