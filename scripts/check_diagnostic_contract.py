#!/usr/bin/env python3
"""Fail closed when reviewed Safety/recorder sources change without diagnosis review."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / 'scripts/diagnose_contract.json'
SOURCES = (
    'src/core/localization/runtime_dtc.h',
    'src/core/localization/global_relocalizer.h',
    'src/core/localization/btc_relocalizer.cc',
    'src/core/maps/tiled_map.cc',
    'src/core/maps/tiled_map.h',
    'src/core/maps/tiled_map_chunk.cc',
    'src/core/maps/tiled_map_chunk.h',
    'src/utils/functional_safety_heartbeat.cc',
    'src/utils/functional_safety_heartbeat.h',
    'scripts/deploy/wheel_launcher.py',
    'scripts/check_runtime_interfaces.py',
    'src/app/run_loc_online.cc',
    'src/app/export_map_manifest.cc',
    'src/utils/compute_budget.cc',
    'src/utils/compute_budget.h',
    'src/utils/thread_scheduling.cc',
    'src/utils/thread_scheduling.h',
    'src/core/localization/lidar_loc/pclomp/ndt_omp_impl.hpp',
    'src/utils/relocalization_channel.h',
    'src/utils/relocalization_channel.cc',
    'src/core/localization/lidar_loc/relocalization_process.cc',
    'src/utils/input_timing_monitor.h',
    'src/utils/lidar_frame_watchdog.h',
    'src/core/localization/radar_input_frame_monitor.h',
    'src/core/lio/multi_lidar_fusion.h',
    'src/core/lio/multi_lidar_fusion.cc',
    'src/core/lio/laser_mapping.h',
    'src/core/localization/localization.h',
    'src/core/lio/laser_mapping.cc',
    'src/core/lio/imu_processing.hpp',
    'src/core/lio/imu_stationarity.h',
    'src/common/sany_implement_angles_wire.h',
    'src/core/localization/lidar_loc/implement_input_buffer.h',
    'src/core/localization/lidar_loc/sw956e_model.h',
    'src/core/localization/lidar_loc/sw956e_model.cc',
    'src/core/localization/lidar_loc/implement_echo_filter.h',
    'src/core/localization/lidar_loc/implement_echo_filter.cc',
    'src/core/localization/lidar_loc/lidar_loc.cc',
    'src/core/localization/lidar_loc/regional_geometry.h',
    'src/core/localization/lidar_loc/motion_reachability.h',
    'src/core/localization/lidar_loc/raw_motion_guard.h',
    'src/core/localization/lidar_loc/recovery_odometry.h',
    'src/core/localization/lidar_loc/lidar_loc.h',
    'src/core/localization/solid_relocalizer.cc',
    'src/core/localization/pose_graph/pgo.cc',
    'src/core/localization/pose_graph/smoother.h',
    'src/core/localization/localization_dtc_monitor.cc',
    'src/core/localization/localization_dtc_monitor.h',
    'src/utils/translation_evidence.h',
    'src/utils/tracking_overlap_policy.h',
    'src/utils/tracking_gravity_policy.h',
    'src/core/localization/localization_result.h',
    'src/core/localization/localization.cpp',
    'src/core/system/sany_localization_output.cc',
    'src/core/system/sany_localization_output.h',
    'src/utils/radar_dtc_state.h',
    'src/utils/sany_radar_topology.h',
    'src/utils/localization_dtc_reporting.h',
    'src/utils/incident_recorder.cc',
    'src/utils/incident_recorder.h',
    'src/utils/match_failure_recorder.cc',
    'src/utils/match_failure_recorder.h',
    'src/utils/online_logging.cc',
    'src/utils/online_logging.h',
    'scripts/compute_profile_report.py',
    'scripts/diagnose_localization.py',
    'scripts/diagnose_localization.sh',
    'scripts/diagnostic_summary.py',
    'scripts/radar_input_diagnostics.py',
    'scripts/diagnostic_history_layout.py',
    'scripts/translation_diagnostics.py',
    'scripts/overlap_diagnostics.py',
    'scripts/match_failure_birdseye.py',
    'scripts/localization_log_events.py',
    'scripts/analyze_localization_health_log.py',
    'scripts/run_sany_lidar_loc.sh',
    'config/sany/orin_cpu_roles.bash',
    'src/core/system/imu_qos.h',
    'src/core/system/loc_system.cc',
    'src/core/system/loc_system.h',
    'src/core/system/published_tum_writer.h',
    'src/core/system/async_message_process.h',
    'config/sany/localization.yaml#compute_budget',
    'config/sany/localization.yaml#multi_lidar',
    'config/sany/localization.yaml#diagnostics',
    'config/sany/localization.yaml#relocalization',
    'config/sany/localization.yaml#lidar_loc',
    'workspace.repos',
)


def snapshot(root=ROOT):
    result = {}
    for name in SOURCES:
        path, _, section = name.partition('#')
        text = (root / path).read_text(encoding='utf-8').replace('\r\n', '\n')
        if section in ('PublishSafety', 'DtcLocalizationLost'):
            declaration = 'void LocSystem::PublishSafety()' if section == 'PublishSafety' else 'bool LocSystem::DtcLocalizationLost()'
            start = text.index(declaration)
            text = text[start:text.index('\n}\n', start) + 3]
        elif section == 'DtcInitialization':
            start = text.index('    const YAML::Node dtc = root["diagnostics"];')
            text = text[start:text.index('    const auto dtc_qos = ', start)]
        elif section in ('diagnostics', 'relocalization', 'lidar_loc', 'compute_budget', 'multi_lidar'):
            lines = text.splitlines(keepends=True)
            start = next(i for i, line in enumerate(lines) if line.startswith(section + ':'))
            end = next((i for i in range(start + 1, len(lines))
                        if lines[i].strip() and not lines[i][0].isspace() and not lines[i].startswith('#')), len(lines))
            text = ''.join(lines[start:end])
        result[name] = hashlib.sha256(text.encode()).hexdigest()
    identity = hashlib.sha256(json.dumps(result, sort_keys=True).encode()).hexdigest()
    return dict(schema=1, contract_id=identity, reviewed_sources=result)


def check(root=ROOT, manifest=MANIFEST):
    actual = snapshot(root)
    expected = json.loads(manifest.read_text(encoding='utf-8'))
    changed = [p for p, digest in actual['reviewed_sources'].items()
               if expected.get('reviewed_sources', {}).get(p) != digest]
    if changed or actual != expected:
        raise ValueError('诊断合同未同步: ' + ', '.join(changed or ['manifest']) +
                         '\n请核对诊断解析、判据和回归用例，再运行 check_diagnostic_contract.py --update；不要只更新哈希跳过审查。')
    return actual['contract_id']


def main():
    if hasattr(sys.stdout, 'reconfigure'):
        sys.stdout.reconfigure(encoding='utf-8')
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--update', action='store_true', help='完成判据与测试审查后更新已核对源文件快照')
    group.add_argument('--print-id', action='store_true', help='检查后仅输出合同 ID，供构建标记使用')
    group.add_argument('--print-dependencies', action='store_true', help='输出 CMake 重新配置依赖')
    args = parser.parse_args()
    try:
        if args.print_dependencies:
            print(';'.join(str(ROOT / name.split('#')[0]) for name in SOURCES))
        elif args.update:
            MANIFEST.write_text(json.dumps(snapshot(), indent=2) + '\n', encoding='utf-8')
            print('诊断合同已更新；仍需运行诊断回归测试。')
        else:
            identity = check()
            print(identity if args.print_id else 'diagnostic contract OK: ' + identity)
        return 0
    except (OSError, ValueError, KeyError, StopIteration) as exc:
        print(str(exc), file=sys.stderr)
        return 1


if __name__ == '__main__':
    sys.exit(main())
