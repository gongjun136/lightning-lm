#!/usr/bin/env python3
"""Exercise launcher failure paths without starting ROS nodes or hardware."""
import os
from pathlib import Path
import subprocess
import tempfile
import time
import unittest
import yaml


REPO = Path(__file__).resolve().parents[1]
MANIFEST_TOOL = Path(os.environ.get("LIGHTNING_TEST_MAP_MANIFEST_TOOL",
                     str(REPO.parent / "lightning_lm_ws/build/lightning_lm/bin/export_map_manifest")))
LAUNCH_TIMEOUT = float(os.environ.get("LIGHTNING_TEST_LAUNCH_TIMEOUT_SEC", "30"))


class LauncherFailureTest(unittest.TestCase):
    def test_per_run_capture_unlimited_and_safety(self):
        diag = yaml.safe_load((REPO / 'config/sany/localization.yaml').read_text())['diagnostics']
        for key in ('incident_capture', 'match_failure_capture', 'overlap_observation_capture'):
            self.assertTrue(diag[key]['enabled'])
            self.assertEqual(diag[key]['disk_mb'], 0)
            self.assertGreaterEqual(diag[key]['min_free_mb'], 2048)
        self.assertEqual(diag['incident_capture']['max_events'], 0)
        self.assertTrue(diag['safety_fault_reporting_enabled'])

    def run_launcher(self, probe_exit, algorithm_exit, fixed_map_transform=None, missing_manifest=False,
                     aligned_map=False, record_bag=False, can=True, tf=False, imu_override=None,
                     run_mode='production', compute_profile=None, legacy_profile=False, dual_core=None, ndt=None,
                     session_dir=None, managed=False, lidar_count=None, map_override=None,
                     missing_calibration=False, driver_layout=None, invalid_manifest=False,
                     missing_directory=False, interrupt_fault=False, tool_exit=0):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "setup.bash").write_text(":\n")
            config = yaml.safe_load((REPO / 'config/sany/localization.yaml').read_text())
            config['system']['pub_tf'] = tf
            (root / 'base.yaml').write_text(yaml.safe_dump(config))
            (root / "vehicle.yaml").write_text('VIN: "SANLV77EXSH000858"\nLIDAR: "MASTER AND SLAVE"\n')
            if not missing_calibration:
                registry = yaml.safe_load((REPO / 'config/sany/calibrations.yaml').read_text())
                vin = yaml.safe_load((root / "vehicle.yaml").read_text())["VIN"]
                profile = registry.pop("vehicles")[vin]
                registry["extrinsics"] = profile.pop("extrinsics")
                (root / "vehicle_calibration.yaml").write_text(
                    yaml.safe_dump(dict(profile, VIN=vin, lidar=registry)))
            selected = root / "maps" / "site A"
            selected.mkdir(parents=True)
            (selected / "index.txt").write_text("test index\n")
            (selected / "global.pcd").write_text("test geometry\n")
            if not missing_manifest:
                subprocess.run([str(MANIFEST_TOOL), "--map=" + str(selected),
                                "--status=not_required"], check=True, capture_output=True)
                if fixed_map_transform == "1" or aligned_map:
                    # Deliberately differs from the shared Bauma transform.
                    manifest_path = selected / "map_manifest.yaml"
                    manifest = yaml.safe_load(manifest_path.read_text())
                    alignment = manifest["legacy_alignment"]
                    alignment.update(status="aligned", needs_transform_to_old=True,
                                     target_map_id="old_test_map", target_global_pcd_sha256="0" * 64)
                    alignment["transform"]["translation_xyz"] = [10.0, 20.0, 30.0]
                    alignment["transform"]["matrix_4x4"] = [
                        [1., 0., 0., 10.], [0., 1., 0., 20.],
                        [0., 0., 1., 30.], [0., 0., 0., 1.]]
                    manifest["output"]["fixed_map_transform"].update(
                        enabled=True, translation_xyz=[10.0, 20.0, 30.0])
                    manifest_path.write_text(yaml.safe_dump(manifest, sort_keys=False))
            if invalid_manifest:
                (selected / "map_manifest.yaml").write_text("invalid: [")
            if missing_directory:
                selected = root / "maps" / "unavailable site"
            fake = root / "ros2"
            fake.write_text("""#!/usr/bin/env bash
if [[ "$1 $2 $3" == 'run lightning_lm export_map_manifest' ]]; then
  [[ "$TOOL_EXIT" == 0 ]] || exit "$TOOL_EXIT"
  exec "$MAP_MANIFEST_TOOL" "${@:4}"
elif [[ "$1 $2 $3" == 'run lightning_lm check_localization_inputs' ]]; then
  echo 'mock input delivery check'
  echo "probe arguments: ${*:4}"
  exit "${PROBE_EXIT}"
elif [[ "$1 $2 $3" == 'run lightning_lm run_loc_online' ]]; then
  if flock -xn "$PWD/.run.lock" true; then
    echo "缺少运行目录锁" >&2
    exit 93
  fi
  if [[ "$6" == --map_fault_only=true ]]; then
    [[ $# == 6 && "$4" == "--config=$PWD/config.yaml" && "$5" == "--map=$SANY_MAP_PATH" ]] || exit 94
    echo "fault arguments: ${*:4}"
    if [[ "$INTERRUPT_FAULT" == 1 ]]; then
      trap 'echo "fault stopped" >&2; exit 0' INT
      echo "fault ready" >&2
      while true; do sleep .1; done
    fi
    echo "mock fault status" >&2
    exit "$ALGORITHM_EXIT"
  fi
  echo "algorithm arguments: ${*:4}"
  echo "profile path: ${LIGHTNING_LM_COMPUTE_PROFILE_PATH:-<disabled>}"
  if [[ "${LIGHTNING_LM_COMPUTE_PROFILE:-0}" == 1 ]]; then
    if [[ "${LEGACY_PROFILE}" == 1 ]]; then
      echo 'COMPUTE_BENCH_FRAME module=lidar_loc frame_id=42' >&2
    else
      printf '# COMPUTE_PROFILE schema=1 sampling=all sequence=profile_seq\n' >"${LIGHTNING_LM_COMPUTE_PROFILE_PATH}"
      printf 'I1031 10:00:00.000000 1 fixture.cc:1] COMPUTE_BENCH_FRAME module=lidar_loc frame_id=42 profile_seq=0\n' >>"${LIGHTNING_LM_COMPUTE_PROFILE_PATH}"
      printf 'COMPUTE_PROFILE_SUMMARY received=1 written=1 dropped=0 critical_dropped=0 io_errors=0 truncated=0\n' >>"${LIGHTNING_LM_COMPUTE_PROFILE_PATH}"
      echo "COMPUTE_PROFILE_STATUS path=${LIGHTNING_LM_COMPUTE_PROFILE_PATH} COMPUTE_PROFILE_SUMMARY received=1 written=1 dropped=0 critical_dropped=0 io_errors=0 truncated=0" >&2
    fi
  fi
  echo 'mock algorithm failure' >&2
  exit "${ALGORITHM_EXIT}"
elif [[ "$1 $2 $3" == 'bag list storage' ]]; then
  echo mcap
  exit 0
elif [[ "$1 $2" == 'bag record' ]]; then
  echo "record arguments: ${*:3}"
  sleep 3
  exit 0
elif [[ "$1 $2" == 'topic list' ]]; then
  exit 0
fi
echo "unexpected ROS command: $*" >&2
exit 91
""")
            fake.chmod(0o755)
            (root / "tegrastats").write_text("#!/bin/sh\nexit 0\n")
            (root / "tegrastats").chmod(0o755)
            env = dict(os.environ)
            # Do not inherit field overrides from the shell running this test.
            for name in list(env):
                if name.startswith(("SANY_", "LIGHTNING_LM_")):
                    del env[name]
            env.update({
                "PATH": str(root) + os.pathsep + env["PATH"],
                "LIGHTNING_LM_REPO_DIR": str(REPO),
                "LIGHTNING_LM_CONFIG": str(root / "base.yaml"),
                "LIGHTNING_LM_ROS_SETUP": str(root / "setup.bash"),
                "LIGHTNING_LM_INSTALL_SETUP": str(root / "setup.bash"),
                "LIGHTNING_LM_OUT_ROOT": str(root / "runs"),
                "LIGHTNING_LM_RUN_MODE": run_mode,
                "LIGHTNING_LM_RESOURCE_PROFILE": '0',
                "LIGHTNING_LM_CAUSAL_TRACE": '0',
                "LIGHTNING_LM_COMPUTE_PROFILE_PATH": str(root / 'stale_profile.log'),
                "LEGACY_PROFILE": '1' if legacy_profile else '0',
                "SANY_VEHICLE_CONFIG": str(root / "vehicle.yaml"),
                "SANY_VEHICLE_CALIBRATION": str(root / "vehicle_calibration.yaml"),
                "SANY_WS": str(root),
                "SANY_MAP_PATH": str(selected) if map_override is None else map_override,
                "TOOL_EXIT": str(tool_exit),
                "INTERRUPT_FAULT": '1' if interrupt_fault else '0',
                "PROBE_EXIT": str(probe_exit),
                "ALGORITHM_EXIT": str(algorithm_exit),
                "MAP_MANIFEST_TOOL": str(MANIFEST_TOOL),
                "SANY_RECORD_BAG": '1' if record_bag else '0',
                "SANY_ENABLE_CAN_OBSERVATION": '1' if can else '0',
            })
            if driver_layout is not None:
                env["SANY_LIDAR_LAYOUT"] = driver_layout
            if lidar_count is not None:
                env["SANY_LOC_LIDAR_COUNT"] = str(lidar_count)
            if dual_core is not None:
                env['LIGHTNING_LM_ORIN_DUAL_CORE'] = str(dual_core)
                env.pop('XDG_RUNTIME_DIR', None)
                env.pop('DBUS_SESSION_BUS_ADDRESS', None)
                if session_dir:
                    env.update(XDG_RUNTIME_DIR=session_dir, DBUS_SESSION_BUS_ADDRESS='unix:path=/custom-bus')
                put = root / 'timeout'
                put.write_text("""#!/bin/bash
echo "$XDG_RUNTIME_DIR|$DBUS_SESSION_BUS_ADDRESS|$LIGHTNING_LM_CPU_AFFINITY|$LIGHTNING_LM_BACKGROUND_CPUS" >&2
[[ "$*" == *AllowedCPUs=10-11* ]] && exit 0
echo "拒绝第二个 scope" >&2
exit 1
""")
                put.chmod(0o755)
            if ndt is not None:
                env['LIGHTNING_LM_NDT_THREADS'] = str(ndt)
            if compute_profile is not None:
                env['LIGHTNING_LM_COMPUTE_PROFILE'] = str(compute_profile)
            if imu_override is not None:
                env['SANY_IMU_TOPIC'] = imu_override
            if fixed_map_transform is not None:
                env["SANY_ENABLE_FIXED_MAP_TRANSFORM"] = fixed_map_transform
            if managed:
                env['LIGHTNING_LOC_ROOT'] = str(root)
                env['LIGHTNING_LM_OUT_ROOT'] = str(root / 'runs/loc')
                expired = root / 'runs/loc/sany_lidar_expired'
                expired.mkdir(parents=True)
                os.utime(expired, (1, 1))
                (root / 'runs/loc/sany_lidar_recent').mkdir()
            # Allow cold Python/NumPy imports and metadata I/O on mounted workspaces.
            run = Path(env['LIGHTNING_LM_OUT_ROOT']) / 'test'
            command = ["bash", str(REPO / "scripts/run_sany_lidar_loc.sh"), "test"]
            if interrupt_fault:
                stderr_log = run / "logs/run_loc_online.stderr.log"
                with subprocess.Popen(command, env=env, text=True, stdout=subprocess.PIPE,
                                      stderr=subprocess.PIPE) as child:
                    deadline = time.monotonic() + LAUNCH_TIMEOUT
                    while child.poll() is None and time.monotonic() < deadline:
                        if stderr_log.exists() and "fault ready" in stderr_log.read_text():
                            break
                        time.sleep(.05)
                    child.terminate()
                    stdout, stderr = child.communicate(timeout=5)
                    result = subprocess.CompletedProcess(command, child.returncode, stdout, stderr)
            else:
                result = subprocess.run(command, env=env, text=True, capture_output=True, timeout=LAUNCH_TIMEOUT)
            if managed:
                self.assertFalse(expired.exists(), result.stderr)
            files = {str(path.relative_to(run)): path.read_text()
                     for path in run.rglob("*") if path.is_file()}
            return result, files

    def test_no_fallback_to_installed_registry_or_map(self):
        for extra, expected in ((dict(missing_calibration=True), "vehicle_calibration.yaml"),
                                (dict(map_override=""), "SANY_MAP_PATH"),
                                (dict(map_override="relative"), "SANY_MAP_PATH"),
                                (dict(map_override="/tmp/outside"), "SANY_MAP_PATH"),
                                (dict(lidar_count=2), "SANY_LOC_LIDAR_COUNT")):
            with self.subTest(**extra):
                result, files = self.run_launcher(0, 0, **extra)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(expected, result.stderr)
                self.assertNotIn("logs/input_check.log", files)
                self.assertNotIn("logs/run_loc_online.stdout.log", files)

    def test_driver_master_does_not_force_four_localization_inputs(self):
        result, files = self.run_launcher(0, 0, driver_layout="MASTER")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(files["logs/input_check.log"].count("--lidar "), 3)
        self.assertNotIn("lidar_3", yaml.safe_load(files["config.yaml"])["multi_lidar"]["topics"])

    def test_all_selected_inputs_are_checked(self):
        for count in (3, 4):
            with self.subTest(count=count):
                result, files = self.run_launcher(0, 0, lidar_count=count)
                self.assertEqual(result.returncode, 0, result.stderr)
                snapshot = yaml.safe_load(files["config.yaml"])
                self.assertEqual(snapshot["vehicle_configuration"]["physical_lidar_layout"], "MASTER AND SLAVE")
                self.assertEqual(snapshot["vehicle_configuration"]["lidar_count"], count)
                self.assertEqual(files["logs/input_check.log"].count("--lidar "), count)
                self.assertEqual(snapshot["multi_lidar"]["adaptive_load"]["tracking_lidar_count"], 3)

    def test_exit_rotates_managed_history_and_keeps_exit_code(self):
        result, files = self.run_launcher(0, 17, managed=True)
        self.assertEqual(result.returncode, 17, result.stderr)
        self.assertIn("algorithm_exit_code=17", files["run_metadata.txt"])

    def test_failed_input_check_is_visible_and_never_launches_algorithm(self):
        result, files = self.run_launcher(7, 0)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("required sensor deliveries are unavailable", result.stderr)
        self.assertIn("logs/input_check.log", result.stderr)
        self.assertIn("mock input delivery check", files["logs/input_check.log"])
        self.assertNotIn("logs/run_loc_online.stderr.log", files)

    def test_dual_core_requires_both_scopes_and_preserves_session(self):
        for custom in (None, '/custom-dir'):
            result, files = self.run_launcher(0, 0, dual_core=1, session_dir=custom)
            self.assertNotEqual(result.returncode, 0)
            directory = custom or f'/run/user/{os.getuid()}'
            bus = '/custom-bus' if custom else directory + '/bus'
            self.assertIn(f'{directory}|unix:path={bus}|10-11|11', result.stderr)
            self.assertIn('拒绝第二个 scope', result.stderr)
            self.assertIn('双核模式预检失败', result.stderr)
            self.assertFalse(files)

    def test_invalid_dual_core_profile_cannot_start_localization(self):
        result, files = self.run_launcher(0, 0, dual_core=2)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('LIGHTNING_LM_ORIN_DUAL_CORE', result.stderr)
        self.assertNotIn('logs/run_loc_online.stderr.log', files)

    def test_dual_core_rejects_oversized_ndt_before_launch(self):
        result, files = self.run_launcher(0, 0, dual_core=1, ndt=3)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('LIGHTNING_LM_NDT_THREADS', result.stderr)
        self.assertNotIn('logs/run_loc_online.stderr.log', files)

    def test_algorithm_exit_code_and_logs_are_preserved(self):
        result, files = self.run_launcher(0, 23)
        self.assertEqual(result.returncode, 23, result.stderr)
        self.assertIn("algorithm_exit_code=23", files["run_metadata.txt"])
        self.assertIn("mock algorithm failure", files["logs/run_loc_online.stderr.log"])
        self.assertRegex(files["logs/run_loc_online.stdout.log"], r'--incident_dir=\S+/runs/test/results/incidents')
        self.assertRegex(files["logs/run_loc_online.stdout.log"],
                         r'--output_published_tum=\S+/runs/test/results/trajectory_published_rear_axle\.tum')
        self.assertTrue(files['.run.lock'].strip().isdecimal())
        metadata = dict(line.split('=', 1) for line in files['run_metadata.txt'].splitlines() if '=' in line)
        run = Path(metadata['run_dir'])
        self.assertEqual(Path(metadata['match_failure_dir']), run / 'match_failures')
        self.assertEqual(Path(metadata['incident_dir']), run / 'results/incidents')

    def test_diagnostic_mode_enables_full_profile_by_default(self):
        result, files = self.run_launcher(0, 0, run_mode='diagnostic')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn('compute_profile=1\n', files['run_metadata.txt'])
        self.assertIn('compute_profile_integrity=complete', files['run_metadata.txt'])
        self.assertIn('frame_id=42 profile_seq=0', files['results/compute_profile.log'])
        self.assertNotIn('COMPUTE_BENCH_FRAME', files['logs/run_loc_online.stderr.log'])
        self.assertNotIn('stale_profile.log', files['logs/run_loc_online.stdout.log'])

    def test_diagnostic_profile_can_be_disabled_explicitly(self):
        result, files = self.run_launcher(0, 0, run_mode='diagnostic', compute_profile=0)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn('compute_profile=0\n', files['run_metadata.txt'])
        self.assertIn('profile path: <disabled>', files['logs/run_loc_online.stdout.log'])
        self.assertNotIn('results/compute_profile.log', files)
        self.assertIn('compute_profile_integrity=disabled', files['run_metadata.txt'])

    def test_production_mode_disables_full_profile_by_default(self):
        result, files = self.run_launcher(0, 0)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn('compute_profile=0\n', files['run_metadata.txt'])
        self.assertNotIn('results/compute_profile.log', files)
        self.assertIn('compute_profile_integrity=disabled', files['run_metadata.txt'])

    def test_production_profile_can_be_enabled_explicitly(self):
        result, files = self.run_launcher(0, 0, compute_profile=1)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn('compute_profile_storage=dedicated-v1', files['run_metadata.txt'])
        self.assertIn('compute_profile_record_count=1', files['run_metadata.txt'])
        self.assertIn('compute_profile_integrity=complete', files['run_metadata.txt'])
        self.assertIn('frame_id=42 profile_seq=0', files['results/compute_profile.log'])
        self.assertNotIn('COMPUTE_BENCH_FRAME', files['logs/run_loc_online.stderr.log'])
        self.assertNotIn('stale_profile.log', files['logs/run_loc_online.stdout.log'])

    def test_old_binary_missing_dedicated_file_is_reported_without_copying_or_masking_exit(self):
        result, files = self.run_launcher(0, 23, compute_profile=1, legacy_profile=True)
        self.assertEqual(result.returncode, 23)
        self.assertNotIn('results/compute_profile.log', files)
        self.assertIn('compute_profile_integrity=missing', files['run_metadata.txt'])
        self.assertIn('compute profile evidence is incomplete', result.stderr)

    def test_recording_keeps_only_used_inputs_and_one_pose(self):
        result, files = self.run_launcher(0, 0, record_bag=True, can=False)
        self.assertEqual(result.returncode, 0, result.stderr)
        topics = files['logs/rosbag.stdout.log'].split()
        config = yaml.safe_load(files['config.yaml'])
        inputs = config['multi_lidar']['topics']
        primary = config['multi_lidar']['primary_lidar_id']
        for key, topic in inputs.items():
            self.assertEqual(topic in topics, key.startswith('lidar_') or key == f'imu_{primary}')
        for topic in ('/localization/pose_vel', '/safety/throstle', '/diagnostics/heartbeat/lightning_slam'):
            self.assertIn(topic, topics)
        for topic in ('/localization/fault_status', '/SpeThrCAN4_topic', '/slamPoseRaw_topic', '/tf', '/tf_static', '/rosout'):
            self.assertNotIn(topic, topics)

    def test_enabled_can_and_tf_are_recorded(self):
        result, files = self.run_launcher(0, 0, record_bag=True, can=True, tf=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        topics = files['logs/rosbag.stdout.log'].split()
        for topic in ('/SpeThrCAN4_topic', '/tf', '/tf_static'):
            self.assertIn(topic, topics)

    def test_imu_override_cannot_record_a_different_sensor(self):
        result, files = self.run_launcher(0, 0, imu_override='/wrong/imu')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('does not change the algorithm subscription', result.stderr)
        self.assertNotIn('logs/run_loc_online.stdout.log', files)

    def test_can_is_optional_in_startup_probe(self):
        result, files = self.run_launcher(0, 0)
        self.assertEqual(result.returncode, 0, result.stderr)
        probe = files["logs/input_check.log"]
        self.assertIn("--optional-wheel-speed /SpeThrCAN4_topic", probe)
        self.assertNotIn("--wheel-speed ", probe)
        self.assertIn("--imu ", probe)
        self.assertIn("--lidar ", probe)

    def test_site_transform_is_enabled_only_in_run_snapshot(self):
        result, files = self.run_launcher(0, 0, "1")
        self.assertEqual(result.returncode, 0, result.stderr)
        snapshot = yaml.safe_load(files["config.yaml"])
        self.assertTrue(snapshot["output"]["fixed_map_transform"]["enabled"])
        self.assertEqual(snapshot["output"]["fixed_map_transform"]["translation_xyz"], [10., 20., 30.])
        self.assertIn("map_manifest", snapshot["output"]["fixed_map_transform"]["provenance"])
        shared = yaml.safe_load((REPO / "config/sany/localization.yaml").read_text())
        self.assertFalse(shared["output"]["fixed_map_transform"]["enabled"])

    def test_unusable_map_runs_only_fault_heartbeat_before_sensor_probe(self):
        for extra in (dict(missing_directory=True), dict(missing_manifest=True), dict(invalid_manifest=True)):
            with self.subTest(**extra):
                result, files = self.run_launcher(7, 29, record_bag=True, **extra)
                self.assertEqual(result.returncode, 29, result.stderr)
                self.assertIn("仅发布故障心跳", result.stderr)
                self.assertIn("Map manifest rejected:", files["logs/map_manifest.log"])
                self.assertNotIn("logs/input_check.log", files)
                self.assertNotIn("logs/rosbag.stdout.log", files)
                self.assertIn("map_fault_only=1", files["run_metadata.txt"])
                self.assertIn("map_fault_exit_code=29", files["run_metadata.txt"])
                self.assertIn("mock fault status", files["logs/run_loc_online.stderr.log"])
                self.assertIn("--map_fault_only=true", files["logs/run_loc_online.stdout.log"])
                self.assertNotIn("algorithm arguments:", files["logs/run_loc_online.stdout.log"])

    def test_fault_heartbeat_forwards_stop_to_its_process_group(self):
        result, files = self.run_launcher(7, 0, missing_manifest=True, interrupt_fault=True)
        self.assertEqual(result.returncode, 130, result.stderr)
        self.assertIn("fault stopped", files["logs/run_loc_online.stderr.log"])

    def test_missing_manifest_tool_is_not_a_map_fault(self):
        result, files = self.run_launcher(7, 0, tool_exit=127)
        self.assertEqual(result.returncode, 127, result.stderr)
        self.assertIn("地图检查工具执行失败", result.stderr)
        self.assertNotIn("logs/input_check.log", files)
        self.assertNotIn("logs/run_loc_online.stderr.log", files)

    def test_native_map_disables_shared_site_transform_in_snapshot(self):
        result, files = self.run_launcher(0, 0)
        self.assertEqual(result.returncode, 0, result.stderr)
        snapshot = yaml.safe_load(files["config.yaml"])
        self.assertFalse(snapshot["output"]["fixed_map_transform"]["enabled"])
        self.assertEqual(snapshot["output"]["fixed_map_transform"]["translation_xyz"], [0., 0., 0.])
        self.assertIn("manifest_sha256", snapshot["map_package"])

    def test_legacy_switch_cannot_override_selected_map(self):
        result, files = self.run_launcher(0, 0, "0", aligned_map=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        snapshot = yaml.safe_load(files["config.yaml"])
        self.assertTrue(snapshot["output"]["fixed_map_transform"]["enabled"])
        self.assertIn("deprecated and ignored", result.stderr)

    def test_illegal_site_transform_fails_before_algorithm_start(self):
        result, files = self.run_launcher(0, 0, "yes")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("SANY_ENABLE_FIXED_MAP_TRANSFORM must be 0 or 1", result.stderr)
        self.assertNotIn("logs/run_loc_online.stderr.log", files)


if __name__ == "__main__":
    unittest.main()
