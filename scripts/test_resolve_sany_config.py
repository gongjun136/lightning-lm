#!/usr/bin/env python3
"""Verify VIN/layout selection, shared parameters and fail-closed vehicle startup."""
import copy
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import yaml
from resolve_sany_config import resolve, required_radar_roles

REPO = Path(__file__).resolve().parents[1]
CONFIG = REPO / "config/sany"


class SanyConfigTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.vehicle = Path(self.temp.name) / "vehicle.yaml"

    def vehicle_config(self, vin="SANLV77EXSH000858", layout="MASTER AND SLAVE"):
        self.vehicle.write_text(yaml.safe_dump({"VIN": vin, "LIDAR": layout}))

    def single_vehicle_calibration(self):
        registry = yaml.safe_load((CONFIG / "calibrations.yaml").read_text())
        profile = next(iter(registry.pop("vehicles").values()))
        registry["extrinsics"] = profile.pop("extrinsics")
        return dict(profile, VIN="TEST_VEHICLE", lidar=registry)

    def test_external_calibration_is_independent_of_wiring_and_old_registry(self):
        profile = self.single_vehicle_calibration()
        profile.update(wheel_speed_scale_mps_per_rpm=0.002, calibration_id="test-calibration")
        path = self.vehicle.parent / "vehicle_calibration.yaml"
        path.write_text(yaml.safe_dump(profile))
        for layout, count in (("MASTER", 3), ("MASTER AND SLAVE", 4)):
            with self.subTest(layout=layout, count=count):
                self.vehicle_config(profile["VIN"], layout)
                original = self.vehicle.read_bytes()
                config = resolve(CONFIG / "localization.yaml", self.vehicle,
                                 vehicle_calibration=path, lidar_count=count)
                vehicle = config["vehicle_configuration"]
                self.assertEqual(vehicle["physical_lidar_layout"], layout)
                self.assertEqual(vehicle["calibration_id"], profile["calibration_id"])
                self.assertEqual(vehicle["lidar_count"], count)
                self.assertEqual(vehicle["calibrations_sha256"], hashlib.sha256(path.read_bytes()).hexdigest())
                self.assertEqual(vehicle["vehicle_config_sha256"], hashlib.sha256(original).hexdigest())
                self.assertEqual(self.vehicle.read_bytes(), original)
                self.assertEqual(config["system"]["wheel_speed_scale_mps_per_rpm"], 0.002)
                self.assertEqual(len(config["multi_lidar"]["extrinsics"]), count)
                self.assertEqual("rear" in required_radar_roles(config), count == 4)
                self.assertEqual(config["multi_lidar"]["adaptive_load"]["cloud_publish_min_lidars"], count)
                self.assertEqual(config["multi_lidar"]["adaptive_load"]["tracking_lidar_count"], 3)

    def test_external_calibration_rejects_mismatched_or_malformed_data(self):
        self.vehicle_config("TEST_VEHICLE", "MASTER")
        path = self.vehicle.parent / "vehicle_calibration.yaml"
        for mutate in (
            lambda c: c.update(VIN="OTHER_VEHICLE"),
            lambda c: c.update(calibration_id=""),
            lambda c: c.update(wheel_speed_scale_mps_per_rpm=-1),
            lambda c: c["lidar"].update(primary_lidar_id=False),
            lambda c: c["lidar"].update(translation_unit="mm"),
            lambda c: c["lidar"].update(transform_convention="other"),
            lambda c: c["lidar"]["extrinsics"]["lidar0"]["T"].__setitem__(3, 1.0),
            lambda c: c["lidar"]["extrinsics"]["lidar3"]["T"].__setitem__(0, 5.0),
            lambda c: c["lidar"]["extrinsics"]["lidar1"]["T"].__setitem__(0, float("nan")),
            lambda c: c["lidar"]["extrinsics"]["lidar1"]["T"].pop(),
        ):
            profile = self.single_vehicle_calibration()
            mutate(profile)
            path.write_text(yaml.safe_dump(profile))
            with self.assertRaises(ValueError):
                resolve(CONFIG / "localization.yaml", self.vehicle,
                        vehicle_calibration=path, lidar_count=3)

    def test_production_disallows_registry_even_for_a_known_vin(self):
        self.vehicle_config()
        output = self.vehicle.parent / "resolved.yaml"
        env = dict(os.environ, LIGHTNING_LM_RUN_MODE="production",
                   SANY_VEHICLE_CALIBRATION=str(self.vehicle.parent / "missing.yaml"))
        command = [sys.executable, str(REPO / "scripts/resolve_sany_config.py"),
                   "--base-config", str(CONFIG / "localization.yaml"),
                   "--vehicle-config", str(self.vehicle), "--output", str(output)]
        for flags in ([], ["--calibrations", str(CONFIG / "calibrations.yaml")]):
            result = subprocess.run(command + flags, env=env, text=True, capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse(output.exists())

    def test_ins_audit_is_inside_run_and_only_clouds_need_calibration(self):
        root = self.vehicle.parent
        self.vehicle_config("TEST_VEHICLE", "MASTER")
        (root / "setup.bash").write_text(":\n")
        ros2 = root / "ros2"
        ros2.write_text("""#!/bin/bash
[[ "$1 $2 $3" == 'run lightning_lm run_loc_online' && "$4" == "--config=$PWD/config.yaml" ]] || exit 71
[[ "$ROS_LOG_DIR" == "$PWD/logs/ros" ]] || exit 72
if flock -xn .run.lock true; then exit 73; fi
echo "mock INS"
""")
        ros2.chmod(0o755)
        env = {k: v for k, v in os.environ.items() if not k.startswith(("SANY_", "LIGHTNING_LM_"))}
        calibration = root / "vehicle_calibration.yaml"
        env.update(PATH=str(root) + os.pathsep + env["PATH"],
                   LIGHTNING_LM_ROS_SETUP=str(root / "setup.bash"),
                   LIGHTNING_LM_INSTALL_SETUP=str(root / "setup.bash"),
                   LIGHTNING_LM_RUN_MODE="production", SANY_VEHICLE_CONFIG=str(self.vehicle),
                   SANY_VEHICLE_CALIBRATION=str(calibration))
        for clouds, calibrated in ((False, False), (True, False), (True, True)):
            with self.subTest(clouds=clouds, calibrated=calibrated):
                site = root / "site.yaml"
                site.write_text(yaml.safe_dump({
                    "system": {"localization_mode": "ins_only"},
                    "ins_only": {"audit_root": "/old/workspace/runs"},
                    "cloud": {"enabled": clouds, "lidar_config": "/old/workspace/missing.yaml"}}))
                if calibrated:
                    calibration.write_text(yaml.safe_dump(self.single_vehicle_calibration()))
                out = root / f"runs-{clouds}-{calibrated}"
                env["LIGHTNING_LM_OUT_ROOT"] = str(out)
                proc = subprocess.run(["bash", str(REPO / "scripts/run_sany_ins_only.sh"), str(site)],
                                      env=env, capture_output=True, text=True, timeout=20)
                run = next(out.glob("sany_ins_*"))
                if clouds and not calibrated:
                    self.assertNotEqual(proc.returncode, 0)
                    self.assertIn("vehicle_calibration.yaml", proc.stderr)
                    self.assertFalse((run / "logs/run_loc_online.stdout.log").exists())
                    continue
                self.assertEqual(proc.returncode, 0, proc.stderr)
                resolved = yaml.safe_load((run / "config.yaml").read_text())
                self.assertEqual(resolved["ins_only"]["audit_root"], str(run))
                self.assertEqual((run / "logs/run_loc_online.stdout.log").read_text().strip(), "mock INS")
                if clouds:
                    path = Path(resolved["cloud"]["lidar_config"])
                    self.assertEqual(path, run / "lidar_config.yaml")
                    self.assertEqual(len(required_radar_roles(yaml.safe_load(path.read_text()))), 3)
                else:
                    self.assertFalse((run / "lidar_config.yaml").exists())

    def test_each_vin_and_layout_for_both_modes(self):
        registry = yaml.safe_load((CONFIG / "calibrations.yaml").read_text())
        for mode in ("mapping", "localization"):
            for vin, profile in registry["vehicles"].items():
                for layout, count in (("MASTER AND SLAVE", 3), ("MASTER", 4)):
                    with self.subTest(mode=mode, vin=vin, layout=layout):
                        self.vehicle_config(vin, layout)
                        result = resolve(CONFIG / f"{mode}.yaml", self.vehicle)
                        multi = result["multi_lidar"]
                        self.assertEqual(required_radar_roles(result),
                                         ["front", "left", "right"] if count == 3
                                         else ["front", "rear", "left", "right"])
                        self.assertEqual(len(multi["topics"]), count * 2)
                        self.assertEqual(multi["extrinsics"], {f"lidar{i}": profile["extrinsics"][f"lidar{i}"] for i in range(count)})
                        self.assertEqual(multi["match_tolerance"], 0.02)
                        self.assertEqual(multi["min_lidars"], 1)
                        self.assertEqual(result["fasterlio"]["livox_point_time_scale"], 1e-9)
                        self.assertNotIn("sany_vehicle_config", result)
                        expected_scale = {"SANLV77EXSH000858": 0.00120639253574024,
                                          "SANLU77E8TH000006": 0.0011687}
                        self.assertEqual(result["system"]["wheel_speed_scale_mps_per_rpm"],
                                         expected_scale[vin])
                        if mode == "localization":
                            system = result["system"]
                            self.assertEqual(system["imu_qos"], {"reliability": "reliable", "depth": 512})
                            self.assertEqual(system["wheel_speed_qos"], {"reliability": "reliable", "depth": 512})
                            self.assertEqual(system["lidar_qos"], {"reliability": "reliable", "depth": 32})
                            self.assertEqual(system["online_sensor_queue_size"], 1024)
                            self.assertEqual(system["online_lidar_loc_queue_size"], 1)
                            load = multi["adaptive_load"]
                            self.assertEqual(load["cloud_publish_min_lidars"], count)
                            self.assertEqual(load["tracking_min_lidars"], 1)
                            self.assertEqual(load["relocalization_min_lidars"], 1)
                            self.assertEqual(load["tracking_lidar_count"], 3)
                            self.assertEqual(load["lio_point_budgets"], [1500, 1200, 1000])
                            self.assertEqual(load["ndt_degraded_point_budgets"], [2500, 2000])
                            self.assertEqual(result["compute_budget"]["ndt_max_points"], 3500)
                            self.assertEqual(result["compute_budget"]["ndt_retry_max_points"], 2500)

    def test_radar_topology_rejects_inconsistent_snapshot(self):
        self.vehicle_config()
        resolved = resolve(CONFIG / "localization.yaml", self.vehicle)
        for mutation in (
            lambda c: c.update(vehicle_configuration=None),
            lambda c: c["vehicle_configuration"].update(lidar_count=4),
            lambda c: c["vehicle_configuration"].update(LIDAR="SLAVE"),
            lambda c: c["multi_lidar"].update(enabled=False),
            lambda c: c["multi_lidar"]["topics"].pop("lidar_2"),
            lambda c: c["multi_lidar"]["topics"].update(lidar_3="/extra"),
            lambda c: c["multi_lidar"]["topics"].update(lidar_2=c["multi_lidar"]["topics"]["lidar_1"]),
        ):
            broken = copy.deepcopy(resolved)
            mutation(broken)
            with self.assertRaises(ValueError):
                required_radar_roles(broken)
        with self.assertRaises(ValueError):
            required_radar_roles(yaml.safe_load((CONFIG / "localization.yaml").read_text()))
        self.assertEqual(required_radar_roles({}), ["front", "rear", "left", "right"])

    def test_algorithm_parameters_are_shared_across_vehicles(self):
        self.vehicle_config()
        old = resolve(CONFIG / "localization.yaml", self.vehicle)
        self.vehicle_config("SANLU77E8TH000006", "MASTER")
        new = resolve(CONFIG / "localization.yaml", self.vehicle)
        for result in (old, new):
            result.pop("vehicle_configuration")
            result["system"].pop("wheel_speed_scale_mps_per_rpm")
            result["multi_lidar"].pop("extrinsics")
            result["multi_lidar"].pop("topics")
            result["multi_lidar"]["adaptive_load"].pop("cloud_publish_min_lidars")
        self.assertEqual(old, new)
        self.assertEqual(old["relocalization"]["backend"], "solid_kiss")
        self.assertEqual(old["relocalization"]["refinement_backend"], "plane_icp")
        self.assertFalse(old["output"]["fixed_map_transform"]["enabled"])

    def test_real_new_vehicle_vin_selects_confirmed_calibration(self):
        self.vehicle_config("SANLU77E8TH000006", "MASTER")
        result = resolve(CONFIG / "localization.yaml", self.vehicle)
        self.assertEqual(result["vehicle_configuration"]["VIN"], "SANLU77E8TH000006")
        self.assertEqual(result["vehicle_configuration"]["calibration_id"], "user_provided_20261010_v1")
        self.assertEqual(result["vehicle_configuration"]["lidar_count"], 4)
        self.assertIn("lidar_3", result["multi_lidar"]["topics"])

    def test_missing_unknown_or_illegal_vehicle_fails(self):
        with self.assertRaises(OSError):
            resolve(CONFIG / "localization.yaml", self.vehicle)
        for vin, layout in (("UNKNOWN", "MASTER"), (None, "MASTER"),
                            ("SW956ELCG0858", "MASTER"), ("SANLU77E8TH000006", "SLAVE")):
            self.vehicle_config(vin, layout)
            with self.assertRaises(ValueError):
                resolve(CONFIG / "localization.yaml", self.vehicle)

    def test_site_output_transform_override_preserves_shared_default(self):
        self.vehicle_config()
        original = (CONFIG / "localization.yaml").read_bytes()
        default = resolve(CONFIG / "localization.yaml", self.vehicle)
        enabled = resolve(CONFIG / "localization.yaml", self.vehicle, fixed_map_transform=1)
        disabled = resolve(CONFIG / "localization.yaml", self.vehicle, fixed_map_transform=0)
        self.assertFalse(default["output"]["fixed_map_transform"]["enabled"])
        self.assertTrue(enabled["output"]["fixed_map_transform"]["enabled"])
        self.assertFalse(disabled["output"]["fixed_map_transform"]["enabled"])
        self.assertTrue(enabled["vehicle_configuration"]["fixed_map_transform_override"])
        self.assertEqual(enabled["output"]["fixed_map_transform"]["translation_xyz"],
                         default["output"]["fixed_map_transform"]["translation_xyz"])
        self.assertEqual((CONFIG / "localization.yaml").read_bytes(), original)

    def test_invalid_calibration_is_rejected(self):
        registry = yaml.safe_load((CONFIG / "calibrations.yaml").read_text())
        broken = copy.deepcopy(registry)
        broken["vehicles"]["SANLU77E8TH000006"]["extrinsics"]["lidar1"]["T"][0] = 2
        path = Path(self.temp.name) / "broken.yaml"
        path.write_text(yaml.safe_dump(broken))
        self.vehicle_config("SANLU77E8TH000006", "MASTER")
        with self.assertRaises(ValueError):
            resolve(CONFIG / "localization.yaml", self.vehicle, path)

    def test_invalid_wheel_speed_scale_is_rejected(self):
        registry = yaml.safe_load((CONFIG / "calibrations.yaml").read_text())
        path = Path(self.temp.name) / "broken.yaml"
        self.vehicle_config("SANLU77E8TH000006", "MASTER")
        for value in (None, 0, -1, float("nan"), float("inf"), True, "0.0011687"):
            with self.subTest(value=value):
                broken = copy.deepcopy(registry)
                profile = broken["vehicles"]["SANLU77E8TH000006"]
                if value is None:
                    profile.pop("wheel_speed_scale_mps_per_rpm")
                else:
                    profile["wheel_speed_scale_mps_per_rpm"] = value
                path.write_text(yaml.safe_dump(broken))
                with self.assertRaisesRegex(ValueError, "wheel_speed_scale_mps_per_rpm"):
                    resolve(CONFIG / "localization.yaml", self.vehicle, path)

    def test_run_snapshot_is_immutable(self):
        self.vehicle_config()
        output = Path(self.temp.name) / "runtime.yaml"
        command = [sys.executable, str(REPO / "scripts/resolve_sany_config.py"), "--base-config", str(CONFIG / "mapping.yaml"),
                   "--vehicle-config", str(self.vehicle), "--output", str(output)]
        self.assertEqual(subprocess.run(command, capture_output=True).returncode, 0)
        original = output.read_bytes()
        self.assertNotEqual(subprocess.run(command, capture_output=True).returncode, 0)
        self.assertEqual(output.read_bytes(), original)


if __name__ == "__main__":
    unittest.main()
