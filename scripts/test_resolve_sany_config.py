#!/usr/bin/env python3
"""Verify VIN/layout selection, shared parameters and fail-closed vehicle startup."""
import copy
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import yaml
from prepare_sany_dual_core_site import prepare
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

    def test_dual_core_site_matches_production_settings(self):
        self.vehicle_config()
        root = Path(self.temp.name)
        release = root / "release"
        prepare(release, str(release), "test_map")
        path = release / "site/localization.yaml"
        self.assertEqual(path.read_bytes(), (CONFIG / "localization.yaml").read_bytes())
        actual = resolve(path, self.vehicle, CONFIG / "calibrations.yaml")
        expected = resolve(CONFIG / "localization.yaml", self.vehicle)
        for config in (actual, expected):
            config["vehicle_configuration"].pop("base_config_path")
        self.assertEqual(actual, expected)
        self.assertEqual(actual["multi_lidar"]["adaptive_load"]["tracking_lidar_count"], 3)
        self.assertEqual(required_radar_roles(actual), ["front", "left", "right"])
        self.assertEqual(actual["multi_lidar"]["adaptive_load"]["cloud_publish_min_lidars"], 3)

        # 用模拟入口检查最终传给定位脚本的环境，不需要 ROS 或实车。
        repo = release / "src/lightning-lm"
        (repo / "config").mkdir(parents=True)
        (repo / "config/sany").symlink_to(CONFIG, target_is_directory=True)
        (repo / "scripts").mkdir()
        (repo / "scripts/run_sany_lidar_loc.sh").write_text(
            'printf "%s\\n" "$LIGHTNING_LM_RUN_MODE" "$LIGHTNING_LM_ORIN_DUAL_CORE" '
            '"$LIGHTNING_LM_LIO_THREADS" "$LIGHTNING_LM_LIO_MATCH_THREADS" "$LIGHTNING_LM_NDT_THREADS" "$LIGHTNING_LM_CONFIG" '
            '"$LIGHTNING_LM_INSTALL_SETUP" "$SANY_MAP_PATH" "$SANY_RECORD_BAG" "$1"\n')
        workspace = root / ".config/sany"
        workspace.mkdir(parents=True)
        (workspace / "workspace.bash").write_text('export SANY_WS="$HOME"\n')
        result = subprocess.run(["bash", str(release / "run_loc.sh"), "probe"],
                                env={"HOME": str(root), "PATH": "/usr/bin:/bin"},
                                check=True, text=True, capture_output=True)
        self.assertEqual(result.stdout.splitlines(), [
            "production", "1", "1", "2", "2", str(path), str(release / "install/setup.bash"),
            str(root / "maps/test_map"), "0", "probe"])

    def test_dual_core_site_preserves_custom_tracking_and_budgets(self):
        root = Path(self.temp.name)
        template = yaml.safe_load((CONFIG / "localization.yaml").read_bytes())
        (root / "run_loc_dual_core.sh.in").write_bytes((CONFIG / "run_loc_dual_core.sh.in").read_bytes())
        load = template["multi_lidar"]["adaptive_load"]
        load["ndt_degraded_point_budgets"] = [2300, 1800]
        template["compute_budget"]["ndt_retry_max_points"] = 2300
        for count in (0, 1, 2, 4):
            with self.subTest(count=count), patch("prepare_sany_dual_core_site.CONFIG", root):
                self.vehicle_config(layout="MASTER" if count == 4 else "MASTER AND SLAVE")
                load["tracking_lidar_count"] = count
                load["tracking_min_lidars"] = load["relocalization_min_lidars"] = 2 if count == 2 else 1
                source = ("# 保留现场配置\n" + yaml.safe_dump(template, sort_keys=False)).encode("utf-8")
                (root / "localization.yaml").write_bytes(source)
                release = root / f"release-{count}"
                prepare(release, str(release), "test_map")
                path = release / "site/localization.yaml"
                self.assertEqual(path.read_bytes(), source)
                actual = resolve(path, self.vehicle, CONFIG / "calibrations.yaml")
                self.assertEqual(actual["multi_lidar"]["adaptive_load"]["tracking_lidar_count"], count)
                self.assertEqual(actual["multi_lidar"]["adaptive_load"]["ndt_degraded_point_budgets"],
                                 [2300, 1800])
                self.assertEqual(actual["compute_budget"]["ndt_retry_max_points"], 2300)

    def test_dual_core_site_rejects_invalid_tracking_count_before_staging(self):
        root = Path(self.temp.name)
        template = yaml.safe_load((CONFIG / "localization.yaml").read_bytes())
        load = template["multi_lidar"]["adaptive_load"]
        output = root / "release"
        for count in (-1, 5, True, 1.5, 1):
            with self.subTest(count=count), patch("prepare_sany_dual_core_site.CONFIG", root):
                load["tracking_min_lidars"] = load["relocalization_min_lidars"] = 2
                load["tracking_lidar_count"] = count
                (root / "localization.yaml").write_text(yaml.safe_dump(template), encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "tracking_lidar_count"):
                    prepare(output, str(output), "test_map")
                self.assertFalse(output.exists())

    def test_runtime_only_site(self):
        with tempfile.TemporaryDirectory() as tmp:
            release = Path(tmp) / "release"
            prepare(release, "/opt/release", "test_map", runtime_only=True)
            entry = (release / "run_loc.sh").read_text()
            self.assertNotIn("/src/", entry)
            self.assertIn("/opt/release/runtime", entry)
            runtime = release / "runtime"
            self.assertTrue((runtime / "scripts/run_sany_lidar_loc.sh").is_file())
            self.assertTrue((runtime / "scripts/diagnose_contract.json").is_file())
            self.assertEqual((runtime / "config/sany/localization.yaml").read_bytes(),
                             (release / "site/localization.yaml").read_bytes())
            self.assertFalse((runtime / ".git").exists())
            self.assertFalse((runtime / "src").exists())

    def test_dual_core_site_rejects_unsafe_inputs_and_existing_output(self):
        output = Path(self.temp.name) / "staging"
        for release, name in [("relative", "map"), ("/x/../y", "map"), ("/x", "../map"),
                              ('/x"$HOME', "map"), ("/x", "$(id)")]:
            with self.subTest(release=release, name=name), self.assertRaises(ValueError):
                prepare(output, release, name)
        self.assertFalse(output.exists())
        output.mkdir()
        with self.assertRaises(FileExistsError):
            prepare(output, "/opt/release", "map")
        self.assertEqual(list(output.iterdir()), [])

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
