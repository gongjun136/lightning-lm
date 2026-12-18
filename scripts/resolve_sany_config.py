#!/usr/bin/env python3
"""Resolve SANY calibration and active localization inputs for an immutable run snapshot."""
import argparse
import copy
import hashlib
import os
from pathlib import Path

import numpy as np
import yaml


LAYOUTS = {"MASTER AND SLAVE": 3, "MASTER": 4}


def load_snapshot(path):
    """Hash exactly the bytes used by this launch, even during a configuration update."""
    data = Path(path).read_bytes()
    value = yaml.safe_load(data)
    if not isinstance(value, dict):
        raise ValueError(f"Expected YAML mapping: {path}")
    return value, hashlib.sha256(data).hexdigest()


def load(path):
    return load_snapshot(path)[0]


def required_radar_roles(config):
    """Match Safety's immutable vehicle snapshot; never infer deployment from live topics."""
    if "sany_vehicle_config" in config:
        raise ValueError("Resolve SANY vehicle configuration before checking radar diagnostics")
    if "vehicle_configuration" not in config:
        return ["front", "rear", "left", "right"]
    vehicle = config["vehicle_configuration"]
    if not isinstance(vehicle, dict):
        raise ValueError("SANY vehicle_configuration must be a mapping")
    count = LAYOUTS.get(vehicle.get("LIDAR"))
    if count is None or vehicle.get("lidar_count") != count:
        raise ValueError("Inconsistent SANY LIDAR layout/count")
    multi = config.get("multi_lidar", {})
    if (not isinstance(multi, dict) or multi.get("enabled") is not True
            or type(multi.get("primary_lidar_id")) is not int or multi["primary_lidar_id"] != 0):
        raise ValueError("SANY radar diagnostics require enabled multi_lidar with primary 0")
    topics = multi.get("topics", {})
    expected = {f"{kind}_{i}" for i in range(count) for kind in ("lidar", "imu")}
    if (not isinstance(topics, dict) or set(topics) != expected
            or any(not isinstance(v, str) or not v for v in topics.values())
            or len({topics[f"lidar_{i}"] for i in range(count)}) != count):
        raise ValueError("SANY radar topics do not match vehicle layout")
    return ["front", "rear", "left", "right"] if count == 4 else ["front", "left", "right"]


def resolve(base_path, vehicle_path, calibration_path=None, fixed_map_transform=None, *,
            vehicle_calibration=None, lidar_count=None):
    """Field launches pass a single-vehicle file. Offline tools may still use a VIN registry."""
    base_path, vehicle_path = Path(base_path).resolve(), Path(vehicle_path).resolve()
    base, base_sha = load_snapshot(base_path)
    vehicle, vehicle_sha = load_snapshot(vehicle_path)
    vin = vehicle.get("VIN")
    layout = vehicle.get("LIDAR")
    if not isinstance(vin, str) or not vin.strip():
        raise ValueError("vehicle_config.yaml requires a non-empty VIN")
    vin = vin.strip()
    if layout not in LAYOUTS:
        raise ValueError("LIDAR must be 'MASTER AND SLAVE' or 'MASTER'")
    count = LAYOUTS[layout] if lidar_count is None else lidar_count
    if type(count) is not int or count not in (3, 4):
        raise ValueError("SANY_LOC_LIDAR_COUNT must be 3 or 4")

    if vehicle_calibration is not None:
        if calibration_path is not None:
            raise ValueError("Supply only one calibration source")
        calibration_path = Path(vehicle_calibration).resolve()
        profile, calibration_sha = load_snapshot(calibration_path)
        if profile.get("VIN") != vin:
            raise ValueError("VIN mismatch between vehicle configuration and calibration")
        lidar = profile.get("lidar")
        if not isinstance(lidar, dict):
            raise ValueError("vehicle_calibration.yaml requires a lidar mapping")
        extrinsics = lidar.get("extrinsics")
    else:
        calibration_path = (Path(calibration_path) if calibration_path else
                            base_path.parent / base["sany_vehicle_config"]["calibrations"]).resolve()
        lidar, calibration_sha = load_snapshot(calibration_path)
        if vin not in lidar.get("vehicles", {}):
            raise ValueError(f"Unknown VIN: {vin}; add its verified calibration before launch")
        profile = lidar["vehicles"][vin]
        extrinsics = profile.get("extrinsics")

    if (lidar.get("transform_convention") != "T_primary_from_lidar_row_major"
            or lidar.get("translation_unit") != "m" or type(lidar.get("primary_lidar_id")) is not int
            or lidar["primary_lidar_id"] != 0):
        raise ValueError("Unsupported SANY calibration convention, unit or primary LiDAR")
    if not isinstance(profile.get("calibration_id"), str) or not profile["calibration_id"].strip():
        raise ValueError("A non-empty calibration_id is required")
    if not isinstance(extrinsics, dict):
        raise ValueError("Missing LiDAR extrinsics")
    wheel_speed_scale = profile.get("wheel_speed_scale_mps_per_rpm")
    if (isinstance(wheel_speed_scale, bool)
            or not isinstance(wheel_speed_scale, (int, float))
            or not np.isfinite(wheel_speed_scale) or wheel_speed_scale <= 0):
        raise ValueError(f"Invalid wheel_speed_scale_mps_per_rpm for VIN: {vin}")
    for index in range(4):
        sensor = extrinsics.get(f"lidar{index}")
        values = sensor.get("T") if isinstance(sensor, dict) else None
        if (not isinstance(values, list) or len(values) != 16
                or any(type(v) not in (int, float) for v in values)):
            raise ValueError(f"Expected 16 numeric row-major entries for lidar{index}.T")
        matrix = np.asarray(values, dtype=float).reshape(4, 4)
        rotation = matrix[:3, :3]
        if (not np.isfinite(matrix).all()
                or not np.allclose(matrix[3], [0, 0, 0, 1], rtol=0, atol=1e-9)
                or not np.allclose(rotation.T @ rotation, np.eye(3), rtol=0, atol=1e-6)
                or abs(np.linalg.det(rotation) - 1) > 1e-6):
            raise ValueError(f"Invalid calibration transform: {vin}/lidar{index}")
        if index == 0 and not np.allclose(matrix, np.eye(4), rtol=0, atol=1e-9):
            raise ValueError("Primary LiDAR calibration must be identity")
    result = copy.deepcopy(base)
    result.pop("sany_vehicle_config", None)
    result.setdefault("system", {})["wheel_speed_scale_mps_per_rpm"] = wheel_speed_scale
    multi = result["multi_lidar"]
    if not multi.get("enabled") or multi.get("primary_lidar_id") != 0:
        raise ValueError("SANY requires enabled multi_lidar and primary_lidar_id: 0")
    # Topics describe the hardware once; only active sensors survive in the run snapshot.
    topics = multi["topics"]
    multi["topics"] = {key: topics[key] for index in range(count)
                       for key in (f"lidar_{index}", f"imu_{index}")}
    multi["extrinsics"] = {f"lidar{index}": copy.deepcopy(extrinsics[f"lidar{index}"])
                            for index in range(count)}
    if multi.get("adaptive_load", {}).get("enabled"):
        multi["adaptive_load"]["cloud_publish_min_lidars"] = count
        multi["adaptive_load"]["cloud_publish_require_primary"] = True
    result["vehicle_configuration"] = {
        "VIN": vin, "DEVICE_CODE": vehicle.get("DEVICE_CODE"),
        # C++ diagnostics read LIDAR as the effective input layout. Preserve wiring separately.
        "physical_lidar_layout": layout, "LIDAR": "MASTER" if count == 4 else "MASTER AND SLAVE",
        "lidar_count": count, "calibration_id": profile["calibration_id"],
        "vehicle_config_path": str(vehicle_path), "vehicle_config_sha256": vehicle_sha,
        "base_config_path": str(base_path), "base_config_sha256": base_sha,
        "calibrations_path": str(calibration_path), "calibrations_sha256": calibration_sha,
        "transform_convention": lidar["transform_convention"], "translation_unit": "m",
    }
    if fixed_map_transform is not None:
        transform = result.get("output", {}).get("fixed_map_transform")
        if not isinstance(transform, dict):
            raise ValueError("output.fixed_map_transform is required for the site override")
        transform["enabled"] = bool(fixed_map_transform)
        result["vehicle_configuration"]["fixed_map_transform_override"] = bool(fixed_map_transform)
    required_radar_roles(result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base-config", required=True, type=Path)
    parser.add_argument("--vehicle-config", type=Path, default=Path("/opt/conf/vehicle_config.yaml"))
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--calibrations", type=Path, help="Offline VIN registry")
    source.add_argument("--vehicle-calibration", type=Path, help="Single-vehicle field calibration")
    parser.add_argument("--lidar-count", type=int, choices=(3, 4), help="Active localization inputs")
    parser.add_argument("--ins-cloud-template", type=Path, help="Installed LiDAR template for INS clouds")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--fixed-map-transform", type=int, choices=(0, 1),
                        help="Override only the run snapshot's output transform; keep the shared YAML unchanged")
    parser.add_argument("--ins-site", action="store_true", help="Resolve an INS site's shared LiDAR cloud configuration")
    args = parser.parse_args()
    if os.environ.get("LIGHTNING_LM_RUN_MODE") == "production":
        if args.calibrations:
            parser.error("Production requires a single-vehicle calibration")
        if args.vehicle_calibration is None:
            args.vehicle_calibration = Path(os.environ.get("SANY_VEHICLE_CALIBRATION",
                                                           "/opt/conf/vehicle_calibration.yaml"))
    options = dict(vehicle_calibration=args.vehicle_calibration, lidar_count=args.lidar_count)
    try:
        if args.ins_site:
            result = load(args.base_config)
            if (result.get("system", {}).get("localization_mode") != "ins_only"
                    or not isinstance(result.get("ins_only"), dict)):
                raise ValueError("INS site requires system.localization_mode: ins_only and ins_only parameters")
            result["ins_only"]["audit_root"] = str(args.output.parent.resolve())
            cloud = result.get("cloud", {})
            if cloud.get("enabled") and (args.ins_cloud_template or cloud.get("lidar_config")):
                lidar_path = args.ins_cloud_template or (args.base_config.parent / cloud["lidar_config"]).resolve()
                if args.ins_cloud_template or load(lidar_path).get("sany_vehicle_config"):
                    lidar_result = resolve(lidar_path, args.vehicle_config, args.calibrations, **options)
                    lidar_output = args.output.parent / "lidar_config.yaml"
                    lidar_output.parent.mkdir(parents=True, exist_ok=True)
                    with lidar_output.open("x", encoding="utf-8") as stream:
                        yaml.safe_dump(lidar_result, stream, sort_keys=False, allow_unicode=True)
                    cloud["lidar_config"] = str(lidar_output.resolve())
                else:
                    cloud["lidar_config"] = str(lidar_path)
        else:
            result = resolve(args.base_config, args.vehicle_config, args.calibrations,
                             args.fixed_map_transform, **options)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("x", encoding="utf-8") as stream:
            yaml.safe_dump(result, stream, sort_keys=False, allow_unicode=True)
    except (ValueError, KeyError, TypeError, OverflowError, OSError, yaml.YAMLError) as error:
        parser.exit(2, f"SANY vehicle configuration rejected: {error}\n")
    print(str(args.output.resolve()))


if __name__ == "__main__":
    main()
