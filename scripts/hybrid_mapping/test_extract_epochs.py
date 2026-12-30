"""离线历元提取回归。无需 ROS 环境或实车数据。"""
from __future__ import annotations

import csv
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import extract_epochs as ep  # noqa: E402


def gps(ms):
    return (2300 << 48) | (ms << 16)


def synthetic(n=4):
    # 两个不同时间域，验证时间一致性按相邻增量判断。
    rx = 10**18
    data = {}
    values = {
        803: (2 << 56) | (4 << 40) | (150 << 16),
        805: ((-2500) & 0xffffffff) << 32,
        806: (100 << 44) | (200 << 24) | (300 << 4),
        807: (0xffff << 48) | (32 << 32) | (0xfffe << 16) | 0xffe0,
        808: (5 << 48) | (6 << 32) | (7 << 16),
        810: (9000 << 48) | (0xff9c << 32) | (200 << 16),
        811: (1300 << 44) | (200 << 24) | (300 << 4),
        813: (-12000000000) & 0xffffffffffffffff,
        814: 3000000000,
    }
    for k in ep.REQUIRED:
        rows = []
        for i in range(n):
            r = rx + i * ep.PERIOD_NS + (k - 800) * 100_000
            rows.append((r + 2_000_000, r, gps(i*10) if k == 800 else values[k]))
        data[k] = np.array(rows, dtype=ep.RAW)
    return data


class EpochTest(unittest.TestCase):
    def test_complete_and_utc(self):
        t, seq, rx, span, fields, meta = ep.assemble(synthetic())
        self.assertEqual(meta["complete"], 3)
        self.assertEqual(meta["events_nonexclusive"]["unsealed_eof"], 1)
        np.testing.assert_array_equal(np.diff(t), ep.PERIOD_NS)
        np.testing.assert_array_equal(seq, [1, 2, 3])
        np.testing.assert_array_equal(span, 1400000)
        self.assertEqual(t[0], (315964800 + 2300 * 604800 - 18) * ep.NS)
        self.assertNotEqual(t[0], rx[0])
        self.assertEqual(ep.gps_ns(gps(0), 17), t[0] + ep.NS)
        self.assertIsNone(ep.gps_ns(gps(604800000), 18))
        self.assertIsNone(ep.gps_ns(0, 18))
        self.assertIsNone(ep.gps_ns(65535 << 48, 18))

    def test_decode_signed_fields_and_axis_order(self):
        data = ep.decode(ep.assemble(synthetic())[4])
        expected = dict(heading=90., pitch=-1., roll=2., latitude=30., longitude=-120., altitude=-2.5,
                        ve=-.01, vn=.32, vu=-.02, speed=.32, diff_age=1.5, system=2, satellite=4,
                        sigma_roll=.03, sigma_pitch=.02, sigma_yaw=.13, sigma_e=.01, sigma_n=.02,
                        sigma_u=.03, sigma_ve=.005, sigma_vn=.006, sigma_vu=.007)
        for k, v in expected.items():
            np.testing.assert_allclose(data[k], v, err_msg=k)

    def test_missing_duplicate_no_carry_over(self):
        for k in sorted(ep.REQUIRED - {800}):
            frames = synthetic()
            frames[k] = frames[k][[0, 2, 2, 3]]
            _, ids, _, _, _, info = ep.assemble(frames)
            np.testing.assert_array_equal(ids, [1])
            self.assertEqual(info["events_nonexclusive"][f"duplicate_{k}"], 1)

    def test_span_and_end_boundary(self):
        frames = synthetic()
        frames[814]["rx"][:2] = frames[800]["rx"][:2] + np.array([ep.SPAN_NS, ep.SPAN_NS+1])
        np.testing.assert_array_equal(ep.assemble(frames)[1], [1, 3])
        frames[802] = frames[814][[0]].copy()
        frames[802]["rx"] += 1
        np.testing.assert_array_equal(ep.assemble(frames)[1], [3])
        frames = synthetic()
        frames[814]["rx"][0] = frames[800]["rx"][1]
        np.testing.assert_array_equal(ep.assemble(frames)[1], [3])

    def test_lost_boundary_and_reacquisition(self):
        frames = synthetic(8)
        frames[800] = np.delete(frames[800], 2)
        np.testing.assert_array_equal(ep.assemble(frames)[1], [1, 3, 4, 5, 6])
        frames = synthetic(8)
        for i in range(2, 8):
            frames[800]["value"][i] = gps(i*10+100)
        info = ep.assemble(frames)
        np.testing.assert_array_equal(info[1], [1, 3, 4, 5])
        self.assertEqual(info[-1]["events_nonexclusive"]["reacquisition"], 1)
        frames = synthetic(5)
        frames[800]["value"][2] = frames[800]["value"][1]
        np.testing.assert_array_equal(ep.assemble(frames)[1], [1, 3])

    def test_invalid_input_is_rejected(self):
        frames = synthetic()
        frames[803]["rx"][1] = frames[803]["rx"][0] - 1
        with self.assertRaises(ValueError):
            ep.assemble(frames)
        del frames[803]
        with self.assertRaises(ValueError):
            ep.assemble(frames)
        with self.assertRaises(ValueError):
            ep.assemble(synthetic(1))
        with tempfile.TemporaryDirectory() as directory:
            file = Path(directory) / "800.raw"
            file.write_bytes(b"\0")
            with self.assertRaises(ValueError):
                ep.read_raw(file.parent)

    def test_unfrozen_candidate_and_low_quality_retained(self):
        frames = synthetic(104)
        frames[807]["value"] = 0
        frames[803]["value"][0] = (3 << 56) | (3 << 40)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)
            for k, rows in frames.items():
                rows.tofile(path / f"{k}.raw")
            data = ep.read_raw(path)
            output = path / "run.csv"
            ep.extract(data, output, geoid=10.)
            info = json.loads(output.with_suffix(".json").read_text(encoding="utf-8"))
            self.assertFalse(info["origin_frozen"])
            np.testing.assert_allclose(info["origin_llh"], [30., -120., 7.5])
            self.assertEqual(info["origin_interval_ns"][0], info["start_ns"] + ep.PERIOD_NS)
            with output.open(encoding="utf-8") as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(len(rows), 103)
            self.assertEqual(rows[0]["satellite"], "3")
            np.testing.assert_allclose([float(rows[0][k]) for k in ("x","y","z")], 0., atol=1e-8)
            with self.assertRaises(ValueError):
                ep.extract(data, output)
            with self.assertRaises(ValueError):
                ep.extract(synthetic(), path / "unstable.csv")
            ep.extract(synthetic(), path / "fixed.csv", origin=[30., -120., -2.5])
            self.assertEqual(json.loads((path / "fixed.json").read_text())["origin_source"], "explicit")


if __name__ == "__main__":
    unittest.main()
