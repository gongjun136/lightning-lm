#!/usr/bin/env python3
"""构造两次重访的竖直立柱，验证姿态约定、同点比较和未匹配区域计分。"""
import argparse
import contextlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
from scipy.spatial.transform import Rotation

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare_passes as tool  # noqa: E402


def write_cloud(path, points):
    # 刻意将强度和数组字段放在坐标中间，检查读取器是否按 PCD 字段计算偏移。
    pts = np.zeros((len(points), 7), dtype="<f4")
    pts[:, [1, 5, 6]] = points
    with path.open("wb") as f:
        f.write(("# .PCD v0.7\nVERSION 0.7\nFIELDS intensity x padding y z\n"
                 "SIZE 4 4 4 4 4\nTYPE F F U F F\nCOUNT 1 1 3 1 1\n"
                 f"WIDTH {len(pts)}\nHEIGHT 1\nPOINTS {len(pts)}\nDATA binary\n").encode())
        f.write(pts.tobytes())


class PassComparisonTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = root = Path(temp.name)
        (root / "complete.txt").write_text("v1 4\n", encoding="ascii")
        (root / "clouds").mkdir()
        il = Rotation.from_euler("y", 27, degrees=True)
        t = np.array([.25, -.08, .03])
        np.savetxt(root / "imu_from_primary.txt", np.r_[t, il.as_quat()][None])
        traj = []
        for i, elapsed in enumerate([0., 1., 10., 11.]):
            ri = Rotation.from_euler("z", 180 if i >= 2 else 0, degrees=True)
            pi = np.array([i % 2 * .1, 0., 0.])
            traj.append(np.r_[1700000000 + elapsed, pi, ri.as_quat()])
            # 一根稳定柱，外加地面、顶部、过近、过远和仅一帧可见的物体。
            pts = [[4.1, 1.1, z] for z in (-1.7, -1.2, -.8, -.2)]
            pts += [[x, 4., -3.] for x in (4., 5., 6.)] + [[2., 3., 1.]]
            pts += [[x, .5, z] for x in (0., 24.) for z in (-1.9, -1.4, -.8)]
            if i % 2 == 0:
                pts += [[6., 1., z] for z in (-1.6, -1.1, -.5)]
            local = il.inv().apply(ri.inv().apply(np.array(pts) - pi) - t)
            write_cloud(root / "clouds" / f"{i}.pcd", local)
        self.poses = np.asarray(traj)
        np.savetxt(root / "keyframes_lio.tum", self.poses)
        np.savetxt(root / "hybrid.tum", self.poses)
        shifted = self.poses.copy()
        shifted[2:, 1] += 2.
        np.savetxt(root / "baseline.tum", shifted)

    def invoke(self, *extra):
        argv = ["--cache-dir", str(self.root), "--output-dir", str(self.root / "out"),
                "--baseline", str(self.root / "baseline.tum"),
                "--hybrid", str(self.root / "hybrid.tum"),
                "--pass-pair", "门洞,0,2,10,12", *extra]
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            tool.main(argv)
        return json.loads((self.root / "out" / "summary.json").read_text(encoding="utf-8"))

    def test_known_displacement_and_extrinsic(self):
        report = self.invoke("--pass-pair", "第二组,0,10,10,12")
        self.assertEqual(len(report["pairs"]), 2)
        p = report["pairs"][0]
        for leg in p["passes"]:
            self.assertEqual(leg["points_kept"], 8)
            self.assertEqual(leg["contributing_frames"], 2)
        for direction in ("a_to_b", "b_to_a"):
            self.assertAlmostEqual(p["baseline"][direction]["p95_m"], 2., places=5)
            self.assertLess(p["hybrid"][direction]["p95_m"], 1e-5)
        self.assertEqual(p["baseline"]["f1"]["0.50m"], 0.)
        self.assertEqual(p["hybrid"]["f1"]["0.10m"], 1.)

    def test_disjoint_support_counts_in_both_directions(self):
        report = tool.compare(np.array([[0., 0.], [10., 0.]]), np.array([[0., 0.]]))
        self.assertEqual(report["a_to_b"]["coverage"]["0.20m"], .5)
        self.assertEqual(report["b_to_a"]["coverage"]["0.20m"], 1.)
        self.assertAlmostEqual(report["f1"]["0.20m"], 2/3)
        self.assertAlmostEqual(report["symmetric_mean_m"], 2.5)

    def test_invalid_intervals_and_no_uprights(self):
        for value in ("bad,1,2,1,3", "bad,1,2,2,inf", "missing", ",0,2,2,3"):
            with self.assertRaises(argparse.ArgumentTypeError):
                tool.parse_pair(value)
        with self.assertRaises(SystemExit):
            self.invoke("--z-min", "3", "--z-max", "5")
        with self.assertRaises(SystemExit):
            self.invoke("--pass-pair", "另一段,0,1,10,12")

    def test_cache_integrity_and_time_match(self):
        path = self.root / "clouds/0.pcd"
        path.write_bytes(path.read_bytes()[:-1])
        with self.assertRaisesRegex(ValueError, "文件长度"):
            tool.read_xyz(path)
        self.poses[-1, 0] += .001
        np.savetxt(self.root / "hybrid.tum", self.poses)
        with self.assertRaisesRegex(ValueError, "时间戳"):
            tool.read_inputs(self.root, self.root / "baseline.tum", self.root / "hybrid.tum")
        (self.root / "complete.txt").write_text("v1 5\n", encoding="ascii")
        with self.assertRaisesRegex(ValueError, "缓存点云数"):
            tool.read_inputs(self.root, self.root / "baseline.tum", self.root / "hybrid.tum")


if __name__ == "__main__":
    unittest.main()
