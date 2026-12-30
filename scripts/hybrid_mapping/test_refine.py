"""混合建图后端的合成回归，不需要车型、场地图或录包。"""
from argparse import Namespace
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
from scipy.spatial.transform import Rotation

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pose_graph as graph  # noqa: E402
import refine  # noqa: E402


def epochs(n=240):
    """按 read_epochs 的列顺序构造 100 Hz、东向 2 m/s 的完整观测。"""
    a = np.zeros((n, 22))
    a[:, 0] = np.arange(n) / 100.
    a[:, 1] = 2 * a[:, 0]
    a[:, 7] = 1
    a[:, 8:11] = (2, 4, .5)
    a[:, 11:17] = (.02, .02, .05, .1, .1, .2)
    a[:, 17:19] = 2
    a[:, 21] = 2e6
    return a


class GatingTest(unittest.TestCase):
    def test_common_rejection_and_gradual_recovery(self):
        for col, invalid in [(8, 3), (9, 2), (10, 9), (21, 8_000_001)]:
            with self.subTest(col=col):
                a = epochs()
                a[100, col] = invalid
                w = refine.epoch_weights(a, .2, .4)
                np.testing.assert_allclose(w[99], 1)
                np.testing.assert_allclose(w[100:120], 0)
                np.testing.assert_allclose(w[140], .5)
                np.testing.assert_allclose(w[170], 1)

    def test_missing_attitude_does_not_drop_position(self):
        a = epochs()
        a[120, 4:8] = np.nan
        w = refine.epoch_weights(a, .1, .2)
        np.testing.assert_array_equal(w[120:130, :3], 1)
        np.testing.assert_array_equal(w[120:130, 3:], 0)
        z, r, _, g = refine.sample(a, np.array([1.195]), w)
        np.testing.assert_allclose(z[0], [2.39, 0, 0])
        np.testing.assert_array_equal(g[0], [1, 1, 1, 0, 0, 0])
        self.assertTrue(np.all(np.isfinite(r)))

    def test_independent_sigma_gates(self):
        a = epochs()
        a[100, 13] = .5  # 仅高程超限
        a[100, 16] = .8  # 仅航向超限
        a[100, 11] = .06  # 东向临界
        w = refine.epoch_weights(a, .1, .2)
        self.assertTrue(0 < w[100, 0] < 1)
        np.testing.assert_array_equal(w[100, 1:], [1, 0, 1, 1, 0])
        np.testing.assert_array_equal(w[105], [1, 1, 0, 1, 1, 0])

    def test_false_fixed_jump_rejects_affected_axis(self):
        a = epochs()
        a[100, 1] += 3
        w = refine.epoch_weights(a, .1, .2)
        np.testing.assert_array_equal(w[99:102, 0], 0)
        np.testing.assert_array_equal(w[99:102, 1:], 1)
        np.testing.assert_array_equal(w[150], 1)

    def test_interpolation_and_loss_of_coverage(self):
        a = epochs()
        a[100, 4:8] *= -1  # 同一旋转的反号四元数
        a = np.delete(a, np.s_[120:140], axis=0)
        t = np.array([-.01, .995, 1.3, 1.42, 1.9, 2.5])
        z, r, std, g = refine.sample(a, t, refine.epoch_weights(a, .1, .2))
        np.testing.assert_allclose(z[1], [1.99, 0, 0])
        np.testing.assert_allclose(r[1], np.eye(3))
        np.testing.assert_allclose(std[1, 3:], np.deg2rad([.1, .1, .2]))
        np.testing.assert_array_equal(g[[1, 4]], 1)
        np.testing.assert_array_equal(g[[0, 2, 3, 5]], 0)


class MotionTest(unittest.TestCase):
    def detect(self, weak, velocity=True, heading=True, excluded=False):
        a = epochs()
        t = a[20:221:20, 0]
        z = np.column_stack([2*t, np.zeros((len(t), 2))])
        r = np.tile(np.eye(3), (len(t), 1, 1))
        steps = np.diff(z, axis=0)
        steps[weak, 0] *= .1
        p = z[0] + np.vstack((np.zeros(3), np.cumsum(steps, axis=0)))
        if not velocity:
            a[:, 18] = 0
        gain = np.ones((len(t), 6))
        if not heading:
            gain[:, 5] = 0
        return refine.motion_faults(a, t, p, r, z, r, gain, np.eye(3), np.zeros(3),
                                    np.full(len(a), excluded, dtype=bool))

    def test_sustained_translation_collapse(self):
        weak, _, scale = self.detect(slice(3, 7))
        np.testing.assert_array_equal(np.flatnonzero(weak), [3, 4, 5, 6])
        self.assertTrue(np.all(scale[weak] > .3))

    def test_short_gap_at_fault_boundary_but_no_long_extrapolation(self):
        a = epochs(701)
        for gap, expected in [(2.6, True), (4., False)]:
            t = np.r_[.1, .3, .5, .7, .9, 1.2, 2., .9+gap, 1.1+gap]
            z = np.c_[2*t, np.zeros((len(t), 2))]
            r = np.tile(np.eye(3), (len(t), 1, 1))
            gain = np.ones((len(t), 6))
            gain[5:7] = 0
            p = .1*z
            p[-1] = p[-2]+z[-1]-z[-2]
            weak, _, _ = refine.motion_faults(a, t, p, r, z, r, gain, np.eye(3), np.zeros(3),
                                               np.zeros(len(a), dtype=bool))
            self.assertEqual(weak[4:7].all(), expected)
            curve = refine.gap_curvature(a, t, gain, weak)
            self.assertEqual(bool(curve), expected)
            if curve:
                ids, coeff, target, _ = curve
                np.testing.assert_allclose((z[ids, :2]*coeff[:, :, None]).sum(1), target, atol=1e-10)

    def test_ambiguous_disagreement_keeps_odometry(self):
        self.assertFalse(self.detect(slice(3, 4))[0].any())
        for kwargs in [dict(velocity=False), dict(heading=False), dict(excluded=True)]:
            with self.subTest(**kwargs):
                self.assertFalse(self.detect(slice(3, 7), **kwargs)[0].any())


class PoseGraphTest(unittest.TestCase):
    def setUp(self):
        self.p = np.array([[0., 0., 1.], [3., 0., 2.], [6., 1., 1.5],
                           [6., 5., 1.8], [3., 6., 1.1], [0., 5., .9], [-1., 2., 1.]])
        n = len(self.p)
        self.r = Rotation.from_euler('z', np.arange(n)[:, None]*.6).as_matrix()
        self.lever = np.array([.8, -.2, .4])
        ib = Rotation.from_rotvec([.2, .3, -.1]).as_matrix()
        idx = np.arange(n)
        i, j = np.r_[idx[:-1], 0], np.r_[idx[1:], n-1]
        std = np.tile([.5, .6, .7, .2, .3, .4], (len(i), 1))
        self.edges = graph.Edges(i, j, graph.apply(graph.inv(self.r[i]), self.p[j] - self.p[i]),
                                 graph.inv(self.r[i]) @ self.r[j], std, i+1 != j)
        self.obs = graph.Anchors(idx, self.p + graph.apply(self.r, self.lever),
                                 self.r @ ib, np.ones((n, 6)), self.lever, ib)
        rng = np.random.default_rng(42)
        self.p0 = self.p + rng.normal(0., .05, self.p.shape)
        self.r0 = Rotation.from_rotvec(rng.normal(0., .025, self.p.shape)).as_matrix() @ self.r

    def test_full_jacobian_with_lever_arm_and_rotation(self):
        # 保持残差在鲁棒核的二次区域，有限差分与求解器采用相同的左乘扰动。
        self.obs.info_sqrt[0, [1, 5]] = 0
        jac, _ = graph.linearize(self.p0, self.r0, self.edges, self.obs)

        def residual(dx):
            p = self.p0 + dx[:, :3]
            r = Rotation.from_rotvec(dx[:, 3:]).as_matrix() @ self.r0
            return graph.linearize(p, r, self.edges, self.obs)[1]

        eps = 1e-6
        columns = []
        for unit in np.eye(6*len(self.p)):
            d = eps * unit.reshape(-1, 6)
            columns.append((residual(d) - residual(-d)) / (2*eps))
        np.testing.assert_allclose(jac.toarray(), np.column_stack(columns), atol=2e-8, rtol=1e-6)

    def test_solver_recovers_poses_with_disabled_observations(self):
        self.obs.info_sqrt[2:4] = 0
        self.obs.antenna[2:4] += 100
        self.obs.info_sqrt[4, 2] = 0
        self.obs.antenna[4, 2] -= 50
        p, r, _ = graph.solve(self.p0, self.r0, self.edges, self.obs)
        np.testing.assert_allclose(p, self.p, atol=1e-7)
        np.testing.assert_allclose(r, self.r, atol=1e-7)

    def test_rigid_registration_accounts_for_antenna(self):
        align = Rotation.from_rotvec([.15, -.23, .41]).as_matrix()
        offset = np.array([12., -7., 3.])
        z = graph.apply(align, self.obs.antenna) + offset
        z[-1] += 50  # 留出点不能影响配准
        valid = np.arange(len(z)) < len(z)-1
        p, r = refine.rigid(self.p, self.r, z, valid, self.lever)
        np.testing.assert_allclose(p, graph.apply(align, self.p) + offset, atol=1e-10)
        np.testing.assert_allclose(r, align @ self.r, atol=1e-10)

    def test_unobservable_world_frame_is_rejected(self):
        line = np.zeros_like(self.p)
        line[:, 0] = np.arange(len(line))
        for n in (4, len(line)):
            with self.subTest(n=n), self.assertRaises(ValueError):
                refine.rigid(line, self.r, line, np.arange(len(line)) < n, np.zeros(3))

    def test_no_cgi_exports_existing_optimized_local_trajectory(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)
            args = Namespace(cache_dir=path, output_dir=path/'result', epochs=None)
            t = np.arange(len(self.p)) + .125
            refine.write_poses(path/'keyframes_lio.tum', t, self.p0, self.r0)
            refine.write_poses(path/'keyframes_opt.tum', t, self.p, self.r)
            marker = path/'complete.txt'
            marker.write_text('v1 0')
            with self.assertRaises(ValueError):
                refine.run(args)
            self.assertFalse(args.output_dir.exists())
            marker.write_text(f'v1 {len(t)}')
            refine.run(args)
            info = json.loads((args.output_dir/'result.json').read_text())
            self.assertEqual((info["mode"], info["frame"]), ("lidar_only", "local"))
            stamps, p, r = refine.read_poses(args.output_dir/'optimized_imu.tum')
            np.testing.assert_array_equal(stamps, t)
            np.testing.assert_allclose(p, self.p)
            np.testing.assert_allclose(r, self.r, atol=1e-10)
            with self.assertRaises(ValueError):
                refine.run(args)


class HoldoutTest(unittest.TestCase):
    def test_withheld_observations_change_scores_but_not_graph(self):
        # 半径 5 m 的圆弧。仅扰动留出区间，验证不会经初始对齐、速度或恢复增益泄漏。
        a = epochs(1601)
        theta = .4*a[:, 0]
        a[:, 1:3] = np.column_stack([5*np.cos(theta), 5*np.sin(theta)])
        a[:, 18:20] = np.column_stack([-2*np.sin(theta), 2*np.cos(theta)])
        q = Rotation.from_euler('z', (theta + np.pi/2)[:, None]).as_quat()
        a[:, 4:8] = q
        with tempfile.TemporaryDirectory() as directory:
            cache = Path(directory)
            cal = dict(point_model='device_output_to_primary_flu', dt_s=0.,
                       q_body_from_lidar_xyzw=[0, 0, 0, 1],
                       lever_a_l_flu_m=[0, 0, 0], rear_to_primary_flu_m=[1, 0, 0])
            (cache/'cal.json').write_text(json.dumps(cal))
            (cache/'imu_from_primary.txt').write_text('0 0 0 0 0 0 1')
            (cache/'mapping.yaml').write_text('{}')
            (cache/'loops.txt').write_text('# synthetic')
            t = a[::20, 0]
            r = Rotation.from_quat(q[::20]).as_matrix()
            for name in ('keyframes_lio', 'keyframes_opt', 'frames_lio'):
                refine.write_poses(cache/(name + '.tum'), t, a[::20, 1:4], r)
            (cache/'complete.txt').write_text(f'v1 {len(t)}')
            (cache/'clouds.sha256').write_text('unused in trajectory test')
            header = ('t,x,y,z,qx,qy,qz,qw,system,satellite,diff_age,sigma_e,sigma_n,sigma_u,'
                      'sigma_roll,sigma_pitch,sigma_yaw,speed,ve,vn,vu,rx_span_ns')

            def run(name):
                file = cache/(name+'.csv')
                np.savetxt(file, a, header=header, delimiter=',', comments='')
                meta = dict(csv_sha256=refine.digest(file), datum='WGS84', complete=len(a),
                            point='device_output_without_external_lever', attitude='FLU_to_fixed_ENU_xyzw',
                            input_height='ellipsoidal', origin_llh=[0, 0, 0])
                file.with_suffix('.json').write_text(json.dumps(meta))
                out = cache/name
                refine.run(Namespace(cache_dir=cache, output_dir=out, epochs=file, calibration=cache/'cal.json',
                                     recovery=.05, fade=.05, spacing=.3, holdout=True))
                report = json.loads((out/'result.json').read_text(encoding='utf-8'))
                return np.loadtxt(out/'optimized_imu.tum'), report['hybrid']['horizontal_m']['maximum']

            first, score = run('clean')
            a[1000:1100, 1] += 2
            a[1000:1100, 18] = 10
            second, changed = run('perturbed')
            np.testing.assert_allclose(first, second, atol=1e-10, rtol=0)
            self.assertLess(score, 1e-6)
            self.assertGreater(changed, 1.)


if __name__ == "__main__":
    unittest.main()
