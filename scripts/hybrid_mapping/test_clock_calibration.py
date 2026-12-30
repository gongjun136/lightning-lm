"""已知时差、漂移和坏数据的回归，不依赖真实录包。"""
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.spatial.transform import Rotation

sys.path.insert(0, str(Path(__file__).resolve().parent))
import clock_calibration as c


def synthetic(bias=.017, ppm=0., duration=400):
    rng = np.random.default_rng(353)
    grid = np.arange(duration*200)/200.
    # 同一实际运动，坐标轴不同，两设备分别以 200 Hz / 100 Hz 采样。
    w = gaussian_filter1d(rng.normal(size=(len(grid), 3)), 12, axis=0)*.2
    lidar = grid+1_700_000_000.
    gps = lidar[::2]+bias+(grid[::2]-duration/2)*ppm*1e-6
    other = Rotation.from_rotvec([.5,.4,-1.1]).apply(w[::2])
    recv = lidar[::2]+.008+rng.normal(0,.0004,len(gps))
    return lidar, w, gps, other, recv, 'gyro'


class ClockTest(unittest.TestCase):
    def test_signed_subsample_shift_and_rotation(self):
        for offset in (-.0123, .0147, .1223):
            report=c.estimate(*synthetic(offset))
            self.assertTrue(report['accepted'], report['reason'])
            self.assertEqual(report['model'], 'constant')
            self.assertAlmostEqual(report['offset_s'],offset,delta=.0005)
            pivot=report['pivot_s']
            self.assertAlmostEqual(c.correct(pivot, report)-pivot,offset,delta=.0005)

    def test_drift_and_inverse_sign(self):
        for drift in (26.,-23.):
            r=c.estimate(*synthetic(.008,drift))
            self.assertTrue(r['accepted'],r['reason'])
            self.assertEqual(r['model'],'affine')
            self.assertAlmostEqual(r['drift_ppm'],drift,delta=1.)
            self.assertAlmostEqual(r['offset_s'],.008,delta=.0003)
            self.assertLess(r['holdout_median_ms']['affine'],r['holdout_median_ms']['constant'])

    def test_no_spurious_correction(self):
        r=c.estimate(*synthetic(0.))
        self.assertEqual(r['model'],'identity')
        self.assertEqual(r['offset_s'],0.)
        with self.assertRaises(ValueError):
            c.correct(np.array(r['lidar_interval_s'])+500.,r)

    def test_no_evidence_rejects_instead_of_using_reception_delay(self):
        for mode in ('flat','periodic','mismatch','jump','short'):
            t,x,g,y,rx,s=synthetic(duration=60 if mode=='short' else 300)
            if mode=='flat':
                x*=0
            if mode=='mismatch':
                y=y[::-1]
            if mode=='periodic':
                x[:,0]=np.cos(10*np.pi*(t-t[0]))
                x[:,1:]=0.
                y=x[::2]
            if mode=='jump':
                rx[len(rx)//2:]+=.07
            r=c.estimate(t,x,g,y,rx,s)
            self.assertFalse(r['accepted'],mode)
            with self.assertRaises(ValueError):
                c.correct(t,r)

    def test_gaps_and_reordered_times(self):
        t,x,g,y,rx,s=synthetic()
        ix=np.abs(g-g.mean())>45
        r=c.estimate(t,x,g[ix],y[ix],rx[ix],s)
        self.assertTrue(r['accepted'])
        self.assertFalse(any(abs(q['t_s']-g.mean())<40 for q in r['windows']))
        g[100]=g[99]
        with self.assertRaises(ValueError):
            c.estimate(t,x,g,y,rx,s)

    def test_separate_sensor_pipelines(self):
        t,x,g,y,rx,s=synthetic(.009)
        with tempfile.TemporaryDirectory() as td:
            f=Path(td)/'s.npz'
            np.savez(f,lidar_t=t,lidar_w=x,cgi_t=g,cgi_w=y,rx_t=rx,source=s,
                     cgi_att_mid_t=g-.012,cgi_att_w=y,cgi_att_rx_t=rx,gps_utc_offset_s=18)
            r=c.from_signals(f)
            self.assertEqual(r['source'],'attitude')
            self.assertAlmostEqual(r['offset_s'],-.003,delta=.0004)
            self.assertAlmostEqual(r['gyro_minus_solution_ms'],12.,delta=.4)
            json.dumps(r,allow_nan=False)

