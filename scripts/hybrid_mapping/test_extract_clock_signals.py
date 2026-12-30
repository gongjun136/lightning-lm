"""时差标定信号的离线回归。只构造内存 CAN 帧，无需现场录包。"""
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import extract_clock_signals as sig  # noqa: E402
import extract_epochs as ep  # noqa: E402


GPS0 = 315964800 + 2300 * 604800 - 18
RX0 = GPS0 * ep.NS + 9_000_000


def make_frames(n=8):
    headers = RX0 + np.arange(n) * ep.PERIOD_NS

    def frames(words, delay):
        return np.array([(int(r) + 50_000_000, int(r) + delay, word)
                         for r, word in zip(headers, words)], dtype=ep.RAW)

    gps = [(2300 << 48) | ((i*10) << 16) for i in range(n)]
    gyro = ((-300 & 0xfffff) << 44) | (500 << 24) | ((-1 & 0xfffff) << 4)
    # Heading crosses north at the first increment.
    att = [(((35999+i) % 36000) << 48) for i in range(n)]
    return {800: frames(gps, 0), 801: frames([gyro]*n, 2_000_000), 810: frames(att, 3_000_000)}


def inputs():
    return RX0 + np.arange(16) * 5_000_000, np.zeros((16, 3))


class SignalTest(unittest.TestCase):
    def test_gyro_signed_and_time_domains(self):
        z = sig.assemble(*inputs(), make_frames())
        self.assertEqual(z['source'], 'gyro')
        self.assertEqual(len(z['cgi_t']), 7)
        self.assertEqual(z['cgi_t'][0], GPS0)
        self.assertAlmostEqual(z['rx_t'][0], RX0/ep.NS, delta=3e-7)
        np.testing.assert_allclose(np.rad2deg(z['cgi_w'][0]), [-3., 5., -.01])
        self.assertEqual(len(z['cgi_att_mid_t']), 6)
        self.assertEqual(sig.assemble(*inputs(), make_frames(), offset=17)['cgi_t'][0], GPS0+1.)

    def test_attitude_wrap_sign_midpoint_and_no_bridging(self):
        data = make_frames()
        del data[801]
        data[810] = np.delete(data[810], 3)
        z = sig.assemble(*inputs(), data)
        self.assertEqual(z['source'], 'attitude')
        np.testing.assert_allclose(z['cgi_t']-GPS0, [.005, .015, .045, .055], atol=3e-7)
        np.testing.assert_allclose(z['rx_t']-z['cgi_t'], .009, atol=4e-7)
        np.testing.assert_allclose(np.rad2deg(z['cgi_w']), [[0., 0., -1.]]*4, atol=1e-10)
        np.testing.assert_array_equal(z['cgi_t'], z['cgi_att_mid_t'])

    def test_attitude_rejects_invalid_sentinel(self):
        frames = make_frames()
        frames[810]['value'][1] = 0x8000 << 16
        result = sig.assemble(*inputs(), frames)
        self.assertEqual(len(result['cgi_att_mid_t']), 4)

    def test_duplicate_timeout_and_unsealed_last(self):
        frames = make_frames()
        frames[801] = frames[801][[0, 1, 1, 2, 3, 4, 5, 6, 7]].copy()
        frames[801]['rx'][3] = frames[800]['rx'][2] + ep.SPAN_NS + 1
        frames[801]['rx'][4] = frames[800]['rx'][3] + ep.SPAN_NS
        out = sig.assemble(*inputs(), frames)
        np.testing.assert_allclose(out['cgi_t']-GPS0, [0, .03, .04, .05, .06], atol=3e-7)

    def test_empty_or_nonmonotonic_inputs(self):
        t, w = inputs()
        for case in (lambda: sig.assemble(t, w, {}), lambda: sig.assemble(t[::-1], w, make_frames()),
                     lambda: sig.assemble(t, w, {800: make_frames()[800]}),
                     lambda: sig.assemble(t, w, {800: make_frames()[800][::-1]})):
            with self.assertRaises(ValueError):
                case()
        w[0, 0] = np.nan
        with self.assertRaises(ValueError):
            sig.assemble(t, w, make_frames())

    def test_cli_output_metadata_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/'clock.npz'
            argv = ['extract_clock_signals.py', '--bag', 'bag', '--output', str(path),
                    '--imu-topic', '/imu', '--gps-utc-offset', '17']
            with patch.object(sys, 'argv', argv), patch.object(
                    sig, 'read_bag', return_value=(*inputs(), make_frames())) as reader:
                sig.main()
                reader.assert_called_once_with(Path('bag'), '/imu')
                with np.load(path, allow_pickle=False) as z:
                    self.assertEqual(z['source'].item(), 'gyro')
                    self.assertEqual(z['count_800'].item(), 8)
                    self.assertEqual(z['gps_utc_offset_s'].item(), 17)
                with self.assertRaises(ValueError):
                    sig.extract(Path('bag'), path)
                self.assertEqual(reader.call_count, 1)


if __name__ == '__main__':
    unittest.main()
