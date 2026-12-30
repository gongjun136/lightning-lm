"""采样器离线测试。系统命令与 SSH 只使用替身，不修改本机时钟。"""
import errno
import json
from pathlib import Path
import subprocess
import sys
import threading
import time
import unittest
from unittest.mock import Mock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import clock_sampling as cs
from topics import clock_policy


MASTER = clock_policy(0)["master"]
SLAVE = clock_policy(0)["slave"]
AUTO = clock_policy(1)["master"]
TRACK = "C0A82C65,192.168.44.101,5,1790000000,0.001,-.0001,.003,1.2,2,3,.004,.005,8,Normal"
SOURCES = "^,+,10.10.10.1,5,6,300,11,.001,.001,.005\n^,*,192.168.44.101,4,3,377,4,0,0,.001"
TIMESYNC = """ServerAddress=192.168.44.101
PollIntervalUSec=2min 8s
NTPMessage={ Leap=0, Stratum=4, RootDelay=1ms, RootDispersion=2ms, Reference=AABBCCDD, DestinationTimestamp=STAMP, Ignored=no PacketCount=33, Jitter=999us }"""
STATUS = """    Server: 192.168.44.101 (192.168.44.101)
Poll interval: 2min 8s (min: 32s; max 34min 8s)
        Leap: normal
     Stratum: 4
      Offset: -633µs
       Delay: 318us
      Jitter: 999us
Packet count: 33"""


class TestClockSampling(unittest.TestCase):
    def setUp(self):
        self.commands = {
            "ip route get 192.168.44.101": "192.168.44.101 dev eth10 src 192.168.44.100",
            "chronyc -c tracking": TRACK, "chronyc -n -c sources": SOURCES,
            "systemctl is-active chrony.service systemd-timesyncd.service": "inactive\nactive",
            "timedatectl show": "NTP=yes\nNTPSynchronized=yes",
            "timedatectl show-timesync --all": TIMESYNC.replace(
                "STAMP", time.strftime("%a %Y-%m-%d %H:%M:%S UTC", time.gmtime(1790000000))),
            "timedatectl timesync-status": STATUS,
        }

        def run(args, **kwargs):
            self.assertEqual(kwargs["env"]["LC_ALL"], "C")
            self.assertLessEqual(kwargs["timeout"], .8)
            result = self.commands[" ".join(args)]
            if isinstance(result, BaseException):
                raise result
            return result

        self.calls = self.mock(patch.object(subprocess, "check_output", side_effect=run))
        self.mock(patch.object(cs.time, "time_ns", return_value=1790000005123456789))
        self.mock(patch.object(Path, "read_text", autospec=True,
                               side_effect=lambda p: "1" if p.name == "carrier" else "boot-a"))

    def mock(self, target):
        self.addCleanup(target.stop)
        return target.start()

    def test_tracking_all_fields(self):
        sample = cs.clock_sample(policy=MASTER)
        self.assertTrue(sample["synced"])
        self.assertEqual(sample["boot_id"], "boot-a")
        self.assertAlmostEqual(sample["reference_age_s"], 5.123456789, places=6)
        self.assertEqual(sample["source"], "192.168.44.101")
        self.assertEqual(sample["tracking_source"], sample["source"])
        self.assertEqual(sample["sources"][0]["address"], "10.10.10.1")
        self.assertEqual([sample[k] for k in ("poll", "reach", "last_rx_s")], [3, 377, 4])
        self.assertEqual([sample[k] for k in ("ref_id", "correction_s", "offset_s", "rms_offset_s",
                                              "frequency_ppm", "residual_frequency_ppm", "skew_ppm",
                                              "root_delay_s", "root_dispersion_s", "update_interval_s")],
                         ["C0A82C65", .001, -.0001, .003, 1.2, 2, 3, .004, .005, 8])
        self.commands["chronyc -n -c sources"] = SOURCES.replace("*", "?").replace("377", "0")
        other = cs.clock_sample(sample, MASTER)
        self.assertEqual(other["seq"], 2)
        self.assertFalse(other["selected"])
        self.assertIsNone(other["source"])
        self.assertEqual(other["reach"], 0)
        self.assertFalse(other["synced"])
        for missing in ("-", "4294967295"):
            self.commands["chronyc -n -c sources"] = SOURCES.replace(",4,0,0", f",{missing},0,0")
            no_rx = cs.clock_sample(policy=MASTER)
            self.assertIsNone(no_rx["last_rx_s"])
            self.assertFalse(no_rx["synced"])
        self.commands["chronyc -n -c sources"] = SOURCES.replace("377", "388")
        self.assertIn("error", cs.clock_sample(policy=MASTER))

    def test_failure_keeps_independent_evidence(self):
        self.commands["ip route get 192.168.44.101"] = subprocess.CalledProcessError(
            2, "ip", stderr="RTNETLINK answers: Network is unreachable")
        self.commands["chronyc -c tracking"] = TRACK.replace(".003", "nan")
        row = cs.clock_sample(policy=MASTER)
        self.assertFalse(row["synced"])
        self.assertFalse(row["route_ok"])
        self.assertTrue(row["carrier"])
        self.assertIn("非有限", row["error"])
        self.assertTrue(row["selected"])
        json.dumps(row, allow_nan=False)

    def test_auto_service_no_silent_fallback(self):
        service = "systemctl is-active chrony.service systemd-timesyncd.service"
        self.commands[service] = subprocess.CalledProcessError(3, "systemctl", output="inactive\ninactive")
        stopped = cs.clock_sample(policy=AUTO)
        self.assertFalse(stopped["service_active"])
        self.assertFalse(stopped["synced"])
        self.commands[service] = "active\nactive"
        self.assertTrue(cs.clock_sample(policy=AUTO)["service_conflict"])
        self.commands[service] = "active\ninactive"
        self.assertTrue(cs.clock_sample(policy=AUTO)["synced"])
        self.commands["chronyc -c tracking"] = subprocess.TimeoutExpired("chronyc", .8)
        failed = cs.clock_sample(policy=AUTO)
        self.assertFalse(failed["synced"])
        self.assertIn("chronyc", failed["error"])
        self.assertFalse(any(c.args[0][0] == "timedatectl" for c in self.calls.call_args_list))

    def test_timesyncd(self):
        sample = cs.clock_sample(policy=AUTO)
        self.assertEqual(sample["service"], "timesyncd")
        self.assertTrue(sample["synced"], sample)
        self.assertEqual(sample["poll_s"], 128)
        self.assertEqual(sample["packet_count"], 33)
        self.assertAlmostEqual(sample["offset_s"], -.000633)
        self.assertAlmostEqual(sample["delay_s"], .000318)
        self.assertAlmostEqual(sample["jitter_s"], .000999)
        self.assertAlmostEqual(sample["last_rx_s"], 5.123456789, places=6)
        self.assertIsNone(sample["reach"])
        self.assertIsNone(sample["rms_offset_s"])
        self.commands["timedatectl show"] = "NTP=yes\nNTPSynchronized=no"
        self.assertFalse(cs.clock_sample(policy=AUTO)["synced"])
        self.commands["timedatectl show"] = "NTP=yes\nNTPSynchronized=yes"
        self.commands["timedatectl timesync-status"] = STATUS.replace("count: 33", "count: 34")
        self.assertIn("无法配对", cs.clock_sample(policy=AUTO)["error"])
        self.commands["timedatectl timesync-status"] = STATUS.replace("-633µs", "n/a")
        self.assertFalse(cs.clock_sample(policy=AUTO)["synced"])
        self.commands["timedatectl timesync-status"] = subprocess.CalledProcessError(1, "timedatectl")
        partial = cs.clock_sample(policy=AUTO)
        self.assertEqual(partial["packet_count"], 33)
        self.assertIsNone(partial["offset_s"])
        self.assertFalse(partial["synced"])
        self.assertFalse(any(c.args[0][0] == "chronyc" for c in self.calls.call_args_list))

    def test_timesyncd_packet_proof(self):
        self.commands["timedatectl show-timesync --all"] = subprocess.CalledProcessError(1, "timedatectl")
        old = cs.clock_sample(policy=AUTO)
        self.assertIsNone(old["last_rx_s"])
        self.commands["timedatectl timesync-status"] = STATUS.replace("count: 33", "count: 34")
        current = cs.clock_sample(old, AUTO)
        self.assertTrue(current["synced"])
        self.assertEqual(current["previous_packet_count"], 33)
        again = cs.clock_sample(current, AUTO)
        self.assertEqual(again["last_packet_monotonic_ns"], old["monotonic_ns"])
        self.assertGreater(again["last_rx_s"], current["last_rx_s"])
        self.assertIsNone(again["reference_time_s"])
        self.assertIsNone(cs.clock_sample(dict(again, boot_id="changed"), AUTO)["last_rx_s"])

    def test_read_span_and_midpoint(self):
        with patch.object(cs.time, "monotonic_ns", side_effect=[0, 200001, 300000, 500000]):
            row = cs._read_clocks()
            self.assertEqual(row["monotonic_ns"], 400000)
            self.assertEqual(row["read_span_ns"], 200000)
            self.assertTrue(row["valid"])
        with patch.object(cs.time, "monotonic_ns", side_effect=[0, 200001, 300000, 500001]):
            self.assertFalse(cs._read_clocks()["valid"])

    def test_timerfd_latches_rearms_and_degrades(self):
        timer = cs.StepMonitor()
        timer.fd = 4
        timer._arm = Mock(side_effect=timer.stop.set)
        with (patch.object(cs.select, "select", return_value=([4], [], [])),
              patch.object(cs.os, "read", side_effect=OSError(errno.ECANCELED, "设时"))):
            timer._watch()
        timer._arm.assert_called_once()
        observed = cs.clock_sample(policy=MASTER, monitor=timer)
        self.assertEqual(len(observed["step_events"]), 1)
        self.assertFalse(observed["synced"])
        self.assertFalse(timer.drain())
        with patch.object(sys, "platform", "win32"), cs.StepMonitor() as fallback:
            degraded = cs.clock_sample(policy=MASTER, monitor=fallback)
            self.assertFalse(degraded["timerfd"])
            self.assertIn("不支持", degraded["timerfd_error"])

    def test_native_timerfd_lifecycle(self):
        # 在 Linux 上实际挂载绝对定时器；无 timerfd 的环境必须有明确降级说明。
        with cs.StepMonitor() as monitor:
            if monitor.error:
                self.assertFalse(cs.clock_sample(policy=MASTER, monitor=monitor)["timerfd"])
                self.assertIn("采样", monitor.error)
            else:
                self.assertGreaterEqual(monitor.fd, 0)
                self.assertTrue(monitor.thread.is_alive())
                self.assertTrue(cs.clock_sample(policy=MASTER, monitor=monitor)["timerfd"])
        if monitor.thread:
            self.assertFalse(monitor.thread.is_alive())

    def test_nonblocking_slave_feed_and_vehicle_guard(self):
        sent = threading.Event()

        def provider(policy, stop):
            yield dict(policy, boot_id="boot-b", monotonic_ns=123, seq=8)
            sent.set()
            stop.wait(2)

        with patch.object(cs, "_ssh_samples") as ssh:
            with cs.SlaveSampler(clock_policy(1)["slave"]) as absent:
                self.assertFalse(absent.drain())
            with self.assertRaises(ValueError), cs.SlaveSampler(dict(SLAVE, vehicle=1)):
                pass
            with cs.SlaveSampler(SLAVE, provider=provider) as slave:
                self.assertTrue(sent.wait(1))
                row, = slave.drain()
                self.assertEqual(row["monotonic_ns"], 123)
                self.assertGreater(row["master_rx_ns"], 123)
                self.assertEqual(row["boot_id"], "boot-b")
                self.assertFalse(slave.drain())
                self.assertTrue(cs.clock_sample(policy=MASTER)["synced"])
            self.assertFalse(slave.thread.is_alive())
            ssh.assert_not_called()

    def test_ssh_denial_and_backoff(self):
        with (patch.object(Path, "read_bytes", return_value=b"# test"),
              patch.object(subprocess, "Popen", side_effect=PermissionError("拒绝连接")) as launch):
            with cs.SlaveSampler(SLAVE) as slave:
                deadline = time.monotonic() + 1
                while not slave.error and time.monotonic() < deadline:
                    time.sleep(.01)
                self.assertIn("拒绝连接", slave.error)
                self.assertFalse(slave.drain())
                launch.assert_called_once()
                command = launch.call_args.args[0]
                for flag in ("BatchMode=yes", "StrictHostKeyChecking=yes", "ConnectTimeout=2",
                             "ClearAllForwardings=yes", "UpdateHostKeys=no", "nvidia@192.168.44.101"):
                    self.assertIn(flag, command)

    @unittest.skipUnless(sys.platform.startswith("linux"), "Linux 管道")
    def test_ssh_pipe_and_stop(self):
        # 用本地 Python 替代 SSH，只编译收到的程序并输出固定样本，不执行从机命令。
        popen = subprocess.Popen
        program = ("import sys, time; data = sys.stdin.buffer.read(); compile(data, '<stdin>', 'exec'); "
                   "print('{\"role\":\"slave\",\"vehicle\":0,\"monotonic_ns\":222}', flush=True); time.sleep(5)")

        def fake_ssh(command, **kwargs):
            self.assertEqual(command[0], "ssh")
            return popen([sys.executable, "-I", "-B", "-u", "-c", program], **kwargs)

        with patch.object(subprocess, "Popen", side_effect=fake_ssh):
            with cs.SlaveSampler(SLAVE) as slave:
                row = slave.samples.get(timeout=2)
                self.assertEqual(row["monotonic_ns"], 222)
                self.assertIsNone(slave.error)
            self.assertFalse(slave.thread.is_alive())


if __name__ == "__main__":
    unittest.main()
