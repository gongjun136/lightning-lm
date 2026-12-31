"""采样器离线测试。系统命令与 SSH 只使用替身，不修改本机时钟。"""
import errno
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from unittest.mock import Mock, call, patch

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


class Eth10SamplingTests(unittest.TestCase):
    tc = call("tc", "-s", "qdisc", "show", "dev", "eth10", timeout=.25)

    @staticmethod
    def qdisc(size, drops=0, over=0, requeues=0):
        return (f"qdisc mq 0: root refcnt 2\n Sent {size} bytes 103 pkt "
                f"(dropped {drops}, overlimits {over} requeues {requeues})\n"
                f" backlog 1.5Kb 2p requeues {requeues}\n")

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.proc = Path(tmp.name)
        self.stats = self.proc / "statistics"
        self.stats.mkdir()
        for key in ("rx_bytes", "tx_bytes", "rx_dropped", "tx_dropped", "rx_fifo_errors", "tx_fifo_errors"):
            (self.stats / key).write_text("0\n")
        (self.proc / "stat").write_text("cpu 10 0 20 50 10 3 7 0 50 30\ncpu0 0 0 0\n")
        (self.proc / "softirqs").write_text(" CPU0 CPU1\n NET_TX: 10 20\n NET_RX: 20 40\n")
        self.replace("PROC", self.proc)
        self.replace("ETH10_STATS", self.stats)
        self.driver = self.proc / "device" / "driver"
        self.driver.parent.mkdir()
        self.driver.symlink_to("/drivers/dummy")
        self.command = self.replace("_command", Mock(side_effect=lambda cmd, *a, **kw:
                                    "64 bytes time=0.101 ms" if cmd == "ping" else self.qdisc(0)))

    def replace(self, name, value):
        target = patch.object(cs, name, value)
        self.addCleanup(target.stop)
        return target.start()

    def test_counters_cpu_and_softirq(self):
        sampler = cs.Eth10Sampler(MASTER)
        with patch.object(time, "monotonic_ns", side_effect=[0, 2_000_000_000, 3_000_000_000]):
            baseline = sampler.sample()
            self.assertNotIn("rx_mbps", baseline["eth10_net"])
            self.assertNotIn("cpu_pct", baseline["host_load"])
            (self.stats / "rx_bytes").write_text("3000000")
            (self.stats / "tx_bytes").write_text("2000000")
            (self.proc / "stat").write_text("cpu 20 0 40 100 20 6 14 0 70 60\n")
            (self.proc / "softirqs").write_text(" NET_TX: 15 21\n NET_RX: 22 50\n")
            item = sampler.sample()
            net, load = item["eth10_net"], item["host_load"]
            self.assertEqual([net["rx_mbps"], net["tx_mbps"], net["rtt_ms"]], [1.5, 1., .101])
            self.assertEqual([net[k + "_delta"] for k in ("rx_dropped", "tx_dropped", "fifo_errors")], [0]*3)
            self.assertEqual([load[k] for k in ("cpu_pct", "softirq_pct", "net_rx_delta", "net_tx_delta")],
                             [40, 7, 12, 6])
            self.assertNotIn("snapshot", net)
            self.command.assert_called_with("ping", "-n", "-I", "eth10", "-c", "1", "-W", "1",
                                            "192.168.44.101", timeout=.4)
            (self.stats / "rx_bytes").write_text("1")
            (self.stats / "tx_bytes").unlink()
            (self.proc / "stat").unlink()
            (self.proc / "softirqs").write_text(" NET_TX: 1 2\n")
            reset = sampler.sample()
            self.assertNotIn("rx_mbps", reset["eth10_net"])
            self.assertNotIn("tx_mbps", reset["eth10_net"])
            self.assertIn("cpu_error", reset["host_load"])
            self.assertNotIn("net_tx_delta", reset["host_load"])

    def test_rtt_and_snapshot_cooldown(self):
        sampler = cs.Eth10Sampler(MASTER, "192.0.2.1")
        self.command.side_effect = lambda cmd, *args, **kw: ("time=10.01 ms" if cmd == "ping" else
            "qdisc mq 0: root\n Sent 4 bytes 1 pkt (dropped 2, overlimits 4 requeues 5)\n backlog 5b 1p\n")
        with (patch.object(time, "monotonic_ns", side_effect=[0, 29_999_999_999, 30_000_000_000]),
              patch.object(cs, "_top_cpu", return_value=[dict(name="recorder")]) as top):
            first, second, third = [sampler.sample()["eth10_net"] for _ in range(3)]
        self.assertEqual(first["peer"], "192.0.2.1")
        self.assertEqual(first["snapshot"], third["snapshot"])
        self.assertNotIn("snapshot", second)
        self.assertEqual(top.call_count, 2)
        self.assertIn("overlimits 4", first["snapshot"]["qdisc"][1])
        self.assertIn("backlog", first["snapshot"]["qdisc"][2])
        ping = call("ping", "-n", "-I", "eth10", "-c", "1", "-W", "1", "192.0.2.1", timeout=.4)
        self.assertEqual(self.command.call_args_list, [self.tc, ping] * 3)

    def test_high_throughput_snapshot_without_probe(self):
        sampler = cs.Eth10Sampler(SLAVE)
        with (patch.object(time, "monotonic_ns", side_effect=[0, 10**9, 2 * 10**9]),
              patch.object(cs, "_snapshot", return_value={}) as snapshot):
            sampler.sample()
            (self.stats / "rx_bytes").write_text("40000000")
            self.assertNotIn("snapshot", sampler.sample()["eth10_net"])
            (self.stats / "rx_bytes").write_text("80000000")
            (self.stats / "tx_bytes").write_text("1")
            self.assertIn("snapshot", sampler.sample()["eth10_net"])
            snapshot.assert_called_once()
        self.assertEqual(self.command.call_args_list, [self.tc] * 3)

    def test_tvnet_frozen_zero_qdisc_rate_and_cooldown(self):
        self.driver.unlink()
        self.driver.symlink_to("/drivers/tvnet")
        sampler = cs.Eth10Sampler(MASTER, "off")
        # 子队列与根队列可能重复计数，不能把两层直接相加。
        child = self.qdisc(555, 44).replace("mq 0: root", "fq 10: parent :1")
        self.command.side_effect = [self.qdisc(size, 8, i, 2*i) + child for i, size in enumerate(
            (100, 80_000_100, 680_000_100, 1_280_000_100, 18_680_000_100))]
        with (patch.object(time, "monotonic_ns", side_effect=[i * 10**9 for i in (0, 2, 3, 4, 33)]),
              patch.object(cs, "_top_cpu", return_value=[dict(name="recorder")]) as top):
            first, limit, busy, cooled, again = [sampler.sample()["eth10_net"] for _ in range(5)]
        self.assertNotIn("qdisc_tx_mbps", first)
        self.assertNotIn("qdisc_dropped_delta", first)
        self.assertNotIn("snapshot", first)
        self.assertEqual(limit["qdisc_tx_mbps"], 40.)
        self.assertNotIn("snapshot", limit)
        self.assertEqual(busy["driver"], "tvnet")
        self.assertEqual(busy["counter_source"], "qdisc")
        self.assertTrue(busy["sysfs_counters_frozen_zero"])
        self.assertEqual([busy[k] for k in cs.ETH10_COUNTERS], [0] * 4)
        for key in ("tx_mbps", "rx_mbps", "rx_dropped_delta", "tx_dropped_delta"):
            self.assertNotIn(key, busy)
        self.assertEqual(busy["qdisc"], dict(id="qdisc mq 0:", sent_bytes=680_000_100, sent_packets=103,
                                             dropped=8, overlimits=2, requeues=4, backlog_bytes=1536,
                                             backlog_packets=2))
        self.assertEqual(busy["qdisc_tx_mbps"], 600.)
        self.assertEqual([busy[f"qdisc_{k}_delta"] for k in ("dropped", "overlimits", "requeues")], [0, 1, 2])
        self.assertEqual(busy["snapshot"]["top_cpu"], [dict(name="recorder")])
        self.assertIn("680000100 bytes", busy["snapshot"]["qdisc"][1])
        self.assertNotIn("snapshot", cooled)
        self.assertIn("snapshot", again)
        self.assertEqual(top.call_count, 2)
        self.assertEqual(self.command.call_args_list, [self.tc] * 5)

    def test_pci_epf_tvnet_ethtool_and_drop_only_snapshot(self):
        self.driver.unlink()
        sampler = cs.Eth10Sampler(SLAVE)
        self.command.side_effect = ["driver: pci_epf_tvnet\nversion: 1", self.qdisc(100, 5), self.qdisc(200, 7)]
        with (patch.object(time, "monotonic_ns", side_effect=[0, 10**9]),
              patch.object(cs, "_top_cpu", return_value=[dict(name="recorder")])):
            sampler.sample()
            net = sampler.sample()["eth10_net"]
        self.assertEqual(net["driver"], "pci_epf_tvnet")
        self.assertEqual(net["counter_source"], "qdisc")
        self.assertEqual(net["qdisc_dropped_delta"], 2)
        self.assertEqual(net["snapshot"]["top_cpu"], [dict(name="recorder")])
        self.assertIn("dropped 7", net["snapshot"]["qdisc"][1])
        self.assertEqual(self.command.call_args_list, [call("ethtool", "-i", "eth10", timeout=.15), self.tc, self.tc])

    def test_missing_tc_preserves_probe_but_no_fake_tvnet_zero(self):
        self.driver.unlink()
        self.driver.symlink_to("/drivers/tvnet")
        sampler = cs.Eth10Sampler(MASTER)
        self.command.side_effect = [FileNotFoundError("没有 tc"), "time=1 ms",
                                    subprocess.TimeoutExpired("tc", .25), "time=12 ms"]
        with (patch.object(time, "monotonic_ns", side_effect=[0, 10**9]),
              patch.object(cs, "_top_cpu", return_value=[])):
            first = sampler.sample()["eth10_net"]
            net = sampler.sample()["eth10_net"]
        self.assertIn("没有 tc", first["qdisc_error"])
        self.assertTrue(net["sysfs_counters_frozen_zero"])
        self.assertEqual(net["counter_source"], "unavailable")
        self.assertNotIn("qdisc_tx_mbps", net)
        self.assertNotIn("rx_mbps", net)
        self.assertNotIn("tx_dropped_delta", net)
        self.assertEqual(net["rtt_ms"], 12)
        self.assertEqual(net["snapshot"]["qdisc_error"], net["qdisc_error"])

    def test_other_driver_needs_activity_and_qdisc_resets_baseline(self):
        sampler = cs.Eth10Sampler(SLAVE)
        self.command.side_effect = [
            self.qdisc(0), self.qdisc(0), self.qdisc(250), "qdisc mq 0: root\nmalformed",
            self.qdisc(500, 5), self.qdisc(12, 1), self.qdisc(999, 20).replace("mq 0:", "fq 1:")]
        with patch.object(time, "monotonic_ns", side_effect=[i * 10**9 for i in range(7)]):
            _, idle, active, missing, recovered, reset, changed = [sampler.sample()["eth10_net"] for _ in range(7)]
        self.assertFalse(idle["sysfs_counters_frozen_zero"])
        self.assertEqual(idle["counter_source"], "sysfs")
        self.assertTrue(active["sysfs_counters_frozen_zero"])
        self.assertEqual(active["counter_source"], "qdisc")
        self.assertIn("qdisc_error", missing)
        self.assertEqual(missing["counter_source"], "unavailable")
        for net in (missing, recovered, reset, changed):
            self.assertNotIn("qdisc_tx_mbps", net)
            self.assertNotIn("qdisc_dropped_delta", net)
            self.assertNotIn("snapshot", net)

    def test_missing_root_stats_never_uses_child_or_ingress(self):
        child = self.qdisc(700, 55).replace("mq 0: root", "fq 10: parent :1")
        ingress = self.qdisc(800, 66).replace("mq 0: root", "ingress ffff: parent ffff:fff1")
        with self.assertRaises(ValueError):
            cs._parse_qdisc("qdisc mq 0: root\n  " + child + ingress)
        with self.assertRaises(ValueError):
            cs._parse_qdisc(ingress)
        root = cs._parse_qdisc(ingress + self.qdisc(30, 1) + child)
        self.assertEqual((root["sent_bytes"], root["dropped"]), (30, 1))

    def test_drops_fifo_and_missing_tools(self):
        sampler = cs.Eth10Sampler(MASTER)
        self.command.side_effect = FileNotFoundError("找不到命令")
        with (patch.object(time, "monotonic_ns", side_effect=[0, 10**9]),
              patch.object(cs, "_top_cpu", return_value=[]) as top):
            sampler.sample()
            for key, value in (("rx_dropped", 2), ("tx_dropped", 7), ("rx_fifo_errors", 3), ("tx_fifo_errors", 6)):
                (self.stats / key).write_text(str(value))
            net = sampler.sample()["eth10_net"]
        top.assert_called_once()
        self.assertEqual(net["counter_source"], "sysfs")
        self.assertEqual([net[k + "_delta"] for k in ("rx_dropped", "tx_dropped", "fifo_errors")], [2, 7, 9])
        self.assertIn("找不到命令", net["snapshot"]["qdisc_error"])
        self.assertIn("找不到命令", net["rtt_error"])
        self.assertNotIn("rtt_ms", net)
        self.command.side_effect = subprocess.TimeoutExpired("ping", .4, stderr=b"partial")
        self.assertIn("rtt_error", json.dumps(sampler.sample(), allow_nan=False))
        self.command.side_effect = PermissionError("拒绝探测")
        self.assertIn("拒绝探测", sampler.sample()["eth10_net"]["rtt_error"])

    def test_no_interface_and_vehicle_policy(self):
        for sampler in (cs.Eth10Sampler(MASTER, "off"), cs.Eth10Sampler(SLAVE),
                        cs.Eth10Sampler(AUTO, "192.0.2.1")):
            self.assertTrue(sampler.sample()["eth10_net"]["available"])
        self.assertEqual(self.command.call_args_list, [self.tc] * 3)
        self.command.reset_mock()
        self.replace("ETH10_STATS", self.proc / "missing")
        item = cs.Eth10Sampler(MASTER).sample()
        self.assertFalse(item["eth10_net"]["available"])
        self.assertIn("cpu_ticks", item["host_load"])
        self.command.assert_not_called()

    def test_top_cpu_uses_deltas_and_omits_arguments(self):
        def create_processes(step):
            for pid in range(1, 8):
                directory = self.proc / str(pid)
                directory.mkdir(exist_ok=True)
                # 第七个 PID 被复用，不能参与排名。
                fields = [0] * 20
                fields[11] = (8 - pid) * 100 + step * pid
                fields[19] = 100 + (step if pid == 7 else 0)
                (directory / "stat").write_text(f"{pid} (x ) y) " + " ".join(map(str, fields)))
                (directory / "cmdline").write_bytes(b"/bin/example\0--private\0")

        create_processes(0)
        with (patch.object(time, "sleep", side_effect=lambda _: create_processes(1)),
              patch.object(time, "monotonic", side_effect=[0, .1]),
              patch.object(cs.os, "sysconf", return_value=100)):
            result = cs._top_cpu()
        self.assertEqual([p["pid"] for p in result], [6, 5, 4, 3, 2])
        self.assertEqual(result[0], dict(pid=6, name="example", cpu_pct=60))
        self.assertNotIn("private", str(result))

    def test_slow_probe_never_blocks_clock_or_shutdown(self):
        entered, release, finished = threading.Event(), threading.Event(), threading.Event()

        def slow(*args, **kwargs):
            entered.set()
            release.wait(2)
            finished.set()
            return "time=0.3 ms"

        self.command.side_effect = slow
        try:
            with cs.Eth10Sampler(MASTER) as sampler:
                self.assertTrue(entered.wait(1))
                row = dict(seq=1)
                sampler.attach(row)
                self.assertEqual(row, dict(seq=1))
            self.assertFalse(finished.is_set())
        finally:
            release.set()
            self.assertTrue(finished.wait(1))

    def test_sampling_error_is_local_to_network_fields(self):
        sampler = cs.Eth10Sampler(MASTER)

        def fail():
            sampler.stop.set()
            raise RuntimeError("读取失败")

        with patch.object(sampler, "sample", side_effect=fail):
            sampler._run()
        sampler.samples.append(dict(eth10_net=dict(available=True)))
        row = {"synced": True}
        sampler.attach(row)
        self.assertFalse(row["eth10_net"]["available"])
        self.assertIn("读取失败", row["eth10_net"]["error"])
        self.assertTrue(row["eth10_extra"][0]["eth10_net"]["available"])
        self.assertTrue(row["synced"])
        self.assertNotIn("error", row)


if __name__ == "__main__":
    unittest.main()
