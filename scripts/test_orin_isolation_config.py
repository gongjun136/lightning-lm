#!/usr/bin/env python3
from contextlib import redirect_stderr, redirect_stdout
import io
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import configure_orin_localization_isolation as cpu
from configure_orin_localization_isolation import proposed


class IsolationConfigTest(unittest.TestCase):
    def test_primary_only_and_idempotent(self):
        original = "DEFAULT primary\nLABEL primary\n APPEND ${cbootargs} root=/dev/nvme0n1p1\nLABEL backup\n APPEND old\n"
        result = proposed(original)
        self.assertIn("${cbootargs} root=/dev/nvme0n1p1", result)
        self.assertIn("isolcpus=domain,managed_irq,10-11 irqaffinity=0-9", result)
        self.assertTrue(result.endswith("LABEL backup\n APPEND old\n"))
        self.assertEqual(proposed(result), result)

    def test_reject_conflicting_or_ambiguous_boot_config(self):
        for original in (
            "LABEL primary\n APPEND root=x isolcpus=2-3\n",
            "LABEL primary\n APPEND root=x irqaffinity=0-11\n",
            "LABEL other\n APPEND root=x\n",
            "LABEL primary\n APPEND root=x\n APPEND root=y\n",
        ):
            with self.assertRaises(ValueError):
                proposed(original)


class HostSetupTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.boot = self.root / "extlinux.conf"
        self.original = b"DEFAULT primary\r\nLABEL primary\r\n APPEND root=/dev/example\r\nLABEL old\r\n APPEND old\r\n"
        self.boot.write_bytes(self.original)
        self.sys = {"/proc/device-tree/model": "NVIDIA Jetson AGX Orin",
                    "/sys/devices/system/cpu/online": "0-11",
                    "/sys/devices/system/cpu/isolated": "",
                    "/proc/irq/default_smp_affinity": "fff",
                    "/proc/cmdline": "root=/dev/example",
                    "/sys/fs/cgroup/cgroup.controllers": "cpu cpuset memory"}
        self.allowed = self.effective = ""
        self.linger = "no"
        self.delegate = "yes"
        self.writes = []
        self.probes = []
        self.invalid_mask = None
        self.user = 0
        self.host = "ubuntuM"
        for obj, key, value in (
            (cpu, "BOOT", self.boot), (cpu, "LOCK", self.root / "lock"),
            (cpu, "run", self.run_cmd), (cpu, "read", self.sys.__getitem__),
            (cpu.pwd, "getpwnam", lambda _: SimpleNamespace(pw_uid=1001)),
            (cpu.os, "geteuid", lambda: self.user),
            (cpu.socket, "gethostname", lambda: self.host),
        ):
            change = patch.object(obj, key, value)
            change.start()
            self.addCleanup(change.stop)

    def run_cmd(self, *args):
        if args[:2] == ("loginctl", "show-user"):
            return self.linger
        if args[:2] == ("systemctl", "show"):
            self.assertEqual(args[2], "user@1001.service")
            return (f"ActiveState=active\nDelegate={self.delegate}\n"
                    f"AllowedCPUs={self.allowed}\nEffectiveCPUs={self.effective}")
        if args == ("loginctl", "enable-linger", "nvidia"):
            self.writes.append("linger")
            self.linger = "yes"
            return ""
        if args == ("systemctl", "set-property", "user@1001.service", "AllowedCPUs=0-11"):
            self.writes.append("cpuset")
            self.allowed = self.effective = "0-11"
            return ""
        self.assertIn("/usr/bin/systemd-run", args)
        self.assertEqual(args[0] == "runuser", self.user == 0)
        self.assertIn("XDG_RUNTIME_DIR=/run/user/1001", args)
        mask = args[args.index("-c") + 1]
        self.assertIn("--property=AllowedCPUs=" + mask, args)
        self.assertIn("cpuset.cpus.effective", args[-1])
        self.probes.append(mask)
        return "0-11" if mask == self.invalid_mask else mask

    def invoke(self, *args, expect=0):
        output = io.StringIO()
        with redirect_stdout(output), redirect_stderr(output):
            result = cpu.main(["--host", *args])
        self.assertEqual(result, expect, output.getvalue())
        return output.getvalue()

    def booted(self):
        self.sys["/sys/devices/system/cpu/isolated"] = "10-11"
        self.sys["/proc/irq/default_smp_affinity"] = "000003ff"

    def test_preview_apply_repeat_then_reboot_and_unprivileged_check(self):
        self.assertIn("仅预览", self.invoke())
        self.assertEqual(self.writes, [])
        self.assertEqual(self.original, self.boot.read_bytes())
        self.assertIn("RESULT=REBOOT_REQUIRED", self.invoke("--apply", expect=10))
        self.assertEqual(self.writes, ["linger", "cpuset"])
        self.assertIn(b"irqaffinity=0-9\r\nLABEL old", self.boot.read_bytes())
        self.assertNotIn("BACKUP=", self.invoke("--apply", expect=10))
        self.assertEqual(len(self.writes), 2)
        backup, = self.root.glob("extlinux.conf.before-localization-*")
        self.assertEqual(backup.read_bytes(), self.original)
        self.assertFalse(self.probes)
        self.invoke("--check", expect=1)
        self.booted()
        self.user = 1001
        self.assertIn("RESULT=READY", self.invoke("--check"))
        self.assertEqual(self.probes, ["10-11", "0-9"])
        self.assertEqual(len(self.writes), 2)

    def test_existing_kernel_only_needs_user_setup(self):
        self.booted()
        self.boot.unlink()
        self.assertIn("RESULT=READY", self.invoke("--apply"))
        self.invoke("--apply")
        self.assertEqual(self.writes, ["linger", "cpuset"])
        self.assertEqual(self.probes, ["10-11", "0-9"] * 2)
        self.invalid_mask = "0-9"
        error = self.invoke("--check", expect=1)
        self.assertIn("实际 0-11", error)
        self.assertIn("--check", error)

    def test_missing_cpuset_file_cannot_report_ready(self):
        self.booted()
        with patch.object(cpu, "probe", side_effect=ValueError("cpuset.cpus.effective: No such file")):
            error = self.invoke("--apply", expect=1)
        self.assertNotIn("RESULT=READY", error)
        self.assertIn("cpuset.cpus.effective", error)
        self.assertIn("--check", error)
        self.invoke("--check")
        self.assertEqual(self.writes, ["linger", "cpuset"])

    def test_reject_non_target_or_missing_permission(self):
        self.user = 1001
        self.invoke("--apply", expect=1)
        self.user = 0
        self.host = "ubuntuS"
        self.invoke("--apply", expect=1)
        self.host = "ubuntuM"
        for path, value in (("/proc/device-tree/model", "Other"),
                            ("/sys/devices/system/cpu/online", "0-7"),
                            ("/sys/devices/system/cpu/isolated", "1-4"),
                            ("/sys/fs/cgroup/cgroup.controllers", "cpu memory"),
                            ("/proc/cmdline", "root=x irqaffinity=1-2"),
                            ("/proc/cmdline", "isolcpus=domain,managed_irq,10-11 irqaffinity=0-9")):
            with self.subTest(path=path), patch.dict(self.sys, {path: value}):
                self.invoke("--apply", expect=1)
        self.assertFalse(self.writes)
        self.assertEqual(self.original, self.boot.read_bytes())

    def test_respect_existing_policy_and_invalid_boot_before_writes(self):
        for key, value in (("delegate", "no"), ("effective", "0-8"), ("allowed", "0-7")):
            with self.subTest(key=key), patch.object(self, key, value):
                self.invoke("--apply", expect=1)
        self.boot.write_text("DEFAULT old\nLABEL primary\n APPEND root=x\n")
        self.invoke("--apply", expect=1)
        self.assertFalse(self.writes)
        self.assertFalse(list(self.root.glob("extlinux.conf.before-*")))

    def test_failed_setting_does_not_touch_boot_and_retry_skips_linger(self):
        def fail_property(*args):
            if args[:2] == ("systemctl", "set-property"):
                raise ValueError("设置失败")
            return self.run_cmd(*args)

        with patch.object(cpu, "run", fail_property):
            self.assertIn("设置失败", self.invoke("--apply", expect=1))
        self.assertEqual(self.boot.read_bytes(), self.original)
        self.invoke("--apply", expect=10)
        self.assertEqual(self.writes, ["linger", "cpuset"])

    def test_refuse_duplicate_and_concurrent_boot_edits(self):
        for text in ("LABEL primary\n APPEND root=x irqaffinity=0-9 irqaffinity=0-9\n",
                     "LABEL primary\n APPEND root=x\nLABEL primary\n KERNEL x\n"):
            with self.assertRaises(ValueError):
                proposed(text)
        plan = cpu.boot_plan()
        self.boot.write_bytes(b"newer")
        with self.assertRaises(ValueError):
            cpu.write_boot(*plan)
        self.assertEqual(self.boot.read_bytes(), b"newer")


if __name__ == "__main__":
    unittest.main()
