"""Synthetic, hardware-independent checks for the wheel_loader release splitter."""
import contextlib
import io
import json
import os
from pathlib import Path
import struct
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import wheel_packages as wheel


def elf(machine=183):
    # Minimal ELF64 ET_DYN without a dynamic section. Never executed.
    return struct.pack("<16sHHIQQQIHHHHHH", b"\x7fELF\x02\x01\x01", 3, machine, 1, 0, 0, 0, 0,
                       64, 0, 0, 0, 0, 0)


def write(path, body=b""):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(body if isinstance(body, bytes) else body.encode())
    return path


class SplitterTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.ws = self.root / "ws"
        self.src = self.ws / "src"
        self.raw = self.ws / "install"
        self.loc = self.root / "verified/install"
        self.out = self.root / "output/wheel_loader"
        self.shas = {repo: f"{n:040x}" for n, (repo, _, _) in enumerate(wheel.MODULES.values(), 1)}
        for hook in wheel.HOOKS:
            write(self.raw / hook)
        write(self.raw / ".colcon_install_layout", "isolated\n")
        write(self.raw / "local_setup.bash", "export TEST_SETUP_OK=1\n")
        write(self.raw / "setup.bash", f"source {self.raw}/bogus\n")
        write(self.raw / "local_setup.sh", f'_colcon_prefix_sh_COLCON_CURRENT_PREFIX="{self.raw}"\n')
        for name in wheel.REQUIRED_MSG:
            write(self.src / "common_msgs" / name / "package.xml", f"<package><name>{name}</name></package>")
            write(self.raw / name / "share/colcon-core/packages" / name)
            write(self.loc / name / "share/colcon-core/packages" / name)
            write(self.loc / name / "lib" / f"lib{name}.so", elf())
        for module, (_, pkg, entries) in wheel.MODULES.items():
            if not pkg:
                continue
            root = self.loc if module == wheel.LOC else self.raw
            write(root / pkg / "share/colcon-core/packages" / pkg)
            write(root / pkg / "share/ament_index/resource_index/parent_prefix_path" / pkg,
                  f"{self.raw}/livox_ros_driver2:/opt/ros/humble")
            for entry in entries:
                write(self.raw / pkg / "bin" / entry, "#!/bin/bash\nexit 0\n")
            for executable in wheel.BINARIES[module]:
                write(root / executable, elf())
            write(root / pkg / "include/unused.hpp")
        write(self.loc / "lib/libextra.so.1", elf())
        write(self.loc / "lightning_lm/lib/libextra2.so", elf())
        # 用真实入口配合无副作用的替身，验证分包后两个路径都能找到同一份脚本。
        wrapper = (Path(__file__).resolve().parents[1] / "deploy/setup_orin_cpu.sh").read_bytes()
        self.setup = write(self.loc / "lightning_lm/bin/setup_orin_cpu.sh", wrapper)
        write(self.raw / self.setup.relative_to(self.loc), wrapper)
        self.helper = write(self.loc / "lightning_lm/share/lightning_lm/scripts/configure_orin_localization_isolation.py",
                            "print('fixture')\n")
        scripts = Path(__file__).resolve().parents[1]
        entry = (scripts / "deploy/record_sensors.sh").read_bytes()
        self.recorder = write(self.loc / "lightning_lm/bin/record_sensors.sh", entry)
        write(self.raw / self.recorder.relative_to(self.loc), entry)
        self.runtime = self.helper.parent / "recording"
        for source in (scripts / "recording").iterdir():
            if source.suffix in (".py", ".yaml"):
                write(self.runtime / source.name, source.read_bytes())
        write(self.helper.parent.parent / "release_meta.env", f"LIGHTNING_GIT_COMMIT={self.shas['lightning-lm']}\n")
        write(self.loc / "livox_sdk2/lib/liblivox_lidar_sdk_shared.so", elf())
        write(self.raw / "unrelated/lib/something.so", elf(62))

    def split(self):
        with patch.object(wheel, "revisions", return_value=self.shas), contextlib.redirect_stdout(io.StringIO()):
            wheel.build(self.raw, self.loc, self.out, self.ws)

    def test_complete_and_relocatable(self):
        self.split()
        for module, (repo, _, entries) in wheel.MODULES.items():
            dest = self.out / module / "install"
            info = json.loads((dest / "BUILD_INFO.json").read_text())
            self.assertEqual(info["git_sha"], self.shas[repo])
            self.assertEqual(info["commits"], self.shas)
            self.assertEqual((dest / "SHA256SUMS").stat().st_mode & 0o777, 0o644)
            self.assertEqual((dest / "livox_ros_driver2").exists(), module == wheel.MESSAGE)
            self.assertEqual((dest / "livox_sdk2").exists(), module == "drivers/Livox-SDK")
            for entry in entries:
                self.assertEqual((dest / "bin" / entry).stat().st_mode & 0o777, 0o755)
            subprocess.run(["bash", "-ec", 'source "$1"; test "$TEST_SETUP_OK" = 1',
                            "bash", dest / "setup.bash"], cwd="/", check=True)
        for path in self.out.rglob("*"):
            self.assertFalse(path.is_symlink() or path.name in {"unrelated", "include"})
            if path.is_file():
                self.assertNotIn(os.fsencode(self.ws), path.read_bytes())
        loc = self.out / wheel.LOC / "install"
        for path in (loc / "bin/setup_orin_cpu.sh", loc / self.setup.relative_to(self.loc)):
            self.assertEqual(path.read_bytes(), self.setup.read_bytes())
            self.assertEqual(path.stat().st_mode & 0o777, 0o755)
            self.assertEqual(subprocess.check_output([path, "--help"], cwd="/", text=True), "fixture\n")
        self.assertEqual((loc / self.helper.relative_to(self.loc)).read_bytes(), self.helper.read_bytes())
        for path in (loc / "bin/record_sensors.sh", loc / self.recorder.relative_to(self.loc)):
            self.assertEqual(path.read_bytes(), self.recorder.read_bytes())
            self.assertEqual(path.stat().st_mode & 0o777, 0o755)
            env = dict(HOME=str(self.root), PATH="/usr/bin:/bin", LC_ALL="C.UTF-8")
            self.assertIn("plan", subprocess.check_output([path, "--help"], env=env, cwd="/", text=True))
            for vehicle, profile in ((0, "regression"), (1, "mapping")):
                plan = json.loads(subprocess.check_output([path, "plan", "--vehicle", str(vehicle),
                                                           "--profile", profile], env=env, cwd="/"))
                self.assertEqual((plan["vehicle"], plan["profile"]), (vehicle, profile))
        self.assertTrue((loc / "lib/libextra.so.1").is_file())
        self.assertTrue((loc / "lightning_lm/lib/libextra2.so").is_file())
        subprocess.run(["sha256sum", "--strict", "--quiet", "-c", "SHA256SUMS"], cwd=self.out, check=True)
        with self.assertRaisesRegex(ValueError, "已占用"):
            self.split()

    def test_reject_incomplete_cpu_setup(self):
        for path in (self.setup, self.helper):
            with self.subTest(path=path):
                saved = path.read_bytes()
                path.unlink()
                with self.assertRaisesRegex(ValueError, "CPU"):
                    self.split()
                self.assertFalse(self.out.exists())
                path.write_bytes(saved)

    def test_reject_mismatched_cpu_setup(self):
        self.setup.write_text("#!/bin/bash\nexit 1\n")
        with self.assertRaisesRegex(ValueError, "CPU.*不一致"):
            self.split()
        self.assertFalse(self.out.exists())

    def test_reject_incomplete_or_mismatched_recorder(self):
        for path in (self.recorder, self.runtime / "cli.py", self.runtime / "quality.py",
                     self.runtime / "clock_sampling.py", self.runtime / "clock_rules.py", self.runtime / "cgi_rules.py",
                     self.runtime / "profiles.yaml", self.runtime / "qos.yaml"):
            with self.subTest(path=path):
                saved = path.read_bytes()
                path.unlink()
                with self.assertRaisesRegex(ValueError, "录包"):
                    self.split()
                self.assertFalse(self.out.exists())
                path.write_bytes(saved)
        self.recorder.write_text("#!/bin/bash\nexit 1\n")
        with self.assertRaisesRegex(ValueError, "录包.*不一致"):
            self.split()
        self.assertFalse(self.out.exists())

    def test_reject_non_arm_and_publish_nothing(self):
        write(self.raw / "cgi430_driver/lib/unexpected", elf(62))
        with self.assertRaisesRegex(ValueError, "ARM64"):
            self.split()
        self.assertFalse(self.out.exists())

    def test_reject_external_symlinks(self):
        (self.raw / "cgi430_driver/lib/reference").symlink_to(write(self.ws / "build/unsafe"))
        with self.assertRaisesRegex(ValueError, "外部链接"):
            self.split()
        self.assertFalse(self.out.exists())

    def test_reject_vehicle_calibrations(self):
        write(self.loc / "lightning_lm/share/lightning_lm/config/sany/calibrations.yaml")
        with self.assertRaisesRegex(ValueError, "私有配置"):
            self.split()
        self.assertFalse(self.out.exists())

    def test_reject_legacy_entry(self):
        write(self.raw / "lightning_lm/bin/run_loc.sh", 'source "$BASE/config/site.bash"\n')
        with self.assertRaisesRegex(ValueError, "旧部署目录"):
            self.split()
        self.assertFalse(self.out.exists())

    def test_reject_workspace_revision_mismatch(self):
        import yaml
        pinned = {repo: {"version": sha} for repo, sha in self.shas.items() if repo != "lightning-lm"}
        write(self.src / "lightning-lm/workspace.repos", yaml.safe_dump({"repositories": pinned}))
        for repo in self.shas:
            (self.src / repo / ".git").mkdir(parents=True)
        def git(command, **kwargs):
            return self.shas[command[2].name] if "rev-parse" in command else b""
        with patch.object(wheel.subprocess, "check_output", side_effect=git):
            self.assertEqual(wheel.revisions(self.ws), self.shas)
            self.shas["Livox-SDK2"] = "f" * 40
            with self.assertRaisesRegex(ValueError, "不一致"):
                wheel.revisions(self.ws)


if __name__ == "__main__":
    unittest.main()
