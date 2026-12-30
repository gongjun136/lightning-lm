#!/usr/bin/env python3
"""在 Linux 上运行 python3 scripts/arm64/test_release.py。无需 Docker 或车辆。"""
from pathlib import Path
import hashlib
import io
import os
import runpy
import subprocess
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
VERIFIER = HERE / "verify-arm64-temp.py"
verify = runpy.run_path(str(VERIFIER))


class ReleaseTests(unittest.TestCase):
    def test_manifest(self):
        tests = subprocess.check_output(
            [sys.executable, "-I", "-B", VERIFIER, "--list-tests"], text=True).splitlines()
        self.assertEqual(len(tests), 14)
        self.assertEqual(len(set(tests)), len(tests))
        self.assertTrue({"regional_geometry_test", "motion_reachability_test",
                         "relocalization_confirmation_test", "sany_implement_angles_wire_test"} <= set(tests))
        for test in tests:
            self.assertRegex(test, r"^[a-z][a-z0-9_]*_test$")

    def test_archive_paths_and_types(self):
        check = verify["member_path"]
        self.assertEqual(str(check(tarfile.TarInfo("proof/commit"))), "proof/commit")
        for name in ("../x", "site/../../x", "tests//x", "site/./x", "tests/a\nb", "/tmp/escape",
                     "site/localization.yaml", "run_loc.sh", "manifest.json/x", "runtime/scripts/run_sany_lidar_loc.sh",
                     "install/.git/config", "install/lib/libcrypto.so.3", "install/lib/libssl.so.3"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                check(tarfile.TarInfo(name))
        for kind in (tarfile.SYMTYPE, tarfile.LNKTYPE, tarfile.FIFOTYPE, tarfile.CHRTYPE):
            item = tarfile.TarInfo("install/lib/sample")
            item.type = kind
            with self.subTest(kind=kind), self.assertRaises(ValueError):
                check(item)

    def test_hash_before_unpack_and_duplicate_file(self):
        with tempfile.TemporaryDirectory() as d, patch.dict(
                verify["unpack"].__globals__, SCRATCH_ROOT=Path(d)):
            root = Path(d) / "unpacked"
            root.mkdir()
            archive = Path(d) / "candidate.tgz"
            with tarfile.open(archive, "w:gz") as tf:
                for content in (b"one", b"two"):
                    member = tarfile.TarInfo("proof/commit")
                    member.size = len(content)
                    tf.addfile(member, io.BytesIO(content))
            with self.assertRaises(ValueError):
                verify["unpack"](archive, "0" * 64, root)
            self.assertEqual(list(root.iterdir()), [])
            with self.assertRaises(ValueError):
                verify["unpack"](archive, hashlib.sha256(archive.read_bytes()).hexdigest(), root)
            self.assertEqual((root / "proof/commit").read_bytes(), b"one")

    def test_archive_modes(self):
        share = "install/lightning_lm/share/lightning_lm/"
        for path, kind, mode in (("install", tarfile.DIRTYPE, 0o755),
                                 (share + "scripts/run_sany_ins_only.sh", tarfile.REGTYPE, 0o755),
                                 ("install/lightning_lm/bin/run_loc.sh", tarfile.REGTYPE, 0o755),
                                 ("install/lightning_lm/bin/record_sensors.sh", tarfile.REGTYPE, 0o755),
                                 ("install/lightning_lm/bin/setup_orin_cpu.sh", tarfile.REGTYPE, 0o755),
                                 ("tests/imu_qos_test", tarfile.REGTYPE, 0o755),
                                 ("manifest.json", tarfile.REGTYPE, 0o644)):
            member = tarfile.TarInfo(path)
            member.type, member.mode = kind, mode
            self.assertEqual(str(verify["member_path"](member)), path)
            for bad in (0o750, 0o640, 0o777, 0o4755, 0o644 if mode == 0o755 else 0o755):
                member.mode = bad
                with self.subTest(path=path, mode=bad), self.assertRaises(ValueError):
                    verify["member_path"](member)

    def test_elf_allows_share_runtime_assets_only_inside_install(self):
        with tempfile.TemporaryDirectory() as tmp:
            with patch.dict(os.environ, BUILD_ROOT=tmp):
                allowed = runpy.run_path(str(HERE / "elf.py"))["allowed"]
        share = Path("lightning_lm/share/lightning_lm")
        for interface in verify["INTERFACES"]:
            pkg = interface.split('/')[0]
            for suffix in ('.msg', '.idl'):
                self.assertTrue(allowed(Path(pkg, 'share', interface + suffix)))
                self.assertFalse(allowed(Path(pkg, 'share', 'other', 'msg', 'Private' + suffix)))
        for rel in (share / "config/sany/localization.yaml",
                    share / "scripts/run_sany_lidar_loc.sh",
                    share / "scripts/diagnose_contract.json",
                    share / "scripts/rotate_runs.py",
                    Path("lightning_lm/bin/run_loc.sh"),
                    Path("lightning_lm/bin/record_sensors.sh"),
                    *(share / "scripts/recording" / name for name in verify["RECORDING"]),
                    Path("lightning_lm/bin/setup_orin_cpu.sh"),
                    share / "scripts/configure_orin_localization_isolation.py",
                    share / "deploy/env.bash",
                    share / "deploy/sany-loc-rotate.timer",
                    share / "deploy/sany-loc-rotate.service",
                    share / "release_meta.env"):
            with self.subTest(rel=rel):
                self.assertTrue(allowed(rel))
        for bad in (share / "scripts/foo.pyc", share / "config/extra.pcd", Path("lightning_lm/include/a.h"),
                    share / "scripts/recording/tests/test_recording_suite.py",
                    share / "scripts/recording/__pycache__/cli.pyc"):
            with self.subTest(bad=bad):
                self.assertFalse(allowed(bad))

    def test_recording_without_ros_or_workspace(self):
        sources = {p.name for p in (HERE.parent / "recording").iterdir() if p.suffix in (".py", ".yaml")}
        self.assertEqual(sources, set(verify["RECORDING"]))
        cmake = (HERE.parents[1] / "CMakeLists.txt").read_text()
        self.assertEqual(sources, {line.strip().split("/")[-1] for line in cmake.splitlines()
                                   if line.strip().startswith("scripts/recording/")})
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            entry = root / "install/lightning_lm/bin/record_sensors.sh"
            entry.parent.mkdir(parents=True)
            entry.write_bytes((HERE.parent / "deploy/record_sensors.sh").read_bytes())
            entry.chmod(0o755)
            runtime = root / verify["SHARE"] / "scripts/recording"
            runtime.mkdir(parents=True)
            for name in verify["RECORDING"]:
                (runtime / name).write_bytes((HERE.parent / "recording" / name).read_bytes())
            env = dict(PATH="/usr/bin:/bin", HOME=tmp, ROS_DOMAIN_ID="203", LC_ALL="C.UTF-8")
            verify["check_recording"](entry, root, env)
            self.assertFalse(list(runtime.rglob("__pycache__")))

    def test_stage_contract(self):
        entry = HERE / "arm-release.sh"
        help_text = subprocess.check_output(["bash", entry, "--help"], text=True)
        self.assertIn("stage  <GitHub完整SHA> <本机测试证据目录>", help_text)
        self.assertNotIn("/home/nvidia", help_text)
        legacy = subprocess.run(["bash", entry, "stage", "0" * 40, "/old", "map", "proof"],
                                capture_output=True, text=True)
        self.assertNotEqual(legacy.returncode, 0)
        self.assertIn("stage 需要", legacy.stderr)
        for name in ("stage.py", "elf.py", "verify-arm64-temp.py"):
            compile((HERE / name).read_bytes(), name, "exec")

    def test_foreign_overlay_rejected(self):
        install = Path("/tmp/example/install")
        env = {"AMENT_PREFIX_PATH": f"{install}/lightning_lm:/opt/ros/humble"}
        verify["check_prefixes"](env, install)
        for prefix in ("/work/other/install/lib", "/tmp/example/install-old/lib", "relative"):
            with self.subTest(prefix=prefix), self.assertRaises(ValueError):
                verify["check_prefixes"]({**env, "LD_LIBRARY_PATH": prefix}, install)

    def test_shell_syntax(self):
        for path in HERE.glob("*.sh"):
            with self.subTest(path=path):
                subprocess.run(["bash", "-n", path], check=True)


if __name__ == "__main__":
    unittest.main()
