#!/usr/bin/env python3
"""在 Linux 上运行 python3 scripts/arm64/test_release.py。无需 Docker 或车辆。"""
from pathlib import Path
import hashlib
import io
import runpy
import subprocess
import sys
import tarfile
import tempfile
import unittest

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
                     "runtime/.git/config", "install/lib/libcrypto.so.3", "install/lib/libssl.so.3"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                check(tarfile.TarInfo(name))
        for kind in (tarfile.SYMTYPE, tarfile.LNKTYPE, tarfile.FIFOTYPE, tarfile.CHRTYPE):
            item = tarfile.TarInfo("install/lib/sample")
            item.type = kind
            with self.subTest(kind=kind), self.assertRaises(ValueError):
                check(item)

    def test_hash_before_unpack_and_duplicate_file(self):
        with tempfile.TemporaryDirectory(dir="/tmp") as d:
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
