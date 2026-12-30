"""用临时数据和本地接收目录验收封存、归档与传输。"""

import contextlib
import csv
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest import mock

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cli
import manifest
import transfer


class ArchiveTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.session = self.root / "mapping_20261230_123456"
        self.dataset = self.root / "dataset"
        self.bag = self.session / "bag"
        self.bag.mkdir(parents=True)
        self.shards = ["bag_2.mcap", "bag_10.mcap"]
        for i, name in enumerate(self.shards):
            (self.bag / name).write_bytes(b"mcap" * (i + 1))
        topics = ["/livox/lidar_a", "/livox/lidar_b", "/livox/lidar_c", "/livox/imu_a",
                  "/cgi430/imu/data_raw", "/SpeThrCAN4_topic"]
        self.info = dict(storage_identifier="mcap", relative_file_paths=self.shards,
                         starting_time={"nanoseconds_since_epoch": 1798605296123456789},
                         duration={"nanoseconds": 1500000000}, message_count=len(topics),
                         topics_with_message_count=[dict(topic_metadata={"name": name}, message_count=1)
                                                    for name in topics])
        self.metadata()
        for name in manifest.EVIDENCE + manifest.REPORTS + manifest.SNAPSHOTS:
            (self.session / name).parent.mkdir(exist_ok=True)
            (self.session / name).write_text("{}\n", encoding="utf-8")
        self.capture = dict(forced_shutdown=False, vehicle=0, site="test_site", purpose="mapping",
                            source_host="test", source_path="/test/session", notes="静置, 转弯")
        self.write_json("capture.metadata.json", self.capture)
        self.write_json("quality.json", dict(mode="quick", passed=True))

    def metadata(self):
        (self.bag / "metadata.yaml").write_text(yaml.safe_dump(
            {"rosbag2_bagfile_information": self.info}), encoding="utf-8")

    def write_json(self, name, value):
        (self.session / name).write_text(json.dumps(value), encoding="utf-8")

    def archive(self):
        return manifest.archive(self.session, self.dataset, "试验场")

    def test_seal_archive_and_collision(self):
        manifest.seal(self.session)
        sums = (self.session / "SHA256SUMS").read_text().splitlines()
        self.assertEqual([line.split("  ")[1] for line in sums[:2]], ["bag/" + n for n in self.shards])
        with self.assertRaisesRegex(ValueError, "full"):
            self.archive()
        self.write_json("quality.json", dict(mode="full", passed=True))
        result = self.archive()
        archived = self.dataset / "sites/test_site/raw/rig_3lidar_cgi430/mapping" / self.session.name
        self.assertEqual(str(archived), result["archive"])
        sidecar = json.loads(archived.with_suffix(".source.json").read_text(encoding="utf-8"))
        self.assertTrue(all(f["matched_source_sha256"] for f in sidecar["files"]))
        self.assertEqual(sidecar["source_host"], "test")
        self.assertTrue((archived.with_suffix(".evidence") / "clock.jsonl").is_file())
        checksums = archived.with_suffix(".sha256").read_text().splitlines()
        self.assertEqual([line.split("  ")[1] for line in checksums], self.shards + ["metadata.yaml"])
        with (self.dataset / "manifest.csv").open(encoding="utf-8-sig", newline="") as stream:
            reader = csv.DictReader(stream)
            self.assertEqual(reader.fieldnames, manifest.COLUMNS)
            row, = list(reader)
        self.assertEqual(row["payload_file"], ";".join(self.shards))
        self.assertEqual(row["payload_sha256"], ";".join(manifest.sha256(self.bag / n)
                                                         for n in self.shards))
        self.assertEqual(row["payload_bytes"], "12")
        self.assertEqual(row["notes"], self.capture["notes"])
        self.assertEqual(row["quality_status"], "passed")
        self.assertTrue((archived / "metadata.yaml").is_file())
        with mock.patch.object(manifest, "sha256", side_effect=AssertionError), self.assertRaises(FileExistsError):
            self.archive()
        self.assertTrue((self.bag / self.shards[0]).is_file())

    def test_conflicting_sidecar_and_invalid_site_fail_before_copy(self):
        self.write_json("quality.json", dict(mode="full", passed=True))
        folder = self.dataset / "sites/test_site/raw/rig_3lidar_cgi430/mapping"
        folder.mkdir(parents=True)
        existing = folder / f"{self.session.name}.source.json"
        existing.write_text("original")
        with self.assertRaises(FileExistsError):
            self.archive()
        self.assertEqual(existing.read_text(), "original")
        self.write_json("capture.metadata.json", dict(self.capture, site="../escape"))
        with self.assertRaises(ValueError):
            self.archive()

    def test_index_without_trailing_newline(self):
        manifest.seal(self.session)
        self.write_json("quality.json", dict(mode="full", passed=True))
        self.dataset.mkdir()
        path = self.dataset / "manifest.csv"
        path.write_text(",".join(manifest.COLUMNS) + "\r\n" + ",".join(["old"] * 18),
                        encoding="utf-8-sig")
        before = path.read_bytes()
        self.archive()
        self.assertTrue(path.read_bytes().startswith(before + b"\r\n"))
        with path.open(encoding="utf-8-sig", newline="") as stream:
            previous, current = list(csv.DictReader(stream))
        self.assertEqual(previous["sequence_id"], "old")
        self.assertEqual(current["site_name_zh"], "试验场")

    def test_bad_copy_not_registered(self):
        manifest.seal(self.session)
        self.write_json("quality.json", dict(mode="full", passed=True))
        with mock.patch.object(manifest.shutil, "copyfile", side_effect=lambda _, p: p.write_bytes(b"x")):
            with self.assertRaisesRegex(ValueError, "副本"):
                self.archive()
        self.assertFalse((self.dataset / "manifest.csv").exists())
        self.assertFalse(any(self.dataset.rglob("*.mcap")))

    def test_qa_and_seal_are_different_checks(self):
        self.write_json("quality.json", dict(mode="quick", passed=False))
        with self.assertRaisesRegex(ValueError, "质检|quick"):
            manifest.seal(self.session)
        self.write_json("quality.json", dict(mode="quick", passed=True))
        self.write_json("capture.metadata.json", dict(self.capture, forced_shutdown=True))
        with self.assertRaisesRegex(ValueError, "退出"):
            manifest.seal(self.session)
        self.write_json("capture.metadata.json", self.capture)
        manifest.seal(self.session)
        self.write_json("quality.json", dict(mode="full", passed=False))
        self.assertEqual(self.archive()["row"]["quality_status"], "failed")

    def test_rejects_unlisted_duplicate_and_escaped_files(self):
        for names in (self.shards[:1], self.shards + self.shards, ["../outside.mcap"],
                      ["/tmp/a.mcap"], ["a\\b.mcap"], ["x\n.mcap"], ["x.mcap"]):
            with self.subTest(names=names), self.assertRaises(ValueError):
                self.info["relative_file_paths"] = names
                self.metadata()
                manifest.bag_files(self.session)
        self.info["relative_file_paths"] = self.shards
        self.metadata()
        path = self.bag / self.shards[0]
        path.unlink()
        path.symlink_to(self.bag / self.shards[1])
        with self.assertRaisesRegex(ValueError, "符号链接"):
            manifest.bag_files(self.session)

    def test_changed_source_and_injected_manifest_are_rejected(self):
        manifest.seal(self.session)
        (self.bag / self.shards[0]).write_bytes(b"tamper")
        with self.assertRaises(ValueError):
            manifest.seal(self.session)
        with self.assertRaises(ValueError):
            transfer.transfer(self.session, True)
        (self.bag / self.shards[0]).write_bytes(b"mcap")
        with (self.session / "SHA256SUMS").open("a") as stream:
            stream.write("0" * 64 + "  ../id_rsa\n")
        with self.assertRaises(ValueError):
            transfer.transfer(self.session, True)

    def test_evidence_tampering_and_incomplete_full_report(self):
        manifest.seal(self.session)
        checksums = (self.session / "SHA256SUMS").read_bytes()
        self.write_json("quality.json", dict(mode="full", passed=False, time_certified=False,
                                             time_sync=dict(slave=dict(status="INCOMPLETE",
                                                                       code="CLOCK_EVIDENCE_GAP"))))
        for name in ("clock.jsonl", "quality_and_inputs.jsonl"):
            path = self.session / name
            data = path.read_bytes()
            path.write_bytes(data + b"{}\n")
            with self.assertRaisesRegex(ValueError, "封存"):
                self.archive()
            path.write_bytes(data)
        result = self.archive()
        self.assertEqual(result["row"]["quality_status"], "failed")
        source = json.loads(Path(result["archive"]).with_suffix(".source.json").read_text())
        self.assertFalse(source["time_certified"])
        self.assertEqual(source["quality"]["time_sync"]["slave"]["code"], "CLOCK_EVIDENCE_GAP")
        self.assertEqual((self.session / "SHA256SUMS").read_bytes(), checksums)

    def test_transfer_preview_local_only(self):
        (self.session / "id_rsa").write_text("私钥示例", encoding="utf-8")
        (self.session / "snapshots/credentials").write_text("test")
        manifest.seal(self.session)
        with mock.patch.object(subprocess, "run", side_effect=AssertionError):
            preview = transfer.transfer(self.session, dry_run=True)
        self.assertEqual(preview["target"],
                         f"ad@192.168.10.50:/home/ad/gj_ws/rosbag/2026-12-30/{self.session.name}/")
        self.assertFalse(preview["verified"])
        self.assertNotIn("id_rsa", preview["files"])
        self.assertNotIn("snapshots/credentials", preview["files"])
        self.assertNotIn("--delete", preview["rsync"])
        self.assertEqual(preview["rsync"][:5],
                         ["rsync", "-avz", "--zc=zstd", "--zl=1", "--partial"])
        with self.assertRaises(ValueError):
            transfer.transfer(self.root / "x;bad_20261230_123456", True)
        with self.assertRaises(ValueError):
            transfer.transfer(self.root / "bad_20261330_123456", True)

    def test_cli_preview_has_no_destination_override(self):
        manifest.seal(self.session)
        args = ["cli.py", "transfer-50", "--session", str(self.session), "--dry-run"]
        with mock.patch.object(subprocess, "run", side_effect=AssertionError), \
                mock.patch.object(sys, "argv", args), contextlib.redirect_stdout(io.StringIO()) as out:
            self.assertEqual(cli.main(), 0)
            self.assertTrue(json.loads(out.getvalue())["dry_run"])
            args.extend(["--target", "/tmp/override"])
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                cli.main()

    def test_receiver_rejects_wrong_directory_and_no_space(self):
        folder = self.root / "target"
        request = dict(phase="prepare", folder=str(folder), name=self.session.name,
                       sizes={"bag/bag_0.mcap": 32})
        folder.symlink_to(self.session, target_is_directory=True)
        with self.assertRaisesRegex(ValueError, "符号链接"):
            transfer._remote_stage(request)
        folder.unlink()
        with mock.patch.object(Path, "is_mount", return_value=True), self.assertRaisesRegex(ValueError, "挂载点"):
            transfer._remote_stage(request)
        fs = SimpleNamespace(f_bavail=0, f_frsize=1, f_files=10, f_favail=10)
        with mock.patch("os.statvfs", return_value=fs), self.assertRaisesRegex(ValueError, "空间"):
            transfer._remote_stage(request)
        self.assertFalse(any(folder.iterdir()))

    def test_secret_in_approved_filename_blocks_transfer(self):
        (self.session / "recorder.log").write_text("password=example")
        manifest.seal(self.session)
        with self.assertRaisesRegex(ValueError, "凭据"):
            transfer.transfer(self.session, dry_run=True)

    def test_receiver_resume_verification_and_conflict(self):
        # 强制用本地 Python 和临时目录运行接收脚本，禁止调用网络命令。
        remote = self.root / "receiver"
        final = remote / "2026-12-30" / self.session.name
        incoming = final.with_name(".incoming_" + final.name)
        run = subprocess.run
        manifest.seal(self.session)
        corrupt_copy = True

        def local_only(command, **kwargs):
            if command[0] == "ssh":
                self.assertEqual(command[-2:], [transfer.HOST, "python3 -I -"])
                return run([sys.executable, "-I", "-"], stderr=subprocess.PIPE, **kwargs)
            self.assertEqual(command[0], "rsync")
            if command == ["rsync", "--version"]:
                return run(command, **kwargs)
            self.assertTrue(command[-1].endswith(str(incoming) + "/"))
            local = command[:command.index("-e")] + ["--", command[-2], str(incoming) + "/"]
            result = run(local, **kwargs)
            if corrupt_copy:
                (incoming / "bag" / self.shards[0]).write_bytes(b"bad!")
            return result

        with mock.patch.object(transfer, "ROOT", str(remote)), mock.patch.object(
                subprocess, "run", side_effect=local_only):
            with self.assertRaises(RuntimeError):
                transfer.transfer(self.session, False)
            self.assertTrue(incoming.is_dir())
            self.assertFalse(final.exists())
            corrupt_copy = False
            self.assertTrue(transfer.transfer(self.session, False)["verified"])
            self.assertFalse(incoming.exists())
            self.assertEqual((final / "bag" / self.shards[0]).read_bytes(), b"mcap")
            with self.assertRaises(RuntimeError):
                transfer.transfer(self.session, False)
            self.assertFalse(incoming.exists())
            self.assertTrue(self.session.exists())


if __name__ == "__main__":
    unittest.main()
