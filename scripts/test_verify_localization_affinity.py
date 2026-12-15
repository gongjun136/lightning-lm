import tempfile
import unittest
from pathlib import Path
from verify_localization_affinity import verify


class AffinityTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.proc = self.root / "42"
        self.proc.mkdir()
        (self.proc / "cgroup").write_text("0::/test.scope\n")
        self.group = self.root / "test.scope"
        self.group.mkdir()
        self.effective = self.group / "cpuset.cpus.effective"
        self.effective.write_text("10-11")
        self.isolation = self.root / "isolated"
        self.isolation.write_text("10-11")

    def thread(self, tid, name, mask, nice=0):
        task = self.proc / "task" / str(tid)
        task.mkdir(exist_ok=True, parents=True)
        (task / "status").write_text(f"Name:\t{name}\nCpus_allowed_list:\t{mask}\n")
        (task / "stat").write_text(f"{tid} ({name}) S " + "0 " * 15 + str(nice))

    def check(self, **mode):
        return verify(42, True, proc_root=self.root, cgroup_root=self.root,
                      isolation_file=self.isolation, **mode)["passed"]

    def test_every_thread_and_effective_mask(self):
        self.thread(1, "loc_sensor", "10")
        self.thread(2, "loc_output", "11")
        self.thread(3, "loc_executor", "11")
        self.thread(4, "loc_match", "11", 5)
        self.thread(5, "dds", "10-11")
        self.assertTrue(self.check(dual_core=True))
        self.thread(6, "lazy", "9-11")
        self.assertFalse(self.check(dual_core=True))
        self.thread(6, "lazy", "11")
        self.thread(4, "loc_match", "11", 0)
        self.assertFalse(self.check(dual_core=True))
        self.thread(4, "loc_match", "11", 5)
        self.effective.write_text("0-11")
        self.assertFalse(self.check(dual_core=True))
        self.effective.unlink()
        self.assertFalse(self.check(dual_core=True))

    def test_ndt_worker_count_mask_and_priority(self):
        self.thread(1, "loc_sensor", "10")
        self.thread(2, "loc_output", "11")
        self.thread(3, "loc_executor", "11")
        self.thread(4, "loc_match", "11", 5)
        self.assertFalse(self.check(dual_core=True, ndt_threads=2))
        self.thread(5, "loc_ndt_worker", "11", 5)
        self.assertFalse(self.check(dual_core=True, ndt_threads=2))
        self.thread(5, "loc_ndt_worker", "10", 5)
        self.assertTrue(self.check(dual_core=True, ndt_threads=2))
        self.assertFalse(self.check(dual_core=True, ndt_threads=1))
        self.thread(1, "loc_sensor", "10", 5)
        self.assertFalse(self.check(dual_core=True, ndt_threads=2))
        self.thread(1, "loc_sensor", "10")
        self.thread(2, "loc_output", "11", 6)
        self.assertFalse(self.check(dual_core=True, ndt_threads=2))

    def test_lio_match_worker_count_mask_and_priority(self):
        self.thread(1, "loc_sensor", "10")
        self.thread(2, "loc_output", "11")
        self.thread(3, "loc_executor", "11")
        self.thread(4, "loc_match", "11", 8)
        self.thread(5, "loc_ndt_worker", "10", 5)
        self.thread(6, "loc_rx", "10")
        mode = dict(dual_core=True, sensor_executor=True, ndt_threads=2)
        self.assertTrue(self.check(**mode))
        self.assertTrue(self.check(**mode, lio_match_threads=1))
        self.assertFalse(self.check(**mode, lio_match_threads=2))

        for mask, nice in (("10", 5), ("10-11", 5), ("11", 4)):
            with self.subTest(mask=mask, nice=nice):
                self.thread(7, "loc_lio_worker", mask, nice)
                self.assertFalse(self.check(**mode))
                self.assertFalse(self.check(**mode, lio_match_threads=2))
        self.thread(7, "loc_lio_worker", "11", 5)
        self.assertTrue(self.check(**mode))
        self.assertTrue(self.check(**mode, lio_match_threads=2))
        self.assertFalse(self.check(**mode, lio_match_threads=1))

        # loc_match 的 nice 为 8，下面仅 LIO 辅助线程与关键线程的相对优先级不合格。
        self.thread(2, "loc_output", "11", 5)
        self.assertFalse(self.check(**mode))
        self.thread(2, "loc_output", "11")
        self.thread(3, "loc_executor", "11", 6)
        self.assertFalse(self.check(**mode, lio_match_threads=2))
        self.thread(3, "loc_executor", "11")
        self.thread(8, "loc_lio_worker", "11", 5)
        self.assertFalse(self.check(**mode, lio_match_threads=2))

    def test_sensor_executor_and_tum_writer(self):
        self.thread(1, "loc_sensor", "10")
        self.thread(2, "loc_output", "11")
        self.thread(3, "loc_executor", "11")
        self.thread(4, "loc_match", "11", 5)
        self.thread(5, "loc_ndt_worker", "10", 5)
        mode = dict(dual_core=True, sensor_executor=True, ndt_threads=2)
        self.assertFalse(self.check(**mode))
        self.thread(6, "loc_rx", "11")
        self.assertFalse(self.check(**mode))
        self.thread(6, "loc_rx", "10", 5)
        self.assertFalse(self.check(**mode))
        self.thread(6, "loc_rx", "10")
        self.assertTrue(self.check(**mode))
        self.thread(7, "loc_tum_writer", "11", 0)
        self.assertFalse(self.check(**mode))
        self.thread(7, "loc_tum_writer", "11", 10)
        self.assertTrue(self.check(**mode))
        self.thread(7, "loc_tum_writer", "10", 10)
        self.assertFalse(self.check(**mode))

    def test_worker(self):
        self.effective.write_text("0-9")
        self.thread(10, "loc_reloc", "0-9")
        self.thread(11, "icp", "3")
        self.assertTrue(self.check(worker=True))
        self.thread(11, "icp", "10")
        self.assertFalse(self.check(worker=True))

    def test_legacy(self):
        self.thread(1, "loc_sensor", "10")
        self.thread(2, "loc_output", "11")
        self.thread(3, "loc_executor", "11")
        self.thread(4, "loc_match", "0-9")
        self.thread(5, "loc_lio_worker", "0-9")
        self.assertTrue(self.check())
        self.assertFalse(self.check(dual_core=True))


if __name__ == "__main__":
    unittest.main()
