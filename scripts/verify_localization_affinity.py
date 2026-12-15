#!/usr/bin/env python3
"""Verify actual Linux thread masks and boot isolation; never changes affinity."""
import argparse
import json
from pathlib import Path


def cpus(text):
    result = set()
    for item in text.strip().split(","):
        if not item:
            continue
        ends = item.split("-")
        first, last = int(ends[0]), int(ends[-1])
        result.update(range(first, last + 1))
    return result


def effective_cpuset(proc, cgroup_root):
    for line in (proc / "cgroup").read_text().splitlines():
        if line.startswith("0::/") and ".." not in line:
            return cpus((cgroup_root / line[4:] / "cpuset.cpus.effective").read_text())
    raise ValueError("缺少 cgroup v2 记录")


def verify(pid, require_isolation=False, dual_core=False, worker=False, *, ndt_threads=None, sensor_executor=False,
           lio_match_threads=None, proc_root=Path("/proc"), cgroup_root=Path("/sys/fs/cgroup"),
           isolation_file=Path("/sys/devices/system/cpu/isolated")):
    expected = {"loc_sensor": {10}, "loc_output": {11}, "loc_executor": {11}}
    background = set(range(10))
    errors = []
    priority = {}
    threads = []
    found = set()
    proc = proc_root / str(pid)
    if worker:
        expected = {"loc_reloc": background}
    elif dual_core:
        background = {10, 11}
        expected.update(loc_match={11})
        if sensor_executor:
            expected.update(loc_rx={10})
        if ndt_threads == 2:
            expected.update(loc_ndt_worker={10})
        if lio_match_threads == 2:
            expected.update(loc_lio_worker={11})
    if dual_core or worker:
        try:
            actual = effective_cpuset(proc, cgroup_root)
            if actual != background:
                errors.append(f"进程 cpuset 生效范围错误 {sorted(actual)}")
        except (OSError, ValueError) as exc:
            errors.append(f"无法检查 cpuset {exc}")
    for task in sorted((proc / "task").iterdir()):
        try:
            status = dict(line.split(":", 1) for line in (task / "status").read_text().splitlines())
        except FileNotFoundError:
            continue
        name = status["Name"].strip()
        if dual_core and name == "loc_rx":
            expected[name] = {10}
        if dual_core and name == "loc_tum_writer":
            expected[name] = {11}
        if dual_core and name == "loc_ndt_worker":
            if ndt_threads == 1:
                errors.append("单线程模式发现额外 NDT 辅助线程")
            expected[name] = {10}
        if dual_core and name == "loc_lio_worker":
            if lio_match_threads == 1:
                errors.append("单线程模式发现额外 LIO 匹配辅助线程")
            expected[name] = {11}
        allowed = cpus(status["Cpus_allowed_list"])
        desired = expected.get(name, background)
        valid = allowed == desired if name in expected else bool(allowed) and allowed <= background
        if dual_core and name in expected:
            try:
                # /proc/<tid>/stat 的第 19 列为 nice，线程名中可能包含空格。
                nice = int((task / "stat").read_text().rsplit(")", 1)[1].split()[16])
                priority[name] = nice
                if name == "loc_tum_writer" and nice < 10:
                    errors.append(f"TID {task.name} {name} nice 小于 10")
                if name in ("loc_match", "loc_ndt_worker", "loc_lio_worker") and nice < 5:
                    errors.append(f"TID {task.name} {name} nice 小于 5")
            except (OSError, ValueError, IndexError):
                errors.append(f"TID {task.name} 无法核验匹配线程 nice")
        if not valid:
            errors.append(f"TID {task.name} {name}: unexpected mask {sorted(allowed)}")
        if name in expected:
            if name in found:
                errors.append(f"duplicate critical role: {name}")
            found.add(name)
        threads.append(dict(tid=int(task.name), name=name, cpus=sorted(allowed), valid=valid))
    for name in expected.keys() - found:
        errors.append(f"missing critical role: {name}")
    for matcher, critical in (("loc_ndt_worker", "loc_rx"), ("loc_ndt_worker", "loc_sensor"),
                              ("loc_match", "loc_output"), ("loc_match", "loc_executor"),
                              ("loc_lio_worker", "loc_output"), ("loc_lio_worker", "loc_executor")):
        if matcher in priority and critical in priority and priority[matcher] <= priority[critical]:
            errors.append(f"{matcher} 的 nice 应高于 {critical}，使匹配调度优先级更低")
    isolated = cpus(isolation_file.read_text())
    if require_isolation and not {10, 11} <= isolated:
        errors.append("boot scheduler isolation for CPUs 10-11 is absent")
    return dict(pid=pid, isolated_cpus=sorted(isolated), threads=threads, errors=errors, nice=priority,
                passed=not errors,
                limitation="Affinity/isolation readback does not establish deadlines; collect loaded timing and IRQ deltas.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pid", type=int)
    parser.add_argument("--require-isolation", action="store_true")
    parser.add_argument("--ndt-threads", type=int, choices=[1, 2], help="检查实际 NDT 线程数")
    parser.add_argument("--lio-match-threads", type=int, choices=[1, 2], help="检查实际 LIO 匹配线程数")
    parser.add_argument("--sensor-executor", action="store_true", help="要求双核多雷达接收线程独立运行在 CPU 10")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--dual-core", action="store_true", help="检查双核跟踪进程及所有线程")
    mode.add_argument("--worker", action="store_true", help="检查独立重定位进程及所有线程")
    args = parser.parse_args()
    if args.ndt_threads is not None and not args.dual_core:
        parser.error("--ndt-threads 需同时指定 --dual-core")
    if args.lio_match_threads is not None and not args.dual_core:
        parser.error("--lio-match-threads 需同时指定 --dual-core")
    if args.sensor_executor and not args.dual_core:
        parser.error("--sensor-executor 需同时指定 --dual-core")
    result = verify(args.pid, args.require_isolation, args.dual_core, args.worker,
                    ndt_threads=args.ndt_threads, sensor_executor=args.sensor_executor,
                    lio_match_threads=args.lio_match_threads)
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if result["passed"] else 1)
