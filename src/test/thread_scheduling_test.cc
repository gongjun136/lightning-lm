#include "utils/thread_scheduling.h"

#include <algorithm>
#include <cerrno>
#include <cstdlib>
#include <omp.h>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include <pthread.h>
#include <sched.h>
#include <sys/resource.h>
#include <sys/syscall.h>
#include <unistd.h>

namespace {

void Require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

}  // namespace

int main(int argc, char** argv) {
    using lightning::threading::ConfigureCurrentThread;
    using lightning::threading::FormatCpuList;
    using lightning::threading::ParseCpuList;

    std::vector<int> cpus;
    std::string error;
    using namespace lightning::threading;
    Require(ValidateDualCoreRoles({11}, {10}, {11}, {11}, &error), "双核分工错误");
    Require(!ValidateDualCoreRoles({9, 11}, {10}, {11}, {11}, &error), "后台线程越界");
    Require(!ValidateDualCoreRoles({11}, {10, 11}, {11}, {11}, &error), "传感器线程未隔离");
    Require(!ValidateDualCoreRoles({11}, {10}, {10}, {11}, &error), "输出线程误用传感器核");
    Require(!ValidateDualCoreRoles({11}, {10}, {11}, {10}, &error), "执行器误用传感器核");
    Require(!CheckEffectiveCpuset("invalid", &error), "不能接受错误的控制组");
    if (argc == 2 && (std::string(argv[1]) == "--dual-core" || std::string(argv[1]) == "--dual-ndt")) {
        const int ndt = std::string(argv[1]) == "--dual-ndt" ? 2 : 1;
        // 在真正的 10-11 cpuset 中运行此项，普通 CTest 不依赖管理员权限。
        setenv("LIGHTNING_LM_ORIN_DUAL_CORE", "1", 1);
        setenv("LIGHTNING_LM_BACKGROUND_CPUS", "11", 1);
        setenv("LIGHTNING_LM_SENSOR_CPUS", "10", 1);
        setenv("LIGHTNING_LM_OUTPUT_CPUS", "11", 1);
        setenv("LIGHTNING_LM_EXECUTOR_CPUS", "11", 1);
        setenv("LIGHTNING_LM_LIO_THREADS", "1", 1);
        setenv("LIGHTNING_LM_NDT_THREADS", "4", 1);
        Require(!InitializeOnlineThreadPolicy(&error), "双核模式禁止四线程 NDT");
        setenv("LIGHTNING_LM_NDT_THREADS", ndt == 2 ? "2" : "1", 1);
        setenv("LIGHTNING_LM_LIO_THREADS", "2", 1);
        Require(!InitializeOnlineThreadPolicy(&error), "双核模式禁止多线程 LIO");
        setenv("LIGHTNING_LM_LIO_THREADS", "1", 1);
        setenv("LIGHTNING_LM_LIO_MATCH_THREADS", "3", 1);
        Require(!InitializeOnlineThreadPolicy(&error), "不能接受三个 LIO 近邻搜索线程");
        const bool fallback = std::getenv("TEST_LIO_FALLBACK") != nullptr;
        const bool single = std::getenv("TEST_LIO_SERIAL") != nullptr;
        const int requested = (fallback || (ndt == 2 && !single)) ? 2 : 1;
        if (requested == 2) setenv("LIGHTNING_LM_LIO_MATCH_THREADS", "2", 1);
        else if (single) setenv("LIGHTNING_LM_LIO_MATCH_THREADS", "1", 1);
        else unsetenv("LIGHTNING_LM_LIO_MATCH_THREADS");
        error.clear();
        if (!InitializeOnlineThreadPolicy(&error)) throw std::runtime_error(error);
        Require(DualCoreLioMatchThreads() == requested, "近邻搜索预算或默认值错误");
        Require(DualCoreTracking(), "双核模式未生效");
        Require(DualCoreNdtThreads() == ndt, "NDT 线程数错误");
        auto expect = [](int cpu) {
            cpu_set_t mask;
            Require(!sched_getaffinity(0, sizeof(mask), &mask) &&
                    CPU_COUNT(&mask) == 1 && CPU_ISSET(cpu, &mask), "线程实际亲和性错误");
        };
        expect(11);
        std::thread sensor([&] {
            expect(11);
            const int initial_nice = getpriority(PRIO_PROCESS, 0);
            ConfigureSensorThread();
            Require(DualCoreLioMatchThreads() == (fallback ? 1 : requested), "近邻搜索回退状态错误");
            expect(10);
            for (int pass = 0; pass < 4; ++pass) {
                int checked = 0;
                #pragma omp parallel num_threads(DualCoreLioMatchThreads()) reduction(+:checked)
                {
                    ApplyOnlineParallelWorkerPolicy();
                    const bool helper = omp_get_thread_num() != 0;
                    cpu_set_t mask;
                    char name[16]{};
                    const int nice = getpriority(PRIO_PROCESS, 0);
                    if (!sched_getaffinity(0, sizeof(mask), &mask) && CPU_COUNT(&mask) == 1 &&
                        CPU_ISSET(helper ? 11 : 10, &mask) && (helper ? nice >= 5 : nice == initial_nice) &&
                        !pthread_getname_np(pthread_self(), name, sizeof(name)) &&
                        std::string(name) == (helper ? "loc_lio_worker" : "loc_sensor")) ++checked;
                }
                Require(checked == DualCoreLioMatchThreads(), "LIO 搜索工作组数量、优先级或绑核不符");
            }
            std::thread inherited([&] {
                expect(10);
                cpu_set_t outside;
                CPU_ZERO(&outside);
                CPU_SET(9, &outside);
                Require(sched_setaffinity(0, sizeof(outside), &outside) < 0, "子线程越过控制组");
                expect(10);
            });
            inherited.join();
        });
        std::thread match([&] {
            ConfigureMatchThread();
            expect(11);
            Require(getpriority(PRIO_PROCESS, 0) >= 5, "匹配线程优先级错误");
            for (int pass = 0; pass < 3; ++pass) {
                int checked = 0;
                #pragma omp parallel num_threads(ndt) reduction(+:checked)
                {
                    cpu_set_t mask;
                    char name[16]{};
                    const bool helper = omp_get_thread_num() != 0;
                    if (ConfigureNdtTeamMember() && omp_get_num_threads() == ndt &&
                        !sched_getaffinity(0, sizeof(mask), &mask) && CPU_COUNT(&mask) == 1 &&
                        CPU_ISSET(helper ? 10 : 11, &mask) && getpriority(PRIO_PROCESS, 0) >= 5 &&
                        !pthread_getname_np(pthread_self(), name, sizeof(name)) &&
                        std::string(name) == (helper ? "loc_ndt_worker" : "loc_match")) ++checked;
                }
                Require(checked == ndt, "NDT 工作组数量、优先级或绑核不符");
            }
            if (ndt == 2) Require(!ConfigureNdtTeamMember(), "不能接受缩成单线程的计算组");
        });
        std::thread output([&] {
            ApplyOnlineThreadRole(OnlineThreadRole::kOutput, "loc_output");
            expect(11);
        });
        ApplyOnlineThreadRole(OnlineThreadRole::kExecutor, "loc_executor");
        expect(11);
        sensor.join(); match.join(); output.join();
        return 0;
    }
    Require(ParseCpuList("1-3,5,3", cpus, &error), "valid CPU list parses");
    Require(cpus == std::vector<int>({1, 2, 3, 5}),
            "CPU list is expanded, sorted and deduplicated");
    Require(FormatCpuList(cpus) == "1-3,5", "CPU list is compactly formatted");
    Require(!ParseCpuList("3-1", cpus, &error), "descending range is rejected");
    Require(!ParseCpuList("1,,2", cpus, &error), "empty list item is rejected");

    bool thread_success = false;
    std::thread worker([&]() {
        cpu_set_t inherited;
        CPU_ZERO(&inherited);
        Require(sched_getaffinity(0, sizeof(inherited), &inherited) == 0,
                "thread affinity can be read");
        int selected_cpu = -1;
        for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu) {
            if (CPU_ISSET(cpu, &inherited)) {
                selected_cpu = cpu;
                break;
            }
        }
        Require(selected_cpu >= 0, "at least one CPU is available");

        errno = 0;
        const auto thread_id = static_cast<id_t>(syscall(SYS_gettid));
        const int inherited_nice = getpriority(PRIO_PROCESS, thread_id);
        Require(!(inherited_nice == -1 && errno != 0), "thread nice can be read");
        const int requested_nice = std::min(19, std::max(1, inherited_nice + 1));
        Require(ConfigureCurrentThread("solid_sched_t", requested_nice,
                                       {selected_cpu}, &error),
                "thread scheduling policy applies");

        char name[16] = {};
        Require(pthread_getname_np(pthread_self(), name, sizeof(name)) == 0,
                "thread name can be read");
        Require(std::string(name) == "solid_sched_t", "thread name is applied");

        cpu_set_t applied;
        CPU_ZERO(&applied);
        Require(sched_getaffinity(0, sizeof(applied), &applied) == 0,
                "applied affinity can be read");
        Require(CPU_COUNT(&applied) == 1 && CPU_ISSET(selected_cpu, &applied),
                "thread is restricted to the requested CPU");

        const int outside_cpu = selected_cpu == 0 ? 1 : 0;
        Require(!ConfigureCurrentThread("solid_sched_t", 0, {outside_cpu}, &error),
                "thread cannot escape its inherited process CPU mask");
        CPU_ZERO(&applied);
        Require(sched_getaffinity(0, sizeof(applied), &applied) == 0,
                "affinity remains readable after rejected widening");
        Require(CPU_COUNT(&applied) == 1 && CPU_ISSET(selected_cpu, &applied),
                "rejected widening leaves the inherited mask unchanged");

        errno = 0;
        const int applied_nice = getpriority(PRIO_PROCESS, thread_id);
        Require(!(applied_nice == -1 && errno != 0), "applied nice can be read");
        Require(applied_nice >= requested_nice,
                "thread priority is no higher than the configured nice floor");
        thread_success = true;
    });
    worker.join();
    Require(thread_success, "thread scheduling test completes");
    cpu_set_t original;
    CPU_ZERO(&original);
    Require(sched_getaffinity(0, sizeof(original), &original) == 0, "read startup mask");
    std::vector<int> available;
    for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu)
        if (CPU_ISSET(cpu, &original)) available.push_back(cpu);
    if (available.size() >= 3) {
        setenv("LIGHTNING_LM_BACKGROUND_CPUS", std::to_string(available[0]).c_str(), 1);
        setenv("LIGHTNING_LM_SENSOR_CPUS", std::to_string(available[1]).c_str(), 1);
        setenv("LIGHTNING_LM_OUTPUT_CPUS", std::to_string(available[2]).c_str(), 1);
        setenv("LIGHTNING_LM_EXECUTOR_CPUS", std::to_string(available[2]).c_str(), 1);
        Require(lightning::threading::InitializeOnlineThreadPolicy(&error),
                "role policy validates against original startup mask");
        auto expect_cpu = [&](int expected) {
            cpu_set_t mask;
            CPU_ZERO(&mask);
            Require(sched_getaffinity(0, sizeof(mask), &mask) == 0 &&
                    CPU_COUNT(&mask) == 1 && CPU_ISSET(expected, &mask),
                    "actual mask matches assigned role exactly");
        };
        expect_cpu(available[0]);
        std::thread sensor([&] {
            using namespace lightning::threading;
            expect_cpu(available[0]);
            ApplyOnlineThreadRole(OnlineThreadRole::kSensor, "loc_sensor");
            expect_cpu(available[1]);
#pragma omp parallel num_threads(2)
            {
                ApplyOnlineParallelWorkerPolicy();
                expect_cpu(omp_get_thread_num() == 0 ? available[1] : available[0]);
            }
        });
        sensor.join();
        expect_cpu(available[0]);
        lightning::threading::ApplyOnlineThreadRole(
            lightning::threading::OnlineThreadRole::kExecutor, "loc_executor");
        expect_cpu(available[2]);
    }
    return 0;
}
