#include "utils/thread_scheduling.h"

#include <algorithm>
#include <cerrno>
#include <charconv>
#include <cstring>
#include <string>
#include <array>
#include <cstdlib>
#include <stdexcept>
#include <iostream>
#include <sstream>
#include <fstream>
#include <filesystem>
#include <omp.h>

#include <pthread.h>
#include <sched.h>
#include <sys/resource.h>
#include <sys/syscall.h>
#include <unistd.h>

namespace lightning::threading {
namespace {

constexpr int kMaxNice = 19;
std::array<std::vector<int>, 4> online_masks;
bool online_policy_enabled = false;
bool dual_core_tracking = false;
int dual_core_ndt_threads = 1;
int dual_core_lio_match_threads = 1;
thread_local bool lio_search_serial = false;
constexpr int kMatchNice = 5;

std::string_view Trim(std::string_view text) {
    while (!text.empty() && (text.front() == ' ' || text.front() == '\t')) {
        text.remove_prefix(1);
    }
    while (!text.empty() && (text.back() == ' ' || text.back() == '\t')) {
        text.remove_suffix(1);
    }
    return text;
}

bool ParseCpu(std::string_view text, int& cpu, std::string* error) {
    text = Trim(text);
    if (text.empty()) {
        if (error) *error = "CPU index is empty";
        return false;
    }
    int parsed = 0;
    const auto result =
        std::from_chars(text.data(), text.data() + text.size(), parsed);
    if (result.ec != std::errc() || result.ptr != text.data() + text.size() ||
        parsed < 0 || parsed >= CPU_SETSIZE) {
        if (error) {
            *error = "CPU index must be an integer in [0, " +
                     std::to_string(CPU_SETSIZE - 1) + "]";
        }
        return false;
    }
    cpu = parsed;
    return true;
}

void SetError(std::string* error, const std::string& message) {
    if (error && error->empty()) *error = message;
}

}  // namespace

bool ParseCpuList(std::string_view text, std::vector<int>& cpus,
                  std::string* error) {
    std::vector<int> parsed;
    text = Trim(text);
    if (text.empty()) {
        cpus.clear();
        return true;
    }

    std::size_t offset = 0;
    while (offset <= text.size()) {
        const std::size_t comma = text.find(',', offset);
        std::string_view item = text.substr(
            offset, comma == std::string_view::npos ? text.size() - offset
                                                    : comma - offset);
        item = Trim(item);
        if (item.empty()) {
            if (error) *error = "CPU list contains an empty item";
            return false;
        }

        const std::size_t dash = item.find('-');
        int first = 0;
        int last = 0;
        if (dash == std::string_view::npos) {
            if (!ParseCpu(item, first, error)) return false;
            last = first;
        } else {
            if (item.find('-', dash + 1) != std::string_view::npos ||
                !ParseCpu(item.substr(0, dash), first, error) ||
                !ParseCpu(item.substr(dash + 1), last, error)) {
                return false;
            }
            if (first > last) {
                if (error) *error = "CPU range start must not exceed its end";
                return false;
            }
        }
        for (int cpu = first; cpu <= last; ++cpu) parsed.push_back(cpu);

        if (comma == std::string_view::npos) break;
        offset = comma + 1;
    }

    std::sort(parsed.begin(), parsed.end());
    parsed.erase(std::unique(parsed.begin(), parsed.end()), parsed.end());
    cpus = std::move(parsed);
    return true;
}

std::string FormatCpuList(const std::vector<int>& cpus) {
    if (cpus.empty()) return "unrestricted";
    std::string output;
    for (std::size_t index = 0; index < cpus.size();) {
        std::size_t end = index;
        while (end + 1 < cpus.size() && cpus[end + 1] == cpus[end] + 1) ++end;
        if (!output.empty()) output += ',';
        output += std::to_string(cpus[index]);
        if (end != index) output += '-' + std::to_string(cpus[end]);
        index = end + 1;
    }
    return output;
}

bool ConfigureCurrentThread(const std::string& name, int nice_floor,
                            const std::vector<int>& cpus, std::string* error) {
    if (error) error->clear();
    bool success = true;

    std::string thread_name = name.substr(0, 15);
    const int name_status = pthread_setname_np(pthread_self(), thread_name.c_str());
    if (name_status != 0) {
        SetError(error, "pthread_setname_np failed: " +
                            std::string(std::strerror(name_status)));
        success = false;
    }

    if (!cpus.empty()) {
        cpu_set_t inherited;
        CPU_ZERO(&inherited);
        if (sched_getaffinity(0, sizeof(inherited), &inherited) != 0) {
            SetError(error, "sched_getaffinity failed: " +
                                std::string(std::strerror(errno)));
            success = false;
        } else {
            cpu_set_t requested;
            CPU_ZERO(&requested);
            bool outside_inherited_mask = false;
            for (const int cpu : cpus) {
                if (!CPU_ISSET(cpu, &inherited)) outside_inherited_mask = true;
                CPU_SET(cpu, &requested);
            }
            if (outside_inherited_mask) {
                SetError(error,
                         "requested CPU affinity is outside the inherited process mask");
                success = false;
            } else if (sched_setaffinity(0, sizeof(requested), &requested) != 0) {
                SetError(error, "sched_setaffinity failed: " +
                                    std::string(std::strerror(errno)));
                success = false;
            }
        }
    }

    if (nice_floor > 0) {
        const auto thread_id = static_cast<id_t>(syscall(SYS_gettid));
        errno = 0;
        const int current_nice = getpriority(PRIO_PROCESS, thread_id);
        if (current_nice == -1 && errno != 0) {
            SetError(error, "getpriority failed: " +
                                std::string(std::strerror(errno)));
            success = false;
        } else {
            const int target_nice = std::min(kMaxNice, std::max(current_nice, nice_floor));
            if (target_nice != current_nice &&
                setpriority(PRIO_PROCESS, thread_id, target_nice) != 0) {
                SetError(error, "setpriority failed: " +
                                    std::string(std::strerror(errno)));
                success = false;
            }
        }
    }
    return success;
}

bool DualCoreTracking() { return dual_core_tracking; }
int DualCoreNdtThreads() { return dual_core_ndt_threads; }
int DualCoreLioMatchThreads() { return lio_search_serial ? 1 : dual_core_lio_match_threads; }

bool CheckEffectiveCpuset(const std::string& expected, std::string* error) {
    std::ifstream groups("/proc/self/cgroup");
    std::string line;
    while (std::getline(groups, line)) {
        if (line.rfind("0::/", 0) != 0 || line.find("..") != std::string::npos) continue;
        const auto path = std::filesystem::path("/sys/fs/cgroup") /
                          line.substr(4) / "cpuset.cpus.effective";
        std::string effective;
        std::ifstream source(path);
        if (std::getline(source, effective) && effective == expected) return true;
        break;
    }
    SetError(error, "进程不在指定的 cpuset 控制组，要求 CPU " + expected);
    return false;
}

bool ValidateDualCoreRoles(const std::vector<int>& background, const std::vector<int>& sensor,
                           const std::vector<int>& output, const std::vector<int>& executor,
                           std::string* error) {
    if (sensor != std::vector<int>{10} || background != std::vector<int>{11} ||
        output != background || executor != background) {
        SetError(error, "双核模式要求传感器运行在 CPU 10，后台、执行器和输出运行在 CPU 11");
        return false;
    }
    return true;
}

bool ConfigureNdtTeamMember() {
    if (!dual_core_tracking) return true;
    if (omp_get_num_threads() != dual_core_ndt_threads) return false;
    if (omp_get_thread_num() == 0) return true;
    // A new OpenMP worker inherits CPU 11 from loc_match. Move only this
    // helper to the validated CPU 10 mask. Never change the sensor thread.
    thread_local bool configured = false;
    if (configured) return true;
    try {
        ApplyOnlineThreadRole(OnlineThreadRole::kSensor, "loc_ndt_worker");
        std::string error;
        if (!ConfigureCurrentThread("loc_ndt_worker", kMatchNice, {10}, &error)) {
            std::cerr << "event=LOC_SCHEDULING_FAILED NDT 辅助线程配置失败 detail=" << error << '\n';
            return false;
        }
        configured = true;
        return true;
    } catch (const std::exception& ex) {
        std::cerr << "event=LOC_SCHEDULING_FAILED NDT 辅助线程绑核失败 detail=" << ex.what() << '\n';
        return false;
    }
}

void ConfigureMatchThread() {
    ApplyOnlineThreadRole(OnlineThreadRole::kBackground, "loc_match");
    if (dual_core_tracking) {
        std::string error;
        if (!ConfigureCurrentThread("loc_match", kMatchNice, {11}, &error))
            throw std::runtime_error("双核匹配线程调度失败: " + error);
        if (dual_core_ndt_threads == 2) {
            omp_set_dynamic(0);
            bool ok = true;
            #pragma omp parallel num_threads(2) reduction(&&:ok)
            { ok = ConfigureNdtTeamMember(); }
            if (!ok) throw std::runtime_error("双核 NDT 未成功创建并绑定两个线程");
        }
    }
}

bool InitializeOnlineThreadPolicy(std::string* error) {
    const char* value = std::getenv("LIGHTNING_LM_ORIN_DUAL_CORE");
    if (value && std::string_view(value) != "1" && std::string_view(value) != "0") {
        SetError(error, "LIGHTNING_LM_ORIN_DUAL_CORE 必须为 0 或 1");
        return false;
    }
    const bool dual = value && std::string_view(value) == "1";
    const std::array<const char*, 4> names{{
        "LIGHTNING_LM_BACKGROUND_CPUS", "LIGHTNING_LM_SENSOR_CPUS",
        "LIGHTNING_LM_OUTPUT_CPUS", "LIGHTNING_LM_EXECUTOR_CPUS"}};
    bool requested = dual;
    for (const auto* name : names) requested |= std::getenv(name) != nullptr;
    if (!requested) return true;
    cpu_set_t original;
    CPU_ZERO(&original);
    if (sched_getaffinity(0, sizeof(original), &original) != 0) {
        SetError(error, "cannot read startup affinity"); return false;
    }
    std::array<std::vector<int>, 4> candidate;
    for (size_t i = 0; i < names.size(); ++i) {
        const char* value = std::getenv(names[i]);
        if (!value || !ParseCpuList(value, candidate[i], error) || candidate[i].empty()) {
            SetError(error, std::string("all online CPU roles must be specified: ") + names[i]);
            return false;
        }
        for (int cpu : candidate[i]) {
            if (!CPU_ISSET(cpu, &original)) {
                SetError(error, "online CPU role exceeds startup affinity"); return false;
            }
            if (!dual && i && std::find(candidate[0].begin(), candidate[0].end(), cpu) != candidate[0].end()) {
                SetError(error, "background and critical CPU roles overlap"); return false;
            }
        }
    }
    if (dual) {
        if (!ValidateDualCoreRoles(candidate[0], candidate[1], candidate[2], candidate[3], error) ||
            !CheckEffectiveCpuset("10-11", error)) return false;
        const char* lio = std::getenv("LIGHTNING_LM_LIO_THREADS");
        const char* ndt = std::getenv("LIGHTNING_LM_NDT_THREADS");
        if (!lio || std::string_view(lio) != "1" || !ndt ||
            (std::string_view(ndt) != "1" && std::string_view(ndt) != "2")) {
            SetError(error, "双核模式要求 LIO 为 1 线程，NDT 为 1 或 2 线程");
            return false;
        }
        const char* match = std::getenv("LIGHTNING_LM_LIO_MATCH_THREADS");
        if (match && std::string_view(match) != "1" && std::string_view(match) != "2") {
            SetError(error, "双核模式要求 LIO 近邻搜索使用 1 或 2 线程");
            return false;
        }
        dual_core_lio_match_threads = match ? match[0] - '0' : 1;
        dual_core_ndt_threads = ndt[0] - '0';
    }
    if (!ConfigureCurrentThread("loc_init", 0, candidate[0], error)) return false;
    online_masks = std::move(candidate);
    dual_core_tracking = dual;
    online_policy_enabled = true;
    return true;
}

void ApplyOnlineThreadRole(OnlineThreadRole role, const std::string& name) {
    if (!online_policy_enabled) return;
    const auto& cpus = online_masks.at(static_cast<size_t>(role));
    cpu_set_t requested, actual;
    CPU_ZERO(&requested);
    for (int cpu : cpus) CPU_SET(cpu, &requested);
    if (sched_setaffinity(0, sizeof(requested), &requested) != 0 ||
        sched_getaffinity(0, sizeof(actual), &actual) != 0 ||
        !CPU_EQUAL(&requested, &actual)) {
        throw std::runtime_error("online affinity application/readback failed for " + name);
    }
    const int status = pthread_setname_np(pthread_self(), name.substr(0, 15).c_str());
    if (status) throw std::runtime_error("online thread naming failed for " + name);
    // One record per role assignment; usable before ROS/glog initialization.
    std::ostringstream record;
    record << "ONLINE_THREAD_AFFINITY tid=" << syscall(SYS_gettid)
           << " name=" << name << " cpus=" << FormatCpuList(cpus) << '\n';
    std::cerr << record.str();
}

void ApplyOnlineParallelWorkerPolicy() {
    if (!online_policy_enabled || omp_get_thread_num() == 0) return;
    thread_local bool configured = false;
    if (!configured) {
        ApplyOnlineThreadRole(OnlineThreadRole::kBackground, "loc_lio_worker");
        if (dual_core_tracking) {
            std::string error;
            if (!ConfigureCurrentThread("loc_lio_worker", kMatchNice, {11}, &error))
                throw std::runtime_error("LIO 近邻搜索辅助线程配置失败 " + error);
        }
        configured = true;
    }
}

void ConfigureSensorThread() {
    ApplyOnlineThreadRole(OnlineThreadRole::kSensor, "loc_sensor");
    if (!dual_core_tracking || dual_core_lio_match_threads == 1) return;
    // 辅助线程不可用时，维持原来的 CPU 10 串行搜索，不能在传感器线程内抛出启动异常。
    errno = 0;
    const int inherited_nice = getpriority(PRIO_PROCESS, 0);
    if (errno || inherited_nice >= kMatchNice || omp_get_thread_limit() < 2) {
        lio_search_serial = true;
        std::cerr << "event=LOC_LIO_SERIAL_FALLBACK 无法保证辅助线程优先级或线程数，使用单线程搜索\n";
        return;
    }
    omp_set_dynamic(0);
    bool ok = true;
    #pragma omp parallel num_threads(2) reduction(&&:ok)
    {
        try {
            ApplyOnlineParallelWorkerPolicy();
            ok = omp_get_num_threads() == 2;
        } catch (const std::exception& ex) {
            std::cerr << "event=LOC_SCHEDULING_FAILED LIO 辅助线程初始化失败 detail=" << ex.what() << '\n';
            ok = false;
        }
    }
    if (!ok) {
        lio_search_serial = true;
        std::cerr << "event=LOC_LIO_SERIAL_FALLBACK 辅助线程初始化失败，使用单线程搜索\n";
    }
}

}  // namespace lightning::threading
