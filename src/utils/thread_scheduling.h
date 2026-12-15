#pragma once

#include <string>
#include <string_view>
#include <vector>

namespace lightning::threading {

// Parse Linux taskset-style CPU lists such as "1-5,7-11". An empty value
// means unrestricted and produces an empty vector.
bool ParseCpuList(std::string_view text, std::vector<int>& cpus,
                  std::string* error = nullptr);

std::string FormatCpuList(const std::vector<int>& cpus);

// Configure only the calling Linux thread. A nice floor of zero leaves its
// scheduling priority unchanged. A non-empty CPU list must be a subset of the
// process mask inherited by the thread; requesting a CPU outside that mask is
// treated as an error instead of silently weakening the requested isolation.
bool ConfigureCurrentThread(const std::string& name, int nice_floor,
                            const std::vector<int>& cpus,
                            std::string* error = nullptr);

// The optional Orin profile confines the whole tracking process to CPUs 10-11.
bool DualCoreTracking();
int DualCoreNdtThreads();
// Only the read-only IVox correspondence search may borrow CPU 11.
// Other LIO stages and point cloud preprocessing keep their original budget.
int DualCoreLioMatchThreads();
void ConfigureSensorThread();
// Called once per team member, inside the NDT OpenMP parallel region.
bool ConfigureNdtTeamMember();
bool CheckEffectiveCpuset(const std::string& expected, std::string* error);
bool ValidateDualCoreRoles(const std::vector<int>& background, const std::vector<int>& sensor,
                           const std::vector<int>& output, const std::vector<int>& executor,
                           std::string* error);
void ConfigureMatchThread();

// Initialize once, before creating threads. Optional environment lists:
// LIGHTNING_LM_BACKGROUND_CPUS, LIGHTNING_LM_SENSOR_CPUS,
// LIGHTNING_LM_OUTPUT_CPUS, LIGHTNING_LM_EXECUTOR_CPUS.
// All lists must be within the startup mask; background must be disjoint
// from critical roles except for the explicit dual-core profile. Threads initially inherit the background mask.
bool InitializeOnlineThreadPolicy(std::string* error = nullptr);
enum class OnlineThreadRole { kBackground, kSensor, kOutput, kExecutor };
// Explicitly restore only a validated role mask from the startup policy.
// Throws on an application/readback error, never silently runs unpinned.
void ApplyOnlineThreadRole(OnlineThreadRole role, const std::string& name);
// Call inside LIO OpenMP loops; worker threads must not inherit the sensor core.
void ApplyOnlineParallelWorkerPolicy();

}  // namespace lightning::threading
