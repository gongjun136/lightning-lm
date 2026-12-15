#include "utils/match_failure_recorder.h"
#include "utils/tracking_overlap_policy.h"
#include "utils/thread_scheduling.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <vector>
#include <fcntl.h>
#include <pthread.h>
#include <sched.h>
#include <sys/file.h>
#include <sys/resource.h>
#include <unistd.h>
#include <openssl/evp.h>
#include <glog/logging.h>

namespace lightning::diagnostics {
namespace {
namespace fs = std::filesystem;
constexpr std::uint64_t MiB = 1024 * 1024;
constexpr unsigned MaxValidation = 50000, MaxSource = 1000000, EpisodeLimit = 3;
constexpr char Owner[] = "LIGHTNING_LM_MATCH_FAILURE_V1";
using Recorder = MatchFailureRecorder;
std::int64_t Now(bool wall = false) {
    return wall ? std::chrono::duration_cast<std::chrono::nanoseconds>(
                      std::chrono::system_clock::now().time_since_epoch()).count()
                : std::chrono::duration_cast<std::chrono::nanoseconds>(
                      std::chrono::steady_clock::now().time_since_epoch()).count();
}
bool Finite(const Recorder::Point& p) { return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z); }
std::array<double, 3> Transform(const Recorder::Point& p, const Recorder::Pose& m) {
    return {m[0]*p.x+m[1]*p.y+m[2]*p.z+m[3], m[4]*p.x+m[5]*p.y+m[6]*p.z+m[7],
            m[8]*p.x+m[9]*p.y+m[10]*p.z+m[11]};
}
std::string Json(const std::string& text) {
    std::ostringstream out; out << '"';
    for (unsigned char c : text) {
        if (c == '"' || c == '\\') out << '\\' << c;
        else if (c < 32) out << "\\u" << std::hex << std::setw(4) << std::setfill('0') << int(c) << std::dec;
        else out << c;
    }
    return out.str() + '"';
}
std::string Number(double n) {
    if (!std::isfinite(n)) return "null";
    std::ostringstream out; out << std::setprecision(17) << n; return out.str();
}
std::string Registration(const Recorder::Frame& f) {
    const bool available = f.ndt_metrics_available && f.refinement_backend == Recorder::Backend::kNdt;
    const auto flag = [available](bool value) { return available ? (value ? "true" : "false") : "null"; };
    std::ostringstream out;
    out << "{\"confidence\":" << Number(f.confidence) << ",\"min_confidence\":" << Number(f.min_confidence)
        << ",\"iterations\":" << f.iterations << ",\"raw_odom_valid\":" << (f.raw_odom_valid ? "true" : "false")
        << ",\"raw_odom_delta\":" << Number(f.raw_odom_delta)
        << ",\"ndt_metrics_available\":" << (available ? "true" : "false")
        << ",\"ndt_converged\":" << flag(f.ndt_converged)
        << ",\"ndt_numerical_failure\":" << flag(f.ndt_numerical_failure)
        << ",\"ndt_transform_finite\":" << flag(f.ndt_transform_finite)
        << ",\"ndt_confidence_finite\":" << flag(f.ndt_confidence_finite)
        << ",\"ndt_max_iterations\":" << (available ? std::to_string(f.ndt_max_iterations) : "null")
        << ",\"ndt_epsilon\":" << (available ? Number(f.ndt_epsilon) : "null")
        << ",\"ndt_budget_exhausted\":" << flag(!f.ndt_numerical_failure && !f.ndt_converged && f.ndt_max_iterations > 0 && f.iterations >= f.ndt_max_iterations)
        << '}';
    return out.str();
}
template <std::size_t N> std::string Array(const std::array<double, N>& values) {
    std::string out = "[";
    for (std::size_t i = 0; i < N; ++i) { if (i) out += ','; out += Number(values[i]); }
    return out + ']';
}
const char* ReasonName(Recorder::Reason reason) {
    switch (reason) {
        case Recorder::Reason::kOverlap: return "map_overlap";
        case Recorder::Reason::kBounds: return "map_bounds";
        case Recorder::Reason::kGravity: return "map_gravity";
        case Recorder::Reason::kOdometry: return "raw_odometry_disagreement";
        case Recorder::Reason::kSearch: return "global_search_rejected";
        case Recorder::Reason::kUnavailable: return "initialization_unavailable";
        case Recorder::Reason::kConfirmation: return "awaiting_confirmation";
        default: return "registration_rejected";
    }
}
const char* PhaseName(Recorder::Phase phase) {
    return phase == Recorder::Phase::kStartup ? "startup" :
           phase == Recorder::Phase::kGlobalRelocalization ? "global_relocalization" : "tracking";
}
const char* StageName(Recorder::Stage stage) {
    switch (stage) {
        case Recorder::Stage::kSeedRegistration: return "seed_registration";
        case Recorder::Stage::kSearch: return "search";
        case Recorder::Stage::kMapPrecheck: return "map_precheck";
        case Recorder::Stage::kRefinement: return "refinement";
        case Recorder::Stage::kMapValidation: return "map_validation";
        case Recorder::Stage::kConfirmation: return "confirmation";
        case Recorder::Stage::kUnavailable: return "unavailable";
        default: return "tracking_acceptance";
    }
}
const char* BackendName(Recorder::Backend backend) {
    return backend == Recorder::Backend::kPlaneIcp ? "plane_icp" : backend == Recorder::Backend::kNone ? "none" : "ndt";
}
std::string Detail(const Recorder::Frame& frame) {
    const auto end = std::find(frame.rejection_reason.begin(), frame.rejection_reason.end(), '\0');
    return end == frame.rejection_reason.begin() ? ReasonName(frame.reason) : std::string(frame.rejection_reason.begin(),end);
}
void Sync(const fs::path& path, bool directory = false) {
    int fd = open(path.c_str(), O_RDONLY | O_CLOEXEC | (directory ? O_DIRECTORY : 0));
    if (fd < 0 || fsync(fd) != 0) { if (fd >= 0) close(fd); throw std::runtime_error("fsync failed: " + path.string()); }
    close(fd);
}
void WriteText(const fs::path& path, const std::string& data) {
    { std::ofstream out(path); out << data; out.flush(); if (!out) throw std::runtime_error("write failed: " + path.string()); }
    Sync(path);
}
std::uint64_t DirectoryBytes(const fs::path& path) {
    std::uint64_t bytes = 0;
    for (const auto& item : fs::recursive_directory_iterator(path))
        if (!item.is_symlink() && item.is_regular_file()) bytes += item.file_size();
    return bytes;
}
std::string ReadFirstLine(const fs::path& path) { std::ifstream f(path); std::string s; std::getline(f, s); return s; }
class Digest {
 public:
    Digest() : ctx(EVP_MD_CTX_new(), EVP_MD_CTX_free) {
        if (!ctx || EVP_DigestInit_ex(ctx.get(), EVP_sha256(), nullptr) != 1) throw std::runtime_error("SHA256 init failed");
    }
    void Add(const void* data, std::size_t size) {
        if (EVP_DigestUpdate(ctx.get(), data, size) != 1) throw std::runtime_error("SHA256 update failed");
    }
    std::string Finish() {
        unsigned char bytes[EVP_MAX_MD_SIZE]; unsigned length = 0;
        if (EVP_DigestFinal_ex(ctx.get(), bytes, &length) != 1) throw std::runtime_error("SHA256 final failed");
        std::ostringstream out; for (unsigned i = 0; i < length; ++i) out << std::hex << std::setw(2) << std::setfill('0') << unsigned(bytes[i]);
        return out.str();
    }
 private:
    std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> ctx;
};
void Put32(char* out, std::uint32_t value) { for (int k = 0; k < 4; ++k) out[k] = static_cast<char>((value >> (8*k)) & 255); }
void PutFloat(char* out, float value) { std::uint32_t bits; std::memcpy(&bits, &value, 4); Put32(out, bits); }
void EncodePoint(char* out, const Recorder::Point& p) { PutFloat(out, p.x); PutFloat(out+4, p.y); PutFloat(out+8, p.z); }
std::string ConfigureWriter() {
    sched_param param{};
    if (pthread_setschedparam(pthread_self(), SCHED_OTHER, &param) != 0) throw std::runtime_error("cannot set writer SCHED_OTHER");
    const int nice_value = std::max(10, getpriority(PRIO_PROCESS, 0));
    if (setpriority(PRIO_PROCESS, 0, nice_value) != 0) throw std::runtime_error("cannot lower writer priority");
    cpu_set_t allowed; CPU_ZERO(&allowed);
    if (sched_getaffinity(0, sizeof(allowed), &allowed) != 0) throw std::runtime_error("cannot read writer affinity");
    if (threading::DualCoreTracking()) {
        // 同一进程的归档仍受原有速率、空间和队列限制。
        std::string error;
        if (!threading::ConfigureCurrentThread("loc_snapshot", nice_value, {11}, &error))
            throw std::runtime_error("双核快照写线程调度失败: " + error);
        return "{\"policy\":\"SCHED_OTHER\",\"nice\":" + std::to_string(nice_value) + ",\"cpus\":[11]}";
    }
    CPU_CLR(10, &allowed); CPU_CLR(11, &allowed);
    std::ifstream isolated("/sys/devices/system/cpu/isolated"); std::string list; std::getline(isolated, list);
    std::istringstream ranges(list); std::string range;
    while (std::getline(ranges, range, ',')) {
        if (range.empty()) continue;
        const auto dash = range.find('-'); int a = std::stoi(range), b = dash == std::string::npos ? a : std::stoi(range.substr(dash+1));
        for (int cpu = std::max(0, a); cpu <= b && cpu < CPU_SETSIZE; ++cpu) CPU_CLR(cpu, &allowed);
    }
    if (!CPU_COUNT(&allowed) || sched_setaffinity(0, sizeof(allowed), &allowed) != 0)
        throw std::runtime_error("no permitted non-isolated CPU for writer; affinity was not widened");
    std::ostringstream out; out << "{\"policy\":\"SCHED_OTHER\",\"nice\":" << nice_value << ",\"cpus\":[";
    bool first = true; for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu) if (CPU_ISSET(cpu, &allowed)) { if (!first) out << ','; first = false; out << cpu; }
    return out.str() + "]}";
}
}  // namespace

MatchFailureRecorder::Options MatchFailureRecorder::Options::FromYaml(const YAML::Node& node) {
    Options options; if (!node) return options;
#define READ(name) if (node[#name]) options.name = node[#name].as<decltype(options.name)>()
    READ(enabled); READ(cooldown_seconds); READ(recovery_seconds); READ(protect_days); READ(write_mb_per_second);
    READ(disk_mb); READ(min_free_mb); READ(event_mb); READ(max_scan_points);
#undef READ
    options.Validate(); return options;
}
void MatchFailureRecorder::Options::Validate() const {
    if (!std::isfinite(cooldown_seconds) || cooldown_seconds < 1 || cooldown_seconds > 3600 ||
        !std::isfinite(recovery_seconds) || recovery_seconds < 1 || recovery_seconds > 60 ||
        !std::isfinite(write_mb_per_second) || write_mb_per_second < 1 || write_mb_per_second > 1000 ||
        protect_days < 7 || protect_days > 3650 ||
        (disk_mb != 0 && (disk_mb < event_mb || disk_mb > 1048576)) ||
        min_free_mb > 1048576 || event_mb < 1 || event_mb > 64 ||
        max_scan_points < 1 || max_scan_points > 50000)
        throw std::invalid_argument("match_failure_capture: invalid resource limits or protection shorter than 7 days");
}

class MatchFailureRecorder::Impl {
 public:
    struct SavedPoint { Point point; std::uint32_t index = 0, validation = 0; };
    struct Slot {
        enum State { kEmpty, kReady, kWriting } state = kEmpty;
        Frame frame; std::vector<SavedPoint> points;
        std::uint64_t source_points = 0, sequence = 0, validation_points = 0;
        std::uint64_t episode_id = 0;
        unsigned episode_index = 0, selection = 0;
        std::int64_t wall = 0; bool downsampled = false;
    };
    Options options; Context context; CloudView map;
    std::array<Slot, 2> slots;
    std::mutex mutex; std::condition_variable wake; std::thread writer;
    std::atomic<bool> running{false}, stopping{false};
    static constexpr std::int64_t RecoveryMaxGapNs = 500000000;
    std::atomic<std::int64_t> last_capture{0}, good_since{0}, last_good_observation{0};
    std::atomic<bool> recovered{false};
    std::uint64_t episode_id = 1, episode_captures = 0, episode_limited = 0;
    Frame last_admitted_frame{}, latest_observation{};
    bool have_observation = false;
    std::int64_t latest_observation_wall = 0;
    double best_overlap = -1, best_retrieval = -std::numeric_limits<double>::infinity();
    std::atomic<std::uint64_t> received{0}, admitted{0}, saved{0}, suppressed{0}, busy{0}, queue_full{0}, oversize{0}, disk_rejected{0}, map_rejected{0}, errors{0};
    const std::int64_t session = Now(true);
    int lock_fd = -1; std::string scheduling = "null", map_identity, last_error;
    explicit Impl(Options o, Context c, CloudView m) : options(o), context(std::move(c)), map(m) {
        options.Validate();
        if (context.config_snapshot.size() > MiB) throw std::invalid_argument("match failure configuration snapshot exceeds 1 MiB");
        for (auto& slot : slots) slot.points.reserve(options.max_scan_points + MaxValidation);
    }
    const char* Prefix() const { return context.overlap_observation ? "overlap_observation_" : "match_failure_"; }
    std::string OwnerName() const { return context.overlap_observation ? std::string(Owner)+"-overlap-observation" : Owner; }
    std::string Event(const char* suffix) const {
        return std::string(context.overlap_observation ? "OVERLAP_OBSERVATION event=OVERLAP_OBSERVATION_" :
                           "MATCH_FAILURE_CAPTURE event=MATCH_CAPTURE_") + suffix;
    }
    std::string ObservationFields(const Frame& frame) const {
        if (!context.overlap_observation) return "";
        std::ostringstream out;
        out << ",\"observation_reason\":\"low_map_overlap\",\"observation\":{\"streak_frames\":"
            << frame.observation_streak_frames << ",\"streak_seconds\":" << Number(frame.observation_streak_seconds)
            << ",\"total_low_frames\":" << frame.observation_total_low_frames
            << ",\"capture_suppressed\":" << frame.observation_capture_suppressed << "}";
        return out.str();
    }
    ~Impl() { Stop(); if (lock_fd >= 0) close(lock_fd); }
    Stats GetStats() const { return {received.load(), admitted.load(), saved.load(), suppressed.load(), busy.load(), queue_full.load(), oversize.load(), disk_rejected.load(), map_rejected.load(), errors.load()}; }
    bool Start() {
        if (!options.enabled || running || stopping || writer.joinable()) return false;
        if (!map.data || !map.point || !map.size || context.directory.empty()) return false;
        try {
            fs::path directory(context.directory);
            if (!directory.is_absolute()) throw std::runtime_error("match failure directory must be absolute");
            fs::create_directories(directory); context.directory = fs::canonical(directory).string();
            lock_fd = open((fs::path(context.directory)/".capture.lock").c_str(), O_CREAT|O_RDWR|O_CLOEXEC, 0600);
            if (lock_fd < 0 || flock(lock_fd, LOCK_EX|LOCK_NB) != 0) throw std::runtime_error("match failure directory is already in use");
            running = true; writer = std::thread([this] { Loop(); }); return true;
        } catch (const std::exception& e) {
            running = false;
            if (lock_fd >= 0) { close(lock_fd); lock_fd = -1; }
            ++errors; LOG(ERROR) << Event("START_FAILED") << " 匹配失败采集启动失败 detail=" << e.what(); return false;
        }
    }
    void Observe(bool accepted) {
        if (!running || context.overlap_observation) return;
        if (!accepted) { good_since = 0; last_good_observation = 0; return; }
        const auto now = Now();
        const auto previous = last_good_observation.exchange(now);
        if (!previous || now - previous > RecoveryMaxGapNs) good_since = now;
        else { std::int64_t zero = 0; good_since.compare_exchange_strong(zero, now); }
        if (now - good_since.load() >= options.recovery_seconds * 1e9) recovered = true;
    }
    bool Capture(const CloudView& input, const Frame& frame) {
        if (!running || stopping) return false;
        ++received; const auto now = Now();
        if (context.overlap_observation ? (!frame.accepted || frame.phase != Phase::kTracking ||
                frame.overlap_check_enabled || !frame.evaluated || !frame.validation_points ||
                !ValidOverlap(frame.overlap, frame.min_overlap) || frame.overlap >= frame.min_overlap) : frame.accepted) {
            ++oversize; return false;
        }
        if (!input.data || !input.point || !input.size || input.size > MaxSource ||
            frame.validation_points > MaxValidation || !frame.validation_stride ||
            (frame.evaluated && frame.validation_points > 0 && !frame.pose_available[2])) { ++oversize; return false; }
        std::unique_lock<std::mutex> lock(mutex, std::try_to_lock);
        if (!lock.owns_lock()) { ++busy; return false; }
        if (!context.overlap_observation && recovered.exchange(false)) {
            ++episode_id; episode_captures = 0; last_capture = 0;
            best_overlap = -1; best_retrieval = -std::numeric_limits<double>::infinity();
        }
        latest_observation = frame; latest_observation_wall = Now(true); have_observation = true;
        if (context.overlap_observation) {
            const auto previous = last_capture.load();
            if (previous && (now < previous || now - previous < options.cooldown_seconds * 1e9)) {
                ++suppressed; return false;
            }
            // 冷却在尝试入队时推进；队列或写盘失败不导致连续热重试。
            last_capture = now;
        } else if (episode_captures >= EpisodeLimit) { ++episode_limited; ++suppressed; return false; }
        const bool changed = frame.phase != last_admitted_frame.phase || frame.stage != last_admitted_frame.stage ||
            frame.reason != last_admitted_frame.reason ||
            std::strncmp(frame.rejection_reason.data(),last_admitted_frame.rejection_reason.data(),frame.rejection_reason.size()) != 0;
        const bool improved = (frame.candidate_available && !last_admitted_frame.candidate_available) ||
            (frame.evaluated && frame.validation_points > 0 && frame.overlap >= best_overlap + .05) ||
            (std::isfinite(frame.retrieval_score) && frame.retrieval_score >= best_retrieval + .10);
        if (!context.overlap_observation && episode_captures && !changed && !improved) { ++suppressed; return false; }
        Slot* slot = nullptr; for (auto& item : slots) if (item.state == Slot::kEmpty) { slot = &item; break; }
        if (!slot) { ++queue_full; return false; }
        slot->points.clear(); slot->validation_points = 0;
        const auto display_stride = std::max<std::size_t>(1, (input.size + options.max_scan_points - 1) / options.max_scan_points);
        std::size_t finite_index = 0;
        for (std::size_t i = 0; i < input.size; ++i) {
            const Point point = input.point(input.data, i); if (!Finite(point)) continue;
            const bool validation = frame.evaluated && frame.validation_points > 0 && finite_index % frame.validation_stride == 0;
            const bool display = finite_index % display_stride == 0; ++finite_index;
            if (!display && !validation) continue;
            if (slot->points.size() >= options.max_scan_points + MaxValidation) { ++oversize; slot->points.clear(); return false; }
            if (validation) ++slot->validation_points;
            slot->points.push_back({point, static_cast<std::uint32_t>(i), validation ? 1u : 0u});
        }
        if (slot->validation_points != (frame.evaluated ? frame.validation_points : 0) || slot->points.empty()) {
            ++oversize; slot->points.clear(); return false;
        }
        slot->frame = frame; slot->source_points = input.size; slot->downsampled = display_stride > 1;
        if (context.overlap_observation) {
            slot->episode_id = 0; slot->episode_index = 0; slot->selection = 3;
        } else {
            slot->episode_id = episode_id; slot->episode_index = static_cast<unsigned>(++episode_captures);
            slot->selection = slot->episode_index == 1 ? 0 : changed ? 1 : 2;
        }
        last_admitted_frame = frame;
        if (frame.evaluated && frame.validation_points > 0) best_overlap = std::max(best_overlap,frame.overlap);
        if (std::isfinite(frame.retrieval_score)) best_retrieval = std::max(best_retrieval,frame.retrieval_score);
        slot->wall = Now(true); slot->sequence = ++admitted; slot->state = Slot::kReady;
        last_capture = now; wake.notify_one(); return true;
    }
    void Status() {
        const Stats s = GetStats();
        Frame latest; bool has_latest; std::int64_t latest_wall;
        std::uint64_t episode, captures, limited;
        { std::lock_guard<std::mutex> lock(mutex); latest=latest_observation; has_latest=have_observation;
          latest_wall=latest_observation_wall; episode=episode_id; captures=episode_captures; limited=episode_limited; }
        std::ostringstream out; out << "{\"schema\":1,\"kind\":" << Json(context.overlap_observation ? "tracking_overlap_observation_collector" : "lightning_match_failure_collector") << ",\"pid\":" << getpid()
            << ",\"session_start_wall_ns\":" << session << ",\"run_dir\":" << Json(context.run_dir)
            << ",\"running\":" << (running && !stopping ? "true" : "false")
            << ",\"received\":" << s.received << ",\"admitted\":" << s.admitted << ",\"saved\":" << s.saved
            << ",\"suppressed\":" << s.suppressed << ",\"dropped_busy\":" << s.dropped_busy
            << ",\"dropped_queue\":" << s.dropped_queue << ",\"dropped_oversize\":" << s.dropped_oversize
            << ",\"rejected_disk\":" << s.rejected_disk << ",\"rejected_map\":" << s.rejected_map
            << ",\"writer_errors\":" << s.writer_errors << ",\"last_error\":" << Json(last_error)
            << ",\"protection_days\":" << options.protect_days << ",\"disk_mb\":" << options.disk_mb
             ;
        if (context.overlap_observation) out << ",\"episode\":null";
        else out << ",\"episode\":{\"id\":" << episode << ",\"admitted\":" << captures << ",\"limit\":" << EpisodeLimit
            << ",\"suppressed_at_limit\":" << limited << ",\"recovery_seconds\":" << Number(options.recovery_seconds)
            << ",\"recovery_max_gap_sec\":" << Number(RecoveryMaxGapNs * 1e-9) << "}";
        out << ",\"latest_observation\":";
        if (!has_latest) out << "null";
        else out << "{\"wall_ns\":" << latest_wall << ",\"sensor_stamp_ns\":" << latest.sensor_stamp_ns
            << ",\"phase\":" << Json(PhaseName(latest.phase)) << ",\"stage\":" << Json(StageName(latest.stage))
            << ",\"accepted\":" << (latest.accepted ? "true" : "false") << ObservationFields(latest)
            << ",\"rejection_reason\":" << (context.overlap_observation ? "null" : Json(Detail(latest))) << ",\"candidate_available\":" << (latest.candidate_available ? "true" : "false")
            << ",\"candidate_id\":" << latest.candidate_id << ",\"retrieval_score\":" << Number(latest.retrieval_score)
            << ",\"map_evaluated\":" << (latest.evaluated ? "true" : "false") << ",\"map_overlap\":" << Number(latest.overlap)
            << ",\"map_overlap_check_enabled\":" << (latest.overlap_check_enabled ? "true" : "false")
            << ",\"registration\":" << Registration(latest) << "}";
        out
            << ",\"writer_scheduling\":" << scheduling << "}\n";
        const fs::path path = fs::path(context.directory)/"collector_status.json";
        const auto data = out.str();
        // 原子替换期间旧文件和临时文件同时占用空间；disk_mb=0 时不设目录配额，仅守磁盘余量底线。
        if ((options.disk_mb > 0 && DirectoryBytes(context.directory) + data.size() > options.disk_mb * MiB) ||
            fs::space(context.directory).available < options.min_free_mb * MiB + data.size()) return;
        WriteText(path.string()+".tmp", data); fs::rename(path.string()+".tmp", path);
    }
    bool Reserve(std::uint64_t needed) {
        struct Event { fs::path path; std::uint64_t bytes; std::int64_t wall; };
        std::vector<Event> events;
        const fs::path root(context.directory);
        if (options.disk_mb == 0 && fs::space(root).available >= options.min_free_mb * MiB + needed) {
            return true;
        }
        // Crashed .partial packages, foreign files and rendering caches consume
        // the same quota. Only explicitly owned, expired events may be removed.
        std::uint64_t used = options.disk_mb > 0 ? DirectoryBytes(root) : 0;
        for (const auto& item : fs::directory_iterator(root)) {
            if (item.is_symlink() || !item.is_directory() || item.path().filename().string().rfind(Prefix(), 0) != 0 ||
                fs::is_symlink(item.path()/"OWNER") ||
                ReadFirstLine(item.path()/"OWNER") != OwnerName()) continue;
            const auto bytes = DirectoryBytes(item.path());
            std::int64_t wall = 0;
            try { wall = std::stoll(ReadFirstLine(item.path()/"captured_wall_ns")); } catch (...) {}
            events.push_back({item.path(), bytes, wall});
        }
        std::sort(events.begin(), events.end(), [](const Event& a, const Event& b) { return a.wall < b.wall; });
        const auto cutoff = Now(true) - static_cast<std::int64_t>(options.protect_days)*86400*1000000000LL;
        for (const auto& event : events) {
            const bool quota_ok = options.disk_mb == 0 || used + needed <= options.disk_mb * MiB;
            if (quota_ok && fs::space(root).available >= options.min_free_mb * MiB + needed) break;
            // Missing/invalid timestamps and all protected events are retained.
            if (event.wall <= 0 || event.wall > cutoff || fs::exists(event.path / ".keep")) continue;
            if (fs::weakly_canonical(event.path).parent_path() != root) throw std::runtime_error("unsafe match evidence retention path");
            fs::remove_all(event.path); if (used >= event.bytes) used -= event.bytes;
        }
        const bool quota_ok = options.disk_mb == 0 || used + needed <= options.disk_mb * MiB;
        return quota_ok && fs::space(root).available >= options.min_free_mb * MiB + needed;
    }
    void Save(const Slot& slot) {
        const Frame& f = slot.frame;
        std::array<double,3> low, high; low.fill(std::numeric_limits<double>::infinity()); high.fill(-std::numeric_limits<double>::infinity());
        const std::array<const Pose*,3> poses{{&f.guess,&f.ndt,&f.check}};
        const bool any_pose = f.pose_available[0] || f.pose_available[1] || f.pose_available[2];
        for (const auto& p : slot.points) for (unsigned pose_index=0;pose_index<3;++pose_index) {
            if (!f.pose_available[pose_index]) continue;
            const auto transformed = Transform(p.point, *poses[pose_index]);
            for (unsigned axis = 0; axis < 3; ++axis) {
                if (!std::isfinite(transformed[axis])) throw std::runtime_error("nonfinite captured pose");
                low[axis] = std::min(low[axis], transformed[axis]); high[axis] = std::max(high[axis], transformed[axis]);
            }
        }
        // Include float conversion error in PCL's transformed XYZ as well as the
        // accepted radius. This crop preserves every possible nearest hit.
        for (unsigned k = 0; any_pose && k < 3; ++k) {
            const double margin = f.nearest_neighbor_distance_m + 1e-4 + 2*std::numeric_limits<float>::epsilon()*std::max(std::abs(low[k]), std::abs(high[k]));
            low[k] -= margin; high[k] += margin;
        }
        auto inside = [&](const Point& p) { return any_pose && Finite(p) && p.x >= low[0] && p.x <= high[0] && p.y >= low[1] && p.y <= high[1] && p.z >= low[2] && p.z <= high[2]; };
        std::uint64_t map_points = 0;
        for (std::size_t i = 0; any_pose && i < map.size; ++i) if (inside(map.point(map.data, i))) ++map_points;
        const std::uint64_t needed = slot.points.size()*24 + map_points*12 + context.config_snapshot.size() + 65536;
        if (needed > options.event_mb*MiB) { ++map_rejected; last_error = "local map exceeds complete event budget; evidence was not truncated"; LOG(WARNING) << Event("MAP_BUDGET") << " 地图超过完整事件预算，未采集且未截断证据 detail=" << last_error; return; }
        if (!Reserve(needed)) { ++disk_rejected; last_error = "protected evidence/disk budget or minimum free space prevents new capture"; LOG(WARNING) << Event("DISK_BUDGET") << " 证据保护或磁盘预算限制，无法新增采集 detail=" << last_error; return; }
        const fs::path root(context.directory);
        const std::string name = std::string(Prefix()) + std::to_string(slot.wall) + "_" + std::to_string(getpid()) + "_" + std::to_string(slot.sequence);
        const fs::path temporary = root/("."+name+".partial"), final = root/name;
        if (!fs::create_directory(temporary)) throw std::runtime_error("duplicate evidence staging path");
        try {
            WriteText(temporary/"OWNER", OwnerName()+"\n");
            WriteText(temporary/"captured_wall_ns", std::to_string(slot.wall)+"\n");
            if (!context.config_snapshot.empty()) WriteText(temporary/"config.yaml",context.config_snapshot);
            Digest scan_hash, map_hash;
            const auto write_started = std::chrono::steady_clock::now();
            std::uint64_t written_bytes = 0, next_rate_check = 65536;
            auto throttle = [&](std::uint64_t bytes) {
                written_bytes += bytes;
                if (written_bytes < next_rate_check) return;
                next_rate_check = written_bytes + 65536;
                const auto target = write_started + std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                    std::chrono::duration<double>(written_bytes/(options.write_mb_per_second*MiB)));
                std::this_thread::sleep_until(target);
            };
            { std::ofstream scan(temporary/"scan.bin", std::ios::binary);
              for (const auto& p : slot.points) { char bytes[24]; EncodePoint(bytes, p.point); Put32(bytes+12, p.point.lidar_id); Put32(bytes+16, p.index); Put32(bytes+20, p.validation); scan.write(bytes, sizeof(bytes)); scan_hash.Add(bytes,sizeof(bytes)); throttle(sizeof(bytes)); }
              scan.flush(); if (!scan) throw std::runtime_error("scan write failed"); }
            { std::ofstream target(temporary/"map_local.bin", std::ios::binary);
              for (std::size_t i = 0; any_pose && i < map.size; ++i) { const auto p = map.point(map.data, i); if (!inside(p)) continue; char bytes[12]; EncodePoint(bytes,p); target.write(bytes,sizeof(bytes)); map_hash.Add(bytes,sizeof(bytes)); throttle(sizeof(bytes)); }
              target.flush(); if (!target) throw std::runtime_error("map write failed"); }
            Sync(temporary/"scan.bin"); Sync(temporary/"map_local.bin");
            std::ostringstream s;
            s << "{\"schema\":2,\"kind\":" << Json(context.overlap_observation ? "tracking_overlap_observation" : "lightning_match_failure") << ",\"status\":\"complete\",\"wall_ns\":" << slot.wall
              << ",\"sensor_stamp_ns\":" << f.sensor_stamp_ns << ",\"pid\":" << getpid() << ",\"sequence\":" << slot.sequence
              << ",\"session_start_wall_ns\":" << session << ",\"config_path\":" << Json(context.config_path) << ",\"run_dir\":" << Json(context.run_dir)
              << ",\"synthetic_fixture\":" << (context.synthetic_fixture ? "true" : "false")
              << ",\"phase\":" << Json(PhaseName(f.phase)) << ",\"stage\":" << Json(StageName(f.stage))
              << ",\"accepted\":" << (f.accepted ? "true" : "false") << ObservationFields(f)
              << ",\"rejection_reason\":" << (context.overlap_observation ? "null" : Json(Detail(f))) << ",\"candidate_available\":" << (f.candidate_available ? "true" : "false")
              << ",\"candidate_id\":" << f.candidate_id << ",\"retrieval_score\":" << Number(f.retrieval_score)
              << ",\"refinement_backend\":" << Json(BackendName(f.refinement_backend))
              << ",\"query\":{\"points\":" << f.query_points << ",\"descriptors\":" << f.query_descriptors << ",\"search_ms\":" << Number(f.search_ms) << "}"
               ;
            if (context.overlap_observation) s << ",\"episode\":null";
            else s << ",\"episode\":{\"id\":" << slot.episode_id << ",\"index\":" << slot.episode_index << ",\"limit\":" << EpisodeLimit
              << ",\"selection\":" << Json(slot.selection == 0 ? "first_failure" : slot.selection == 1 ? "reason_changed" : "candidate_improved")
              << ",\"recovery_seconds\":" << Number(options.recovery_seconds)
              << ",\"recovery_max_gap_sec\":" << Number(RecoveryMaxGapNs * 1e-9) << "}";
            s << ",\"reason\":" << Json(context.overlap_observation ? "low_map_overlap" : ReasonName(f.reason)) << ",\"build\":{\"commit\":" << Json(context.build_commit) << ",\"dirty\":" << Json(context.build_dirty) << ",\"built_utc\":" << Json(context.build_utc) << "}"
              << ",\"poses\":{\"guess\":" << (f.pose_available[0] ? Array(f.guess) : "null") << ",\"ndt\":" << (f.pose_available[1] ? Array(f.ndt) : "null") << ",\"check\":" << (f.pose_available[2] ? Array(f.check) : "null") << "}"
              << ",\"pose_available\":{\"guess\":" << (f.pose_available[0] ? "true" : "false") << ",\"ndt\":" << (f.pose_available[1] ? "true" : "false") << ",\"check\":" << (f.pose_available[2] ? "true" : "false") << "}"
              << ",\"pose_frame\":\"internal_map_from_primary_lidar_at_scan_end\",\"map\":{\"path\":" << Json(context.map_path)
              << ",\"source_points\":" << map.size << ",\"bounds_min\":" << Array(context.map_min) << ",\"bounds_max\":" << Array(context.map_max)
              << ",\"local_bounds_min\":" << (any_pose ? Array(low) : "null") << ",\"local_bounds_max\":" << (any_pose ? Array(high) : "null") << ",\"local_points\":" << map_points
              << ",\"coverage\":" << Json(any_pose ? "all_possible_neighbors_for_saved_scan_and_available_poses" : "unavailable_no_candidate") << ",\"identity_sha256\":" << Json(map_identity)
              << ",\"identity_encoding\":\"loaded_map_ordered_xyz_f32_le\",\"record_bytes\":12}"
              << ",\"scan\":{\"frame\":\"primary_lidar_at_scan_end\",\"source_points\":" << slot.source_points << ",\"saved_points\":" << slot.points.size() << ",\"validation_points\":" << slot.validation_points
              << ",\"display_downsampled\":" << (slot.downsampled ? "true" : "false") << ",\"record_bytes\":24,\"encoding\":\"little_endian_xyz_f32_lidar_u32_source_index_u32_validation_u32\"}"
              << ",\"criterion\":{\"evaluated\":" << (f.evaluated ? "true" : "false")
              << ",\"overlap_check_enabled\":" << (f.overlap_check_enabled ? "true" : "false")
              << ",\"sample_replay_available\":" << (f.evaluated && f.validation_points > 0 ? "true" : "false")
              << ",\"sampling_stride\":" << f.validation_stride << ",\"points\":" << f.validation_points
              << ",\"overlap\":" << Number(f.overlap) << ",\"inside_xy\":" << Number(f.inside_xy) << ",\"inside_xyz\":" << Number(f.inside_xyz) << ",\"gravity_cos\":" << Number(f.gravity_cos)
              << ",\"min_overlap\":" << Number(f.min_overlap) << ",\"min_inside_xy\":" << Number(f.min_inside_xy) << ",\"min_gravity_cos\":" << Number(f.min_gravity_cos)
              << ",\"nearest_neighbor_distance_m\":" << Number(f.nearest_neighbor_distance_m) << ",\"bounds_margin_m\":" << Number(f.bounds_margin_m) << "}"
              << ",\"registration\":" << Registration(f) << ",\"plane_icp\":";
            if (!f.plane_icp.available) s << "null";
            else s << "{\"matches\":" << f.plane_icp.matches << ",\"inlier_ratio\":" << Number(f.plane_icp.inlier_ratio)
                << ",\"rmse\":" << Number(f.plane_icp.rmse) << ",\"condition_number\":" << Number(f.plane_icp.condition_number)
                << ",\"translation_correction_m\":" << Number(f.plane_icp.translation_correction_m)
                << ",\"rotation_correction_deg\":" << Number(f.plane_icp.rotation_correction_deg)
                << ",\"converged\":" << (f.plane_icp.converged ? "true" : "false") << "}";
            s
              << ",\"files\":{\"scan\":\"scan.bin\",\"map\":\"map_local.bin\",\"config\":" << (context.config_snapshot.empty() ? "null" : "\"config.yaml\"") << "},\"files_sha256\":{\"scan\":" << Json(scan_hash.Finish()) << ",\"map\":" << Json(map_hash.Finish()) << "}"
              << ",\"protection_days\":" << options.protect_days << ",\"writer_scheduling\":" << scheduling << "}\n";
            const auto summary = s.str();
            if (DirectoryBytes(temporary) + summary.size() > needed ||
                (options.disk_mb > 0 && DirectoryBytes(root) + summary.size() > options.disk_mb * MiB) ||
                fs::space(root).available < options.min_free_mb * MiB + summary.size()) {
                ++disk_rejected;
                last_error = "证据包超出预留空间或磁盘余量不足";
                LOG(WARNING) << Event("DISK_BUDGET") << " " << last_error;
                fs::remove_all(temporary);
                return;
            }
            WriteText(temporary/"summary.json", summary); Sync(temporary,true);
            fs::rename(temporary, final); Sync(root,true); ++saved; last_error.clear();
            LOG(INFO) << Event("SAVED") << " saved=" << final
                      << " sensor_stamp_ns=" << f.sensor_stamp_ns
                      << (context.overlap_observation ? " observation_reason=low_map_overlap accepted=1" : std::string(" rejection_reason=")+Detail(f))
                      << " phase=" << PhaseName(f.phase) << " stage=" << StageName(f.stage)
                      << " overlap=" << f.overlap << " validation_points=" << slot.validation_points;
        } catch (...) {
            // An incomplete package is never presented as complete evidence.
            std::error_code ec; fs::remove_all(temporary,ec); throw;
        }
    }
    void Loop() {
        try {
            scheduling = ConfigureWriter();
            Digest identity;
            for (std::size_t i = 0; i < map.size; ++i) { char bytes[12]; EncodePoint(bytes,map.point(map.data,i)); identity.Add(bytes,sizeof(bytes)); }
            map_identity = identity.Finish(); Status();
            while (true) {
                Slot* slot = nullptr;
                {
                    std::unique_lock<std::mutex> lock(mutex);
                    wake.wait_for(lock,std::chrono::seconds(1),[&] { return stopping || slots[0].state == Slot::kReady || slots[1].state == Slot::kReady; });
                    for (auto& item : slots) if (item.state == Slot::kReady && (!slot || item.sequence < slot->sequence)) slot = &item;
                    if (slot) slot->state = Slot::kWriting;
                    else if (stopping) break;
                }
                if (slot) {
                    try { Save(*slot); } catch (const std::exception& e) { ++errors; last_error = e.what(); LOG(ERROR) << Event("WRITE_FAILED") << " 匹配失败证据写入失败 detail=" << e.what(); }
                    std::lock_guard<std::mutex> lock(mutex); slot->points.clear(); slot->state = Slot::kEmpty;
                }
                Status();
            }
        } catch (const std::exception& e) { ++errors; last_error = e.what(); LOG(ERROR) << Event("WRITER_STOPPED") << " 匹配失败证据写入线程已停止 detail=" << e.what(); }
        running = false;
        try { Status(); } catch (...) { ++errors; }
    }
    void Stop() {
        stopping = true; wake.notify_all(); if (writer.joinable()) writer.join(); running = false;
        if (lock_fd >= 0) { close(lock_fd); lock_fd = -1; }
    }
};

MatchFailureRecorder::MatchFailureRecorder(Options options, Context context, CloudView map)
    : impl_(std::make_unique<Impl>(options,std::move(context),map)) {}
MatchFailureRecorder::~MatchFailureRecorder() = default;
bool MatchFailureRecorder::Start() { return impl_->Start(); }
void MatchFailureRecorder::ObserveTracking(bool accepted) { impl_->Observe(accepted); }
bool MatchFailureRecorder::Capture(const CloudView& input,const Frame& frame) { return impl_->Capture(input,frame); }
void MatchFailureRecorder::Stop() { impl_->Stop(); }
MatchFailureRecorder::Stats MatchFailureRecorder::GetStats() const { return impl_->GetStats(); }
}  // namespace lightning::diagnostics
