#include "core/localization/localization.h"
#include "io/yaml_io.h"
#include <filesystem>
#include <fstream>
#include <unistd.h>
#include "core/localization/lidar_loc/lidar_loc.h"
#include "core/localization/pose_graph/pgo.h"

#include <sensor_msgs/point_cloud2_iterator.hpp>
#include <chrono>
#include <cmath>
#include <future>
#include <iostream>
#include <mutex>
#include <limits>

namespace lightning::loc {

class LocalizationLockingTestPeer {
   public:
    static bool CheckLivoxDeskew() {
        using sensor_msgs::msg::PointCloud2;
        using sensor_msgs::msg::PointField;
        auto root = YAML::LoadFile(std::string(ROOT_DIR) + "config/sany/localization.yaml");
        root.remove("sany_vehicle_config");
        root["multi_lidar"]["enabled"] = false;
        root["fasterlio"]["point_filter_num"] = 1;
        // 用同一对象依次载入纳秒配置和缺省秒配置，防止上次的系数残留。
        Localization::Options options;
        options.online_mode_ = true;
        Localization loc(options);
        loc.lio_ = std::make_shared<LaserMapping>();
        loc.lidar_loc_ = std::make_shared<LidarLoc>();
        loc.pgo_ = std::make_shared<PGO>();
        auto configure = [&]() {
            auto pattern = (std::filesystem::temp_directory_path() / "loc_livox_time_XXXXXX").string();
            auto* file = pattern.data();
            const int fd = mkstemp(file);
            if (fd < 0) return false;
            close(fd);
            std::ofstream(file) << root;
            const bool ok = loc.lio_->Init(file);
            if (ok) loc.ConfigurePointCloudPreprocessor(YAML_IO(file));
            std::filesystem::remove(file);
            return ok;
        };
        if (!configure()) return false;
        constexpr int epoch = 1784720155;
        auto message = std::make_shared<PointCloud2>();
        message->header.stamp.sec = epoch;
        sensor_msgs::PointCloud2Modifier modifier(*message);
        modifier.setPointCloud2Fields(7, "x", 1, PointField::FLOAT32, "y", 1, PointField::FLOAT32,
                                      "z", 1, PointField::FLOAT32, "intensity", 1, PointField::FLOAT32,
                                      "tag", 1, PointField::UINT8, "line", 1, PointField::UINT8,
                                      "timestamp", 1, PointField::FLOAT64);
        modifier.resize(3);
        auto fill = [&](double scale) {
            sensor_msgs::PointCloud2Iterator<float> x(*message, "x");
            sensor_msgs::PointCloud2Iterator<double> t(*message, "timestamp");
            for (int i = 0; i < 3; ++i, ++x, ++t) {
                *x = 1.0F;
                *t = (epoch + i * 0.05) * scale;
            }
        };
        fill(1e9);
        // 经过在线原始点云队列和定位预处理器。暂不提供 IMU，让本帧留在 LIO 队首。
        loc.defer_pointcloud_preprocess_ = true;
        loc.sensor_proc_.SetProcFunc([&](const Localization::SensorInput& input) { loc.ProcessSensorInput(input); });
        loc.sensor_proc_.Start();
        loc.ProcessLidarMsg(message, 0);
        loc.sensor_proc_.Quit();
        const auto cloud = loc.lio_->GetRecentCloud();
        auto times_ok = [](const CloudPtr& c) {
            return c && c->size() == 3 && std::abs(c->front().time) < 1e-3 &&
                   std::abs(c->at(1).time - 50.0) < 1e-3 && std::abs(c->back().time - 100.0) < 1e-3;
        };
        if (!times_ok(cloud)) return false;

        // 两种已知运动分别检验首点、中点和末点：沿 X 前进 1 m/s 或绕 Z 旋转 1 rad/s。
        auto check_motion = [&](bool yaw) {
            ImuProcess imu;
            ImuProcess::InitializationOptions init_options;
            init_options.min_duration = 0.09;
            init_options.min_samples = 20;
            imu.SetInitializationOptions(init_options);
            imu.SetAccCov(Vec3d::Ones());
            imu.SetGyrCov(Vec3d::Ones());
            imu.SetExtrinsic(Vec3d::Zero(), Mat3d::Identity());
            ESKF filter;
            MeasureGroup init, scan;
            for (int i = -20; i <= 20; ++i) {
                auto sample = std::make_shared<IMU>();
                sample->timestamp = epoch + 0.005 * i;
                sample->angular_velocity.setZero();
                sample->linear_acceleration = Vec3d(0, 0, 9.81);
                (i <= 0 ? init : scan).imu_.push_back(sample);
            }
            CloudPtr out;
            imu.Process(init, filter, out);
            if (!imu.IsIMUInited()) return false;
            auto state = filter.GetX();
            state.SetVel(Vec3d(yaw ? 0.0 : 1.0, 0, 0));
            if (yaw) {
                auto bridge = std::make_shared<IMU>(*init.imu_.back());
                bridge->angular_velocity = Vec3d::UnitZ();
                imu.ResetIntegrationBridge(bridge, epoch, state);
                for (const auto& sample : scan.imu_) sample->angular_velocity = Vec3d::UnitZ();
            }
            filter.ChangeX(state);
            scan.lidar_begin_time_ = epoch;
            scan.lidar_end_time_ = epoch + 0.1;
            scan.scan_.reset(new PointCloudType(*cloud));
            imu.Process(scan, filter, out);
            if (!times_ok(out)) return false;
            for (int i = 0; i < 3; ++i) {
                const double dt = 0.05 * i - 0.1;
                const Vec3d expected = yaw ? Vec3d(std::cos(dt), std::sin(dt), 0) : Vec3d(1.0 + dt, 0, 0);
                const auto& p = out->at(i);
                if (!((Vec3d(p.x, p.y, p.z) - expected).norm() < 1e-5)) return false;
            }
            return true;
        };
        if (!check_motion(false) || !check_motion(true)) return false;

        root["fasterlio"].remove("livox_point_time_scale");
        if (!configure()) return false;
        fill(1.0);
        CloudPtr seconds_cloud(new PointCloudType());
        loc.preprocess_->Process(message, seconds_cloud);
        if (!times_ok(seconds_cloud)) return false;
        root["fasterlio"]["livox_point_time_scale"] = 0.0;
        const bool rejected = !configure();
        loc.Finish();
        return rejected;
    }

    static bool CheckDeferredPointCloud() {
        using namespace std::chrono_literals;
        using sensor_msgs::msg::PointCloud2;
        using sensor_msgs::msg::PointField;
        Localization::Options options;
        options.online_mode_ = true;
        Localization loc(options);
        loc.defer_pointcloud_preprocess_ = true;
        loc.preprocess_ = std::make_shared<PointCloudPreprocess>();
        loc.lio_ = std::make_shared<LaserMapping>();
        loc.lidar_loc_ = std::make_shared<LidarLoc>();
        loc.pgo_ = std::make_shared<PGO>();

        // 暂停消费，固定容量淘汰和原始消息存活的检查时刻。
        std::promise<void> resume;
        std::vector<int> order;
        loc.sensor_proc_.SetMaxSize(3);
        loc.sensor_proc_.SetThreadInit([gate = resume.get_future().share()] { gate.wait(); });
        loc.sensor_proc_.SetProcFunc([&](const Localization::SensorInput& input) {
            order.push_back(input.is_imu ? -1 : (input.raw_cloud ? input.lidar_id : -2));
            loc.ProcessSensorInput(input);
        });
        auto good = std::make_shared<PointCloud2>();
        good->header.stamp.sec = 13;
        good->header.stamp.nanosec = 250000000;
        sensor_msgs::PointCloud2Modifier modifier(*good);
        modifier.setPointCloud2Fields(7, "x", 1, PointField::FLOAT32, "y", 1, PointField::FLOAT32,
                                      "z", 1, PointField::FLOAT32, "intensity", 1, PointField::FLOAT32,
                                      "tag", 1, PointField::UINT8, "line", 1, PointField::UINT8,
                                      "timestamp", 1, PointField::FLOAT64);
        modifier.resize(1);
        *sensor_msgs::PointCloud2Iterator<float>(*good, "x") = 1.0F;
        auto stale = std::make_shared<PointCloud2>(*good);
        stale->header.stamp.sec = 10;
        auto malformed = std::make_shared<PointCloud2>(*good);
        malformed->header.stamp.sec = 12;
        malformed->fields.pop_back();
        std::weak_ptr<PointCloud2> evicted = stale, retained = good;

        // 模拟传感器线程正在转换上一帧。回调仍须完成入队，不得等待 input_mutex_。
        std::unique_lock<std::mutex> preprocessing(loc.input_mutex_);
        loc.sensor_proc_.Start();
        auto callback = std::async(std::launch::async, [&] {
            loc.ProcessLidarMsg(stale, 1);
            loc.ProcessIMUMsg(std::make_shared<IMU>());
            loc.ProcessLidarMsg(malformed, 2);
            loc.ProcessLidarMsg(good, 0);
        });
        const bool unblocked = callback.wait_for(2s) == std::future_status::ready;
        preprocessing.unlock();
        callback.wait();
        stale.reset();
        good.reset();
        const auto pending = loc.GetRuntimeStats();
        const bool queued = evicted.expired() && !retained.expired() && pending.sensor_queue_pending == 3 &&
                            pending.sensor_queue_dropped == 1 && pending.latest_enqueued_sensor_stamp == 13.25 &&
                            pending.latest_processed_sensor_stamp == 0.0 &&
                            loc.primary_arrivals_.count(13250000000ULL) == 1;
        resume.set_value();
        loc.Finish();
        const auto done = loc.GetRuntimeStats();
        return unblocked && queued && retained.expired() && order == std::vector<int>{-1, 2, 0} &&
               done.sensor_queue_pending == 0 && done.sensor_queue_processed == 3 &&
               done.sensor_queue_dropped == 1 && loc.lidar_preprocess_failures_ == 1 &&
               done.latest_processed_sensor_stamp == 13.25;
    }

    static std::shared_lock<std::shared_mutex> LockLifecycleReader(Localization& localization) {
        return std::shared_lock<std::shared_mutex>(localization.lifecycle_mutex_);
    }
    static std::unique_lock<std::mutex> LockBackend(Localization& localization) {
        return std::unique_lock<std::mutex>(localization.processing_mutex_);
    }

    static void ConfigureOverloadGuard(Localization& localization, double max_lag, double resume_lag) {
        localization.options_.online_mode_ = true;
        localization.online_sensor_max_lag_sec_ = max_lag;
        localization.online_sensor_resume_lag_sec_ = resume_lag;
    }

    static void SetSensorLag(Localization& localization, double enqueued, double processed) {
        std::lock_guard<std::mutex> lock(localization.runtime_stats_mutex_);
        localization.runtime_stats_.latest_enqueued_sensor_stamp = enqueued;
        localization.runtime_stats_.latest_processed_sensor_stamp = processed;
    }

    static bool ShouldThrottleLidar(Localization& localization, double timestamp) {
        return localization.ShouldThrottleLidarInput(timestamp);
    }

    static void ObserveSensorEnqueued(Localization& localization, double timestamp) {
        localization.ObserveSensorEnqueued(timestamp);
    }

    static void ObserveSensorProcessed(Localization& localization, double timestamp) {
        localization.ObserveSensorProcessed(timestamp);
    }

    static void EnableImuStaticHold(Localization& localization) {
        localization.imu_static_hold_enabled_ = true;
    }

    static void ObserveLio(Localization& localization, const NavState& state) {
        localization.ObserveLioForStaticDetector(state, true);
    }
    static void ObserveLioHealth(Localization& localization, const NavState& state, bool healthy) {
        localization.ObserveLioForStaticDetector(state, healthy);
    }

    static void ObserveLidarLoc(Localization& localization, const LocalizationResult& result) {
        localization.ObserveLidarLocForStaticDetector(result);
    }

    static bool UpdateImuStaticState(Localization& localization, const IMUPtr& imu) {
        return localization.UpdateImuStaticState(imu);
    }
    static std::size_t WheelHistorySize(const Localization& localization) {
        return localization.static_wheel_speed_history_.size();
    }
    static int BiasUpdates(const Localization& localization) { return localization.static_bias_stable_updates_; }
    static double LioStamp(const Localization& localization) { return localization.last_static_lio_stamp_; }
    static double CandidateSince(const Localization& localization) { return localization.static_candidate_since_; }
    static std::size_t LioHistorySize(const Localization& localization) { return localization.static_lio_poses_.size(); }
};

}  // namespace lightning::loc

namespace {
using lightning::loc::Localization;
using Peer = lightning::loc::LocalizationLockingTestPeer;
struct StaticFixture {
    Localization loc;
    int tick = 0;
    int lio_stride = 20;
    lightning::Vec3d bias = lightning::Vec3d::Zero();
    lightning::Vec3d raw = lightning::Vec3d::Zero();
    lightning::Vec3d position = lightning::Vec3d::Zero();
    double yaw = 0.0;
    double speed = 0.0;
    bool reliable = true, healthy = true, lio_enabled = true, map_enabled = true;
    StaticFixture() { Peer::EnableImuStaticHold(loc); }
    double Time() const { return 1000.0 + tick * 0.005; }
    lightning::NavState State() const {
        lightning::NavState s;
        s.timestamp_ = Time(); s.pose_is_ok_ = true; s.lidar_odom_reliable_ = reliable;
        s.bg_ = bias; s.pos_ = position; s.rot_ = lightning::SO3::exp(lightning::Vec3d(0, 0, yaw));
        s.vel_ = lightning::Vec3d(speed, 0, 0);
        return s;
    }
    bool Step() {
        ++tick;
        if (lio_enabled && tick % lio_stride == 0) Peer::ObserveLioHealth(loc, State(), healthy);
        if (map_enabled && tick % 20 == 0) {
            lightning::loc::LocalizationResult match;
            match.timestamp_ = Time(); match.lidar_loc_valid_ = true;
            Peer::ObserveLidarLoc(loc, match);
        }
        loc.ProcessWheelSpeed(Time(), 0.0);
        auto imu = std::make_shared<lightning::IMU>();
        imu->timestamp = Time(); imu->angular_velocity = raw;
        imu->linear_acceleration = lightning::Vec3d(0, 0, 9.81);
        return Peer::UpdateImuStaticState(loc, imu);
    }
    bool Warmup() { bool active = false; for (int i=0; i<600; ++i) active=Step(); return active; }
};

bool StaticMotionRegressions() {
    const auto fail = [](int line) { std::cerr << "static regression line " << line << std::endl; return false; };
    // Bias is in native IMU axes and subtracted, exactly as NavState::get_f.
    StaticFixture corrected;
    corrected.bias = corrected.raw = lightning::Vec3d(.012, -.007, .014);
    if (!corrected.Warmup()) return fail(__LINE__);
    auto state = corrected.State();
    if (state.get_f(corrected.raw, lightning::Vec3d(0, 0, 9.81)).segment<3>(lightning::NavState::kRotIdx).norm() > 1e-12) return fail(__LINE__);
    StaticFixture biased_vibration;
    biased_vibration.bias = lightning::Vec3d(.0036, .0004, -.0095);
    for (int i=0; i<1000; ++i) {
        biased_vibration.raw = biased_vibration.bias + (i%2 ? -1.0 : 1.0)*lightning::Vec3d(.09,.01,-.02);
        if (i > 600 && !biased_vibration.Step()) return fail(__LINE__);
        if (i <= 600) biased_vibration.Step();
    }
    // The detector also accepts nonzero bias when the measured rate equals it.
    StaticFixture invalid_bias;
    invalid_bias.bias.x() = std::numeric_limits<double>::quiet_NaN();
    if (invalid_bias.Warmup()) return fail(__LINE__);

    // Stationary speed estimates can have isolated spikes. They must not turn
    // a one-second dwell into an unbounded wait or interrupt a 60-second hold.
    StaticFixture noisy;
    double first_entry = 0.0;
    for (int i=0; i<12600; ++i) {
        const int phase = ((noisy.tick + 1) / 20) % 10;
        noisy.speed = phase == 2 ? .11 : (phase == 6 ? .085 : .035);
        const bool active = noisy.Step();
        if (active && first_entry == 0.0) first_entry = noisy.Time();
        if (first_entry > 0.0 && !active) return fail(__LINE__);
    }
    if (first_entry < 1002.0 || first_entry > 1002.2) return fail(__LINE__);

    StaticFixture sustained;
    sustained.speed = .06;
    for (int i=0; i<1200; ++i) if (sustained.Step()) return fail(__LINE__);

    // An instantaneous veto preserves pose dwell, but never allows entry
    // during acceleration. Recent high speeds cannot be diluted by old rest.
    StaticFixture last_fast;
    for (int i=0; i<380; ++i) if (last_fast.Step()) return fail(__LINE__);
    const double dwell_start = Peer::CandidateSince(last_fast.loc);
    last_fast.speed = .07;
    for (int i=0; i<40; ++i) if (last_fast.Step()) return fail(__LINE__);
    if (Peer::CandidateSince(last_fast.loc) != dwell_start) return fail(__LINE__);
    last_fast.speed = .035;
    bool entered = false;
    for (int i=0; i<20; ++i) entered = last_fast.Step();
    if (!entered) return fail(__LINE__);
    last_fast.speed = .12;
    for (int i=0; i<60; ++i) entered = last_fast.Step();
    if (entered) return fail(__LINE__);

    StaticFixture recent_only;
    for (int i=0; i<360; ++i) if (recent_only.Step()) return fail(__LINE__);
    recent_only.speed = .06;
    for (int i=0; i<1000; ++i) if (recent_only.Step()) return fail(__LINE__);
    recent_only.speed = .035;
    for (int i=0; i<80; ++i) if (recent_only.Step()) return fail(__LINE__);
    for (int i=0; i<80; ++i) entered = recent_only.Step();
    if (!entered) return fail(__LINE__);

    // Sustained movement also invalidates dwell before entry, including when
    // several distinct front-end results are delivered before the next IMU.
    StaticFixture pre_entry_motion;
    for (int i=0; i<280; ++i) if (pre_entry_motion.Step()) return fail(__LINE__);
    pre_entry_motion.speed = .12;
    for (int i=0; i<60; ++i) if (pre_entry_motion.Step()) return fail(__LINE__);
    if (Peer::CandidateSince(pre_entry_motion.loc) != 0.0) return fail(__LINE__);
    pre_entry_motion.speed = .035;
    for (int i=0; i<200; ++i) if (pre_entry_motion.Step()) return fail(__LINE__);
    for (int i=0; i<40; ++i) entered = pre_entry_motion.Step();
    if (!entered) return fail(__LINE__);

    // A single large spike is not three observations, even if a callback
    // repeats the same state with sub-microsecond timestamp rounding.
    StaticFixture entry_spike;
    for (int i=0; i<280; ++i) if (entry_spike.Step()) return fail(__LINE__);
    const double spike_start = Peer::CandidateSince(entry_spike.loc);
    entry_spike.speed = .18;
    for (int i=0; i<20; ++i) if (entry_spike.Step()) return fail(__LINE__);
    auto duplicate = entry_spike.State(); duplicate.timestamp_ += 5e-7;
    const auto history_size = Peer::LioHistorySize(entry_spike.loc);
    for (int i=0; i<20; ++i) Peer::ObserveLio(entry_spike.loc, duplicate);
    if (Peer::LioHistorySize(entry_spike.loc) != history_size ||
        Peer::CandidateSince(entry_spike.loc) != spike_start) return fail(__LINE__);
    entry_spike.speed = .035;
    for (int i=0; i<140; ++i) entered = entry_spike.Step();
    if (!entered) return fail(__LINE__);

    StaticFixture sparse;
    sparse.lio_stride = 30;  // 6.67 Hz: fresh and continuous, fewer than 8/s.
    for (int i=0; i<1200; ++i) if (sparse.Step()) return fail(__LINE__);
    StaticFixture mixed_health;
    for (int i=0; i<1200; ++i) {
        mixed_health.healthy = ((mixed_health.tick + 1) / 20) % 3 != 0;
        if (mixed_health.Step()) return fail(__LINE__);
    }

    // Slow motion below every rate gate must still fail entry and release a
    // previously established hold before the separate 5 degree conflict gate.
    for (bool already_held : {false, true}) {
        StaticFixture slow;
        slow.bias.z() = -.009; slow.raw = slow.bias;
        if (already_held && !slow.Warmup()) return fail(__LINE__);
        const int start = slow.tick;
        bool released = !already_held;
        double release_angle = 0;
        for (int i=0; i<12000; ++i) {
            const double elapsed = (i+1)*.005;
            slow.yaw = .005 * elapsed;
            slow.position.x() = .03 * elapsed;
            slow.raw = slow.bias + lightning::Vec3d(0, 0, .005);
            slow.speed = .03;
            const bool held = slow.Step();
            if (released && held) return fail(__LINE__);
            if (!held && !released) { released=true; release_angle=slow.yaw; }
        }
        if (!released || release_angle > .02 || slow.tick-start != 12000) return fail(__LINE__);
    }
    StaticFixture cancellation;
    cancellation.bias.z() = -.009;
    cancellation.raw.z() = .011;
    for (int i=0; i<800; ++i) {
        cancellation.yaw = i*.005*.02;
        if (cancellation.Step()) return fail(__LINE__);
    }

    for (double spike : {.18, .5}) {
        StaticFixture one;
        if (!one.Warmup()) return fail(__LINE__);
        one.speed=spike;
        for (int i=0; i<20; ++i) if (!one.Step()) return fail(__LINE__);
        auto repeated=one.State();
        const double original_stamp = Peer::LioStamp(one.loc);
        repeated.timestamp_ += 5e-7;
        Peer::ObserveLio(one.loc, repeated);
        if (Peer::LioStamp(one.loc) != original_stamp) return fail(__LINE__);
        one.lio_enabled=false;
        for (int i=0; i<20; ++i) {
            Peer::ObserveLio(one.loc, repeated);
            repeated.timestamp_ -= .001;  // includes a backwards update
            if (!one.Step()) return fail(__LINE__);
        }
        one.speed=0; one.lio_enabled=true;
        for (int i=0; i<100; ++i) if (!one.Step()) return fail(__LINE__);
    }
    StaticFixture velocity;
    if (!velocity.Warmup()) return fail(__LINE__);
    velocity.speed=.12;
    bool held=true;
    for (int i=0; i<60; ++i) held=velocity.Step();
    if (held) return fail(__LINE__);
    StaticFixture interleaved;
    if (!interleaved.Warmup()) return fail(__LINE__);
    interleaved.speed=.12;
    for (int i=0; i<100; ++i) {
        interleaved.reliable=(i/20)%2 == 0;
        held=interleaved.Step();
    }
    if (held) return fail(__LINE__);

    StaticFixture stale;
    if (!stale.Warmup()) return fail(__LINE__);
    stale.lio_enabled=false;
    for (int i=0; i<101; ++i) held=stale.Step();
    if (held) return fail(__LINE__);
    StaticFixture unreliable;
    if (!unreliable.Warmup()) return fail(__LINE__);
    unreliable.reliable=false;
    for (int i=0; i<60; ++i) held=unreliable.Step();
    if (held) return fail(__LINE__);
    StaticFixture unhealthy;
    unhealthy.healthy=false;
    if (unhealthy.Warmup()) return fail(__LINE__);
    unhealthy.healthy=true;
    if (!unhealthy.Warmup()) return fail(__LINE__);
    // The input state remains reliable/unchanged for the other consumers.
    ++unhealthy.tick;
    const auto input=unhealthy.State();
    const auto original=input;
    Peer::ObserveLioHealth(unhealthy.loc, input, false);
    if (Peer::LioStamp(unhealthy.loc) != input.timestamp_ ||
        input.lidar_odom_reliable_ != original.lidar_odom_reliable_ ||
        input.timestamp_ != original.timestamp_ || input.GetPose().matrix()!=original.GetPose().matrix() ||
        input.vel_!=original.vel_ || input.bg_!=original.bg_) return fail(__LINE__);
    unhealthy.healthy=false;
    for (int i=0; i<60; ++i) held=unhealthy.Step();
    if (held) return fail(__LINE__);
    StaticFixture missing_imu;
    if (!missing_imu.Warmup()) return fail(__LINE__);
    missing_imu.tick+=11;
    if (missing_imu.Step()) return fail(__LINE__);
    for (int i=0; i<350; ++i) if (missing_imu.Step()) return fail(__LINE__);
    StaticFixture reset;
    if (!reset.Warmup()) return fail(__LINE__);
    reset.loc.SetExternalPose(Eigen::Quaterniond::Identity(), lightning::Vec3d::Zero());
    const int old_count=Peer::BiasUpdates(reset.loc);
    auto old=reset.State(); old.timestamp_+=.001;
    Peer::ObserveLio(reset.loc, old);
    if (Peer::BiasUpdates(reset.loc)!=old_count) return fail(__LINE__);
    if (reset.Step()) return fail(__LINE__);
    Peer::ObserveLio(reset.loc, old);
    if (Peer::BiasUpdates(reset.loc)!=0 || Peer::LioStamp(reset.loc)!=reset.Time()) return fail(__LINE__);
    for (int i=0; i<200; ++i) if (reset.Step()) return fail(__LINE__);

    StaticFixture returning;
    if (!returning.Warmup()) return fail(__LINE__);
    auto excursion=returning.State();
    excursion.timestamp_+=.001; excursion.pos_.x()=.11;
    Peer::ObserveLio(returning.loc, excursion);
    excursion.timestamp_+=.001; excursion.pos_.setZero();
    Peer::ObserveLio(returning.loc, excursion);
    if (returning.Step()) return fail(__LINE__);  // crossing is latched even after returning
    for (int i=0; i<398; ++i) if (returning.Step()) return fail(__LINE__);
    for (int i=0; i<25; ++i) held=returning.Step();
    if (!held) return fail(__LINE__);

    StaticFixture aged_bias;
    for (int i=0; i<200; ++i) aged_bias.Step();
    aged_bias.lio_enabled=false;
    for (int i=0; i<500; ++i) if (aged_bias.Step()) return fail(__LINE__);

    // Missing map results alone must not release a hold monitored by fresh LIO.
    StaticFixture quiet;
    if (!quiet.Warmup()) return fail(__LINE__);
    quiet.map_enabled=false;
    for (int i=0; i<12000; ++i) {
        quiet.yaw=.0003*std::sin(i*.01);
        quiet.position.x()=.002*std::sin(i*.02);
        quiet.bias.z()=.001*std::sin(i*.0001); quiet.raw=quiet.bias;
        if (!quiet.Step()) return fail(__LINE__);
    }
    return true;
}
}  // namespace

int main() {
    using namespace std::chrono_literals;
    using lightning::loc::Localization;
    using lightning::loc::LocalizationLockingTestPeer;

    if (!LocalizationLockingTestPeer::CheckLivoxDeskew()) {
        std::cerr << "定位入口的 Livox 时间换算或逐点补偿检查失败" << std::endl;
        return 1;
    }
    if (!LocalizationLockingTestPeer::CheckDeferredPointCloud()) {
        std::cerr << "双核原始点云的非阻塞接收、顺序、淘汰或排空检查失败" << std::endl;
        return 1;
    }

    // An external relocalization must drain an in-flight map callback before
    // resetting its seed/PGO; otherwise that older GOOD can undo the reset.
    Localization resetting;
    auto map_callback = LocalizationLockingTestPeer::LockLifecycleReader(resetting);
    std::promise<void> reset_started;
    auto reset_started_future = reset_started.get_future();
    auto reset = std::async(std::launch::async, [&] {
        reset_started.set_value();
        resetting.SetExternalPose(Eigen::Quaterniond::Identity(), Eigen::Vector3d::Zero());
    });
    const bool started = reset_started_future.wait_for(2s) == std::future_status::ready;
    const bool drained = reset.wait_for(100ms) != std::future_status::ready;
    map_callback.unlock();
    const bool finished = reset.wait_for(2s) == std::future_status::ready;
    if (!started || !drained || !finished) {
        std::cerr << "external pose reset did not drain the previous map callback" << std::endl;
        return 1;
    }
    reset.get();

    Localization localization;
    auto backend_lock = LocalizationLockingTestPeer::LockBackend(localization);
    auto cloud = std::make_shared<sensor_msgs::msg::PointCloud2>();
    std::promise<void> callback_started;
    auto callback_started_future = callback_started.get_future();

    auto callback = std::async(std::launch::async, [&]() {
        callback_started.set_value();
        localization.ProcessLidarMsg(cloud, 0);
    });
    if (callback_started_future.wait_for(2s) != std::future_status::ready) {
        backend_lock.unlock();
        callback.wait();
        std::cerr << "Point-cloud callback thread did not start" << std::endl;
        return 1;
    }
    const bool callback_blocked = callback.wait_for(1s) != std::future_status::ready;

    // Always release the lock before waiting for the future so a regression
    // reports a failure instead of hanging the test process.
    backend_lock.unlock();
    callback.wait();

    if (callback_blocked) {
        std::cerr << "Point-cloud input waited for the backend processing lock" << std::endl;
        return 1;
    }

    Localization guarded_localization;
    LocalizationLockingTestPeer::ConfigureOverloadGuard(guarded_localization, 0.5, 0.1);
    LocalizationLockingTestPeer::SetSensorLag(guarded_localization, 10.0, 9.4);
    if (LocalizationLockingTestPeer::ShouldThrottleLidar(guarded_localization, 10.0)) {
        std::cerr << "overload guard rejected a fresh lidar above the maximum lag" << std::endl;
        return 1;
    }
    LocalizationLockingTestPeer::SetSensorLag(guarded_localization, 10.0, 9.7);
    if (LocalizationLockingTestPeer::ShouldThrottleLidar(guarded_localization, 10.1)) {
        std::cerr << "overload warning state rejected a fresh lidar" << std::endl;
        return 1;
    }
    LocalizationLockingTestPeer::SetSensorLag(guarded_localization, 10.0, 9.95);
    if (LocalizationLockingTestPeer::ShouldThrottleLidar(guarded_localization, 10.2)) {
        std::cerr << "overload guard did not resume below the recovery lag" << std::endl;
        return 1;
    }
    if (guarded_localization.GetRuntimeStats().sensor_queue_dropped != 0) {
        std::cerr << "overload warning incorrectly counted an admission drop" << std::endl;
        return 1;
    }

    Localization reordered_localization;
    LocalizationLockingTestPeer::ObserveSensorEnqueued(reordered_localization, 20.0);
    LocalizationLockingTestPeer::ObserveSensorProcessed(reordered_localization, 20.0);
    LocalizationLockingTestPeer::ObserveSensorProcessed(reordered_localization, 18.0);
    const auto reordered_stats = reordered_localization.GetRuntimeStats();
    if (reordered_stats.latest_processed_sensor_stamp != 20.0 ||
        reordered_stats.current_sensor_lag_sec != 0.0 ||
        reordered_stats.severe_timestamp_rollback_count != 1 ||
        reordered_stats.worst_timestamp_rollback_sec != 2.0) {
        std::cerr << "out-of-order processing moved the monotonic sensor frontier" << std::endl;
        return 1;
    }

    Localization static_localization;
    LocalizationLockingTestPeer::EnableImuStaticHold(static_localization);
    bool static_active = false;
    for (int index = 0; index <= 220; ++index) {
        const double timestamp = 100.0 + 0.01 * index;
        if (index % 10 == 0) {
            lightning::NavState lio_state;
            lio_state.timestamp_ = timestamp;
            lio_state.pose_is_ok_ = true;
            lio_state.lidar_odom_reliable_ = true;
            lio_state.SetVel(lightning::Vec3d::Zero());
            LocalizationLockingTestPeer::ObserveLio(static_localization, lio_state);

            lightning::loc::LocalizationResult lidar_loc;
            lidar_loc.timestamp_ = timestamp;
            // Raw LidarLoc results set lidar_loc_valid_; PGO sets valid_ only
            // after this observation point.
            lidar_loc.valid_ = false;
            lidar_loc.lidar_loc_valid_ = true;
            LocalizationLockingTestPeer::ObserveLidarLoc(static_localization, lidar_loc);
        }
        auto imu = std::make_shared<lightning::IMU>();
        imu->timestamp = timestamp;
        imu->angular_velocity = lightning::Vec3d(0.002, -0.001, 0.003);
        imu->linear_acceleration = lightning::Vec3d(0.0, 0.0, 1.0);
        static_active = LocalizationLockingTestPeer::UpdateImuStaticState(static_localization, imu);
    }
    if (!static_active) {
        std::cerr << "stable IMU with fresh zero-speed lidar evidence did not enter static hold" << std::endl;
        return 1;
    }
    static_localization.ProcessWheelSpeed(102.21, 0.2);
    for (int index = 1; index <= 3; ++index) {
        auto imu = std::make_shared<lightning::IMU>();
        imu->timestamp = 102.2 + 0.01 * index;
        imu->angular_velocity = lightning::Vec3d(0.002, -0.001, 0.003);
        imu->linear_acceleration = lightning::Vec3d(0.0, 0.0, 1.0);
        static_active = LocalizationLockingTestPeer::UpdateImuStaticState(static_localization, imu);
    }
    if (static_active) {
        std::cerr << "fresh moving CAN speed did not release static hold" << std::endl;
        return 1;
    }

    Localization can_static_localization;
    LocalizationLockingTestPeer::EnableImuStaticHold(can_static_localization);
    for (int index = 0; index <= 220; ++index) {
        const double timestamp = 200.0 + 0.01 * index;
        if (index % 10 == 0) {
            lightning::NavState lio_state;
            lio_state.timestamp_ = timestamp;
            lio_state.pose_is_ok_ = true;
            lio_state.lidar_odom_reliable_ = true;
            lio_state.SetVel(lightning::Vec3d::Zero());
            LocalizationLockingTestPeer::ObserveLio(can_static_localization, lio_state);

            lightning::loc::LocalizationResult lidar_loc;
            lidar_loc.timestamp_ = timestamp;
            lidar_loc.lidar_loc_valid_ = true;
            LocalizationLockingTestPeer::ObserveLidarLoc(can_static_localization, lidar_loc);
        }
        if (index % 2 == 0) {
            can_static_localization.ProcessWheelSpeed(timestamp, 0.0);
        }
        auto imu = std::make_shared<lightning::IMU>();
        imu->timestamp = timestamp;
        const double vibration_sign = index % 2 == 0 ? 1.0 : -1.0;
        imu->angular_velocity =
            vibration_sign * lightning::Vec3d(0.09, 0.01, -0.02);
        imu->linear_acceleration = lightning::Vec3d(0.0, 0.0,
                                                     index % 2 == 0 ? 1.08 : 0.94);
        static_active = LocalizationLockingTestPeer::UpdateImuStaticState(
            can_static_localization, imu);
    }
    if (!static_active) {
        std::cerr << "fresh zero CAN with low-speed lidar evidence did not override engine vibration"
                  << std::endl;
        return 1;
    }
    lightning::NavState vibrating_lio;
    vibrating_lio.timestamp_ = 202.21;
    vibrating_lio.pose_is_ok_ = true;
    vibrating_lio.lidar_odom_reliable_ = true;
    vibrating_lio.SetVel(lightning::Vec3d(0.18, 0.0, 0.0));
    LocalizationLockingTestPeer::ObserveLio(can_static_localization, vibrating_lio);
    for (int index = 1; index <= 3; ++index) {
        const double timestamp = 202.2 + 0.01 * index;
        can_static_localization.ProcessWheelSpeed(timestamp, 0.0);
        auto imu = std::make_shared<lightning::IMU>();
        imu->timestamp = timestamp;
        imu->angular_velocity = lightning::Vec3d(0.09, 0.01, -0.02);
        imu->linear_acceleration = lightning::Vec3d(0.0, 0.0, 1.08);
        static_active = LocalizationLockingTestPeer::UpdateImuStaticState(
            can_static_localization, imu);
    }
    if (!static_active) {
        std::cerr << "fresh zero CAN did not suppress a stationary LIO vibration spike"
                  << std::endl;
        return 1;
    }

    Localization slow_rotation_localization;
    LocalizationLockingTestPeer::EnableImuStaticHold(slow_rotation_localization);
    for (int index = 0; index <= 220; ++index) {
        const double timestamp = 250.0 + 0.01 * index;
        if (index % 10 == 0) {
            lightning::NavState lio_state;
            lio_state.timestamp_ = timestamp;
            lio_state.pose_is_ok_ = true;
            lio_state.lidar_odom_reliable_ = true;
            LocalizationLockingTestPeer::ObserveLio(slow_rotation_localization, lio_state);

            lightning::loc::LocalizationResult lidar_loc;
            lidar_loc.timestamp_ = timestamp;
            lidar_loc.lidar_loc_valid_ = true;
            LocalizationLockingTestPeer::ObserveLidarLoc(slow_rotation_localization, lidar_loc);
        }
        slow_rotation_localization.ProcessWheelSpeed(timestamp, 0.0);
        auto imu = std::make_shared<lightning::IMU>();
        imu->timestamp = timestamp;
        imu->angular_velocity = lightning::Vec3d(0.0, 0.0, 0.04);
        imu->linear_acceleration = lightning::Vec3d(0.0, 0.0, 1.0);
        static_active = LocalizationLockingTestPeer::UpdateImuStaticState(
            slow_rotation_localization, imu);
    }
    if (static_active) {
        std::cerr << "zero wheel speed allowed persistent slow rotation to enter static hold"
                  << std::endl;
        return 1;
    }

    // Steering can rotate an articulated loader after it has already parked,
    // while its traction CAN and LIO velocity both still report zero. Test
    // release as well as entry, for both yaw directions and engine vibration.
    for (const double turn_rate : {-0.04, 0.04}) {
        Localization steering_localization;
        LocalizationLockingTestPeer::EnableImuStaticHold(steering_localization);
        const auto observe = [&](int index, double yaw_rate) {
            const double timestamp = 270.0 + 0.01 * index;
            lightning::NavState lio_state;
            lio_state.timestamp_ = timestamp;
            lio_state.pose_is_ok_ = true;
            lio_state.lidar_odom_reliable_ = true;
            LocalizationLockingTestPeer::ObserveLio(steering_localization, lio_state);
            lightning::loc::LocalizationResult match;
            match.timestamp_ = timestamp;
            match.lidar_loc_valid_ = true;
            LocalizationLockingTestPeer::ObserveLidarLoc(steering_localization, match);
            steering_localization.ProcessWheelSpeed(timestamp, 0.0);
            auto imu = std::make_shared<lightning::IMU>();
            imu->timestamp = timestamp;
            const double sign = index % 2 == 0 ? 1.0 : -1.0;
            imu->angular_velocity = sign * lightning::Vec3d(0.09, 0.01, -0.02) +
                                    lightning::Vec3d(0.0, 0.0, yaw_rate);
            imu->linear_acceleration = lightning::Vec3d(0.0, 0.0, 1.0);
            return LocalizationLockingTestPeer::UpdateImuStaticState(steering_localization, imu);
        };
        for (int i = 0; i <= 220; ++i) static_active = observe(i, 0.0);
        if (!static_active) {
            std::cerr << "steering regression did not establish initial static hold" << std::endl;
            return 1;
        }
        int release_index = 0;
        for (int i = 221; i <= 340; ++i) {
            static_active = observe(i, turn_rate);
            if (!static_active && release_index == 0) release_index = i;
            if (release_index != 0 && static_active) {
                std::cerr << "continuous steering reentered static hold" << std::endl;
                return 1;
            }
        }
        if (release_index == 0 || release_index > 240) {
            std::cerr << "zero CAN masked sustained steering after static hold: rate="
                      << turn_rate << std::endl;
            return 1;
        }
        for (int i = 341; i <= 600; ++i) static_active = observe(i, 0.0);
        if (!static_active) {
            std::cerr << "stationary hold did not recover after steering stopped" << std::endl;
            return 1;
        }
    }

    Localization offset_can_localization;
    LocalizationLockingTestPeer::EnableImuStaticHold(offset_can_localization);
    for (int index = 0; index <= 220; ++index) {
        const double timestamp = 300.0 + 0.01 * index;
        if (index % 10 == 0) {
            lightning::NavState lio_state;
            lio_state.timestamp_ = timestamp;
            lio_state.pose_is_ok_ = true;
            lio_state.lidar_odom_reliable_ = true;
            lio_state.SetVel(lightning::Vec3d::Zero());
            LocalizationLockingTestPeer::ObserveLio(offset_can_localization, lio_state);

            lightning::loc::LocalizationResult lidar_loc;
            lidar_loc.timestamp_ = timestamp;
            lidar_loc.lidar_loc_valid_ = true;
            LocalizationLockingTestPeer::ObserveLidarLoc(offset_can_localization, lidar_loc);
        }
        if (index % 2 == 0) {
            offset_can_localization.ProcessWheelSpeed(timestamp - 37.0, 0.0);
        }
        auto imu = std::make_shared<lightning::IMU>();
        imu->timestamp = timestamp;
        const double vibration_sign = index % 2 == 0 ? 1.0 : -1.0;
        imu->angular_velocity =
            vibration_sign * lightning::Vec3d(0.09, 0.01, -0.02);
        imu->linear_acceleration = lightning::Vec3d(
            0.0, 0.0, index % 2 == 0 ? 1.08 : 0.94);
        static_active = LocalizationLockingTestPeer::UpdateImuStaticState(
            offset_can_localization, imu);
    }
    if (static_active) {
        std::cerr << "37-second-offset CAN incorrectly overrode the IMU fallback"
                  << std::endl;
        return 1;
    }
    offset_can_localization.ProcessWheelSpeed(302.21, 0.0);
    auto aligned_imu = std::make_shared<lightning::IMU>();
    aligned_imu->timestamp = 302.21;
    aligned_imu->angular_velocity = lightning::Vec3d(0.09, 0.01, -0.02);
    aligned_imu->linear_acceleration = lightning::Vec3d(0.0, 0.0, 1.08);
    static_active = LocalizationLockingTestPeer::UpdateImuStaticState(
        offset_can_localization, aligned_imu);
    if (static_active) {
        std::cerr << "one aligned CAN sample bypassed the stationary dwell" << std::endl;
        return 1;
    }
    for (int i = 1; i <= 130; ++i) {
        const double stamp = 302.21 + i * 0.01;
        lightning::NavState lio;
        lio.timestamp_ = stamp; lio.pose_is_ok_ = lio.lidar_odom_reliable_ = true;
        LocalizationLockingTestPeer::ObserveLio(offset_can_localization, lio);
        lightning::loc::LocalizationResult match;
        match.timestamp_ = stamp; match.lidar_loc_valid_ = true;
        LocalizationLockingTestPeer::ObserveLidarLoc(offset_can_localization, match);
        offset_can_localization.ProcessWheelSpeed(stamp, 0.0);
        aligned_imu->timestamp = stamp;
        aligned_imu->angular_velocity = (i % 2 ? -1.0 : 1.0) * lightning::Vec3d(0.09, 0.01, -0.02);
        static_active = LocalizationLockingTestPeer::UpdateImuStaticState(offset_can_localization, aligned_imu);
    }
    if (!static_active) {
        std::cerr << "aligned CAN did not recover after continuous stationary dwell" << std::endl;
        return 1;
    }

    // CAN callbacks can run ahead of the serialized IMU worker. A future
    // sample must neither hide a valid historical zero nor release the hold.
    Localization queued_can_localization;
    LocalizationLockingTestPeer::EnableImuStaticHold(queued_can_localization);
    for (int index = 0; index <= 250; ++index) {
        queued_can_localization.ProcessWheelSpeed(400.0 + 0.01 * index,
                                                  index < 225 ? 0.0 : 0.5);
    }
    const auto observe_queued_imu = [&](double stamp) {
        lightning::NavState lio;
        lio.timestamp_ = stamp;
        lio.pose_is_ok_ = true;
        lio.lidar_odom_reliable_ = true;
        LocalizationLockingTestPeer::ObserveLio(queued_can_localization, lio);
        lightning::loc::LocalizationResult loc;
        loc.timestamp_ = stamp;
        loc.lidar_loc_valid_ = true;
        LocalizationLockingTestPeer::ObserveLidarLoc(queued_can_localization, loc);
        auto imu = std::make_shared<lightning::IMU>();
        imu->timestamp = stamp;
        const double vibration_sign =
            static_cast<long long>(std::llround(stamp * 100.0)) % 2 == 0 ? 1.0 : -1.0;
        imu->angular_velocity =
            vibration_sign * lightning::Vec3d(0.09, 0.01, -0.02);
        imu->linear_acceleration = lightning::Vec3d(0.0, 0.0, 9.81);
        return LocalizationLockingTestPeer::UpdateImuStaticState(queued_can_localization, imu);
    };
    for (int index = 0; index <= 220; ++index) {
        static_active = observe_queued_imu(400.0 + 0.01 * index);
    }
    if (!static_active) {
        std::cerr << "future CAN hid the valid stationary history" << std::endl;
        return 1;
    }
    for (int index = 221; index <= 224; ++index) {
        if (!observe_queued_imu(400.0 + 0.01 * index)) {
            std::cerr << "future moving CAN released the hold before its epoch" << std::endl;
            return 1;
        }
    }
    for (int index = 225; index <= 227; ++index) {
        static_active = observe_queued_imu(400.0 + 0.01 * index);
    }
    if (static_active) {
        std::cerr << "historical moving CAN did not release hold in three samples" << std::endl;
        return 1;
    }
    Localization future_zero_localization;
    LocalizationLockingTestPeer::EnableImuStaticHold(future_zero_localization);
    future_zero_localization.ProcessWheelSpeed(500.0, 0.5);
    future_zero_localization.ProcessWheelSpeed(501.1, 0.0);
    for (int index = 0; index <= 95; ++index) {
        const double stamp = 500.0 + 0.01 * index;
        lightning::NavState lio;
        lio.timestamp_ = stamp;
        lio.pose_is_ok_ = true;
        lio.lidar_odom_reliable_ = true;
        LocalizationLockingTestPeer::ObserveLio(future_zero_localization, lio);
        lightning::loc::LocalizationResult loc;
        loc.timestamp_ = stamp;
        loc.lidar_loc_valid_ = true;
        LocalizationLockingTestPeer::ObserveLidarLoc(future_zero_localization, loc);
        auto imu = std::make_shared<lightning::IMU>();
        imu->timestamp = stamp;
        imu->angular_velocity = lightning::Vec3d(0.09, 0.0, 0.0);
        imu->linear_acceleration = lightning::Vec3d(0.0, 0.0, 9.81);
        if (LocalizationLockingTestPeer::UpdateImuStaticState(future_zero_localization, imu)) {
            std::cerr << "future zero CAN incorrectly engaged static hold" << std::endl;
            return 1;
        }
    }
    Localization bounded_can;
    LocalizationLockingTestPeer::EnableImuStaticHold(bounded_can);
    bounded_can.ProcessWheelSpeed(600.0, 0.0);
    bounded_can.ProcessWheelSpeed(600.0, 0.5);
    bounded_can.ProcessWheelSpeed(599.9, 0.5);
    bounded_can.ProcessWheelSpeed(std::numeric_limits<double>::quiet_NaN(), 0.0);
    bounded_can.ProcessWheelSpeed(600.1, std::numeric_limits<double>::infinity());
    if (LocalizationLockingTestPeer::WheelHistorySize(bounded_can) != 1) {
        std::cerr << "invalid or nonmonotonic CAN changed history" << std::endl;
        return 1;
    }
    for (int i = 1; i <= 1000; ++i) bounded_can.ProcessWheelSpeed(600.0 + i * 0.001, 0.0);
    if (LocalizationLockingTestPeer::WheelHistorySize(bounded_can) > 512) {
        std::cerr << "CAN history sample bound exceeded" << std::endl;
        return 1;
    }
    bounded_can.ProcessWheelSpeed(604.0, 0.0);
    if (LocalizationLockingTestPeer::WheelHistorySize(bounded_can) != 1) {
        std::cerr << "CAN history age bound exceeded" << std::endl;
        return 1;
    }
    if (!StaticMotionRegressions()) {
        std::cerr << "static bias/pose/dwell/freshness regression failed" << std::endl;
        return 1;
    }
    return 0;
}
