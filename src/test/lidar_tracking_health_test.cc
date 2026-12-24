#include "core/localization/lidar_loc/lidar_loc.h"
#include "core/localization/lidar_loc/pclomp/voxel_grid_covariance_omp_impl.hpp"

#include <cstdlib>
#include <iostream>
#include <random>

namespace lightning::loc {
struct LidarLocRegressionAccess {
    static bool ConsumeReset(LidarLoc& loc, std::uint64_t generation, bool enabled = true,
                             bool tracking = true, bool ready = true) {
        loc.options_.reacquire_after_lio_reset_ = enabled;
        loc.loc_inited_ = tracking;
        loc.remote_ready_ = ready;
        ImplementEchoFrame frame;
        frame.integration_reset_generation = generation;
        frame.health_generation = generation + 11;
        frame.scan_interval = 3.4;
        return loc.ConsumeIntegrationReset(frame);
    }
    static auto Matcher(LidarLoc& loc) { return loc.pcl_ndt_; }
    static void SetTrackingBudget(LidarLoc& loc, bool initialized, int failures) {
        loc.loc_inited_ = initialized;
        loc.match_fail_count_ = failures;
        loc.compute_budget_.ndt_max_points = 1500;
        loc.compute_budget_.ndt_retry_max_points = 1000;
    }
    static bool RefreshMap(LidarLoc& loc) {
        loc.map_ = std::make_shared<TiledMap>();
        return loc.UpdateGlobalMap();
    }
    static void SetMap(LidarLoc& loc, const CloudPtr& cloud) {
        loc.current_lo_pose_set_ = true;
        loc.current_lo_pose_ = SE3();
        loc.last_lo_pose_set_ = true;
        loc.last_lo_pose_ = SE3();
        loc.last_abs_pose_ = SE3();
        loc.relocalization_static_map_ = cloud;
        loc.relocalization_map_min_ = Vec3d::Constant(-2.0);
        loc.relocalization_map_max_ = Vec3d::Constant(5.0);
        auto tree = std::make_unique<pcl::KdTreeFLANN<PointType>>();
        tree->setInputCloud(cloud);
        loc.relocalization_kdtrees_.push_back(std::move(tree));
    }
    static bool MapAgrees(LidarLoc& loc, const CloudPtr& scan, const SE3& pose) {
        return loc.EvaluateRelocalizationMapConsistency(scan, pose, 0, 0.75, 2000,
                                                       diagnostics::OverlapGate::kEnforce, diagnostics::MatchPhase::kTracking).passed;
    }
    static const char* MapReason(LidarLoc& loc, const CloudPtr& scan, const SE3& pose) {
        return loc.EvaluateRelocalizationMapConsistency(scan, pose, 0, 0.75, 2000,
                                                       diagnostics::OverlapGate::kEnforce, diagnostics::MatchPhase::kTracking).reason;
    }
    static bool RawOdomAgrees(LidarLoc& loc, const SE3& pose) {
        double delta = 0.0;
        return loc.CheckLidarOdomValid(pose, delta);
    }
    static SE3 LastPose(const LidarLoc& loc) { return loc.last_abs_pose_; }
};
}  // namespace lightning::loc

namespace {
void Require(bool condition, const char* message) {
    if (!condition) {
        std::cerr << "FAILED: " << message << '\n';
        std::exit(1);
    }
}

void TestRawMotionGuard() {
    using namespace lightning;
    loc::RawMotionGuard guard;
    double error = 0.;
    const SE3 raw(SO3(), Vec3d(36.653, 75.9111, 0.));
    const SE3 jumped(SO3(), Vec3d(37.6038, 75.8557, 0.));
    const SE3 moved(SO3(), Vec3d(.346, -.020, 0.));
    guard.BeginFrame(1.);
    guard.Accept(raw, SE3());
    for (int i = 1; i <= 8; ++i) {
        guard.BeginFrame(1. + .1 * i);
        Require(!guard.Consistent(jumped, moved, error) && error > .6,
                "a rejected jump cannot become the new map anchor");
    }
    Require(guard.Consistent(raw * moved, moved, error), "correct raw motion can recover");
    guard.BeginFrame(2.4);
    Require(guard.Consistent(jumped, moved, error), "do not compare across a sensor gap");
    const SE3 rotated(SO3::exp(Vec3d(0., 0., 1.57)), Vec3d(1., 2., 0.));
    guard.Accept(rotated * moved, moved);
    const SE3 reverse(SO3::exp(Vec3d(0., 0., .12)), Vec3d(-.7, .1, .01));
    guard.BeginFrame(2.5);
    Require(guard.Consistent(rotated * reverse, reverse, error) && error < 1e-9,
            "reverse motion and turns must use the correct map axes");
    guard.BeginFrame(2.4);
    Require(guard.Consistent(jumped, moved, error), "rewinding the clock clears the anchor");
    guard.Accept(raw, SE3());
    guard.Reset();
    Require(guard.Consistent(jumped, moved, error), "reset clears stale map constraints");
}
}

int main() {
    TestRawMotionGuard();
    using namespace lightning;
    using namespace lightning::loc;
    using Access = LidarLocRegressionAccess;
    LidarLoc loc;
    {
        LidarLoc probe;
        Require(!Access::ConsumeReset(probe, 0), "slow matching is not a front-end reset");
        Require(!Access::ConsumeReset(probe, 1, false), "disabled reset policy");
        Require(!Access::ConsumeReset(probe, 2, true, false), "do not restart an ongoing initialization");
        Require(!Access::ConsumeReset(probe, 2), "already consumed during initialization");
        Require(!Access::ConsumeReset(probe, 3, true, true, false), "no recovery backend");
        Require(Access::ConsumeReset(probe, 5), "recover even if intervening frames were dropped");
        Require(!Access::ConsumeReset(probe, 5), "one request per integration reset");
        Require(!Access::ConsumeReset(probe, 4), "older frames must not rearm detection");
        Require(Access::ConsumeReset(probe, 6), "next real discontinuity triggers recovery");
        probe.RequestGlobalRelocalization();
        Require(!probe.LocInited(), "stale map prior must not remain in tracking");
    }
    Require(Access::RefreshMap(loc), "refresh tracking map matcher");
    auto ndt = Access::Matcher(loc);
    Require(ndt->getMaximumIterations() == 20, "map refresh retains the 20-iteration tracking budget");
    Require(std::abs(ndt->getTransformationEpsilon() - 0.01) < 1e-9,
            "map refresh retains the tracking convergence tolerance");
    Require(std::abs(ndt->getOulierRatio() - 0.45) < 1e-9,
            "map refresh retains the NDT score normalization");
    ndt->setNumThreads(1);
    CloudPtr map(new PointCloudType);
    std::mt19937 rng(20260925);
    std::normal_distribution<float> noise(0.0f, 0.09f);
    for (int x = 0; x < 4; ++x) {
        for (int y = 0; y < 4; ++y) {
            for (int z = 0; z < 3; ++z) {
                for (int n = 0; n < 40; ++n) {
                    PointType point{};
                    // This implementation rounds voxel keys: integer locations
                    // are cell centers, while half-integers are boundaries.
                    point.x = x + noise(rng);
                    point.y = y + noise(rng);
                    point.z = z + noise(rng);
                    point.data[3] = 1.0f;
                    map->push_back(point);
                }
            }
        }
    }
    ndt->AddTarget(map);
    ndt->ComputeTargetGrids();
    ndt->setInputSource(map);
    ndt->setMaximumIterations(1);
    PointCloudType output;
    Eigen::Matrix4f guess = Eigen::Matrix4f::Identity();
    // Start within this narrow synthetic Gaussian's convergence basin, while
    // still requiring more than one 0.1 m step to recover the map pose.
    guess(0, 3) = 0.12f;
    ndt->align(output, guess);
    Require(ndt->getFinalNumIteration() == 1, "NDT respects its actual iteration budget");
    Require(!ndt->hasConverged(), "iteration exhaustion is not convergence");
    CloudPtr aligned(new PointCloudType);
    SE3 candidate(SO3(), Vec3d(.12, 0, 0));
    double confidence = 0;
    Require(!loc.Localize(candidate, confidence, map, aligned), "actual Localize rejects exhausted NDT budget");
    auto stats = loc.GetLastMatchStats();
    Require(stats.ndt_metrics_available && !stats.ndt_converged && stats.NdtBudgetExhausted() &&
            stats.ndt_max_iterations == 1 && stats.iterations == 1 &&
            stats.ndt_transform_finite && stats.ndt_confidence_finite &&
            std::string(stats.registration_reason) == "ndt_not_converged",
            "Localize retains its measured rejection instead of inferring from an iteration count");
    ndt->setMaximumIterations(20);
    ndt->align(output, guess);
    Require(ndt->hasConverged(), "a sufficient iteration budget converges on the same scan");
    candidate = SE3(SO3(), Vec3d(.12, 0, 0));
    Require(loc.Localize(candidate, confidence, map, aligned), "Localize accepts the same scan with sufficient budget");
    stats = loc.GetLastMatchStats();
    Require(stats.ndt_converged && !stats.NdtBudgetExhausted() && stats.ndt_max_iterations == 20 &&
            std::abs(stats.ndt_epsilon - .01) < 1e-9 &&
            std::abs(stats.min_confidence - .1) < 1e-6,
            "diagnostics retain actual convergence and acceptance thresholds");
    std::cout << "NDT regression: iterations=" << ndt->getFinalNumIteration()
              << " translation=" << ndt->getFinalTransformation().block<3, 1>(0, 3).transpose()
              << " score=" << ndt->getTransformationProbability() << std::endl;
    Require(ndt->getFinalTransformation().block<3, 1>(0, 3).norm() < 0.05,
            "converged registration recovers the map pose");

    ndt->setOulierRatio(std::numeric_limits<double>::quiet_NaN());
    Require(!loc.Localize(candidate, confidence, map, aligned), "数值异常必须拒绝配准");
    stats = loc.GetLastMatchStats();
    Require(stats.ndt_numerical_failure && !stats.ndt_converged && !stats.NdtBudgetExhausted() &&
            std::string(stats.registration_reason) == "ndt_numerical_failure", "数值异常未正确传递到定位拒绝原因");
    stats.iterations = stats.ndt_max_iterations;
    Require(!stats.NdtBudgetExhausted(), "最后一次迭代的数值异常不能进入预算耗尽容忍");
    ndt->setOulierRatio(.45);
    candidate = SE3(SO3(), Vec3d(.12, 0, 0));
    Require(loc.Localize(candidate, confidence, map, aligned) && !loc.GetLastMatchStats().ndt_numerical_failure,
            "新的正常配准应清除数值异常标记");

    Access::SetMap(loc, map);
    Require(Access::MapAgrees(loc, map, SE3()), "whole-scan map validation accepts correct alignment");
    Require(std::string(Access::MapReason(loc, map, SE3())) == "accepted", "accepted map reason");
    Require(std::string(Access::MapReason(loc, CloudPtr(), SE3())) == "map_scan_unavailable",
            "missing map-check evidence is not mislabeled as low overlap");
    Require(std::string(Access::MapReason(loc, map, SE3(SO3(), Vec3d(40, 0, 0)))) == "map_bounds",
            "map bounds rejection reason is specific");
    Require(std::string(Access::MapReason(loc, map, SE3(SO3(), Vec3d(0, 0, 20)))) == "map_overlap",
            "overlap rejection remains separate from XY bounds");
    Require(!Access::MapAgrees(loc, map, SE3(SO3(), Vec3d(40.0, 0.0, 0.0))),
            "whole-scan map validation rejects a 40 m displaced pose independently of NDT score");
    Require(!Access::RawOdomAgrees(loc, SE3(SO3(), Vec3d(2.0, 0.0, 0.0))),
            "raw 2 m correction is rejected before smoothing can turn it into 0.2 m");
    Require(Access::LastPose(loc).translation().norm() == 0.0,
            "rejected raw registration does not contaminate the next pose prior");
    // 实际读取 NDT 输入，确认调档/重试只裁剪匹配副本，后续全局初始化不沿用跟踪上限。
    const auto full_size = map->size();
    const auto check_input = [&](bool initialized, int failures, std::size_t degraded, std::size_t expected) {
        Access::SetTrackingBudget(loc, initialized, failures);
        candidate = SE3();
        loc.Localize(candidate, confidence, map, aligned, false, nullptr, degraded);
        Require(ndt->getInputSource()->size() == expected && map->size() == full_size,
                "NDT 限点未生效或原始点云被修改");
    };
    check_input(true, 0, 0, 1500);
    check_input(true, 1, 0, 1000);
    check_input(true, 2, 800, 800);
    check_input(true, 0, 1200, 1200);
    check_input(true, 0, 0, 1500);
    check_input(false, 3, 800, full_size);
    std::cout << "lidar tracking health regression tests passed\n";
}
