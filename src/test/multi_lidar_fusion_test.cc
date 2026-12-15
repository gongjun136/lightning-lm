#include "core/lio/multi_lidar_fusion.h"
#include "core/lightning_math.hpp"

#include <cmath>
#include <array>
#include <limits>
#include <cstdlib>
#include <iostream>

namespace {

using lightning::CloudPtr;
using lightning::AdaptiveLidarLoadController;
using lightning::AdaptiveLidarSelection;
using lightning::FusedLidarFrame;
using lightning::Mat3d;
using lightning::MultiLidarConfig;
using lightning::MultiLidarFrameAssembler;
using lightning::MultiLidarSensorConfig;
using lightning::PointCloudType;
using lightning::PointType;
using lightning::SelfPointFilterConfig;
using lightning::Vec3d;

void Require(bool condition, const char* message) {
    if (!condition) {
        std::cerr << "FAILED: " << message << std::endl;
        std::exit(1);
    }
}

CloudPtr MakeCloud(double x, double time_ms = 99.0, std::uint8_t tag = 0) {
    CloudPtr cloud(new PointCloudType);
    PointType point;
    point.x = x;
    point.y = 0.0;
    point.z = 0.0;
    point.intensity = 1.0;
    point.time = time_ms;
    point.tag = tag;
    cloud->push_back(point);
    return cloud;
}

MultiLidarConfig MakeConfig() {
    MultiLidarConfig config;
    config.enabled = true;
    config.primary_lidar_id = 0;
    config.frame_period = 0.1;
    config.match_tolerance = 0.002;
    config.reorder_window = 0.5;
    config.min_lidars = 1;
    for (int id = 0; id < 4; ++id) {
        MultiLidarSensorConfig sensor;
        sensor.id = id;
        sensor.lidar_topic = "/lidar" + std::to_string(id);
        sensor.imu_topic = "/imu" + std::to_string(id);
        sensor.t_lidar_to_primary = Vec3d(id, 0.0, 0.0);
        config.lidars.push_back(sensor);
    }
    return config;
}

void TestCompleteFrameAndTransform() {
    MultiLidarFrameAssembler assembler(MakeConfig());
    const std::array<std::uint8_t, 4> tags{0x00, 0x01, 0x04, 0xD9};
    Require(assembler.AddCloud(0, 100.0000, MakeCloud(1.0, 99.0, tags[0])), "add lidar0");
    Require(assembler.AddCloud(1, 100.0004, MakeCloud(1.0, 99.0, tags[1])), "add lidar1");
    Require(assembler.AddCloud(2, 100.0002, MakeCloud(1.0, 99.0, tags[2])), "add lidar2");
    Require(assembler.AddCloud(3, 100.0001, MakeCloud(1.0, 99.0, tags[3])), "add lidar3");
    FusedLidarFrame frame;
    Require(assembler.PopReady(frame), "complete frame is ready");
    Require(frame.cloud->size() == 4, "complete frame has four points");
    Require(!frame.stats.partial, "complete frame is not partial");
    for (const auto& point : frame.cloud->points) {
        Require(std::abs(point.x - (1.0 + point.lidar_id)) < 1e-6, "point transformed to primary");
        Require(point.tag == tags[point.lidar_id], "fusion and time sorting preserve each source tag");
    }
    Require(std::abs(frame.stats.end_time - 100.0994) < 1e-6, "end timestamp includes header offset");
}

void TestThreeCycleLateFrameIsNotPrematurelyReleased() {
    MultiLidarFrameAssembler assembler(MakeConfig());
    for (int id = 0; id < 3; ++id) assembler.AddCloud(id, 200.0, MakeCloud(id));
    for (int cycle = 1; cycle <= 3; ++cycle) {
        for (int id = 0; id < 4; ++id) assembler.AddCloud(id, 200.0 + 0.1 * cycle, MakeCloud(id));
    }
    FusedLidarFrame frame;
    Require(!assembler.PopReady(frame), "old partial frame waits inside reorder window");
    Require(assembler.AddCloud(3, 200.0003, MakeCloud(3)), "late lidar is accepted");
    Require(assembler.PopReady(frame), "completed old frame is released first");
    Require(!frame.stats.partial && std::abs(frame.stats.begin_time - 200.0) < 1e-6,
            "late frame remains complete and ordered");
}

void TestTimeoutDegradeAndRecovery() {
    MultiLidarFrameAssembler assembler(MakeConfig());
    for (int id = 0; id < 3; ++id) assembler.AddCloud(id, 300.0, MakeCloud(id));
    for (int cycle = 1; cycle <= 6; ++cycle) {
        for (int id = 0; id < 4; ++id) assembler.AddCloud(id, 300.0 + 0.1 * cycle, MakeCloud(id));
    }
    FusedLidarFrame frame;
    Require(assembler.PopReady(frame), "expired partial frame is released");
    Require(frame.stats.partial && frame.stats.missing_lidar_ids.size() == 1 &&
                frame.stats.missing_lidar_ids.front() == 3,
            "missing lidar is recorded");
    Require(assembler.PopReady(frame), "next complete frame follows partial");
    Require(!frame.stats.partial, "recovered full frame is complete");
    Require(!assembler.AddCloud(3, 300.0002, MakeCloud(3)), "late point for emitted bucket is dropped");
    Require(assembler.LateDropCount() == 1, "late drop is counted");
}

void TestFlushAndDuplicate() {
    MultiLidarFrameAssembler assembler(MakeConfig());
    Require(assembler.AddCloud(0, 400.0, MakeCloud(0)), "first cloud accepted");
    Require(!assembler.AddCloud(0, 400.0001, MakeCloud(0)), "duplicate sensor frame rejected");
    Require(assembler.DuplicateDropCount() == 1, "duplicate is counted");
    assembler.Flush();
    FusedLidarFrame frame;
    Require(assembler.PopReady(frame), "EOF flush emits partial frame");
    Require(frame.stats.partial && frame.cloud->size() == 1, "flushed frame content");
}

void TestPairwiseToleranceAndCommonPhaseDrift() {
    MultiLidarFrameAssembler assembler(MakeConfig());
    Require(assembler.AddCloud(0, 500.0030, MakeCloud(0)), "common phase drift anchor accepted");
    Require(assembler.AddCloud(1, 500.0049, MakeCloud(1)), "spread below tolerance accepted");
    Require(!assembler.AddCloud(2, 500.0051, MakeCloud(2)), "spread above tolerance rejected");
    Require(assembler.ToleranceDropCount() == 1, "tolerance rejection is counted");
    Require(assembler.AddCloud(2, 500.0040, MakeCloud(2)), "replacement inside tolerance accepted");
    Require(assembler.AddCloud(3, 500.0035, MakeCloud(3)), "complete drifted group accepted");
    FusedLidarFrame frame;
    Require(assembler.PopReady(frame), "drifted complete group is emitted");
    Require(!frame.stats.partial, "drifted group remains complete");
    Require(std::abs(lightning::math::ToSec(frame.cloud->header.stamp) - frame.stats.begin_time) < 1e-9,
            "PCL header uses nanoseconds expected by math::ToSec");
}

void TestDownsampleKeepsRealIds() {
    CloudPtr cloud(new PointCloudType);
    auto a = MakeCloud(0.01)->front();
    auto b = MakeCloud(0.02)->front();
    a.lidar_id = 0;
    b.lidar_id = 3;
    a.tag = 0x01;
    b.tag = 0x08;
    cloud->push_back(a);
    cloud->push_back(b);
    const auto filtered = lightning::DownsamplePreservingSource(cloud, 1.0);
    Require(filtered->size() == 1, "same voxel has one representative");
    Require(filtered->front().lidar_id == 0 || filtered->front().lidar_id == 3, "source id is not averaged");
    Require(filtered->front().tag == (filtered->front().lidar_id == 0 ? a.tag : b.tag),
            "voxel representative keeps its original tag without averaging");
}

void TestBodyAlignedSelfPointFilter() {
    const YAML::Node root = YAML::Load(R"(
self_point_filter:
  enabled: true
  front: 4.2218
  back: 4.4582
  left: 1.543
  right: 1.543
  bottom: 3.577
  top: 0.05
  padding: 0.10
)");
    SelfPointFilterConfig config;
    std::string error;
    Require(lightning::LoadSelfPointFilterConfig(root, config, &error), "load self-point filter");
    Require((config.min_body - Vec3d(-4.5582, -1.643, -3.677)).norm() < 1e-9,
            "padding expands negative box faces");
    Require((config.max_body - Vec3d(4.3218, 1.643, 0.15)).norm() < 1e-9,
            "padding expands positive box faces");

    PointCloudType cloud;
    PointType inside;
    inside.x = 1.0F;
    inside.y = 0.0F;
    inside.z = 0.0F;
    inside.lidar_id = 2;
    inside.time = 12.0;
    cloud.push_back(inside);
    PointType outside = inside;
    outside.x = 5.0F;
    outside.lidar_id = 3;
    cloud.push_back(outside);

    const double half_pi = 0.5 * std::acos(-1.0);
    const Mat3d R_primary_to_body =
        Eigen::AngleAxisd(half_pi, Vec3d::UnitZ()).toRotationMatrix();
    const std::size_t removed = lightning::FilterSelfPoints(cloud, config, R_primary_to_body);
    Require(removed == 1, "point inside rotated body box is removed");
    Require(cloud.size() == 1 && cloud.front().lidar_id == 3,
            "point outside body box and source id are preserved");

    const YAML::Node export_root = YAML::Load(R"(
map_export:
  self_point_filter:
    enabled: true
    min_body: [1.5, -4.8, -0.75]
    max_body: [5.4, 4.8, 1.0]
    padding: 0.10
)");
    SelfPointFilterConfig export_config;
    Require(lightning::LoadSelfPointFilterConfig(
                export_root["map_export"], export_config, &error),
            "load explicit map-export self-point filter");
    Require((export_config.min_body - Vec3d(1.4, -4.9, -0.85)).norm() < 1e-9,
            "explicit export minimum is padded");
    Require((export_config.max_body - Vec3d(5.5, 4.9, 1.1)).norm() < 1e-9,
            "explicit export maximum is padded");
}

lightning::MultiLidarFrameStats MakeFrameStats(std::vector<int> ids) {
    lightning::MultiLidarFrameStats stats;
    stats.present_lidar_ids = std::move(ids);
    for (const int id : stats.present_lidar_ids) {
        stats.points_by_lidar[id] = 1000 - static_cast<std::size_t>(id) * 100;
    }
    return stats;
}

void TestAdaptiveLoadOrderAndQualityGate() {
    MultiLidarConfig config = MakeConfig();
    auto& load = config.adaptive_load;
    load.enabled = true;
    load.tracking_min_lidars = 3;
    load.relocalization_min_lidars = 3;
    load.cloud_publish_min_lidars = 3;
    load.degrade_consecutive_frames = 2;
    load.recover_consecutive_frames = 3;
    load.point_strides = {1, 2, 3};

    AdaptiveLidarLoadController controller;
    controller.Reset(config);
    controller.SetLocalizationGood(true);
    const auto full = MakeFrameStats({0, 1, 2, 3});
    auto selection = controller.Select(full);
    Require(selection.lidar_ids.size() == 4 && selection.point_stride == 1,
            "healthy baseline uses every lidar and point");

    controller.Observe(0.17, 0.21, true);
    controller.Observe(0.17, 0.21, true);
    selection = controller.Select(full);
    Require(selection.lidar_ids.size() == 4 && selection.point_stride == 2,
            "first overload step increases point stride before removing lidar");
    controller.Observe(0.17, 0.21, true);
    controller.Observe(0.17, 0.21, true);
    selection = controller.Select(full);
    Require(selection.lidar_ids.size() == 4 && selection.point_stride == 3,
            "second overload step keeps every lidar with stronger sampling");
    controller.Observe(0.17, 0.21, true);
    controller.Observe(0.17, 0.21, true);
    selection = controller.Select(full);
    Require(selection.lidar_ids.size() == 3 && selection.lidar_ids.front() == 0,
            "only after point reduction does overload remove a secondary lidar");

    controller.Observe(0.05, 0.05, false);
    controller.Observe(0.05, 0.05, false);
    Require(controller.DegradationStep() == 2,
            "bad tracking restores data instead of degrading further");

    for (int i = 0; i < 8; ++i) {
        controller.Observe(0.17, 0.21, true);
    }
    Require(controller.TargetLidarCount() == 3,
            "sustained overload never reduces localization below three lidars");
    controller.SetLocalizationGood(false);
    Require(controller.TargetLidarCount() == 3,
            "initialization and relocalization clamp the minimum lidar count");
}

void TestAdaptiveCloudPublicationAndPointSelection() {
    MultiLidarConfig config = MakeConfig();
    config.adaptive_load.enabled = true;
    config.adaptive_load.relocalization_min_lidars = 3;
    config.adaptive_load.cloud_publish_min_lidars = 3;
    AdaptiveLidarLoadController controller;
    controller.Reset(config);
    Require(controller.CanPublishCloud(MakeFrameStats({0, 1, 2})),
            "three-lidar cloud containing primary is publishable");
    Require(!controller.CanPublishCloud(MakeFrameStats({1, 2, 3})),
            "cloud without primary is suppressed");
    Require(!controller.CanPublishCloud(MakeFrameStats({0, 1})),
            "cloud below publication minimum is suppressed");
    Require(controller.IsHardStale(0.31) && !controller.IsHardStale(0.29),
            "hard stale deadline is explicit");

    CloudPtr cloud(new PointCloudType);
    for (int id = 0; id < 3; ++id) {
        for (int i = 0; i < 4; ++i) {
            auto point = MakeCloud(static_cast<double>(i))->front();
            point.lidar_id = static_cast<std::uint8_t>(id);
            cloud->push_back(point);
        }
    }
    AdaptiveLidarSelection selection;
    selection.lidar_ids = {0, 2};
    selection.point_stride = 2;
    const auto selected = lightning::SelectLidarPoints(cloud, selection);
    Require(selected->size() == 4, "stride is applied independently to each selected lidar");
    for (const auto& point : selected->points) {
        Require(point.lidar_id == 0 || point.lidar_id == 2, "unselected lidar points are excluded");
    }
}

void TestSpatialBudgetAndRecovery() {
    CloudPtr cloud(new PointCloudType);
    cloud->header.stamp = 123456789;
    for (int id = 0; id < 3; ++id) {
        for (int i = 0; i < 800; ++i) {
            auto point = MakeCloud(1.0)->front();
            const double angle = (i % 8 + 0.5) * M_PI / 4.0 - M_PI;
            const double radius = i % 2 == 0 ? 5.0 : 20.0;
            point.x = radius * std::cos(angle);
            point.y = radius * std::sin(angle);
            point.z = i % 3 == 0 ? 1.0 : -1.0;
            point.lidar_id = id;
            point.time = cloud->size();
            cloud->push_back(point);
        }
    }
    auto invalid = cloud->front();
    invalid.x = std::numeric_limits<float>::quiet_NaN();
    cloud->push_back(invalid);
    const auto capped = lightning::SampleSpatiallyBalanced(cloud, 300);
    const auto repeat = lightning::SampleSpatiallyBalanced(cloud, 300);
    Require(capped->size() == 300 && cloud->size() == 2401, "hard cap without input mutation");
    Require(capped->header.stamp == cloud->header.stamp, "frame identity retained");
    std::array<int, 3> sources{};
    double last_time = -1;
    for (std::size_t i = 0; i < capped->size(); ++i) {
        const auto& p = capped->points[i];
        Require(std::isfinite(p.x) && p.time > last_time, "finite real points in input order");
        Require(p.time == repeat->points[i].time, "repeatable spatial sample");
        last_time = p.time;
        ++sources[p.lidar_id];
    }
    Require(sources[0] >= 90 && sources[1] >= 90 && sources[2] >= 90,
            "all sources retain coverage despite ordering by source");
    Require(lightning::SampleSpatiallyBalanced(cloud, 0) == cloud,
            "zero cap has no allocation or behavior change");
    Require(lightning::SampleSpatiallyBalanced(cloud, 5000) == cloud,
            "small clouds are preserved");
    CloudPtr unequal(new PointCloudType);
    for (int i = 0; i < 1000; ++i) {
        auto p = MakeCloud(5.0)->front();
        p.lidar_id = i < 900 ? 0 : 1;
        p.time = i;
        unequal->push_back(p);
    }
    const auto proportional = lightning::SampleSpatiallyBalanced(unequal, 100, true);
    int primary_count = 0;
    for (const auto& p : proportional->points) primary_count += p.lidar_id == 0;
    Require(proportional->size() == 100 && primary_count == 90,
            "NDT sampling preserves source density instead of reweighting the objective");
    auto sparse = MakeCloud(6.0)->front();
    sparse.lidar_id = 2;
    unequal->push_back(sparse);
    const auto with_sparse = lightning::SampleSpatiallyBalanced(unequal, 100, true);
    std::array<int, 3> kept{};
    for (const auto& p : with_sparse->points) ++kept.at(p.lidar_id);
    Require(with_sparse->size() == 100 && kept[0] == 89 && kept[1] == 10 && kept[2] == 1,
            "降载后保留稀疏的有效来源且总点数不增加");

    MultiLidarConfig config = MakeConfig();
    config.lidars.resize(3);
    auto& load = config.adaptive_load;
    load.enabled = true;
    load.tracking_min_lidars = 2;
    load.relocalization_min_lidars = 3;
    load.tracking_lidar_count = 2;
    load.rotate_secondary_lidars = true;
    load.point_strides = {1, 1, 1};
    load.lio_point_budgets = {2200, 1800, 1500};
    load.predictive = true;
    load.target_latency_sec = 0.09;
    load.recover_consecutive_frames = 50;
    AdaptiveLidarLoadController controller;
    controller.Reset(config);
    const auto stats = MakeFrameStats({0, 1, 2});
    auto selection = controller.Select(stats);
    Require(selection.lidar_ids.size() == 3 && selection.max_points == 0,
            "initialization retains all sources and points");
    controller.SetLocalizationGood(true);
    controller.Observe(0.04, 0.0, true);
    auto first = controller.Select(stats);
    auto second = controller.Select(stats);
    Require(first.lidar_ids == std::vector<int>({0, 1}) &&
                second.lidar_ids == std::vector<int>({0, 2}), "front stays, sides alternate fairly");
    Require(first.max_points == 2200 && first.point_stride == 1, "budget replaces striding");
    selection = controller.Select(stats, 0.06);
    Require(selection.max_points == 1800, "predicted completion degrades before matching");
    controller.Observe(0.2, 0.1, false);
    selection = controller.Select(stats);
    Require(selection.lidar_ids.size() == 3 && selection.max_points == 0,
            "poor LIO quality restores full data immediately even during overload");
    controller.Observe(0.04, 0.0, true);
    controller.SetLocalizationGood(false);
    selection = controller.Select(stats);
    Require(selection.lidar_ids.size() == 3 && selection.max_points == 0,
            "map localization loss restores full observations");

    // 启用恢复预算只限制前端降采样输出，不裁剪地图匹配输入或丢弃任何雷达。
    load.recovery_lio_point_budget = 2200;
    controller.Reset(config);
    selection = controller.Select(stats);
    Require(selection.lidar_ids == std::vector<int>({0, 1, 2}) &&
                selection.max_points == 2200 && selection.point_stride == 1,
            "recovery cap retains every available lidar during initialization");
    const auto query = lightning::SelectLidarPoints(cloud, selection);
    const auto frontend = lightning::SampleSpatiallyBalanced(query, selection.max_points);
    Require(query->size() == cloud->size() && frontend->size() == 2200 && query != frontend,
            "frontend cap leaves the full query input intact");
    std::array<int, 3> recovery_sources{};
    for (const auto& p : frontend->points) ++recovery_sources[p.lidar_id];
    Require(recovery_sources[0] > 0 && recovery_sources[1] > 0 && recovery_sources[2] > 0,
            "recovery sampling keeps all three sources");
    controller.SetLocalizationGood(true);
    controller.Observe(0.04, 0.0, true);
    Require(controller.Select(stats).max_points == 2200, "healthy budget unchanged");
    controller.Select(stats, 0.06);
    controller.Observe(0.2, 0.1, false);
    Require(controller.Select(stats).max_points == 2200 && controller.Select(stats).lidar_ids.size() == 3,
            "unhealthy recovery uses its bounded budget and all sources");
    controller.Observe(0.04, 0.0, true);
    controller.SetLocalizationGood(false);
    Require(controller.Select(stats).max_points == 2200, "map loss uses the recovery budget");
}

void TestThreeLidarSourceValidity() {
    auto config = MakeConfig();
    config.lidars.resize(3);
    auto& load = config.adaptive_load;
    load.enabled = true;
    load.tracking_lidar_count = 3;
    load.tracking_min_lidars = load.relocalization_min_lidars = 1;
    load.cloud_publish_min_lidars = 3;
    load.point_strides = {1, 1, 1};
    load.lio_point_budgets = {1500, 1200, 1000};
    load.ndt_degraded_point_budgets = {2500, 2000};
    AdaptiveLidarLoadController controller;
    controller.Reset(config);
    controller.SetLocalizationGood(true);
    for (int n = 0; n < 90; ++n) controller.Observe(0.18, 0.21, true);
    MultiLidarFrameAssembler assembler(config);
    FusedLidarFrame frame;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    Require(!assembler.AddCloud(2, 100., CloudPtr(new PointCloudType)) &&
                !assembler.AddCloud(2, 100., MakeCloud(nan)) &&
                !assembler.AddCloud(2, 100., MakeCloud(2., nan)) &&
                !assembler.AddCloud(2, nan, MakeCloud(2.)) && assembler.InvalidDropCount() == 4,
            "空源、无有效点和非有限时间戳均计入无效输入");
    auto mixed = MakeCloud(1.);
    mixed->push_back(MakeCloud(nan)->front());
    mixed->push_back(MakeCloud(3., std::numeric_limits<double>::infinity())->front());
    Require(assembler.AddCloud(0, 100., MakeCloud(0.)) && assembler.AddCloud(1, 100., mixed),
            "保留混合源内的有效点");
    assembler.Flush();
    Require(assembler.PopReady(frame) && frame.stats.partial &&
                frame.stats.missing_lidar_ids == std::vector<int>({2}) &&
                frame.stats.points_by_lidar.at(2) == 0 && frame.stats.points_by_lidar.at(1) == 1 &&
                frame.cloud->size() == 2 && frame.stats.merged_points == 2 && mixed->size() == 3,
            "无效源按缺失处理，混合坏点不进入融合与统计，原始输入保持不变");
    const auto pair = controller.Select(frame.stats);
    Require(pair.lidar_ids == std::vector<int>({0, 1}) && !controller.CanPublishCloud(frame.stats) &&
                pair.max_points == 1000 && pair.ndt_max_points == 2000,
            "只用两路有效源校正，不发布残缺云");

    Require(assembler.AddCloud(2, 100.11, MakeCloud(2.)) &&
                assembler.AddCloud(0, 100.10, MakeCloud(0.)) &&
                assembler.AddCloud(1, 100.101, MakeCloud(1.)) &&
                assembler.ToleranceDropCount() == 1,
            "先到的错时侧雷达不能挤掉主雷达");
    assembler.Flush();
    Require(assembler.PopReady(frame) && frame.stats.missing_lidar_ids == std::vector<int>({2}) &&
                controller.Select(frame.stats).lidar_ids == std::vector<int>({0, 1}),
            "错时源不参与校正");
    Require(assembler.AddCloud(0, 100.2, MakeCloud(0.)) &&
                !assembler.AddCloud(1, 100.2, MakeCloud(nan)) &&
                assembler.AddCloud(1, 100.2, MakeCloud(1.)) &&
                assembler.AddCloud(2, 100.2, MakeCloud(2.)) && assembler.PopReady(frame),
            "异常不会占用有效重传位置，侧雷达恢复后立即重新加入");
    auto all = controller.Select(frame.stats);
    Require(all.lidar_ids == std::vector<int>({0, 1, 2}) && all.ndt_max_points == 2000 &&
                frame.cloud->size() == 3 && controller.CanPublishCloud(frame.stats),
            "持续超载的最低点数档仍使用完整三路并恢复发布");
    Require(!assembler.AddCloud(0, 100.3, MakeCloud(nan)) &&
                assembler.AddCloud(1, 100.3, MakeCloud(1.)) &&
                assembler.AddCloud(2, 100.3, MakeCloud(2.)), "主雷达无有效点");
    assembler.Flush();
    Require(assembler.PopReady(frame) && controller.Select(frame.stats).lidar_ids.empty() &&
                !controller.CanPublishCloud(frame.stats), "主雷达不可用时禁止纯侧雷达校正");
    Require(assembler.AddCloud(1, 100.410, MakeCloud(1.)) &&
                assembler.AddCloud(2, 100.401, MakeCloud(2.)) &&
                assembler.AddCloud(0, 100.400, MakeCloud(0.)), "主雷达最后到达");
    assembler.Flush();
    Require(assembler.PopReady(frame) && frame.stats.present_lidar_ids == std::vector<int>({0, 2}) &&
                controller.Select(frame.stats).lidar_ids == std::vector<int>({0, 2}),
            "主雷达最后到达时保留同步的副雷达");
    Require(assembler.AddCloud(1, 100.510, MakeCloud(1.)) &&
                assembler.AddCloud(2, 100.501, MakeCloud(2.)), "副雷达超差时等待主雷达");
    assembler.Flush();
    Require(assembler.PopReady(frame) && frame.cloud->size() == 1 &&
                controller.Select(frame.stats).lidar_ids.empty(), "无主雷达超时也不能融合超差来源");
}

void TestTrackingMatchLoadFeedback() {
    auto config = MakeConfig();
    config.lidars.resize(3);
    auto& load = config.adaptive_load;
    load.enabled = load.predictive = true;
    load.tracking_lidar_count = 3;
    load.lio_point_budgets = {1500, 1200, 1000};
    load.ndt_degraded_point_budgets = {2500, 2000};
    load.target_latency_sec = 0.09;
    load.degrade_consecutive_frames = 1;
    load.recover_consecutive_frames = 2;
    AdaptiveLidarLoadController controller;
    controller.Reset(config);
    controller.SetLocalizationGood(true);
    const auto full = MakeFrameStats({0, 1, 2});
    controller.RecordTrackingMatchTime(0.12);
    controller.RecordTrackingMatchTime(0.01);
    controller.Observe(0.01, 0.01, true);
    auto selected = controller.Select(full, 0.01);
    Require(selected.degradation_step == 1 && selected.ndt_max_points == 2500 &&
                selected.lidar_ids.size() == 3,
            "采用最慢一次 NDT 耗时降载一档，前端预测不重复降载");
    controller.Observe(0.01, 0.01, true);
    Require(controller.DegradationStep() == 1, "慢匹配只消费一次");
    controller.RecordTrackingMatchTime(0.06);
    controller.Observe(0.01, 0.01, true);
    Require(controller.DegradationStep() == 1, "匹配未恢复至低负载时不升级");
    for (int i = 0; i < 2; ++i) {
        controller.RecordTrackingMatchTime(std::numeric_limits<double>::quiet_NaN());
        controller.RecordTrackingMatchTime(std::numeric_limits<double>::infinity());
        controller.RecordTrackingMatchTime(-1.);
        controller.Observe(0.01, 0.01, true);
    }
    Require(controller.Select(full).ndt_max_points == 0, "无效反馈不影响连续轻载恢复");
    controller.RecordTrackingMatchTime(1.);
    controller.Reset(config);
    controller.SetLocalizationGood(true);
    controller.Observe(0.01, 0.01, true);
    Require(controller.DegradationStep() == 0, "重置清空上轮反馈");
    load.ndt_degraded_point_budgets.clear();
    controller.Reset(config);
    controller.SetLocalizationGood(true);
    controller.RecordTrackingMatchTime(1.);
    controller.Observe(0.01, 0.01, true);
    Require(controller.DegradationStep() == 0, "未配置 NDT 档位时忽略匹配耗时");
}

void TestFormalSanyAdaptiveConfigs() {
    const YAML::Node base = YAML::LoadFile(std::string(ROOT_DIR) + "config/sany/localization.yaml");
    const YAML::Node registry = YAML::LoadFile(std::string(ROOT_DIR) + "config/sany/calibrations.yaml");
    MultiLidarConfig unresolved;
    std::string error;
    Require(!lightning::LoadMultiLidarConfig(base, unresolved, &error),
            "shared template cannot start before vehicle calibration resolution");
    for (const auto& vehicle : registry["vehicles"]) {
        for (const int count : {3, 4}) {
            YAML::Node root = YAML::Clone(base);
            root.remove("sany_vehicle_config");
            auto multi = root["multi_lidar"];
            multi["extrinsics"] = YAML::Clone(vehicle.second["extrinsics"]);
            if (count == 3) {
                multi["topics"].remove("lidar_3");
                multi["topics"].remove("imu_3");
                multi["extrinsics"].remove("lidar3");
            }
            multi["adaptive_load"]["cloud_publish_min_lidars"] = count;
            MultiLidarConfig config;
            Require(lightning::LoadMultiLidarConfig(root, config, &error),
                    "both vehicle calibrations parse with either active layout");
            Require(config.lidars.size() == static_cast<std::size_t>(count) &&
                        config.min_lidars == 1 && config.reorder_window == 0.1 &&
                        config.match_tolerance == 0.02 &&
                        config.adaptive_load.tracking_min_lidars == 1 &&
                        config.adaptive_load.relocalization_min_lidars == 1 &&
                        config.adaptive_load.tracking_lidar_count == 3,
                    "健康跟踪优先三路，缺侧雷达时允许仅主雷达校正");
            Require(config.adaptive_load.lio_point_budgets == std::vector<int>({1500, 1200, 1000}),
                    "共享配置的 LIO 点数预算应为 1500/1200/1000");
            Require(config.adaptive_load.recovery_lio_point_budget == 2200,
                    "初始化和恢复期前端预算独立设为 2200 点");
            for (const int invalid : {-1, 99}) {
                auto bad = YAML::Clone(root);
                bad["multi_lidar"]["adaptive_load"]["recovery_lio_point_budget"] = invalid;
                MultiLidarConfig rejected;
                Require(!lightning::LoadMultiLidarConfig(bad, rejected, &error),
                        "invalid recovery budgets are rejected");
            }
            Require(config.adaptive_load.ndt_degraded_point_budgets == std::vector<int>({2500, 2000}),
                    "NDT 降载点数档应为 2500/2000");
            for (const auto& invalid : std::vector<std::vector<int>>{{2500}, {2500, 2000, 1000},
                                                                     {1000001, 100}, {2500, 99}, {1000, 2000}}) {
                auto bad = YAML::Clone(root);
                bad["multi_lidar"]["adaptive_load"]["ndt_degraded_point_budgets"] = invalid;
                MultiLidarConfig rejected;
                Require(!lightning::LoadMultiLidarConfig(bad, rejected, &error),
                        "拒绝 NDT 降载档数、范围和顺序错误");
            }
            auto legacy = YAML::Clone(root);
            legacy["multi_lidar"]["adaptive_load"].remove("ndt_degraded_point_budgets");
            legacy["multi_lidar"]["adaptive_load"]["tracking_lidar_count"] = 0;
            MultiLidarConfig old;
            Require(lightning::LoadMultiLidarConfig(legacy, old, &error) &&
                        old.adaptive_load.ndt_degraded_point_budgets.empty(), "兼容未配置 NDT 降载上限");
            Require(config.adaptive_load.predictive &&
                        config.adaptive_load.hard_latency_sec == 0.3 &&
                        root["compute_budget"]["ndt_max_points"].as<int>() == 3500 &&
                        root["compute_budget"]["ndt_retry_max_points"].as<int>() == 2500,
                    "正常 NDT 总预算 3500，失败重试预算 2500");
            MultiLidarFrameAssembler assembler(config);
            const std::array<double, 4> offsets = {0.0, 0.001, 0.010, 0.002};
            for (int id = 0; id < count; ++id) {
                Require(assembler.AddCloud(id, 1000.0 + offsets[id], MakeCloud(1.0)),
                        "20 ms accepts same-cycle headers with a 10 ms phase difference");
            }
            FusedLidarFrame frame;
            Require(assembler.PopReady(frame) && !frame.stats.partial &&
                        frame.stats.present_lidar_ids.size() == static_cast<std::size_t>(count),
                    "phase-offset inputs still produce a complete publication frame");
            for (const auto& point : frame.cloud->points) {
                Require(std::abs(frame.stats.begin_time + point.time * 1e-3 -
                                 (1000.099 + offsets[point.lidar_id])) < 1e-6,
                        "matching tolerance preserves every point's physical timestamp");
            }
            Require(assembler.AddCloud(0, 1000.1, MakeCloud(1.0)) &&
                        !assembler.AddCloud(1, 1000.125, MakeCloud(1.0)),
                    "headers beyond 20 ms are still rejected");
            AdaptiveLidarLoadController controller;
            controller.Reset(config);
            controller.SetLocalizationGood(true);
            controller.Observe(0.01, 0.01, true);
            auto full = count == 3 ? MakeFrameStats({0, 1, 2}) : MakeFrameStats({0, 1, 2, 3});
            auto selection = controller.Select(full);
            Require(selection.lidar_ids.size() == 3 && selection.max_points == 1500 &&
                        selection.ndt_max_points == 0, "健康跟踪时使用三路和全局 NDT 预算");
            for (int step = 1; step <= 100; ++step) {
                controller.Observe(0.07, 0.1, true);
                selection = controller.Select(full);
                Require(selection.lidar_ids.size() == 3 && selection.lidar_ids.front() == 0 &&
                            selection.point_stride == 1 && selection.degradation_step == (step == 1 ? 1 : 2),
                        "持续超载时不因计算压力减少雷达来源");
                Require(selection.max_points == (step == 1 ? 1200 : 1000) &&
                            selection.ndt_max_points == (step == 1 ? 2500 : 2000),
                        "LIO 与 NDT 预算随同一帧的档位下降");
            }
            Require(controller.CanPublishCloud(full),
                    "tracking selection does not trim the complete publication cloud");
            Require(!controller.CanPublishCloud(MakeFrameStats({0})),
                    "single-lidar correction never publishes an incomplete fused cloud");
            if (count == 4) Require(!controller.CanPublishCloud(MakeFrameStats({0, 1, 2})),
                                   "four-lidar layout requires the rear cloud before publication");
            Require(controller.Select(MakeFrameStats({0})).lidar_ids == std::vector<int>({0}),
                    "a primary-only frame still supplies a correction");
            Require(controller.Select(MakeFrameStats({1})).lidar_ids.empty(),
                    "primary lidar remains mandatory for tracking");
            controller.SetLocalizationGood(false);
            Require(controller.Select(full).lidar_ids.size() == static_cast<std::size_t>(count) &&
                        controller.Select(full).max_points == 2200,
                    "quality loss restores all sources while bounding frontend work");
            Require(controller.Select(MakeFrameStats({0})).lidar_ids == std::vector<int>({0}),
                    "recovery can still attempt observations when only primary is available");
            controller.SetLocalizationGood(true);
            for (int stage = 1; stage >= 0; --stage) {
                for (int i = 0; i < 75; ++i) controller.Observe(0.01, 0.01, true);
                selection = controller.Select(full);
                Require(selection.degradation_step == stage && selection.lidar_ids.size() == 3 &&
                            selection.max_points == (stage ? 1200 : 1500) &&
                            selection.ndt_max_points == (stage ? 2500 : 0),
                        "连续 75 帧轻载后恢复一档，三路来源保持不变");
            }
            controller.Reset(old);
            controller.SetLocalizationGood(true);
            for (int i = 0; i < count + 1; ++i) controller.Observe(0.07, 0.1, true);
            selection = controller.Select(full);
            Require(selection.lidar_ids == std::vector<int>({0}) && selection.ndt_max_points == 0,
                    "旧版动态选源仍可退至主雷达");
            old.adaptive_load.ndt_degraded_point_budgets = {2500, 2000};
            controller.Reset(old);
            controller.SetLocalizationGood(true);
            for (int i = 0; i < count + 1; ++i) controller.Observe(0.07, 0.1, true);
            Require(controller.Select(full).ndt_max_points == 2000, "超过点数档位后沿用最后一档");
        }
    }
}

}  // namespace

int main() {
    TestCompleteFrameAndTransform();
    TestThreeCycleLateFrameIsNotPrematurelyReleased();
    TestTimeoutDegradeAndRecovery();
    TestFlushAndDuplicate();
    TestPairwiseToleranceAndCommonPhaseDrift();
    TestDownsampleKeepsRealIds();
    TestBodyAlignedSelfPointFilter();
    TestAdaptiveLoadOrderAndQualityGate();
    TestAdaptiveCloudPublicationAndPointSelection();
    TestThreeLidarSourceValidity();
    TestTrackingMatchLoadFeedback();
    TestFormalSanyAdaptiveConfigs();
    TestSpatialBudgetAndRecovery();
    std::cout << "multi_lidar_fusion_test passed" << std::endl;
    return 0;
}
