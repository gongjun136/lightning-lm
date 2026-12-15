#include "core/localization/lidar_loc/implement_echo_filter.h"

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>

#include <yaml-cpp/yaml.h>

namespace {

using lightning::CloudPtr;
using lightning::PointCloudType;
using lightning::PointType;
using lightning::loc::ImplementEchoFilter;
using lightning::loc::ImplementEchoFrame;

constexpr int kEchoes = 120;
constexpr int kBackground = 2160;
constexpr int kStaticInBox = 8;

void Require(bool ok, const std::string& what) {
    if (!ok) {
        std::cerr << "FAILED: " << what << '\n';
        std::exit(1);
    }
}

YAML::Node Config(const std::string& mode) {
    return YAML::Load("lidar_loc:\n  implement_echo_filter:\n    mode: " + mode +
                      "\n    min_body: [0.9, -1.643, 0.15]\n    max_body: [3.1, 1.643, 1.6]\n");
}

void Configure(ImplementEchoFilter& filter, const YAML::Node& config) {
    std::string error;
    const bool ok = filter.Configure(config, &error);
    Require(ok, "configure: " + error);
}

ImplementEchoFrame Frame(double stamp, double dx) {
    ImplementEchoFrame frame;
    frame.stamp = stamp;
    frame.healthy = true;
    frame.lo_pose(0, 3) = dx;
    return frame;
}

struct Scene {
    CloudPtr all{new PointCloudType};
    PointCloudType stationary;
};

// 每帧都从相同的世界点生成静态环境。只有属具回波在主雷达系中保持不动。
// 将三类点交错排列，避免只核验点数而漏掉重排、误删或属性丢失。
Scene MakeScene(double stamp, double dx, bool echoes = true, int background = kBackground) {
    Scene scene;
    scene.all->header.stamp = static_cast<std::uint64_t>(std::llround(stamp * 1e9));
    scene.all->header.frame_id = "primary_lidar";
    scene.stationary.header = scene.all->header;
    auto add = [&](double x, double y, double z, bool moving) {
        PointType p{};
        p.x = static_cast<float>(moving ? x : x - dx);
        p.y = static_cast<float>(y);
        p.z = static_cast<float>(z);
        p.data[3] = 1.0f;
        p.intensity = static_cast<float>(scene.all->size() + 1);
        p.time = scene.all->size() * 0.04;
        p.lidar_id = 0;
        p.tag = static_cast<std::uint8_t>(0x10 + scene.all->size() % 4);
        scene.all->push_back(p);
        if (!moving) scene.stationary.push_back(p);
    };
    for (int i = 0; i < kEchoes; ++i) {
        for (int j = i * background / kEchoes; j < (i + 1) * background / kEchoes; ++j) {
            const int ring = j / 180;
            const double angle = (j % 180) * (2.0 * std::acos(-1.0) / 180.0) + 0.013 * ring;
            const double radius = 8.6 + 0.95 * ring;
            add(radius * std::cos(angle), radius * std::sin(angle), (j % 9 - 4) * 0.3, false);
        }
        if (echoes) add(2.5, -0.8 + 1.6 * i / (kEchoes - 1), 0.6, true);
        if (i % (kEchoes / kStaticInBox) == 0) {
            add(1.72, -1.26 + 0.36 * (i / (kEchoes / kStaticInBox)), 1.1, false);
        }
    }
    return scene;
}

void SameCloud(const CloudPtr& actual, const PointCloudType& expected, const std::string& label) {
    Require(actual && actual->size() == expected.size(), label + " point count");
    Require(actual->header.stamp == expected.header.stamp && actual->header.frame_id == expected.header.frame_id &&
                actual->width == expected.width && actual->height == expected.height, label + " metadata");
    for (std::size_t i = 0; i < expected.size(); ++i) {
        const auto& a = actual->points[i];
        const auto& b = expected.points[i];
        if (!(a.x == b.x && a.y == b.y && a.z == b.z && a.intensity == b.intensity &&
              a.time == b.time && a.lidar_id == b.lidar_id && a.tag == b.tag)) {
            Require(false, label + " point or order changed at " + std::to_string(i));
        }
    }
}

void TestApplyAndReset() {
    ImplementEchoFilter filter;
    Configure(filter, Config("apply"));
    const auto first = MakeScene(10.0, 0.0);
    const auto second = MakeScene(10.2, 0.45);
    const PointCloudType first_before = *first.all;
    const PointCloudType second_before = *second.all;
    const auto warm = filter.Apply(first.all, Frame(10.0, 0.0));
    Require(warm.removed == 0, "first frame needs history");
    SameCloud(warm.cloud, first_before, "first frame");
    const auto result = filter.Apply(second.all, Frame(10.2, 0.45));
    Require(result.supported == kEchoes && result.removed == kEchoes, "only vehicle-fixed points removed");
    Require(second.stationary.size() == kBackground + kStaticInBox, "fixture includes static points in ROI");
    SameCloud(result.cloud, second.stationary, "filtered scan");
    SameCloud(first.all, first_before, "previous source");
    SameCloud(second.all, second_before, "current source");

    filter.Reset();
    const auto third = MakeScene(10.4, 0.90);
    const PointCloudType third_before = *third.all;
    const auto reset = filter.Apply(third.all, Frame(10.4, 0.90));
    Require(reset.removed == 0, "reset clears motion history");
    SameCloud(reset.cloud, third_before, "reset frame");
}

void TestModes() {
    const auto first = MakeScene(10.0, 0.0);
    const auto second = MakeScene(10.2, 0.45);
    const PointCloudType before = *second.all;
    for (const std::string mode : {"default", "disabled", "shadow"}) {
        ImplementEchoFilter filter;
        Configure(filter, mode == "default" ? YAML::Load("{}") : Config(mode));
        filter.Apply(first.all, Frame(10.0, 0.0));
        const auto result = filter.Apply(second.all, Frame(10.2, 0.45));
        Require(result.removed == 0, mode + " does not filter");
        if (mode == "shadow") Require(result.supported == kEchoes, "shadow still evaluates motion");
        SameCloud(result.cloud, before, mode);
        SameCloud(second.all, before, mode + " source");
    }
}

void TestConservativeFallbacks() {
    enum class Case { Normal, Unhealthy, InvalidPose, Mixed, NoEchoes, Sparse, NoFarScene, Rotated, WorldMatch };
    auto check = [](const std::string& label, double stamp, double dx, Case kind = Case::Normal) {
        ImplementEchoFilter filter;
        Configure(filter, Config("apply"));
        const bool echoes = kind != Case::NoEchoes;
        const int background = kind == Case::Sparse ? 0 : kBackground;
        const auto first = MakeScene(10.0, 0.0, echoes, background);
        const auto second = MakeScene(stamp, dx, echoes, background);
        if (kind == Case::Mixed) second.all->points.front().lidar_id = 1;  // 唯一的异源点在前框外。
        if (kind == Case::NoFarScene) {
            // 总点数充足，所有背景却都在 6 m 内，无法从远景验证 LO。
            for (const auto& cloud : {first.all, second.all}) {
                for (auto& p : *cloud) {
                    if (p.getVector3fMap().squaredNorm() > 36.f) {
                        p.x = -4.0f;
                        p.y *= 0.1f;
                    }
                }
            }
        }
        if (kind == Case::WorldMatch) {
            // 前帧也有与本帧候选世界坐标吻合的一排点，即使车体系相似也须保留。
            for (int i = 0; i < kEchoes; ++i) {
                PointType p{};
                p.x = static_cast<float>(2.5 + dx);
                p.y = static_cast<float>(-0.8 + 1.6 * i / (kEchoes - 1));
                p.z = 0.6f;
                p.lidar_id = 0;
                first.all->push_back(p);
            }
        }
        const PointCloudType before = *second.all;
        auto prev = Frame(10.0, 0.0);
        auto frame = Frame(stamp, dx);
        if (kind == Case::Unhealthy) frame.healthy = false;
        if (kind == Case::InvalidPose) frame.lo_pose(0, 3) = std::numeric_limits<double>::quiet_NaN();
        if (kind == Case::Rotated) {
            // 旋转到车体轴后，随车点落在过滤框外。
            frame.body_rotation << 0, -1, 0, 1, 0, 0, 0, 0, 1;
            prev.body_rotation = frame.body_rotation;
        }
        filter.Apply(first.all, prev);
        const auto result = filter.Apply(second.all, frame);
        Require(result.removed == 0, label);
        if (kind == Case::WorldMatch) Require(result.supported == 0, label + " static veto");
        if (kind == Case::NoFarScene) Require(result.supported == kEchoes, label + " near evidence");
        SameCloud(result.cloud, before, label);
        SameCloud(second.all, before, label + " source");
    };
    check("stationary", 10.2, 0.0);
    check("insufficient motion", 10.2, 0.01);
    check("large time gap", 10.6, 0.45);
    check("stamp rollback", 9.8, 0.45);
    check("unhealthy LO", 10.2, 0.45, Case::Unhealthy);
    check("invalid LO", 10.2, 0.45, Case::InvalidPose);
    check("mixed lidar", 10.2, 0.45, Case::Mixed);
    check("no vehicle echoes", 10.2, 0.45, Case::NoEchoes);
    check("insufficient background", 10.2, 0.45, Case::Sparse);
    check("no distant background", 10.2, 0.45, Case::NoFarScene);
    check("body rotation", 10.2, 0.45, Case::Rotated);
    check("world match", 10.2, 0.45, Case::WorldMatch);
}

void TestFalseMotionAndHealthGap() {
    ImplementEchoFilter filter;
    Configure(filter, Config("apply"));
    const auto first = MakeScene(10., 0.);
    const auto wall = MakeScene(10.2, 0.);
    filter.Apply(first.all, Frame(10., 0.));
    const auto still = filter.Apply(wall.all, Frame(10.2, 0.30));
    Require(still.supported >= kEchoes && still.background_matches == still.background_tests &&
                still.background_tests >= 24 && still.background_gain_m <= 0. && !still.removed,
            "stationary wall must survive false LO motion even with perfect background hit rate");
    SameCloud(still.cloud, *wall.all, "static wall");

    filter.Reset();
    filter.Apply(first.all, Frame(10., 0.));
    auto after = Frame(10.2, 0.45);
    ++after.health_generation;  // 中间一帧不健康且无输出。
    const auto next = MakeScene(10.2, 0.45);
    Require(!filter.Apply(next.all, after).removed, "health gap resets the reference");
    auto recovered = Frame(10.4, 0.9);
    recovered.health_generation = after.health_generation;
    Require(filter.Apply(MakeScene(10.4, 0.9).all, recovered).removed == kEchoes,
            "healthy contiguous frames can resume filtering");
}

void TestLongBaseline() {
    ImplementEchoFilter filter;
    Configure(filter, Config("apply"));
    // 低速时较近的帧对位移刚过门限，优先取连续历史中的长基线。
    for (int i = 0; i < 4; ++i) {
        const double stamp = 10.0 + 0.1 * i;
        filter.Apply(MakeScene(stamp, 0.15 * i).all, Frame(stamp, 0.15 * i));
    }
    auto next = MakeScene(10.401, 0.60);
    auto d = filter.Apply(next.all, Frame(10.401, 0.60));
    Require(d.removed == kEchoes && std::abs(d.dt - 0.401) < 1e-6, "prefer long baseline with scan jitter");
    SameCloud(d.cloud, next.stationary, "long baseline keeps static objects");

    filter.Reset();
    for (int i = 0; i < 4; ++i) {
        const auto stamp = 20.0 + 0.1 * i;
        filter.Apply(MakeScene(stamp, 0.4 * i).all, Frame(stamp, 0.4 * i));
    }
    next = MakeScene(20.4, 1.60);
    d = filter.Apply(next.all, Frame(20.4, 1.60));
    Require(d.removed == kEchoes && std::abs(d.dt - 0.30) < 1e-6, "discard overlong relative motion");
    SameCloud(d.cloud, next.stationary, "shortened baseline keeps static objects");
}

void TestInvalidConfig() {
    auto reject = [](YAML::Node node, const std::string& label) {
        ImplementEchoFilter filter;
        std::string error;
        Require(!filter.Configure(node, &error) && !error.empty(), label);
    };
    reject(Config("unknown"), "invalid mode");
    auto short_box = Config("apply");
    short_box["lidar_loc"]["implement_echo_filter"]["min_body"] = YAML::Load("[0.9, -1.643]");
    reject(short_box, "incomplete minimum");
    auto inverted = Config("apply");
    inverted["lidar_loc"]["implement_echo_filter"]["max_body"][0] = 0.75;
    reject(inverted, "inverted box");
    auto nonfinite = Config("shadow");
    nonfinite["lidar_loc"]["implement_echo_filter"]["max_body"][2] = std::numeric_limits<double>::quiet_NaN();
    reject(nonfinite, "nonfinite box");
}

}  // namespace

int main() {
    TestApplyAndReset();
    TestModes();
    TestConservativeFallbacks();
    TestFalseMotionAndHealthGap();
    TestLongBaseline();
    TestInvalidConfig();
    std::cout << "implement_echo_filter_test passed\n";
    return 0;
}
