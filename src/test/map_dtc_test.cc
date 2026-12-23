#include "core/maps/tiled_map.h"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <pcl/io/pcd_io.h>

namespace {
using namespace lightning;
using Clock = std::chrono::steady_clock;
namespace fs = std::filesystem;

void Require(bool ok, const char* reason) {
    if (!ok) throw std::runtime_error(reason);
}

SE3 Pose(double x, double y = 0.) {
    return SE3(Quatd::Identity(), Vec3d(x, y, 0.));
}

void Test(const fs::path& root) {
    TiledMap::Options options;
    options.map_path_ = root.string();
    options.load_map_size_ = 2;
    options.unload_map_size_ = 4;
    options.policy_ = TiledMap::DynamicCloudPolicy::LONG;
    TiledMap map(options);
    const auto index = [&](const std::string& text) { std::ofstream(root / "index.txt") << text; };
    const std::string valid = "0 0 0\n0 0 0 0.pcd\n";
    Require(!map.LoadMapIndex(true), "缺失索引");
    index("0 0 0\n");
    Require(map.LoadMapIndex(), "旧测试允许空地图");
    Require(!map.LoadMapIndex(true), "在线诊断拒绝空地图");
    index("bad\n");
    Require(!map.LoadMapIndex(true), "无效原点");
    index("0 0 0\n0 x\n");
    Require(!map.LoadMapIndex(true), "损坏的块索引");
    index(valid);
    Require(!map.LoadMapIndex(true), "索引引用缺失文件");
    PointCloudType cloud;
    PointType p{};
    p.x = p.y = p.z = p.intensity = 0;
    cloud.push_back(p);
    Require(pcl::io::savePCDFileBinary((root / "0.pcd").string(), cloud) == 0, "静态块写入失败");
    index(valid + "# functional points\nstart 1e25 0 0 0 0 0 1\n");
    Require(!map.LoadMapIndex(true), "功能点坐标越界");
    index(valid);
    PointCloudType mixed = cloud;
    p.z = std::numeric_limits<float>::quiet_NaN();
    mixed.push_back(p);
    mixed.is_dense = false;
    Require(pcl::io::savePCDFileBinary((root / "0.pcd").string(), mixed) == 0, "混合坏点写入失败");
    Require(!map.LoadMapIndex(true), "混合坏点不能参与建图索引");
    Require(pcl::io::savePCDFileBinary((root / "0.pcd").string(), cloud) == 0, "恢复有效静态块失败");
    index(valid + "0 1 0 0.pcd\n");
    Require(!map.LoadMapIndex(true), "重复编号");
    index(valid + "1 0 0 1.pcd\n");
    Require(!map.LoadMapIndex(true), "重复网格");
    index(valid + "# functional points\nstart 0 0 0 0 0 0 0\n");
    Require(!map.LoadMapIndex(true), "无效功能点旋转");
    index(valid + "# functional points\nstart 0 0 0 0 0 0 1\n");
    Require(map.LoadMapIndex(true), "有效索引加载失败");
    Require(!map.ExpectStaticPoint(Vec2f(std::numeric_limits<float>::quiet_NaN(), 0)), "非有限点");
    Require(map.ExpectStaticPoint(Vec2f(0, 0)) && map.ExpectStaticPoint(Vec2f(200, 100)), "应有格登记失败");
    // (2,1) 距原点三格，进入 (1,0) 时落入半径。在边界不要求天然空格有图。
    map.LoadOnPose(Pose(0));
    Require(map.CheckTrackingCoverage(Pose(0)) == true, "首帧独立于候选加载");
    Require(!map.CheckTrackingCoverage(Pose(20)).has_value(), "同格不得重复检查");
    map.LoadOnPose(Pose(100));
    Require(map.CheckTrackingCoverage(Pose(100)) == false, "漏检必需静态块");
    map.LoadOnPose(Pose(-300));
    Require(map.NumActiveChunks() > 0 && map.CheckTrackingCoverage(Pose(-300)) == false,
            "卸载滞回旧块不能证明当前区域有图");
    Require(map.LoadMapIndex(true), "重新加载失败");
    Require(map.ExpectStaticPoint(Vec2f(0, 0)), "重新登记失败");
    map.LoadOnPose(Pose(100));
    Require(map.CheckTrackingCoverage(Pose(100)) == true, "重新加载应清空原有覆盖证据");

    // 独立计量新增检查，不含 PCD 读盘、既有地图切换逻辑和 NDT 配准。无硬件相关通过门槛。
    constexpr int points = 1000000;
    constexpr int checks = 100000;
    const auto begin = Clock::now();
    for (int i = 0; i < points; ++i) {
        if (!map.ExpectStaticPoint(Vec2f(1000.f + (i / 1000 % 32) * 100.f, (i / 32000) * 100.f)))
            throw std::runtime_error("合成地图登记失败");
    }
    const auto built = Clock::now();
    const SE3 a = Pose(100), b = Pose(0);
    int repeated = 0, complete = 0;
    const auto start = Clock::now();
    for (int i = 0; i < checks; ++i) repeated += map.CheckTrackingCoverage(a).has_value();
    const auto same = Clock::now();
    for (int i = 0; i < checks; ++i)
        complete += map.CheckTrackingCoverage(i % 2 ? a : b).value_or(false);
    const auto crossed = Clock::now();
    Require(repeated == 0 && complete == checks, "跨格检查结果不一致");
    using Ns = std::chrono::duration<double, std::nano>;
    std::cout << "map_dtc_test passed points=" << points << " checks=" << checks
              << " build_ms=" << Ns(built - begin).count() / 1e6
              << " same_grid_ns=" << Ns(same - start).count() / checks
              << " cross_grid_ns=" << Ns(crossed - same).count() / checks << '\n';
}
}  // namespace

int main() {
    const fs::path root = fs::temp_directory_path() /
        ("lightning_map_dtc_" + std::to_string(Clock::now().time_since_epoch().count()));
    if (!fs::create_directory(root)) return 1;
    try {
        Test(root);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        fs::remove_all(root);
        return 1;
    }
    fs::remove_all(root);
    return 0;
}
