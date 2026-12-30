// 从未归一化的建图缓存和已经优化到 ENU 的 IMU 轨迹重建实验地图。
#include <gflags/gflags.h>
#include <glog/logging.h>
#include <pcl/common/transforms.h>
#include <pcl/io/pcd_io.h>
#include <yaml-cpp/yaml.h>

#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "common/pcd_io.h"
#include "core/backend/backend_pipeline.h"
#include "core/lio/multi_lidar_fusion.h"
#include "core/maps/map_manifest.h"
#include "core/maps/tiled_map.h"

DEFINE_string(cache_dir, "", "run_slam_offline 导出的完整关键帧缓存目录");
DEFINE_string(poses, "", "优化后的 ENU 系 IMU 位姿，TUM 格式，每行对应一帧");
DEFINE_string(output_map_dir, "", "新实验地图目录，必须不存在");
DEFINE_string(config, "", "生成缓存时使用的建图配置文件");

namespace {
using namespace lightning;
namespace fs = std::filesystem;

constexpr float kLeaf = 0.1F;
constexpr double kStampTolerance = 1e-6;
// 给旋转、相对位姿和体素索引留出数值裕量，避免异常的有限值溢出网格整数。
constexpr double kCoordinateLimit = std::numeric_limits<int>::max() * 0.1 / 16.0;

struct Pose {
    double stamp;
    SE3 transform;
};

void Require(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

SE3 ReadTransform(std::istream& in, const std::string& context) {
    Vec3d t;
    Quatd q;
    Require(static_cast<bool>(in >> t.x() >> t.y() >> t.z() >> q.x() >> q.y() >> q.z() >> q.w()) &&
                (in >> std::ws).eof() && t.allFinite() && t.cwiseAbs().maxCoeff() < kCoordinateLimit &&
                q.coeffs().allFinite() &&
                std::abs(q.norm() - 1.0) < 1e-4,
            context + " 缺少有效的平移或单位四元数，或有多余字段");
    return SE3(q.normalized(), t);
}

std::vector<Pose> ReadTrajectory(const fs::path& file, std::size_t count,
                                 const std::vector<Pose>* reference = nullptr) {
    std::ifstream input(file);
    Require(input.good(), "无法打开轨迹 " + file.string());
    std::vector<Pose> result;
    std::string line;
    while (std::getline(input, line)) {
        std::istringstream row(line);
        row >> std::ws;
        if (row.eof() || row.peek() == '#') continue;
        const std::size_t i = result.size();
        const std::string context = file.string() + " 第 " + std::to_string(i + 1) + " 个位姿";
        double stamp;
        Require(i < count && (row >> stamp) && std::isfinite(stamp) && stamp > 0.0 &&
                    (i == 0 || stamp > result.back().stamp),
                context + " 超出缓存数量或时间戳无效、未严格递增");
        Require(!reference || std::abs(stamp - reference->at(i).stamp) <= kStampTolerance,
                context + " 与缓存关键帧时间戳不一致");
        result.push_back({stamp, ReadTransform(row, context)});
    }
    Require(input.eof() && result.size() == count, "轨迹读取失败或数量与缓存不一致 " + file.string());
    return result;
}

std::size_t CacheCount(const fs::path& cache) {
    std::ifstream complete(cache / "complete.txt");
    std::string version;
    long long count;
    Require((complete >> version >> count) && (complete >> std::ws).eof() && version == "v1" &&
                count > 0 && count <= std::numeric_limits<int>::max(),
            "缓存未完成、版本不支持或关键帧数无效");
    std::size_t files = 0;
    for (const auto& entry : fs::directory_iterator(cache / "clouds")) {
        if (entry.path().extension() == ".pcd") ++files;
    }
    Require(files == static_cast<std::size_t>(count), "缓存点云文件数量与完成标记不一致");
    return files;
}

SE3 ReadExtrinsic(const fs::path& cache, const YAML::Node& config) {
    std::ifstream input(cache / "imu_from_primary.txt");
    const SE3 extrinsic = ReadTransform(input, "缓存主雷达到 IMU 的外参");
    const auto translation = config["fasterlio"]["extrinsic_T"].as<std::vector<double>>();
    const auto rotation = config["fasterlio"]["extrinsic_R"].as<std::vector<double>>();
    Require(translation.size() == 3 && rotation.size() == 9, "建图配置的雷达外参维度错误");
    const auto r = math::MatFromArray<double>(rotation);
    Require((math::VecFromArray<double>(translation) - extrinsic.translation()).norm() < 1e-6 &&
                (r - extrinsic.rotationMatrix()).norm() < 1e-5,
            "建图配置与缓存主雷达到 IMU 的外参不一致");
    return extrinsic;
}

CloudPtr ReadFrame(const fs::path& file) {
    // PCL 的类型转换会给缺失字段赋默认值，转换前先检查原始字段和文件长度。
    pcl::PCLPointCloud2 raw;
    Eigen::Vector4f origin;
    Eigen::Quaternionf orientation;
    int version = 0, encoding = 0;
    unsigned int offset = 0;
    pcl::PCDReader reader;
    Require(reader.readHeader(file.string(), raw, origin, orientation, version, encoding, offset) == 0 &&
                raw.width && raw.height && raw.point_step && encoding == 1 &&
                fs::file_size(file) == offset + static_cast<std::uint64_t>(raw.width) * raw.height * raw.point_step,
            "缓存点云为空、损坏或不是二进制 PCD " + file.string());
    for (const auto& required : pcl::getFields<PointType>()) {
        const auto index = pcl::getFieldIndex(raw, required.name);
        Require(index >= 0 && raw.fields[index].datatype == required.datatype &&
                    raw.fields[index].count == required.count,
                "缓存点云缺失字段或类型不符 " + file.string() + " " + required.name);
    }
    CloudPtr cloud(new PointCloudType);
    Require(reader.read(file.string(), *cloud) == 0 && !cloud->empty(), "无法读取点云 " + file.string());
    for (const auto& pt : *cloud) {
        if (!pt.getVector3fMap().allFinite() || pt.getVector3fMap().cwiseAbs().maxCoeff() >= kCoordinateLimit ||
            !std::isfinite(pt.intensity) || !std::isfinite(pt.time)) {
            throw std::runtime_error("缓存点云含非有限值或坐标超出网格范围 " + file.string());
        }
    }
    return cloud;
}

backend::BtcLoopDetectorOptions SubmapOptions() {
    // 只复用建图后端的配置解析和子图导出，不把已优化的轨迹重新送入位姿图。
    backend::BackendPipeline pipeline;
    Require(pipeline.Init(FLAGS_config, false), "无法解析原始建图后端配置");
    auto options = pipeline.GetOptions().btc;
    Require(options.enabled && options.descriptor_submap_size > 0 && options.max_points_per_submap > 0 &&
                options.min_points_per_submap > 0 && std::isfinite(options.downsample_leaf_size) &&
                options.downsample_leaf_size >= 0.0, "未启用重定位子图或子图参数无效");
    // 复用相同的 BuildSubmap 和 v3 库写入器。禁用历史候选，省去三角形检索和配准。
    options.retrieval = backend::LoopRetrieval::kSolid;
    options.solid_skip_near_descriptors = std::numeric_limits<int>::max();
    return options;
}

std::size_t CheckTiles(const fs::path& output) {
    // TiledMap::SaveToBin 不上报单个瓦片写入失败，核对索引并逐块回读。
    std::ifstream index(output / "index.txt");
    std::string line;
    Require(static_cast<bool>(std::getline(index, line)), "分块地图索引缺失");
    std::set<int> ids;
    while (std::getline(index, line) && line != "# functional points") {
        int id, x, y;
        std::istringstream row(line);
        Require((row >> id >> x >> y) && id >= 0 && ids.insert(id).second, "分块地图索引无效");
        const auto path = output / (std::to_string(id) + ".pcd");
        PointCloudType tile;
        Require(pcl::io::loadPCDFile(path.string(), tile) == 0 && !tile.empty(),
                "分块地图写入不完整 " + path.string());
    }
    Require(!ids.empty() && line == "# functional points" && std::getline(index, line) &&
                line.rfind("start ", 0) == 0, "地图索引无瓦片或缺少起点");
    return ids.size();
}

// 两种坐标系和多个参考点的轨迹可能有完全相同的时间戳，必须绑定实际字节。
std::string ReadRefinement(const fs::path& cache, const fs::path& poses, const std::string& pose_hash,
                           const std::string& config_hash, const std::string& lio_hash) {
    const auto file = poses.parent_path() / "result.json";
    std::ifstream input(file, std::ios::binary);
    Require(input.good(), "优化轨迹目录缺少可读的 result.json");
    std::ostringstream bytes;
    bytes << input.rdbuf();
    Require(bytes.good() && !input.bad(), "无法读取精修记录 result.json");
    const auto snapshot = bytes.str();
    const auto result = YAML::Load(snapshot);
    Require(result.IsMap(), "精修记录 result.json 格式无效");
    const auto check = [&](const char* field, const std::string& expected) {
        const auto value = result[field];
        Require(value.IsDefined() && value.IsScalar() && value.Scalar() == expected,
                std::string("精修记录缺失字段或与输入不一致：") + field);
    };
    check("mode", "offline_hybrid");
    check("frame", "ENU");
    check("pose_reference", "IMU");
    check("pose_sha256", pose_hash);
    check("config_sha256", config_hash);
    check("cache_lio_sha256", lio_hash);
    check("validation", "same_bag_internal");  // 禁止用留出测试轨迹重建。
    check("cache_loops_sha256", map_manifest::FileSha256((cache / "loops.txt").string()));
    check("imu_from_primary_sha256", map_manifest::FileSha256((cache / "imu_from_primary.txt").string()));
    check("cloud_index_sha256", map_manifest::FileSha256((cache / "clouds.sha256").string()));
    check("cache_opt_sha256", map_manifest::FileSha256((cache / "keyframes_opt.tum").string()));
    return snapshot;
}

void Rebuild() {
    Require(!FLAGS_cache_dir.empty() && !FLAGS_poses.empty() && !FLAGS_output_map_dir.empty() &&
                !FLAGS_config.empty(), "必须指定 --cache_dir、--poses、--output_map_dir 和 --config");
    const fs::path cache(FLAGS_cache_dir);
    fs::path output(FLAGS_output_map_dir);
    if (!output.has_filename()) output = output.parent_path();
    Require(!fs::exists(output) && !fs::is_symlink(output), "拒绝覆盖已有目录或文件 " + output.string());
    const auto count = CacheCount(cache);
    const auto config_hash = map_manifest::FileSha256(FLAGS_config);
    Require(fs::is_regular_file(cache / "mapping.yaml") &&
                config_hash == map_manifest::FileSha256((cache / "mapping.yaml").string()),
            "建图配置快照缺失或不一致，请使用缓存中的 mapping.yaml");
    const auto lio = ReadTrajectory(cache / "keyframes_lio.tum", count);
    ReadTrajectory(cache / "keyframes_opt.tum", count, &lio);
    const auto optimized = ReadTrajectory(FLAGS_poses, count, &lio);
    const auto pose_hash = map_manifest::FileSha256(FLAGS_poses);
    const auto lio_hash = map_manifest::FileSha256((cache / "keyframes_lio.tum").string());
    const auto refinement = ReadRefinement(cache, FLAGS_poses, pose_hash, config_hash, lio_hash);
    const auto config = YAML::LoadFile(FLAGS_config);
    const SE3 imu_from_primary = ReadExtrinsic(cache, config);
    const auto options = SubmapOptions();
    Require(count >= static_cast<std::size_t>(options.descriptor_submap_size), "关键帧不足以生成重定位子图");
    backend::BtcLoopDetector detector(options);
    CloudPtr combined(new PointCloudType);
    YAML::Node metadata;
    metadata["schema_version"] = 1;
    metadata["experimental_only"] = true;
    metadata["frame"] = "ENU";
    metadata["pose_reference"] = "IMU";
    metadata["timestamp_first"] = lio.front().stamp;
    metadata["timestamp_last"] = lio.back().stamp;
    const auto& t = imu_from_primary.translation();
    const auto q = imu_from_primary.unit_quaternion();
    metadata["imu_from_primary_xyz_xyzw"] = std::vector<double>{t.x(), t.y(), t.z(), q.x(), q.y(), q.z(), q.w()};
    metadata["ground_normalization_applied"] = false;
    metadata["keyframes"] = count;
    metadata["voxel_size_m"] = kLeaf;
    metadata["config_sha256"] = config_hash;
    metadata["poses_sha256"] = pose_hash;
    metadata["cache_sha256"]["keyframes_lio.tum"] = lio_hash;
    for (const char* file : {"complete.txt", "keyframes_opt.tum", "imu_from_primary.txt", "loops.txt", "clouds.sha256"}) {
        metadata["cache_sha256"][file] = map_manifest::FileSha256((cache / file).string());
    }
    std::ifstream hashes(cache / "clouds.sha256");
    std::string hash, name;
    for (std::size_t i = 0; i < count; ++i) {
        const auto expected = "clouds/" + std::to_string(i) + ".pcd";
        const auto path = cache / expected;
        Require((hashes >> hash >> name) && name == expected && hash == map_manifest::FileSha256(path.string()),
                "关键帧点云与精修缓存不符 " + expected);
        auto cloud = ReadFrame(path);
        NavState state;
        state.timestamp_ = lio[i].stamp;
        state.SetPose(lio[i].transform);
        auto frame = std::make_shared<Keyframe>(i, cloud, state);
        frame->SetOptPose(optimized[i].transform);
        detector.AddKeyframe(frame, imu_from_primary);

        // 与多雷达 GetGlobalMap 一致，两次降采样保留真实点的来源、时间和标签。
        // 缓存已去畸变并做过车身过滤，ENU 位姿一次性作用于主雷达点云。
        auto sampled = DownsamplePreservingSource(cloud, kLeaf);
        const auto pose = optimized[i].transform * imu_from_primary;
        pcl::transformPointCloud(*sampled, *sampled, pose.matrix());
        *combined += *sampled;
        if ((i + 1) % 250 == 0) LOG(INFO) << "已重建关键帧 " << i + 1 << "/" << count;
    }
    Require(!(hashes >> name) && hashes.eof(), "关键帧点云校验表长度不符");
    Require(!detector.Entries().empty(), "未能生成有效重定位子图");
    auto global = DownsamplePreservingSource(combined, kLeaf);
    combined.reset();
    Require(!global->empty(), "重建后的全局点云为空");

    // 独占创建新目录。最后一步才写入标准地图清单，失败时残留目录不能启动定位。
    if (output.has_parent_path()) fs::create_directories(output.parent_path());
    Require(fs::create_directory(output), "无法独占创建实验地图目录 " + output.string());
    std::ofstream snapshot(output / "refinement.json", std::ios::binary);
    snapshot << refinement;
    snapshot.close();
    Require(snapshot.good(), "写入精修记录 refinement.json 失败");
    metadata["refinement_sha256"] = map_manifest::FileSha256((output / "refinement.json").string());
    Require(pcd_io::SaveWorldCloudBinaryCompressed((output / "global.pcd").string(), *global) == 0,
            "写入全局点云失败");
    {
        TiledMap::Options tile_options;
        tile_options.map_path_ = output.string();
        TiledMap tiles(tile_options);
        Require(tiles.ConvertFromFullPCD(global, optimized.front().transform, output.string()), "分块地图生成失败");
    }
    metadata["global_points"] = global->size();
    global.reset();
    metadata["tiles"] = CheckTiles(output);
    const fs::path btc = output / "btc_relocalization";
    Require(detector.SaveRelocalizationDatabase(btc.string(), imu_from_primary),
            "写入重定位库失败");
    metadata["submaps"] = detector.Entries().size();
    metadata["btc_database_sha256"] = map_manifest::FileSha256((btc / "database.yaml").string());
    std::ofstream report(output / "rebuild_metadata.yaml");
    report << metadata << '\n';
    report.close();
    Require(report.good(), "写入实验地图元数据失败");

    map_manifest::ExportOptions manifest;
    if (config["map_export"] && config["map_export"]["site_id"]) {
        manifest.site_id = config["map_export"]["site_id"].as<std::string>();
    }
    manifest.alignment_status = "unknown";
    std::string error;
    Require(map_manifest::SaveExportManifest(output.string(), manifest, error), "写入地图清单失败");
    LOG(INFO) << "实验地图重建完成，尚未核验对齐，不得直接发布。关键帧=" << count
              << "，重定位子图=" << detector.Entries().size() << "，目录=" << output;
}
}  // namespace

int main(int argc, char** argv) {
    google::InitGoogleLogging(argv[0]);
    FLAGS_logtostderr = true;
    gflags::ParseCommandLineFlags(&argc, &argv, true);
    try {
        Require(argc == 1, "存在无法识别的位置参数");
        Rebuild();
        return 0;
    } catch (const YAML::Exception& e) {
        LOG(ERROR) << "建图配置或精修记录解析失败，行号=" << e.mark.line + 1;
    } catch (const fs::filesystem_error& e) {
        LOG(ERROR) << "实验地图文件访问失败，路径=" << e.path1() << "，错误码=" << e.code().value();
    } catch (const std::exception& e) {
        LOG(ERROR) << "实验地图重建失败，原因=" << e.what();
    }
    return 1;
}
