//
// Created by xiang on 23-2-7.
//

#include "core/maps/tiled_map.h"
#include "common/pcd_io.h"
#include "io/file_io.h"

#include <limits>
#include <cmath>
#include <algorithm>
#include <pcl/io/pcd_io.h>
#include <opencv2/opencv.hpp>

namespace lightning {

bool TiledMap::ConvertFromFullPCD(CloudPtr map, const SE3& start_pose, const std::string& map_path) {
    // 阶段 1：设置分块原点与起点。
    /// 离线转换时以世界坐标原点作为分块地图原点。
    origin_.setZero();
    assert(map != nullptr && !map->empty());

    options_.map_path_ = map_path;
    /// 记录地图起点，后续LoadMapIndex会从索引文件恢复该功能点。
    func_points_.emplace_back(FunctionalPoint("start", start_pose));

    chunk_id_ = 0;

    // 阶段 2：按二维网格归入静态块。
    for (const auto& pt : map->points) {
        /// 根据点的二维平面坐标找到所属chunk网格。
        Vec2i grid = Pos2Grid(math::ToEigen<float, 2, PointType>(pt));
        auto iter = static_chunks_.find(grid);
        if (iter != static_chunks_.end()) {
            iter->second->AddPoint(pt);
        } else {
            /// 首次遇到该网格时创建新的静态chunk，并建立ID到网格的反查表。
            int id = chunk_id_;
            auto new_chunk = std::make_shared<MapChunk>(id, grid, "");
            new_chunk->AddPoint(pt);
            static_chunks_.emplace(grid, new_chunk);
            id_to_grid_.emplace(id, grid);
            chunk_id_++;
        }
    }

    // 阶段 3：调用静态地图保存。
    // SaveToBin 不返回写入状态，因此后面的 true 只表示执行到了这里。
    SaveToBin(false);
    return true;
}

void TiledMap::SaveToBin(bool only_dynamic) {
    LOG(INFO) << "event=MAP_SAVED 地图已保存 path=" << options_.map_path_ << ", sz: " << static_chunks_.size();

    // 阶段 1：静态保存分支。
    if (!only_dynamic) {
        /// 原点+索引
        std::ofstream fout(options_.map_path_ + "/index.txt");
        fout << std::setprecision(18) << origin_[0] << " " << origin_[1] << " " << origin_[2] << std::endl;

        for (auto& cp : static_chunks_) {
            if (cp.second->cloud_->empty()) {
                continue;
            }

            std::string filename = options_.map_path_ + "/" + std::to_string(cp.second->id_) + ".pcd";
            pcd_io::SaveWorldCloudBinaryCompressed(
                filename, *math::VoxelGrid(cp.second->cloud_, options_.voxel_size_in_chunk_));
            fout << cp.second->id_ << " " << cp.first[0] << " " << cp.first[1] << " " << filename << std::endl;
        }

        /// functional points
        fout << "# functional points" << std::endl;
        for (const auto& fp : func_points_) {
            auto t = fp.pose_.translation();
            auto q = fp.pose_.unit_quaternion();
            fout << fp.name_ << " " << t[0] << " " << t[1] << " " << t[2] << " " << q.x() << " " << q.y() << " "
                 << q.z() << " " << q.w() << std::endl;
        }

        return;
    }

    // 阶段 2：动态保存分支。
    for (auto& cp : dynamic_chunks_) {
        /// 只存储动态图层
        /// 如果同一栅格还存在动态图层，应该把动态图层也存下来
        if (cp.second->cloud_ != nullptr && !cp.second->cloud_->empty()) {
            std::string filename = options_.map_path_ + "/" + std::to_string(cp.second->id_) + "_dyn.pcd";
            cp.second->cloud_->width = cp.second->cloud_->size();
            pcd_io::SaveWorldCloudBinaryCompressed(
                filename, *math::VoxelGrid(cp.second->cloud_, options_.voxel_size_in_chunk_));
        }
    }
}

bool TiledMap::LoadMapIndex(bool validate_static) {
    // 阶段 1：打开索引并准备容器。
    std::ifstream fin(options_.map_path_ + "/index.txt");
    if (!fin) {
        LOG(ERROR) << "event=MAP_INDEX_LOAD_FAILED 地图索引加载失败 path=" << options_.map_path_;
        return false;
    }

    LOG(INFO) << "event=MAP_LOADING 正在加载地图";
    ClearMap();

    bool first_line = true;
    bool reading_fp = false;

    UL lock(static_data_mutex_);
    UL lock2(dynamic_data_mutex_);

    // 阶段 2：解析索引并预载点云。
    std::size_t line_no = 0;
    const auto reject = [&](const char* reason) {
        LOG(ERROR) << "event=MAP_INDEX_LOAD_FAILED 地图索引加载失败 path=" << options_.map_path_
                   << " line=" << line_no << " reason=" << reason;
        return false;
    };
    std::string line;
    while (std::getline(fin, line)) {
        ++line_no;
        if (!line.empty() && line.back() == '\r') line.pop_back();

        if (line.empty()) {
            continue;
        }

        std::stringstream ss;
        ss << line;

        if (first_line) {
            // 读地图原点
            if (!(ss >> origin_[0] >> origin_[1] >> origin_[2]) || !origin_.allFinite() ||
                (validate_static && !(ss >> std::ws).eof())) return reject("invalid_origin");
            first_line = false;
            continue;
        }

        if (line == "# functional points") {
            if (validate_static && reading_fp) return reject("duplicate_section");
            reading_fp = true;
            continue;
        }

        if (reading_fp) {
            /// 读功能点
            std::string name;
            double data[7]{};
            ss >> name;
            for (int i = 0; i < 7; ++i) {
                if (!(ss >> data[i]) || !std::isfinite(data[i])) return reject("invalid_pose");
            }

            if (validate_static && Vec3d(data[0], data[1], data[2]).cwiseAbs().maxCoeff() > 1e8)
                return reject("invalid_pose_range");
            const Quatd rotation(data[6], data[3], data[4], data[5]);
            if (rotation.norm() < 1e-9 || !std::isfinite(rotation.norm()) ||
                (validate_static && !(ss >> std::ws).eof())) return reject("invalid_rotation");
            func_points_.emplace_back(name, SE3(rotation, Vec3d(data[0], data[1], data[2])));
        } else {
            /// 读地图区块
            int id;
            Vec2i grid;
            std::string path;
            if (!(ss >> id >> grid[0] >> grid[1])) return reject("invalid_tile");
            if (validate_static && (!(ss >> path) || id < 0 || id == std::numeric_limits<int>::max() ||
                                    grid.cast<double>().cwiseAbs().maxCoeff() > 1e8 ||
                                    id_to_grid_.count(id) || static_chunks_.count(grid))) {
                return reject("invalid_or_duplicate_tile");
            }

            // 将path改为yaml中配置的路径
            path = options_.map_path_ + "/" + std::to_string(id) + ".pcd";

            // Static point clouds are read during index loading, before active-tile selection.
            // [map-tile-index-preload]
            auto ck = std::make_shared<MapChunk>(id, grid, path);
            const bool read_ok = ck->LoadCloud();
            if (validate_static && (!read_ok || ck->cloud_->empty() ||
                std::any_of(ck->cloud_->begin(), ck->cloud_->end(), [](const auto& p) {
                    // NaN、Inf 或越界坐标不能进入后续的整数体素索引。
                    return !(std::abs(p.x) <= 1e8f && std::abs(p.y) <= 1e8f && std::abs(p.z) <= 1e8f);
                }))) return reject("invalid_static_cloud");
            static_chunks_.emplace(grid, ck);
            id_to_grid_.emplace(id, grid);
            // [map-tile-index-preload]

            if (id > chunk_id_) {
                chunk_id_ = id;
            }

            if (options_.policy_ == DynamicCloudPolicy::PERSISTENT) {
                // 动态图层策略为永久时，从硬盘中读取动态区域信息
                // 看是否有该栅格的动态图层
                std::string dyn_filename = options_.map_path_ + "/" + std::to_string(id) + "_dyn.pcd";
                if (PathExists(dyn_filename)) {
                    LOG(INFO) << "event=MAP_DYNAMIC_CHUNK_LOAD 加载动态地图块 chunk=" << dyn_filename;
                    auto dyn_chunk = std::make_shared<MapChunk>(id, grid, dyn_filename);
                    dynamic_chunks_.emplace(grid, dyn_chunk);

                    if (options_.load_dyn_cloud_) {
                        /// 从硬盘中读点云
                        dyn_chunk->LoadCloud();
                    }
                }
            }
        }
    }

    if (validate_static && (fin.bad() || first_line || static_chunks_.empty())) return reject("empty_or_unreadable");
    LOG(INFO) << "event=MAP_CHUNKS_LOADED 地图块加载完成 count=" << static_chunks_.size() << ", fps: " << func_points_.size();

    fin.close();

    // 阶段 3：按需读取动态多边形。
    // 尝试载入动态区域文件
    if (!options_.enable_dynamic_polygon_) {
        return true;
    }

    fin.open(options_.map_path_ + "/dynamic_polygon.txt");
    if (!fin) {
        options_.enable_dynamic_polygon_ = false;
        LOG(ERROR) << "找不到动态区域文件，不使用动态区域多边形：";
        return true;
    }

    while (!fin.eof()) {
        std::string line;
        std::getline(fin, line);

        if (line.empty()) {
            continue;
        }

        std::stringstream ss;
        ss << line;

        int id;
        Vec2d pos;
        std::string path;
        ss >> id >> pos[0] >> pos[1];

        // 减原点
        pos[0] -= origin_[0];
        pos[1] -= origin_[1];

        auto iter = dynamic_polygon_.find(id);
        if (iter == dynamic_polygon_.end()) {
            dynamic_polygon_.emplace(id, DynamicPolygon{id, pos});
        } else {
            iter->second.polygon_.emplace_back(cv::Point2f(pos[0], pos[1]));
        }
    }
    LOG(INFO) << "event=MAP_DYNAMIC_POLYGONS 动态区域多边形 count=" << dynamic_polygon_.size();

    chunk_id_++;

    return true;
}

void TiledMap::ClearMap() {
    UL lock(static_data_mutex_);
    UL lock2(dynamic_data_mutex_);
    static_chunks_.clear();
    dynamic_chunks_.clear();
    loaded_chunks_.clear();
    id_to_grid_.clear();
    func_points_.clear();
    expected_static_grids_.clear();
    last_expected_grid_.reset();
    last_tracking_grid_.reset();
    last_load_grid_set_ = false;
    origin_.setZero();
}

bool TiledMap::ExpectStaticPoint(const Vec2f& point) {
    if (!point.allFinite() || point.cwiseAbs().maxCoeff() * options_.inv_chunk_size_ > 1e8) return false;
    const Vec2i grid = Pos2Grid(point);
    if (!last_expected_grid_ || *last_expected_grid_ != grid) {
        expected_static_grids_.insert(grid);
        last_expected_grid_ = grid;
    }
    return true;
}

std::optional<bool> TiledMap::CheckTrackingCoverage(const SE3& pose) {
    const Vec2d xy = pose.translation().head<2>();
    if (!xy.allFinite() || xy.cwiseAbs().maxCoeff() * options_.inv_chunk_size_ > 1e8) return std::nullopt;
    const Vec2i center = Pos2Grid(xy);
    if (last_tracking_grid_ && *last_tracking_grid_ == center) return std::nullopt;
    last_tracking_grid_ = center;
    // 只检查此次跟踪所需的静态块。卸载滞回保留的远处块无法证明当前区域有图。
    bool any = false;
    UL lock(static_data_mutex_);
    const int radius = options_.load_map_size_;
    // 异常大的半径不应触发巨量空格查询，最多遍历一次预期集合。
    if (radius > 0 && static_cast<std::size_t>(radius) > expected_static_grids_.size() / radius) {
        for (const auto& grid : expected_static_grids_) {
            if ((grid - center).cwiseAbs().sum() > radius) continue;
            any = true;
            if (!loaded_chunks_.count(grid)) return false;
        }
        return any;
    }
    for (int dx = -radius; dx <= radius; ++dx) {
        const int span = radius - std::abs(dx);
        for (int dy = -span; dy <= span; ++dy) {
            const Vec2i grid = center + Vec2i(dx, dy);
            if (!expected_static_grids_.count(grid)) continue;
            any = true;
            if (!loaded_chunks_.count(grid)) return false;
        }
    }
    return any;
}

void TiledMap::AddStaticCloud(CloudPtr cloud) {
    std::set<KeyType, math::less_vec<3>> active_voxels;  // 记录哪些voxel被更新
    for (const auto& p : cloud->points) {
        auto pt = ToVec3f(p);
        auto key = (pt * ndt_map_options_.inv_voxel_size_).cast<int>();
        auto iter = static_grids_.find(key);
        if (iter == static_grids_.end()) {
            // 栅格不存在
            static_grids_.insert({key, VoxelData(pt)});

        } else {
            // 栅格存在，添加点，更新缓存
            iter->second.AddPoint(pt);
        }

        active_voxels.emplace(key);
    }

    // 更新active_voxels
    std::for_each(active_voxels.begin(), active_voxels.end(),
                  [this](const auto& key) { UpdateVoxel(static_grids_[key]); });
    flag_first_static_scan_ = false;
}

void TiledMap::AddDynamicCloud(CloudPtr cloud) {
    std::set<KeyType, math::less_vec<3>> active_voxels;  // 记录哪些voxel被更新
    for (const auto& p : cloud->points) {
        auto pt = ToVec3f(p);
        auto key = (pt * ndt_map_options_.inv_voxel_size_).cast<int>();
        auto iter = dynamic_grids_.find(key);
        if (iter == dynamic_grids_.end()) {
            // 栅格不存在
            dynamic_grids_.insert({key, VoxelData(pt)});

        } else {
            // 栅格存在，添加点，更新缓存
            iter->second.AddPoint(pt);
        }

        active_voxels.emplace(key);
    }

    // 更新active_voxels
    std::for_each(active_voxels.begin(), active_voxels.end(),
                  [this](const auto& key) { UpdateVoxel(dynamic_grids_[key]); });
    flag_first_dynamic_scan_ = false;
}

void TiledMap::LoadOnPose(const SE3& pose) {
    // 阶段 1：检查是否跨越网格。
    // [map-tile-same-grid]
    if (HasSameLoadGrid(pose)) {
        map_updated_ = false;
        return;
    }
    const Vec2d p = pose.translation().head<2>();
    const auto this_grid = Pos2Grid(p);
    // [map-tile-same-grid]

    // 阶段 2：选择附近地图块。
    // 加载近邻范围内的地图
    UL lock(static_data_mutex_);
    UL lock2(dynamic_data_mutex_);

    for (const auto& cp : static_chunks_) {
        // [map-tile-load-radius]
        Vec2i d = cp.first - this_grid;
        int n = abs(d[0]) + abs(d[1]);
        if (n <= options_.load_map_size_) {
            if (loaded_chunks_.find(cp.first) == loaded_chunks_.end()) {
                /// 载入静态地图
                map_updated_ = true;
                if (cp.second->cloud_ == nullptr) {
                    cp.second->LoadCloud();  // 载入点云
                }

                loaded_chunks_.emplace(cp.first);
            }
        // [map-tile-load-radius]

            auto dyn_iter = dynamic_chunks_.find(cp.first);
            if (dyn_iter == dynamic_chunks_.end()) {
                // 创建这个动态区块
                auto new_chunk = std::make_shared<MapChunk>(
                    cp.second->id_, cp.first, options_.map_path_ + "/" + std::to_string(cp.second->id_) + "_dyn.pcd");
                dynamic_chunks_.emplace(cp.first, new_chunk);
                dynamic_map_updated_ = true;
            } else {
                /// 如果该区块已经被卸载，那么重新读取该区块点云
                if (!dyn_iter->second->loaded_) {
                    dyn_iter->second->LoadCloud();
                }
            }
        }
    }

    // LOG(INFO) << "static_grids_ size is: " << static_grids_.size()
    //           << ", dynamic_grids_ size is: " << dynamic_grids_.size();

    // 阶段 3：移除远处活动块。
    // 卸载过远的点云
    for (auto iter = loaded_chunks_.begin(); iter != loaded_chunks_.end();) {
        // [map-tile-active-removal]
        Vec2i g = *iter;
        Vec2i d = g - this_grid;
        int n = abs(d[0]) + abs(d[1]);
        if (n > options_.unload_map_size_) {
            // Remove the active selection; the static cloud remains cached below.
            map_updated_ = true;
            // static_chunks_[g]->Unload();
            iter = loaded_chunks_.erase(iter);
        // [map-tile-active-removal]

            auto d = dynamic_chunks_.find(g);
            if (options_.policy_ == DynamicCloudPolicy::SHORT && d != dynamic_chunks_.end()) {
                dynamic_chunks_[g]->cloud_ = nullptr;
                dynamic_map_updated_ = true;
            }

            // [map-tile-persistent-unload]
            if (options_.policy_ == DynamicCloudPolicy::PERSISTENT && d != dynamic_chunks_.end() &&
                d->second->loaded_) {
                if (d->second->cloud_ == nullptr || d->second->cloud_->empty()) {
                    continue;
                }

                // 将本区块存盘并卸载点云
                if (options_.save_dyn_when_unload_) {
                    std::string filename = options_.map_path_ + "/" + std::to_string(d->second->id_) + "_dyn.pcd";
                    d->second->cloud_->width = d->second->cloud_->size();
                    pcd_io::SaveWorldCloudBinaryCompressed(filename, *d->second->cloud_);
                }

                if (options_.delete_when_unload_) {
                    d->second->Unload();
                }
            }
            // [map-tile-persistent-unload]
        } else {
            iter++;
        }
    }

    // 阶段 4：记录本次网格。
    last_load_grid_ = this_grid;
    last_load_grid_set_ = true;
}

CloudPtr TiledMap::GetAllMap() {
    CloudPtr cloud(new PointCloudType);
    cloud->reserve(100000 * 25);

    {
        UL lock(static_data_mutex_);
        for (auto& idx : loaded_chunks_) {
            *cloud += *static_chunks_[idx]->cloud_;
        }
    }

    {
        UL lock(dynamic_data_mutex_);
        for (auto& idx : loaded_chunks_) {
            if (dynamic_chunks_.find(idx) != dynamic_chunks_.end()) {
                if (dynamic_chunks_[idx]->cloud_ != nullptr) {
                    *cloud += *dynamic_chunks_[idx]->cloud_;
                }
            }
        }
    }

    return cloud;
}

bool TiledMap::GetGlobalStaticBounds(Vec3d& min_point, Vec3d& max_point, std::size_t& point_count) {
    min_point = Vec3d::Constant(std::numeric_limits<double>::infinity());
    max_point = Vec3d::Constant(-std::numeric_limits<double>::infinity());
    point_count = 0;

    UL lock(static_data_mutex_);
    for (const auto& [grid, chunk] : static_chunks_) {
        (void)grid;
        if (!chunk || !chunk->cloud_) continue;
        for (const auto& point : chunk->cloud_->points) {
            if (!std::isfinite(point.x) || !std::isfinite(point.y) || !std::isfinite(point.z)) continue;
            const Vec3d position(point.x, point.y, point.z);
            min_point = min_point.cwiseMin(position);
            max_point = max_point.cwiseMax(position);
            ++point_count;
        }
    }
    return point_count > 0 && min_point.allFinite() && max_point.allFinite();
}

std::map<int, CloudPtr> TiledMap::GetStaticCloud() {
    std::map<int, CloudPtr> cloud;

    UL lock(static_data_mutex_);
    for (auto& idx : loaded_chunks_) {
        CloudPtr c(new PointCloudType);
        *c += *static_chunks_[idx]->cloud_;
        cloud.emplace(static_chunks_[idx]->id_, c);
    }

    return cloud;
}

std::map<int, CloudPtr> TiledMap::GetDynamicCloud() {
    std::map<int, CloudPtr> cloud;
    UL lock(dynamic_data_mutex_);
    for (auto& idx : loaded_chunks_) {
        if (dynamic_chunks_.find(idx) != dynamic_chunks_.end()) {
            if (dynamic_chunks_[idx]->cloud_ != nullptr) {
                /// 也可能没有这个块
                CloudPtr c(new PointCloudType);
                *c = *dynamic_chunks_[idx]->cloud_;  // needs deep copy
                cloud.emplace(dynamic_chunks_[idx]->id_, c);
            }
        }
    }

    return cloud;
}

TiledMap::GridHashMap TiledMap::GetStaticGridMap() {
    UL lock(static_data_mutex_);
    return static_grids_;
}

TiledMap::GridHashMap TiledMap::GetDynamicGridMap() {
    UL lock(dynamic_data_mutex_);
    return dynamic_grids_;
}

void TiledMap::ResetDynamicCloud() {
    UL lock(dynamic_data_mutex_);
    dynamic_chunks_.clear();
    dynamic_chunks_.reserve(0);
    dynamic_grids_.clear();
    dynamic_grids_.reserve(0);

    if (id_to_grid_.empty()) {
        LOG(WARNING) << "重置动态图层时，原始地图索引为空";
        return;
    }

    if (options_.policy_ == DynamicCloudPolicy::PERSISTENT) {
        // 沿用静态图层索引
        int init_dy_size = 0;
        for (auto it = id_to_grid_.begin(); it != id_to_grid_.end(); it++) {
            int id = it->first;
            Vec2i grid = it->second;
            std::string dyn_filename = options_.map_path_ + "/" + std::to_string(id) + "_dyn.pcd";
            if (PathExists(dyn_filename)) {
                LOG(INFO) << "event=MAP_DYNAMIC_CHUNK_RESET 重置动态地图块 chunk=" << dyn_filename;
                auto dyn_chunk = std::make_shared<MapChunk>(id, grid, dyn_filename);
                dynamic_chunks_.emplace(grid, dyn_chunk);

                if (options_.load_dyn_cloud_) {
                    /// 从硬盘中读点云
                    dyn_chunk->LoadCloud();
                    init_dy_size++;
                }
            }
        }

        if (init_dy_size > 0) {
            LOG(INFO) << "event=MAP_DYNAMIC_RESET 动态地图重置成功 size=" << init_dy_size;
        }
    }

    return;
}

void TiledMap::UpdateDynamicCloud(CloudPtr cloud_world, bool remove_old) {
    std::set<Vec2i, math::less_vec<2>> updated_grids;  // 被更新的chunks
    UL lock(dynamic_data_mutex_);
    for (auto& pt : cloud_world->points) {
        if (FallsInDynamicArea(pt.getVector3fMap()) < 0) {
            continue;
        }

        dynamic_map_updated_ = true;
        // 在动态区域增加点云
        Vec2i grid = Pos2Grid(math::ToEigen<float, 2, PointType>(pt));

        auto iter = dynamic_chunks_.find(grid);
        auto iter_static = static_chunks_.find(grid);

        if (iter != dynamic_chunks_.end()) {
            /// 该区块已经存在，则加入这个区块的点云
            if (!iter->second->loaded_) {
                iter->second->LoadCloud();
                continue;
            }

            if (!remove_old && iter->second->cloud_->size() >= options_.max_pts_in_dyn_chunk_) {
                /// 若不移除旧区域点，则满了之后也不需要加
                continue;
            }

            iter->second->AddPoint(pt);
            updated_grids.emplace(grid);
        } else {
            int id = 0;
            if (iter_static != static_chunks_.end()) {
                if (options_.policy_ == DynamicCloudPolicy::SHORT) {
                    // 要求该点至少不在unload范围内
                    Vec2i d = last_load_grid_ - grid;
                    int n = abs(d[0]) + abs(d[1]);
                    if (n > options_.unload_map_size_) {
                        continue;
                    }
                }

                // 使用和static相同的id
                id = iter_static->second->id_;

                auto new_chunk =
                    std::make_shared<MapChunk>(id, grid, options_.map_path_ + "/" + std::to_string(id) + "_dyn.pcd");
                new_chunk->AddPoint(pt);
                dynamic_chunks_.emplace(grid, new_chunk);

                updated_grids.emplace(grid);
            } else {
                // statics当中并不存在，目前不会创建动态图层
            }
        }
    }

    CloudPtr cloud(new PointCloudType);
    for (const auto& g : updated_grids) {
        if (dynamic_chunks_[g]->cloud_->size() > 1.5 * options_.max_pts_in_dyn_chunk_) {
            dynamic_chunks_[g]->cloud_ = math::VoxelGrid(dynamic_chunks_[g]->cloud_, 0.5);
        }

        size_t full_size = dynamic_chunks_[g]->cloud_->size();
        if (remove_old && full_size > options_.max_pts_in_dyn_chunk_) {
            // 先随机截取掉一部分点云，非全部清空
            dynamic_chunks_[g]->cloud_->points.erase(
                dynamic_chunks_[g]->cloud_->points.begin(),
                dynamic_chunks_[g]->cloud_->points.begin() + size_t(0.7 * full_size));
            dynamic_chunks_[g]->cloud_->width = full_size - size_t(0.7 * full_size);
            dynamic_chunks_[g]->cloud_->points.shrink_to_fit();
        }
    }
}

void TiledMap::UpdateVoxel(VoxelData& v, bool flag_first_scan) {
    bool flag_first_scan_ = flag_first_scan;
    if (flag_first_scan_) {
        if (v.pts_.size() > 1) {
            math::ComputeMeanAndCov(v.pts_, v.mu_, v.sigma_, [this](const Vec3f& p) { return p; });
            v.info_ = (v.sigma_ + Mat3f::Identity() * 1e-3).inverse();  // 避免出nan
        } else {
            v.mu_ = v.pts_[0];
            v.info_ = Mat3f::Identity() * 1e2;
        }

        v.ndt_estimated_ = true;
        v.pts_.clear();
        return;
    }

    if (v.ndt_estimated_ && v.num_pts_ > ndt_map_options_.max_pts_in_voxel_) {
        return;
    }

    if (!v.ndt_estimated_ && v.pts_.size() > ndt_map_options_.min_pts_in_voxel_) {
        // 新增的voxel
        math::ComputeMeanAndCov(v.pts_, v.mu_, v.sigma_, [this](const Vec3f& p) { return p; });
        v.info_ = (v.sigma_ + Mat3f::Identity() * 1e-3).inverse();  // 避免出nan
        v.ndt_estimated_ = true;
        v.pts_.clear();
    } else if (v.ndt_estimated_ && v.pts_.size() > ndt_map_options_.min_pts_in_voxel_) {
        // 已经估计，而且还有新来的点
        Vec3f cur_mu, new_mu;
        Mat3f cur_var, new_var;
        math::ComputeMeanAndCov(v.pts_, cur_mu, cur_var, [this](const Vec3f& p) { return p; });
        math::UpdateMeanAndCov(v.num_pts_, v.pts_.size(), v.mu_, v.sigma_, cur_mu, cur_var, new_mu, new_var);

        v.mu_ = new_mu;
        v.sigma_ = new_var;
        v.num_pts_ += v.pts_.size();
        v.pts_.clear();

        // SVD 检查最大与最小奇异值，限制最小奇异值
        Eigen::JacobiSVD<Mat3f> svd(v.sigma_, Eigen::ComputeFullU | Eigen::ComputeFullV);
        Vec3f lambda = svd.singularValues();

        for (int i = 1; i < 3; ++i) {
            if (lambda[i] < lambda[0] * 1e-3) {
                lambda[i] = lambda[0] * 1e-3;
            }
        }

        Mat3f inv_lambda = Vec3f(1.0 / lambda[0], 1.0 / lambda[1], 1.0 / lambda[2]).asDiagonal();
        v.info_ = svd.matrixV() * inv_lambda * svd.matrixU().transpose();
    }
}

int TiledMap::FallsInDynamicArea(const Vec3f& pt) {
    if (!options_.enable_dynamic_polygon_) {
        return true;
    }

    for (auto& pp : dynamic_polygon_) {
        if (cv::pointPolygonTest(pp.second.polygon_, cv::Point2f(pt[0], pt[1]), false) > 0) {
            return pp.first;
        }
    }

    return -1;
}

}  // namespace lightning
