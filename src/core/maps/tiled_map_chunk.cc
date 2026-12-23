//
// Created by xiang on 23-2-7.
//

#include "tiled_map_chunk.h"

#include <pcl/io/pcd_io.h>

namespace lightning {

void MapChunk::AddPoint(const PointType& pt) {
    if (cloud_ == nullptr) {
        cloud_.reset(new PointCloudType);
        cloud_->reserve(50000);
    }
    cloud_->points.emplace_back(pt);
}

bool MapChunk::LoadCloud() {
    if (cloud_ == nullptr) {
        cloud_.reset(new PointCloudType);
    }
    const bool read_ok = pcl::io::loadPCDFile(filename_, *cloud_) == 0;
    loaded_ = true;  // 动态层保留已尝试加载的语义，避免不存在的动态文件被反复读取。
    return read_ok;
}

void MapChunk::Unload() {
    cloud_ = nullptr;
    loaded_ = false;
}

}  // namespace lightning
