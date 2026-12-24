#pragma once

#ifndef FASTER_LIO_IMU_PROCESSING_H
#define FASTER_LIO_IMU_PROCESSING_H

#include <glog/logging.h>
#include <algorithm>
#include <cmath>
#include <deque>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <vector>

#include "common/debug_event.h"
#include "common/eigen_types.h"
#include "common/measure_group.h"
#include "common/options.h"
#include "common/point_def.h"
#include "core/lightning_math.hpp"
#include "core/lio/eskf.hpp"
#include "core/lio/imu_filter.h"
#include "core/lio/pose6d.h"
#include "utils/timer.h"

namespace lightning {

/**
 * @brief IMU预处理和点云运动畸变补偿模块。
 *
 * ImuProcess位于Lidar量测和ESKF之间，主要负责三件事：
 * 1. 在系统启动阶段统计静止IMU均值和噪声，用于初始化重力、陀螺零偏和过程噪声；
 * 2. 对每帧Lidar时间段内的IMU量测做前向积分，驱动ESKF预测；
 * 3. 根据积分出的IMU位姿序列，把一帧点云内不同时刻采集的点补偿到扫描结束时刻。
 *
 * 注意：类中保留了上一帧末尾IMU、上一帧Lidar结束时刻等跨帧状态，因此同一个对象应按时间顺序处理连续帧。
 */
class ImuProcess {
   public:
    struct InitializationOptions {
        double min_duration = 0.05;  ///< 初始化窗口覆盖的最短时间（s）。
        int min_samples = 20;  ///< 完成初始化所需的最少样本数。
        double max_mean_gyro_norm = std::numeric_limits<double>::infinity();  ///< 静止初始化允许的平均角速度模长上限（rad/s）。
        double max_gyro_std = std::numeric_limits<double>::infinity();  ///< 静止初始化允许的角速度标准差上限（rad/s）。
        double max_acc_std = std::numeric_limits<double>::infinity();  ///< 加速度标准差上限，单位与原始输入一致，尚未应用初始化后的尺度修正。
        double min_mean_acc_norm = 0.0;  ///< 平均加速度模长下限，单位与原始输入一致。
        double max_mean_acc_norm = std::numeric_limits<double>::infinity();  ///< 平均加速度模长上限，单位与原始输入一致。
        bool require_lidar_stationarity = false;  ///< SANY 启动需以雷达几何独立验证静止。
        double initial_yaw_deg = 0.0;  ///< 初始化使用的航向角（deg）。
    };

    /// Eigen固定大小矩阵成员需要对齐分配，避免在容器或new对象时出现内存对齐问题。
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    ImuProcess();
    ~ImuProcess();

    using PostPredictCallback = std::function<void(ESKF&, double)>;
    void SetPostPredictCallback(PostPredictCallback callback) {
        post_predict_callback_ = std::move(callback);
    }
    /// 重置IMU初始化状态和跨帧缓存，通常在重定位或重新开始处理数据时调用。
    void Reset();
    /// 在输入时间不连续后重建跨帧积分起点，保留已初始化的IMU标定和当前ESKF状态。
    void ResetIntegrationBridge(const lightning::IMUPtr &imu, double lidar_end_time,
                                const NavState &state);
    /// 设置Lidar到IMU的外参，transl和rot用于点云去畸变时在Lidar系与IMU系之间变换。
    void SetExtrinsic(const Vec3d &transl, const Mat3d &rot);
    /// 设置陀螺仪噪声缩放参数，初始化阶段会结合量测统计得到实际过程噪声。
    void SetGyrCov(const Vec3d &scaler);
    /// 设置加速度计噪声缩放参数，初始化阶段会结合量测统计得到实际过程噪声。
    void SetAccCov(const Vec3d &scaler);
    /// 设置陀螺仪零偏随机游走噪声。
    void SetGyrBiasCov(const Vec3d &b_g);
    /// 设置加速度计零偏随机游走噪声。
    void SetAccBiasCov(const Vec3d &b_a);
    void SetInitializationOptions(const InitializationOptions &options) { init_options_ = options; }

    /**
     * @brief 处理一组同步后的Lidar和IMU量测。
     *
     * 如果IMU尚未初始化，Process()会先累积若干帧IMU完成初始化；
     * 初始化完成后，会调用UndistortPcl()做ESKF预测和点云去畸变。
     *
     * @param meas 当前Lidar帧及其时间范围内的IMU量测。
     * @param kf_state ESKF状态，函数内部会修改其状态和协方差。
     * @param scan 输出的去畸变点云。
     */
    void Process(const MeasureGroup &meas, ESKF &kf_state, CloudPtr &scan);

    /// 返回IMU初始化是否已经完成。imu_need_init_为false表示可进入正常预测/去畸变流程。
    bool IsIMUInited() const { return imu_need_init_ == false; }
    /// 开关IMU量测滤波。开启时会通过共享指针改写参与积分的IMU对象。
    void SetUseIMUFilter(bool b) { use_imu_filter_ = b; }

    /// 获取初始化阶段估计出的加速度均值模长，可用于检查静止初始化是否接近重力加速度。
    double GetMeanAccNorm() const { return mean_acc_.norm(); }
    std::size_t GetInitializationSampleCount() const { return init_samples_.size(); }
    const SO3 &GetInitialRotation() const { return initial_rotation_; }
    Vec3d ScaleAccelerationForPrediction(const Vec3d &acc) const { return acc * acc_scale_factor_; }

    // 这些噪声参数会在IMU初始化和ESKF预测中使用，保持public是为了兼容原框架的配置方式。
    Eigen::Matrix<double, 12, 12> Q_;  ///< ESKF过程噪声协方差矩阵，顺序需与NavState::df_dw()的噪声定义一致
    Vec3d cov_acc_;                    ///< 加速度计噪声协方差（从IMU初始化中估计）
    Vec3d cov_gyr_;                    ///< 陀螺仪噪声协方差（从IMU初始化中估计）
    Vec3d cov_acc_scale_;              ///< 加速度计噪声协方差缩放因子（配置参数）
    Vec3d cov_gyr_scale_;              ///< 陀螺仪噪声协方差缩放因子（配置参数）
    Vec3d cov_bias_gyr_;               ///< 陀螺仪偏置不稳定性的协方差（配置参数）
    Vec3d cov_bias_acc_;               ///< 加速度计偏置不稳定性的协方差（配置参数）

   private:
    /// 静止初始化：估计加速度/角速度均值、噪声方差、初始重力方向和陀螺零偏。
    bool IMUInit(const MeasureGroup &meas, ESKF &kf_state, int &N);
    /// 正常运行阶段：用IMU积分预测状态，并把点云补偿到扫描结束时刻。
    void UndistortPcl(const MeasureGroup &meas, ESKF &kf_state, CloudPtr &pcl_out);

    bool InitializationReady() const;
    bool StationaryWindow() const;
    bool AppendCandidate(const MeasureGroup &meas);
    void ClearCandidate() {
        init_samples_.clear();
        init_scans_.clear();
        init_last_scan_time_ = 0.;
    }
    std::vector<CloudPtr> init_scans_;
    double init_last_scan_time_ = 0.;

    PostPredictCallback post_predict_callback_;  ///< 每次状态预测后调用的可选回调。
    PointCloudType::Ptr cur_pcl_un_ = nullptr;  ///< 当前帧去畸变点云缓存，Reset时重新分配
    lightning::IMUPtr last_imu_ = nullptr;      ///< 上一帧最后一条IMU，用于和当前帧第一条IMU形成连续积分区间
    std::deque<lightning::IMUPtr> imu_queue_;   ///< IMU队列缓存，当前实现主要在Reset中维护

    std::vector<Pose6D> imu_pose_;            ///< 当前Lidar帧内的IMU位姿序列，用于按时间段补偿点云
    Mat3d R_lidar_imu_ = Mat3d ::Identity();  ///< Lidar到IMU的旋转外参，点云先转到IMU系再做运动补偿
    Vec3d t_lidar_mu_ = Vec3d ::Zero();       ///< Lidar到IMU的平移外参，变量名保留原拼写
    Vec3d mean_acc_ = Vec3d::Zero();          ///< 初始化阶段累积的加速度计均值，用于估计重力方向
    Vec3d mean_gyr_ = Vec3d::Zero();          ///< 初始化阶段累积的陀螺仪均值，用作初始陀螺零偏
    Vec3d angvel_last_ = Vec3d ::Zero();      ///< 上一积分区间去零偏后的角速度，保存给下一帧起点使用
    Vec3d acc_s_last_ = Vec3d ::Zero();       ///< 上一积分区间转到世界系并去重力后的加速度
    double acc_scale_factor_ = 1.0;           ///< IMU加速度计缩放因子，初始化后用于修正加速度量测尺度

    double last_lidar_end_time_ = 0;  ///< 上一帧Lidar扫描结束时刻，用于避免跨帧IMU重复积分
    int init_iter_num_ = 1;           ///< 当前初始化保留窗口中的样本数；是否就绪由InitializationReady判断。
    bool b_first_frame_ = true;       ///< 标记是否为第一帧，第一帧通常只用于建立初始时间和缓存
    bool imu_need_init_ = true;       ///< 是否仍处于IMU初始化阶段

    bool use_imu_filter_ = true;  ///< 是否对参与积分的IMU量测做滤波
    IMUFilter filter_;            ///< IMU滤波器实例，通过共享指针更新参与积分的IMU对象。
    InitializationOptions init_options_;  ///< 静止 IMU 初始化的样本与噪声约束。
    std::deque<lightning::IMUPtr> init_samples_;  ///< 等待完成初始化判定的 IMU 样本窗口。
    SO3 initial_rotation_;  ///< 由初始重力和配置航向得到的初始姿态。
};

inline ImuProcess::ImuProcess() : b_first_frame_(true), imu_need_init_(true) {
    init_iter_num_ = 1;
    Q_.setZero();
    Q_.diagonal() << 1e-4, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4, 1e-5, 1e-5, 1e-5, 0.0, 0.0, 0.0;
    cov_acc_ = Vec3d(0.1, 0.1, 0.1);
    cov_gyr_ = Vec3d(0.1, 0.1, 0.1);
    cov_bias_gyr_ = Vec3d(0.0001, 0.0001, 0.0001);
    cov_bias_acc_ = Vec3d(0.0001, 0.0001, 0.0001);
    mean_acc_ = Vec3d(0, 0, -1.0);
    mean_gyr_ = Vec3d(0, 0, 0);
    last_imu_.reset(new lightning::IMU());
}

inline ImuProcess::~ImuProcess() {}

inline void ImuProcess::Reset() {
    mean_acc_ = Vec3d(0, 0, -1.0);
    mean_gyr_ = Vec3d(0, 0, 0);
    angvel_last_.setZero();
    acc_scale_factor_ = 1.0;  // 重置IMU缩放因子

    imu_need_init_ = true;
    init_iter_num_ = 1;
    imu_queue_.clear();
    ClearCandidate();
    imu_pose_.clear();
    initial_rotation_ = SO3();
    last_imu_.reset(new lightning::IMU());
    cur_pcl_un_.reset(new PointCloudType());
}

inline void ImuProcess::ResetIntegrationBridge(const lightning::IMUPtr &imu,
                                               double lidar_end_time,
                                               const NavState &state) {
    imu_pose_.clear();
    cur_pcl_un_.reset(new PointCloudType());
    last_lidar_end_time_ = lidar_end_time;
    last_imu_ = imu ? imu : std::make_shared<lightning::IMU>();
    angvel_last_ = last_imu_->angular_velocity - state.bg_;
    acc_s_last_ = state.rot_ * (ScaleAccelerationForPrediction(last_imu_->linear_acceleration) - state.ba_) +
                  state.grav_;
}

inline void ImuProcess::SetExtrinsic(const Vec3d &transl, const Mat3d &rot) {
    t_lidar_mu_ = transl;
    R_lidar_imu_ = rot;
}

inline void ImuProcess::SetGyrCov(const Vec3d &scaler) { cov_gyr_scale_ = scaler; }

inline void ImuProcess::SetAccCov(const Vec3d &scaler) { cov_acc_scale_ = scaler; }

inline void ImuProcess::SetGyrBiasCov(const Vec3d &b_g) { cov_bias_gyr_ = b_g; }

inline void ImuProcess::SetAccBiasCov(const Vec3d &b_a) { cov_bias_acc_ = b_a; }

/**
 * @brief 由保留窗口内的 IMU 统计写入候选初始状态。
 *
 * @par 主要流程
 * 1. <b>维护初始化样本窗口</b>：首批复位，将本帧样本加入窗口并淘汰过旧样本。
 * 2. <b>重算静止统计和样本数</b>：计算加速度、角速度均值及样本方差，更新 N。
 * 3. <b>写入姿态重力和零偏</b>：对齐重力方向及配置航向，将候选状态时间设置为本批最后一条 IMU。
 * 4. <b>设置初始协方差和跨帧端点</b>：写入设定的较小初始协方差，并保存末条 IMU。
 *
 * 以下名称与函数体中的“阶段 1”至“阶段 4”对应，可按阶段定位源码。
 *
 * @note 只有通过完整窗口的静止检验才写入滤波状态，返回 true 表示本帧完成初始化。
 * 角速度均值作为初始陀螺零偏，加速度计零偏置零；预测噪声在初始化通过后改用配置尺度。
 *
 * @param meas 当前帧的 IMU 集合；Process() 已检查其非空。
 * @param kf_state 接收候选状态与协方差的 ESKF。
 * @param N 当前保留窗口的样本数，重算后写回。
 */
inline bool ImuProcess::IMUInit(const MeasureGroup &meas, ESKF &kf_state, int &N) {
    // 阶段 1：维护初始化样本窗口。
    if (b_first_frame_) {
        Reset();
        b_first_frame_ = false;
    }
    if (init_options_.require_lidar_stationarity) {
        if (!AppendCandidate(meas)) {
            ClearCandidate();
            return false;
        }
    } else {
        for (const auto &imu : meas.imu_) init_samples_.push_back(imu);
        const double retention_duration = std::max(1.0, 5.0 * init_options_.min_duration);
        const double oldest_allowed = init_samples_.back()->timestamp - retention_duration;
        while (init_samples_.size() > 1 && init_samples_[1]->timestamp <= oldest_allowed) init_samples_.pop_front();
    }

    // 阶段 2：重算静止统计和样本数。
    mean_acc_.setZero();
    mean_gyr_.setZero();
    for (const auto &imu : init_samples_) {
        mean_acc_ += imu->linear_acceleration;
        mean_gyr_ += imu->angular_velocity;
    }
    mean_acc_ /= static_cast<double>(init_samples_.size());
    mean_gyr_ /= static_cast<double>(init_samples_.size());
    cov_acc_.setZero();
    cov_gyr_.setZero();
    for (const auto &imu : init_samples_) {
        const Vec3d da = imu->linear_acceleration - mean_acc_;
        const Vec3d dg = imu->angular_velocity - mean_gyr_;
        cov_acc_ += da.cwiseProduct(da);
        cov_gyr_ += dg.cwiseProduct(dg);
    }
    const double denominator = std::max<std::size_t>(1, init_samples_.size() - 1);
    cov_acc_ /= denominator;
    cov_gyr_ /= denominator;
    N = static_cast<int>(init_samples_.size());

    if (init_options_.require_lidar_stationarity) {
        if (N < init_options_.min_samples ||
            init_samples_.back()->timestamp - init_samples_.front()->timestamp < init_options_.min_duration) {
            return false;
        }
        if (!InitializationReady() || !StationaryWindow()) {
            // 运动窗口不再参与下一次估计，避免将刹车和停车后的样本混成错误零偏。
            ClearCandidate();
            return false;
        }
        init_scans_.clear();
    } else if (!InitializationReady()) {
        return false;
    }

    // 阶段 3：写入姿态重力和零偏。
    // 将静止统计结果写入ESKF：用加速度均值对齐初始姿态，重力固定在世界系-z，角速度均值为陀螺零偏。
    auto init_state = kf_state.GetX();
    init_state.timestamp_ = meas.imu_.back()->timestamp;
    // [imu-init-orientation]
    const double mean_acc_norm = mean_acc_.norm();
    if (mean_acc_norm > 1e-6) {
        const Vec3d acc_dir = mean_acc_ / mean_acc_norm;
        const SO3 gravity_alignment(Quatd::FromTwoVectors(acc_dir, Vec3d::UnitZ()).normalized());
        const double initial_yaw_rad = init_options_.initial_yaw_deg * M_PI / 180.0;
        const SO3 heading_alignment = SO3::exp(Vec3d(0.0, 0.0, initial_yaw_rad));
        init_state.rot_ = heading_alignment * gravity_alignment;
    }
    initial_rotation_ = init_state.rot_;
    // [imu-init-orientation]

    // [imu-init-gravity-bias]
    init_state.grav_ = Vec3d(0.0, 0.0, -G_m_s2);
    init_state.bg_ = mean_gyr_;
    init_state.ba_ = Vec3d::Zero();
    kf_state.ChangeX(init_state);
    // [imu-init-gravity-bias]

    // 计算并缓存IMU缩放因子
    // meas_acc_scale_ = G_m_s2 / mean_acc_.norm();  // TODO，解决冲突

    // 阶段 4：设置初始协方差和跨帧端点。
    // Keep the initial covariance tight; the full ESKF lets lidar pose residuals update
    // velocity/bias/gravity through cross-covariance, so a unit prior can inject huge velocity.
    auto init_P = kf_state.GetP();
    init_P.setIdentity();
    init_P *= 1e-4;
    init_P.block<NavState::kBlockDim, NavState::kBlockDim>(NavState::kBgIdx, NavState::kBgIdx) =
        0.0001 * Mat3d::Identity();
    init_P.block<NavState::kBlockDim, NavState::kBlockDim>(NavState::kBaIdx, NavState::kBaIdx) =
        0.001 * Mat3d::Identity();
    init_P.block<NavState::kBlockDim, NavState::kBlockDim>(NavState::kGravIdx, NavState::kGravIdx) =
        1e-8 * Mat3d::Identity();
    kf_state.ChangeP(init_P);

    // LOG(INFO) << "P diag: " << init_P.diagonal().transpose();

    // 缓存当前批次最后一条IMU，供后续点云去畸变形成跨帧积分区间。
    last_imu_ = meas.imu_.back();
    return true;
}

// [imu-init-ready]
inline bool ImuProcess::InitializationReady() const {
    if (init_samples_.size() < static_cast<std::size_t>(std::max(1, init_options_.min_samples))) return false;
    if (init_samples_.back()->timestamp - init_samples_.front()->timestamp < init_options_.min_duration) return false;
    const double gyro_std = std::sqrt(std::max(0.0, cov_gyr_.maxCoeff()));
    const double acc_std = std::sqrt(std::max(0.0, cov_acc_.maxCoeff()));
    const double mean_acc_norm = mean_acc_.norm();
    return mean_gyr_.norm() <= init_options_.max_mean_gyro_norm && gyro_std <= init_options_.max_gyro_std &&
           acc_std <= init_options_.max_acc_std && mean_acc_norm >= init_options_.min_mean_acc_norm &&
           mean_acc_norm <= init_options_.max_mean_acc_norm;
}
// [imu-init-ready]

/**
 * @brief 先积分 IMU，再将满足时间条件的点补偿到扫描结束时刻。
 *
 * @par 主要流程
 * 1. <b>建立跨帧积分起点</b>：接入上一批末条 IMU，以实际滤波状态时刻保存首个位姿并应用可选滤波。
 * 2. <b>逐区间预测并保存位姿</b>：使用相邻量测均值，仅积分状态尚未覆盖且不超出扫描末的区间。
 * 3. <b>补齐扫描末并保存桥接状态</b>：预测剩余正时间间隔，记录扫描末状态及下一帧端点。
 * 4. <b>排序并反向补偿点坐标</b>：按时间遍历 IMU 位姿和激光点，将合格点变换至扫描末的雷达系。
 *
 * 以下名称与函数体中的“阶段 1”至“阶段 4”对应，可按阶段定位源码。
 *
 * @note 积分起点取 kf_state 的真实时间戳；PredictTo() 不将负间隔改成正向积分。
 * 点内 time 使用毫秒，位姿 offset_time 使用秒；仅补偿落在有效预测区间内的点，包含区间起点。
 * pcl_out 与 meas.scan_ 共享点云，排序及坐标更新会修改该点云对象。
 *
 * @param meas 当前激光帧和同步 IMU，调用者保证 IMU 非空且已经初始化。
 * @param kf_state 被推进的 ESKF 状态。
 * @param pcl_out 输出点云；进入补偿分支的点表达在扫描末雷达系。
 */
inline void ImuProcess::UndistortPcl(const MeasureGroup &meas, ESKF &kf_state, CloudPtr &pcl_out) {
    // 阶段 1：建立跨帧积分起点。
    /*** add the imu_ of the last frame-tail to the of current frame-head ***/
    // 这里把上一帧最后一个IMU插到当前帧IMU序列头部，是为了形成跨帧的第一个积分区间。
    // 否则当前帧起点到第一条IMU之间会缺少约束，点云开头附近的运动补偿容易不连续。
    // [imu-cross-frame-bridge]
    auto v_imu = meas.imu_;
    v_imu.push_front(last_imu_);
    // [imu-cross-frame-bridge]

    // 点云时间戳使用“本帧扫描开始时刻”为零点，后面保存IMU位姿时也统一转成该相对时间。
    const double &pcl_beg_time = meas.lidar_begin_time_;
    const double &pcl_end_time = meas.lidar_end_time_;

    /*** Initialize IMU pose ***/
    // imu_pose_保存一串按时间排列的IMU状态，后面会用它把点云按时间分段补偿。
    // Preserve the seed state's epoch, including a partial initialization interval.
    auto imu_state = kf_state.GetX();
    imu_pose_.clear();
    imu_pose_.emplace_back(imu_state.timestamp_ - pcl_beg_time, acc_s_last_, angvel_last_,
                           imu_state.vel_, imu_state.pos_, imu_state.rot_.matrix());

    /*** forward propagation at each imu_ point ***/
    Vec3d angvel_avr, acc_avr, acc_imu, vel_imu, pos_imu;
    Mat3d R_imu;

    double dt = 0;
    Vec3d acc = Vec3d::Zero();
    Vec3d gyro = Vec3d::Zero();

    if (use_imu_filter_) {
        // 容器拷贝仍共享IMU对象；解引用赋值会改写meas或last_imu_指向的同一对象。
        for (auto &imu : v_imu) {
            auto imu_f = filter_.Filter(*imu);
            *imu = imu_f;
        }
    }

    // 阶段 2：逐区间预测并保存位姿。
    for (auto it_imu = v_imu.begin(); it_imu < (v_imu.end() - 1); it_imu++) {
        // 每次取相邻两条IMU量测，构成一个积分区间 [head, tail]。
        // 后面用两端量测的平均值作为这个区间内的近似输入。
        auto &&head = *(it_imu);
        auto &&tail = *(it_imu + 1);

        if (tail->timestamp < last_lidar_end_time_) {
            // 这个区间完全落在上一帧Lidar结束之前，对当前帧补偿没有贡献。
            continue;
        }

        // [imu-interval-end]
        angvel_avr = .5 * (head->angular_velocity + tail->angular_velocity);
        acc_avr = .5 * (head->linear_acceleration + tail->linear_acceleration);

        // 先把加速度计量测缩放到标定尺度，再交给ESKF预测；角速度这里没有做额外缩放。
        acc_avr = ScaleAccelerationForPrediction(acc_avr);  // 使用缓存的缩放因子进行加速度计标定
        // The state epoch, not the previous raw IMU, owns the integration frontier.
        // Clip an interval straddling scan end instead of integrating beyond it.
        const double interval_end = std::min(tail->timestamp, pcl_end_time);
        dt = interval_end - kf_state.GetX().timestamp_;

        acc = acc_avr;
        gyro = angvel_avr;

        if (dt <= 0.0) {
            continue;
        }
        // [imu-interval-end]

        const double warn_dt = std::max(0.1, 1.5 * static_cast<double>(lo::lidar_time_interval));
        if (dt > warn_dt) {
            LOG(WARNING) << "event=IMU_LONG_INTERVAL IMU 递推间隔过长 dt_sec=" << dt << ", lidar: " << pcl_beg_time << " -> "
                         << pcl_end_time;
            std::ostringstream message;
            message << "IMU 递推间隔过长: interval_sec=" << dt
                    << ", warning_threshold_sec=" << warn_dt;
            debug_event::EmitThrottled("long_imu_propagation_interval", message.str(),
                                       std::chrono::seconds(1));
        }
        // Q_ 使用初始化通过后选定的预测噪声尺度，以及配置的零偏过程噪声。
        // cov_gyr_ / cov_acc_ 此时已由 Process() 从静止统计切换为配置值。
        Q_.block<3, 3>(0, 0).diagonal() = cov_gyr_;
        Q_.block<3, 3>(3, 3).diagonal() = cov_acc_;
        Q_.block<3, 3>(6, 6).diagonal() = cov_bias_gyr_;
        Q_.block<3, 3>(9, 9).diagonal() = cov_bias_acc_;
        kf_state.PredictTo(interval_end, Q_, gyro, acc);
        if (post_predict_callback_) {
            post_predict_callback_(kf_state, kf_state.GetX().timestamp_);
        }

        // LOG(INFO) << "gyro: " << gyro.transpose() << ", dt: " << dt;

        // LOG(INFO) << "acc: " << acc.transpose() << " grav: " << kf_state.GetX().grav_.norm()
        //           << ", vel: " << kf_state.GetX().vel_.transpose() << ", dt: " << dt;

        /* save the poses at each IMU measurements */
        imu_state = kf_state.GetX();
        // 保存去零偏后的角速度，以及转到世界系并扣除重力后的加速度。
        // 这些量后面会用于把区间内的点外推到其真实采集时刻。
        angvel_last_ = angvel_avr - imu_state.bg_;
        acc_s_last_ = imu_state.rot_ * (acc_avr - imu_state.ba_);
        for (int i = 0; i < 3; i++) {
            acc_s_last_[i] += imu_state.grav_[i];  // 去除重力向量
        }
        // 思考：为什么用的平均加速度/角速度，而时间戳不是用的中间时间戳，而是尾端时间戳
        // 1.ESKF预测使用的是前向欧拉积分：kf_state.Predict(dt, Q_, gyro, acc)
        // 2.在 [head_timestamp, tail_timestamp] 区间内，使用平均的输入值进行积分
        // 3.但积分结果对应的是区间末端的状态
        const double offs_t = imu_state.timestamp_ - pcl_beg_time;
        imu_pose_.emplace_back(
            Pose6D(offs_t, acc_s_last_, angvel_last_, imu_state.vel_, imu_state.pos_, imu_state.rot_.matrix()));
    }

    // 阶段 3：补齐扫描末并保存桥接状态。
    /*** 计算帧结束时刻的位姿预测，确保IMU积分覆盖整个点云扫描周期 ***/
    // Integrate only the remaining positive interval; never turn a negative
    // difference into a forward prediction beyond the scan end.
    // [imu-predict-scan-end]
    if (kf_state.PredictTo(pcl_end_time, Q_, gyro, acc) && post_predict_callback_) {
        post_predict_callback_(kf_state, kf_state.GetX().timestamp_);
    }
    // [imu-predict-scan-end]

    imu_state = kf_state.GetX();  // 获取最终的位姿状态（作为运动补偿的参考帧）
    last_imu_ = meas.imu_.back();
    last_lidar_end_time_ = pcl_end_time;

    // 阶段 4：排序并反向补偿点坐标。
    /*** 按时间戳对点云进行排序，便于后续按时间区间进行运动补偿 ***/
    pcl_out = meas.scan_;
    std::sort(pcl_out->points.begin(), pcl_out->points.end(),
              [](const PointType &p1, const PointType &p2) { return p1.time < p2.time; });

    /*** 开始点云运动畸变补偿（从后向前传播）***/
    // 点云已经按时间升序排序。这里从最后一个点往前处理，和“补偿到扫描结束时刻”的方向一致。
    // 外层循环按相邻IMU位姿划分时间区间，内层循环处理落在该区间内的点。
    if (pcl_out->empty()) {
        return;
    }
    // 反向遍历到首点，同一时间的回波按相同的位姿补偿。
    auto it_pcl = pcl_out->points.rbegin();
    for (auto it_kp = imu_pose_.end() - 1; it_kp != imu_pose_.begin(); it_kp--) {
        auto head = it_kp - 1;  // 当前时间区间起始位姿
        auto tail = it_kp;      // 当前时间区间结束位姿
        // 对落在 [head, tail] 内的点，用区间起点状态加上该区间的速度/加速度外推点的采集位姿。
        // 获取区间起始时刻的运动状态
        R_imu = (head->rot);
        vel_imu = (head->vel);
        pos_imu = (head->pos);
        acc_imu = (tail->acc);     // 区间内的加速度（平均）
        angvel_avr = (tail->gyr);  // 区间内的角速度（平均）
        // 处理当前时间区间内且满足下面循环条件的点。
        // [imu-point-time-gate]
        for (; it_pcl != pcl_out->points.rend() && it_pcl->time * 1e-3 >= head->offset_time; ++it_pcl) {
            // 点的time通常是毫秒，这里转成秒，并得到它相对当前IMU区间起点head的时间差。
            dt = it_pcl->time * 1e-3 - head->offset_time;

            /// dt 有时候存在非法数据
            if (dt < 0 || dt > lo::lidar_time_interval) {
                // LOG(WARNING) << "find abnormal dt in cloud: " << dt;
                continue;
            }
            // [imu-point-time-gate]

            /* Transform to the 'end' frame, using only the rotation
             * Note: Compensation direction is INVERSE of Frame's moving direction
             * So if we want to compensate a point at timestamp-i to the frame-e
             * p_compensate = R_imu_e ^ T * (R_i * P_i + T_ei) where T_ei is represented in global frame */
            // [gj-2025-11-26] 修正：使用 0.5*dt 以匹配 exp 的 2*scale*|vec| 定义
            // R_i表示该点采集时刻的IMU姿态：从区间起点姿态R_imu按角速度积分dt得到。
            // [imu-point-rotation]
            Mat3d R_i(R_imu * math::exp(angvel_avr, 0.5 * dt).matrix());  // 计算点采集时刻的IMU旋转矩阵
            // [imu-point-rotation]
            // Mat3d R_i(R_imu * math::exp(angvel_avr, dt).matrix());

            Vec3d P_i(it_pcl->x, it_pcl->y, it_pcl->z);  // 点云原始位置
            // T_ei是“点采集时刻IMU位置”相对“扫描结束时刻IMU位置”的位移，表达在世界系。
            // 随后的p_compensate分三步：
            // 1. 用外参把原始Lidar点P_i转到IMU系；
            // 2. 用点采集时刻的IMU位姿变到世界系，并平移到扫描结束参考位置；
            // 3. 用扫描结束时刻的IMU位姿和外参逆变换，回到扫描结束时刻的Lidar系。
            // [imu-point-compensation]
            Vec3d T_ei(pos_imu + vel_imu * dt + 0.5 * acc_imu * dt * dt -
                       imu_state.pos_);  // p_world_imu(t) - p_world_imu(end)，表达在世界系。
            Vec3d p_compensate = R_lidar_imu_.transpose() *
                                 (imu_state.rot_.inverse() * (R_i * (R_lidar_imu_ * P_i + t_lidar_mu_) + T_ei) -
                                  t_lidar_mu_);  // 执行运动补偿变换（将点补偿到扫描结束时刻）
            // [imu-point-compensation]

            // 更新点云坐标
            it_pcl->x = p_compensate(0);
            it_pcl->y = p_compensate(1);
            it_pcl->z = p_compensate(2);
        }
    }
}

/**
 * @brief 根据初始化状态分派 IMU 统计或正常去畸变。
 *
 * @par 主要流程
 * 1. <b>检查IMU输入</b>：没有同步 IMU 时直接返回。
 * 2. <b>推进初始化并结束本次调用</b>：重算候选状态，检查静止门槛，通过后设置预测噪声和加速度单位尺度。
 * 3. <b>执行已初始化帧的去畸变</b>：仅在进入本次调用前已完成初始化时，预测 ESKF 并写入点云。
 *
 * 以下名称与函数体中的“阶段 1”至“阶段 3”对应，可按阶段定位源码。
 *
 * @note 阶段 2 和阶段 3 是互斥路径：即使本次刚通过初始化，仍从初始化分支返回，下一次调用才去畸变。
 * 初始化分支不写入 scan，不能把“初始化完成”理解为本帧已有去畸变输出。
 *
 * @param meas 当前激光帧及同步 IMU。
 * @param kf_state 初始化和正常预测均可能修改的滤波器。
 * @param scan 正常去畸变路径写入的点云。
 */
inline void ImuProcess::Process(const MeasureGroup &meas, ESKF &kf_state, CloudPtr &scan) {
    // 阶段 1：检查IMU输入。
    if (meas.imu_.empty()) {
        if (imu_need_init_ && init_options_.require_lidar_stationarity) ClearCandidate();
        // 没有IMU时无法初始化或去畸变，直接跳过当前帧。
        return;
    }

    // 阶段 2：推进初始化并结束本次调用。
    // [imu-init-ready-transition]
    if (imu_need_init_) {
        // 初始化阶段每来一帧Lidar，就把该帧对应的IMU继续累积到均值/方差估计里。
        if (IMUInit(meas, kf_state, init_iter_num_)) {
            auto imu_state = kf_state.GetX();
            // cov_acc_ *= pow(meas_acc_scale_, 2);  // 使用缓存的缩放因子，方差则需要平方
            // 就绪后清除标志；本次仍从初始化分支末尾返回，后续调用才进入去畸变。
            imu_need_init_ = false;
            // [imu-init-ready-transition]

            // 最终预测噪声使用外部配置的尺度参数，避免静止初始化统计值过小导致滤波器过度自信。
            // 这发生在 InitializationReady() 的所有条件通过后。
            // 前面 IMUInit() 里在线估计出来的 cov_acc_ / cov_gyr_，到了这里会被外部配置的 cov_acc_scale_ / cov_gyr_scale_ 覆盖掉。
            cov_acc_ = cov_acc_scale_;
            cov_gyr_ = cov_gyr_scale_;
            const double mean_acc_norm = mean_acc_.norm();

            // 根据静止时加速度均值的模长推断原始加速度单位：
            // - 接近1：认为输入单位是g，预测前需要乘9.81转成m/s^2；
            // - 接近9.81：认为输入已经是m/s^2，不再缩放；
            // - 其他范围：单位不可信，保持不缩放并给出告警。
            if (mean_acc_norm > 0.5 && mean_acc_norm < 1.5) {
                acc_scale_factor_ = G_m_s2;
            } else if (mean_acc_norm > 7.0 && mean_acc_norm < 12.0) {
                acc_scale_factor_ = 1.0;
            } else {
                acc_scale_factor_ = 1.0;
                LOG(WARNING) << "event=IMU_ACCEL_SCALE_INVALID IMU 初始化加速度均值模长异常 value=" << mean_acc_norm
                             << "，保持加速度计比例不变";
            }

            LOG(INFO) << "event=IMU_INIT_DONE IMU 初始化完成 bg: " << imu_state.bg_.transpose() << ", grav: " << imu_state.grav_.transpose()
                      << ", acc scale: " << acc_scale_factor_ << ", cov_acc: " << cov_acc_.transpose()
                      << ", cov_gyr: " << cov_gyr_.transpose() << ", mean: " << mean_acc_.transpose() << ", "
                      << mean_gyr_.transpose();
        } else {
            // 初始化未完成时继续等待更多IMU样本；当前帧不做点云去畸变输出。
            const double duration = init_samples_.empty()
                                        ? 0.0
                                        : init_samples_.back()->timestamp - init_samples_.front()->timestamp;
            LOG(INFO) << "event=IMU_INIT_WAIT 等待静止条件完成 IMU 初始化 samples=" << init_samples_.size()
                      << ", duration=" << duration << ", gyro_std="
                      << std::sqrt(std::max(0.0, cov_gyr_.maxCoeff())) << ", acc_std="
                      << std::sqrt(std::max(0.0, cov_acc_.maxCoeff()));
        }

        // [imu-init-return-before-deskew]
        return;
    }

    // 阶段 3：执行已初始化帧的去畸变。
    // 正常运行阶段：用当前帧IMU推进ESKF，并把点云补偿到扫描结束时刻。
    Timer::Evaluate([&, this]() { UndistortPcl(meas, kf_state, scan); }, "Undistort Pcl");
    // [imu-init-return-before-deskew]
}
}  // namespace lightning

#endif
