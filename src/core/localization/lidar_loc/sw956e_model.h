#pragma once

#include <Eigen/Core>

namespace lightning::loc {

// SW956E geometry in metres. Joint positions are in front_body_link, with
// +X forward, +Y left, +Z up. Pitches rotate local axes about +Y.
struct Sw956ePose {
    bool valid = false;
    Eigen::Vector3d d_front = Eigen::Vector3d::Zero();
    Eigen::Vector3d e_front = Eigen::Vector3d::Zero();
    Eigen::Vector3d f_front = Eigen::Vector3d::Zero();
    Eigen::Vector3d g_front = Eigen::Vector3d::Zero();
    double boom_pitch_rad = 0.0;
    double bucket_pitch_rad = 0.0;
    double steering_rad = 0.0;
    double tilt_length_m = 0.0;
    double lift_length_m = 0.0;

    // Points use the front LiDAR origin and the axes of the rear body after
    // levelling. Candidate volumes include the bucket cavity, not just steel.
    bool Contains(const Eigen::Vector3f& point_body_from_lidar) const;
    bool ContainsUnpadded(const Eigen::Vector3f& point_body_from_lidar) const;
    bool PredictPrevious(const Sw956ePose& prev, const Eigen::Vector3f& p_body,
                         Eigen::Vector3f* previous_body) const;

   private:
    struct Link {
        Eigen::Matrix3f rotation = Eigen::Matrix3f::Identity();
        Eigen::Vector3f origin = Eigen::Vector3f::Zero();
    };
    Link bucket_, boom_;
    enum class Part { None, Bucket, Boom };
    Part Locate(const Eigen::Vector3f& point, float padding, Eigen::Vector3f* local) const;

    friend bool ComputeSw956ePose(double, double, double, Sw956ePose*);
};

// /Boom_Bkt_angle.x and .y in degrees, /Angle_sensor_topic.x in mV.
// The caller is responsible for source-time alignment and freshness.
// Failure invalidates *out, so an older pose cannot silently be reused.
bool ComputeSw956ePose(double daa1_deg, double ade_deg, double steering_mv, Sw956ePose* out);

}  // namespace lightning::loc
