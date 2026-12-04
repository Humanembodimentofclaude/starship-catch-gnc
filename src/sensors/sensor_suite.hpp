#pragma once
// Multi-rate sensor models. The flight computer sees only SensorFrame packets.
//   IMU   200 Hz  delta-velocity / delta-angle averaged over the sample interval
//   Baro   20 Hz  valid for M < 3.5 and h < 32 km
//   GPS     5 Hz  severed by S-band plasma blackout or a forced outage
//   LiDAR  20 Hz  Mechazilla optical/LiDAR pose when slant range to the tower head < 2 km
#include "math/linalg.hpp"
#include "math/quat.hpp"
#include "math/rng.hpp"

namespace gnc {

struct ImuSample {
    double dt = 0.0;
    Vec3 f = Vec3::zero();   // specific force, body, m/s^2
    Vec3 w = Vec3::zero();   // inertial angular rate, body, rad/s
};

struct SensorFrame {
    double t = 0.0;
    ImuSample imu;
    bool baro_new = false;
    double baro_h = 0.0;
    bool gps_new = false;
    Vec3 gps_p = Vec3::zero(), gps_v = Vec3::zero();
    bool lidar_new = false;
    Vec3 lidar_p = Vec3::zero();
    Quatd lidar_q;
    double lidar_range = 0.0;
    bool pin_contact = false;      // chopstick cradle load cells
    bool abort_cmd = false;        // range-safety / ground abort uplink
};

struct SensorConfig {
    double sigma_a = 0.015;        // m/s^2/sqrt(Hz)
    double sigma_ba = 8e-5;        // m/s^3/sqrt(Hz)
    double sigma_g = 1.2e-4;       // rad/s/sqrt(Hz)
    double sigma_bg = 1.5e-6;      // rad/s^2/sqrt(Hz)
    double bias_a0 = 0.01;         // m/s^2, 1-sigma turn-on accelerometer bias
    double bias_g0 = 2.0e-5;       // rad/s, 1-sigma turn-on gyro bias
    double baro_sigma = 4.0;
    double gps_sigma_xy = 1.8, gps_sigma_z = 3.0, gps_sigma_v = 0.12;
    double lidar_sigma0 = 0.03, lidar_sigma_k = 2e-4, lidar_sigma_att_deg = 0.08;
    double lidar_range_max = 2000.0;
    double baro_rate = 20.0, gps_rate = 5.0, lidar_rate = 20.0;
    Vec3 lidar_head = vec3(-18.0, 0.0, -146.0);   // tower-top sensor head, site NED
};

struct SensorTruth {
    Vec3 p, v;
    Quatd q;
    double altitude, mach;
    bool plasma_blackout;
};

class SensorSuite {
public:
    SensorSuite(const SensorConfig& cfg, std::uint64_t seed);
    void accumulate(double dt, const Vec3& f_body, const Vec3& w_body);
    SensorFrame sample(double t, const SensorTruth& truth, bool gps_forced_out);

    const SensorConfig& config() const { return cfg_; }
    Vec3 accel_bias() const { return ba_; }
    Vec3 gyro_bias() const { return bg_; }
    bool gps_available() const { return gps_avail_; }

private:
    SensorConfig cfg_;
    Rng imu_rng_, baro_rng_, gps_rng_, lidar_rng_;
    Vec3 ba_, bg_;
    Vec3 dv_ = Vec3::zero(), dth_ = Vec3::zero();
    double acc_t_ = 0.0;
    double next_baro_ = 0.0, next_gps_ = 0.0, next_lidar_ = 0.0;
    bool gps_avail_ = true;
};

}  // namespace gnc
