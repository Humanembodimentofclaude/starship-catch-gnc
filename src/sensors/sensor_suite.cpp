#include "sensors/sensor_suite.hpp"

#include <cmath>

#include "physics/vehicle.hpp"

namespace gnc {

SensorSuite::SensorSuite(const SensorConfig& cfg, std::uint64_t seed) : cfg_(cfg) {
    Rng root(seed);
    imu_rng_ = root.fork(1);
    baro_rng_ = root.fork(2);
    gps_rng_ = root.fork(3);
    lidar_rng_ = root.fork(4);
    Rng bias = root.fork(5);
    for (int i = 0; i < 3; ++i) {
        ba_[i] = cfg_.bias_a0 * bias.normal();
        bg_[i] = cfg_.bias_g0 * bias.normal();
    }
}

void SensorSuite::accumulate(double dt, const Vec3& f_body, const Vec3& w_body) {
    dv_ += f_body * dt;
    dth_ += w_body * dt;
    acc_t_ += dt;
}

SensorFrame SensorSuite::sample(double t, const SensorTruth& tr, bool gps_forced_out) {
    SensorFrame fr;
    fr.t = t;
    const double T = acc_t_;
    if (T > 0.0) {
        // Bias random walk over the interval, then white noise with variance sigma^2 / T.
        const double sa = cfg_.sigma_a / std::sqrt(T), sg = cfg_.sigma_g / std::sqrt(T);
        for (int i = 0; i < 3; ++i) {
            ba_[i] += cfg_.sigma_ba * std::sqrt(T) * imu_rng_.normal();
            bg_[i] += cfg_.sigma_bg * std::sqrt(T) * imu_rng_.normal();
        }
        fr.imu.dt = T;
        for (int i = 0; i < 3; ++i) {
            fr.imu.f[i] = dv_[i] / T + ba_[i] + sa * imu_rng_.normal();
            fr.imu.w[i] = dth_[i] / T + bg_[i] + sg * imu_rng_.normal();
        }
    }
    dv_ = Vec3::zero();
    dth_ = Vec3::zero();
    acc_t_ = 0.0;

    constexpr double kEps = 1e-9;
    if (t + kEps >= next_baro_) {
        next_baro_ += 1.0 / cfg_.baro_rate;
        if (tr.mach < 3.5 && tr.altitude < 32000.0) {
            fr.baro_new = true;
            fr.baro_h = tr.altitude + cfg_.baro_sigma * baro_rng_.normal();
        }
    }
    gps_avail_ = !(tr.plasma_blackout || gps_forced_out);
    if (t + kEps >= next_gps_) {
        next_gps_ += 1.0 / cfg_.gps_rate;
        const Vec3 np = vec3(cfg_.gps_sigma_xy * gps_rng_.normal(), cfg_.gps_sigma_xy * gps_rng_.normal(),
                             cfg_.gps_sigma_z * gps_rng_.normal());
        const Vec3 nv = vec3(gps_rng_.normal(), gps_rng_.normal(), gps_rng_.normal()) * cfg_.gps_sigma_v;
        if (gps_avail_) {
            fr.gps_new = true;
            fr.gps_p = tr.p + np;
            fr.gps_v = tr.v + nv;
        }
    }
    if (t + kEps >= next_lidar_) {
        next_lidar_ += 1.0 / cfg_.lidar_rate;
        const double d = norm(tr.p - cfg_.lidar_head);
        const double sp = cfg_.lidar_sigma0 + cfg_.lidar_sigma_k * d;
        const double sq = cfg_.lidar_sigma_att_deg * kDeg2Rad;
        const Vec3 np = vec3(lidar_rng_.normal(), lidar_rng_.normal(), lidar_rng_.normal()) * sp;
        const Vec3 nq = vec3(lidar_rng_.normal(), lidar_rng_.normal(), lidar_rng_.normal()) * sq;
        if (d < cfg_.lidar_range_max) {
            fr.lidar_new = true;
            fr.lidar_range = d;
            fr.lidar_p = tr.p + np;
            fr.lidar_q = normalize(tr.q * quat_exp(nq));
        }
    }
    return fr;
}

}  // namespace gnc
