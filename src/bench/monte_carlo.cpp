#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "math/rng.hpp"
#include "sim/simulation.hpp"

using namespace gnc;

namespace {

// Self-contained FIPS 180-4 SHA-256 for byte-identical CSV determinism verification.
std::string sha256_file(const std::string& path) {
    static constexpr std::uint32_t K[64] = {
        0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u, 0x3956c25bu, 0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u,
        0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u, 0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u,
        0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu, 0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
        0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u, 0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u,
        0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u, 0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
        0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u, 0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
        0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u, 0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
        0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u, 0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u};
    auto rotr = [](std::uint32_t x, int n) { return (x >> n) | (x << (32 - n)); };
    std::ifstream in(path, std::ios::binary);
    std::vector<std::uint8_t> msg((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    const std::uint64_t bit_len = static_cast<std::uint64_t>(msg.size()) * 8ull;
    msg.push_back(0x80);
    while ((msg.size() % 64) != 56) msg.push_back(0x00);
    for (int i = 7; i >= 0; --i) msg.push_back(static_cast<std::uint8_t>((bit_len >> (i * 8)) & 0xFFu));

    std::uint32_t H[8] = {0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au,
                          0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u};
    for (std::size_t off = 0; off < msg.size(); off += 64) {
        std::uint32_t w[64]{};
        for (int i = 0; i < 16; ++i) {
            const std::size_t j = off + static_cast<std::size_t>(i * 4);
            w[i] = (std::uint32_t(msg[j]) << 24) | (std::uint32_t(msg[j + 1]) << 16) |
                   (std::uint32_t(msg[j + 2]) << 8) | std::uint32_t(msg[j + 3]);
        }
        for (int i = 16; i < 64; ++i) {
            const std::uint32_t s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
            const std::uint32_t s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16] + s0 + w[i - 7] + s1;
        }
        std::uint32_t a = H[0], b = H[1], c = H[2], d = H[3], e = H[4], f = H[5], g = H[6], h = H[7];
        for (int i = 0; i < 64; ++i) {
            const std::uint32_t S1 = rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25);
            const std::uint32_t ch = (e & f) ^ ((~e) & g);
            const std::uint32_t t1 = h + S1 + ch + K[i] + w[i];
            const std::uint32_t S0 = rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22);
            const std::uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
            const std::uint32_t t2 = S0 + maj;
            h = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
        }
        H[0] += a; H[1] += b; H[2] += c; H[3] += d; H[4] += e; H[5] += f; H[6] += g; H[7] += h;
    }
    std::ostringstream oss;
    oss << std::hex << std::setfill('0');
    for (int i = 0; i < 8; ++i) oss << std::setw(8) << H[i];
    return oss.str();
}

struct McRecord {
    int run = 0;
    std::uint64_t seed = 0;
    SimDispersion disp;
    SimSummary sum;
};

SimDispersion sample_dispersion(std::uint64_t seed) {
    Rng r = Rng(seed).fork(9001);
    auto trunc_norm = [&](double bound) {
        return std::clamp(r.normal(0.0, bound / 2.2), -bound, bound);
    };
    SimDispersion d;
    d.d_gamma_deg = trunc_norm(0.30);
    d.d_azimuth_deg = trunc_norm(1.20);
    d.rho_scale = 1.0 + trunc_norm(0.15);
    d.dry_mass_scale = 1.0 + trunc_norm(0.035);
    d.flap_eff_scale = 1.0 + trunc_norm(0.10);
    d.shear_speed = r.uniform(0.0, 14.0);
    d.shear_dir_deg = r.uniform(0.0, 360.0);
    return d;
}

bool write_mc_csv(const std::string& path, const std::vector<McRecord>& recs) {
    std::filesystem::create_directories(std::filesystem::path(path).parent_path());
    std::ofstream f(path, std::ios::binary);
    if (!f) return false;
    f << "run,seed,d_gamma_deg,d_az_deg,rho_scale,dry_mass_scale,flap_eff,shear_mps,shear_dir_deg,"
         "caught,aborted,splashed,crashed,tower_hit,pin_rad_err,pin_alt_err,catch_vz,catch_tilt_deg,"
         "min_clearance,peak_qdot,peak_qdyn,blackout_s,ekf_bo_err,ekf_ldr_err,horiz_2km,prop_used,flight_s\n";
    f << std::fixed << std::setprecision(6);
    for (const auto& r : recs) {
        const auto& d = r.disp;
        const auto& s = r.sum;
        f << r.run << ',' << r.seed << ',' << d.d_gamma_deg << ',' << d.d_azimuth_deg << ',' << d.rho_scale << ','
          << d.dry_mass_scale << ',' << d.flap_eff_scale << ',' << d.shear_speed << ',' << d.shear_dir_deg << ','
          << (s.caught ? 1 : 0) << ',' << (s.aborted ? 1 : 0) << ',' << (s.splashed_down ? 1 : 0) << ','
          << (s.crashed ? 1 : 0) << ',' << (s.tower_collision ? 1 : 0) << ',' << s.pin_radial_err << ','
          << s.pin_alt_err << ',' << s.catch_vz << ',' << s.catch_tilt_deg << ',' << s.min_tower_clearance << ','
          << s.peak_qdot << ',' << s.peak_qdyn << ',' << s.blackout_duration << ',' << s.ekf_err_blackout_exit << ','
          << s.ekf_err_lidar_05s << ',' << s.horiz_range_at_2km << ',' << s.propellant_used << ',' << s.flight_time << '\n';
    }
    return f.good();
}

struct McStats {
    int total = 0, caught = 0, aborted = 0, safe_divert = 0, crashed = 0, tower_hits = 0;
    double pin_mean = 0.0, pin_p50 = 0.0, pin_p95 = 0.0, pin_max = 0.0;
    double vz_mean = 0.0, tilt_mean = 0.0, tilt_p95 = 0.0;
    double qdot_max = 0.0, qdyn_max = 0.0, prop_mean = 0.0, prop_p95 = 0.0;
    double min_clr = 1e9, ekf_bo_p95 = 0.0, ekf_ldr_p95 = 0.0;
};

double percentile(std::vector<double> v, double p) {
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    const double idx = p * static_cast<double>(v.size() - 1);
    const auto i0 = static_cast<std::size_t>(std::floor(idx));
    const auto i1 = std::min(i0 + 1, v.size() - 1);
    const double t = idx - static_cast<double>(i0);
    return v[i0] + t * (v[i1] - v[i0]);
}

McStats summarize(const std::vector<McRecord>& recs) {
    McStats st;
    st.total = static_cast<int>(recs.size());
    std::vector<double> pins, tilts, props, bo_errs, ldr_errs;
    for (const auto& r : recs) {
        const auto& s = r.sum;
        if (s.caught) {
            ++st.caught;
            pins.push_back(s.pin_radial_err);
            st.pin_mean += s.pin_radial_err;
            st.pin_max = std::max(st.pin_max, s.pin_radial_err);
            st.vz_mean += s.catch_vz;
            st.tilt_mean += s.catch_tilt_deg;
            tilts.push_back(s.catch_tilt_deg);
            props.push_back(s.propellant_used);
            st.prop_mean += s.propellant_used;
        }
        if (s.aborted) ++st.aborted;
        if (s.aborted && s.splashed_down && !s.tower_collision) ++st.safe_divert;
        if (s.crashed) ++st.crashed;
        if (s.tower_collision) ++st.tower_hits;
        st.qdot_max = std::max(st.qdot_max, s.peak_qdot);
        st.qdyn_max = std::max(st.qdyn_max, s.peak_qdyn);
        st.min_clr = std::min(st.min_clr, s.min_tower_clearance);
        if (s.ekf_err_blackout_exit > 0.0) bo_errs.push_back(s.ekf_err_blackout_exit);
        if (s.ekf_err_lidar_05s > 0.0) ldr_errs.push_back(s.ekf_err_lidar_05s);
    }
    if (st.caught > 0) {
        st.pin_mean /= st.caught;
        st.vz_mean /= st.caught;
        st.tilt_mean /= st.caught;
        st.prop_mean /= st.caught;
        st.pin_p50 = percentile(pins, 0.50);
        st.pin_p95 = percentile(pins, 0.95);
        st.tilt_p95 = percentile(tilts, 0.95);
        st.prop_p95 = percentile(props, 0.95);
    }
    st.ekf_bo_p95 = percentile(bo_errs, 0.95);
    st.ekf_ldr_p95 = percentile(ldr_errs, 0.95);
    return st;
}

}  // namespace

int main(int argc, char** argv) {
    int n_runs = 20;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--runs") == 0 && i + 1 < argc) n_runs = std::atoi(argv[++i]);
    }
    const auto t0 = std::chrono::steady_clock::now();

    // 1. Run nominal Preset 1 to record telemetry & extract the nominal open-loop bank schedule.
    std::printf("Running nominal Preset 1 baseline...\n");
    SimConfig nom_cfg = make_preset_config(PresetId::NominalCatch, 42, GuidanceMode::ClosedLoopScvx);
    Simulation nom_sim(nom_cfg);
    const SimSummary nom_sum = nom_sim.run_to_completion();
    nom_sim.write_telemetry_csv("data/flight_telemetry.csv");
    const std::vector<std::array<double, 2>> ol_bank = nom_sim.extract_open_loop_bank();
    std::printf("  Nominal catch=%d pin_r=%.4fm vz=%.3fm/s tilt=%.3fdeg clr=%.2fm\n",
                nom_sum.caught ? 1 : 0, nom_sum.pin_radial_err, nom_sum.catch_vz,
                nom_sum.catch_tilt_deg, nom_sum.min_tower_clearance);

    // 2. Run N paired dispersed simulations (ClosedLoopScvx vs. OpenLoopPid) in parallel.
    std::vector<McRecord> scvx_recs(static_cast<std::size_t>(n_runs));
    std::vector<McRecord> pid_recs(static_cast<std::size_t>(n_runs));
    const unsigned n_threads = std::max(1u, std::thread::hardware_concurrency());
    std::atomic<int> next_idx{0};
    std::atomic<int> completed{0};

    std::printf("Launching %d paired Monte Carlo runs across %u threads...\n", n_runs, n_threads);
    std::fflush(stdout);

    auto worker = [&]() {
        while (true) {
            const int i = next_idx.fetch_add(1);
            if (i >= n_runs) break;
            const std::uint64_t seed = 10000ull + static_cast<std::uint64_t>(i) * 7919ull;
            const SimDispersion disp = sample_dispersion(seed);

            // Closed-loop NPCG + SCvx + DARE LQR.
            {
                SimConfig c;
                c.preset = PresetId::NominalCatch;
                c.mode = GuidanceMode::ClosedLoopScvx;
                c.seed = seed;
                c.disp = disp;
                c.record_telemetry = false;
                Simulation sim(c);
                scvx_recs[static_cast<std::size_t>(i)] = {i, seed, disp, sim.run_to_completion()};
            }
            // Open-loop bank + open-loop flip + fixed-gain PID baseline.
            {
                SimConfig c;
                c.preset = PresetId::NominalCatch;
                c.mode = GuidanceMode::OpenLoopPid;
                c.seed = seed;
                c.disp = disp;
                c.record_telemetry = false;
                c.open_loop_bank = &ol_bank;
                Simulation sim(c);
                pid_recs[static_cast<std::size_t>(i)] = {i, seed, disp, sim.run_to_completion()};
            }
            const int done = completed.fetch_add(1) + 1;
            if (done % 5 == 0 || done == n_runs) {
                std::printf("  Completed %d / %d paired runs\n", done, n_runs);
                std::fflush(stdout);
            }
        }
    };

    std::vector<std::thread> pool;
    for (unsigned t = 0; t < n_threads; ++t) pool.emplace_back(worker);
    for (auto& th : pool) th.join();

    write_mc_csv("data/monte_carlo_scvx.csv", scvx_recs);
    write_mc_csv("data/monte_carlo_pid.csv", pid_recs);

    const McStats st_scvx = summarize(scvx_recs);
    const McStats st_pid = summarize(pid_recs);

    {
        std::ofstream sf("data/monte_carlo_summary.csv", std::ios::binary);
        sf << "controller,runs,caught,catch_rate_pct,aborted,safe_divert,crashed,tower_hits,"
              "pin_mean_m,pin_p50_m,pin_p95_m,pin_max_m,vz_mean_mps,tilt_mean_deg,tilt_p95_deg,"
              "min_clearance_m,peak_qdot_mw,peak_qdyn_kpa,ekf_bo_p95_m,ekf_ldr_p95_m,prop_mean_kg,prop_p95_kg\n";
        sf << std::fixed << std::setprecision(6);
        auto dump = [&](const char* name, const McStats& st) {
            const double rate = 100.0 * st.caught / std::max(st.total, 1);
            sf << name << ',' << st.total << ',' << st.caught << ',' << rate << ',' << st.aborted << ','
               << st.safe_divert << ',' << st.crashed << ',' << st.tower_hits << ',' << st.pin_mean << ','
               << st.pin_p50 << ',' << st.pin_p95 << ',' << st.pin_max << ',' << st.vz_mean << ','
               << st.tilt_mean << ',' << st.tilt_p95 << ',' << st.min_clr << ',' << st.qdot_max * 1e-6 << ','
               << st.qdyn_max * 1e-3 << ',' << st.ekf_bo_p95 << ',' << st.ekf_ldr_p95 << ','
               << st.prop_mean << ',' << st.prop_p95 << '\n';
        };
        dump("NPCG_SCvx_LQR", st_scvx);
        dump("OpenLoop_PID", st_pid);
    }

    const double wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("\n=== Monte Carlo Campaign Summary (%.1f s wall time) ===\n", wall_s);
    std::printf("  NPCG+SCvx+LQR: caught=%d/%d (%.1f%%) safe_divert=%d hits=%d | pin p50=%.3fm p95=%.3fm max=%.3fm | "
                "tilt_p95=%.2fdeg | min_clr=%.2fm | prop_mean=%.0fkg\n",
                st_scvx.caught, st_scvx.total, 100.0 * st_scvx.caught / st_scvx.total, st_scvx.safe_divert,
                st_scvx.tower_hits, st_scvx.pin_p50, st_scvx.pin_p95, st_scvx.pin_max, st_scvx.tilt_p95,
                st_scvx.min_clr, st_scvx.prop_mean);
    std::printf("  OpenLoop+PID : caught=%d/%d (%.1f%%) safe_divert=%d hits=%d | pin p50=%.3fm p95=%.3fm max=%.3fm | "
                "tilt_p95=%.2fdeg | min_clr=%.2fm\n",
                st_pid.caught, st_pid.total, 100.0 * st_pid.caught / st_pid.total, st_pid.safe_divert,
                st_pid.tower_hits, st_pid.pin_p50, st_pid.pin_p95, st_pid.pin_max, st_pid.tilt_p95,
                st_pid.min_clr);
    std::printf("SHA-256 flight_telemetry.csv    : %s\n", sha256_file("data/flight_telemetry.csv").c_str());
    std::printf("SHA-256 monte_carlo_scvx.csv    : %s\n", sha256_file("data/monte_carlo_scvx.csv").c_str());
    std::printf("SHA-256 monte_carlo_pid.csv     : %s\n", sha256_file("data/monte_carlo_pid.csv").c_str());
    std::printf("SHA-256 monte_carlo_summary.csv : %s\n", sha256_file("data/monte_carlo_summary.csv").c_str());
    return 0;
}
