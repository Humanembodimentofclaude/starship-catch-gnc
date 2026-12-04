#include "render/hud.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace gnc::render {

namespace {
constexpr Color kBg{10, 14, 22, 208};
constexpr Color kBorder{52, 74, 102, 230};
constexpr Color kText{224, 234, 246, 255};
constexpr Color kMuted{136, 154, 178, 255};
constexpr Color kCyan{56, 226, 248, 255};
constexpr Color kGreen{52, 228, 152, 255};
constexpr Color kAmber{250, 188, 60, 255};
constexpr Color kRed{248, 74, 86, 255};

void panel_box(int x, int y, int w, int h, const char* title) {
    DrawRectangle(x, y, w, h, kBg);
    DrawRectangleLines(x, y, w, h, kBorder);
    DrawRectangle(x, y, w, 24, {22, 32, 48, 230});
    DrawText(title, x + 10, y + 6, 12, kCyan);
}
}  // namespace

void Hud::draw(const Simulation& sim, const HudState& hs) const {
    const int W = GetScreenWidth();
    const int H = GetScreenHeight();
    draw_top_bar(sim, hs, W);
    draw_left_telemetry(sim, 14, 56, 310, 445);
    draw_flap_panel(sim, 14, 510, 310, 174);
    draw_corridor_panel(sim, W - 364, 56, 350, 270);
    draw_nav_and_catch_panel(sim, W - 364, 336, 350, 348);
    draw_footer(W, H);
}

void Hud::draw_top_bar(const Simulation& sim, const HudState& hs, int W) const {
    DrawRectangle(0, 0, W, 44, {10, 15, 24, 235});
    DrawLine(0, 44, W, 44, kBorder);

    const FlightTelemetry& ft = sim.fsw().telemetry();
    DrawText("STARSHIP CATCH GNC", 16, 12, 18, kCyan);
    DrawText(preset_name(sim.config().preset), 248, 15, 13, kText);

    char mid[160];
    std::snprintf(mid, sizeof(mid), "T+%06.1fs  |  WARP %dx  |  %s  |  %s",
                  sim.time(), hs.warp, view_mode_name(hs.cam), hs.paused ? "PAUSED" : "LIVE");
    DrawText(mid, W / 2 - 120, 15, 13, kAmber);

    // Phase pill on top right.
    const char* ph = phase_name(ft.phase);
    const Color pcol = (ft.phase == FlightPhase::Caught) ? kGreen
                       : (ft.phase == FlightPhase::OffshoreDivert) ? kRed
                       : (ft.active_engines > 0) ? kAmber : kCyan;
    const int pw = MeasureText(ph, 13) + 22;
    DrawRectangle(W - pw - 16, 9, pw, 26, {24, 36, 52, 240});
    DrawRectangleLines(W - pw - 16, 9, pw, 26, pcol);
    DrawText(ph, W - pw - 5, 16, 13, pcol);

    // Prominent centered alert banners for Plasma Blackout, Tower LiDAR Lock, or Catch-Gate Abort.
    int by = 54;
    if (sim.dyn_out().heat.blackout || sim.forced_blackout() || ft.gps_blackout) {
        const char* msg = "S-BAND PLASMA BLACKOUT  //  GPS SEVERED  //  ES-EKF INERTIAL COAST";
        const int mw = MeasureText(msg, 14) + 28;
        DrawRectangle(W / 2 - mw / 2, by, mw, 28, {135, 22, 32, 225});
        DrawRectangleLines(W / 2 - mw / 2, by, mw, 28, kRed);
        DrawText(msg, W / 2 - mw / 2 + 14, by + 7, 14, WHITE);
        by += 34;
    }
    if (ft.abort_active) {
        const char* msg = "CATCH-GATE ABORT ACTIVE  //  OFFSHORE DIVERT (+450 m EAST)";
        const int mw = MeasureText(msg, 14) + 28;
        DrawRectangle(W / 2 - mw / 2, by, mw, 28, {150, 72, 12, 230});
        DrawRectangleLines(W / 2 - mw / 2, by, mw, 28, kAmber);
        DrawText(msg, W / 2 - mw / 2 + 14, by + 7, 14, WHITE);
        by += 34;
    } else if (ft.lidar_locked) {
        const char* msg = "MECHAZILLA TOWER LIDAR LOCKED  //  CM-LEVEL POSE ACTIVE";
        const int mw = MeasureText(msg, 13) + 24;
        DrawRectangle(W / 2 - mw / 2, by, mw, 24, {12, 82, 62, 220});
        DrawRectangleLines(W / 2 - mw / 2, by, mw, 24, kGreen);
        DrawText(msg, W / 2 - mw / 2 + 12, by + 6, 13, WHITE);
    }
}

void Hud::draw_left_telemetry(const Simulation& sim, int x, int y, int w, int h) const {
    panel_box(x, y, w, h, "VEHICLE TELEMETRY & 3-2-1 RAPTOR STATUS");
    const DynOutputs& d = sim.dyn_out();
    const FlightTelemetry& ft = sim.fsw().telemetry();
    const double prop_kg = std::max(0.0, sim.truth().m - sim.vehicle().m_dry);

    int ry = y + 32;
    auto row = [&](const char* k, const char* v, Color vc = kText) {
        DrawText(k, x + 12, ry, 12, kMuted);
        DrawText(v, x + 162, ry, 13, vc);
        ry += 20;
    };
    char buf[64];
    if (d.altitude >= 1000.0) std::snprintf(buf, sizeof(buf), "%.2f km", d.altitude * 1e-3);
    else std::snprintf(buf, sizeof(buf), "%.1f m", d.altitude);
    row("Altitude AGL", buf, kCyan);

    std::snprintf(buf, sizeof(buf), "%.1f m/s (M %.2f)", d.speed, d.aero.mach);
    row("Rel Velocity", buf);
    std::snprintf(buf, sizeof(buf), "%.1f deg / %.1f deg", d.aero.alpha * kRad2Deg, ft.tilt_deg);
    row("AoA / Tilt", buf);
    std::snprintf(buf, sizeof(buf), "%.2f kPa", d.aero.q_dyn * 1e-3);
    row("Dynamic Press", buf, d.aero.q_dyn > 14e3 ? kAmber : kText);
    std::snprintf(buf, sizeof(buf), "%.3f MW/m2", d.heat.q_conv * 1e-6);
    row("Stag Heat Flux", buf, d.heat.q_conv > 0.9e6 ? kRed : (d.heat.q_conv > 0.3e6 ? kAmber : kText));
    std::snprintf(buf, sizeof(buf), "%.0f K  (%.2f g)", d.heat.t_wall, d.gload);
    row("Wall T / G-Load", buf);
    std::snprintf(buf, sizeof(buf), "%.0f kg (%.0f%%)", prop_kg, 100.0 * prop_kg / 22000.0);
    row("Prop Reserve", buf, prop_kg < 3000.0 ? kAmber : kGreen);
    if (ft.range_to_go >= 1000.0) std::snprintf(buf, sizeof(buf), "%.1f km", ft.range_to_go * 1e-3);
    else std::snprintf(buf, sizeof(buf), "%.2f m", ft.range_to_go);
    row("Range to Target", buf);
    std::snprintf(buf, sizeof(buf), "%.1f deg  (%d rev)", ft.bank_cmd_deg, ft.bank_reversals);
    row("Bank / S-Turns", buf);

    // 3-2-1-0 Raptor engine status cluster.
    ry += 8;
    DrawLine(x + 10, ry, x + w - 10, ry, kBorder);
    ry += 8;
    DrawText("RAPTOR 3-2-1-0 SEQUENCE", x + 12, ry, 12, kCyan);
    const int n_act = sim.actuators().active_engines();
    std::snprintf(buf, sizeof(buf), "ACTIVE: %d / 3", n_act);
    DrawText(buf, x + 204, ry, 12, n_act > 0 ? kAmber : kMuted);
    ry += 22;

    const int cx = x + 64, cy = ry + 36;
    DrawCircleLines(cx, cy, 34.0f, kBorder);
    const int ex[3] = {cx, cx + 19, cx - 19};
    const int ey[3] = {cy - 18, cy + 14, cy + 14};
    for (int i = 0; i < 3; ++i) {
        const EngineState& e = sim.actuators().engines()[static_cast<std::size_t>(i)];
        const Color ec = e.running ? kAmber : Color{45, 52, 64, 255};
        DrawCircle(ex[i], ey[i], 12.0f, ec);
        DrawCircleLines(ex[i], ey[i], 12.0f, e.running ? WHITE : kMuted);
        char lbl[8];
        std::snprintf(lbl, sizeof(lbl), "E%d", i + 1);
        DrawText(lbl, ex[i] - 7, ey[i] - 5, 10, e.running ? BLACK : kMuted);
    }

    // Per-engine throttle bars & total thrust.
    for (int i = 0; i < 3; ++i) {
        const EngineState& e = sim.actuators().engines()[static_cast<std::size_t>(i)];
        const int by = ry + 6 + i * 24;
        std::snprintf(buf, sizeof(buf), "E%d %3.0f%%", i + 1, e.running ? e.throttle * 100.0 : 0.0);
        DrawText(buf, x + 114, by, 11, e.running ? kText : kMuted);
        DrawRectangle(x + 174, by + 2, 120, 10, {28, 36, 48, 255});
        if (e.running) {
            DrawRectangle(x + 174, by + 2, static_cast<int>(120.0 * e.throttle), 10, kAmber);
        }
        DrawRectangleLines(x + 174, by + 2, 120, 10, kBorder);
    }
    ry += 84;
    std::snprintf(buf, sizeof(buf), "Total Thrust: %.2f MN  |  SCvx: %d replans (%.1f ms)",
                  sim.actuators().total_thrust() * 1e-6, ft.scvx_replans, ft.scvx_solve_ms);
    DrawText(buf, x + 12, ry, 11, kText);
    ry += 22;

    // Control allocator authority share bar: RCS / FLAPS / TVC.
    DrawText("ALLOCATOR SHARE (RCS / FLAPS / TVC)", x + 12, ry, 11, kMuted);
    ry += 16;
    const int bw = w - 24;
    const int wr = static_cast<int>(bw * ft.rcs_share);
    const int wf = static_cast<int>(bw * ft.flap_share);
    const int wt = std::max(0, bw - wr - wf);
    DrawRectangle(x + 12, ry, wr, 12, kCyan);
    DrawRectangle(x + 12 + wr, ry, wf, 12, kGreen);
    DrawRectangle(x + 12 + wr + wf, ry, wt, 12, kAmber);
    DrawRectangleLines(x + 12, ry, bw, 12, kBorder);
    ry += 16;
    std::snprintf(buf, sizeof(buf), "RCS %2.0f%%   FLAPS %2.0f%%   TVC %2.0f%%",
                  ft.rcs_share * 100.0, ft.flap_share * 100.0, ft.tvc_share * 100.0);
    DrawText(buf, x + 12, ry, 11, kText);
}

void Hud::draw_flap_panel(const Simulation& sim, int x, int y, int w, int h) const {
    panel_box(x, y, w, h, "AERO FLAP DEFLECTIONS (0-90 DEG)");
    const auto& fl = sim.actuators().flap_deg();
    const char* names[4] = {"FL-L", "FL-R", "AFT-L", "AFT-R"};

    // Miniature top-down Starship silhouette on the left.
    const int sx = x + 64, sy = y + 112;
    DrawRectangle(sx - 12, sy - 42, 24, 84, {165, 175, 190, 220});
    DrawTriangle({static_cast<float>(sx), static_cast<float>(sy - 66)},
                 {static_cast<float>(sx - 12), static_cast<float>(sy - 42)},
                 {static_cast<float>(sx + 12), static_cast<float>(sy - 42)}, {190, 200, 214, 220});
    // Live flap span width proportional to sin(deflection).
    auto draw_fl = [&](int fx, int fy, int fh, double deg, bool left) {
        const int span = static_cast<int>(6 + 18 * std::sin(deg * kDeg2Rad));
        const int rx = left ? (fx - span) : fx;
        DrawRectangle(rx, fy, span, fh, kCyan);
        DrawRectangleLines(rx, fy, span, fh, WHITE);
    };
    draw_fl(sx - 12, sy - 38, 18, fl[FL_LEFT], true);
    draw_fl(sx + 12, sy - 38, 18, fl[FL_RIGHT], false);
    draw_fl(sx - 12, sy + 16, 26, fl[AFT_LEFT], true);
    draw_fl(sx + 12, sy + 16, 26, fl[AFT_RIGHT], false);

    // Bars for all 4 flaps.
    for (int i = 0; i < 4; ++i) {
        const int by = y + 40 + i * 34;
        char buf[32];
        std::snprintf(buf, sizeof(buf), "%-5s %4.1f deg", names[i], fl[static_cast<std::size_t>(i)]);
        DrawText(buf, x + 124, by, 12, kText);
        DrawRectangle(x + 124, by + 16, 170, 9, {28, 36, 48, 255});
        const int fill = static_cast<int>(170.0 * std::clamp(fl[static_cast<std::size_t>(i)] / 90.0, 0.0, 1.0));
        DrawRectangle(x + 124, by + 16, fill, 9, kGreen);
        DrawRectangleLines(x + 124, by + 16, 170, 9, kBorder);
    }
}

void Hud::draw_corridor_panel(const Simulation& sim, int x, int y, int w, int h) const {
    panel_box(x, y, w, h, "RE-ENTRY CORRIDOR (V vs HEAT & Q_DYN)");
    const int px = x + 46, py = y + 36, pw = w - 62, ph = h - 72;
    DrawRectangle(px, py, pw, ph, {8, 12, 18, 240});
    DrawRectangleLines(px, py, pw, ph, kBorder);

    // X axis: Velocity 0..8 km/s; Y axis: normalized to limits (0..1.35 of 1.15 MW/m2 & 16 kPa).
    const double v_max = 8.0, y_max = 1.35;
    auto mx = [&](double v_kms) { return px + static_cast<int>(pw * std::clamp(v_kms / v_max, 0.0, 1.0)); };
    auto my = [&](double frac) { return py + ph - static_cast<int>(ph * std::clamp(frac / y_max, 0.0, 1.0)); };

    // Shaded keep-out band above 100% thermal / dynamic-pressure limit.
    const int ylim = my(1.0);
    DrawRectangle(px + 1, py + 1, pw - 2, ylim - py, {140, 26, 36, 70});
    DrawLine(px, ylim, px + pw, ylim, kRed);
    DrawText("LIMIT (1.15 MW/m2 | 16 kPa)", px + 8, ylim - 14, 10, kRed);

    // Gridlines.
    for (int v = 2; v <= 6; v += 2) {
        const int gx = mx(static_cast<double>(v));
        DrawLine(gx, py, gx, py + ph, {32, 42, 58, 160});
        char lbl[16];
        std::snprintf(lbl, sizeof(lbl), "%d", v);
        DrawText(lbl, gx - 4, py + ph + 4, 10, kMuted);
    }
    DrawText("Velocity (km/s)", px + pw / 2 - 38, py + ph + 16, 10, kMuted);
    DrawText("100%", px - 34, ylim - 5, 10, kRed);
    DrawText("50%", px - 28, my(0.5) - 5, 10, kMuted);

    // Plot historical q_conv (amber) and q_dyn (cyan) traces from telemetry log.
    const auto& log = sim.telemetry();
    const std::size_t stride = std::max<std::size_t>(1, log.size() / 220);
    for (std::size_t i = stride; i < log.size(); i += stride) {
        const auto& a = log[i - stride];
        const auto& b = log[i];
        DrawLine(mx(a.speed * 1e-3), my(a.q_conv / 1.15e6), mx(b.speed * 1e-3), my(b.q_conv / 1.15e6), kAmber);
        DrawLine(mx(a.speed * 1e-3), my(a.q_dyn / 16.0e3), mx(b.speed * 1e-3), my(b.q_dyn / 16.0e3), kCyan);
    }
    // Live operating dots.
    const DynOutputs& d = sim.dyn_out();
    DrawCircle(mx(d.speed * 1e-3), my(d.heat.q_conv / 1.15e6), 4.0f, kAmber);
    DrawCircle(mx(d.speed * 1e-3), my(d.aero.q_dyn / 16.0e3), 4.0f, kCyan);

    // Legend.
    DrawRectangle(px + 6, py + ph - 16, 10, 4, kAmber);
    DrawText("q_dot / 1.15 MW", px + 20, py + ph - 20, 10, kAmber);
    DrawRectangle(px + 132, py + ph - 16, 10, 4, kCyan);
    DrawText("q_dyn / 16 kPa", px + 146, py + ph - 20, 10, kCyan);
}

void Hud::draw_nav_and_catch_panel(const Simulation& sim, int x, int y, int w, int h) const {
    panel_box(x, y, w, h, "ES-EKF 3-SIGMA & TOWER CATCH ALIGNMENT");
    const FlightTelemetry& ft = sim.fsw().telemetry();
    const double ekf_err = norm(ft.nav.p - sim.truth().p);
    const double ekf_3s = 3.0 * norm(ft.pos_sigma);
    const double raw_err = norm(ft.raw_imu.p - sim.truth().p);

    int ry = y + 32;
    char buf[96];
    std::snprintf(buf, sizeof(buf), "EKF Pos Err: %6.2f m   |   3-sig: %6.2f m", ekf_err, ekf_3s);
    DrawText(buf, x + 12, ry, 12, ekf_err <= ekf_3s + 0.5 ? kGreen : kAmber);
    ry += 18;
    // Log-scaled EKF 3-sigma bar (0.01 m to 300 m).
    const int bw = w - 24;
    auto log_frac = [](double v) {
        return std::clamp((std::log10(std::max(v, 0.01)) + 2.0) / 4.5, 0.0, 1.0);
    };
    DrawRectangle(x + 12, ry, bw, 11, {24, 32, 44, 255});
    DrawRectangle(x + 12, ry, static_cast<int>(bw * log_frac(ekf_3s)), 11, {40, 165, 220, 190});
    const int ex = x + 12 + static_cast<int>(bw * log_frac(ekf_err));
    DrawRectangle(ex - 2, ry - 2, 4, 15, WHITE);
    DrawRectangleLines(x + 12, ry, bw, 11, kBorder);
    ry += 18;
    std::snprintf(buf, sizeof(buf), "Raw IMU Drift: %7.1f m   |   GPS: %s  LDR: %s",
                  raw_err, sim.sensors().gps_available() ? "OK" : "OUT", ft.lidar_locked ? "LOCK" : "--");
    DrawText(buf, x + 12, ry, 11, kMuted);
    ry += 20;
    DrawLine(x + 10, ry, x + w - 10, ry, kBorder);
    ry += 8;

    // Tower-relative catch alignment crosshair plot.
    const Vec3 pin = sim.true_pin_mid();
    const double pin_rad = std::hypot(pin[0], pin[1]);
    const double pin_alt_err = (-pin[2]) - 115.0;
    const double scale_m = (pin_rad > 30.0) ? 120.0 : ((pin_rad > 4.0) ? 25.0 : 4.0);
    const int cx = x + 104, cy = ry + 110, cr = 86;
    DrawCircle(cx, cy, static_cast<float>(cr), {8, 12, 18, 240});
    DrawCircleLines(cx, cy, static_cast<float>(cr), kBorder);
    DrawCircleLines(cx, cy, static_cast<float>(cr) * 0.5f, {36, 52, 72, 180});
    DrawLine(cx - cr, cy, cx + cr, cy, {42, 58, 78, 180});
    DrawLine(cx, cy - cr, cx, cy + cr, {42, 58, 78, 180});
    // Catch tolerance ring (0.25 m) when zoomed in.
    if (scale_m <= 5.0) {
        const float r_tol = static_cast<float>(cr * (0.25 / scale_m));
        DrawCircleLines(cx, cy, r_tol, kGreen);
    }
    // Tower keep-out half-space line (x = -6.5 m -> South = bottom on N-up chart).
    const int y_ko = cy - static_cast<int>(cr * (-6.5 / scale_m));
    if (y_ko >= cy - cr && y_ko <= cy + cr) {
        DrawLine(cx - cr + 10, y_ko, cx + cr - 10, y_ko, kRed);
        DrawText("TOWER KO", cx - 28, y_ko + 3, 9, kRed);
    }
    // Plot pin position (North up, East right).
    const int px = cx + static_cast<int>(cr * std::clamp(pin[1] / scale_m, -0.96, 0.96));
    const int py = cy - static_cast<int>(cr * std::clamp(pin[0] / scale_m, -0.96, 0.96));
    DrawCircle(px, py, 5.0f, sim.chopsticks().engaged ? kGreen : kAmber);
    DrawCircleLines(px, py, 8.0f, WHITE);
    DrawText("N", cx - 3, cy - cr - 12, 10, kMuted);
    DrawText("E", cx + cr + 4, cy - 5, 10, kMuted);

    // Numeric catch alignment readout on the right side of the crosshair.
    const int rx = x + 206;
    int ty = ry + 14;
    auto cinfo = [&](const char* lbl, const char* val, Color c = kText) {
        DrawText(lbl, rx, ty, 10, kMuted);
        DrawText(val, rx, ty + 12, 13, c);
        ty += 34;
    };
    std::snprintf(buf, sizeof(buf), "%.2f m", pin_rad);
    cinfo("PIN RADIAL ERR", buf, pin_rad < 0.25 ? kGreen : (pin_rad < 1.5 ? kAmber : kText));
    std::snprintf(buf, sizeof(buf), "%+.2f m", pin_alt_err);
    cinfo("PIN ALT ERR", buf, std::fabs(pin_alt_err) < 1.5 ? kGreen : kText);
    std::snprintf(buf, sizeof(buf), "%.2f m/s", sim.truth().v[2]);
    cinfo("SINK RATE", buf);
    std::snprintf(buf, sizeof(buf), "%.1f deg", sim.chopsticks().angle_deg);
    cinfo("CHOPSTICKS", buf, sim.chopsticks().engaged ? kGreen : kCyan);
    std::snprintf(buf, sizeof(buf), "SCALE +-%.0f m", scale_m);
    DrawText(buf, cx - 38, cy + cr + 6, 10, kMuted);
}

void Hud::draw_footer(int W, int H) const {
    DrawRectangle(0, H - 28, W, 28, {10, 15, 24, 232});
    DrawLine(0, H - 28, W, H - 28, kBorder);
    DrawText("[1-5] Presets  [T] Warp 1x-20x  [B] Blackout  [G] Gust  [X] Abort  [E] EKF Ghosts  "
             "[C] Camera  [Space] Pause  [R] Reset  [P] Screenshot  [Esc] Exit",
             16, H - 20, 12, kMuted);
}

}  // namespace gnc::render
