#include <raylib.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <string>

#include "render/hud.hpp"
#include "render/renderer3d.hpp"
#include "sim/simulation.hpp"

using namespace gnc;
using namespace gnc::render;

namespace {

void render_and_capture(Renderer3D& renderer, const Hud& hud, const Simulation& sim, const HudState& hs,
                        const std::string& path) {
    const std::filesystem::path p(path);
    if (p.has_parent_path()) std::filesystem::create_directories(p.parent_path());
    // Render two frames so MSAA framebuffer & swapchain settle before TakeScreenshot reads back.
    for (int f = 0; f < 2; ++f) {
        BeginDrawing();
        renderer.draw_scene(sim, hs.cam, hs.show_ghosts, static_cast<float>(sim.time()));
        hud.draw(sim, hs);
        EndDrawing();
    }
    Image shot = LoadImageFromScreen();
    ExportImage(shot, path.c_str());
    UnloadImage(shot);
    std::printf("Saved screenshot: %s (t=%.1fs, alt=%.1fm, phase=%s)\n", path.c_str(), sim.time(),
                sim.dyn_out().altitude, phase_name(sim.fsw().telemetry().phase));
    std::fflush(stdout);
}

int run_capture_screenshots() {
    SetTraceLogLevel(LOG_WARNING);
    SetConfigFlags(FLAG_MSAA_4X_HINT);
    InitWindow(1280, 720, "Starship Catch GNC - Capture");
    SetTargetFPS(60);

    Renderer3D renderer;
    Hud hud;
    SimConfig cfg = make_preset_config(PresetId::NominalCatch, 42);
    Simulation sim(cfg);

    bool cap_plasma = false, cap_flip = false, cap_catch = false;
    double flip_start_t = -1.0;

    while (!sim.finished() && !WindowShouldClose()) {
        sim.step_gnc_tick();
        const DynOutputs& d = sim.dyn_out();
        const FlightTelemetry& ft = sim.fsw().telemetry();

        if (!cap_plasma && d.heat.blackout && d.altitude < 61000.0 && d.heat.q_conv > 4.5e5) {
            HudState hs;
            hs.warp = 5;
            hs.show_ghosts = true;
            hs.cam = ViewMode::Chase;
            render_and_capture(renderer, hud, sim, hs, "docs/screenshots/plasma_bellyflop.png");
            cap_plasma = true;
        }
        if (ft.phase == FlightPhase::PoweredFlip && flip_start_t < 0.0) flip_start_t = sim.time();
        if (!cap_flip && flip_start_t >= 0.0 && sim.time() >= flip_start_t + 1.45) {
            HudState hs;
            hs.warp = 1;
            hs.show_ghosts = true;
            hs.cam = ViewMode::Chase;
            render_and_capture(renderer, hud, sim, hs, "docs/screenshots/convex_flip_burn.png");
            cap_flip = true;
        }
        if (!cap_catch && (sim.chopsticks().engaged ||
                           (ft.phase == FlightPhase::HoverSettle && std::fabs((-sim.true_pin_mid()[2]) - 115.0) < 0.9))) {
            HudState hs;
            hs.warp = 1;
            hs.show_ghosts = false;
            hs.cam = ViewMode::TowerCam;
            render_and_capture(renderer, hud, sim, hs, "docs/screenshots/mechazilla_catch.png");
            cap_catch = true;
            break;
        }
    }

    CloseWindow();
    const bool ok = cap_plasma && cap_flip && cap_catch;
    std::printf("Screenshot capture %s (plasma=%d flip=%d catch=%d)\n", ok ? "SUCCEEDED" : "INCOMPLETE",
                cap_plasma ? 1 : 0, cap_flip ? 1 : 0, cap_catch ? 1 : 0);
    return ok ? 0 : 1;
}

}  // namespace

int main(int argc, char** argv) {
    bool capture_mode = false;
    double smoke_sec = -1.0;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--capture-screenshots") == 0) {
            capture_mode = true;
        } else if (std::strcmp(argv[i], "--smoke") == 0 && i + 1 < argc) {
            smoke_sec = std::atof(argv[++i]);
        }
    }
    if (capture_mode) return run_capture_screenshots();

    SetTraceLogLevel(LOG_WARNING);
    SetConfigFlags(FLAG_MSAA_4X_HINT | FLAG_WINDOW_RESIZABLE);
    InitWindow(1280, 720, "Starship Catch GNC - 6-DOF Re-Entry, SCvx Flip & Mechazilla Catch");
    SetTargetFPS(60);

    Renderer3D renderer;
    Hud hud;
    PresetId preset = PresetId::NominalCatch;
    Simulation sim(make_preset_config(preset, 42));

    constexpr int kWarps[5] = {1, 2, 5, 10, 20};
    int warp_idx = 2;  // start at 5x so orbital descent progresses crisply
    HudState hs;
    hs.warp = kWarps[warp_idx];
    hs.show_ghosts = true;
    hs.cam = ViewMode::Chase;

    double wall_elapsed = 0.0;
    double sim_accum = 0.0;

    while (!WindowShouldClose()) {
        const double frame_dt = std::min(static_cast<double>(GetFrameTime()), 0.05);
        wall_elapsed += frame_dt;
        hs.fps = static_cast<float>(GetFPS());

        // Interactive keyboard controls.
        if (IsKeyPressed(KEY_ONE)) { preset = PresetId::NominalCatch; sim.reset(make_preset_config(preset, 42)); }
        if (IsKeyPressed(KEY_TWO)) { preset = PresetId::CrossrangeDivert; sim.reset(make_preset_config(preset, 43)); }
        if (IsKeyPressed(KEY_THREE)) { preset = PresetId::TowerWindShear; sim.reset(make_preset_config(preset, 44)); }
        if (IsKeyPressed(KEY_FOUR)) { preset = PresetId::ExtendedBlackout; sim.reset(make_preset_config(preset, 45)); }
        if (IsKeyPressed(KEY_FIVE)) { preset = PresetId::CatchGateAbort; sim.reset(make_preset_config(preset, 46)); }
        if (IsKeyPressed(KEY_T)) { warp_idx = (warp_idx + 1) % 5; hs.warp = kWarps[warp_idx]; }
        if (IsKeyPressed(KEY_B)) sim.toggle_forced_blackout();
        if (IsKeyPressed(KEY_G)) sim.inject_coastal_gust();
        if (IsKeyPressed(KEY_X)) sim.trigger_manual_abort();
        if (IsKeyPressed(KEY_E)) hs.show_ghosts = !hs.show_ghosts;
        if (IsKeyPressed(KEY_C)) hs.cam = static_cast<ViewMode>((static_cast<int>(hs.cam) + 1) % 3);
        if (IsKeyPressed(KEY_SPACE)) hs.paused = !hs.paused;
        if (IsKeyPressed(KEY_R)) sim.reset(make_preset_config(preset, 42));
        if (IsKeyPressed(KEY_P)) {
            std::filesystem::create_directories("docs/screenshots");
            char fn[128];
            std::snprintf(fn, sizeof(fn), "docs/screenshots/capture_%04.0f.png", sim.time());
            Image shot = LoadImageFromScreen();
            ExportImage(shot, fn);
            UnloadImage(shot);
        }

        // Automatically slow time-warp down to 1x when entering powered flip for dramatic real-time catch.
        if (sim.fsw().telemetry().phase == FlightPhase::PoweredFlip && warp_idx > 0) {
            warp_idx = 0;
            hs.warp = kWarps[warp_idx];
        }

        if (!hs.paused && !sim.finished()) {
            sim_accum += frame_dt * hs.warp;
            // Cap ticks per frame so UI stays responsive at 60 FPS on dual-core CPUs.
            int ticks = 0;
            while (sim_accum >= 0.005 && ticks < 80 && !sim.finished()) {
                sim.step_gnc_tick();
                sim_accum -= 0.005;
                ++ticks;
            }
            if (ticks == 80) sim_accum = 0.0;
        }

        BeginDrawing();
        renderer.draw_scene(sim, hs.cam, hs.show_ghosts, static_cast<float>(wall_elapsed));
        hud.draw(sim, hs);
        EndDrawing();

        if (smoke_sec > 0.0 && wall_elapsed >= smoke_sec) {
            std::printf("Smoke check passed: %.2fs wall, sim t=%.2fs, alt=%.1fm, fps=%.1f\n",
                        wall_elapsed, sim.time(), sim.dyn_out().altitude, hs.fps);
            break;
        }
    }

    CloseWindow();
    return 0;
}
