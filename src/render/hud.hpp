#pragma once
// Real-time GNC HUD overlay: entry corridor envelope (V vs q_dot & q_dyn), 3-2-1-0 Raptor
// status, 4-flap schematic, blackout & EKF 3-sigma bars, and tower catch alignment crosshairs.
#include <raylib.h>
#include "render/renderer3d.hpp"
#include "sim/simulation.hpp"

namespace gnc::render {

struct HudState {
    int warp = 1;
    bool paused = false;
    bool show_ghosts = true;
    ViewMode cam = ViewMode::Chase;
    float fps = 60.0f;
};

class Hud {
public:
    void draw(const Simulation& sim, const HudState& hs) const;

private:
    void draw_top_bar(const Simulation& sim, const HudState& hs, int W) const;
    void draw_left_telemetry(const Simulation& sim, int x, int y, int w, int h) const;
    void draw_flap_panel(const Simulation& sim, int x, int y, int w, int h) const;
    void draw_corridor_panel(const Simulation& sim, int x, int y, int w, int h) const;
    void draw_nav_and_catch_panel(const Simulation& sim, int x, int y, int w, int h) const;
    void draw_footer(int W, int H) const;
};

}  // namespace gnc::render
