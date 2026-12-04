#pragma once
// 3D Raylib scene renderer: curved Earth & atmospheric limb, Starbase coastal pad,
// 146 m Mechazilla tower + articulating chopsticks, Starship hull + 4 flaps + plasma
// bow-wave + 3-2-1 Raptor Mach-diamond plumes, SCvx trajectory ribbon, and EKF ghosts.
#include <raylib.h>
#include "sim/simulation.hpp"

namespace gnc::render {

enum class ViewMode { Chase = 0, FlapCam = 1, TowerCam = 2 };

const char* view_mode_name(ViewMode m);

class Renderer3D {
public:
    Renderer3D();

    void draw_scene(const Simulation& sim, ViewMode cam_mode, bool show_ghosts, float sim_visual_t);

    // Converts site-NED vector to Raylib right-handed Y-up relative to an origin in NED.
    static Vector3 ned_to_rl(const Vec3& p_ned, const Vec3& origin_ned, double scale = 1.0);
    static Vector3 dir_ned_to_rl(const Vec3& d_ned);

private:
    Camera3D build_camera(const Simulation& sim, ViewMode mode, const Vec3& origin_ned) const;
    void draw_starfield(const Camera3D& cam) const;
    void draw_curved_earth(const Simulation& sim, const Vec3& origin_ned) const;
    void draw_starbase_and_tower(const Simulation& sim, const Vec3& origin_ned) const;
    void draw_starship(const Simulation& sim, const Vec3& p_ned, const Quatd& q, double x_cg,
                       const std::array<double, 4>& flaps, const std::array<EngineState, 3>& engines,
                       const Vec3& rcs_torque, double q_conv, float vis_t, const Vec3& origin_ned) const;
    void draw_ghost_ship(const Vec3& p_ned, const Quatd& q, double x_cg, Color col, const Vec3& origin_ned) const;
    void draw_trajectories(const Simulation& sim, const Vec3& origin_ned) const;

    std::vector<Vector3> stars_;
};

}  // namespace gnc::render
