#include "render/renderer3d.hpp"

#include <rlgl.h>

#include <algorithm>
#include <cmath>
#include <numbers>

#include "math/rng.hpp"

namespace gnc::render {

const char* view_mode_name(ViewMode m) {
    switch (m) {
        case ViewMode::Chase: return "CHASE CAM";
        case ViewMode::FlapCam: return "BELLY-FLOP FLAP CAM";
        case ViewMode::TowerCam: return "MECHAZILLA TOWER CAM";
    }
    return "CHASE CAM";
}

Renderer3D::Renderer3D() {
    Rng r(0x57A8511Full);
    stars_.reserve(420);
    for (int i = 0; i < 420; ++i) {
        const double z = r.uniform(-1.0, 1.0);
        const double ph = r.uniform(0.0, 2.0 * std::numbers::pi);
        const double rad = std::sqrt(std::max(0.0, 1.0 - z * z));
        stars_.push_back({static_cast<float>(rad * std::cos(ph)), static_cast<float>(z),
                          static_cast<float>(rad * std::sin(ph))});
    }
}

Vector3 Renderer3D::ned_to_rl(const Vec3& p, const Vec3& orig, double scale) {
    // Right-handed mapping: X = East (+E), Y = Up (-D), Z = South (-N).
    const Vec3 d = (p - orig) * scale;
    return {static_cast<float>(d[1]), static_cast<float>(-d[2]), static_cast<float>(-d[0])};
}

Vector3 Renderer3D::dir_ned_to_rl(const Vec3& d) {
    return {static_cast<float>(d[1]), static_cast<float>(-d[2]), static_cast<float>(-d[0])};
}

namespace {

// Push a 4x4 column-major OpenGL transform placing body frame B (tail origin, +x nose, +y stbd, +z belly)
// into Raylib world space.
void push_body_transform(const Vec3& p_cg_ned, const Quatd& q, double x_cg, const Vec3& origin_ned) {
    const Mat3 R = dcm(q);
    const Vec3 tail_ned = p_cg_ned - R * vec3(x_cg, 0.0, 0.0);
    const Vector3 t = Renderer3D::ned_to_rl(tail_ned, origin_ned);
    const Vector3 bx = Renderer3D::dir_ned_to_rl(vec3(R(0, 0), R(1, 0), R(2, 0)));
    const Vector3 by = Renderer3D::dir_ned_to_rl(vec3(R(0, 1), R(1, 1), R(2, 1)));
    const Vector3 bz = Renderer3D::dir_ned_to_rl(vec3(R(0, 2), R(1, 2), R(2, 2)));
    const float m[16] = {
        bx.x, bx.y, bx.z, 0.0f,
        by.x, by.y, by.z, 0.0f,
        bz.x, bz.y, bz.z, 0.0f,
        t.x,  t.y,  t.z,  1.0f,
    };
    rlPushMatrix();
    rlMultMatrixf(m);
}

// Draw a half-cylinder + ogive shell in body coordinates (+x nose, +y starboard, +z belly).
void draw_hull_shell(float radius, float cyl_len, float nose_len, bool belly_tiles) {
    const int n_seg = 16;
    const float a0 = belly_tiles ? 0.0f : static_cast<float>(std::numbers::pi);
    const float a1 = belly_tiles ? static_cast<float>(std::numbers::pi) : static_cast<float>(2.0 * std::numbers::pi);
    const Color base = belly_tiles ? Color{28, 30, 36, 255} : Color{208, 216, 226, 255};
    const Color shade = belly_tiles ? Color{18, 20, 24, 255} : Color{148, 158, 172, 255};

    rlBegin(RL_TRIANGLES);
    for (int i = 0; i < n_seg; ++i) {
        const float t0 = a0 + (a1 - a0) * static_cast<float>(i) / n_seg;
        const float t1 = a0 + (a1 - a0) * static_cast<float>(i + 1) / n_seg;
        const float cy0 = std::cos(t0), sz0 = std::sin(t0);
        const float cy1 = std::cos(t1), sz1 = std::sin(t1);
        const float lit = 0.5f + 0.5f * std::fabs(cy0);
        const Color c{static_cast<unsigned char>(shade.r + lit * (base.r - shade.r)),
                      static_cast<unsigned char>(shade.g + lit * (base.g - shade.g)),
                      static_cast<unsigned char>(shade.b + lit * (base.b - shade.b)), 255};
        rlColor4ub(c.r, c.g, c.b, c.a);

        // Cylinder strip along +x from 0 to cyl_len.
        rlVertex3f(0.0f, radius * cy0, radius * sz0);
        rlVertex3f(cyl_len, radius * cy0, radius * sz0);
        rlVertex3f(cyl_len, radius * cy1, radius * sz1);

        rlVertex3f(0.0f, radius * cy0, radius * sz0);
        rlVertex3f(cyl_len, radius * cy1, radius * sz1);
        rlVertex3f(0.0f, radius * cy1, radius * sz1);

        // Ogive nosecone in 6 axial rings.
        const int n_ring = 6;
        for (int r = 0; r < n_ring; ++r) {
            const float u0 = static_cast<float>(r) / n_ring;
            const float u1 = static_cast<float>(r + 1) / n_ring;
            const float x0 = cyl_len + nose_len * u0;
            const float x1 = cyl_len + nose_len * u1;
            const float r0 = radius * std::cos(0.5f * static_cast<float>(std::numbers::pi) * u0);
            const float r1 = radius * std::cos(0.5f * static_cast<float>(std::numbers::pi) * u1);
            rlVertex3f(x0, r0 * cy0, r0 * sz0);
            rlVertex3f(x1, r1 * cy0, r1 * sz0);
            rlVertex3f(x1, r1 * cy1, r1 * sz1);

            rlVertex3f(x0, r0 * cy0, r0 * sz0);
            rlVertex3f(x1, r1 * cy1, r1 * sz1);
            rlVertex3f(x0, r0 * cy1, r0 * sz1);
        }
    }
    rlEnd();
}

void draw_flap_mesh(float x0, float y_hinge, float chord, float span, float defl_deg, bool left_side) {
    rlPushMatrix();
    rlTranslatef(x0, y_hinge, 0.0f);
    // Flap hinges along body x; deflection 0..90 deg folds dorsal (-z) toward flat belly plane.
    const float sgn = left_side ? 1.0f : -1.0f;
    const float ang = sgn * (90.0f - defl_deg);
    rlRotatef(ang, 1.0f, 0.0f, 0.0f);
    const float y_out = left_side ? -span : span;
    const float th = 0.25f;
    // Draw solid double-sided tapered aero flap (stainless dorsal, TPS windward belly).
    rlBegin(RL_TRIANGLES);
    // Belly TPS side (+z)
    rlColor4ub(36, 38, 44, 255);
    rlVertex3f(-0.4f * chord, 0.0f, th);
    rlVertex3f(0.6f * chord, 0.0f, th);
    rlVertex3f(0.25f * chord, y_out, th * 0.5f);

    rlVertex3f(-0.4f * chord, 0.0f, th);
    rlVertex3f(0.25f * chord, y_out, th * 0.5f);
    rlVertex3f(-0.3f * chord, y_out, th * 0.5f);
    // Dorsal steel side (-z)
    rlColor4ub(186, 196, 208, 255);
    rlVertex3f(-0.4f * chord, 0.0f, -th);
    rlVertex3f(0.25f * chord, y_out, -th * 0.5f);
    rlVertex3f(0.6f * chord, 0.0f, -th);

    rlVertex3f(-0.4f * chord, 0.0f, -th);
    rlVertex3f(-0.3f * chord, y_out, -th * 0.5f);
    rlVertex3f(0.25f * chord, y_out, -th * 0.5f);
    rlEnd();
    rlPopMatrix();
}

void draw_truss_beam(Vector3 a, Vector3 b, Color c) { DrawLine3D(a, b, c); }

}  // namespace

Camera3D Renderer3D::build_camera(const Simulation& sim, ViewMode mode, const Vec3& orig) const {
    const RigidState& s = sim.truth();
    const double alt = sim.dyn_out().altitude;
    const Vector3 ship = ned_to_rl(s.p, orig);

    Camera3D cam{};
    cam.up = {0.0f, 1.0f, 0.0f};
    cam.fovy = 48.0f;
    cam.projection = CAMERA_PERSPECTIVE;

    if (mode == ViewMode::TowerCam && alt < 3500.0) {
        // Dramatic view from pad side looking at the 146 m tower, chopsticks, and approaching ship.
        const Vector3 tower_mid = ned_to_rl(vec3(-8.0, 0.0, -110.0), orig);
        cam.position = ned_to_rl(vec3(58.0, 92.0, -108.0), orig);
        const float blend = static_cast<float>(std::clamp((alt - 120.0) / 700.0, 0.0, 0.75));
        cam.target = {tower_mid.x + (ship.x - tower_mid.x) * blend,
                      tower_mid.y + (ship.y - tower_mid.y) * blend,
                      tower_mid.z + (ship.z - tower_mid.z) * blend};
        cam.fovy = 46.0f;
        return cam;
    }

    if (mode == ViewMode::FlapCam) {
        const Mat3 R = dcm(s.q);
        // Mounted behind dorsal spine looking forward over the stainless hull & articulating flaps.
        const Vec3 cam_ned = s.p + R * vec3(-16.0, 14.0, -18.0);
        const Vec3 tgt_ned = s.p + R * vec3(24.0, 0.0, 3.0);
        cam.position = ned_to_rl(cam_ned, orig);
        cam.target = ned_to_rl(tgt_ned, orig);
        cam.up = dir_ned_to_rl(R * vec3(0.0, 0.0, -1.0));
        if (std::fabs(cam.up.x) + std::fabs(cam.up.y) + std::fabs(cam.up.z) < 0.1f) cam.up = {0.0f, 1.0f, 0.0f};
        cam.fovy = 56.0f;
        return cam;
    }

    // Default Chase Cam: frames plasma bow-wave + curved Earth at high altitude, and ship + tower near catch.
    if (alt > 2500.0) {
        const Vec3 vh = norm(s.v) > 10.0 ? normalized(s.v) : vec3(0.0, 1.0, 0.0);
        const Vec3 up = sim.site().up_ned(s.p);
        const Vec3 side = normalized(cross(vh, up));
        const Vec3 offset = side * 52.0 + vh * 28.0 + up * 16.0;
        cam.position = ned_to_rl(s.p + offset, orig);
        cam.target = ned_to_rl(s.p - vh * 4.0, orig);
        cam.up = dir_ned_to_rl(up);
    } else if (alt > 280.0) {
        // Flip & approach framing: ship in foreground, Mechazilla tower clearly framed below.
        const Vec3 offset = vec3(72.0, 96.0, -24.0);
        cam.position = ned_to_rl(s.p + offset, orig);
        cam.target = ned_to_rl(vec3(s.p[0] * 0.72, s.p[1] * 0.72, s.p[2] * 0.90 - 10.0), orig);
    } else {
        // Terminal hover & chopstick capture framing.
        cam.position = ned_to_rl(vec3(54.0, 74.0, -126.0), orig);
        cam.target = ned_to_rl(vec3(-4.0, s.p[1] * 0.35, std::min(s.p[2], -108.0)), orig);
    }
    return cam;
}

void Renderer3D::draw_starfield(const Camera3D& cam) const {
    rlDisableDepthMask();
    for (std::size_t i = 0; i < stars_.size(); ++i) {
        const Vector3 p = {cam.position.x + stars_[i].x * 2600.0f,
                           cam.position.y + stars_[i].y * 2600.0f,
                           cam.position.z + stars_[i].z * 2600.0f};
        const unsigned char b = static_cast<unsigned char>(160 + (i % 95));
        DrawPoint3D(p, {b, b, static_cast<unsigned char>(std::min(255, b + 20)), 255});
    }
    rlEnableDepthMask();
}

void Renderer3D::draw_curved_earth(const Simulation& sim, const Vec3& orig) const {
    const double alt = sim.dyn_out().altitude;
    if (alt < 2200.0) return;

    // Render a scaled spherical Earth directly beneath the ship along local nadir so horizon curvature
    // and glowing atmospheric limb match orbital altitude without float precision loss.
    const double r_vis = 1200.0;
    const double alt_vis = r_vis * (alt / earth::kRadius) * 24.0 + 38.0;
    const Vec3 up_n = sim.site().up_ned(sim.truth().p);
    const Vector3 up = dir_ned_to_rl(up_n);
    const Vector3 ship = ned_to_rl(sim.truth().p, orig);
    const Vector3 ec = {ship.x - up.x * static_cast<float>(r_vis + alt_vis),
                        ship.y - up.y * static_cast<float>(r_vis + alt_vis),
                        ship.z - up.z * static_cast<float>(r_vis + alt_vis)};

    DrawSphereEx(ec, static_cast<float>(r_vis), 36, 36, {14, 42, 86, 255});
    DrawSphereWires(ec, static_cast<float>(r_vis) + 0.6f, 24, 24, {30, 88, 138, 70});

    // Layered atmospheric limb glow.
    rlDisableDepthMask();
    DrawSphereEx(ec, static_cast<float>(r_vis + 14.0), 32, 32, {55, 165, 255, 48});
    DrawSphereEx(ec, static_cast<float>(r_vis + 28.0), 28, 28, {35, 110, 235, 24});
    rlEnableDepthMask();
}

void Renderer3D::draw_starbase_and_tower(const Simulation& sim, const Vec3& orig) const {
    const double alt = sim.dyn_out().altitude;
    if (alt > 6000.0) return;

    // Boca Chica ground plane, sandy beach strip, and Gulf of Mexico ocean to the East (+X).
    const Vector3 land_c = ned_to_rl(vec3(0.0, -320.0, 0.2), orig);
    DrawCube(land_c, 800.0f, 0.4f, 1600.0f, {36, 44, 38, 255});
    const Vector3 beach_c = ned_to_rl(vec3(0.0, 120.0, 0.15), orig);
    DrawCube(beach_c, 110.0f, 0.3f, 1600.0f, {118, 108, 86, 255});
    const Vector3 ocean_c = ned_to_rl(vec3(0.0, 680.0, 0.25), orig);
    DrawCube(ocean_c, 1050.0f, 0.3f, 1800.0f, {16, 56, 92, 255});

    // Offshore divert target ring at East = +450 m when abort is active.
    if (sim.fsw().telemetry().abort_active) {
        const Vector3 div_c = ned_to_rl(vec3(65.0, 450.0, -0.5), orig);
        DrawCylinderWires(div_c, 22.0f, 22.0f, 0.4f, 24, {255, 180, 40, 220});
    }

    // Concrete orbital pad apron & orbital launch mount ring under catch point.
    const Vector3 pad_c = ned_to_rl(vec3(-6.0, 0.0, 0.05), orig);
    DrawCube(pad_c, 74.0f, 0.35f, 88.0f, {64, 68, 74, 255});
    const Vector3 olm = ned_to_rl(vec3(0.0, 0.0, -10.0), orig);
    DrawCylinder(olm, 8.2f, 8.8f, 20.0f, 18, {78, 84, 92, 255});
    DrawCylinderWires(olm, 8.4f, 9.0f, 20.0f, 18, {120, 130, 142, 255});
    // Catch target bullseye painted on the pad.
    const Vector3 bull = ned_to_rl(vec3(0.0, 0.0, -0.25), orig);
    DrawCylinderWires(bull, 5.2f, 5.2f, 0.1f, 24, {0, 220, 175, 180});

    // 146 m Mechazilla steel truss tower: x in [-23.5, -12.5], y in [-5.5, +5.5], h in [0, 146].
    const Color steel = {130, 142, 156, 255};
    const Color steel_dark = {84, 92, 104, 255};
    const double xs[2] = {-23.5, -12.5};
    const double ys[2] = {-5.5, 5.5};
    for (double x : xs)
        for (double y : ys) {
            const Vector3 col_c = ned_to_rl(vec3(x, y, -73.0), orig);
            DrawCube(col_c, 0.85f, 146.0f, 0.85f, steel);
        }
    // Horizontal girders & X-bracing every 10 m.
    const int bays = 14;
    for (int b = 0; b <= bays; ++b) {
        const double h0 = b * 10.4;
        const Vector3 c00 = ned_to_rl(vec3(-23.5, -5.5, -h0), orig);
        const Vector3 c10 = ned_to_rl(vec3(-12.5, -5.5, -h0), orig);
        const Vector3 c11 = ned_to_rl(vec3(-12.5, 5.5, -h0), orig);
        const Vector3 c01 = ned_to_rl(vec3(-23.5, 5.5, -h0), orig);
        draw_truss_beam(c00, c10, steel);
        draw_truss_beam(c10, c11, steel);
        draw_truss_beam(c11, c01, steel);
        draw_truss_beam(c01, c00, steel);
        if (b < bays) {
            const double h1 = (b + 1) * 10.4;
            const Vector3 u00 = ned_to_rl(vec3(-23.5, -5.5, -h1), orig);
            const Vector3 u10 = ned_to_rl(vec3(-12.5, -5.5, -h1), orig);
            const Vector3 u11 = ned_to_rl(vec3(-12.5, 5.5, -h1), orig);
            const Vector3 u01 = ned_to_rl(vec3(-23.5, 5.5, -h1), orig);
            draw_truss_beam(c00, u10, steel_dark); draw_truss_beam(c10, u00, steel_dark);
            draw_truss_beam(c10, u11, steel_dark); draw_truss_beam(c11, u10, steel_dark);
            draw_truss_beam(c11, u01, steel_dark); draw_truss_beam(c01, u11, steel_dark);
            draw_truss_beam(c01, u00, steel_dark); draw_truss_beam(c00, u01, steel_dark);
        }
    }
    // Tower top cap + optical LiDAR head beacon at (-18, 0, -146).
    DrawCube(ned_to_rl(vec3(-18.0, 0.0, -146.5), orig), 11.4f, 1.4f, 11.4f, {96, 106, 118, 255});
    const Vector3 lidar = ned_to_rl(vec3(-18.0, 0.0, -148.0), orig);
    DrawSphere(lidar, 0.9f, sim.fsw().telemetry().lidar_locked ? Color{40, 255, 190, 255} : Color{255, 80, 60, 255});

    // Chopstick carriage & two 24 m articulating catch arms at h = 115.0 m.
    const double h_ch = 115.0;
    DrawCube(ned_to_rl(vec3(-12.2, 0.0, -h_ch), orig), 12.0f, 6.2f, 2.6f, {95, 102, 114, 255});
    const double open_rad = sim.chopsticks().angle_deg * kDeg2Rad;
    const double arm_len = 24.0;
    const Color arm_col = sim.chopsticks().engaged ? Color{45, 225, 165, 255} : Color{178, 186, 198, 255};
    for (int side : {-1, 1}) {
        const Vec3 pivot = vec3(-12.5, side * 4.65, -h_ch);
        const Vec3 dir = vec3(std::cos(open_rad), side * std::sin(open_rad), 0.0);
        const Vec3 tip = pivot + dir * arm_len;
        const Vec3 mid = (pivot + tip) * 0.5;
        const Vector3 p0 = ned_to_rl(pivot, orig);
        const Vector3 p1 = ned_to_rl(tip, orig);
        const Vector3 pm = ned_to_rl(mid, orig);
        rlPushMatrix();
        rlTranslatef(pm.x, pm.y, pm.z);
        const float yaw_deg = static_cast<float>(side * sim.chopsticks().angle_deg);
        rlRotatef(-yaw_deg, 0.0f, 1.0f, 0.0f);
        DrawCube({0, 0, 0}, 1.1f, 2.2f, static_cast<float>(arm_len), arm_col);
        DrawCubeWires({0, 0, 0}, 1.15f, 2.25f, static_cast<float>(arm_len), {55, 62, 72, 255});
        // Cushioned catch rail along inner arm face.
        DrawCube({static_cast<float>(-side * 0.6f), 0.8f, 0.0f}, 0.25f, 0.55f, static_cast<float>(arm_len * 0.88),
                 {230, 175, 55, 255});
        rlPopMatrix();
        DrawLine3D(p0, p1, {255, 210, 90, 180});
    }
}

void Renderer3D::draw_starship(const Simulation& sim, const Vec3& p_ned, const Quatd& q, double x_cg,
                               const std::array<double, 4>& flaps, const std::array<EngineState, 3>& engines,
                               const Vec3& rcs_torque, double q_conv, float vis_t, const Vec3& orig) const {
    const VehicleParams& vp = sim.vehicle();
    push_body_transform(p_ned, q, x_cg, orig);

    // Stainless dorsal + black ceramic TPS belly hull.
    draw_hull_shell(4.5f, 34.5f, 15.8f, false);
    draw_hull_shell(4.52f, 34.5f, 15.8f, true);
    // Aft engine skirt ring.
    DrawCylinderEx({0.0f, 0.0f, 0.0f}, {1.2f, 0.0f, 0.0f}, 4.5f, 4.5f, 16, {48, 52, 60, 255});

    // Two structural catch pins at x_B = 38.5 m, y_B = +-4.75 m.
    DrawCylinderEx({38.5f, -5.2f, 0.0f}, {38.5f, 5.2f, 0.0f}, 0.42f, 0.42f, 10, {245, 195, 65, 255});

    // Four articulating aero flaps.
    draw_flap_mesh(42.5f, -4.5f, 4.4f, 3.0f, static_cast<float>(flaps[FL_LEFT]), true);
    draw_flap_mesh(42.5f, 4.5f, 4.4f, 3.0f, static_cast<float>(flaps[FL_RIGHT]), false);
    draw_flap_mesh(4.5f, -4.5f, 7.6f, 3.8f, static_cast<float>(flaps[AFT_LEFT]), true);
    draw_flap_mesh(4.5f, 4.5f, 7.6f, 3.8f, static_cast<float>(flaps[AFT_RIGHT]), false);

    // Three sea-level Raptor nozzles + live 3 -> 2 -> 1 Mach-diamond exhaust plumes.
    for (std::size_t i = 0; i < 3; ++i) {
        const Vec3& ep = vp.engines[i].pos;
        const EngineState& e = engines[i];
        const Vector3 piv{static_cast<float>(ep[0]), static_cast<float>(ep[1]), static_cast<float>(ep[2])};
        const Vector3 ex{-static_cast<float>(e.dir_body[0]), -static_cast<float>(e.dir_body[1]),
                         -static_cast<float>(e.dir_body[2])};
        const Vector3 noz_end{piv.x + ex.x * 2.4f, piv.y + ex.y * 2.4f, piv.z + ex.z * 2.4f};
        DrawCylinderEx(piv, noz_end, 0.42f, 0.72f, 12, {68, 74, 84, 255});

        if (e.running && e.thrust > 1e4) {
            const float f = static_cast<float>(std::clamp(e.thrust / vp.thrust_max, 0.25, 1.0));
            const float flicker = 0.94f + 0.06f * std::sin(vis_t * 55.0f + static_cast<float>(i) * 2.1f);
            const float plen = (22.0f + 18.0f * f) * flicker;
            const Vector3 p_mid{noz_end.x + ex.x * (plen * 0.45f), noz_end.y + ex.y * (plen * 0.45f),
                                noz_end.z + ex.z * (plen * 0.45f)};
            const Vector3 p_tip{noz_end.x + ex.x * plen, noz_end.y + ex.y * plen, noz_end.z + ex.z * plen};
            rlDisableDepthMask();
            // Outer amber-violet plume envelope.
            DrawCylinderEx(noz_end, p_tip, 0.85f * f + 0.3f, 0.1f, 12, {255, 145, 55, 110});
            // Luminous inner blue-white methalox core.
            DrawCylinderEx(noz_end, p_mid, 0.55f * f + 0.2f, 0.08f, 10, {180, 225, 255, 210});
            // Bright Mach shock diamonds along exhaust axis.
            for (int d = 1; d <= 4; ++d) {
                const float sd = static_cast<float>(d) * 3.8f * f;
                const Vector3 dm{noz_end.x + ex.x * sd, noz_end.y + ex.y * sd, noz_end.z + ex.z * sd};
                DrawSphere(dm, (0.58f - 0.09f * static_cast<float>(d)) * f, {255, 245, 225, 230});
            }
            rlEnableDepthMask();
        }
    }

    // Cold-gas RCS nitrogen puffs at x_B = 44 m when pulsing in exo-atmosphere or 1-engine roll.
    if (norm(rcs_torque) > 500.0) {
        rlDisableDepthMask();
        const float s = static_cast<float>(std::clamp(norm(rcs_torque) / vp.rcs_torque_max, 0.3, 1.0));
        if (std::fabs(rcs_torque[1]) > 500.0) {
            const float dir = rcs_torque[1] > 0.0 ? 1.0f : -1.0f;
            DrawCylinderEx({44.0f, 0.0f, dir * 4.2f}, {44.0f, 0.0f, dir * (4.2f + 6.5f * s)}, 0.15f, 0.9f, 8,
                           {200, 235, 255, 145});
        }
        if (std::fabs(rcs_torque[0]) > 500.0 || std::fabs(rcs_torque[2]) > 500.0) {
            DrawCylinderEx({44.0f, 4.2f, 0.0f}, {44.0f, 4.2f + 5.5f * s, 0.0f}, 0.12f, 0.75f, 8, {200, 235, 255, 130});
            DrawCylinderEx({44.0f, -4.2f, 0.0f}, {44.0f, -4.2f - 5.5f * s, 0.0f}, 0.12f, 0.75f, 8, {200, 235, 255, 130});
        }
        rlEnableDepthMask();
    }

    // Volumetric glowing plasma bow-wave scaled to Sutton-Graves stagnation heat flux.
    if (q_conv > 4.5e4) {
        const float inten = static_cast<float>(std::clamp((q_conv - 4.5e4) / 8.5e5, 0.0, 1.0));
        const float pulse = 0.92f + 0.08f * std::sin(vis_t * 24.0f);
        rlDisableDepthMask();
        const unsigned char a_core = static_cast<unsigned char>(std::clamp(190.0f * inten * pulse, 20.0f, 210.0f));
        const unsigned char a_mid = static_cast<unsigned char>(std::clamp(130.0f * inten, 12.0f, 145.0f));
        const unsigned char a_halo = static_cast<unsigned char>(std::clamp(75.0f * inten, 8.0f, 90.0f));

        // Glowing belly stagnation bow shock (white-hot core -> incandescent orange -> magenta wake).
        DrawCylinderEx({2.0f, 0.0f, 4.4f}, {46.5f, 0.0f, 4.4f}, 4.8f, 3.8f, 16, {255, 215, 140, a_core});
        DrawCylinderEx({-4.0f, 0.0f, 5.4f}, {51.5f, 0.0f, 5.1f}, 6.1f, 4.9f, 16, {255, 115, 45, a_mid});
        DrawCylinderEx({-12.0f, 0.0f, 3.8f}, {53.0f, 0.0f, 5.6f}, 8.2f, 6.2f, 16, {210, 55, 165, a_halo});
        // Streaming ionized wake plumes curling around the dorsal side.
        for (int k = 0; k < 5; ++k) {
            const float yk = -4.2f + 2.1f * static_cast<float>(k);
            const float xk = 8.0f + 8.0f * static_cast<float>(k);
            DrawCylinderEx({xk, yk, 4.8f}, {xk - 18.0f * inten, yk * 1.45f, -7.5f - 4.0f * inten},
                           1.1f, 2.4f, 8, {255, 95, 125, a_halo});
        }
        rlEnableDepthMask();
    }

    rlPopMatrix();
}

void Renderer3D::draw_ghost_ship(const Vec3& p_ned, const Quatd& q, double x_cg, Color col, const Vec3& orig) const {
    push_body_transform(p_ned, q, x_cg, orig);
    DrawCylinderWiresEx({0.0f, 0.0f, 0.0f}, {34.5f, 0.0f, 0.0f}, 4.6f, 4.6f, 10, col);
    DrawCylinderWiresEx({34.5f, 0.0f, 0.0f}, {50.3f, 0.0f, 0.0f}, 4.6f, 0.2f, 10, col);
    rlPopMatrix();
}

void Renderer3D::draw_trajectories(const Simulation& sim, const Vec3& orig) const {
    // Flown trail (amber).
    const auto& tr = sim.trail();
    if (tr.size() >= 2) {
        const std::size_t start = tr.size() > 400 ? tr.size() - 400 : 0;
        for (std::size_t i = start + 1; i < tr.size(); ++i) {
            DrawLine3D(ned_to_rl(tr[i - 1], orig), ned_to_rl(tr[i], orig), {255, 178, 65, 190});
        }
    }

    // Online SCvx planned 3D trajectory ribbon (cyan/emerald + node markers).
    if (sim.fsw().has_plan()) {
        const auto& pts = sim.fsw().planned_path();
        const Color c = sim.fsw().telemetry().abort_active ? Color{255, 130, 50, 235} : Color{45, 245, 210, 235};
        for (std::size_t i = 1; i < pts.size(); ++i) {
            const Vector3 a = ned_to_rl(pts[i - 1], orig);
            const Vector3 b = ned_to_rl(pts[i], orig);
            DrawLine3D(a, b, c);
            // Offset parallel ribbon edge for high visibility at 1600x960.
            DrawLine3D({a.x + 0.6f, a.y, a.z}, {b.x + 0.6f, b.y, b.z}, {c.r, c.g, c.b, 140});
            DrawSphere(b, 0.85f, c);
        }
    }
}

void Renderer3D::draw_scene(const Simulation& sim, ViewMode cam_mode, bool show_ghosts, float vis_t) {
    const double alt = sim.dyn_out().altitude;
    // Floating origin: track the ship at orbital altitudes, lock to Starbase pad below 2.5 km.
    const Vec3 orig = (alt > 2500.0) ? sim.truth().p : Vec3::zero();
    const Camera3D cam = build_camera(sim, cam_mode, orig);

    // Sky transitions smoothly from orbital black to Starbase coastal dusk/twilight blue.
    const float atm = static_cast<float>(std::clamp(1.0 - (alt - 2000.0) / 48000.0, 0.0, 1.0));
    const Color sky{static_cast<unsigned char>(5 + 14 * atm),
                    static_cast<unsigned char>(8 + 26 * atm),
                    static_cast<unsigned char>(16 + 46 * atm), 255};
    ClearBackground(sky);

    BeginMode3D(cam);
    if (alt > 4000.0) draw_starfield(cam);
    draw_curved_earth(sim, orig);
    draw_starbase_and_tower(sim, orig);
    draw_trajectories(sim, orig);

    const RigidState& s = sim.truth();
    const MassProps mp = mass_properties(sim.vehicle(), s.m);
    draw_starship(sim, s.p, s.q, mp.x_cg, sim.actuators().flap_deg(), sim.actuators().engines(),
                  sim.actuators().rcs_torque(), sim.dyn_out().heat.q_conv, vis_t, orig);

    if (show_ghosts) {
        const FlightTelemetry& ft = sim.fsw().telemetry();
        // Cyan ES-EKF estimated pose ghost.
        draw_ghost_ship(ft.nav.p, ft.nav.q, mp.x_cg, {45, 240, 255, 220}, orig);
        DrawLine3D(ned_to_rl(s.p, orig), ned_to_rl(ft.nav.p, orig), {45, 240, 255, 200});
        // Crimson uncompensated raw-IMU drift ghost (clamped within 400 m visual frustum if hugely drifted).
        Vec3 raw_p = ft.raw_imu.p;
        const Vec3 dp = raw_p - s.p;
        if (norm(dp) > 350.0) raw_p = s.p + normalized(dp) * 350.0;
        draw_ghost_ship(raw_p, ft.raw_imu.q, mp.x_cg, {245, 58, 72, 220}, orig);
        DrawLine3D(ned_to_rl(s.p, orig), ned_to_rl(raw_p, orig), {245, 58, 72, 180});
    }
    EndMode3D();
}

}  // namespace gnc::render
