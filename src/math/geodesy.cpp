#include "math/geodesy.hpp"

#include <cmath>

namespace gnc::earth {

// Conversions run in x87 extended precision (64-bit mantissa) so that the only
// double-precision rounding is the final store; this keeps NED/LLA round trips at the
// representation limit (~1e-10 m) even though ECEF coordinates are ~6.4e6 m.
using ld = long double;

namespace {
struct V3L { ld x, y, z; };

V3L lla_to_ecef_l(ld lat, ld lon, ld alt) {
    const ld r = static_cast<ld>(kRadius) + alt;
    const ld cl = std::cos(lat);
    return {r * cl * std::cos(lon), r * cl * std::sin(lon), r * std::sin(lat)};
}

void ecef_to_lla_l(const V3L& p, ld& lat, ld& lon, ld& alt) {
    const ld rxy = std::sqrt(p.x * p.x + p.y * p.y);
    lon = std::atan2(p.y, p.x);
    lat = std::atan2(p.z, rxy);
    alt = std::sqrt(rxy * rxy + p.z * p.z) - static_cast<ld>(kRadius);
}

struct RotL { ld m[3][3]; };

RotL rne_l(ld lat, ld lon) {
    const ld sl = std::sin(lat), cl = std::cos(lat), so = std::sin(lon), co = std::cos(lon);
    RotL R{};
    R.m[0][0] = -sl * co; R.m[0][1] = -sl * so; R.m[0][2] = cl;
    R.m[1][0] = -so;      R.m[1][1] = co;       R.m[1][2] = 0.0L;
    R.m[2][0] = -cl * co; R.m[2][1] = -cl * so; R.m[2][2] = -sl;
    return R;
}
}  // namespace

LLA ecef_to_lla(const Vec3& r) {
    ld lat, lon, alt;
    ecef_to_lla_l({r[0], r[1], r[2]}, lat, lon, alt);
    return {static_cast<double>(lat), static_cast<double>(lon), static_cast<double>(alt)};
}

Vec3 lla_to_ecef(const LLA& p) {
    const V3L e = lla_to_ecef_l(p.lat, p.lon, p.alt);
    return vec3(static_cast<double>(e.x), static_cast<double>(e.y), static_cast<double>(e.z));
}

Site::Site(const LLA& origin) : origin_(origin) {
    r0_ = lla_to_ecef(origin);
    const RotL R = rne_l(origin.lat, origin.lon);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) Rne_(i, j) = static_cast<double>(R.m[i][j]);
    // Earth centre lies straight below the site on the sphere: NED (0, 0, R + h0).
    c_ned_ = vec3(0.0, 0.0, kRadius + origin.alt);
    pole_ned_ = vec3(std::cos(origin.lat), 0.0, -std::sin(origin.lat));
}

Vec3 Site::ecef_to_ned(const Vec3& r) const {
    const RotL R = rne_l(origin_.lat, origin_.lon);
    const V3L o = lla_to_ecef_l(origin_.lat, origin_.lon, origin_.alt);
    const ld d[3] = {static_cast<ld>(r[0]) - o.x, static_cast<ld>(r[1]) - o.y, static_cast<ld>(r[2]) - o.z};
    Vec3 out;
    for (int i = 0; i < 3; ++i) out[i] = static_cast<double>(R.m[i][0] * d[0] + R.m[i][1] * d[1] + R.m[i][2] * d[2]);
    return out;
}

Vec3 Site::ned_to_ecef(const Vec3& n) const {
    const RotL R = rne_l(origin_.lat, origin_.lon);
    const V3L o = lla_to_ecef_l(origin_.lat, origin_.lon, origin_.alt);
    const ld e[3] = {o.x, o.y, o.z};
    Vec3 out;
    for (int j = 0; j < 3; ++j)
        out[j] = static_cast<double>(e[j] + R.m[0][j] * n[0] + R.m[1][j] * n[1] + R.m[2][j] * n[2]);
    return out;
}

Vec3 Site::lla_to_ned(const LLA& p) const {
    const RotL R = rne_l(origin_.lat, origin_.lon);
    const V3L o = lla_to_ecef_l(origin_.lat, origin_.lon, origin_.alt);
    const V3L e = lla_to_ecef_l(p.lat, p.lon, p.alt);
    const ld d[3] = {e.x - o.x, e.y - o.y, e.z - o.z};
    Vec3 out;
    for (int i = 0; i < 3; ++i) out[i] = static_cast<double>(R.m[i][0] * d[0] + R.m[i][1] * d[1] + R.m[i][2] * d[2]);
    return out;
}

LLA Site::ned_to_lla(const Vec3& n) const {
    const RotL R = rne_l(origin_.lat, origin_.lon);
    const V3L o = lla_to_ecef_l(origin_.lat, origin_.lon, origin_.alt);
    const ld e[3] = {o.x, o.y, o.z};
    V3L p{};
    ld* pp[3] = {&p.x, &p.y, &p.z};
    for (int j = 0; j < 3; ++j) *pp[j] = e[j] + R.m[0][j] * n[0] + R.m[1][j] * n[1] + R.m[2][j] * n[2];
    ld lat, lon, alt;
    ecef_to_lla_l(p, lat, lon, alt);
    return {static_cast<double>(lat), static_cast<double>(lon), static_cast<double>(alt)};
}

double Site::altitude(const Vec3& r_ned) const { return norm(r_ned - c_ned_) - kRadius; }

Vec3 Site::up_ned(const Vec3& r_ned) const { return normalized(r_ned - c_ned_); }

double great_circle_range(const LLA& a, const LLA& b) {
    const double dlat = b.lat - a.lat, dlon = b.lon - a.lon;
    const double s1 = std::sin(0.5 * dlat), s2 = std::sin(0.5 * dlon);
    const double h = s1 * s1 + std::cos(a.lat) * std::cos(b.lat) * s2 * s2;
    return 2.0 * kRadius * std::asin(std::fmin(1.0, std::sqrt(h)));
}

double initial_bearing(const LLA& a, const LLA& b) {
    const double dlon = b.lon - a.lon;
    const double y = std::sin(dlon) * std::cos(b.lat);
    const double x = std::cos(a.lat) * std::sin(b.lat) - std::sin(a.lat) * std::cos(b.lat) * std::cos(dlon);
    return std::atan2(y, x);
}

LLA destination(const LLA& a, double bearing, double range) {
    const double d = range / kRadius;
    const double lat = std::asin(std::sin(a.lat) * std::cos(d) + std::cos(a.lat) * std::sin(d) * std::cos(bearing));
    const double lon = a.lon + std::atan2(std::sin(bearing) * std::sin(d) * std::cos(a.lat),
                                          std::cos(d) - std::sin(a.lat) * std::sin(lat));
    return {lat, lon, a.alt};
}

Site starbase_site() { return Site(LLA{25.9972 * kDeg, -97.1571 * kDeg, 0.0}); }

}  // namespace gnc::earth
