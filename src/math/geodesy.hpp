#pragma once
// Spherical rotating Earth. ECEF: origin at Earth centre, z along spin axis, x through
// (0 N, 0 E). Site NED: Earth-fixed topocentric frame at the catch site, +x North,
// +y East, +z Down; it rotates with the Earth, so dynamics expressed in it carry
// Coriolis and centrifugal terms with omega_E resolved in NED axes.
#include "math/linalg.hpp"

namespace gnc::earth {

inline constexpr double kRadius = 6371000.0;          // m, mean spherical radius
inline constexpr double kOmega = 7.2921159e-5;        // rad/s
inline constexpr double kMu = 3.986004418e14;         // m^3/s^2
inline constexpr double kJ2 = 1.08263e-3;
inline constexpr double kG0 = 9.80665;                // m/s^2, standard gravity (Isp, g-loads)
inline constexpr double kDeg = 0.017453292519943295;

struct LLA {
    double lat = 0.0;  // rad, geocentric (spherical Earth)
    double lon = 0.0;  // rad
    double alt = 0.0;  // m above the sphere
};

LLA ecef_to_lla(const Vec3& r);
Vec3 lla_to_ecef(const LLA& p);

class Site {
public:
    explicit Site(const LLA& origin);
    const LLA& origin() const { return origin_; }
    const Vec3& origin_ecef() const { return r0_; }
    const Mat3& R_ne() const { return Rne_; }   // NED <- ECEF rotation

    Vec3 ecef_to_ned(const Vec3& r_ecef) const;
    Vec3 ned_to_ecef(const Vec3& r_ned) const;
    Vec3 lla_to_ned(const LLA& p) const;
    LLA ned_to_lla(const Vec3& r_ned) const;

    // Earth-centre position and spin axis in site NED axes.
    Vec3 center_ned() const { return c_ned_; }
    Vec3 spin_axis_ned() const { return pole_ned_; }
    Vec3 omega_ned() const { return pole_ned_ * kOmega; }

    // Geocentric radius vector (from Earth centre) of a NED point, and its altitude.
    Vec3 radius_vector(const Vec3& r_ned) const { return r_ned - c_ned_; }
    double altitude(const Vec3& r_ned) const;
    Vec3 up_ned(const Vec3& r_ned) const;

private:
    LLA origin_;
    Vec3 r0_;
    Mat3 Rne_;
    Vec3 c_ned_;
    Vec3 pole_ned_;
};

// Great-circle range (m, on the sphere surface) and initial bearing (rad from North).
double great_circle_range(const LLA& a, const LLA& b);
double initial_bearing(const LLA& a, const LLA& b);
LLA destination(const LLA& a, double bearing, double range);

// Point-mass + J2 gravitational acceleration for a geocentric vector r with unit pole k.
template <typename T>
inline Vec<3, T> gravity_j2(const Vec<3, T>& r, const Vec<3, T>& k) {
    using std::sqrt;
    const T r2 = dot(r, r);
    const T rn = sqrt(r2);
    const T inv_r3 = T(1.0) / (r2 * rn);
    const T z = dot(r, k);
    const T zr2 = z * z / r2;
    const T c = T(1.5 * kJ2 * kMu * kRadius * kRadius) * inv_r3 / r2;
    Vec<3, T> g = r * (T(-kMu) * inv_r3);
    g -= r * (c * (T(1.0) - T(5.0) * zr2));
    g -= k * (c * T(2.0) * z);
    return g;
}

// Starbase catch site (Boca Chica): 25.9972 N, 97.1571 W, sea level.
Site starbase_site();

}  // namespace gnc::earth
