# Copyright 2026 bolets47
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
# Attribution notice:
#   Based on "CALM + RTN Temporal Anchors" by bolets47
#   https://github.com/bolets47/calm-rtn-anchors

"""Engine-agnostic reference math library for the CALM + RTN Temporal Anchors
3-layer multiplayer orbital architecture.

Zero external dependencies (Python 3.10+ standard library only).

Coordinate convention (right-handed Y-up orbital triad):
    The three signed RTN directions are:
        -R_hat : anti-radial (points from the orbiting body toward the Sun)
        +T_hat : transverse prograde (N_hat x R_hat)
        +N_hat : orbit normal / ecliptic north (normalize(r_rel x v_rel))

    To preserve right-handed chirality (det = +1.0), the ordered basis matrix
    columns are:
        B_RTN = [ -R_hat , +N_hat , +T_hat ]
    because (-R_hat) x (+N_hat) = +T_hat.
    (Note: ordering columns as [-R_hat, +T_hat, +N_hat] yields det = -1.0.
    Z-up callers should use the even cyclic permutation [+T_hat, -R_hat, +N_hat],
    which uses the identical three signed axes with det = +1.0.)
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
import math
from typing import Iterable, Sequence

Vec3 = tuple[float, float, float]
Mat3 = tuple[Vec3, Vec3, Vec3]  # Row-major 3x3 matrix

# ---------------------------------------------------------------------------
# Core architectural constants
# ---------------------------------------------------------------------------

GAMMA_CRIT_DEFAULT: float = 3.19e-9  # s^-2 (tidal gradient threshold GM / r^3)

EARTH_CALM_EXCLUSION_AGL_M: float = 180_000.0   # ~180 km AGL (dense atmosphere)
AIRLESS_MOON_EXCLUSION_AGL_M: float = 35_000.0  # ~35 km AGL (airless moons)

SPOOL_DURATION_MIN_S: float = 45.0
SPOOL_DURATION_MAX_S: float = 75.0
TRACK_LOCK_DURATION_S: float = 10.0  # IR flash orbital determination window

INHIBITOR_RADIUS_MIN_M: float = 50_000.0    # 50 km
INHIBITOR_RADIUS_MAX_M: float = 200_000.0   # 200 km

INTRA_ANCHOR_TICK_HZ: float = 20.0
MULTI_ANCHOR_SURVEILLANCE_MIN_HZ: float = 1.0
MULTI_ANCHOR_SURVEILLANCE_MAX_HZ: float = 2.0

TAU: float = 2.0 * math.pi


# ---------------------------------------------------------------------------
# Solar System reference constants (IAU / JPL nominal values, SI units)
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class SolarBody:
    """Nominal physical parameters for a celestial body (zero axial tilt model)."""

    name: str
    gm: float                 # Standard gravitational parameter [m^3 s^-2]
    mean_radius_m: float      # Mean physical radius [m]
    sidereal_period_s: float  # Sidereal axial rotation period [s]
    parent: str | None = None
    semi_major_axis_m: float = 0.0
    periapsis_m: float = 0.0
    has_atmosphere: bool = False
    calm_exclusion_agl_m: float = AIRLESS_MOON_EXCLUSION_AGL_M

    @property
    def anchor_radius_m(self) -> float:
        return compute_anchor_radius_m(self.gm, GAMMA_CRIT_DEFAULT)


SOLAR_BODIES: dict[str, SolarBody] = {
    "Sun": SolarBody("Sun", 1.3271244e20, 695_700_000.0, 2_192_832.0, None, 0.0, 0.0, True, 0.0),
    "Mercury": SolarBody("Mercury", 2.2032e13, 2_439_700.0, 5_067_014.4, "Sun", 57_909_050_000.0, 46_001_200_000.0, False, AIRLESS_MOON_EXCLUSION_AGL_M),
    "Venus": SolarBody("Venus", 3.24859e14, 6_051_800.0, -20_997_360.0, "Sun", 108_208_000_000.0, 107_477_000_000.0, True, 220_000.0),
    "Earth": SolarBody("Earth", 3.986004418e14, 6_371_000.0, 86_164.0905, "Sun", 149_597_870_700.0, 147_095_000_000.0, True, EARTH_CALM_EXCLUSION_AGL_M),
    "Moon": SolarBody("Moon", 4.9048695e12, 1_737_400.0, 2_360_591.51, "Earth", 384_400_000.0, 363_300_000.0, False, AIRLESS_MOON_EXCLUSION_AGL_M),
    "Mars": SolarBody("Mars", 4.282837e13, 3_389_500.0, 88_642.663, "Sun", 227_939_200_000.0, 206_650_000_000.0, True, 120_000.0),
    "Jupiter": SolarBody("Jupiter", 1.26686534e17, 69_911_000.0, 35_729.712, "Sun", 778_479_000_000.0, 740_595_000_000.0, True, 400_000.0),
    "Io": SolarBody("Io", 5.959916e12, 1_821_600.0, 152_853.505, "Jupiter", 421_700_000.0, 420_000_000.0, False, AIRLESS_MOON_EXCLUSION_AGL_M),
    "Europa": SolarBody("Europa", 3.202739e12, 1_560_800.0, 306_822.038, "Jupiter", 671_034_000.0, 664_862_000.0, False, AIRLESS_MOON_EXCLUSION_AGL_M),
    "Ganymede": SolarBody("Ganymede", 9.887834e12, 2_634_100.0, 618_153.376, "Jupiter", 1_070_412_000.0, 1_069_200_000.0, False, AIRLESS_MOON_EXCLUSION_AGL_M),
    "Callisto": SolarBody("Callisto", 7.179289e12, 2_410_300.0, 1_441_931.19, "Jupiter", 1_882_709_000.0, 1_869_000_000.0, False, AIRLESS_MOON_EXCLUSION_AGL_M),
    "Saturn": SolarBody("Saturn", 3.7931187e16, 58_232_000.0, 38_361.6, "Sun", 1_433_530_000_000.0, 1_352_550_000_000.0, True, 500_000.0),
    "Titan": SolarBody("Titan", 8.978138845e12, 2_574_700.0, 1_377_648.0, "Saturn", 1_221_870_000.0, 1_186_680_000.0, True, 250_000.0),
    "Uranus": SolarBody("Uranus", 5.793939e15, 25_362_000.0, -62_064.0, "Sun", 2_870_972_000_000.0, 2_741_300_000_000.0, True, 350_000.0),
    "Neptune": SolarBody("Neptune", 6.836529e15, 24_622_000.0, 57_996.0, "Sun", 4_495_060_000_000.0, 4_444_450_000_000.0, True, 350_000.0),
}


# ---------------------------------------------------------------------------
# Pure-Python 3D vector helpers
# ---------------------------------------------------------------------------

def v_add(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def v_sub(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def v_scale(a: Vec3, s: float) -> Vec3:
    return (a[0] * s, a[1] * s, a[2] * s)


def v_dot(a: Vec3, b: Vec3) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def v_cross(a: Vec3, b: Vec3) -> Vec3:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def v_norm(a: Vec3) -> float:
    return math.sqrt(v_dot(a, a))


def v_normalize(a: Vec3, label: str = "vector") -> Vec3:
    n = v_norm(a)
    if n == 0.0:
        raise ValueError(f"Cannot normalize zero-length {label}.")
    return (a[0] / n, a[1] / n, a[2] / n)


def v_distance(a: Vec3, b: Vec3) -> float:
    return v_norm(v_sub(a, b))


def mat3_det(m: Mat3) -> float:
    (a, b, c), (d, e, f), (g, h, i) = m
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def wrap_angle_rad(angle_rad: float) -> float:
    """Wrap an angle to (-pi, pi]."""
    wrapped = (angle_rad + math.pi) % TAU - math.pi
    if wrapped == -math.pi:
        return math.pi
    return wrapped


# ---------------------------------------------------------------------------
# Layer 2: Synchronization Anchor radii & non-overlap
# ---------------------------------------------------------------------------

def compute_tidal_gradient(gm: float, radius_m: float) -> float:
    """Compute gravitational tidal gradient scalar Gamma = GM / r^3 [s^-2]."""
    if gm < 0.0:
        raise ValueError("gm must be non-negative.")
    if radius_m <= 0.0:
        raise ValueError("radius_m must be strictly positive.")
    return gm / (radius_m ** 3)


def compute_anchor_radius_m(gm: float, gamma_crit: float = GAMMA_CRIT_DEFAULT) -> float:
    """Compute Synchronization Anchor radius r_anchor = (GM / gamma_crit)^(1/3) [m]."""
    if gm <= 0.0:
        raise ValueError("gm must be strictly positive.")
    if gamma_crit <= 0.0:
        raise ValueError("gamma_crit must be strictly positive.")
    return (gm / gamma_crit) ** (1.0 / 3.0)


def is_inside_anchor(
    gm: float,
    radius_m: float,
    gamma_crit: float = GAMMA_CRIT_DEFAULT,
) -> bool:
    """Return True iff Gamma(r) = GM / r^3 > gamma_crit."""
    return compute_tidal_gradient(gm, radius_m) > gamma_crit


def check_anchor_non_overlap(
    radius_a_m: float,
    radius_b_m: float,
    center_separation_m: float,
) -> tuple[bool, float]:
    """Check whether two spherical Synchronization Anchors are strictly disjoint.

    Returns:
        (is_disjoint, clearance_m) where clearance_m = separation - (r_a + r_b).
    """
    clearance_m = center_separation_m - (radius_a_m + radius_b_m)
    return (clearance_m > 0.0, clearance_m)


def compute_geo_radius_m(gm: float, sidereal_period_s: float) -> float:
    """Compute geostationary/synchronous orbit radius r_sync = (GM / omega^2)^(1/3)."""
    if gm <= 0.0 or sidereal_period_s == 0.0:
        raise ValueError("gm must be positive and sidereal_period_s non-zero.")
    omega = TAU / abs(sidereal_period_s)
    return (gm / (omega * omega)) ** (1.0 / 3.0)


def validate_anchor_time_scale(requested_warp: float, inside_anchor: bool) -> float:
    """Enforce strictly 1x time scale inside any Synchronization Anchor.

    Physics warp (or any warp != 1.0) is forbidden inside Anchors.
    """
    if inside_anchor and not math.isclose(requested_warp, 1.0, rel_tol=0.0, abs_tol=1e-12):
        raise ValueError(
            f"Physics/time warp ({requested_warp}x) is forbidden inside a "
            "Synchronization Anchor; time scale must be strictly 1.0x."
        )
    if requested_warp < 0.0:
        raise ValueError("Time warp cannot be negative.")
    return requested_warp


# ---------------------------------------------------------------------------
# Layer 2: Right-handed orthonormal RTN basis & frame transforms
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class RTNBasis:
    """Right-handed orthonormal Y-up RTN basis with columns [-R, +N, +T].

    Axis semantics:
        minus_r (+X): anti-radial unit vector pointing from body toward Sun
        plus_n  (+Y): orbit normal unit vector (ecliptic north / spin axis at 0 deg tilt)
        plus_t  (+Z): prograde transverse unit vector (N_hat x R_hat = (-R_hat) x N_hat)
    """

    minus_r: Vec3
    plus_n: Vec3
    plus_t: Vec3

    def to_matrix(self) -> Mat3:
        """Return 3x3 row-major matrix whose columns are [minus_r, plus_n, plus_t]."""
        return (
            (self.minus_r[0], self.plus_n[0], self.plus_t[0]),
            (self.minus_r[1], self.plus_n[1], self.plus_t[1]),
            (self.minus_r[2], self.plus_n[2], self.plus_t[2]),
        )

    def to_z_up_matrix(self) -> Mat3:
        """Even cyclic permutation with columns [+T, -R, +N], also det = +1.0."""
        return (
            (self.plus_t[0], self.minus_r[0], self.plus_n[0]),
            (self.plus_t[1], self.minus_r[1], self.plus_n[1]),
            (self.plus_t[2], self.minus_r[2], self.plus_n[2]),
        )

    def determinant(self) -> float:
        return mat3_det(self.to_matrix())

    def orthonormality_error(self) -> float:
        """Return max |B^T B - I| entry."""
        cols = (self.minus_r, self.plus_n, self.plus_t)
        max_err = 0.0
        for i in range(3):
            for j in range(3):
                expected = 1.0 if i == j else 0.0
                err = abs(v_dot(cols[i], cols[j]) - expected)
                if err > max_err:
                    max_err = err
        return max_err

    def world_dir_to_rtn(self, vec: Vec3) -> Vec3:
        """Project a world-frame vector into RTN coordinates (B^T * vec)."""
        return (
            v_dot(vec, self.minus_r),
            v_dot(vec, self.plus_n),
            v_dot(vec, self.plus_t),
        )

    def rtn_dir_to_world(self, vec_rtn: Vec3) -> Vec3:
        """Transform an RTN-frame vector into world coordinates (B * vec_rtn)."""
        return (
            self.minus_r[0] * vec_rtn[0] + self.plus_n[0] * vec_rtn[1] + self.plus_t[0] * vec_rtn[2],
            self.minus_r[1] * vec_rtn[0] + self.plus_n[1] * vec_rtn[1] + self.plus_t[1] * vec_rtn[2],
            self.minus_r[2] * vec_rtn[0] + self.plus_n[2] * vec_rtn[1] + self.plus_t[2] * vec_rtn[2],
        )


def compute_rtn_basis(
    body_pos: Vec3,
    body_vel: Vec3,
    sun_pos: Vec3 = (0.0, 0.0, 0.0),
    sun_vel: Vec3 = (0.0, 0.0, 0.0),
) -> RTNBasis:
    """Construct the right-handed orthonormal RTN basis B = [-R, +N, +T].

    Invariants:
        - minus_r points directly from body_pos toward sun_pos.
        - plus_n aligns with specific angular momentum (r_rel x v_rel).
        - plus_t = plus_n x r_hat = minus_r x plus_n (prograde transverse).
        - det(B) == +1.0 to full IEEE-754 double precision.
    """
    r_rel = v_sub(body_pos, sun_pos)
    v_rel = v_sub(body_vel, sun_vel)
    r_hat = v_normalize(r_rel, "body radial vector")
    h_vec = v_cross(r_rel, v_rel)
    plus_n = v_normalize(h_vec, "specific angular momentum vector")
    plus_t = v_normalize(v_cross(plus_n, r_hat), "transverse vector")
    minus_r = (-r_hat[0], -r_hat[1], -r_hat[2])
    return RTNBasis(minus_r=minus_r, plus_n=plus_n, plus_t=plus_t)


def world_to_anchor_rtn(
    pos_world: Vec3,
    vel_world: Vec3,
    body_pos: Vec3,
    body_vel: Vec3,
    basis: RTNBasis,
) -> tuple[Vec3, Vec3]:
    """Transform heliocentric world position and velocity into Anchor RTN coordinates."""
    pos_rtn = basis.world_dir_to_rtn(v_sub(pos_world, body_pos))
    vel_rtn = basis.world_dir_to_rtn(v_sub(vel_world, body_vel))
    return (pos_rtn, vel_rtn)


def anchor_rtn_to_world(
    pos_rtn: Vec3,
    vel_rtn: Vec3,
    body_pos: Vec3,
    body_vel: Vec3,
    basis: RTNBasis,
) -> tuple[Vec3, Vec3]:
    """Transform Anchor RTN position and velocity back into heliocentric world coordinates."""
    pos_world = v_add(body_pos, basis.rtn_dir_to_world(pos_rtn))
    vel_world = v_add(body_vel, basis.rtn_dir_to_world(vel_rtn))
    return (pos_world, vel_world)


def circular_orbit_state(
    sma_m: float,
    gm_central: float,
    t_s: float,
    phase0_rad: float = 0.0,
    center_pos: Vec3 = (0.0, 0.0, 0.0),
    center_vel: Vec3 = (0.0, 0.0, 0.0),
) -> tuple[Vec3, Vec3]:
    """Return prograde circular orbit (pos, vel) in the Y-up XZ ecliptic plane.

    Orbit moves counterclockwise when viewed from +Y (so +N = (0, +1, 0)):
        r(t) = ( R cos(phi), 0, -R sin(phi) )
        v(t) = ( -v sin(phi), 0, -v cos(phi) )
    """
    n = math.sqrt(gm_central / (sma_m ** 3))
    speed = n * sma_m
    phi = phase0_rad + n * t_s
    c = math.cos(phi)
    s = math.sin(phi)
    pos = (center_pos[0] + sma_m * c, center_pos[1], center_pos[2] - sma_m * s)
    vel = (center_vel[0] - speed * s, center_vel[1], center_vel[2] - speed * c)
    return (pos, vel)


# ---------------------------------------------------------------------------
# Layer 2: Subsolar-anchored planetary axial rotation (0 deg obliquity)
# ---------------------------------------------------------------------------

def sunward_azimuth_rad(minus_r: Vec3) -> float:
    """Right-handed Y-up azimuth of sunward vector -R in the XZ orbital plane.

    Matches R_y(alpha) * (1, 0, 0) = (cos(alpha), 0, -sin(alpha)).
    """
    return math.atan2(-minus_r[2], minus_r[0])


def rotate_y(vec: Vec3, angle_rad: float) -> Vec3:
    """Rotate a vector around +Y by angle_rad (right-handed Y-up convention)."""
    c = math.cos(angle_rad)
    s = math.sin(angle_rad)
    return (vec[0] * c + vec[2] * s, vec[1], -vec[0] * s + vec[2] * c)


def compute_subsolar_hour_angle(
    t_server_s: float,
    sidereal_period_s: float,
    sunward_azimuth_server_rad: float,
    prime_meridian_epoch_rad: float = 0.0,
    epoch_s: float = 0.0,
) -> float:
    """Compute server-epoch subsolar hour angle psi_srv in (-pi, pi].

    When psi_srv == 0, the prime meridian (longitude 0 deg) points directly
    along -R toward the Sun (local solar noon at the prime meridian).
    """
    if sidereal_period_s == 0.0:
        raise ValueError("sidereal_period_s must be non-zero.")
    omega_sid = TAU / sidereal_period_s
    phi_srv = prime_meridian_epoch_rad + omega_sid * (t_server_s - epoch_s)
    return wrap_angle_rad(phi_srv - sunward_azimuth_server_rad)


def compute_anchor_axial_rotation(
    t_server_s: float,
    t_player_s: float,
    sidereal_period_s: float,
    minus_r_server: Vec3,
    minus_r_player: Vec3,
    prime_meridian_epoch_rad: float = 0.0,
    epoch_s: float = 0.0,
) -> tuple[float, float]:
    """Compute rendered planetary axial rotation anchored to server subsolar phase.

    Equation:
        psi_srv    = wrap(phi_srv(t_server) - theta_{-R}(t_server))
        rot_render = wrap(theta_{-R}(t_player) + psi_srv)

    Arguments t_server_s and t_player_s are explicit so callers can assert
    exact invariance across arbitrarily separated personal orbital epochs
    (e.g., January D0 vs. July D180 / D185).

    Returns:
        (rot_render_rad, psi_srv_rad)
    """
    _ = t_player_s  # Epoch reflected via minus_r_player; kept explicit in signature
    theta_srv = sunward_azimuth_rad(minus_r_server)
    theta_player = sunward_azimuth_rad(minus_r_player)
    psi_srv = compute_subsolar_hour_angle(
        t_server_s=t_server_s,
        sidereal_period_s=sidereal_period_s,
        sunward_azimuth_server_rad=theta_srv,
        prime_meridian_epoch_rad=prime_meridian_epoch_rad,
        epoch_s=epoch_s,
    )
    rot_render = wrap_angle_rad(theta_player + psi_srv)
    return (rot_render, psi_srv)


def surface_point_illumination(
    latitude_rad: float,
    longitude_rad: float,
    rot_render_rad: float,
    minus_r_player: Vec3,
) -> float:
    """Compute cosine of solar incidence angle for a body-fixed surface point.

    In body-local coordinates (prime meridian along +X, north pole +Y,
    eastward longitude increasing counterclockwise around +Y):
        n_local = (cos(lat)*cos(lon), sin(lat), -cos(lat)*sin(lon))
    Rotating by rot_render_rad around +Y and dotting with -R(t_player) yields
    the exact same illumination value for every player regardless of t_player.
    """
    c_lat = math.cos(latitude_rad)
    n_local: Vec3 = (
        c_lat * math.cos(longitude_rad),
        math.sin(latitude_rad),
        -c_lat * math.sin(longitude_rad),
    )
    n_world = rotate_y(n_local, rot_render_rad)
    sun_dir = v_normalize(minus_r_player, "sunward vector")
    return v_dot(n_world, sun_dir)


# ---------------------------------------------------------------------------
# Layer 3: Baryonic decoherence exclusion & inhibitor interdiction
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class InhibitorField:
    """Tactical CALM interdiction bubble inside an Anchor (typical 50-200 km radius)."""

    inhibitor_id: str
    center_rtn_m: Vec3
    radius_m: float

    def __post_init__(self) -> None:
        if self.radius_m <= 0.0:
            raise ValueError("Inhibitor radius_m must be strictly positive.")

    def contains(self, point_rtn_m: Vec3, margin_m: float = 0.0) -> bool:
        return v_distance(point_rtn_m, self.center_rtn_m) <= (self.radius_m + margin_m)


@dataclass(frozen=True)
class InterdictionResult:
    """Outcome of testing a Keplerian arc against one or more inhibitor bubbles."""

    interdicted: bool
    inhibitor_id: str | None = None
    segment_index: int | None = None
    segment_t: float | None = None
    interdiction_point_rtn_m: Vec3 | None = None


def is_calm_allowed(
    altitude_agl_m: float,
    exclusion_agl_m: float,
    position_rtn_m: Vec3 = (0.0, 0.0, 0.0),
    inhibitors: Sequence[InhibitorField] = (),
    in_dense_ring: bool = False,
    thrust_active: bool = False,
    calm_drive_intact: bool = True,
    inside_inhibitor_margin_m: float = 0.0,
) -> tuple[bool, list[str]]:
    """Determine whether a ship may spool or engage its physical CALM drive.

    Returns:
        (allowed, reasons) where reasons is empty iff allowed is True.
    """
    reasons: list[str] = []
    if not calm_drive_intact:
        reasons.append("calm_drive_damaged")
    if thrust_active:
        reasons.append("thrust_active_must_be_on_rails")
    if altitude_agl_m < exclusion_agl_m:
        reasons.append("baryonic_decoherence_altitude")
    if in_dense_ring:
        reasons.append("baryonic_decoherence_dense_ring")
    for inhib in inhibitors:
        if inhib.contains(position_rtn_m, margin_m=inside_inhibitor_margin_m):
            reasons.append(f"inside_inhibitor:{inhib.inhibitor_id}")
    return (len(reasons) == 0, reasons)


def _segment_sphere_entry(
    p0: Vec3,
    p1: Vec3,
    center: Vec3,
    radius: float,
) -> float | None:
    """Return earliest t in [0, 1] where segment p0->p1 lies inside sphere, else None."""
    d = v_sub(p1, p0)
    m = v_sub(p0, center)
    r_sq = radius * radius

    # Already inside sphere at segment start
    c = v_dot(m, m) - r_sq
    if c <= 0.0:
        return 0.0

    a = v_dot(d, d)
    if a == 0.0:
        return None

    b = v_dot(m, d)
    # Moving away from sphere center while starting outside
    if b > 0.0:
        return None

    disc = b * b - a * c
    if disc < 0.0:
        return None

    t = (-b - math.sqrt(disc)) / a
    if 0.0 <= t <= 1.0:
        return t
    return None


def check_arc_interdiction(
    arc_points_rtn_m: Sequence[Vec3],
    inhibitors: Sequence[InhibitorField],
) -> InterdictionResult:
    """Check whether a piecewise-linear Keplerian arc intersects any inhibitor bubble.

    Returns the earliest intersection encountered along the ordered arc points.
    """
    if len(arc_points_rtn_m) < 2 or not inhibitors:
        return InterdictionResult(interdicted=False)

    for seg_idx in range(len(arc_points_rtn_m) - 1):
        p0 = arc_points_rtn_m[seg_idx]
        p1 = arc_points_rtn_m[seg_idx + 1]
        best_t: float | None = None
        best_inhib: InhibitorField | None = None
        for inhib in inhibitors:
            t_hit = _segment_sphere_entry(p0, p1, inhib.center_rtn_m, inhib.radius_m)
            if t_hit is not None and (best_t is None or t_hit < best_t):
                best_t = t_hit
                best_inhib = inhib
        if best_t is not None and best_inhib is not None:
            hit_point = v_add(p0, v_scale(v_sub(p1, p0), best_t))
            return InterdictionResult(
                interdicted=True,
                inhibitor_id=best_inhib.inhibitor_id,
                segment_index=seg_idx,
                segment_t=best_t,
                interdiction_point_rtn_m=hit_point,
            )

    return InterdictionResult(interdicted=False)


# ---------------------------------------------------------------------------
# Layer 3: Temporal wakes, CALM state machine, and 10 s IR flash rule
# ---------------------------------------------------------------------------

class CalmState(Enum):
    IDLE = "IDLE"
    SPOOLING = "SPOOLING"
    ACTIVE = "ACTIVE"
    COOLDOWN = "COOLDOWN"


@dataclass(frozen=True)
class TemporalWake:
    """Pursuable residual distortion emitted on CALM entry and exit."""

    wake_id: str
    kind: str                  # "entry" or "exit"
    anchor_id: str
    position_rtn_m: Vec3
    target_anchor_id: str | None
    created_t_server_s: float
    ttl_s: float = 300.0
    initial_intensity: float = 1.0

    def intensity_at(self, t_now_s: float) -> float:
        age = t_now_s - self.created_t_server_s
        if age < 0.0:
            return self.initial_intensity
        if age >= self.ttl_s:
            return 0.0
        return self.initial_intensity * (1.0 - age / self.ttl_s)


@dataclass(frozen=True)
class SensorContactReport:
    """What remote observers see of a ship under CALM tactical rules."""

    visible: bool
    ir_flash_active: bool
    orbit_revealed: bool
    track_lock_remaining_s: float
    radiators_folded: bool
    heat_rad_w: float


@dataclass
class CalmStateMachine:
    """Authoritative CALM drive lifecycle implementing:
        IDLE -> SPOOLING (45-75 s, folded radiators) -> ACTIVE (thermos, stealth)
        -> COOLDOWN (exit IR flash, 10 s orbital determination lock) -> IDLE
    """

    spool_duration_s: float = 60.0
    cooldown_duration_s: float = 30.0
    track_lock_duration_s: float = TRACK_LOCK_DURATION_S
    wake_ttl_s: float = 300.0
    enforce_spec_spool_bounds: bool = True

    state: CalmState = CalmState.IDLE
    state_elapsed_s: float = 0.0
    radiators_folded: bool = False
    heat_j: float = 0.0
    heat_rad_w: float = 0.0
    visible_on_sensors: bool = True
    ir_flash_active: bool = False
    orbit_revealed: bool = True
    track_lock_remaining_s: float = 0.0
    wakes: list[TemporalWake] = field(default_factory=list)
    _wake_counter: int = 0

    def __post_init__(self) -> None:
        if self.enforce_spec_spool_bounds and not (
            SPOOL_DURATION_MIN_S <= self.spool_duration_s <= SPOOL_DURATION_MAX_S
        ):
            raise ValueError(
                f"spool_duration_s ({self.spool_duration_s}) must lie within "
                f"[{SPOOL_DURATION_MIN_S}, {SPOOL_DURATION_MAX_S}] seconds."
            )
        if self.cooldown_duration_s < 0.0:
            raise ValueError("cooldown_duration_s must be non-negative.")
        if self.track_lock_duration_s < 0.0:
            raise ValueError("track_lock_duration_s must be non-negative.")

    def _emit_wake(
        self,
        kind: str,
        t_server_s: float,
        anchor_id: str,
        position_rtn_m: Vec3,
        target_anchor_id: str | None = None,
    ) -> TemporalWake:
        self._wake_counter += 1
        wake = TemporalWake(
            wake_id=f"wake-{self._wake_counter:04d}",
            kind=kind,
            anchor_id=anchor_id,
            position_rtn_m=position_rtn_m,
            target_anchor_id=target_anchor_id,
            created_t_server_s=t_server_s,
            ttl_s=self.wake_ttl_s,
        )
        self.wakes.append(wake)
        return wake

    def begin_spool(
        self,
        altitude_agl_m: float,
        exclusion_agl_m: float,
        position_rtn_m: Vec3 = (0.0, 0.0, 0.0),
        inhibitors: Sequence[InhibitorField] = (),
        in_dense_ring: bool = False,
        thrust_active: bool = False,
        calm_drive_intact: bool = True,
    ) -> tuple[bool, list[str]]:
        """Attempt transition IDLE -> SPOOLING, folding radiators on success."""
        if self.state is not CalmState.IDLE:
            return (False, [f"invalid_state:{self.state.value}"])
        allowed, reasons = is_calm_allowed(
            altitude_agl_m=altitude_agl_m,
            exclusion_agl_m=exclusion_agl_m,
            position_rtn_m=position_rtn_m,
            inhibitors=inhibitors,
            in_dense_ring=in_dense_ring,
            thrust_active=thrust_active,
            calm_drive_intact=calm_drive_intact,
        )
        if not allowed:
            return (False, reasons)
        self.state = CalmState.SPOOLING
        self.state_elapsed_s = 0.0
        self.radiators_folded = True
        self.heat_rad_w = 0.0
        self.visible_on_sensors = True
        return (True, [])

    def abort_spool(self) -> None:
        """Abort SPOOLING -> IDLE and re-deploy radiators."""
        if self.state is not CalmState.SPOOLING:
            raise RuntimeError(f"Cannot abort spool from state {self.state.value}.")
        self.state = CalmState.IDLE
        self.state_elapsed_s = 0.0
        self.radiators_folded = False

    def enter_active(
        self,
        t_server_s: float,
        origin_anchor_id: str,
        origin_rtn_m: Vec3,
        target_anchor_id: str | None = None,
    ) -> TemporalWake:
        """Transition SPOOLING -> ACTIVE once spool_duration_s has elapsed."""
        if self.state is not CalmState.SPOOLING:
            raise RuntimeError(f"Cannot enter ACTIVE from state {self.state.value}.")
        if self.state_elapsed_s + 1e-9 < self.spool_duration_s:
            raise RuntimeError(
                f"Spool incomplete: {self.state_elapsed_s:.2f}s / {self.spool_duration_s:.2f}s."
            )
        self.state = CalmState.ACTIVE
        self.state_elapsed_s = 0.0
        self.radiators_folded = True
        self.heat_rad_w = 0.0            # Thermos effect: zero radiative emission
        self.visible_on_sensors = False  # Complete invisibility in ACTIVE
        self.ir_flash_active = False
        self.orbit_revealed = False
        self.track_lock_remaining_s = 0.0
        return self._emit_wake("entry", t_server_s, origin_anchor_id, origin_rtn_m, target_anchor_id)

    def exit_active(
        self,
        t_server_s: float,
        arrival_anchor_id: str,
        arrival_rtn_m: Vec3,
    ) -> TemporalWake:
        """Transition ACTIVE -> COOLDOWN, emitting IR flash and 10 s track lock."""
        if self.state is not CalmState.ACTIVE:
            raise RuntimeError(f"Cannot exit ACTIVE from state {self.state.value}.")
        self.state = CalmState.COOLDOWN
        self.state_elapsed_s = 0.0
        self.radiators_folded = False
        self.visible_on_sensors = True
        self.ir_flash_active = True
        self.orbit_revealed = False
        self.track_lock_remaining_s = self.track_lock_duration_s
        return self._emit_wake("exit", t_server_s, arrival_anchor_id, arrival_rtn_m, None)

    def step(
        self,
        dt_s: float,
        internal_heat_gen_w: float = 0.0,
        nominal_radiator_cap_w: float = 0.0,
    ) -> None:
        """Advance thermal state, spool/cooldown timers, and 10 s track lock."""
        if dt_s < 0.0:
            raise ValueError("dt_s must be non-negative.")

        self.state_elapsed_s += dt_s

        # Thermal balance (thermos effect strictly enforces heat_rad_w == 0 in SPOOLING/ACTIVE)
        if self.state in (CalmState.SPOOLING, CalmState.ACTIVE):
            self.heat_rad_w = 0.0
        else:
            self.heat_rad_w = max(0.0, nominal_radiator_cap_w)
            if self.ir_flash_active and self.heat_j > 0.0 and dt_s > 0.0:
                # Re-opening radiators dumps accumulated thermos heat
                self.heat_rad_w = max(self.heat_rad_w, self.heat_j / max(dt_s, 1.0) * 0.25)

        net_heat_w = internal_heat_gen_w - self.heat_rad_w
        self.heat_j = max(0.0, self.heat_j + net_heat_w * dt_s)

        # Post-arrival orbital determination window (10.0 s tactical rule)
        if self.state is CalmState.COOLDOWN and not self.orbit_revealed:
            self.track_lock_remaining_s = max(0.0, self.track_lock_remaining_s - dt_s)
            if self.track_lock_remaining_s <= 1e-12:
                self.track_lock_remaining_s = 0.0
                self.ir_flash_active = False
                self.orbit_revealed = True

        # Cooldown expiry -> IDLE
        if self.state is CalmState.COOLDOWN and self.state_elapsed_s + 1e-9 >= self.cooldown_duration_s:
            self.state = CalmState.IDLE
            self.state_elapsed_s = 0.0
            self.ir_flash_active = False
            self.orbit_revealed = True
            self.track_lock_remaining_s = 0.0

    def get_sensor_contact_report(self) -> SensorContactReport:
        return SensorContactReport(
            visible=self.visible_on_sensors,
            ir_flash_active=self.ir_flash_active,
            orbit_revealed=self.orbit_revealed,
            track_lock_remaining_s=self.track_lock_remaining_s,
            radiators_folded=self.radiators_folded,
            heat_rad_w=self.heat_rad_w,
        )


# ---------------------------------------------------------------------------
# Dual-rate surveillance digest helper (1-2 Hz multi-Anchor feed)
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class MultiAnchorContactDigest:
    """Coarse cross-Anchor contact summary transmitted at 1-2 Hz."""

    observer_anchor_id: str
    target_anchor_id: str
    contact_id: str
    position_rtn_m: Vec3
    t_server_s: float
    ir_flash_active: bool
    orbit_revealed: bool
    track_lock_remaining_s: float


def build_surveillance_digest(
    observer_anchor_id: str,
    target_anchor_id: str,
    contact_id: str,
    position_rtn_m: Vec3,
    t_server_s: float,
    calm: CalmStateMachine,
) -> MultiAnchorContactDigest | None:
    """Build a 1-2 Hz multi-Anchor surveillance record, or None if hidden in ACTIVE."""
    if not calm.visible_on_sensors:
        return None
    return MultiAnchorContactDigest(
        observer_anchor_id=observer_anchor_id,
        target_anchor_id=target_anchor_id,
        contact_id=contact_id,
        position_rtn_m=position_rtn_m,
        t_server_s=t_server_s,
        ir_flash_active=calm.ir_flash_active,
        orbit_revealed=calm.orbit_revealed,
        track_lock_remaining_s=calm.track_lock_remaining_s,
    )
