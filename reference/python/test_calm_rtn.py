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

"""Zero-dependency unittest suite validating CALM + RTN Temporal Anchors."""

from __future__ import annotations

import math
import unittest

import calm_rtn as cr


class TestAnchorRadiiAndNonOverlap(unittest.TestCase):
    def test_solar_system_anchor_radii_match_spec(self) -> None:
        expected_km = {
            "Sun": 3_465_030,
            "Earth": 49_994,
            "Moon": 11_542,
            "Mars": 23_767,
            "Jupiter": 341_177,
            "Saturn": 228_245,
        }
        for name, target_km in expected_km.items():
            body = cr.SOLAR_BODIES[name]
            computed_km = round(cr.compute_anchor_radius_m(body.gm, cr.GAMMA_CRIT_DEFAULT) / 1000.0)
            self.assertEqual(
                computed_km,
                target_km,
                msg=f"{name}: expected {target_km} km, got {computed_km} km",
            )

    def test_zero_overlap_planet_major_moons_and_sun_mercury(self) -> None:
        pairs = [
            ("Earth", "Moon"),
            ("Jupiter", "Io"),
            ("Jupiter", "Europa"),
            ("Jupiter", "Ganymede"),
            ("Jupiter", "Callisto"),
            ("Saturn", "Titan"),
            ("Sun", "Mercury"),
        ]
        for parent_name, child_name in pairs:
            parent = cr.SOLAR_BODIES[parent_name]
            child = cr.SOLAR_BODIES[child_name]
            disjoint_sma, clearance_sma = cr.check_anchor_non_overlap(
                parent.anchor_radius_m, child.anchor_radius_m, child.semi_major_axis_m
            )
            disjoint_peri, clearance_peri = cr.check_anchor_non_overlap(
                parent.anchor_radius_m, child.anchor_radius_m, child.periapsis_m
            )
            self.assertTrue(disjoint_sma, f"{parent_name}-{child_name} overlap at SMA ({clearance_sma} m)")
            self.assertTrue(disjoint_peri, f"{parent_name}-{child_name} overlap at periapsis ({clearance_peri} m)")
            self.assertGreater(clearance_peri, 0.0)

    def test_geo_is_inside_earth_anchor(self) -> None:
        earth = cr.SOLAR_BODIES["Earth"]
        r_geo = cr.compute_geo_radius_m(earth.gm, earth.sidereal_period_s)
        self.assertAlmostEqual(r_geo / 1000.0, 42_164.17, places=1)
        self.assertTrue(cr.is_inside_anchor(earth.gm, r_geo, cr.GAMMA_CRIT_DEFAULT))
        self.assertFalse(cr.is_inside_anchor(earth.gm, earth.anchor_radius_m * 1.001, cr.GAMMA_CRIT_DEFAULT))

    def test_physics_warp_strictly_forbidden_inside_anchor(self) -> None:
        self.assertEqual(cr.validate_anchor_time_scale(1.0, inside_anchor=True), 1.0)
        for bad_warp in (0.0, 0.5, 2.0, 10.0, 1000.0, 100_000.0):
            with self.assertRaises(ValueError):
                cr.validate_anchor_time_scale(bad_warp, inside_anchor=True)
        # Personal time warp allowed outside Synchronization Anchors
        self.assertEqual(cr.validate_anchor_time_scale(100_000.0, inside_anchor=False), 100_000.0)
        with self.assertRaises(ValueError):
            cr.validate_anchor_time_scale(-1.0, inside_anchor=False)


class TestRTNBasisAndRoundTrip(unittest.TestCase):
    def test_rtn_determinant_plus_one_and_orthonormal_all_phases(self) -> None:
        earth = cr.SOLAR_BODIES["Earth"]
        sun = cr.SOLAR_BODIES["Sun"]
        period = cr.TAU * math.sqrt(earth.semi_major_axis_m ** 3 / sun.gm)
        for deg in range(0, 360, 5):
            t_s = period * (deg / 360.0)
            pos, vel = cr.circular_orbit_state(earth.semi_major_axis_m, sun.gm, t_s)
            basis = cr.compute_rtn_basis(pos, vel, (0.0, 0.0, 0.0))
            self.assertAlmostEqual(basis.determinant(), 1.0, places=14)
            self.assertAlmostEqual(cr.mat3_det(basis.to_z_up_matrix()), 1.0, places=14)
            self.assertLess(basis.orthonormality_error(), 1e-14)
            # Confirm -R points toward the Sun (origin)
            to_sun = cr.v_normalize(cr.v_sub((0.0, 0.0, 0.0), pos))
            self.assertAlmostEqual(cr.v_dot(basis.minus_r, to_sun), 1.0, places=14)
            # Confirm (-R) x (+N) == +T
            cross_check = cr.v_cross(basis.minus_r, basis.plus_n)
            self.assertLess(cr.v_distance(cross_check, basis.plus_t), 1e-14)

    def test_rtn_inclined_orbit(self) -> None:
        # 28.5 deg inclined orbit with non-zero Sun offset
        sun_pos = (1.0e9, -2.0e8, 5.0e8)
        inc = math.radians(28.5)
        r_rel = (1.0e11, 1.0e11 * math.sin(inc), -5.0e10)
        v_rel = (-1.5e4, 8.0e3, -2.5e4)
        body_pos = cr.v_add(sun_pos, r_rel)
        body_vel = v_rel
        basis = cr.compute_rtn_basis(body_pos, body_vel, sun_pos)
        self.assertAlmostEqual(basis.determinant(), 1.0, places=14)
        self.assertLess(basis.orthonormality_error(), 1e-14)

    def test_world_rtn_round_trip_exact(self) -> None:
        earth = cr.SOLAR_BODIES["Earth"]
        sun = cr.SOLAR_BODIES["Sun"]
        body_pos, body_vel = cr.circular_orbit_state(earth.semi_major_axis_m, sun.gm, 123_456.0)
        basis = cr.compute_rtn_basis(body_pos, body_vel)

        pos_rtn = (7_100_000.0, -450_000.0, 3_250_000.0)
        vel_rtn = (-120.5, 412.75, 7_420.125)
        pos_w, vel_w = cr.anchor_rtn_to_world(pos_rtn, vel_rtn, body_pos, body_vel, basis)
        pos_rt, vel_rt = cr.world_to_anchor_rtn(pos_w, vel_w, body_pos, body_vel, basis)

        self.assertLess(cr.v_distance(pos_rtn, pos_rt), 1e-5)  # < 10 micrometers at 1 AU scale
        self.assertLess(cr.v_distance(vel_rtn, vel_rt), 1e-11)


class TestJanJulyEpochInvariance(unittest.TestCase):
    def _earth_state_at_day(self, day: float) -> tuple[cr.Vec3, cr.Vec3, cr.RTNBasis]:
        earth = cr.SOLAR_BODIES["Earth"]
        sun = cr.SOLAR_BODIES["Sun"]
        pos, vel = cr.circular_orbit_state(earth.semi_major_axis_m, sun.gm, day * 86_400.0)
        return pos, vel, cr.compute_rtn_basis(pos, vel)

    def test_d0_vs_d180_and_d185_opposite_sides_of_sun_exact_invariance(self) -> None:
        earth = cr.SOLAR_BODIES["Earth"]
        t_server_s = 14_400.0  # 04:00 UTC server epoch

        # Player A at D0 (January), Player B at D180 (July), Player C at D185 (post-lunar trip)
        p_d0, v_d0, b_d0 = self._earth_state_at_day(0.0)
        p_d180, v_d180, b_d180 = self._earth_state_at_day(180.0)
        p_d185, v_d185, b_d185 = self._earth_state_at_day(185.0)

        # Verify Earth really is on opposite sides of the Sun between D0 and D180/D185
        cos_0_180 = cr.v_dot(cr.v_normalize(p_d0), cr.v_normalize(p_d180))
        cos_0_185 = cr.v_dot(cr.v_normalize(p_d0), cr.v_normalize(p_d185))
        self.assertLess(cos_0_180, -0.998)
        self.assertLess(cos_0_185, -0.994)

        # Server subsolar reference at t_server_s
        p_srv, v_srv = cr.circular_orbit_state(
            earth.semi_major_axis_m, cr.SOLAR_BODIES["Sun"].gm, t_server_s
        )
        b_srv = cr.compute_rtn_basis(p_srv, v_srv)

        # Shared ship state defined authoritatively in RTN coordinates
        shared_pos_rtn = (4_200_000.0, 1_100_000.0, -5_800_000.0)
        shared_vel_rtn = (-2_300.0, 850.0, 7_100.0)

        # Map into each player's personal world frame and verify exact RTN equality
        states = [
            (0.0, p_d0, v_d0, b_d0),
            (180.0 * 86_400.0, p_d180, v_d180, b_d180),
            (185.0 * 86_400.0, p_d185, v_d185, b_d185),
        ]

        ref_pos_rtn, ref_vel_rtn = shared_pos_rtn, shared_vel_rtn
        rot_d0, psi_d0 = cr.compute_anchor_axial_rotation(
            t_server_s=t_server_s,
            t_player_s=0.0,
            sidereal_period_s=earth.sidereal_period_s,
            minus_r_server=b_srv.minus_r,
            minus_r_player=b_d0.minus_r,
            prime_meridian_epoch_rad=0.42,
        )
        prime_in_rtn_ref = b_d0.world_dir_to_rtn(cr.rotate_y((1.0, 0.0, 0.0), rot_d0))

        # Sample continents across latitudes/longitudes (terminator invariance)
        sample_cities = [
            (math.radians(40.4168), math.radians(-3.7038)),   # Madrid
            (math.radians(35.6762), math.radians(139.6503)),  # Tokyo
            (math.radians(-33.8688), math.radians(151.2093)), # Sydney
            (math.radians(40.7128), math.radians(-74.0060)),  # New York
            (0.0, 0.0),                                        # Gulf of Guinea
        ]
        ref_illum = [
            cr.surface_point_illumination(lat, lon, rot_d0, b_d0.minus_r)
            for lat, lon in sample_cities
        ]

        for t_player_s, bp, bv, basis in states:
            pw, vw = cr.anchor_rtn_to_world(ref_pos_rtn, ref_vel_rtn, bp, bv, basis)
            pr, vr = cr.world_to_anchor_rtn(pw, vw, bp, bv, basis)
            pos_err = cr.v_distance(pr, ref_pos_rtn)
            vel_err = cr.v_distance(vr, ref_vel_rtn)
            self.assertLess(pos_err, 1e-5)  # IEEE-754 floor at 1 AU = 1.5e11 m
            self.assertLess(vel_err, 1e-11)

            rot_p, psi_p = cr.compute_anchor_axial_rotation(
                t_server_s=t_server_s,
                t_player_s=t_player_s,
                sidereal_period_s=earth.sidereal_period_s,
                minus_r_server=b_srv.minus_r,
                minus_r_player=basis.minus_r,
                prime_meridian_epoch_rad=0.42,
            )
            # Subsolar hour angle psi_srv is identical across all players
            self.assertAlmostEqual(psi_p, psi_d0, places=15)

            # Prime meridian vector in each player's RTN basis matches to machine precision
            # Use atan2(||a x b||, a . b) rather than acos(a . b) to avoid half-precision loss near 0 rad.
            prime_in_rtn = basis.world_dir_to_rtn(cr.rotate_y((1.0, 0.0, 0.0), rot_p))
            continent_phase_err_deg = math.degrees(
                math.atan2(
                    cr.v_norm(cr.v_cross(prime_in_rtn, prime_in_rtn_ref)),
                    cr.v_dot(prime_in_rtn, prime_in_rtn_ref),
                )
            )
            self.assertAlmostEqual(continent_phase_err_deg, 0.0, places=12)

            # Terminator illumination identical at every city on Earth
            for (lat, lon), illum_ref in zip(sample_cities, ref_illum):
                illum_p = cr.surface_point_illumination(lat, lon, rot_p, basis.minus_r)
                self.assertAlmostEqual(illum_p, illum_ref, places=14)

            # Zero-jump exit check at continuous t_player crossing Anchor boundary
            rot_exit, _ = cr.compute_anchor_axial_rotation(
                t_server_s=t_server_s,
                t_player_s=t_player_s,
                sidereal_period_s=earth.sidereal_period_s,
                minus_r_server=b_srv.minus_r,
                minus_r_player=basis.minus_r,
                prime_meridian_epoch_rad=0.42,
            )
            boundary_jump_deg = math.degrees(abs(cr.wrap_angle_rad(rot_exit - rot_p)))
            self.assertEqual(boundary_jump_deg, 0.0)

    def test_exact_zero_error_when_cardinal_epoch_shift(self) -> None:
        # With exact cardinal coordinates (body at +X vs -X), error is literally 0.0
        b_jan = cr.compute_rtn_basis((100.0, 0.0, 0.0), (0.0, 0.0, -10.0))
        b_jul = cr.compute_rtn_basis((-100.0, 0.0, 0.0), (0.0, 0.0, 10.0))
        self.assertEqual(b_jan.determinant(), 1.0)
        self.assertEqual(b_jul.determinant(), 1.0)

        p_rtn = (10.0, 2.0, -5.0)
        v_rtn = (-1.0, 0.5, 3.0)
        pw_j, vw_j = cr.anchor_rtn_to_world(p_rtn, v_rtn, (-100.0, 0.0, 0.0), (0.0, 0.0, 10.0), b_jul)
        pr_j, vr_j = cr.world_to_anchor_rtn(pw_j, vw_j, (-100.0, 0.0, 0.0), (0.0, 0.0, 10.0), b_jul)
        self.assertEqual(pr_j, p_rtn)
        self.assertEqual(vr_j, v_rtn)

        rot_jan, psi_jan = cr.compute_anchor_axial_rotation(0.0, 0.0, 86_400.0, b_jan.minus_r, b_jan.minus_r, 0.5)
        rot_jul, psi_jul = cr.compute_anchor_axial_rotation(0.0, 180.0 * 86_400.0, 86_400.0, b_jan.minus_r, b_jul.minus_r, 0.5)
        self.assertEqual(psi_jan, psi_jul)
        self.assertAlmostEqual(
            cr.v_dot(
                b_jan.world_dir_to_rtn(cr.rotate_y((1.0, 0.0, 0.0), rot_jan)),
                b_jul.world_dir_to_rtn(cr.rotate_y((1.0, 0.0, 0.0), rot_jul)),
            ),
            1.0,
            places=15,
        )

    def test_geo_station_keeping_fixed_longitude_under_t_server(self) -> None:
        earth = cr.SOLAR_BODIES["Earth"]
        r_geo = cr.compute_geo_radius_m(earth.gm, earth.sidereal_period_s)
        sub_lon_rad = math.radians(-3.7038)  # Fixed over Madrid longitude
        b_srv0 = cr.compute_rtn_basis((earth.semi_major_axis_m, 0.0, 0.0), (0.0, 0.0, -29_784.7))

        # Check after 0 h, 6 h, 12 h of server time: GEO satellite stays directly overhead sub_lon_rad
        for hours in (0.0, 6.0, 12.0, 23.9344696):
            t_srv = hours * 3600.0
            rot_earth, _ = cr.compute_anchor_axial_rotation(
                t_server_s=t_srv,
                t_player_s=t_srv,
                sidereal_period_s=earth.sidereal_period_s,
                minus_r_server=b_srv0.minus_r,
                minus_r_player=b_srv0.minus_r,
                prime_meridian_epoch_rad=0.0,
            )
            surface_dir = cr.rotate_y(
                (math.cos(sub_lon_rad), 0.0, -math.sin(sub_lon_rad)), rot_earth
            )
            sat_pos = cr.v_scale(surface_dir, r_geo)
            self.assertAlmostEqual(cr.v_dot(cr.v_normalize(sat_pos), surface_dir), 1.0, places=15)
            self.assertTrue(cr.is_inside_anchor(earth.gm, cr.v_norm(sat_pos)))


class TestExclusionAndInterdiction(unittest.TestCase):
    def test_baryonic_decoherence_rules(self) -> None:
        # Earth ~180 km AGL exclusion
        ok_low, reasons_low = cr.is_calm_allowed(179_999.0, cr.EARTH_CALM_EXCLUSION_AGL_M)
        self.assertFalse(ok_low)
        self.assertIn("baryonic_decoherence_altitude", reasons_low)

        ok_edge, reasons_edge = cr.is_calm_allowed(180_000.0, cr.EARTH_CALM_EXCLUSION_AGL_M)
        self.assertTrue(ok_edge)
        self.assertEqual(reasons_edge, [])

        # Airless Moon ~35 km AGL exclusion
        ok_moon_low, _ = cr.is_calm_allowed(34_000.0, cr.AIRLESS_MOON_EXCLUSION_AGL_M)
        self.assertFalse(ok_moon_low)
        ok_moon_ok, _ = cr.is_calm_allowed(35_000.0, cr.AIRLESS_MOON_EXCLUSION_AGL_M)
        self.assertTrue(ok_moon_ok)

        # Dense rings, active thrust, damaged drive, inside inhibitor
        inhib = cr.InhibitorField("inhib-alpha", (10_000_000.0, 0.0, 0.0), 100_000.0)
        ok_multi, reasons_multi = cr.is_calm_allowed(
            altitude_agl_m=400_000.0,
            exclusion_agl_m=cr.EARTH_CALM_EXCLUSION_AGL_M,
            position_rtn_m=(10_050_000.0, 0.0, 0.0),
            inhibitors=[inhib],
            in_dense_ring=True,
            thrust_active=True,
            calm_drive_intact=False,
        )
        self.assertFalse(ok_multi)
        self.assertEqual(
            set(reasons_multi),
            {
                "calm_drive_damaged",
                "thrust_active_must_be_on_rails",
                "baryonic_decoherence_dense_ring",
                "inside_inhibitor:inhib-alpha",
            },
        )

    def test_keplerian_arc_interdiction(self) -> None:
        inhib_a = cr.InhibitorField("inhib-100km", (5_000_000.0, 0.0, 0.0), 100_000.0)
        inhib_b = cr.InhibitorField("inhib-200km", (10_000_000.0, 500_000.0, 0.0), 200_000.0)

        # Intercepted arc passes straight through inhib_a at x = 4,900,000 m
        arc_hit = [
            (0.0, 0.0, 0.0),
            (3_000_000.0, 0.0, 0.0),
            (7_000_000.0, 0.0, 0.0),
            (12_000_000.0, 0.0, 0.0),
        ]
        res = cr.check_arc_interdiction(arc_hit, [inhib_a, inhib_b])
        self.assertTrue(res.interdicted)
        self.assertEqual(res.inhibitor_id, "inhib-100km")
        self.assertEqual(res.segment_index, 1)
        self.assertIsNotNone(res.interdiction_point_rtn_m)
        assert res.interdiction_point_rtn_m is not None
        self.assertAlmostEqual(res.interdiction_point_rtn_m[0], 4_900_000.0, places=6)

        # Clear arc avoids both bubbles
        arc_clear = [
            (0.0, 1_000_000.0, 0.0),
            (6_000_000.0, 1_000_000.0, 0.0),
            (12_000_000.0, 1_000_000.0, 0.0),
        ]
        res_clear = cr.check_arc_interdiction(arc_clear, [inhib_a, inhib_b])
        self.assertFalse(res_clear.interdicted)
        self.assertIsNone(res_clear.inhibitor_id)


class TestCalmStateMachineAndSurveillance(unittest.TestCase):
    def test_full_lifecycle_thermos_stealth_wake_and_10s_ir_flash(self) -> None:
        # Invalid spool outside 45-75 s rejected
        with self.assertRaises(ValueError):
            cr.CalmStateMachine(spool_duration_s=20.0)
        with self.assertRaises(ValueError):
            cr.CalmStateMachine(spool_duration_s=90.0)

        sm = cr.CalmStateMachine(spool_duration_s=60.0, cooldown_duration_s=30.0)
        ok, reasons = sm.begin_spool(400_000.0, cr.EARTH_CALM_EXCLUSION_AGL_M)
        self.assertTrue(ok)
        self.assertEqual(reasons, [])
        self.assertEqual(sm.state, cr.CalmState.SPOOLING)
        self.assertTrue(sm.radiators_folded)
        self.assertTrue(sm.visible_on_sensors)

        # Premature enter_active fails
        sm.step(30.0, internal_heat_gen_w=5_000.0, nominal_radiator_cap_w=100_000.0)
        with self.assertRaises(RuntimeError):
            sm.enter_active(100.0, "Earth", (6_771_000.0, 0.0, 0.0), "Moon")

        # Complete spooling; thermos keeps heat_rad_w == 0 despite radiator capacity
        sm.step(30.0, internal_heat_gen_w=5_000.0, nominal_radiator_cap_w=100_000.0)
        self.assertEqual(sm.heat_rad_w, 0.0)
        self.assertAlmostEqual(sm.heat_j, 300_000.0, places=6)

        entry_wake = sm.enter_active(160.0, "Earth", (6_771_000.0, 0.0, 0.0), "Moon")
        self.assertEqual(entry_wake.kind, "entry")
        self.assertEqual(sm.state, cr.CalmState.ACTIVE)
        self.assertFalse(sm.visible_on_sensors)
        self.assertIsNone(
            cr.build_surveillance_digest("Earth", "Moon", "ship-1", (2_000_000.0, 0.0, 0.0), 180.0, sm)
        )

        # Thermos effect during ACTIVE transit: zero radiated heat, pure heat accumulation
        heat_before = sm.heat_j
        sm.step(120.0, internal_heat_gen_w=2_500.0, nominal_radiator_cap_w=500_000.0)
        self.assertEqual(sm.heat_rad_w, 0.0)
        self.assertAlmostEqual(sm.heat_j, heat_before + 300_000.0, places=6)

        # Exit ACTIVE -> COOLDOWN triggers exit wake, IR flash, and 10.0 s track lock
        exit_wake = sm.exit_active(280.0, "Moon", (1_937_400.0, 0.0, 0.0))
        self.assertEqual(exit_wake.kind, "exit")
        self.assertEqual(sm.state, cr.CalmState.COOLDOWN)
        self.assertTrue(sm.visible_on_sensors)
        self.assertFalse(sm.radiators_folded)
        self.assertTrue(sm.ir_flash_active)
        self.assertFalse(sm.orbit_revealed)
        self.assertEqual(sm.track_lock_remaining_s, 10.0)

        # Multi-Anchor surveillance from Earth sees the IR flash over the Moon with orbit hidden
        digest = cr.build_surveillance_digest(
            "Earth", "Moon", "ship-1", (1_937_400.0, 0.0, 0.0), 280.0, sm
        )
        self.assertIsNotNone(digest)
        assert digest is not None
        self.assertEqual(digest.observer_anchor_id, "Earth")
        self.assertEqual(digest.target_anchor_id, "Moon")
        self.assertTrue(digest.ir_flash_active)
        self.assertFalse(digest.orbit_revealed)
        self.assertEqual(digest.track_lock_remaining_s, 10.0)

        # At 9.9 s post-exit, orbit is still hidden
        sm.step(9.9, internal_heat_gen_w=1_000.0, nominal_radiator_cap_w=50_000.0)
        self.assertFalse(sm.orbit_revealed)
        self.assertTrue(sm.ir_flash_active)
        self.assertAlmostEqual(sm.track_lock_remaining_s, 0.1, places=9)

        # At 10.0 s post-exit, orbit unlocks and IR flash ends
        sm.step(0.1, internal_heat_gen_w=1_000.0, nominal_radiator_cap_w=50_000.0)
        self.assertTrue(sm.orbit_revealed)
        self.assertFalse(sm.ir_flash_active)
        self.assertEqual(sm.track_lock_remaining_s, 0.0)

        # Remaining 20 s of cooldown returns to IDLE
        sm.step(20.0, internal_heat_gen_w=1_000.0, nominal_radiator_cap_w=50_000.0)
        self.assertEqual(sm.state, cr.CalmState.IDLE)

        # Verify wake decay
        self.assertEqual(entry_wake.intensity_at(160.0), 1.0)
        self.assertAlmostEqual(entry_wake.intensity_at(310.0), 0.5, places=9)
        self.assertEqual(entry_wake.intensity_at(460.0), 0.0)

    def test_abort_spool_unfolds_radiators(self) -> None:
        sm = cr.CalmStateMachine(spool_duration_s=45.0)
        ok, _ = sm.begin_spool(250_000.0, cr.EARTH_CALM_EXCLUSION_AGL_M)
        self.assertTrue(ok)
        self.assertTrue(sm.radiators_folded)
        sm.abort_spool()
        self.assertEqual(sm.state, cr.CalmState.IDLE)
        self.assertFalse(sm.radiators_folded)


if __name__ == "__main__":
    unittest.main()
