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

## Engine-agnostic GDScript 4 reference mirror for the CALM + RTN Temporal
## Anchors 3-layer multiplayer orbital architecture.
##
## Uses Godot's right-handed Y-up Basis with columns [-R_hat, +N_hat, +T_hat],
## which satisfies (-R_hat).cross(+N_hat) == +T_hat and determinant() == +1.0.
## (Note: ordering columns as [-R_hat, +T_hat, +N_hat] yields det == -1.0.)
class_name CalmRtn
extends RefCounted

const GAMMA_CRIT_DEFAULT: float = 3.19e-9
const EARTH_CALM_EXCLUSION_AGL_M: float = 180000.0
const AIRLESS_MOON_EXCLUSION_AGL_M: float = 35000.0
const SPOOL_DURATION_MIN_S: float = 45.0
const SPOOL_DURATION_MAX_S: float = 75.0
const TRACK_LOCK_DURATION_S: float = 10.0
const INHIBITOR_RADIUS_MIN_M: float = 50000.0
const INHIBITOR_RADIUS_MAX_M: float = 200000.0

enum CalmState {
	IDLE,
	SPOOLING,
	ACTIVE,
	COOLDOWN,
}


static func wrap_angle_rad(angle_rad: float) -> float:
	var wrapped: float = fposmod(angle_rad + PI, TAU) - PI
	if wrapped == -PI:
		return PI
	return wrapped


static func compute_tidal_gradient(gm: float, radius_m: float) -> float:
	assert(gm >= 0.0, "gm must be non-negative")
	assert(radius_m > 0.0, "radius_m must be strictly positive")
	return gm / (radius_m * radius_m * radius_m)


static func compute_anchor_radius_m(gm: float, gamma_crit: float = GAMMA_CRIT_DEFAULT) -> float:
	assert(gm > 0.0, "gm must be strictly positive")
	assert(gamma_crit > 0.0, "gamma_crit must be strictly positive")
	return pow(gm / gamma_crit, 1.0 / 3.0)


static func is_inside_anchor(
	gm: float,
	radius_m: float,
	gamma_crit: float = GAMMA_CRIT_DEFAULT
) -> bool:
	return compute_tidal_gradient(gm, radius_m) > gamma_crit


static func check_anchor_non_overlap(
	radius_a_m: float,
	radius_b_m: float,
	center_separation_m: float
) -> Dictionary:
	var clearance_m: float = center_separation_m - (radius_a_m + radius_b_m)
	return {
		"is_disjoint": clearance_m > 0.0,
		"clearance_m": clearance_m,
	}


static func validate_anchor_time_scale(requested_warp: float, inside_anchor: bool) -> float:
	if inside_anchor and absf(requested_warp - 1.0) > 1e-12:
		push_error("Physics/time warp is forbidden inside a Synchronization Anchor; forcing 1.0x.")
		return 1.0
	return maxf(0.0, requested_warp)


## Builds right-handed orthonormal Basis with columns:
##   x = -R_hat (toward Sun), y = +N_hat (orbit normal), z = +T_hat (prograde).
static func compute_rtn_basis(
	body_pos: Vector3,
	body_vel: Vector3,
	sun_pos: Vector3 = Vector3.ZERO,
	sun_vel: Vector3 = Vector3.ZERO
) -> Basis:
	var r_rel: Vector3 = body_pos - sun_pos
	var v_rel: Vector3 = body_vel - sun_vel
	var r_hat: Vector3 = r_rel.normalized()
	var n_hat: Vector3 = r_rel.cross(v_rel).normalized()
	var t_hat: Vector3 = n_hat.cross(r_hat).normalized()
	var minus_r: Vector3 = -r_hat
	return Basis(minus_r, n_hat, t_hat)


static func world_to_anchor_rtn_pos(pos_world: Vector3, body_pos: Vector3, basis: Basis) -> Vector3:
	return basis.transposed() * (pos_world - body_pos)


static func world_to_anchor_rtn_vel(vel_world: Vector3, body_vel: Vector3, basis: Basis) -> Vector3:
	return basis.transposed() * (vel_world - body_vel)


static func anchor_rtn_to_world_pos(pos_rtn: Vector3, body_pos: Vector3, basis: Basis) -> Vector3:
	return body_pos + (basis * pos_rtn)


static func anchor_rtn_to_world_vel(vel_rtn: Vector3, body_vel: Vector3, basis: Basis) -> Vector3:
	return body_vel + (basis * vel_rtn)


static func sunward_azimuth_rad(minus_r: Vector3) -> float:
	return atan2(-minus_r.z, minus_r.x)


static func compute_subsolar_hour_angle(
	t_server_s: float,
	sidereal_period_s: float,
	sunward_azimuth_server_rad: float,
	prime_meridian_epoch_rad: float = 0.0,
	epoch_s: float = 0.0
) -> float:
	var omega_sid: float = TAU / sidereal_period_s
	var phi_srv: float = prime_meridian_epoch_rad + omega_sid * (t_server_s - epoch_s)
	return wrap_angle_rad(phi_srv - sunward_azimuth_server_rad)


## Returns { "rot_render_rad": float, "psi_srv_rad": float }.
static func compute_anchor_axial_rotation(
	t_server_s: float,
	_t_player_s: float,
	sidereal_period_s: float,
	minus_r_server: Vector3,
	minus_r_player: Vector3,
	prime_meridian_epoch_rad: float = 0.0,
	epoch_s: float = 0.0
) -> Dictionary:
	var theta_srv: float = sunward_azimuth_rad(minus_r_server)
	var theta_player: float = sunward_azimuth_rad(minus_r_player)
	var psi_srv: float = compute_subsolar_hour_angle(
		t_server_s,
		sidereal_period_s,
		theta_srv,
		prime_meridian_epoch_rad,
		epoch_s
	)
	var rot_render: float = wrap_angle_rad(theta_player + psi_srv)
	return {
		"rot_render_rad": rot_render,
		"psi_srv_rad": psi_srv,
	}


## inhibitors: Array of Dictionaries { "id": String, "center_rtn_m": Vector3, "radius_m": float }.
static func is_calm_allowed(
	altitude_agl_m: float,
	exclusion_agl_m: float,
	position_rtn_m: Vector3 = Vector3.ZERO,
	inhibitors: Array = [],
	in_dense_ring: bool = false,
	thrust_active: bool = false,
	calm_drive_intact: bool = true,
	inside_inhibitor_margin_m: float = 0.0
) -> Dictionary:
	return CalmController.check_calm_allowed(
		altitude_agl_m,
		exclusion_agl_m,
		position_rtn_m,
		inhibitors,
		in_dense_ring,
		thrust_active,
		calm_drive_intact,
		inside_inhibitor_margin_m
	)


static func _segment_sphere_entry(
	p0: Vector3,
	p1: Vector3,
	center: Vector3,
	radius: float
) -> float:
	var d: Vector3 = p1 - p0
	var m: Vector3 = p0 - center
	var r_sq: float = radius * radius
	var c: float = m.dot(m) - r_sq
	if c <= 0.0:
		return 0.0
	var a: float = d.dot(d)
	if a == 0.0:
		return -1.0
	var b: float = m.dot(d)
	if b > 0.0:
		return -1.0
	var disc: float = b * b - a * c
	if disc < 0.0:
		return -1.0
	var t: float = (-b - sqrt(disc)) / a
	if t >= 0.0 and t <= 1.0:
		return t
	return -1.0


static func check_arc_interdiction(arc_points_rtn_m: PackedVector3Array, inhibitors: Array) -> Dictionary:
	if arc_points_rtn_m.size() < 2 or inhibitors.is_empty():
		return {"interdicted": false}
	for seg_idx in range(arc_points_rtn_m.size() - 1):
		var p0: Vector3 = arc_points_rtn_m[seg_idx]
		var p1: Vector3 = arc_points_rtn_m[seg_idx + 1]
		var best_t: float = 2.0
		var best_id: String = ""
		for inhib in inhibitors:
			var t_hit: float = _segment_sphere_entry(
				p0,
				p1,
				inhib["center_rtn_m"],
				float(inhib["radius_m"])
			)
			if t_hit >= 0.0 and t_hit < best_t:
				best_t = t_hit
				best_id = String(inhib["id"])
		if best_t <= 1.0:
			return {
				"interdicted": true,
				"inhibitor_id": best_id,
				"segment_index": seg_idx,
				"segment_t": best_t,
				"interdiction_point_rtn_m": p0 + (p1 - p0) * best_t,
			}
	return {"interdicted": false}


class CalmController:
	extends RefCounted

	var spool_duration_s: float = 60.0
	var cooldown_duration_s: float = 30.0
	var track_lock_duration_s: float = TRACK_LOCK_DURATION_S
	var wake_ttl_s: float = 300.0

	var state: CalmState = CalmState.IDLE
	var state_elapsed_s: float = 0.0
	var radiators_folded: bool = false
	var heat_j: float = 0.0
	var heat_rad_w: float = 0.0
	var visible_on_sensors: bool = true
	var ir_flash_active: bool = false
	var orbit_revealed: bool = true
	var track_lock_remaining_s: float = 0.0
	var wakes: Array[Dictionary] = []

	static func check_calm_allowed(
		altitude_agl_m: float,
		exclusion_agl_m: float,
		position_rtn_m: Vector3 = Vector3.ZERO,
		inhibitors: Array = [],
		in_dense_ring: bool = false,
		thrust_active: bool = false,
		calm_drive_intact: bool = true,
		inside_inhibitor_margin_m: float = 0.0
	) -> Dictionary:
		var reasons: Array[String] = []
		if not calm_drive_intact:
			reasons.append("calm_drive_damaged")
		if thrust_active:
			reasons.append("thrust_active_must_be_on_rails")
		if altitude_agl_m < exclusion_agl_m:
			reasons.append("baryonic_decoherence_altitude")
		if in_dense_ring:
			reasons.append("baryonic_decoherence_dense_ring")
		for inhib in inhibitors:
			var center: Vector3 = inhib["center_rtn_m"]
			var rad: float = float(inhib["radius_m"]) + inside_inhibitor_margin_m
			if position_rtn_m.distance_to(center) <= rad:
				reasons.append("inside_inhibitor:%s" % String(inhib["id"]))
		return {
			"allowed": reasons.is_empty(),
			"reasons": reasons,
		}

	func begin_spool(
		altitude_agl_m: float,
		exclusion_agl_m: float,
		position_rtn_m: Vector3 = Vector3.ZERO,
		inhibitors: Array = [],
		in_dense_ring: bool = false,
		thrust_active: bool = false,
		calm_drive_intact: bool = true
	) -> Dictionary:
		if state != CalmState.IDLE:
			return {"allowed": false, "reasons": ["invalid_state"]}
		var check: Dictionary = check_calm_allowed(
			altitude_agl_m,
			exclusion_agl_m,
			position_rtn_m,
			inhibitors,
			in_dense_ring,
			thrust_active,
			calm_drive_intact
		)
		if not check["allowed"]:
			return check
		state = CalmState.SPOOLING
		state_elapsed_s = 0.0
		radiators_folded = true
		heat_rad_w = 0.0
		visible_on_sensors = true
		return check

	func abort_spool() -> void:
		if state != CalmState.SPOOLING:
			return
		state = CalmState.IDLE
		state_elapsed_s = 0.0
		radiators_folded = false

	func enter_active(
		t_server_s: float,
		origin_anchor_id: String,
		origin_rtn_m: Vector3,
		target_anchor_id: String = ""
	) -> Dictionary:
		assert(state == CalmState.SPOOLING, "Must be SPOOLING to enter ACTIVE")
		assert(state_elapsed_s + 1e-6 >= spool_duration_s, "Spool not finished")
		state = CalmState.ACTIVE
		state_elapsed_s = 0.0
		radiators_folded = true
		heat_rad_w = 0.0
		visible_on_sensors = false
		ir_flash_active = false
		orbit_revealed = false
		track_lock_remaining_s = 0.0
		var wake := {
			"kind": "entry",
			"anchor_id": origin_anchor_id,
			"position_rtn_m": origin_rtn_m,
			"target_anchor_id": target_anchor_id,
			"created_t_server_s": t_server_s,
			"ttl_s": wake_ttl_s,
		}
		wakes.append(wake)
		return wake

	func exit_active(
		t_server_s: float,
		arrival_anchor_id: String,
		arrival_rtn_m: Vector3
	) -> Dictionary:
		assert(state == CalmState.ACTIVE, "Must be ACTIVE to exit")
		state = CalmState.COOLDOWN
		state_elapsed_s = 0.0
		radiators_folded = false
		visible_on_sensors = true
		ir_flash_active = true
		orbit_revealed = false
		track_lock_remaining_s = track_lock_duration_s
		var wake := {
			"kind": "exit",
			"anchor_id": arrival_anchor_id,
			"position_rtn_m": arrival_rtn_m,
			"target_anchor_id": "",
			"created_t_server_s": t_server_s,
			"ttl_s": wake_ttl_s,
		}
		wakes.append(wake)
		return wake

	func step(dt_s: float, internal_heat_gen_w: float = 0.0, nominal_radiator_cap_w: float = 0.0) -> void:
		if dt_s < 0.0:
			return
		state_elapsed_s += dt_s
		if state == CalmState.SPOOLING or state == CalmState.ACTIVE:
			heat_rad_w = 0.0
		else:
			heat_rad_w = maxf(0.0, nominal_radiator_cap_w)
		heat_j = maxf(0.0, heat_j + (internal_heat_gen_w - heat_rad_w) * dt_s)

		if state == CalmState.COOLDOWN and not orbit_revealed:
			track_lock_remaining_s = maxf(0.0, track_lock_remaining_s - dt_s)
			if track_lock_remaining_s <= 1e-6:
				track_lock_remaining_s = 0.0
				ir_flash_active = false
				orbit_revealed = true

		if state == CalmState.COOLDOWN and state_elapsed_s + 1e-6 >= cooldown_duration_s:
			state = CalmState.IDLE
			state_elapsed_s = 0.0
			ir_flash_active = false
			orbit_revealed = true
			track_lock_remaining_s = 0.0
