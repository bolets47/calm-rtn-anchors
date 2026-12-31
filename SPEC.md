# CALM + RTN Temporal Anchors — Formal Technical Specification

**Version:** `1.0.0`  
**Date:** `2026-12-31`  
**Author:** `bolets47`  
**License:** [Creative Commons Attribution 4.0 International (CC BY 4.0)](LICENSE-DOCS)  
**Reference Code:** [`reference/python/calm_rtn.py`](reference/python/calm_rtn.py) · [`reference/gdscript/calm_rtn.gd`](reference/gdscript/calm_rtn.gd) (Apache-2.0 + [`NOTICE`](NOTICE))

---

## Table of Contents

1. [Scope & Definitions](#1-scope--definitions)
2. [Synchronization Anchors & Tidal Threshold $\Gamma_{\text{crit}}$](#2-synchronization-anchors--tidal-threshold-gamma_textcrit)
3. [Orthonormal Right-Handed RTN Frame](#3-orthonormal-right-handed-rtn-frame)
4. [Subsolar Axial Locking & January ↔ July Invariance Proof](#4-subsolar-axial-locking--january--july-invariance-proof)
5. [CALM Drive State Machine & Tactical Mechanics](#5-calm-drive-state-machine--tactical-mechanics)
6. [Baryonic Decoherence Exclusion & Inhibitor Interdiction](#6-baryonic-decoherence-exclusion--inhibitor-interdiction)
7. [GEO Station-Keeping & Anchor-to-Anchor Freighter Routes](#7-geo-station-keeping--anchor-to-anchor-freighter-routes)
8. [Dual-Rate Network Protocol & Server Authority](#8-dual-rate-network-protocol--server-authority)
9. [Validation Requirements & Reference Invariants](#9-validation-requirements--reference-invariants)
10. [Attribution & Prior-Art Notice](#10-attribution--prior-art-notice)

---

## 1. Scope & Definitions

This specification defines a self-contained, engine-agnostic 3-layer multiplayer architecture for persistent orbital simulations that must preserve both **personal Keplerian time warp** and **synchronized `1×` real-time orbital operations**.

| Symbol | Meaning | Units |
| --- | --- | --- |
| $t_{\text{server}}$ | Authoritative global server epoch driving Anchor physics, axial hour angles, wakes, freighter schedules, and GEO station-keeping | `s` |
| $t_{\text{player}}$ | Individual player's orbital calendar epoch used for heliocentric planet placement and celestial sphere orientation | `s` |
| $GM$ | Central body's standard gravitational parameter | `m^3 s^-2` |
| $r$ | Radial distance from central body center | `m` |
| $\Gamma(r)$ | Gravitational tidal gradient scalar $GM / r^3$ | `s^-2` |
| $\Gamma_{\text{crit}}$ | Critical tidal gradient threshold defining Synchronization Anchor boundaries (`3.19e-9 s^-2`) | `s^-2` |
| $B_{\text{RTN}}$ | Orthonormal right-handed Anchor basis with $\det(B_{\text{RTN}}) = +1$ | dimensionless |
| $\theta_{-\hat{R}}(t)$ | Azimuth of the anti-radial sunward vector $-\hat{R}(t)$ in the orbital plane | `rad` |
| $\psi_{\text{srv}}$ | Server-epoch subsolar hour angle of the planet's prime meridian | `rad` |
| $\omega_{\text{sid}}$ | Sidereal axial rotation rate $2\pi / T_{\text{sid}}$ | `rad s^-1` |

**Layer 1 (Patched-Conic SOI):** Outside Synchronization Anchors, ships evolve under patched-conic dominant-body gravity on their personal calendar $t_{\text{player}}$. Heliocentric rendering and starfield orientation always evaluate at $t_{\text{player}}$ so crossing any SOI or Anchor boundary incurs zero positional or angular discontinuity.

**Layer 2 (Synchronization Anchor):** Inside a body's Anchor ($\Gamma(r) > \Gamma_{\text{crit}}$), physics and time scale are locked strictly to $1.0\times$ under $t_{\text{server}}$ in an RTN frame whose axial spin is anchored to $\psi_{\text{srv}}$.

**Layer 3 (Exclusion & CALM Tactical Layer):** Physical exclusion (baryonic decoherence) prevents CALM engagement near dense atmospheres and rings; active CALM modules obey on-rails zero-thrust, folded-radiator thermal accumulation, stealth, temporal wakes, inhibitor interdiction, IR emergence flash, and a `10.0 s` orbital determination lock.

---

## 2. Synchronization Anchors & Tidal Threshold $\Gamma_{\text{crit}}$

### 2.1 Defining Inequality

A point at distance $r > 0$ from a celestial body with gravitational parameter $GM$ belongs to that body's **Synchronization Anchor** if and only if:

$$\Gamma(r) = \frac{GM}{r^3} > \Gamma_{\text{crit}}, \qquad \Gamma_{\text{crit}} = 3.19 \times 10^{-9}\text{ s}^{-2}$$

Solving for the spherical Anchor boundary radius yields:

$$r_{\text{anchor}} = \left(\frac{GM}{\Gamma_{\text{crit}}}\right)^{1/3}$$

### 2.2 Rationale for $\Gamma_{\text{crit}} = 3.19 \times 10^{-9}\text{ s}^{-2}$

1. **Encloses Earth GEO:** Geostationary radius is $r_{\text{GEO}} = (GM_\oplus / \omega_\oplus^2)^{1/3} = 42,164.17\text{ km}$, where $\Gamma(r_{\text{GEO}}) = \omega_\oplus^2 = 5.3175 \times 10^{-9}\text{ s}^{-2} \approx 1.667\,\Gamma_{\text{crit}}$. Choosing $\Gamma_{\text{crit}} \approx 0.600\,\omega_\oplus^2$ keeps every LEO, MEO, and GEO orbit comfortably inside Earth's single synchronized Anchor (`49,994 km`).
2. **Zero planet–major-moon overlap:** Every major planet-moon pair remains strictly disjoint even at periapsis/perigee: $r_{\text{parent}} + r_{\text{moon}} < r_{\text{peri}}$.
3. **Physical scalability:** Because $r_{\text{anchor}} \propto M^{1/3} \propto R_{\text{body}}$ for bodies of comparable mean density, terrestrial planets obtain Anchor radii around `6.6–7.9` body radii, while gas giants stay around `3.9–4.9` body radii.

### 2.3 Solar System Anchor Radii Table

Computed from nominal IAU/JPL `GM` values at $\Gamma_{\text{crit}} = 3.19 \times 10^{-9}\text{ s}^{-2}$:

| Body | `GM` (`m^3 s^-2`) | Mean Radius (`km`) | Exact $r_{\text{anchor}}$ (`km`) | Nominal $r_{\text{anchor}}$ (`km`) | $r_{\text{anchor}} / R_{\text{mean}}$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| **Sun** | `1.3271244e20` | `695,700` | `3,465,029.88` | **`3,465,030`** | `4.98` |
| Mercury | `2.2032000e13` | `2,439.7` | `19,043.84` | `19,044` | `7.81` |
| Venus | `3.2485900e14` | `6,051.8` | `46,698.34` | `46,698` | `7.72` |
| **Earth** | `3.986004418e14` | `6,371.0` | `49,993.75` | **`49,994`** | `7.85` |
| **Moon** | `4.9048695e12` | `1,737.4` | `11,541.94` | **`11,542`** | `6.64` |
| **Mars** | `4.2828370e13` | `3,389.5` | `23,767.32` | **`23,767`** | `7.01` |
| **Jupiter** | `1.26686534e17` | `69,911.0` | `341,177.14` | **`341,177`** | `4.88` |
| Io | `5.9599160e12` | `1,821.6` | `12,316.38` | `12,316` | `6.76` |
| Europa | `3.2027390e12` | `1,560.8` | `10,013.29` | `10,013` | `6.42` |
| Ganymede | `9.8878340e12` | `2,634.1` | `14,580.42` | `14,580` | `5.54` |
| Callisto | `7.1792890e12` | `2,410.3` | `13,104.80` | `13,105` | `5.44` |
| **Saturn** | `3.7931187e16` | `58,232.0` | `228,245.34` | **`228,245`** | `3.92` |
| Titan | `8.978138845e12` | `2,574.7` | `14,118.82` | `14,119` | `5.48` |
| Uranus | `5.7939390e15` | `25,362.0` | `122,009.71` | `122,010` | `4.81` |
| Neptune | `6.8365290e15` | `24,622.0` | `128,928.32` | `128,928` | `5.24` |

### 2.4 Non-Overlap Verification (Zero Major Planet–Moon Overlap)

For any pair $(A, B)$ separated by center distance $d_{AB}$, strict disjointness requires $\text{clearance} = d_{AB} - (r_A + r_B) > 0$:

| Pair | Mean SMA (`km`) | Periapsis (`km`) | $r_A + r_B$ (`km`) | SMA Clearance (`km`) | Periapsis Clearance (`km`) | Disjoint? |
| --- | ---: | ---: | ---: | ---: | ---: | :---: |
| Earth – Moon | `384,400` | `363,300` | `61,535.7` | `322,864.3` | `301,764.3` | YES |
| Jupiter – Io | `421,700` | `420,000` | `353,493.5` | `68,206.5` | `66,506.5` | YES |
| Jupiter – Europa | `671,034` | `664,862` | `351,190.4` | `319,843.6` | `313,671.6` | YES |
| Jupiter – Ganymede | `1,070,412` | `1,069,200` | `355,757.6` | `714,654.4` | `713,442.4` | YES |
| Jupiter – Callisto | `1,882,709` | `1,869,000` | `354,281.9` | `1,528,427.1` | `1,514,718.1` | YES |
| Saturn – Titan | `1,221,870` | `1,186,680` | `242,364.2` | `979,505.8` | `944,315.8` | YES |
| Sun – Mercury | `57,909,050` | `46,001,200` | `3,484,073.7` | `54,424,976.3` | `42,517,126.3` | YES |

*Note on minor moons:* Small irregular/inner moons whose own Anchor radius is negligible and whose orbit lies inside the parent planet's Anchor (e.g., Phobos at `9,376 km` with $r_{\text{anchor}} \approx 60.6\text{ km}$, and Deimos at `23,463 km` with $r_{\text{anchor}} \approx 31.4\text{ km}$, both within Mars's `23,767 km` Anchor) share their parent planet's Synchronization Anchor directly rather than creating a nested Anchor.

### 2.5 Mandatory `1×` Time-Scale Rule

Inside any Synchronization Anchor, the simulation time multiplier $w$ MUST satisfy:

$$w \equiv 1.0 \quad (\text{physics warp forbidden})$$

Any client request with $w \ne 1.0$ inside an Anchor MUST be rejected or clamped to `1.0` by the authoritative server.

---

## 3. Orthonormal Right-Handed RTN Frame

### 3.1 Axis Definitions

Given heliocentric body state $(\mathbf{p}_{\text{body}}, \mathbf{v}_{\text{body}})$ and star state $(\mathbf{p}_{\text{sun}}, \mathbf{v}_{\text{sun}})$:

$$\mathbf{r}_{\text{rel}} = \mathbf{p}_{\text{body}} - \mathbf{p}_{\text{sun}}, \qquad \mathbf{v}_{\text{rel}} = \mathbf{v}_{\text{body}} - \mathbf{v}_{\text{sun}}$$

$$\hat{R} = \frac{\mathbf{r}_{\text{rel}}}{\|\mathbf{r}_{\text{rel}}\|}, \qquad \hat{N} = \frac{\mathbf{r}_{\text{rel}} \times \mathbf{v}_{\text{rel}}}{\|\mathbf{r}_{\text{rel}} \times \mathbf{v}_{\text{rel}}\|}, \qquad \hat{T} = \hat{N} \times \hat{R}$$

The Anchor's three signed canonical directions are $\{-\hat{R}, +\hat{T}, +\hat{N}\}$:
- $-\hat{R}$: **anti-radial** unit vector pointing directly toward the Sun (fixes subsolar illumination direction).
- $+\hat{T}$: **prograde transverse** unit vector along instantaneous orbital motion.
- $+\hat{N}$: **orbit normal** (ecliptic north; aligned with planetary spin axis because axial obliquity is defined as `0°`).

### 3.2 Right-Handed Column Ordering ($\det = +1$)

Because $(-\hat{R}) \times (+\hat{T}) = -\hat{N}$, placing $[-\hat{R}, +\hat{T}, +\hat{N}]$ directly as matrix columns would invert chirality ($\det = -1$). To keep the exact three signed directions $\{-\hat{R}, +\hat{T}, +\hat{N}\}$ with strictly positive determinant:

- **Right-handed Y-up engines (canonical reference):**
  $$B_{\text{RTN}} = \begin{bmatrix} -\hat{R} & +\hat{N} & +\hat{T} \end{bmatrix}, \qquad (-\hat{R}) \times (+\hat{N}) = +\hat{T}, \qquad \det(B_{\text{RTN}}) = +1$$
- **Right-handed Z-up engines (even cyclic permutation):**
  $$B_{\text{RTN,Z}} = \begin{bmatrix} +\hat{T} & -\hat{R} & +\hat{N} \end{bmatrix}, \qquad (+\hat{T}) \times (-\hat{R}) = +\hat{N}, \qquad \det(B_{\text{RTN,Z}}) = +1$$
- **Orthonormality:** $B_{\text{RTN}}^T B_{\text{RTN}} = I_3$, hence $B_{\text{RTN}}^{-1} = B_{\text{RTN}}^T$.

### 3.3 Bidirectional Coordinate Transforms

- **World → Anchor RTN (instantaneous snapshot basis):**
  $$\mathbf{p}_{\text{rtn}} = B_{\text{RTN}}^T (\mathbf{p}_{\text{world}} - \mathbf{p}_{\text{body}}), \qquad \mathbf{v}_{\text{rtn}} = B_{\text{RTN}}^T (\mathbf{v}_{\text{world}} - \mathbf{v}_{\text{body}})$$
- **Anchor RTN → World:**
  $$\mathbf{p}_{\text{world}} = \mathbf{p}_{\text{body}} + B_{\text{RTN}}\,\mathbf{p}_{\text{rtn}}, \qquad \mathbf{v}_{\text{world}} = \mathbf{v}_{\text{body}} + B_{\text{RTN}}\,\mathbf{v}_{\text{rtn}}$$

*Frame transport note:* The RTN triad rotates in inertial space at the parent body's orbital angular rate $\boldsymbol{\Omega}_{\text{orb}} = (\mathbf{r}_{\text{rel}} \times \mathbf{v}_{\text{rel}}) / \|\mathbf{r}_{\text{rel}}\|^2$. For Earth, $\Omega_{\text{orb}} = 1.9910 \times 10^{-7}\text{ rad s}^{-1}$ (`0.9856°/day`), yielding a rigid-frame velocity offset $\Omega_{\text{orb}} r$ of only `1.35 m/s` at `400 km` LEO, `8.40 m/s` at GEO, and `9.95 m/s` at the `49,994 km` Anchor edge. Authoritative physics integrates pure central-body Newtonian/Keplerian motion at `1×` in the Anchor state space and transforms snapshots cleanly through $B_{\text{RTN}}$ without fictitious Coriolis drift.

---

## 4. Subsolar Axial Locking & January ↔ July Invariance Proof

### 4.1 Zero-Obliquity Subsolar Hour Angle

Every Anchor body enforces `0°` axial obliquity (spin axis aligned with $+\hat{N}$, i.e. $+Y$ in Y-up coordinates). In the XZ orbital plane, the right-handed angle around $+Y$ measured from $+X$ toward $-Z$ for a direction $\mathbf{d} = (d_x, 0, d_z)$ is:

$$\theta(\mathbf{d}) = \operatorname{atan2}(-d_z,\; d_x)$$

Let $\phi_{\text{srv}}(t_{\text{server}}) = \phi_0 + \omega_{\text{sid}}(t_{\text{server}} - t_0)$ be the prime meridian's inertial angle at server time $t_{\text{server}}$. The **server subsolar hour angle** is:

$$\psi_{\text{srv}}(t_{\text{server}}) = \operatorname{wrap}_{(-\pi,\pi]}\!\bigl(\phi_{\text{srv}}(t_{\text{server}}) - \theta_{-\hat{R}}(t_{\text{server}})\bigr)$$

When a client at personal epoch $t_{\text{player}}$ renders the planet (whose heliocentric position and starfield remain at $t_{\text{player}}$), its axial rotation angle is:

$$\text{rot\_render}(t_{\text{server}}, t_{\text{player}}) = \operatorname{wrap}_{(-\pi,\pi]}\!\bigl(\theta_{-\hat{R}}(t_{\text{player}}) + \psi_{\text{srv}}(t_{\text{server}})\bigr)$$

### 4.2 Exact Proof of January ↔ July Invariance

Let Player A occupy personal epoch $t_A$ (January, `D0`, Earth at $+\mathbf{X}$) and Player B occupy $t_B$ (July, `D180` or post-lunar-trip `D185`, Earth at $-\mathbf{X}$, separation $\approx 2\text{ AU}$).

1. **RTN ship position and velocity invariance (`pos_err == 0`, `vel_err == 0`):**  
   The server broadcasts authoritative state $(\mathbf{p}_{\text{rtn}}^\star, \mathbf{v}_{\text{rtn}}^\star)$. Each client $k \in \{A, B\}$ renders in its own frame using $\mathbf{p}_{\text{world},k} = \mathbf{p}_{\text{body}}(t_k) + B_{\text{RTN}}(t_k)\mathbf{p}_{\text{rtn}}^\star$. Re-projecting back into RTN yields:
   $$B_{\text{RTN}}(t_k)^T \bigl(\mathbf{p}_{\text{world},k} - \mathbf{p}_{\text{body}}(t_k)\bigr) = \bigl(B_{\text{RTN}}(t_k)^T B_{\text{RTN}}(t_k)\bigr)\mathbf{p}_{\text{rtn}}^\star = I_3\,\mathbf{p}_{\text{rtn}}^\star = \mathbf{p}_{\text{rtn}}^\star$$
   (and identically for $\mathbf{v}_{\text{rtn}}^\star$). In exact arithmetic, $\text{pos\_err} \equiv 0$ and $\text{vel\_err} \equiv 0$ (IEEE-754 double precision at `1 AU` yields `< 1e-5 m` and `< 1e-11 m/s`).

2. **Continent & terminator phase invariance (`continent_phase_err == 0°`):**  
   Let $\mathbf{u}_0 = (1, 0, 0)^T$ be the prime meridian direction in planet-local coordinates. For any player $k$ with $\theta_k = \theta_{-\hat{R}}(t_k)$, the anti-radial and transverse basis vectors in the orbital plane are $-\hat{R}_k = (\cos\theta_k, 0, -\sin\theta_k)$ and $+\hat{T}_k = (-\hat{R}_k) \times (+\hat{N}) = (\sin\theta_k, 0, \cos\theta_k)$. Rotating $\mathbf{u}_0$ by $\text{rot\_render}_k = \theta_k + \psi_{\text{srv}}$ produces $\mathbf{u}_k = (\cos(\theta_k + \psi_{\text{srv}}), 0, -\sin(\theta_k + \psi_{\text{srv}}))$. Projecting onto player $k$'s RTN triad:
   $$\mathbf{u}_k \cdot (-\hat{R}_k) = \cos(\theta_k + \psi_{\text{srv}})\cos\theta_k + \sin(\theta_k + \psi_{\text{srv}})\sin\theta_k = \cos\psi_{\text{srv}}$$
   $$\mathbf{u}_k \cdot (+\hat{N}_k) = 0$$
   $$\mathbf{u}_k \cdot (+\hat{T}_k) = \cos(\theta_k + \psi_{\text{srv}})\sin\theta_k - \sin(\theta_k + \psi_{\text{srv}})\cos\theta_k = -\sin\psi_{\text{srv}}$$
   The personal orbital angle $\theta_k$ **cancels identically**. Thus, for every surface point $(\text{lat}, \text{lon})$ on the globe, solar incidence $\mathbf{n}_{\text{world},k} \cdot (-\hat{R}_k)$ is strictly invariant with respect to $t_k$: both January (`D0`) and July (`D180`, `D185`) observers see the identical continent directly beneath every ship and the identical day/night terminator.

3. **Zero boundary jump (`boundary_jump == 0°`):**  
   Because Layer 1 never switches away from $t_{\text{player}}$ for heliocentric placement, starfield orientation, or $-\hat{R}(t_{\text{player}})$, crossing the Anchor sphere boundary while $t_{\text{player}}$ runs continuously at $1\times$ yields an exact angular jump of `0.0°` and positional jump of `0.0 m`.

---

## 5. CALM Drive State Machine & Tactical Mechanics

The CALM drive executes an authoritative four-state lifecycle:

$$\text{IDLE} \longrightarrow \text{SPOOLING} \longrightarrow \text{ACTIVE} \longrightarrow \text{COOLDOWN} \longrightarrow \text{IDLE}$$

| State | Radiators | `heat_rad` | Sensors | Propulsion | Key Rules |
| --- | --- | --- | --- | --- | --- |
| **`IDLE`** | Open | Nominal | Visible | Allowed | Standard `1×` combat/flight inside Anchor or personal warp outside |
| **`SPOOLING`** | **Folded** | **`0 W`** | **Visible** | **Forbidden** (on-rails) | Duration strictly `45–75 s`; vulnerable to weapons/disruption; abort re-opens radiators |
| **`ACTIVE`** | **Folded** | **`0 W`** | **Invisible** | **Forbidden** (on-rails) | **Thermos effect**: internal heat accumulates with zero loss; entry emits `TemporalWake` |
| **`COOLDOWN`** | Open | Nominal + flash dump | Visible | Allowed | Exit emits `TemporalWake` + **IR flash**; **`10.0 s` `orbit_track_lock`** hides orbital elements |

### 5.1 Thermos Thermal Balance

During `SPOOLING` and `ACTIVE`, folded radiators enforce strict thermal isolation:

$$P_{\text{rad}}(t) \equiv 0\text{ W}, \qquad \frac{dQ}{dt} = P_{\text{internal}}(t)$$

Upon transitioning `ACTIVE → COOLDOWN`, radiators deploy and the accumulated heat $Q_{\text{accum}}$ vents rapidly, producing the signature arrival **IR flash**.

### 5.2 Temporal Wakes (`TemporalWake`)

Both `SPOOLING → ACTIVE` (entry) and `ACTIVE → COOLDOWN` (exit) emit a decaying `TemporalWake` record anchored in $t_{\text{server}}$:

- Fields: `wake_id`, `kind` (`"entry"` | `"exit"`), `anchor_id`, `position_rtn_m`, `target_anchor_id` (entry vector hint), `created_t_server_s`, `ttl_s`, `initial_intensity`.
- Linear reference decay (implementations may substitute exponential decay):
  $$I(t) = I_0 \cdot \operatorname{clamp}\!\left(1 - \frac{t - t_{\text{created}}}{\text{ttl\_s}},\; 0,\; 1\right)$$

Wakes persist after an `ACTIVE` ship disappears, enabling pursuers to track departures and identify likely destination Anchors.

### 5.3 Post-Arrival IR Flash & `10 s` `orbit_track_lock` Rule

On exit from `ACTIVE` into `COOLDOWN`:
1. `visible_on_sensors = true`, `ir_flash_active = true`, `orbit_revealed = false`.
2. `track_lock_remaining_s = 10.0`.
3. For the interval $0 \le \Delta t < 10.0\text{ s}$, all local and multi-Anchor observers see the **IR flash position** (allowing immediate visual/bearing reaction and ambush awareness) but **MUST NOT** receive the target's solved Keplerian orbital elements or trajectory prediction line.
4. Once `track_lock_remaining_s` reaches `0.0` ($\Delta t \ge 10.0\text{ s}$), `ir_flash_active` clears and `orbit_revealed` becomes `true`, revealing the contact's orbit to tracking sensors.

---

## 6. Baryonic Decoherence Exclusion & Inhibitor Interdiction

### 6.1 Engagement Preconditions (`is_calm_allowed`)

A ship may initiate or sustain CALM spooling **if and only if all** conditions hold:
1. **Intact physical CALM module:** `calm_drive_intact == true` (damaged or absent module forbids CALM).
2. **On-rails (zero thrust):** `thrust_active == false`.
3. **Baryonic altitude floor:** $h_{\text{AGL}} \ge h_{\text{excl}}$:
   - Earth (dense atmosphere): **`~180 km` AGL** (`180,000 m`).
   - Airless moons (e.g., Moon, Io, Europa, Mercury): **`~35 km` AGL** (`35,000 m`).
   - Other atmospheric worlds: tuned above sensible atmospheric drag (e.g., Mars `~120 km`, Venus `~220 km`, Titan `~250 km`).
4. **Dense ring exclusion:** `in_dense_ring == false`.
5. **Outside inhibitor fields:** $\|\mathbf{p}_{\text{rtn}} - \mathbf{c}_i\| > R_{\text{inhib},i}$ for all active inhibitors $i$.

### 6.2 Inhibitor Bubbles & Keplerian Arc Interdiction

Tactical inhibitors deploy spherical interdiction volumes inside Anchors with typical radii $R_{\text{inhib}} \in [50, 200]\text{ km}$.

Given a sampled Keplerian transit arc $\{\mathbf{p}_0, \mathbf{p}_1, \dots, \mathbf{p}_m\}$ in Anchor RTN space, each segment $\mathbf{p}(t) = \mathbf{p}_k + t(\mathbf{p}_{k+1} - \mathbf{p}_k)$ ($t \in [0, 1]$) is tested against sphere $(\mathbf{c}, R)$ using the exact quadratic entry root:

$$\mathbf{d} = \mathbf{p}_{k+1} - \mathbf{p}_k, \quad \mathbf{m} = \mathbf{p}_k - \mathbf{c}, \quad a = \mathbf{d}\cdot\mathbf{d}, \quad b = \mathbf{m}\cdot\mathbf{d}, \quad c = \mathbf{m}\cdot\mathbf{m} - R^2$$

- If $c \le 0$: interdicted immediately at $t = 0$.
- Else if $b \le 0$ and $\Delta = b^2 - ac \ge 0$: earliest entry is $t = (-b - \sqrt{\Delta}) / a$; if $0 \le t \le 1$, the arc is **interdicted** at $\mathbf{p}_{\text{hit}} = \mathbf{p}_k + t\,\mathbf{d}$, forcing the ship out of `ACTIVE` into `1×` space (emitting exit wake, IR flash, and `10 s` `orbit_track_lock`).

---

## 7. GEO Station-Keeping & Anchor-to-Anchor Freighter Routes

### 7.1 Geostationary / Synchronous Station-Keeping on Rails

For any Anchor body with sidereal period $T_{\text{sid}}$ ($\omega_{\text{sid}} = 2\pi / T_{\text{sid}}$), the synchronous radius is:

$$r_{\text{sync}} = \left(\frac{GM}{\omega_{\text{sid}}^2}\right)^{1/3}$$

For Earth, $r_{\text{GEO}} = 42,164.17\text{ km} < r_{\text{anchor}} = 49,993.75\text{ km}$. A station assigned sub-satellite longitude $\lambda_0$ evaluates deterministically on rails under $t_{\text{server}}$:

$$\mathbf{p}_{\text{GEO}}(t_{\text{server}}) = r_{\text{sync}}\,R_y\!\bigl(\text{rot\_render}(t_{\text{server}}, t_{\text{player}})\bigr)\begin{pmatrix}\cos\lambda_0 \\ 0 \\ -\sin\lambda_0\end{pmatrix}$$

This keeps every GEO relay, shipyard, or defense platform fixed over the exact same continent longitude for all players regardless of their personal $t_{\text{player}}$.

### 7.2 Anchor-to-Anchor Freighter Routes

Persistent logistics freighters run deterministic schedules parameterized purely in $t_{\text{server}}$:
1. Depart origin Anchor at scheduled epoch $t_{\text{dep}}$ along a precomputed transfer leg (emitting an entry `TemporalWake`).
2. Transit invisibly while `ACTIVE` (subject to inhibitor arc interdiction along corridor segments).
3. Materialize at destination Anchor at $t_{\text{arr}}$ (emitting exit `TemporalWake`, IR flash, and `10 s` `orbit_track_lock`).
4. Dwell on-rails in a parking/GEO orbit inside the destination Anchor before the return leg.

---

## 8. Dual-Rate Network Protocol & Server Authority

To scale persistent orbital populations cleanly without sacrificing `1×` combat fidelity, replication operates at **two decoupled frequencies**:

| Channel | Cadence | Scope | Contents |
| --- | --- | --- | --- |
| **Intra-Anchor State** | **`20 Hz`** | Same Anchor only | Exact double-precision or Anchor-local RTN `(pos, vel, att)`, angular rates, weapon/thrust flags, thermal state (`heat_j`, `heat_rad_w`), CALM state, `track_lock_remaining_s` |
| **Multi-Anchor Surveillance** | **`1–2 Hz`** | Cross-Anchor (e.g., Earth observing Moon) | Coarse RTN position (`pos_rtn_m`), `anchor_id`, `ir_flash_active`, `orbit_revealed`, `track_lock_remaining_s`, active `TemporalWake` summaries (`ACTIVE` ships strictly omitted) |

**Server Authority Invariants:**
1. Clients submit intent (burn vector, CALM spool request, target Anchor) — never authoritative Anchor positions or `warp != 1.0` inside Anchors.
2. The server validates `is_calm_allowed(...)`, spool duration (`45–75 s`), inhibitor interdiction, and the `10.0 s` `orbit_track_lock` mask **before** serializing orbital elements to any peer.
3. Each client transforms received RTN snapshots into its own local world frame using `B_RTN(t_player)` and renders axial rotation via `rot_render(t_server, t_player)`.

---

## 9. Validation Requirements & Reference Invariants

Conformant implementations MUST pass all checks mirrored in [`reference/python/test_calm_rtn.py`](reference/python/test_calm_rtn.py):

1. Solar System Anchor radii match $\left(GM / 3.19 \times 10^{-9}\right)^{1/3}$ within rounding (`Sun 3,465,030 km`, `Earth 49,994 km`, `Moon 11,542 km`, `Mars 23,767 km`, `Jupiter 341,177 km`, `Saturn 228,245 km`).
2. Zero overlap at both mean SMA and periapsis for all major planet–moon pairs and Sun–Mercury.
3. Earth GEO (`42,164.17 km`) lies strictly inside Earth's Anchor (`49,993.75 km`).
4. $\det(B_{\text{RTN}}) = +1.0$ and $\|B_{\text{RTN}}^T B_{\text{RTN}} - I\|_\infty < 10^{-14}$ across all orbital phases and inclinations.
5. January (`D0`) ↔ July (`D180` and post-lunar-trip `D185`) invariance:
   - `pos_err == 0` (float floor `< 1e-5 m` at `1 AU`), `vel_err == 0` (float floor `< 1e-11 m/s`).
   - `continent_phase_err == 0°` (float floor `< 1e-12°`).
   - Surface illumination identical across arbitrary latitudes/longitudes.
   - `boundary_jump == 0.0°` when crossing Anchor boundary continuously.
6. Physics warp (`warp != 1.0`) rejected inside every Anchor.
7. Baryonic decoherence rejects `h_AGL < 180 km` (Earth), `h_AGL < 35 km` (airless moons), dense rings, active thrust, damaged CALM drive, and positions inside inhibitor bubbles.
8. Inhibitor arc interdiction detects exact entry intersection along Keplerian segments.
9. CALM state machine enforces `45–75 s` spool, folded radiators and `heat_rad == 0` thermos effect, total `ACTIVE` stealth, entry/exit `TemporalWake`, IR arrival flash, and exact `10.0 s` `orbit_track_lock` window before revealing orbit.
10. Multi-Anchor surveillance reports visible/flashing contacts in remote Anchors and omits `ACTIVE` ships.

---

## 10. Attribution & Prior-Art Notice

This specification is published as open prior art by **bolets47** (`2026-12-31`) under **CC BY 4.0** ([`LICENSE-DOCS`](LICENSE-DOCS)). Accompanying reference code is licensed under **Apache License 2.0** ([`LICENSE-CODE`](LICENSE-CODE)) with [`NOTICE`](NOTICE).

Required credit for redistributions, ports, or derivative works:

> Based on *"CALM + RTN Temporal Anchors"* by **bolets47** — <https://github.com/bolets47/calm-rtn-anchors> (Code: Apache-2.0 | Docs: CC BY 4.0)
