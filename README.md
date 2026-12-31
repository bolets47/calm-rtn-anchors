# CALM + RTN Temporal Anchors

**A decoupled 3-layer architecture for reconciling personal Keplerian time warp with persistent `1×` multiplayer orbital space.**

> Author: **bolets47** | Version: `1.0.0` | Date: `2026-12-31`  
> Code License: [Apache-2.0](LICENSE-CODE) + [`NOTICE`](NOTICE) | Documentation License: [CC BY 4.0](LICENSE-DOCS)  
> Formal Specification: [`SPEC.md`](SPEC.md) | Reference Libraries: [`reference/python/`](reference/python/) · [`reference/gdscript/`](reference/gdscript/)

---

## 1. The Problem: Why 1:1 Keplerian Time Warp Breaks Persistent Multiplayer

Realistic orbital simulations rely on **time warp** (compressing hours, days, or months of coasting into seconds). In a single-player game, advancing a shared global clock works effortlessly. In a persistent multiplayer game, **1:1 Keplerian time warp fundamentally breaks**:

- **If the clock is global (`t_server`):** one player warping 180 days to reach Mars either forces every other player out of combat or blocks time warp entirely, making interplanetary travel unplayable.
- **If each player owns a personal clock (`t_player`):** two players orbiting Earth after different journeys occupy completely different calendar epochs (for example, January `D0` vs. July `D180`). In heliocentric coordinates, their planets sit on **opposite sides of the Sun (~300 million km apart)**, their day/night terminators disagree, their ground tracks diverge, and crossing into a shared lobby snaps the Sun, starfield, and planetary continents violently across the sky.
- **If physics warp (`> 1×`) is permitted during close encounters:** collisions, missiles, heat rejection, and docking desynchronize between peers.

**CALM + RTN Temporal Anchors** solves this dilemma cleanly without disabling time warp, without requiring every player on Earth to share one calendar date, and without introducing visual pops when crossing orbital boundaries.

---

## 2. Executive Summary: The 3-Layer Decoupled Architecture

Validated in real client-server multiplayer testing, the architecture separates orbital simulation into **three orthogonal layers**:

### Layer 1 — SOI (Patched Conics & Personal Calendar `t_player`)
- Every spacecraft orbits under the dominant gravitational body's patched-conic sphere of influence (SOI).
- Each player retains a **personal orbital calendar (`t_player`)**.
- Heliocentric planet positions and the background celestial sphere (starfield) **always render in `t_player`**. Because planetary ephemeris and sky orientation never switch clocks, **crossing any orbital or Anchor boundary produces zero visual jump (`0.0 m`, `0.0°`).**

### Layer 2 — Synchronization Anchor ($\Gamma = GM / r^3 > \Gamma_{\text{crit}}$)
- Whenever a ship enters a region where the central body's gravitational tidal gradient exceeds $\Gamma_{\text{crit}} = 3.19 \times 10^{-9}\text{ s}^{-2}$, it enters that body's **Synchronization Anchor**:
  - Earth: `49,994 km` (encloses LEO, MEO, and **GEO at `42,164 km`**)
  - Moon: `11,542 km` (zero overlap with Earth: `301,764 km` clearance even at perigee)
  - Mars: `23,767 km`
  - Jupiter: `341,177 km` (zero overlap with Io: `66,507 km` clearance even at periapsis)
  - Saturn: `228,245 km` (zero overlap with Titan: `944,316 km` clearance even at periapsis)
  - Sun: `3,465,030 km` (well inside Mercury's perihelion)
- **Strict `1×` real-time execution (`t_server`):** physics warp and any time scale $\ne 1.0\times$ are **forbidden** inside Synchronization Anchors.
- **Zero planetary obliquity (`0°` axial tilt)** and an **orthonormal right-handed RTN frame** using the three signed axes $\{-\hat{R}, +\hat{T}, +\hat{N}\}$ (`-R` anti-radial toward the Sun, `+T` prograde transverse, `+N` orbit normal / ecliptic north). Ordered as Y-up basis columns $B_{\text{RTN}} = [-\hat{R}, +\hat{N}, +\hat{T}]$, it satisfies $(-\hat{R}) \times (+\hat{N}) = +\hat{T}$ and $\det(B_{\text{RTN}}) = +1.0$. (See [`SPEC.md`](SPEC.md#3-orthonormal-right-handed-rtn-frame) for the Z-up cyclic permutation $[+\hat{T}, -\hat{R}, +\hat{N}]$.)
- **Subsolar-anchored planetary axial rotation:** the rendered planet's axial spin tracks the **server's subsolar hour angle** $\psi_{\text{srv}}$ referenced to the player's instantaneous sunward vector $-\hat{R}(t_{\text{player}})$:

$$\text{rot\_render}(t_{\text{server}}, t_{\text{player}}) = \operatorname{wrap}_{(-\pi,\pi]}\!\bigl(\theta_{-\hat{R}}(t_{\text{player}}) + \psi_{\text{srv}}(t_{\text{server}})\bigr)$$

- **Exact January ↔ July invariance:** two players separated by **180+ days** see Earth on opposite sides of the Sun on the heliocentric map, yet inside Earth's Anchor they share the **exact same RTN ship positions and velocities, the exact same continents beneath them, the exact same day/night terminator, and `1×` local physics** (`pos_err == 0`, `vel_err == 0`, `continent_phase_err == 0°`, `boundary_jump == 0°`).

### Layer 3 — Physical Exclusion (Baryonic Decoherence) & Tactical PvP Mechanics
Deep space transit between Anchors uses the **CALM** drive (*Controlled Artificial Local-metric / on-rails transit* abstraction), governed by hard physical and tactical constraints that turn orbital geometry into gameplay:

- **Baryonic Decoherence Exclusion:** CALM cannot spool or sustain inside dense atmospheres or dense ring systems (`~180 km` AGL for Earth, `~35 km` AGL for airless moons such as the Moon).
- **Mandatory Physical CALM Module (On-Rails, Zero Thrust):** ships must carry an intact physical CALM drive and remain unpowered (zero engine thrust, on-rails trajectory) during spool-up and transit.
- **Vulnerable Spool-Up (`45–75 s`) with Folded Radiators:** initiating CALM folds radiators immediately (`heat_rad == 0`), leaving the ship thermally constrained and exposed on sensors throughout spool-up.
- **Thermos Effect in Transit (`heat_rad == 0`):** while `ACTIVE`, zero heat can be radiated away; internal heat accumulates linearly until emergence.
- **Total Stealth in `ACTIVE`:** an actively transiting ship is invisible to conventional sensors and omitted from intra- and multi-Anchor contact feeds.
- **Pursuable Temporal Wakes (`TemporalWake`):** both entry and exit leave decaying spatiotemporal distortions that hunters can scan and follow across Anchors.
- **Tactical Inhibitors (`50–200 km` radius):** inhibitor bubbles block CALM spooling inside their volume and **interdict Keplerian transit arcs** that intersect the bubble, forcing ships out into `1×` space.
- **IR Flash & `10 s` Orbital Determination Window:** materializing from `ACTIVE` triggers a thermal IR flash (dumping accumulated thermos heat) and opens a **`10 s` `orbit_track_lock` window**. Remote observers immediately detect the flash location, but the target's full orbital elements remain hidden until `10.0 s` elapse.
- **Multi-Anchor Surveillance (`20 Hz` / `1–2 Hz`):** ships inside one Anchor (e.g., Earth) receive a low-rate (`1–2 Hz`) surveillance digest of synchronized contacts, wakes, and IR flashes occurring in other Anchors (e.g., the Moon), alongside `20 Hz` full-precision replication within their own Anchor.

---

## 3. Architecture & State Diagrams

### 3-Layer Decoupled Stack

```text
+==============================================================================+
|  LAYER 3: PHYSICAL EXCLUSION (Baryonic Decoherence) & TACTICAL PvP           |
|  - Exclusion zones: ~180 km AGL (Earth), ~35 km AGL (airless moons), rings   |
|  - Physical CALM drive (on-rails, zero thrust), 45-75 s spool, folded rads   |
|  - Thermos transit (heat_rad == 0), total ACTIVE stealth, TemporalWake       |
|  - 50-200 km inhibitors (arc interdiction), IR flash + 10 s track lock       |
+------------------------------------------------------------------------------+
|  LAYER 2: SYNCHRONIZATION ANCHOR  (Gamma = GM / r^3 > 3.19e-9 s^-2)          |
|  - Strictly 1x server clock (t_server); physics warp FORBIDDEN               |
|  - Right-handed RTN frame: (-R -> Sun, +N -> north, +T -> prograde), det=+1  |
|  - Axial spin anchored to server subsolar hour angle:                        |
|        rot_render = theta_{-R}(t_player) + psi_srv(t_server)                 |
|  - Dual-rate net sync: 20 Hz intra-Anchor | 1-2 Hz multi-Anchor surveillance |
+------------------------------------------------------------------------------+
|  LAYER 1: SOI (Patched Conics) & PERSONAL ORBITAL CALENDAR (t_player)        |
|  - Dominant-body gravity; personal time warp allowed outside Anchors         |
|  - Heliocentric ephemeris + starfield always evaluated in t_player           |
|  - Zero boundary jump (0.0 m, 0.0 deg) across SOI & Anchor crossings         |
+==============================================================================+

  Epoch Invariance:
    Player A (Jan, D0)    : Earth at +X, Sun toward -X  \  Shared RTN, continents,
    Player B (Jul, D180+) : Earth at -X, Sun toward +X  /  terminator & 1x physics
```

### CALM Drive State Machine

```text
               begin_spool() passes
               (intact, thrust=0, AGL>=min,
                no dense ring, no inhibitor)
  +--------+ ----------------------------------> +------------+
  |  IDLE  |                                     |  SPOOLING  |
  |        | <---------------------------------- |  45 - 75 s |
  | rads   |        abort_spool() or hit         | rads FOLD  |
  | OPEN   |                                     | heat_rad=0 |
  +--------+                                     |  VISIBLE   |
      ^                                          +------------+
      |                                                |
      | cooldown_elapsed                               | spool complete
      |                                                | emit entry TemporalWake
      |                                                v
  +------------+    exit_active() / interdicted  +------------+
  |  COOLDOWN  | <------------------------------ |   ACTIVE   |
  | rads OPEN  |   emit exit TemporalWake        | on-rails   |
  | IR FLASH   |                                 | rads FOLD  |
  | 10 s lock: |                                 | heat_rad=0 |
  | orbit HIDDEN until t >= 10.0 s               |  STEALTH   |
  +------------+                                 +------------+
```

---

## 4. Repository Layout

```text
calm-rtn-anchors/
├── README.md                          # Overview, diagrams, attribution (CC BY 4.0)
├── SPEC.md                            # Formal specification & equations (CC BY 4.0)
├── CITATION.cff                       # Machine-readable citation (CFF 1.2.0)
├── NOTICE                             # Official Apache 2.0 attribution notice
├── LICENSE-CODE                       # Full Apache License 2.0 text
├── LICENSE-DOCS                       # Full CC BY 4.0 legal text
├── .github/FUNDING.yml                # Sponsor links template
└── reference/
    ├── python/
    │   ├── calm_rtn.py                # Zero-dependency Python reference library (Apache-2.0)
    │   └── test_calm_rtn.py           # Standard-library unittest suite (100% PASS)
    └── gdscript/
        └── calm_rtn.gd                # Self-contained GDScript 4 mirror (Apache-2.0)
```

---

## 5. Quick Start (Zero Dependencies)

Run the Python reference test suite using standard Python 3.10+:

```bash
python -m unittest discover -s reference/python -p "test_*.py" -v
```

Minimal usage example:

```python
import calm_rtn as cr

earth = cr.SOLAR_BODIES["Earth"]
r_anchor_km = cr.compute_anchor_radius_m(earth.gm) / 1000.0  # 49,993.75 km

# Build RTN basis B = [-R, +N, +T] (det == +1.0)
p_d0, v_d0 = cr.circular_orbit_state(earth.semi_major_axis_m, cr.SOLAR_BODIES["Sun"].gm, 0.0)
p_d180, v_d180 = cr.circular_orbit_state(earth.semi_major_axis_m, cr.SOLAR_BODIES["Sun"].gm, 180.0 * 86_400.0)
b_d0 = cr.compute_rtn_basis(p_d0, v_d0)
b_d180 = cr.compute_rtn_basis(p_d180, v_d180)

# Subsolar-locked rotation: identical continents & terminator on opposite sides of the Sun
rot_d0, psi_srv = cr.compute_anchor_axial_rotation(0.0, 0.0, earth.sidereal_period_s, b_d0.minus_r, b_d0.minus_r)
rot_d180, _ = cr.compute_anchor_axial_rotation(0.0, 180.0 * 86_400.0, earth.sidereal_period_s, b_d0.minus_r, b_d180.minus_r)
```

---

## 6. Licensing, Attribution & Citation

This repository uses **dual licensing with mandatory attribution**:

- **Reference source code** (`reference/` and code examples): licensed under the **[Apache License, Version 2.0](LICENSE-CODE)** together with the mandatory [`NOTICE`](NOTICE) file.
- **Documentation and technical specification** (`README.md`, `SPEC.md`, ASCII diagrams, and prose): licensed under **[Creative Commons Attribution 4.0 International (CC BY 4.0)](LICENSE-DOCS)**.

If you redistribute, fork, port, integrate into a game/simulation engine, or build derivative works upon this architecture or specification, you **must** preserve the attribution in [`NOTICE`](NOTICE):

```text
Based on "CALM + RTN Temporal Anchors" by bolets47
https://github.com/bolets47/calm-rtn-anchors
Code: Apache-2.0 | Docs: CC BY 4.0
```

For academic, technical, or prior-art references, use the GitHub *"Cite this repository"* button backed by [`CITATION.cff`](CITATION.cff) (CFF 1.2.0).

> **Note:** This repository is a clean-room, engine-agnostic architectural specification and reference math library. It contains no proprietary game assets, shaders, binaries, or GIS datasets.
