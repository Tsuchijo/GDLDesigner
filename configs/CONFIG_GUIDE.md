# GDL Simulation Config Guide

This document contains everything needed to write a new `.toml` config from scratch and
reproduce a GDL experiment from a reference paper.

---

## Quick-start template

```toml
[run]
title = "Author (Year) — brief description"

[gas]
mode   = "direct"      # or "combustion" — see below
# direct mode fields:
X_CO2  = 0.10
X_N2   = 0.89
X_H2O  = 0.01
T0_K   = 1500.0        # reservoir temperature [K]
p0_atm = 10.0          # reservoir pressure [atm]

[nozzle]
throat_width_m   = 0.010   # constant (major axis) width [m]
throat_height_m  = 0.001   # minor axis at throat [m]; only this dimension expands
area_ratio_exit  = 20.0    # A_exit / A_throat  (= h_exit / h_throat)
area_ratio_inlet = 3.0     # A_inlet / A_throat (converging section)
half_angle_deg   = 15.0    # half-angle of diverging walls [deg]

[duct]
length_m = 0.0             # set > 0 to add a constant-area section after the exit
n_points = 300             # grid points in the duct (only used if length_m > 0)

[solver]
n_points      = 500        # grid points per nozzle section
x_offset_frac = 0.01       # fraction of nozzle length to skip near M=1
Da_threshold  = 1e-12      # Damköhler threshold for subsonic non-equilibrium onset
```

---

## Section reference

### `[run]`

| Key     | Type   | Description |
|---------|--------|-------------|
| `title` | string | Human-readable label shown in terminal output and plot title. |

---

### `[gas]` — Reservoir conditions

The reservoir is the high-temperature, high-pressure gas upstream of the nozzle (plenum or
combustor exit). The solver treats the nozzle as **adiabatic** with **frozen composition**
(no reactions inside the nozzle), so all chemistry must be resolved before this point.

The modelled gas species are **CO₂, N₂, and H₂O only**. Any other combustion products
(CO, O₂, H₂, Ar, …) are lumped into the unmodelled remainder; the solver renormalizes
X_CO₂, X_N₂, X_H₂O so they sum to 1.

#### `mode = "direct"`

Use when the reservoir composition is known from the paper (e.g., an electrically-heated
plenum or pre-mixed tank).

| Key      | Required | Description |
|----------|----------|-------------|
| `mode`   | yes      | `"direct"` |
| `X_CO2`  | yes      | CO₂ mole fraction |
| `X_N2`   | yes      | N₂ mole fraction |
| `X_H2O`  | yes      | H₂O mole fraction |
| `T0_K`   | yes      | Reservoir temperature [K] |
| `p0_atm` | yes      | Reservoir pressure [atm] |

The three mole fractions do **not** have to sum exactly to 1; the solver renormalizes them
automatically and prints a warning if the sum deviates by more than 1%.

**How to extract these from a paper:**
- `T0_K` and `p0_atm`: usually stated directly as "stagnation conditions" or "plenum conditions".
- `X_CO2`, `X_N2`, `X_H2O`: look for the reservoir gas composition table or the fuel/oxidizer
  mixture recipe. For an electrically-heated CO₂-N₂ laser the H₂O fraction is typically a
  small additive (1–5%) used to accelerate Mode I relaxation.

#### `mode = "combustion"`

Use when the reservoir is the product gas of a hydrocarbon–air flame. Cantera runs an
adiabatic constant-pressure equilibrium (HP) calculation to find the flame temperature and
product composition, which are then used as reservoir conditions.

| Key           | Required | Default        | Description |
|---------------|----------|----------------|-------------|
| `mode`        | yes      | —              | `"combustion"` |
| `fuel`        | yes      | —              | Cantera fuel string: `"CH4"`, `"C3H8"`, `"C2H6"`, etc. |
| `phi`         | yes      | —              | Equivalence ratio φ (φ < 1 = lean, φ > 1 = rich). Lean mixtures maximise N₂ fraction and are typical for GDLs. |
| `p0_atm`      | yes      | —              | Combustion pressure [atm]. Also the reservoir pressure entering the nozzle. |
| `T_preheat_K` | no       | `300.0`        | Temperature of the unburnt fuel–air mixture [K]. |
| `mechanism`   | no       | `"gri30.yaml"` | Cantera reaction mechanism. GRI-Mech 3.0 covers C1–C3 fuels. |

Air is modelled as O₂ + 3.76 N₂ (standard dry-air ratio). The adiabatic flame temperature
and product composition are computed and printed before the nozzle solve begins.

**How to extract these from a paper:**
- `fuel`: stated as the fuel species (methane, propane, ethane, …).
- `phi`: equivalence ratio, often written as φ or λ (where λ = 1/φ). Papers may also give
  the air-excess ratio α = 1/φ − 1.
- `p0_atm`: reservoir or combustion chamber pressure.
- `T_preheat_K`: preheating temperature; often ambient (300 K) unless the paper specifies
  a preheat stage.

---

### `[nozzle]` — Geometry

The simulator uses a **planar slit (2-D) wedge nozzle**. The cross-section is a rectangle
whose **width** (major axis) is constant along the entire nozzle, while the **height**
(minor axis) expands linearly beyond a short quadratic blend zone near the throat.

```
       ┌────────────────── throat_width (constant) ──────────────────┐
       │                                                              │

       ╔══════════════════╦══════════════╦═══════════════════════════╗  ─┐
       ║                  ║              ║                           ║   │ h_exit
       ║   converging     ╠══════════════╣    diverging              ║   │
       ║   (AR_inlet→1)   ║   throat     ║   (1→AR_exit)             ║   │
       ║                  ╠══════════════╣                           ║   │ throat_height
       ║                  ║              ║                           ║   │
       ╚══════════════════╩══════════════╩═══════════════════════════╝  ─┘

       ←── L_c ──────────→← x=0 ←────── L_d ──────────────────────→
```

Area at any cross-section: `A(x) = throat_width × h(x)`

Near the throat (`|x| ≤ x_c = throat_height/2`): quadratic blend, `dA/dx = 0` at x = 0.
In the linear sections: `dA/dx = 2 × throat_width × tan(half_angle_deg)`.

| Key                | Required | Description |
|--------------------|----------|-------------|
| `throat_width_m`   | yes      | Constant dimension of the slit [m]. In a real device this is the span of the optical cavity. |
| `throat_height_m`  | yes      | Minor-axis dimension at the throat [m]. This is the critical dimension — it sets the throat area and controls the expansion rate. |
| `area_ratio_exit`  | yes      | Exit-to-throat area ratio A_exit / A* = h_exit / h_throat. Determines the exit Mach number. |
| `area_ratio_inlet` | no       | Inlet-to-throat area ratio. Defaults to mirroring the diverging side. Typical value 3–5 for GDLs. |
| `half_angle_deg`   | yes      | Half-angle of the diverging (and converging) walls [degrees]. Typical: 10–20°. Smaller angle = longer, gentler expansion; larger angle = shorter nozzle. |

**How to extract these from a paper:**

| Paper quantity | Config key |
|----------------|------------|
| Throat dimensions (e.g., "1 mm × 10 mm slit") | `throat_height_m` × `throat_width_m` |
| Nozzle expansion ratio or exit area / throat area | `area_ratio_exit` |
| Nozzle half-angle or full opening angle (divide by 2) | `half_angle_deg` |
| Exit height h_exit | compute: `area_ratio_exit = h_exit / throat_height` |

**Computing area ratio from exit Mach number:** If the paper states a target exit Mach
number M_e instead of an area ratio, use the isentropic relation (γ_f ≈ 1.27 for
CO₂-N₂-H₂O at GDL conditions):

```
A/A* = (1/M) * [ (2/(γ+1)) * (1 + (γ-1)/2 * M²) ]^((γ+1)/(2(γ-1)))
```

Or use the `mach_from_area_ratio` function in `solver.py` inverted numerically.

---

### `[duct]` — Optional downstream constant-area section

Appends a straight duct of fixed cross-section at the nozzle exit. Use this to observe
continued vibrational relaxation (or freezing) of the flow beyond the nozzle. In a real
device this corresponds to the optical cavity region.

| Key        | Required | Default | Description |
|------------|----------|---------|-------------|
| `length_m` | no       | `0.0`   | Duct length [m]. Set to 0 (or omit the section) for no duct. |
| `n_points` | no       | `300`   | Number of grid points in the duct. |

A vertical dashed orange line marks the nozzle–duct junction in all plots.

---

### `[solver]` — Numerical parameters

These rarely need changing. Defaults work well for most conditions.

| Key              | Default  | Description |
|------------------|----------|-------------|
| `n_points`       | `500`    | Grid points in the supersonic section and the initial subsonic isentropic scan. More points give smoother output curves but are slower. |
| `x_offset_frac`  | `0.01`   | Fraction of the shorter nozzle half-length used as the offset from the throat to avoid the M = 1 singularity in `du/dx`. Value 0.01 means the integration starts at `x = 0.01 × min(L_c, L_d)`. Smaller = closer to throat; increase only if the solver reports failures near the throat. |
| `Da_threshold`   | `1e-12`  | Damköhler number threshold. In the subsonic section, the solver switches from the cheap isentropic solution to the full non-equilibrium ODE only where Da > threshold. The default `1e-12` activates the ODE everywhere it matters; increase to `1e-3` to restrict the ODE to only the region very close to the throat. |

---

## Worked example: recreating Anderson (1976)

**Source:** J. D. Anderson Jr., *Gasdynamic Lasers: An Introduction*, Academic Press, 1976.
https://www.sciencedirect.com/book/monograph/9780120569502/gasdynamic-lasers-an-introduction

Anderson's canonical CO₂ GDL uses an electrically-heated plenum filled with a CO₂-N₂-H₂O
mixture that expands through a planar slit nozzle.

**From the paper:**
- Reservoir: T₀ = 1500 K, p₀ = 10 atm
- Composition: 10% CO₂, 89% N₂, 1% H₂O (by mole)
- Slit nozzle: 1 mm × 10 mm throat, area ratio 23.69, half-angle 15°
- No downstream duct

```toml
[run]
title = "Anderson (1976) — CO₂-N₂ Gasdynamic Laser"

[gas]
mode   = "direct"
X_CO2  = 0.10
X_N2   = 0.89
X_H2O  = 0.01
T0_K   = 1500.0
p0_atm = 10.0

[nozzle]
throat_width_m   = 0.010
throat_height_m  = 0.001
area_ratio_exit  = 23.69
area_ratio_inlet = 3.0
half_angle_deg   = 15.0

[duct]
length_m = 0.0

[solver]
n_points      = 500
x_offset_frac = 0.01
Da_threshold  = 1e-12
```

---

## Worked example: recreating Itaya et al. (1997)

**Source:** Itaya et al., "Gasdynamic laser pumped by hydrocarbon combustion gases",
*Proc. SPIE 3092* (1997). https://doi.org/10.1117/12.270106

Itaya's experiment uses a lean CH₄-air flame as the GDL reservoir, with a downstream
observation section to study post-nozzle vibrational relaxation.

**From the paper:**
- Fuel: CH₄, lean (φ = 0.9), p₀ = 11 atm
- Slit nozzle: 1 mm × 10 mm throat expanding to 25 mm × 10 mm exit (AR = 25)
- Downstream duct: 100 mm observation section

```toml
[run]
title = "Itaya (1997) — CH₄-Air Combustion GDL"

[gas]
mode        = "combustion"
fuel        = "CH4"
phi         = 0.9
p0_atm      = 11.0
T_preheat_K = 300.0
mechanism   = "gri30.yaml"

[nozzle]
throat_width_m   = 0.010
throat_height_m  = 0.001
area_ratio_exit  = 25.0
area_ratio_inlet = 3.0
half_angle_deg   = 15.0

[duct]
length_m = 0.10
n_points = 300

[solver]
n_points      = 500
x_offset_frac = 0.01
Da_threshold  = 1e-12
```

---

## Checklist for a new config

When working from a new reference paper, collect the following values before writing
the config:

- [ ] **Reservoir temperature T₀** — plenum or adiabatic flame temperature [K]
- [ ] **Reservoir pressure p₀** — stagnation pressure [atm]
- [ ] **Gas composition** — CO₂, N₂, H₂O mole fractions (direct) _or_ fuel + φ (combustion)
- [ ] **Throat dimensions** — height × width [m]; sets mass flow rate
- [ ] **Area ratio** — A_exit / A_throat, or compute from stated exit Mach number
- [ ] **Nozzle half-angle** — [degrees]; may be stated as full divergence angle (divide by 2)
- [ ] **Inlet area ratio** — if stated; otherwise 3.0 is a safe default
- [ ] **Downstream duct length** — 0 if the paper only describes the nozzle expansion
