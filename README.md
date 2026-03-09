# Quasi-1D Steady-State Compressible Nozzle Flow with Vibrational Non-Equilibrium

This project solves a system of ODEs (derived from the steady-state quasi-1D Euler equations) describing compressible flow of a CO₂–N₂–H₂O gas mixture through a converging–diverging nozzle, including two-temperature vibrational non-equilibrium.

---

## Physical Model

### Gas Mixture

The working fluid is a mixture of CO₂, N₂, and H₂O with fixed mole fractions $X_{\text{CO}_2}$, $X_{\text{N}_2}$, $X_{\text{H}_2\text{O}}$ determined by combustion stoichiometry (e.g., from Cantera). Since there are no chemical reactions in the nozzle, species mole fractions are **frozen** (constant along $x$).

### Two-Temperature Model

The gas has three energy pools:

- **Translational-rotational energy**: characterized by temperature $T$ (the "translational" temperature). Translational and rotational modes are assumed to equilibrate instantly.
- **Vibrational Mode I** ($e_{v,I}$): CO₂ bending mode $\nu_2$ (667 cm⁻¹) and symmetric stretch $\nu_1$ (1388 cm⁻¹). These equilibrate rapidly among themselves via Fermi resonance.
- **Vibrational Mode II** ($e_{v,II}$): N₂ fundamental (2330 cm⁻¹) and CO₂ asymmetric stretch $\nu_3$ (2349 cm⁻¹). These are in near-resonance and equilibrate quickly with each other through V–V exchange, but relax slowly to the translational bath.

Each vibrational mode has its own **vibrational temperature** ($T_{v,I}$, $T_{v,II}$) that can differ from $T$.

---

## Governing Equations (Conservation Form)

For steady, quasi-1D, inviscid flow with no chemical reactions:

**Conservation of Mass:**
$$\frac{d}{dx}(\rho u A) = 0$$

**Conservation of Momentum:**
$$\frac{d}{dx}(\rho u^2 A) + A\frac{dp}{dx} = 0$$

> **Note:** The correct quasi-1D momentum equation is $d(\rho u^2 A)/dx + A\,dp/dx = 0$, **not** $d(\rho u^2 A + pA)/dx = 0$. The latter form omits the $p\,dA/dx$ pressure–area work term. In truly 1D flow ($A = \text{const}$) they are equivalent, but for a varying-area nozzle the distinction matters. An alternative correct form is:
> $$\rho u \frac{du}{dx} + \frac{dp}{dx} = 0$$

**Conservation of Total Energy:**
$$\frac{d}{dx}\!\left[\rho u A \left(h + \frac{u^2}{2}\right)\right] = 0$$

where $h = e + p/\rho$ is the specific enthalpy. For an adiabatic nozzle with no work or heat addition, the total enthalpy $h_0 = h + u^2/2$ is constant along the nozzle. This is equivalent to:

$$h + \frac{u^2}{2} = h_0 = \text{const}$$

**Vibrational Energy Relaxation (Landau–Teller):**

$$\rho u A \frac{de_{v,I}}{dx} = \rho A \frac{e_{v,I}^{*}(T) - e_{v,I}}{\tau_I}$$

$$\rho u A \frac{de_{v,II}}{dx} = \rho A \frac{e_{v,II}^{*}(T) - e_{v,II}}{\tau_{II}}$$

> **Critical sign convention:** The Landau–Teller source term is $(e_{v}^{*} - e_v)/\tau$, i.e., **equilibrium minus current**. This drives the vibrational energy *toward* equilibrium. If the flow expands and cools (so $e_v^*(T)$ drops below the frozen $e_v$), the source is negative and vibrational energy decreases — as expected physically.

---

## Equations of State

**Ideal gas mixture:**
$$p = \rho R_{\text{mix}} T$$

where $R_{\text{mix}} = \bar{R}/\bar{M}$ with $\bar{M} = \sum_i X_i M_i$ the mean molar mass.

**Specific internal energy decomposition:**
$$e = e_{\text{tr-rot}}(T) + e_{v,I} + e_{v,II}$$

$$e_{\text{tr-rot}} = c_{v,\text{tr-rot}} \, T$$

where $c_{v,\text{tr-rot}}$ is the frozen (translational + rotational) specific heat at constant volume for the mixture. For a mixture of linear molecules (CO₂, N₂) and nonlinear molecules (H₂O):

$$c_{v,\text{tr-rot}} = \sum_i Y_i \, c_{v,\text{tr-rot},i}$$

with $c_{v,\text{tr-rot},i} = (f_i/2) R_i$ where $f_i$ is the number of active translational + rotational degrees of freedom (5 for linear molecules CO₂ and N₂; 6 for nonlinear H₂O), $R_i$ is the species-specific gas constant, and $Y_i$ is the mass fraction.

**Specific enthalpy:**
$$h = e + \frac{p}{\rho} = c_{p,\text{tr-rot}} T + e_{v,I} + e_{v,II}$$

where $c_{p,\text{tr-rot}} = c_{v,\text{tr-rot}} + R_{\text{mix}}$.

---

## Vibrational Energy Models

The equilibrium vibrational energy for each mode uses quantum harmonic oscillator partition functions:

**Mode I** (CO₂ $\nu_1$ and $\nu_2$):
$$e_{v,I}^{*}(T) = Y_{\text{CO}_2} \left[ R_{\text{CO}_2} \frac{\theta_{\nu_1}}{\exp(\theta_{\nu_1}/T) - 1} + R_{\text{CO}_2} \frac{\theta_{\nu_2}}{\exp(\theta_{\nu_2}/T) - 1} \right]$$

**Mode II** (N₂ fundamental + CO₂ $\nu_3$):
$$e_{v,II}^{*}(T) = Y_{\text{N}_2} R_{\text{N}_2} \frac{\theta_{\text{N}_2}}{\exp(\theta_{\text{N}_2}/T) - 1} + Y_{\text{CO}_2} R_{\text{CO}_2} \frac{\theta_{\nu_3}}{\exp(\theta_{\nu_3}/T) - 1}$$

where $\theta = h c \tilde{\nu} / k_B$ is the **characteristic vibrational temperature** (in Kelvin):

| Mode | Wavenumber $\tilde{\nu}$ (cm⁻¹) | $\theta$ (K) |
|------|----------------------------------|--------------|
| CO₂ $\nu_1$ (symmetric stretch) | 1388 | 1997 |
| CO₂ $\nu_2$ (bend) | 667 | 960 |
| CO₂ $\nu_3$ (asymmetric stretch) | 2349 | 3380 |
| N₂ fundamental | 2330 | 3353 |

> **Dimensional analysis note:** $R_i \cdot \theta / [\exp(\theta/T) - 1]$ has units of (J/kg·K)·(K) = J/kg ✓. The original code divided by $k_B$ at the end, which introduces a dimensional error. The correct formulation uses characteristic temperatures $\theta$ directly with species-specific gas constants $R_i$.

---

## Vibrational Relaxation Times

Relaxation times use the Millikan–White correlation and mixing rules. All individual $\tau \cdot p$ values are in atm·μs.

### Individual Collision Pair Times

**Mode I (CO₂ $\nu_1$, $\nu_2$) — relaxation time $\tau_c$:**

$$(\tau_c p)_{\text{CO}_2\text{-CO}_2} = 10^{17.8\,T^{-1/3} - 1.808} \quad [\text{atm·μs}]$$

$$(\tau_c p)_{\text{CO}_2\text{-N}_2} = 2.0 \times (\tau_c p)_{\text{CO}_2\text{-CO}_2}$$

$$(\tau_c p)_{\text{CO}_2\text{-H}_2\text{O}} = 10^{-20.4\,T^{-1/3} + 0.643} \quad (T > 600\text{ K; clamp at } T = 600\text{ K below})$$

**Intermediate time $\tau_a$ (CO₂ lower modes):**

$$(\tau_a p)_{\text{CO}_2\text{-N}_2} = 1.3 \times 10^5 \cdot T^{-4.9/3}$$

$$(\tau_a p)_{\text{CO}_2\text{-CO}_2} = 0.27 \times (\tau_a p)_{\text{CO}_2\text{-N}_2}$$

$$(\tau_a p)_{\text{CO}_2\text{-H}_2\text{O}} = 5.5 \times 10^{-2} \quad [\text{atm·μs}]$$

**Intermediate time $\tau_b$ (N₂ relaxation):**

$$\log_{10}[(\tau_b p)_{\text{N}_2\text{-N}_2}] = 93\,T^{-1/3} - 4.61$$

$$(\tau_b p)_{\text{N}_2\text{-CO}_2} = (\tau_b p)_{\text{N}_2\text{-N}_2}$$

$$\log_{10}[(\tau_b p)_{\text{N}_2\text{-H}_2\text{O}}] = 27.65\,T^{-1/3} - 3.2415$$

### Mixing Rules (Parallel Resistance)

$$\frac{1}{\tau_c} = p \left[\frac{X_{\text{CO}_2}}{(\tau_c p)_{\text{CO}_2\text{-CO}_2}} + \frac{X_{\text{N}_2}}{(\tau_c p)_{\text{CO}_2\text{-N}_2}} + \frac{X_{\text{H}_2\text{O}}}{(\tau_c p)_{\text{CO}_2\text{-H}_2\text{O}}}\right]$$

$$\frac{1}{\tau_a} = p \left[\frac{X_{\text{CO}_2}}{(\tau_a p)_{\text{CO}_2\text{-CO}_2}} + \frac{X_{\text{N}_2}}{(\tau_a p)_{\text{CO}_2\text{-N}_2}} + \frac{X_{\text{H}_2\text{O}}}{(\tau_a p)_{\text{CO}_2\text{-H}_2\text{O}}}\right]$$

$$\frac{1}{\tau_b} = p \left[\frac{X_{\text{CO}_2}}{(\tau_b p)_{\text{N}_2\text{-CO}_2}} + \frac{X_{\text{N}_2}}{(\tau_b p)_{\text{N}_2\text{-N}_2}} + \frac{X_{\text{H}_2\text{O}}}{(\tau_b p)_{\text{N}_2\text{-H}_2\text{O}}}\right]$$

### Final Relaxation Times

$$\tau_I = \tau_c$$

$$\frac{1}{\tau_{II}} = \frac{1}{X_{\text{CO}_2} + X_{\text{N}_2}} \left[\frac{X_{\text{CO}_2}}{\tau_a} + \frac{X_{\text{N}_2}}{\tau_b}\right]$$

---

## IVP Formulation

### State Vector

The solver integrates the state vector $\mathbf{y} = [\rho,\; u,\; T,\; e_{v,I},\; e_{v,II}]$ as a function of position $x$.

Using $T$ directly (instead of total energy $e$) as a state variable simplifies the algebraic coupling since $p$, $e$, and the speed of sound can all be written explicitly in terms of $\mathbf{y}$.

### Derived Quantities

At each evaluation point:

$$p = \rho R_{\text{mix}} T$$

$$a^2 = \gamma_f R_{\text{mix}} T$$

where $\gamma_f = c_{p,\text{tr-rot}} / c_{v,\text{tr-rot}}$ is the **frozen** ratio of specific heats (using only translational-rotational modes, since vibrational modes are tracked separately and are not in equilibrium).

$$M = u / a \quad \text{(local Mach number)}$$

### ODE System: $d\mathbf{y}/dx = \mathbf{f}(\mathbf{y}, x)$

The nozzle area $A(x)$ and its derivative $A'(x) = dA/dx$ are prescribed geometric inputs.

**From mass conservation** ($d(\rho u A)/dx = 0$):

$$\frac{1}{\rho}\frac{d\rho}{dx} + \frac{1}{u}\frac{du}{dx} + \frac{1}{A}\frac{dA}{dx} = 0 \quad \cdots (1)$$

**From momentum conservation** ($\rho u\, du/dx + dp/dx = 0$):

$$\rho u \frac{du}{dx} + \frac{dp}{dx} = 0 \quad \cdots (2)$$

**Pressure differential** (from $p = \rho R_\text{mix} T$):

$$\frac{dp}{dx} = R_\text{mix}\!\left(T \frac{d\rho}{dx} + \rho \frac{dT}{dx}\right) \quad \cdots (3)$$

**Energy conservation** (total enthalpy is constant, $dh_0/dx = 0$):

$$c_{p,\text{tr-rot}} \frac{dT}{dx} + \frac{de_{v,I}}{dx} + \frac{de_{v,II}}{dx} + u\frac{du}{dx} = 0 \quad \cdots (4)$$

**Vibrational relaxation:**

$$\frac{de_{v,I}}{dx} = \frac{e_{v,I}^*(T) - e_{v,I}}{u \, \tau_I} \quad \cdots (5)$$

$$\frac{de_{v,II}}{dx} = \frac{e_{v,II}^*(T) - e_{v,II}}{u \, \tau_{II}} \quad \cdots (6)$$

### Algebraic Solution for Derivatives

Substituting (3) into (2), using (1) to eliminate $d\rho/dx$, and using (4) to eliminate $dT/dx$, one can solve the coupled linear system to get explicit expressions for all five derivatives. The key result is:

$$\boxed{\frac{du}{dx} = \frac{u}{M^2 - 1}\left[\frac{1}{A}\frac{dA}{dx} - \frac{(\gamma_f - 1)}{a^2}\left(\frac{de_{v,I}}{dx} + \frac{de_{v,II}}{dx}\right)\right]}$$

> This is the **area–velocity relation generalized for vibrational non-equilibrium**. The vibrational source terms act like an effective area change. Note the $(M^2 - 1)$ singularity at the sonic point — this requires care (see below).

Then, from the other equations:

$$\frac{d\rho}{dx} = -\rho\left(\frac{1}{u}\frac{du}{dx} + \frac{1}{A}\frac{dA}{dx}\right)$$

$$\frac{dT}{dx} = -\frac{1}{c_{p,\text{tr-rot}}}\left(u\frac{du}{dx} + \frac{de_{v,I}}{dx} + \frac{de_{v,II}}{dx}\right)$$

And $de_{v,I}/dx$, $de_{v,II}/dx$ are given by equations (5) and (6).

### Summary: RHS Function

```python
def rhs(x, y):
    rho, u, T, ev_I, ev_II = y
    
    A = area(x)
    dAdx = area_derivative(x)
    
    p = rho * R_mix * T
    a2 = gamma_f * R_mix * T       # speed of sound squared
    M2 = u**2 / a2                  # Mach number squared
    
    # Vibrational source terms
    ev_I_eq = vib_energy_I_eq(T)    # equilibrium value at translational T
    ev_II_eq = vib_energy_II_eq(T)
    tau_I, tau_II = relaxation_times(T, X_CO2, X_N2, X_H2O, p)
    
    dev_I_dx = (ev_I_eq - ev_I) / (u * tau_I)
    dev_II_dx = (ev_II_eq - ev_II) / (u * tau_II)
    
    vib_source = dev_I_dx + dev_II_dx
    
    # Velocity from generalized area-velocity relation
    du_dx = (u / (M2 - 1)) * (dAdx / A - (gamma_f - 1) / a2 * vib_source)
    
    # Density from mass conservation
    drho_dx = -rho * (du_dx / u + dAdx / A)
    
    # Temperature from energy conservation
    dT_dx = -(u * du_dx + vib_source) / cp_tr_rot
    
    return [drho_dx, du_dx, dT_dx, dev_I_dx, dev_II_dx]
```

---

## Handling the Sonic Point ($M = 1$)

The denominator $(M^2 - 1)$ vanishes at the nozzle throat. For smooth transonic flow, the numerator must also vanish at the throat (the **regularity condition**). Two practical approaches:

1. **Split integration:** Integrate subsonic ($M < 1$) from inlet to just before the throat, then supersonic ($M > 1$) from just past the throat to the exit. Match conditions at the throat using isentropic frozen-flow relations.

2. **L'Hôpital / regularization:** Apply L'Hôpital's rule at $M = 1$ to compute $du/dx$ at the throat directly, then integrate through.

3. **Shooting from the throat:** Start integration at the throat with known sonic conditions ($u = a$), using the regularized derivative, and integrate both upstream and downstream.

> For `scipy.integrate.solve_ivp`, approach (1) or (3) is typically most robust. Use an adaptive solver like `RK45` or `DOP853`.

---

## Initial / Boundary Conditions

The integration requires initial conditions at some station $x_0$ (typically the nozzle inlet or throat):

- $\rho(x_0)$: from stagnation conditions and isentropic relations
- $u(x_0)$: from mass flow rate and inlet area
- $T(x_0)$: stagnation or static temperature
- $e_{v,I}(x_0) = e_{v,I}^*(T_0)$: vibrational modes in equilibrium at the reservoir
- $e_{v,II}(x_0) = e_{v,II}^*(T_0)$: vibrational modes in equilibrium at the reservoir

The stagnation (reservoir) conditions define the total enthalpy $h_0$ which is conserved throughout.

---

## Corrections from Original Formulation

The following issues were identified and corrected in this version:

1. **Momentum equation**: The original form $d(\rho u^2 A + pA)/dx = 0$ is incorrect for varying-area ducts. The correct form accounts for the pressure–area integral: $d(\rho u^2 A)/dx + A\,dp/dx = 0$.

2. **Vibrational source term sign**: Changed from $(e_v - e_v^*)/\tau$ to $(e_v^* - e_v)/\tau$. The Landau–Teller model drives vibrational energy *toward* equilibrium.

3. **Vibrational energy dimensional consistency**: The original code computed `R * hc*ν/(exp(hc*ν/kT) - 1) / k` which is dimensionally inconsistent. The correct form uses characteristic vibrational temperatures $\theta = hc\tilde{\nu}/k_B$ so the energy is $R_i \cdot \theta/(\exp(\theta/T) - 1)$ with units J/kg.

4. **IVP state variable choice**: Changed from $[\rho, u, e, e_v]$ to $[\rho, u, T, e_{v,I}, e_{v,II}]$. Using $T$ directly avoids an implicit nonlinear solve at every RHS evaluation to recover temperature from total energy.

5. **Explicit RHS derivation**: The original IVP form still contained total derivatives on the RHS (e.g., $de/dx = \ldots d(\rho u A \ldots)/dx$), which is circular. The corrected version provides fully algebraic, explicit expressions suitable for `solve_ivp`.

6. **Frozen specific heat ratio**: Clarified that $\gamma_f$ uses only translational-rotational modes, consistent with the two-temperature model where vibrational modes are tracked separately.

---

## Project Structure

```
GasDynamicSimulator/
├── solver.py          # Core physics: ODE system, relaxation times, geometry, plotting
├── combustion.py      # Cantera HP-equilibrium combustion helper
├── run_gdl.py         # Unified CLI driver — loads a TOML config and runs the simulation
├── configs/
│   ├── anderson1976.toml   # Direct reservoir conditions (electrically-heated CO₂-N₂-H₂O)
│   └── itaya1997.toml      # Combustion reservoir (lean CH₄-air, Cantera equilibrium)
└── pyproject.toml     # Project dependencies (managed with uv)
```

### Running a simulation

```bash
python run_gdl.py configs/anderson1976.toml
python run_gdl.py configs/itaya1997.toml
```

### Config file format

Each `.toml` file has four sections:

| Section    | Purpose |
|------------|---------|
| `[gas]`    | Reservoir conditions — either `mode = "direct"` (specify T₀, p₀, mole fractions) or `mode = "combustion"` (Cantera HP equilibrium from fuel/φ/p₀) |
| `[nozzle]` | Planar-slit wedge geometry: throat dimensions, exit area ratio, half-angle |
| `[duct]`   | Optional straight constant-area duct appended after the nozzle exit |
| `[solver]` | Numerical parameters: grid points, throat offset fraction, Damköhler threshold |

---

## Dependencies

- `numpy`
- `scipy` (specifically `scipy.integrate.solve_ivp`)
- `cantera` (for combustion stoichiometry / mole fractions)
- `matplotlib` (for post-processing / visualization)

---

## References

1. **Anderson, J. D. Jr.** (1976). *Gasdynamic Lasers: An Introduction*. Academic Press.
   — Primary source for the two-temperature vibrational non-equilibrium model, Millikan–White relaxation time correlations, and CO₂ GDL nozzle design methodology reproduced in `anderson1976.toml`.
   https://www.sciencedirect.com/book/monograph/9780120569502/gasdynamic-lasers-an-introduction

2. **Itaya, Y. et al.** (1997). Gasdynamic laser pumped by hydrocarbon combustion gases. *Proc. SPIE 3092*.
   — Experimental study of a combustion-driven GDL using lean CH₄-air products; basis for the conditions in `itaya1997.toml`.
   https://doi.org/10.1117/12.270106