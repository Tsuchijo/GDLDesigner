"""
Quasi-1D Steady-State Compressible Nozzle Flow Solver
with Vibrational Non-Equilibrium (CO2-N2-H2O mixture)

State vector: y = [rho, u, T, ev_I, ev_II]
  rho   - density [kg/m^3]
  u     - velocity [m/s]
  T     - translational-rotational temperature [K]
  ev_I  - vibrational energy, Mode I (CO2 nu1+nu2) [J/kg]
  ev_II - vibrational energy, Mode II (CO2 nu3 + N2) [J/kg]
"""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Physical constants
# ---------------------------------------------------------------------------

R_UNIV = 8314.46        # Universal gas constant [J/(kmol·K)]

M_CO2 = 44.01           # Molar mass CO2 [kg/kmol]
M_N2  = 28.014          # Molar mass N2  [kg/kmol]
M_H2O = 18.015          # Molar mass H2O [kg/kmol]

DOF_CO2 = 5             # Translational + rotational DOF (linear molecule)
DOF_N2  = 5             # Translational + rotational DOF (linear molecule)
DOF_H2O = 6             # Translational + rotational DOF (nonlinear molecule)

# Characteristic vibrational temperatures [K]
THETA_V1 = 1997.0       # CO2 nu1 symmetric stretch
THETA_V2 =  960.0       # CO2 nu2 bend
THETA_V3 = 3380.0       # CO2 nu3 asymmetric stretch
THETA_N2 = 3353.0       # N2 fundamental


# ---------------------------------------------------------------------------
# Gas mixture properties
# ---------------------------------------------------------------------------

def gas_props(X_CO2, X_N2, X_H2O):
    """
    Compute frozen gas mixture thermodynamic properties.

    Parameters
    ----------
    X_CO2, X_N2, X_H2O : float
        Mole fractions (must sum to 1).

    Returns
    -------
    dict with keys:
        R_CO2, R_N2, R_H2O  - species gas constants [J/(kg·K)]
        M_mix               - mean molar mass [kg/kmol]
        R_mix               - mixture gas constant [J/(kg·K)]
        Y_CO2, Y_N2, Y_H2O  - mass fractions
        cv_tr_rot           - frozen tr-rot specific heat [J/(kg·K)]
        cp_tr_rot           - frozen tr-rot cp [J/(kg·K)]
        gamma_f             - frozen ratio of specific heats
    """
    R_CO2 = R_UNIV / M_CO2
    R_N2  = R_UNIV / M_N2
    R_H2O = R_UNIV / M_H2O

    M_mix = X_CO2 * M_CO2 + X_N2 * M_N2 + X_H2O * M_H2O
    R_mix = R_UNIV / M_mix

    Y_CO2 = X_CO2 * M_CO2 / M_mix
    Y_N2  = X_N2  * M_N2  / M_mix
    Y_H2O = X_H2O * M_H2O / M_mix

    # Frozen cv (translational + rotational modes only)
    cv_tr_rot = (Y_CO2 * (DOF_CO2 / 2) * R_CO2
               + Y_N2  * (DOF_N2  / 2) * R_N2
               + Y_H2O * (DOF_H2O / 2) * R_H2O)

    cp_tr_rot = cv_tr_rot + R_mix
    gamma_f   = cp_tr_rot / cv_tr_rot

    return {
        'R_CO2': R_CO2, 'R_N2': R_N2, 'R_H2O': R_H2O,
        'M_mix': M_mix, 'R_mix': R_mix,
        'Y_CO2': Y_CO2, 'Y_N2': Y_N2, 'Y_H2O': Y_H2O,
        'cv_tr_rot': cv_tr_rot, 'cp_tr_rot': cp_tr_rot,
        'gamma_f': gamma_f,
    }


# ---------------------------------------------------------------------------
# Equilibrium vibrational energies (quantum harmonic oscillator)
# ---------------------------------------------------------------------------

def ev_I_eq(T, Y_CO2, R_CO2):
    """
    Equilibrium vibrational energy for Mode I [J/kg].
    Mode I: CO2 nu1 (symmetric stretch) + nu2 (bend).
    """
    return Y_CO2 * R_CO2 * (
        THETA_V1 / (np.exp(THETA_V1 / T) - 1.0)
      + THETA_V2 / (np.exp(THETA_V2 / T) - 1.0)
    )


def ev_II_eq(T, Y_CO2, Y_N2, R_CO2, R_N2):
    """
    Equilibrium vibrational energy for Mode II [J/kg].
    Mode II: CO2 nu3 (asymmetric stretch) + N2 fundamental.
    """
    return (Y_CO2 * R_CO2 * THETA_V3 / (np.exp(THETA_V3 / T) - 1.0)
          + Y_N2  * R_N2  * THETA_N2 / (np.exp(THETA_N2 / T) - 1.0))


# ---------------------------------------------------------------------------
# Vibrational relaxation times (Millikan–White + mixing rules)
# ---------------------------------------------------------------------------

def relaxation_times(T, X_CO2, X_N2, X_H2O, p_Pa):
    """
    Compute vibrational relaxation times tau_I and tau_II [seconds].

    Uses Millikan–White correlation and parallel-resistance mixing rules.
    All tau*p intermediate values are in [atm·μs].

    Parameters
    ----------
    T           : float - translational temperature [K]
    X_CO2, X_N2, X_H2O : float - mole fractions
    p_Pa        : float - pressure [Pa]
    """
    p_atm = p_Pa / 101325.0
    T3 = T ** (-1.0 / 3.0)       # T^(-1/3) used repeatedly

    # --- tau_c (Mode I: CO2 bending/symmetric stretch) ---
    tauc_p_CO2CO2 = 10.0 ** (17.8 * T3 - 1.808)
    tauc_p_CO2N2  = 2.0 * tauc_p_CO2CO2
    T_clamp       = max(T, 600.0)
    tauc_p_CO2H2O = 10.0 ** (-20.4 * T_clamp ** (-1.0 / 3.0) + 0.643)

    # --- tau_a (intermediate: CO2 lower modes) ---
    taua_p_CO2N2  = 1.3e5 * T ** (-4.9 / 3.0)
    taua_p_CO2CO2 = 0.27 * taua_p_CO2N2
    taua_p_CO2H2O = 5.5e-2

    # --- tau_b (N2 relaxation) ---
    taub_p_N2N2  = 10.0 ** (93.0 * T3 - 4.61)
    taub_p_N2CO2 = taub_p_N2N2
    taub_p_N2H2O = 10.0 ** (27.65 * T3 - 3.2415)

    # Mixing rules: 1/tau = 1e6 * p_atm * sum(X_i / (tau_i * p))
    inv_tauc = 1e6 * p_atm * (
        X_CO2 / tauc_p_CO2CO2
      + X_N2  / tauc_p_CO2N2
      + X_H2O / tauc_p_CO2H2O
    )

    inv_taua = 1e6 * p_atm * (
        X_CO2 / taua_p_CO2CO2
      + X_N2  / taua_p_CO2N2
      + X_H2O / taua_p_CO2H2O
    )

    inv_taub = 1e6 * p_atm * (
        X_CO2 / taub_p_N2CO2
      + X_N2  / taub_p_N2N2
      + X_H2O / taub_p_N2H2O
    )

    tau_I = 1.0 / inv_tauc

    # tau_II from weighted combination of tau_a (CO2) and tau_b (N2)
    denom = X_CO2 * inv_taua + X_N2 * inv_taub
    if denom == 0.0:
        tau_II = np.inf
    else:
        tau_II = (X_CO2 + X_N2) / denom

    return tau_I, tau_II


# ---------------------------------------------------------------------------
# Nozzle geometry
# ---------------------------------------------------------------------------

def make_parabolic_nozzle(A_throat, A_exit, L):
    """
    Create a symmetric parabolic converging-diverging nozzle.

    Throat at x=0, inlet/exit at x=±L.
    A(x) = A_throat + (A_exit - A_throat) * (x/L)^2

    Parameters
    ----------
    A_throat : float - throat cross-sectional area [m^2]
    A_exit   : float - exit (and inlet) area [m^2]
    L        : float - half-length of nozzle [m]

    Returns
    -------
    area_fn, darea_dx_fn : callables(x)
    """
    delta_A = A_exit - A_throat

    def area_fn(x):
        return A_throat + delta_A * (x / L) ** 2

    def darea_dx_fn(x):
        return 2.0 * delta_A * x / L ** 2

    return area_fn, darea_dx_fn


def make_wedge_nozzle(A_throat, area_ratio_exit, half_angle_deg,
                      area_ratio_inlet=None, x_c=None):
    """
    Create a planar (2D) wedge nozzle with a linear area profile.

    The area profile is piecewise:
      - Quadratic near the throat (|x| ≤ x_c): A = A* + (k/2x_c)*x², zero slope
        at x=0, C1-continuous junction at x=±x_c (no kink in dA/dx).
      - Linear beyond (|x| > x_c):             A = A* + k*(|x| - x_c/2)

    The constant area slope k = 2 * sqrt(A_throat) * tan(half_angle_deg) is set
    from a planar (slab) geometry with square throat cross-section.

    Parameters
    ----------
    A_throat         : float - throat cross-sectional area [m^2]
    area_ratio_exit  : float - A_exit / A_throat
    half_angle_deg   : float - half-angle of the linear wall section [deg]
    area_ratio_inlet : float or None - A_inlet / A_throat. If None, the
                       converging section mirrors the diverging (symmetric).
    x_c              : float or None - axial distance where quadratic meets
                       linear [m]. Defaults to half the characteristic throat
                       dimension sqrt(A_throat)/2.

    Returns
    -------
    area_fn     : callable(x) -> area [m^2]
    darea_dx_fn : callable(x) -> dA/dx [m^2/m]
    L_c         : float - converging half-length (inlet at x = -L_c) [m]
    L_d         : float - diverging half-length (exit  at x = +L_d) [m]
    """
    tan_theta = np.tan(np.deg2rad(half_angle_deg))
    h_star    = np.sqrt(A_throat)          # characteristic throat dimension [m]

    if x_c is None:
        x_c = h_star / 2.0                # blend over half the throat width

    k = 2.0 * h_star * tan_theta          # constant dA/dx in linear section [m²/m]

    # Length of each section derived from area ratio
    # A* + k*(L - x_c/2) = A* * AR  →  L = A*(AR-1)/k + x_c/2
    L_d = A_throat * (area_ratio_exit - 1.0) / k + x_c / 2.0
    if area_ratio_inlet is None:
        L_c = L_d
    else:
        L_c = A_throat * (area_ratio_inlet - 1.0) / k + x_c / 2.0

    def area_fn(x):
        x  = np.asarray(x, dtype=float)
        ax = np.abs(x)
        return np.where(
            ax <= x_c,
            A_throat + (k / (2.0 * x_c)) * ax ** 2,
            A_throat + k * (ax - x_c / 2.0),
        )

    def darea_dx_fn(x):
        x   = np.asarray(x, dtype=float)
        ax  = np.abs(x)
        sgn = np.sign(x)          # 0 at x=0 → dA/dx = 0 at throat ✓
        dA_dax = np.where(ax <= x_c, (k / x_c) * ax, k)
        return dA_dax * sgn

    return area_fn, darea_dx_fn, L_c, L_d


# ---------------------------------------------------------------------------
# ODE right-hand side
# ---------------------------------------------------------------------------

def make_rhs(area_fn, darea_dx_fn, gp, X_CO2, X_N2, X_H2O):
    """
    Build the RHS function for solve_ivp.

    Returns f(x, y) -> dy/dx for y = [rho, u, T, ev_I, ev_II].
    """
    gamma_f   = gp['gamma_f']
    R_mix     = gp['R_mix']
    cp_tr_rot = gp['cp_tr_rot']
    Y_CO2, Y_N2 = gp['Y_CO2'], gp['Y_N2']
    R_CO2, R_N2 = gp['R_CO2'], gp['R_N2']

    def rhs(x, y):
        rho, u, T, ev_I, ev_II = y

        A    = area_fn(x)
        dAdx = darea_dx_fn(x)
        p    = rho * R_mix * T
        a2   = gamma_f * R_mix * T
        M2   = u ** 2 / a2

        ev_Ieq  = ev_I_eq(T,  Y_CO2, R_CO2)
        ev_IIeq = ev_II_eq(T, Y_CO2, Y_N2, R_CO2, R_N2)
        tau_I, tau_II = relaxation_times(T, X_CO2, X_N2, X_H2O, p)

        dev_I_dx  = (ev_Ieq  - ev_I)  / (u * tau_I)
        dev_II_dx = (ev_IIeq - ev_II) / (u * tau_II)
        vib_src   = dev_I_dx + dev_II_dx

        # Generalized area–velocity relation
        du_dx   = (u / (M2 - 1.0)) * (dAdx / A - (gamma_f - 1.0) / a2 * vib_src)

        drho_dx = -rho * (du_dx / u + dAdx / A)
        dT_dx   = -(u * du_dx + vib_src) / cp_tr_rot

        return [drho_dx, du_dx, dT_dx, dev_I_dx, dev_II_dx]

    return rhs


# ---------------------------------------------------------------------------
# Isentropic helpers
# ---------------------------------------------------------------------------

def isentropic_state(T0, p0, M, gp):
    """
    Compute static state from stagnation conditions and Mach number.

    Returns (rho, u, T) assuming frozen isentropic flow.
    """
    gamma_f = gp['gamma_f']
    R_mix   = gp['R_mix']

    T   = T0 / (1.0 + (gamma_f - 1.0) / 2.0 * M ** 2)
    p   = p0 * (T / T0) ** (gamma_f / (gamma_f - 1.0))
    rho = p / (R_mix * T)
    a   = np.sqrt(gamma_f * R_mix * T)
    u   = M * a

    return rho, u, T


def mach_from_area_ratio(AR, gamma_f, supersonic=True):
    """
    Solve the isentropic area-Mach relation for M given A/A_throat = AR.

    Uses brentq root-finding. AR must be >= 1.
    """
    exp = (gamma_f + 1.0) / (2.0 * (gamma_f - 1.0))
    fac = 2.0 / (gamma_f + 1.0)

    def area_mach(M):
        return (1.0 / M) * (fac * (1.0 + (gamma_f - 1.0) / 2.0 * M ** 2)) ** exp - AR

    if supersonic:
        return brentq(area_mach, 1.001, 50.0)
    else:
        return brentq(area_mach, 1e-4, 0.9999)


# ---------------------------------------------------------------------------
# Main solver
# ---------------------------------------------------------------------------

def solve_nozzle(X_CO2, X_N2, X_H2O, T0, p0,
                 A_throat, L_c, L_d, area_fn, darea_dx_fn,
                 n_points=500, x_offset_frac=0.10):
    """
    Solve the quasi-1D nozzle flow with vibrational non-equilibrium.

    Uses split integration: subsonic (inlet → throat) and supersonic
    (throat → exit) are integrated separately to avoid the M=1 singularity.

    Parameters
    ----------
    X_CO2, X_N2, X_H2O : float
        Mole fractions (must sum to 1).
    T0 : float
        Reservoir (stagnation) temperature [K].
    p0 : float
        Reservoir (stagnation) pressure [Pa].
    A_throat : float
        Nozzle throat area [m^2].
    L_c : float
        Converging half-length [m] (inlet at x = -L_c).
    L_d : float
        Diverging half-length [m] (exit at x = +L_d).
    area_fn : callable(x) -> float
        Cross-sectional area [m^2] as a function of axial position x [m].
    darea_dx_fn : callable(x) -> float
        Derivative dA/dx [m^2/m] as a function of x [m].
    n_points : int
        Number of output points per section.
    x_offset_frac : float
        Fractional offset from throat to avoid M=1 singularity (as fraction
        of the shorter of L_c and L_d). Larger values give safer starting
        Mach numbers away from 1.

    Returns
    -------
    dict with arrays: x, rho, u, T, ev_I, ev_II, p, M, area,
                      ev_I_eq, ev_II_eq
    """
    gp  = gas_props(X_CO2, X_N2, X_H2O)
    rhs = make_rhs(area_fn, darea_dx_fn, gp, X_CO2, X_N2, X_H2O)

    x_off = x_offset_frac * min(L_c, L_d)

    # --- Supersonic section: x_off → L_d ---
    AR_sup = float(area_fn(x_off)) / A_throat
    M_sup  = mach_from_area_ratio(AR_sup, gp['gamma_f'], supersonic=True)
    rho0, u0, T_sup_init = isentropic_state(T0, p0, M_sup, gp)
    # Vibrational modes start in equilibrium at the local temperature
    ev_I_sup  = ev_I_eq(T_sup_init,  gp['Y_CO2'], gp['R_CO2'])
    ev_II_sup = ev_II_eq(T_sup_init, gp['Y_CO2'], gp['Y_N2'], gp['R_CO2'], gp['R_N2'])
    y0_sup = [rho0, u0, T_sup_init, ev_I_sup, ev_II_sup]

    # Per-variable absolute tolerances scaled to typical magnitudes:
    # [rho ~1 kg/m^3, u ~1e3 m/s, T ~1e3 K, ev_I ~1e5 J/kg, ev_II ~1e5 J/kg]
    atol_vec = [1e-5, 1e-1, 1e-1, 1e1, 1e1]

    x_sup = np.linspace(x_off, L_d, n_points)
    sol_sup = solve_ivp(
        rhs, [x_off, L_d], y0_sup,
        method='Radau', t_eval=x_sup,
        rtol=1e-3, atol=atol_vec,
        dense_output=False,
    )
    if not sol_sup.success:
        raise RuntimeError(f"Supersonic integration failed: {sol_sup.message}")

    # --- Subsonic section: isentropic + vibrational equilibrium ---
    # The converging section is treated as frozen-gamma isentropic flow with
    # vibrational modes fully equilibrated at the local translational temperature.
    x_sub_arr = np.linspace(-L_c, -x_off, n_points)
    rho_sub  = np.empty(n_points)
    u_sub    = np.empty(n_points)
    T_sub    = np.empty(n_points)
    evI_sub  = np.empty(n_points)
    evII_sub = np.empty(n_points)

    for i, xi in enumerate(x_sub_arr):
        AR_i = float(area_fn(xi)) / A_throat
        M_i  = mach_from_area_ratio(AR_i, gp['gamma_f'], supersonic=False)
        rho_i, u_i, T_i = isentropic_state(T0, p0, M_i, gp)
        rho_sub[i]  = rho_i
        u_sub[i]    = u_i
        T_sub[i]    = T_i
        evI_sub[i]  = ev_I_eq(T_i,  gp['Y_CO2'], gp['R_CO2'])
        evII_sub[i] = ev_II_eq(T_i, gp['Y_CO2'], gp['Y_N2'], gp['R_CO2'], gp['R_N2'])

    # Concatenate: subsonic(-L_c → -x_off) + supersonic(x_off → L_d)
    x_all    = np.concatenate([x_sub_arr,  sol_sup.t])
    rho_all  = np.concatenate([rho_sub,    sol_sup.y[0]])
    u_all    = np.concatenate([u_sub,      sol_sup.y[1]])
    T_all    = np.concatenate([T_sub,      sol_sup.y[2]])
    evI_all  = np.concatenate([evI_sub,    sol_sup.y[3]])
    evII_all = np.concatenate([evII_sub,   sol_sup.y[4]])

    # Derived quantities
    p_all   = rho_all * gp['R_mix'] * T_all
    a_all   = np.sqrt(gp['gamma_f'] * gp['R_mix'] * T_all)
    M_all   = u_all / a_all
    A_all   = area_fn(x_all)

    evIeq_all  = np.array([ev_I_eq(T,  gp['Y_CO2'], gp['R_CO2'])        for T in T_all])
    evIIeq_all = np.array([ev_II_eq(T, gp['Y_CO2'], gp['Y_N2'],
                                    gp['R_CO2'], gp['R_N2'])             for T in T_all])

    return {
        'x': x_all, 'rho': rho_all, 'u': u_all, 'T': T_all,
        'ev_I': evI_all, 'ev_II': evII_all,
        'p': p_all, 'M': M_all, 'area': A_all,
        'ev_I_eq': evIeq_all, 'ev_II_eq': evIIeq_all,
        'gp': gp, 'A_throat': A_throat,
        'L_c': L_c, 'L_d': L_d,
    }


# ---------------------------------------------------------------------------
# Vibrational temperature inversion
# ---------------------------------------------------------------------------

def _T_vib_from_ev(ev_val, ev_eq_fn, T_lo=10.0, T_hi=50000.0):
    """
    Return vibrational temperature T_v such that ev_eq_fn(T_v) = ev_val.
    Uses brentq on the quantum harmonic oscillator energy curve.
    Returns NaN if ev_val is outside the physically meaningful range.
    """
    if ev_val <= 0.0:
        return 0.0
    try:
        return brentq(lambda Tv: ev_eq_fn(Tv) - ev_val, T_lo, T_hi, xtol=0.1)
    except ValueError:
        return np.nan


def compute_vib_temperatures(res):
    """
    Compute vibrational temperatures T_vI and T_vII from state arrays.

    Returns (T_vI_arr, T_vII_arr) in Kelvin.
    """
    gp = res['gp']
    Y_CO2, Y_N2 = gp['Y_CO2'], gp['Y_N2']
    R_CO2, R_N2 = gp['R_CO2'], gp['R_N2']

    def ev_I_fn(Tv):
        return ev_I_eq(Tv, Y_CO2, R_CO2)

    def ev_II_fn(Tv):
        return ev_II_eq(Tv, Y_CO2, Y_N2, R_CO2, R_N2)

    T_vI  = np.array([_T_vib_from_ev(e, ev_I_fn)  for e in res['ev_I']])
    T_vII = np.array([_T_vib_from_ev(e, ev_II_fn) for e in res['ev_II']])
    return T_vI, T_vII


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

def plot_results(res):
    """
    Plot nozzle flow solution in a 6-panel figure.

    Parameters
    ----------
    res : dict
        Output from solve_nozzle().
    """
    x   = res['x']
    gp  = res['gp']
    A_t = res['A_throat']

    fig, axes = plt.subplots(2, 3, figsize=(14, 8))
    fig.suptitle('Quasi-1D Nozzle Flow with Vibrational Non-Equilibrium', fontsize=13)

    ax = axes[0, 0]
    ax.plot(x, res['area'] / A_t, 'k-')
    ax.axvline(0, color='gray', linestyle='--', linewidth=0.8)
    ax.set_xlabel('x [m]')
    ax.set_ylabel('A / A*')
    ax.set_title('Nozzle Area Profile')

    ax = axes[0, 1]
    ax.plot(x, res['M'], 'b-')
    ax.axhline(1.0, color='gray', linestyle='--', linewidth=0.8)
    ax.axvline(0, color='gray', linestyle='--', linewidth=0.8)
    ax.set_xlabel('x [m]')
    ax.set_ylabel('Mach number')
    ax.set_title('Mach Number')

    ax = axes[0, 2]
    T_vI, T_vII = compute_vib_temperatures(res)
    ax.plot(x, res['T'], 'r-',  label='T (tr-rot)')
    ax.plot(x, T_vI,     'g--', label='T_vI')
    ax.plot(x, T_vII,    'm--', label='T_vII')
    ax.axvline(0, color='gray', linestyle='--', linewidth=0.8)
    ax.set_xlabel('x [m]')
    ax.set_ylabel('Temperature [K]')
    ax.set_title('Temperatures')
    ax.legend(fontsize=8)

    ax = axes[1, 0]
    ax.plot(x, res['p'] / 1e3, 'b-')
    ax.axvline(0, color='gray', linestyle='--', linewidth=0.8)
    ax.set_xlabel('x [m]')
    ax.set_ylabel('Pressure [kPa]')
    ax.set_title('Static Pressure')

    ax = axes[1, 1]
    ax.plot(x, res['u'], 'g-')
    ax.axvline(0, color='gray', linestyle='--', linewidth=0.8)
    ax.set_xlabel('x [m]')
    ax.set_ylabel('Velocity [m/s]')
    ax.set_title('Flow Velocity')

    ax = axes[1, 2]
    ax.plot(x, res['ev_I'],     'b-',  label='ev_I')
    ax.plot(x, res['ev_I_eq'],  'b--', label='ev_I (eq)', alpha=0.6)
    ax.plot(x, res['ev_II'],    'r-',  label='ev_II')
    ax.plot(x, res['ev_II_eq'], 'r--', label='ev_II (eq)', alpha=0.6)
    ax.axvline(0, color='gray', linestyle='--', linewidth=0.8)
    ax.set_xlabel('x [m]')
    ax.set_ylabel('Vibrational energy [J/kg]')
    ax.set_title('Vibrational Energies')
    ax.legend(fontsize=8)

    fig.tight_layout()
    plt.show()
