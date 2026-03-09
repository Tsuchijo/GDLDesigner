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
N_AV   = 6.02214076e23  # Avogadro's number [mol^-1]

# CO₂ 10.6 µm stimulated emission cross-section (Doppler-broadened, line centre)
# σ(T) = SIGMA_CO2_REF * sqrt(SIGMA_T_REF / T)
SIGMA_CO2_REF = 3.0e-22   # [m²] at T_ref
SIGMA_T_REF   = 300.0     # [K]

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


def make_wedge_nozzle(throat_width, throat_height, half_angle_deg,
                      area_ratio_exit, area_ratio_inlet=None, x_c=None):
    """
    Create a planar wedge nozzle where only the minor axis (height) expands.

    The major axis (width) is constant along the entire nozzle.  This models
    a 2-D slit nozzle with rectangular cross-section:
        A(x) = width * h(x),   width = throat_width = constant.

    The area profile is piecewise:
      - Quadratic near the throat (|x| <= x_c): smooth blend, zero dA/dx at x=0.
      - Linear beyond (|x| > x_c):  constant dA/dx = k = 2*width*tan(half_angle).

    Parameters
    ----------
    throat_width     : float - constant (major axis) dimension [m]
    throat_height    : float - minor axis dimension at the throat [m]
    half_angle_deg   : float - half-angle of the diverging walls [deg]
    area_ratio_exit  : float - A_exit / A_throat  (= h_exit / throat_height)
    area_ratio_inlet : float or None - A_inlet / A_throat. If None, the
                       converging section mirrors the diverging section.
    x_c              : float or None - axial distance where the quadratic
                       blend meets the linear section [m]. Defaults to
                       throat_height / 2.

    Returns
    -------
    area_fn     : callable(x) -> area [m^2]
    darea_dx_fn : callable(x) -> dA/dx [m^2/m]
    L_c         : float - converging half-length (inlet at x = -L_c) [m]
    L_d         : float - diverging half-length (exit  at x = +L_d) [m]
    """
    A_throat  = throat_width * throat_height
    tan_theta = np.tan(np.deg2rad(half_angle_deg))

    # Only height expands; rate of area change equals width * 2*tan(theta)
    k = 2.0 * throat_width * tan_theta      # dA/dx in linear section [m²/m]

    if x_c is None:
        x_c = throat_height / 2.0           # blend zone ≈ half the throat height

    # Length of each section from A* + k*(L - x_c/2) = A* * AR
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
        sgn = np.sign(x)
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
                 n_points=500, x_offset_frac=0.01, Da_threshold=1e-6):
    """
    Solve the quasi-1D nozzle flow with vibrational non-equilibrium.

    Uses split integration: subsonic (inlet → throat) and supersonic
    (throat → exit) are integrated separately to avoid the M=1 singularity.

    The subsonic section uses a hybrid approach:
      - Far from throat: isentropic with vibrational equilibrium.
      - Near throat (where Da > Da_threshold): non-equilibrium ODE.
    The Damköhler number Da = tau_vib * |u * dT/dx| / T is estimated from
    the isentropic solution to locate the onset of significant non-equilibrium.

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
        of the shorter of L_c and L_d).
    Da_threshold : float
        Damköhler number threshold above which the non-equilibrium ODE is
        used in the subsonic section. Default 0.1.

    Returns
    -------
    dict with arrays: x, rho, u, T, ev_I, ev_II, p, M, area,
                      ev_I_eq, ev_II_eq, Da_sub, x_sub, x_ne
    """
    gp  = gas_props(X_CO2, X_N2, X_H2O)
    rhs = make_rhs(area_fn, darea_dx_fn, gp, X_CO2, X_N2, X_H2O)

    x_off = x_offset_frac * min(L_c, L_d)

    # Per-variable absolute tolerances scaled to typical magnitudes:
    # [rho ~1 kg/m^3, u ~1e3 m/s, T ~1e3 K, ev_I ~1e5 J/kg, ev_II ~1e5 J/kg]
    atol_vec = [1e-5, 1e-1, 1e-1, 1e1, 1e1]

    # -----------------------------------------------------------------------
    # Step 1: Isentropic subsonic pre-computation
    # -----------------------------------------------------------------------
    x_sub_arr = np.linspace(-L_c, -x_off, n_points)
    rho_sub  = np.empty(n_points)
    u_sub    = np.empty(n_points)
    T_sub    = np.empty(n_points)
    p_sub    = np.empty(n_points)
    evI_sub  = np.empty(n_points)
    evII_sub = np.empty(n_points)

    for i, xi in enumerate(x_sub_arr):
        AR_i = float(area_fn(xi)) / A_throat
        M_i  = mach_from_area_ratio(AR_i, gp['gamma_f'], supersonic=False)
        rho_i, u_i, T_i = isentropic_state(T0, p0, M_i, gp)
        rho_sub[i]  = rho_i
        u_sub[i]    = u_i
        T_sub[i]    = T_i
        p_sub[i]    = rho_i * gp['R_mix'] * T_i
        evI_sub[i]  = ev_I_eq(T_i,  gp['Y_CO2'], gp['R_CO2'])
        evII_sub[i] = ev_II_eq(T_i, gp['Y_CO2'], gp['Y_N2'], gp['R_CO2'], gp['R_N2'])

    # -----------------------------------------------------------------------
    # Step 2: Damköhler stiffness criterion
    # Da = tau_vib * |u * dT/dx| / T  (dimensionless flow-to-relaxation ratio)
    # -----------------------------------------------------------------------
    tau_vib_sub = np.array([
        max(relaxation_times(T_sub[i], X_CO2, X_N2, X_H2O, p_sub[i]))
        for i in range(n_points)
    ])
    dTdx_sub = np.gradient(T_sub, x_sub_arr)
    Da_sub   = tau_vib_sub * np.abs(u_sub * dTdx_sub) / T_sub

    # -----------------------------------------------------------------------
    # Step 3: Subsonic assembly — isentropic upstream, NE ODE near throat
    # -----------------------------------------------------------------------
    ne_mask = Da_sub > Da_threshold
    x_ne    = None

    if ne_mask.any():
        # First (most-upstream) index where Da exceeds threshold
        i_ne = int(np.where(ne_mask)[0][0])
        x_ne = x_sub_arr[i_ne]

        # Initial condition: isentropic equilibrium state at x_ne
        y0_ne = [rho_sub[i_ne], u_sub[i_ne], T_sub[i_ne],
                 evI_sub[i_ne], evII_sub[i_ne]]

        n_ne     = max(n_points - i_ne, 50)
        x_ne_pts = np.linspace(x_ne, -x_off, n_ne)

        sol_ne = solve_ivp(rhs, [x_ne, -x_off], y0_ne,
                           method='Radau', t_eval=x_ne_pts,
                           rtol=1e-3, atol=atol_vec)

        if sol_ne.success:
            ne_x    = sol_ne.t
            ne_rho  = sol_ne.y[0]
            ne_u    = sol_ne.y[1]
            ne_T    = sol_ne.y[2]
            ne_evI  = sol_ne.y[3]
            ne_evII = sol_ne.y[4]
        else:
            print(f"Warning: near-throat non-equilibrium subsonic ODE failed "
                  f"({sol_ne.message}); using isentropic there instead.")
            ne_x    = x_sub_arr[i_ne:]
            ne_rho  = rho_sub[i_ne:]
            ne_u    = u_sub[i_ne:]
            ne_T    = T_sub[i_ne:]
            ne_evI  = evI_sub[i_ne:]
            ne_evII = evII_sub[i_ne:]

        # Stitch isentropic (upstream) + non-equilibrium (near throat)
        x_sub_f    = np.concatenate([x_sub_arr[:i_ne], ne_x])
        rho_sub_f  = np.concatenate([rho_sub[:i_ne],   ne_rho])
        u_sub_f    = np.concatenate([u_sub[:i_ne],     ne_u])
        T_sub_f    = np.concatenate([T_sub[:i_ne],     ne_T])
        evI_sub_f  = np.concatenate([evI_sub[:i_ne],   ne_evI])
        evII_sub_f = np.concatenate([evII_sub[:i_ne],  ne_evII])

        ev_I_throat  = float(ne_evI[-1])
        ev_II_throat = float(ne_evII[-1])
    else:
        # Entire subsonic section well-equilibrated; pure isentropic
        x_sub_f    = x_sub_arr
        rho_sub_f  = rho_sub
        u_sub_f    = u_sub
        T_sub_f    = T_sub
        evI_sub_f  = evI_sub
        evII_sub_f = evII_sub

        ev_I_throat  = float(evI_sub[-1])
        ev_II_throat = float(evII_sub[-1])

    # -----------------------------------------------------------------------
    # Step 4: Supersonic section (x_off → L_d)
    # Initial vibrational state propagated from near-throat subsonic ODE.
    # -----------------------------------------------------------------------
    AR_sup = float(area_fn(x_off)) / A_throat
    M_sup  = mach_from_area_ratio(AR_sup, gp['gamma_f'], supersonic=True)
    rho0, u0, T_sup_init = isentropic_state(T0, p0, M_sup, gp)

    # Propagate ev through the throat gap (-x_off → +x_off) using the
    # analytical solution to the Landau-Teller equation with average gap
    # conditions.  For residence time Δt = 2·x_off / u_gap:
    #   ev(+x_off) = ev_eq(T_gap) + [ev(-x_off) − ev_eq(T_gap)]·exp(−Δt/τ)
    # Limits:
    #   Da << 1 (fast relaxation, high p): exp→0, ev → ev_eq(T_gap) ≈ ev_eq(T_sup)
    #   Da >> 1 (frozen, low p):           exp→1, ev stays at ev_I_throat
    T_sub_end = float(T_sub_f[-1])
    u_sub_end = float(u_sub_f[-1])
    p_sub_end = float(rho_sub_f[-1]) * gp['R_mix'] * T_sub_end
    p_sup_end = rho0 * gp['R_mix'] * T_sup_init

    T_gap = 0.5 * (T_sub_end + T_sup_init)
    u_gap = 0.5 * (u_sub_end + u0)
    p_gap = 0.5 * (p_sub_end + p_sup_end)

    # Use average conditions for relaxation rates, but target equilibrium at
    # T_sup_init.  This means:
    #   - Fast relaxation: ev_IC → ev_eq(T_sup) → zero source term at start ✓
    #   - Frozen flow:     ev_IC → ev_throat     → carries subsonic value   ✓
    tau_I_gap, tau_II_gap = relaxation_times(T_gap, X_CO2, X_N2, X_H2O, p_gap)
    ev_I_eq_sup  = ev_I_eq(T_sup_init,  gp['Y_CO2'], gp['R_CO2'])
    ev_II_eq_sup = ev_II_eq(T_sup_init, gp['Y_CO2'], gp['Y_N2'], gp['R_CO2'], gp['R_N2'])

    dt_gap   = 2.0 * x_off / u_gap
    decay_I  = np.exp(-dt_gap / tau_I_gap)
    decay_II = np.exp(-dt_gap / tau_II_gap)

    ev_I_IC  = ev_I_eq_sup  + (ev_I_throat  - ev_I_eq_sup)  * decay_I
    ev_II_IC = ev_II_eq_sup + (ev_II_throat - ev_II_eq_sup) * decay_II

    y0_sup = [rho0, u0, T_sup_init, ev_I_IC, ev_II_IC]

    x_sup = np.linspace(x_off, L_d, n_points)
    sol_sup = solve_ivp(
        rhs, [x_off, L_d], y0_sup,
        method='Radau', t_eval=x_sup,
        rtol=1e-3, atol=atol_vec,
        dense_output=False,
    )
    if not sol_sup.success:
        raise RuntimeError(f"Supersonic integration failed: {sol_sup.message}")

    # -----------------------------------------------------------------------
    # Step 5: Concatenate sections and compute derived quantities
    # -----------------------------------------------------------------------
    x_all    = np.concatenate([x_sub_f,    sol_sup.t])
    rho_all  = np.concatenate([rho_sub_f,  sol_sup.y[0]])
    u_all    = np.concatenate([u_sub_f,    sol_sup.y[1]])
    T_all    = np.concatenate([T_sub_f,    sol_sup.y[2]])
    evI_all  = np.concatenate([evI_sub_f,  sol_sup.y[3]])
    evII_all = np.concatenate([evII_sub_f, sol_sup.y[4]])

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
        'Da_sub': Da_sub, 'x_sub': x_sub_arr, 'x_ne': x_ne,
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
    Engineering summary plot for the GDL nozzle flow.

    Six panels:
      [0,0] Nozzle geometry (A/A*)
      [0,1] Static pressure [kPa]
      [0,2] Flow velocity [m/s] + Mach number (secondary axis)
      [1,0] Total extractable laser power [kW]  (E_laser × ṁ)
      [1,1] Small signal gain g₀ [cm⁻¹]
      [1,2] Key metrics summary

    Parameters
    ----------
    res : dict
        Output from solve_nozzle() or merge_results().
    """
    x   = res['x']
    x_cm = x * 100.0          # [cm] for all axes
    gp  = res['gp']
    A_t = res['A_throat']
    x_nozzle_exit = res.get('x_nozzle_exit', None)

    T_vI, T_vII = compute_vib_temperatures(res)

    # -----------------------------------------------------------------------
    # Derived laser quantities
    # -----------------------------------------------------------------------
    ETA_Q = 0.409  # CO₂ GDL quantum efficiency (10.6 µm / photon energy ratio)

    # Population Boltzmann factors
    with np.errstate(invalid='ignore', over='ignore'):
        Tv1_safe = np.where(np.isfinite(T_vI)  & (T_vI  > 0), T_vI,  1.0)
        Tv2_safe = np.where(np.isfinite(T_vII) & (T_vII > 0), T_vII, 1.0)
        a = np.exp(-THETA_V1 / Tv1_safe)
        b = np.exp(-THETA_V2 / Tv1_safe)
        c = np.exp(-THETA_V3 / Tv2_safe)
        finite = np.isfinite(T_vI) & np.isfinite(T_vII)
        pop_diff = np.where(finite, (1 - a) * (1 - b) * (1 - c) * (c - a), np.nan)

    # Inversion threshold: T_vII such that N001 = N100  →  T_vII* = T_vI · θ_V3/θ_V1
    T_vII_thresh = np.where(np.isfinite(T_vI), T_vI * (THETA_V3 / THETA_V1), np.nan)
    ev_II_thresh = np.array([
        ev_II_eq(max(float(Tv), 1.0), gp['Y_CO2'], gp['Y_N2'], gp['R_CO2'], gp['R_N2'])
        if np.isfinite(Tv) else np.nan
        for Tv in T_vII_thresh
    ])

    # Specific laser energy [J/kg]
    E_laser = np.where(
        np.isfinite(ev_II_thresh),
        np.maximum(0.0, res['ev_II'] - ev_II_thresh) * ETA_Q,
        np.nan,
    )

    # Mass flow rate [kg/s] — constant along x; average to suppress numerical noise
    mdot = float(np.mean(res['rho'] * res['u'] * res['area']))

    # Total extractable laser power [W]
    P_laser = E_laser * mdot

    # Small signal gain [cm⁻¹]
    # CO₂ number density [m⁻³]:  n_CO2 = ρ · Y_CO2 · N_A / M_CO2[kg/mol]
    M_CO2_kg = M_CO2 / 1000.0          # kg/kmol → kg/mol
    n_CO2 = res['rho'] * gp['Y_CO2'] * N_AV / M_CO2_kg

    # Cross-section: Doppler-broadened, σ ∝ 1/√T
    sigma = SIGMA_CO2_REF * np.sqrt(SIGMA_T_REF / np.maximum(res['T'], 1.0))

    delta_N = n_CO2 * np.where(np.isfinite(pop_diff), pop_diff, 0.0)
    g0_m    = sigma * delta_N                        # [m⁻¹]
    g0      = np.where(np.isfinite(pop_diff), g0_m / 100.0, np.nan)  # [cm⁻¹]

    inv_mask = np.where(np.isfinite(g0), g0 > 0, False)

    # -----------------------------------------------------------------------
    # Helper: add standard vertical markers to an axis
    # -----------------------------------------------------------------------
    def mark_ax(ax):
        ax.axvline(0, color='gray', linestyle='--', linewidth=0.8)
        if x_nozzle_exit is not None:
            ax.axvline(x_nozzle_exit * 100, color='darkorange',
                       linestyle=':', linewidth=1.2)

    # -----------------------------------------------------------------------
    # Figure
    # -----------------------------------------------------------------------
    fig, axes = plt.subplots(2, 3, figsize=(14, 7))
    fig.suptitle('Gasdynamic Laser — Engineering Summary', fontsize=13)

    # --- [0,0] Geometry ---
    ax = axes[0, 0]
    ax.plot(x_cm, res['area'] / A_t, 'k-', linewidth=1.5)
    mark_ax(ax)
    ax.set_xlabel('x [cm]')
    ax.set_ylabel('A / A*')
    ax.set_title('Nozzle Geometry')

    # --- [0,1] Pressure ---
    ax = axes[0, 1]
    ax.plot(x_cm, res['p'] / 1e3, 'steelblue', linewidth=1.5)
    ax.axhline(101.325, color='gray', linestyle=':', linewidth=1.0, label='1 atm')
    ax.legend(fontsize=8)
    mark_ax(ax)
    ax.set_yscale('log')
    ax.set_xlabel('x [cm]')
    ax.set_ylabel('Static pressure [kPa]')
    ax.set_title('Pressure')

    # --- [0,2] Velocity + Mach (twin axes) ---
    ax = axes[0, 2]
    color_u = 'tab:green'
    color_M = 'tab:olive'
    ax.plot(x_cm, res['u'], color=color_u, linewidth=1.5)
    ax.set_xlabel('x [cm]')
    ax.set_ylabel('Velocity [m/s]', color=color_u)
    ax.tick_params(axis='y', labelcolor=color_u)
    ax2 = ax.twinx()
    ax2.plot(x_cm, res['M'], color=color_M, linewidth=1.5, linestyle='--')
    ax2.axhline(1.0, color='gray', linestyle=':', linewidth=0.8)
    ax2.set_ylabel('Mach number', color=color_M)
    ax2.tick_params(axis='y', labelcolor=color_M)
    mark_ax(ax)
    ax.set_title('Velocity / Mach')

    # --- [1,0] Total extractable laser power ---
    ax = axes[1, 0]
    ax.plot(x_cm, P_laser / 1e3, 'crimson', linewidth=1.5)
    if inv_mask.any():
        ax.fill_between(x_cm,
                        np.where(inv_mask, P_laser / 1e3, np.nan),
                        alpha=0.2, color='crimson')
    mark_ax(ax)
    ax.set_xlabel('x [cm]')
    ax.set_ylabel('Extractable power [kW]')
    ax.set_title(f'Total Extractable Laser Power  (ṁ = {mdot*1e3:.2f} g/s,  η_q = {ETA_Q})')
    ax.set_ylim(bottom=0)

    # --- [1,1] Small signal gain (positive only) ---
    ax = axes[1, 1]
    g0_pos = np.where(inv_mask, g0, np.nan)
    if inv_mask.any():
        ax.plot(x_cm, g0_pos, color='purple', linewidth=1.5)
        ax.fill_between(x_cm, g0_pos, alpha=0.2, color='purple')
    else:
        ax.text(0.5, 0.5, 'No inversion', transform=ax.transAxes,
                ha='center', va='center', color='gray', fontsize=10)
    mark_ax(ax)
    ax.set_ylim(bottom=0)
    ax.set_xlabel('x [cm]')
    ax.set_ylabel('Small signal gain g₀ [cm⁻¹]')
    ax.set_title('Small Signal Gain  (σ ∝ 1/√T, Doppler)')

    # --- [1,2] Temperatures ---
    ax = axes[1, 2]
    ax.plot(x_cm, res['T'], color='tab:red',     linewidth=1.5, label='T (tr-rot)')
    ax.plot(x_cm, T_vI,    color='tab:green',    linewidth=1.5, linestyle='--', label='T_vI  (CO₂ ν₁+ν₂)')
    ax.plot(x_cm, T_vII,   color='tab:purple',   linewidth=1.5, linestyle='--', label='T_vII (CO₂ ν₃+N₂)')
    mark_ax(ax)
    ax.set_xlabel('x [cm]')
    ax.set_ylabel('Temperature [K]')
    ax.set_title('Temperatures')
    ax.legend(fontsize=8)

    fig.tight_layout()
    plt.show()
