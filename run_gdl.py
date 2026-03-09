"""
run_gdl.py
==========
Unified GDL nozzle simulation driver.  Reads a TOML config file and runs the
quasi-1D vibrational non-equilibrium nozzle solver with an optional downstream
constant-area duct.

Usage
-----
    python run_gdl.py anderson1976.toml
    python run_gdl.py itaya1997.toml
"""

import sys
import tomllib
import numpy as np
from scipy.integrate import solve_ivp

from solver import (
    make_wedge_nozzle, solve_nozzle, plot_results,
    compute_vib_temperatures, ev_I_eq, ev_II_eq, make_rhs,
    THETA_V1, THETA_V3,
)

ETA_Q = 0.409   # CO₂ GDL quantum efficiency (10.6 µm photon / vibrational quantum)


# ---------------------------------------------------------------------------
# Config loading
# ---------------------------------------------------------------------------

def load_config(path: str) -> dict:
    with open(path, 'rb') as f:
        return tomllib.load(f)


def resolve_gas(gas_cfg: dict):
    """
    Read the [gas] section and return (T0, X_CO2, X_N2, X_H2O, p0_Pa, gas_meta).

    mode = "direct"     → values taken directly from the TOML
    mode = "combustion" → Cantera HP equilibrium combustion

    gas_meta carries mode-specific info used by the performance summary.
    """
    mode  = gas_cfg.get('mode', 'direct')
    p0_Pa = float(gas_cfg['p0_atm']) * 101325.0

    if mode == 'direct':
        T0    = float(gas_cfg['T0_K'])
        X_CO2 = float(gas_cfg['X_CO2'])
        X_N2  = float(gas_cfg['X_N2'])
        X_H2O = float(gas_cfg['X_H2O'])
        X_sum = X_CO2 + X_N2 + X_H2O
        if abs(X_sum - 1.0) > 0.01:
            print(f'  Warning: mole fractions sum to {X_sum:.4f}, renormalizing.')
        X_CO2 /= X_sum
        X_N2  /= X_sum
        X_H2O /= X_sum
        print(f'Gas (direct):  T0 = {T0:.0f} K,  p0 = {gas_cfg["p0_atm"]:.1f} atm')
        print(f'  X_CO2 = {X_CO2:.4f}   X_N2 = {X_N2:.4f}   X_H2O = {X_H2O:.4f}')
        gas_meta = {'mode': 'direct'}
        return T0, X_CO2, X_N2, X_H2O, p0_Pa, gas_meta

    if mode == 'combustion':
        from combustion import run_combustion, print_combustion_summary
        fuel      = gas_cfg['fuel']
        phi       = float(gas_cfg['phi'])
        T_preheat = float(gas_cfg.get('T_preheat_K', 300.0))
        mechanism = gas_cfg.get('mechanism', 'gri30.yaml')
        T0, X_CO2, X_N2, X_H2O, X_full, X_other, Y_fuel, Y_oxidizer = run_combustion(
            fuel, phi, p0_Pa, T_preheat, mechanism)
        print_combustion_summary(fuel, phi, gas_cfg['p0_atm'], T0,
                                 X_CO2, X_N2, X_H2O, X_full, X_other)
        gas_meta = {'mode': 'combustion', 'fuel': fuel,
                    'Y_fuel': Y_fuel, 'Y_oxidizer': Y_oxidizer}
        return T0, X_CO2, X_N2, X_H2O, p0_Pa, gas_meta

    raise ValueError(f"Unknown [gas] mode {mode!r}. Use 'direct' or 'combustion'.")


# ---------------------------------------------------------------------------
# Duct and result merging
# ---------------------------------------------------------------------------

def solve_duct(nozzle_res, X_CO2, X_N2, X_H2O, L_duct, n_points=300):
    """Constant-area supersonic duct appended to the nozzle exit."""
    gp     = nozzle_res['gp']
    A_duct = float(nozzle_res['area'][-1])
    rhs    = make_rhs(lambda x: A_duct, lambda x: 0.0, gp, X_CO2, X_N2, X_H2O)

    x0    = float(nozzle_res['x'][-1])
    y0    = [float(nozzle_res[k][-1]) for k in ('rho', 'u', 'T', 'ev_I', 'ev_II')]
    t_ev  = np.linspace(x0, x0 + L_duct, n_points)

    sol = solve_ivp(rhs, [x0, x0 + L_duct], y0,
                    method='Radau', t_eval=t_ev,
                    rtol=1e-3, atol=[1e-5, 1e-1, 1e-1, 1e1, 1e1])
    if not sol.success:
        raise RuntimeError(f'Duct integration failed: {sol.message}')

    T_d, rho_d, u_d = sol.y[2], sol.y[0], sol.y[1]
    return {
        'x':        sol.t,
        'rho':      rho_d,
        'u':        u_d,
        'T':        T_d,
        'ev_I':     sol.y[3],
        'ev_II':    sol.y[4],
        'p':        rho_d * gp['R_mix'] * T_d,
        'M':        u_d / np.sqrt(gp['gamma_f'] * gp['R_mix'] * T_d),
        'area':     np.full(len(sol.t), A_duct),
        'ev_I_eq':  np.array([ev_I_eq(T, gp['Y_CO2'], gp['R_CO2']) for T in T_d]),
        'ev_II_eq': np.array([ev_II_eq(T, gp['Y_CO2'], gp['Y_N2'],
                                        gp['R_CO2'], gp['R_N2']) for T in T_d]),
        'gp':       gp,
        'A_throat': nozzle_res['A_throat'],
    }


def merge_results(nozzle_res, duct_res):
    """Concatenate nozzle and duct dicts; tag nozzle-exit x for plotting."""
    keys = ['x', 'rho', 'u', 'T', 'ev_I', 'ev_II',
            'p', 'M', 'area', 'ev_I_eq', 'ev_II_eq']
    merged = {k: np.concatenate([nozzle_res[k], duct_res[k]]) for k in keys}
    for k in ('gp', 'A_throat', 'L_c', 'L_d', 'Da_sub', 'x_sub', 'x_ne'):
        merged[k] = nozzle_res.get(k)
    merged['x_nozzle_exit'] = float(nozzle_res['x'][-1])
    return merged


# ---------------------------------------------------------------------------
# Laser metrics and reporting
# ---------------------------------------------------------------------------

def compute_laser_metrics(results):
    """Compute engineering laser figures of merit from solver output."""
    gp = results['gp']
    x  = results['x']

    T_vI, T_vII = compute_vib_temperatures(results)

    with np.errstate(invalid='ignore', over='ignore'):
        a = np.exp(-THETA_V1 / np.where(np.isfinite(T_vI)  & (T_vI  > 0), T_vI,  1.0))
        c = np.exp(-THETA_V3 / np.where(np.isfinite(T_vII) & (T_vII > 0), T_vII, 1.0))
        R = np.where(np.isfinite(T_vI) & np.isfinite(T_vII) & (a > 0), c / a, np.nan)

    T_vII_thresh = np.where(np.isfinite(T_vI), T_vI * (THETA_V3 / THETA_V1), np.nan)
    ev_II_thresh = np.array([
        ev_II_eq(max(float(Tv), 1.0), gp['Y_CO2'], gp['Y_N2'],
                 gp['R_CO2'], gp['R_N2'])
        if np.isfinite(Tv) else np.nan
        for Tv in T_vII_thresh
    ])
    E_laser = np.where(
        np.isfinite(ev_II_thresh),
        np.maximum(0.0, results['ev_II'] - ev_II_thresh) * ETA_Q,
        np.nan,
    )

    inv_mask = np.where(np.isfinite(R), R > 1.0, False)
    return {
        'R_max':        float(np.nanmax(R))    if np.any(np.isfinite(R))   else 0.0,
        'x_inv_onset':  float(x[inv_mask][0]) if inv_mask.any()            else None,
        'E_laser_exit': float(E_laser[-1])    if np.isfinite(E_laser[-1]) else 0.0,
        'T_vI_exit':    float(T_vI[-1])       if np.isfinite(T_vI[-1])    else float('nan'),
        'T_vII_exit':   float(T_vII[-1])      if np.isfinite(T_vII[-1])   else float('nan'),
    }


def print_run_summary(results, metrics, gas_meta, x_nozzle_exit=None):
    x, M   = results['x'], results['M']
    gp     = results['gp']
    has_duct = x_nozzle_exit is not None

    print('\n' + '=' * 62)
    print('LASER PERFORMANCE SUMMARY')
    if has_duct:
        i = np.searchsorted(x, x_nozzle_exit)
        print(f'  Nozzle exit:  x = {x_nozzle_exit*100:.1f} cm,  M = {M[i]:.2f}')
        print(f'  Duct end:     x = {x[-1]*100:.1f} cm,  M = {M[-1]:.2f}')
    else:
        print(f'  Nozzle exit:  x = {x[-1]*100:.1f} cm,  M = {M[-1]:.2f}')

    p_exit_atm = results['p'][-1] / 101325.0
    print(f'  Exit pressure  = {p_exit_atm:.4f} atm  ({results["p"][-1]:.1f} Pa)')

    print(f'  End T (tr-rot) = {results["T"][-1]:.0f} K')
    print(f'  End T_vI       = {metrics["T_vI_exit"]:.0f} K  (CO₂ ν₁+ν₂)')
    print(f'  End T_vII      = {metrics["T_vII_exit"]:.0f} K  (CO₂ ν₃ + N₂)')

    if metrics['x_inv_onset'] is not None:
        onset = metrics['x_inv_onset']
        zone  = 'duct' if has_duct and onset > x_nozzle_exit else 'nozzle'
        print(f'  Inversion onset:  x = {onset*100:.1f} cm  [{zone}]')
        print(f'  Peak R_max        = {metrics["R_max"]:.2f}')
        print(f'  Inversion length  = {(x[-1] - onset)*100:.1f} cm')
    else:
        print('  *** No population inversion achieved ***')

    print(f'  Available laser energy = {metrics["E_laser_exit"]/1e3:.3f} kJ/kg')

    seg = results['rho'] * results['u'] * results['area']
    if has_duct:
        seg_nozzle = seg[x <= x_nozzle_exit]
    else:
        seg_nozzle = seg
    mdot = float(seg_nozzle.mean())
    print(f'  Mass-flow error  = {(seg_nozzle.max()-seg_nozzle.min())/seg_nozzle.mean():.2e}')

    print(f'  Total mass flow  = {mdot*1e3:.4f} g/s')
    if gas_meta['mode'] == 'direct':
        print(f'  Mass flow breakdown (direct):')
        print(f'    CO₂  = {gp["Y_CO2"] * mdot * 1e3:.4f} g/s')
        print(f'    N₂   = {gp["Y_N2"]  * mdot * 1e3:.4f} g/s')
        print(f'    H₂O  = {gp["Y_H2O"] * mdot * 1e3:.4f} g/s')
    else:
        fuel_name = gas_meta['fuel']
        Y_fuel    = gas_meta['Y_fuel']
        Y_ox      = gas_meta['Y_oxidizer']
        print(f'  Mass flow breakdown (combustion):')
        print(f'    Fuel ({fuel_name}) = {Y_fuel * mdot * 1e3:.4f} g/s')
        print(f'    Oxidizer (air)     = {Y_ox   * mdot * 1e3:.4f} g/s')
    print('=' * 62)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    if len(sys.argv) < 2:
        print(f'Usage: python {sys.argv[0]} <config.toml>')
        sys.exit(1)

    cfg   = load_config(sys.argv[1])
    title = cfg.get('run', {}).get('title', sys.argv[1])
    print(f'\n{"=" * 62}\n{title}\n{"=" * 62}')

    # 1. Gas initial conditions
    T0, X_CO2, X_N2, X_H2O, p0_Pa, gas_meta = resolve_gas(cfg['gas'])

    # 2. Nozzle geometry
    nz            = cfg['nozzle']
    throat_width  = float(nz['throat_width_m'])
    throat_height = float(nz['throat_height_m'])
    A_throat      = throat_width * throat_height
    AR_exit       = float(nz['area_ratio_exit'])
    AR_inlet      = float(nz.get('area_ratio_inlet', 3.0))
    half_angle    = float(nz['half_angle_deg'])

    area_fn, darea_dx_fn, L_c, L_d = make_wedge_nozzle(
        throat_width, throat_height, half_angle, AR_exit,
        area_ratio_inlet=AR_inlet,
    )
    h_exit = throat_height * AR_exit
    print(f'\nNozzle geometry:')
    print(f'  Throat: {throat_height*1e3:.1f} mm × {throat_width*1e3:.1f} mm'
          f'  (A* = {A_throat*1e6:.1f} mm²)')
    print(f'  Exit:   {h_exit*1e3:.1f} mm × {throat_width*1e3:.1f} mm'
          f'  (A/A* = {AR_exit:.1f})')
    print(f'  L_c = {L_c*100:.2f} cm,  L_d = {L_d*100:.2f} cm,  angle = {half_angle}°')

    # 3. Nozzle solve
    sv = cfg.get('solver', {})
    print('\nSolving nozzle flow ...')
    results = solve_nozzle(
        X_CO2, X_N2, X_H2O, T0, p0_Pa,
        A_throat, L_c, L_d, area_fn, darea_dx_fn,
        n_points      = int(sv.get('n_points',      500)),
        x_offset_frac = float(sv.get('x_offset_frac', 0.01)),
        Da_threshold  = float(sv.get('Da_threshold',  1e-12)),
    )

    # 4. Optional downstream duct
    x_nozzle_exit = None
    duct_cfg = cfg.get('duct', {})
    L_duct   = float(duct_cfg.get('length_m', 0.0))
    if L_duct > 0:
        duct_n = int(duct_cfg.get('n_points', 300))
        print(f'Solving straight duct (L = {L_duct*100:.0f} cm) ...')
        duct_res      = solve_duct(results, X_CO2, X_N2, X_H2O, L_duct, duct_n)
        x_nozzle_exit = float(results['x'][-1])
        results       = merge_results(results, duct_res)

    # 5. Report and plot
    metrics = compute_laser_metrics(results)
    print_run_summary(results, metrics, gas_meta, x_nozzle_exit=x_nozzle_exit)
    plot_results(results)


if __name__ == '__main__':
    main()
