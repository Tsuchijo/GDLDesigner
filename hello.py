"""
Demo: Quasi-1D nozzle flow — planar wedge nozzle with quadratic throat blend.

Conditions:
  Gas mixture : X_CO2 = 0.10,  X_N2 = 0.89,  X_H2O = 0.01
  Stagnation  : T0 = 1500 K,   p0 = 10 atm
  Nozzle      : A_e/A* = 23.69,  A_0/A* ≈ 4.5,  half-angle = 15 deg
                quadratic area near throat (C1), linear area beyond
"""

import numpy as np
from solver import make_wedge_nozzle, solve_nozzle, plot_results


def main():
    # Gas mixture mole fractions
    X_CO2 = 0.09
    X_N2  = 0.9
    X_H2O = 0.01

    # Stagnation conditions
    T0 = 2300.0          # [K]
    p0 = 10 * 101325.0   # 10 atm → [Pa]

    # Nozzle geometry
    A_throat        = 1.0e-4   # [m^2]  (1 cm^2 throat)
    area_ratio_exit = 23.69    # A_exit / A_throat
    area_ratio_inlet = 3     # A_inlet / A_throat  (short converging section)
    half_angle_deg  = 15.0     # [deg]

    area_fn, darea_dx_fn, L_c, L_d = make_wedge_nozzle(
        A_throat, area_ratio_exit, half_angle_deg,
        area_ratio_inlet=area_ratio_inlet,
    )

    print(f"Converging length  L_c = {L_c*100:.2f} cm  "
          f"(inlet A/A* = {area_fn(-L_c)/A_throat:.3f})")
    print(f"Diverging  length  L_d = {L_d*100:.2f} cm  "
          f"(exit  A/A* = {area_fn( L_d)/A_throat:.3f})")

    print("Solving nozzle flow...")
    results = solve_nozzle(
        X_CO2, X_N2, X_H2O,
        T0, p0,
        A_throat, L_c, L_d, area_fn, darea_dx_fn,
        n_points=500,x_offset_frac=0.01,Da_threshold=1e-12
    )

    # Report non-equilibrium onset location
    x_ne = results['x_ne']
    if x_ne is not None:
        print(f"Non-equilibrium onset (Da > 0.1) at x_ne = {x_ne*100:.2f} cm "
              f"(throat at x = 0)")
    else:
        print("Subsonic section: fully equilibrated (Da < 0.1 everywhere)")

    # Quick sanity checks
    x   = results['x']
    M   = results['M']
    rho = results['rho']
    u   = results['u']
    A   = results['area']

    mdot = rho * u * A
    mdot_variation = (mdot.max() - mdot.min()) / mdot.mean()
    print(f"Mass flow rate variation: {mdot_variation:.2e}  (should be << 1)")

    i_sub = np.argmin(np.abs(x - x[x < 0].max()))
    i_sup = np.argmin(np.abs(x - x[x > 0].min()))
    print(f"Mach just before throat (x = {x[i_sub]*100:.2f} cm):  M = {M[i_sub]:.4f}")
    print(f"Mach just after  throat (x = {x[i_sup]*100:.2f} cm):  M = {M[i_sup]:.4f}")
    print(f"Mach at exit  (x = {x[-1]*100:.2f} cm):  M = {M[-1]:.4f}")
    print(f"Mach at inlet (x = {x[0]*100:.2f} cm):   M = {M[0]:.4f}")

    plot_results(results)


if __name__ == "__main__":
    main()
