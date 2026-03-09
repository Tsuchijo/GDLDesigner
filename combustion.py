"""
combustion.py
=============
Cantera-based adiabatic combustion helper for GDL simulations.

Computes equilibrium flame products at constant enthalpy and pressure (HP),
returning the three species the nozzle solver needs (CO2, N2, H2O) together
with the full Cantera product composition for reporting.
"""

import cantera as ct


def run_combustion(fuel: str, phi: float, p0_Pa: float,
                   T_preheat: float = 300.0,
                   mechanism: str = 'gri30.yaml'):
    """
    Run adiabatic constant-pressure equilibrium combustion.

    Parameters
    ----------
    fuel      : Cantera fuel string, e.g. 'CH4', 'C3H8', 'C2H6'
    phi       : equivalence ratio
    p0_Pa     : pressure [Pa]
    T_preheat : unburnt mixture temperature [K]
    mechanism : Cantera mechanism file (default: GRI-Mech 3.0)

    Returns
    -------
    T0        : adiabatic flame temperature [K]
    X_CO2, X_N2, X_H2O : mole fractions renormalized so their sum = 1
    X_full    : full product mole-fraction dict from Cantera
    X_other   : mole fraction of unmodelled species (CO, O2, H2, ...)
    Y_fuel    : fuel mass fraction in the unburnt reactant mixture
    Y_oxidizer: oxidizer (air) mass fraction in the unburnt reactant mixture
    """
    gas = ct.Solution(mechanism)
    gas.set_equivalence_ratio(phi, fuel, {'O2': 1.0, 'N2': 3.76})
    gas.TP = T_preheat, p0_Pa
    Y_fuel     = float(gas.mass_fraction_dict().get(fuel, 0.0))
    Y_oxidizer = 1.0 - Y_fuel
    gas.equilibrate('HP')   # adiabatic, constant-pressure

    X_full    = gas.mole_fraction_dict()
    X_CO2_raw = X_full.get('CO2', 0.0)
    X_N2_raw  = X_full.get('N2',  0.0)
    X_H2O_raw = X_full.get('H2O', 0.0)

    X_sum   = X_CO2_raw + X_N2_raw + X_H2O_raw
    X_other = 1.0 - X_sum

    if X_sum < 1e-10:
        raise ValueError('CO2 + N2 + H2O mole fractions are effectively zero.')

    return (
        gas.T,
        X_CO2_raw / X_sum,
        X_N2_raw  / X_sum,
        X_H2O_raw / X_sum,
        X_full,
        X_other,
        Y_fuel,
        Y_oxidizer,
    )


def print_combustion_summary(fuel, phi, p0_atm, T0,
                             X_CO2, X_N2, X_H2O, X_full, X_other):
    print('=' * 62)
    print(f'COMBUSTION:  {fuel},  φ = {phi:.2f},  p0 = {p0_atm:.1f} atm')
    print(f'  Adiabatic flame temperature  T0 = {T0:.1f} K')
    print('  Product composition (top species by mole fraction):')
    for sp, xf in sorted(X_full.items(), key=lambda kv: -kv[1]):
        if xf > 5e-4:
            print(f'    {sp:12s}  {xf:.4f}')
    print(f'  Modelled (CO2+N2+H2O): {(1 - X_other) * 100:.1f}% of mixture')
    if X_other > 0.05:
        print(f'  *** WARNING: {X_other * 100:.1f}% unmodelled — '
              f'results may be less accurate ***')
    print(f'  Renormalized for solver:')
    print(f'    X_CO2 = {X_CO2:.4f}   X_N2 = {X_N2:.4f}   X_H2O = {X_H2O:.4f}')
    print('=' * 62)
