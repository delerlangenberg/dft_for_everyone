"""
Part IV Companion Script: Catalysis CHE Staircase, Battery Convex Hull & Voltage,
and 2D Exfoliation Energy Calculator
================================================================================
Demonstrates three flagship domain calculations from Chapters 10, 12, and 13:
1. Chapter 10 (Electrocatalysis): Computing 4-step OER free energies at U = 0 V
   and U = 1.23 V vs. RHE, limiting potential U_L, and overpotential eta_OER.
2. Chapter 12 (Batteries): Finding the lower Convex Hull of Li_xCoO2 formation
   energies and extracting the open-circuit voltage step profile V(x).
3. Chapter 13 (2D Materials): Computing exfoliation energy in meV/atom and meV/Å².
"""

import numpy as np


def demo_oer_che_overpotential():
    print("=== 1. Electrocatalysis: OER Free Energy Staircase & Overpotential ===")
    # Free energies (eV) relative to clean slab (*) + 2 H2O(l) at U = 0 V vs. RHE
    # Computed via CHE: G(*OH), G(*O), G(*OOH), and thermodynamic O2 limit (4.92 eV)
    g_steps_u0 = [0.00, 1.05, 2.58, 3.95, 4.92]
    labels = ["* + 2H2O", "*OH", "*O", "*OOH", "* + O2"]

    dg_u0 = [g_steps_u0[i + 1] - g_steps_u0[i] for i in range(4)]
    u_eq = 1.23
    dg_u123 = [dg - u_eq for dg in dg_u0]

    max_step = max(dg_u0)
    limiting_idx = dg_u0.index(max_step)
    eta_oer = max_step - u_eq

    for i, (dg0, dg123) in enumerate(zip(dg_u0, dg_u123)):
        print(
            f"  Step {i+1} ({labels[i]:>8s} -> {labels[i+1]:<8s}): "
            f"ΔG(0 V) = +{dg0:.2f} eV | ΔG(1.23 V) = {dg123:+.2f} eV"
        )
    print(f"Potential-determining step : Step {limiting_idx+1} ({labels[limiting_idx]} -> {labels[limiting_idx+1]})")
    print(f"Limiting potential U_L     : {max_step:.2f} V vs. RHE")
    print(f"Theoretical overpotential η: {eta_oer:.2f} V\n")


def demo_battery_convex_hull_voltage():
    print("=== 2. Batteries: Lithiation Convex Hull & Voltage Profile V(x) ===")
    # Sample DFT+U + D3 energies (eV per CoO2 formula unit) across Li_xCoO2
    # Plus metallic bcc Li reference energy E(Li_bcc) = -1.905 eV/atom
    e_li_metal = -1.905
    data = [
        # (x_Li, E_total_per_formula_unit_eV)
        (0.00, -18.420),
        (0.25, -19.890),  # Slightly unstable vs 0.0 and 0.5 tie-line -> phase separates!
        (0.50, -21.435),  # Stable ordered Li_0.5CoO2 hull vertex!
        (0.75, -22.885),  # Stable hull vertex
        (1.00, -24.310),
    ]

    x_vals = np.array([d[0] for d in data])
    e_vals = np.array([d[1] for d in data])
    e_form = e_vals - (1.0 - x_vals) * e_vals[0] - x_vals * e_vals[-1]

    # Simple 1D lower convex hull finder across sorted x in [0, 1]
    hull_indices = [0]
    for i in range(1, len(x_vals)):
        while len(hull_indices) >= 2:
            i1, i2 = hull_indices[-2], hull_indices[-1]
            slope_prev = (e_form[i2] - e_form[i1]) / (x_vals[i2] - x_vals[i1])
            slope_curr = (e_form[i] - e_form[i2]) / (x_vals[i] - x_vals[i2])
            if slope_curr <= slope_prev + 1e-9:
                hull_indices.pop()
            else:
                break
        hull_indices.append(i)

    print("Convex-hull stable compositions x:", [float(x_vals[i]) for i in hull_indices])
    for k in range(len(hull_indices) - 1):
        i1, i2 = hull_indices[k], hull_indices[k + 1]
        dx = x_vals[i2] - x_vals[i1]
        voltage = -(e_vals[i2] - e_vals[i1] - dx * e_li_metal) / dx
        print(f"  Plateau x = {x_vals[i1]:.2f} -> {x_vals[i2]:.2f}  |  Open-Circuit Voltage = {voltage:.2f} V")
    print()


def demo_2d_exfoliation_energy():
    print("=== 3. 2D Materials: Monolayer MoS2 Exfoliation Energy ===")
    # 2H-MoS2 bulk cell contains 2 trilayers (6 atoms); monolayer contains 1 trilayer (3 atoms)
    a_mos2 = 3.162  # Å (PBE+D3 relaxed in-plane lattice constant)
    area_hex = (np.sqrt(3.0) / 2.0) * (a_mos2 ** 2)  # Å²

    e_bulk_6atoms = -43.9184     # eV (2 layers, 6 atoms)
    e_mono_3atoms = -21.7765     # eV (1 layer, 3 atoms)

    de_per_layer_ev = e_mono_3atoms - (e_bulk_6atoms / 2.0)
    e_exf_mev_a2 = (de_per_layer_ev * 1000.0) / area_hex
    e_exf_mev_atom = (de_per_layer_ev * 1000.0) / 3.0
    e_exf_jm2 = e_exf_mev_a2 * 0.0160218

    print(f"Hexagonal unit-cell area A : {area_hex:.2f} Å²")
    print(f"Exfoliation energy         : {e_exf_mev_atom:.1f} meV/atom")
    print(f"Exfoliation energy / area  : {e_exf_mev_a2:.1f} meV/Å² ({e_exf_jm2:.3f} J/m²) [< 30 meV/Å²: easily peelable!]")


if __name__ == "__main__":
    demo_oer_che_overpotential()
    demo_battery_convex_hull_voltage()
    demo_2d_exfoliation_energy()
