"""
Chapter 6 Companion Script: Automatic k-Points, Cutoffs, and QE Input Generation
=================================================================================
Demonstrates how Part II concepts (functional choice, plane-wave cutoff dictated
by the stiffest element, and inverse k-point scaling with 1 along vacuum axes)
translate directly into reproducible Quantum ESPRESSO input files via ASE.
"""

import os
import numpy as np
from ase.build import bulk, fcc111, add_adsorbate
from ase.io.espresso import write_espresso_in

# Sample SSSP Efficiency recommended cutoffs (in Ry): (ecutwfc, ecutrho)
SSSP_EFFICIENCY_CUTOFFS = {
    "Si": (30.0, 240.0),
    "Pt": (45.0, 360.0),
    "C":  (45.0, 360.0),
    "O":  (55.0, 440.0),  # Stiff 2p shell dictates slab+CO cutoff!
}

PSEUDOPOTENTIALS = {
    "Si": "Si.pbe-n-rrkjus_psl.1.0.0.UPF",
    "Pt": "pt_pbe_v1.4.uspp.F.UPF",
    "C":  "C.pbe-n-kjpaw_psl.1.0.0.UPF",
    "O":  "O.pbe-n-kjpaw_psl.0.1.UPF",
}


def suggest_cutoffs(atoms):
    """Return the maximum (ecutwfc, ecutrho) required among all elements present."""
    present = set(atoms.get_chemical_symbols())
    ecutwfc = max(SSSP_EFFICIENCY_CUTOFFS[el][0] for el in present)
    ecutrho = max(SSSP_EFFICIENCY_CUTOFFS[el][1] for el in present)
    return ecutwfc, ecutrho


def suggest_kpoints(atoms, target_kspacing=0.04, slab_vacuum_axis=None):
    """
    Compute balanced Monkhorst-Pack integers from reciprocal vector norms:
    N_i = ceil(|b_i| / target_kspacing), where b_i includes the 1/(2*pi) convention
    returned by ASE's cell.reciprocal(). Here target_kspacing is in Å^-1 (without 2*pi),
    so ~0.04 Å^-1 corresponds to N * L ~ 25 Å for insulators and ~0.025 Å^-1 (~40 Å) for metals.
    """
    recip_lengths = np.linalg.norm(atoms.cell.reciprocal(), axis=1)
    kpts = [max(1, int(np.ceil(b_len / target_kspacing))) for b_len in recip_lengths]
    if slab_vacuum_axis is not None:
        kpts[slab_vacuum_axis] = 1
    return tuple(kpts)


def build_and_export_examples():
    os.makedirs("outputs", exist_ok=True)

    # Example 1: Bulk Silicon (Semiconductor, PBEsol)
    si = bulk("Si", crystalstructure="diamond", a=5.43)
    wfc_si, rho_si = suggest_cutoffs(si)
    kpts_si = suggest_kpoints(si, target_kspacing=0.04)

    qe_si_input = {
        "control": {"calculation": "scf", "prefix": "si_bulk", "pseudo_dir": "./pseudo"},
        "system": {
            "ecutwfc": wfc_si,
            "ecutrho": rho_si,
            "input_dft": "PBEsol",
            "occupations": "fixed",
        },
        "electrons": {"conv_thr": 1.0e-8, "mixing_beta": 0.7},
    }
    with open("outputs/pw_si_bulk.in", "w", encoding="utf-8") as f:
        write_espresso_in(
            f, si, input_data=qe_si_input,
            pseudopotentials={"Si": PSEUDOPOTENTIALS["Si"]}, kpts=kpts_si
        )

    print(f"[Bulk Si] Elements: {set(si.symbols)} | Cutoffs: {wfc_si}/{rho_si} Ry | k-grid: {kpts_si}")

    # Example 2: CO on Pt(111) Catalyst Slab (Metal surface + adsorbate, RPBE + D3)
    slab = fcc111("Pt", size=(2, 2, 4), a=3.92, vacuum=7.5)  # 7.5 Å top + 7.5 Å bottom = 15 Å vacuum
    add_adsorbate(slab, "C", height=1.85, position="ontop")
    add_adsorbate(slab, "O", height=3.00, position="ontop")

    wfc_slab, rho_slab = suggest_cutoffs(slab)
    kpts_slab = suggest_kpoints(slab, target_kspacing=0.025, slab_vacuum_axis=2)

    qe_slab_input = {
        "control": {"calculation": "relax", "prefix": "pt111_co", "pseudo_dir": "./pseudo"},
        "system": {
            "ecutwfc": wfc_slab,
            "ecutrho": rho_slab,
            "input_dft": "RPBE",
            "vdw_corr": "dft-d3",
            "dftd3_version": 4,        # D3(BJ) damping
            "occupations": "smearing",
            "smearing": "mv",          # Marzari-Vanderbilt cold smearing for metals
            "degauss": 0.01,           # ~0.14 eV smearing width
        },
        "electrons": {"conv_thr": 1.0e-7, "mixing_beta": 0.2},  # Gentle mixing prevents slab sloshing
    }
    slab_pseudos = {el: PSEUDOPOTENTIALS[el] for el in set(slab.symbols)}
    with open("outputs/pw_pt111_co_relax.in", "w", encoding="utf-8") as f:
        write_espresso_in(
            f, slab, input_data=qe_slab_input,
            pseudopotentials=slab_pseudos, kpts=kpts_slab
        )

    print(f"[CO/Pt(111)] Elements: {set(slab.symbols)} | Cutoffs: {wfc_slab}/{rho_slab} Ry | k-grid: {kpts_slab}")
    print("Generated 'outputs/pw_si_bulk.in' and 'outputs/pw_pt111_co_relax.in'.")


if __name__ == "__main__":
    build_and_export_examples()
