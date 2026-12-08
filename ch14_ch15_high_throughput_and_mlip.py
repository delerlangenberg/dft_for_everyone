"""
Chapters 14 & 15 Companion Script: Automated Catalyst Slab Library, Portable
ase.db Database Storage, and Two-Stage Pre-Relax -> DFT Input Pipeline
===============================================================================
Demonstrates two modern Part V workflows that run out-of-the-box with ASE:
1. Chapter 14: Generating an L1_2 Pt3M(111) alloy catalyst library with bottom
   layers automatically frozen via FixAtoms, storing structures and metadata
   in a single queryable SQLite database ('outputs/alloy_screening.db').
2. Chapter 15: Running a fast pre-relaxation pipeline (using an MLIP such as
   mace_mp if installed, or ASE's built-in EMT potential for instant offline
   testing) before exporting the pre-converged geometry to Quantum ESPRESSO!
"""

import os
import numpy as np
from ase.build import fcc111, add_adsorbate
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms
from ase.db import connect
from ase.io.espresso import write_espresso_in
from ase.optimize import BFGS


def build_alloy_slab_database():
    print("=== 1. Automated Pt3M(111) Catalyst Library + ase.db Storage ===")
    os.makedirs("outputs", exist_ok=True)
    db_path = "outputs/alloy_screening.db"
    if os.path.exists(db_path):
        os.remove(db_path)

    db = connect(db_path)
    alloys = {"Pt": 3.92, "Pt3Ni": 3.84, "Pt3Co": 3.85, "Pt3Cu": 3.88}

    for name, a_lat in alloys.items():
        slab = fcc111("Pt", size=(2, 2, 4), a=a_lat, vacuum=7.5)
        if name != "Pt":
            dopant = name.replace("Pt3", "")
            # Substitute 25% of sites in each layer for L1_2 stoichiometry
            for idx in range(0, len(slab), 4):
                slab[idx].symbol = dopant

        # Freeze bottom two atomic layers (tags 3 and 4)
        slab.set_constraint(FixAtoms(mask=[atom.tag >= 3 for atom in slab]))

        # Add *H adsorbate on the 3-fold fcc hollow site
        slab_h = slab.copy()
        add_adsorbate(slab_h, "H", height=1.05, position="fcc")

        db.write(
            slab_h,
            alloy=name,
            facet="111",
            adsorbate="H",
            site="fcc",
            a_lat_A=a_lat,
            frozen_atoms=sum(atom.tag >= 3 for atom in slab_h),
        )

    print(f"Saved {len(db)} constrained slab+adsorbate models to '{db_path}':")
    for row in db.select():
        print(
            f"  ID {row.id}: {row.alloy:<6s} | Formula: {row.formula:<10s} | "
            f"a = {row.a_lat_A:.2f} Å | Frozen bottom atoms: {row.frozen_atoms}"
        )
    print()


def get_fast_prerelax_calculator():
    """Use MACE-MP universal MLIP if installed; otherwise fall back to fast ASE EMT."""
    try:
        from mace.calculators import mace_mp  # type: ignore
        print("Loaded universal MACE-MP machine-learned potential!")
        return mace_mp(model="small", dispersion=True, default_dtype="float64"), "MACE-MP"
    except ImportError:
        print("mace-torch not installed in current env; demonstrating pre-relax loop with ASE EMT.")
        return EMT(), "EMT-surrogate"


def demo_two_stage_prerelax_to_dft():
    print("=== 2. Two-Stage Fast Pre-Relaxation -> DFT Input Export ===")
    os.makedirs("outputs", exist_ok=True)

    # Start with *O placed artificially high (2.40 Å) above Pt(111) fcc hollow
    slab = fcc111("Pt", size=(2, 2, 4), a=3.92, vacuum=7.5)
    slab.set_constraint(FixAtoms(mask=[atom.tag >= 3 for atom in slab]))
    add_adsorbate(slab, "O", height=2.40, position="fcc")

    z_initial = slab[-1].position[2] - np.mean([a.position[2] for a in slab if a.tag == 1])

    calc, calc_name = get_fast_prerelax_calculator()
    slab.calc = calc
    opt = BFGS(slab, logfile=None)
    opt.run(fmax=0.02, steps=60)

    z_prerelaxed = slab[-1].position[2] - np.mean([a.position[2] for a in slab if a.tag == 1])
    print(
        f"Pre-relaxer ({calc_name}) converged in {opt.nsteps} steps! "
        f"Adsorbate height shifted: {z_initial:.2f} Å -> {z_prerelaxed:.2f} Å"
    )

    # Export pre-converged coordinates straight to Quantum ESPRESSO for 3-5 step DFT polish
    qe_settings = {
        "control": {"calculation": "relax", "prefix": "pt111_O_polish", "pseudo_dir": "./pseudo"},
        "system": {
            "ecutwfc": 55.0,
            "ecutrho": 440.0,
            "input_dft": "RPBE",
            "vdw_corr": "dft-d3",
            "dftd3_version": 4,
            "occupations": "smearing",
            "smearing": "mv",
            "degauss": 0.01,
        },
        "electrons": {"conv_thr": 1.0e-7, "mixing_beta": 0.2},
    }
    out_qe = "outputs/pw_pt111_O_from_prerelax.in"
    with open(out_qe, "w", encoding="utf-8") as f:
        write_espresso_in(
            f,
            slab,
            input_data=qe_settings,
            pseudopotentials={"Pt": "pt_pbe_v1.4.uspp.F.UPF", "O": "O.pbe-n-kjpaw_psl.0.1.UPF"},
            kpts=(4, 4, 1),
        )
    print(f"Exported pre-relaxed structure with FixAtoms constraints to '{out_qe}'.")


if __name__ == "__main__":
    build_alloy_slab_database()
    demo_two_stage_prerelax_to_dft()
