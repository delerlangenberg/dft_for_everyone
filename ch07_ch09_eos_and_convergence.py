"""
Chapters 7 to 9 Companion Script: Birch-Murnaghan EOS, Vibrational Free Energy,
and Automated Convergence Threshold Detection
===============================================================================
Demonstrates three core Part III Engine Room workflows in pure Python/ASE:
1. Fitting E(V) data to a Birch-Murnaghan Equation of State to get a_0 and B_0 (GPa).
2. Computing Zero-Point Energy (ZPE) and 298.15 K Gibbs free-energy corrections
   for a surface adsorbate from vibrational wavenumbers (cm^-1).
3. Detecting the lowest cutoff energy converged within 1.0 meV/atom.
"""

import numpy as np
from ase.build import bulk
from ase.eos import EquationOfState
from ase.thermochemistry import HarmonicThermo
from ase.units import GPa, invcm


def demo_birch_murnaghan_eos():
    print("=== 1. Birch-Murnaghan Equation of State Fit (Diamond Silicon) ===")
    # 7 strained primitive 2-atom Silicon cells spanning -6% to +6% around a = 5.43 Å
    lattice_guesses = np.linspace(5.32, 5.54, 7)
    volumes = []
    for a in lattice_guesses:
        si = bulk("Si", crystalstructure="diamond", a=a)
        volumes.append(si.get_volume())
    volumes = np.array(volumes)

    # Sample PBEsol single-point DFT total energies (eV) for the 2-atom primitive cell
    energies = np.array([
        -215.4612, -215.5354, -215.5768, -215.5895, -215.5759, -215.5396, -215.4839
    ])

    eos = EquationOfState(volumes, energies, eos="birchmurnaghan")
    v0, e0, B = eos.fit()

    # For primitive FCC/diamond 2-atom cell, V_primitive = a_0^3 / 4
    a0 = (4.0 * v0) ** (1.0 / 3.0)
    B_gpa = B / GPa

    print(f"Equilibrium primitive volume V_0 : {v0:.3f} Å³")
    print(f"Equilibrium lattice constant a_0 : {a0:.4f} Å   (Expt XRD: 5.431 Å)")
    print(f"Minimum total energy E_0         : {e0:.4f} eV")
    print(f"Isothermal bulk modulus B_0      : {B_gpa:.1f} GPa (Expt: ~99 GPa)\n")


def demo_adsorbate_free_energy():
    print("=== 2. Adsorbate ZPE & Room-Temperature Free Energy (*CO on Pt(111)) ===")
    # Six harmonic vibrational modes (cm^-1) of adsorbed *CO on a frozen Pt slab:
    # C-O stretch (~2060), Pt-C stretch (~470), two frustrated rotations, two translations
    wavenumbers_cm1 = [2065.0, 472.0, 385.0, 382.0, 68.0, 65.0]
    vib_energies_ev = [wn * invcm for wn in wavenumbers_cm1]

    thermo = HarmonicThermo(vib_energies=vib_energies_ev, potentialenergy=-1.58)
    zpe = thermo.get_ZPE_correction()
    g_298 = thermo.get_helmholtz_energy(temperature=298.15, verbose=False)

    print(f"Raw 0 K DFT adsorption energy E_ads : -1.580 eV")
    print(f"Zero-Point Energy correction (ZPE)  : +{zpe:.3f} eV")
    print(f"298.15 K Free Energy G_ads(298 K)   : {g_298:.3f} eV\n")


def demo_cutoff_convergence_picker(tol_mev_per_atom=1.0):
    print("=== 3. Automated Plane-Wave Cutoff Convergence Check ===")
    cutoffs_ry = [30, 40, 50, 55, 60, 70, 80]
    # Sample adsorption energy difference E_ads (eV) normalized per active atom
    rel_energies_ev = [-1.4920, -1.5640, -1.5785, -1.5798, -1.5802, -1.5804, -1.5805]

    ref = rel_energies_ev[-1]
    for ecut, val in zip(cutoffs_ry, rel_energies_ev):
        err_mev = abs(val - ref) * 1000.0
        status = "CONVERGED" if err_mev <= tol_mev_per_atom else "too coarse"
        print(f"  ecutwfc = {ecut:2d} Ry  |  E_ads = {val:.4f} eV  |  |Δ| = {err_mev:5.2f} meV  [{status}]")


if __name__ == "__main__":
    demo_birch_murnaghan_eos()
    demo_adsorbate_free_energy()
    demo_cutoff_convergence_picker()
