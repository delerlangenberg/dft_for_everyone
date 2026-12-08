"""
Chapter 1 Companion Script: Basic Structure Setup and Export with ASE
======================================================================
This script demonstrates how to construct bulk crystal structures (Silicon diamond lattice)
and surface slabs using the Atomic Simulation Environment (ASE).
It prepares standard input geometry files for plane-wave DFT engines (Quantum ESPRESSO, VASP).
"""

from ase.build import bulk, surface
from ase.io import write
import os

def setup_bulk_silicon():
    # Construct diamond cubic Silicon unit cell (experimental lattice parameter ~5.43 Å)
    si = bulk('Si', crystalstructure='diamond', a=5.43)
    
    print("--- Bulk Silicon Unit Cell ---")
    print(f"Formula: {si.get_chemical_formula()}")
    print(f"Cell vectors (Å):\n{si.get_cell()}")
    print(f"Number of atoms: {len(si)}")
    print(f"Atomic positions (Å):\n{si.get_positions()}")
    print(f"Periodic boundary conditions: {si.get_pbc()}\n")
    
    return si

def setup_silicon_111_surface():
    # Construct a bulk diamond crystal
    si_bulk = bulk('Si', crystalstructure='diamond', a=5.43)
    
    # Cleave along (111) direction with 4 atomic layers and 15 Å vacuum
    si_111 = surface(si_bulk, indices=(1, 1, 1), layers=4, vacuum=15.0)
    
    print("--- Silicon (111) Slab with Vacuum ---")
    print(f"Cell vectors (Å):\n{si_111.get_cell()}")
    print(f"Number of atoms in slab: {len(si_111)}")
    print(f"Vacuum layer added: 15.0 Å along z-axis\n")
    
    return si_111

if __name__ == '__main__':
    os.makedirs('outputs', exist_ok=True)
    
    # 1. Bulk structure
    si_bulk = setup_bulk_silicon()
    write('outputs/si_bulk.xyz', si_bulk)
    write('outputs/POSCAR_si_bulk', si_bulk, format='vasp')
    
    # 2. Surface slab structure
    si_slab = setup_silicon_111_surface()
    write('outputs/si_111_slab.xyz', si_slab)
    write('outputs/POSCAR_si_111', si_slab, format='vasp')
    
    print("Exported structures to 'outputs/' directory:")
    print("  - si_bulk.xyz & POSCAR_si_bulk")
    print("  - si_111_slab.xyz & POSCAR_si_111")
