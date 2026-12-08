# DFT for Everyone: Companion Python Workflows

Official companion code repository for ***DFT for Everyone: A Practical Guide for Chemists, Physicists, and Materials Scientists*** by **Deler Langenberg** (First Edition, 2026).

> **Book Availability**: Available in paperback on Amazon *(link will be added here once the listing goes live)*.

---

## Included Workflow Scripts

| Script | Chapters | Description |
| :--- | :--- | :--- |
| `ch01_ase_silicon_setup.py` | Ch. 1–2 | Build bulk diamond silicon and cleave a periodic `(111)` vacuum slab using `ASE`. |
| `ch06_dft_calculator_setup.py` | Ch. 6 | Stiffest-element plane-wave cutoff picker, inverse $k$-point scaler, and `Quantum ESPRESSO` input generator. |
| `ch07_ch09_eos_and_convergence.py` | Ch. 7–9 | Third-order Birch-Murnaghan equation of state fitter, harmonic adsorbate ZPE/Gibbs free energy calculator, and cutoff convergence detector. |
| `ch10_ch13_applications_workflows.py` | Ch. 10–13 | Oxygen evolution reaction (`CHE`) overpotential calculator, battery convex-hull open-circuit voltage profiler, and 2D exfoliation energy script. |
| `ch14_ch15_high_throughput_and_mlip.py` | Ch. 14–15 | Automated $\text{Pt}_3M(111)$ alloy `ase.db` library builder and two-stage fast pre-relaxation to `Quantum ESPRESSO` pipeline. |

---

## Quick Start

1. **Clone this repository**
   ```bash
   git clone https://github.com/delerlangenberg/dft_for_everyone.git
   cd dft_for_everyone
   ```

2. **Create a Python environment and install dependencies**
   ```bash
   python -m venv .venv
   source .venv/bin/activate      # On Windows: .venv\Scripts\activate
   pip install -r requirements.txt
   ```

3. **Run any chapter script**
   ```bash
   python ch01_ase_silicon_setup.py
   python ch06_dft_calculator_setup.py
   python ch07_ch09_eos_and_convergence.py
   python ch10_ch13_applications_workflows.py
   python ch14_ch15_high_throughput_and_mlip.py
   ```

---

## License & Citation

All scripts in this repository are provided for educational and research use alongside *DFT for Everyone* (© 2026 Deler Langenberg). If you adapt these workflows for coursework or publications, please cite the book and the underlying open-source packages (`ASE`, `NumPy`, `Quantum ESPRESSO`, `Pymatgen`, `MACE`).
