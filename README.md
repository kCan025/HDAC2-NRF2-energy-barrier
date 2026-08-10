# HDAC2-NRF2 Energy Barrier Study

Code repository for: **"A 9.59 kcal/mol Energy Barrier Prevents HDAC2-Catalyzed NRF2 Deacetylation: Convergent Evidence from Multi-Model Docking and Enhanced Sampling"**

Target journal: *PLOS Computational Biology*

---

## Overview

This repository contains all computational scripts and analysis code used in our study of the HDAC2-NRF2 catalytic feasibility. We demonstrate through a convergent four-tier enhanced sampling framework that HDAC2 cannot catalytically deacetylate NRF2, with a 9.59 kcal/mol free energy barrier at the catalytic threshold distance of 5 Å.

## Repository Structure

```
├── README.md                    # This file
├── LICENSE                      # MIT License
├── environment.yml              # Conda environment specification
├── CITATION.cff                 # Citation metadata (Zenodo DOI)
│
├── scripts/                     # Core simulation and analysis scripts
│   ├── 01_prepare_complex.py    # System preparation (PDB processing, protonation)
│   ├── 02_equilibrate.py        # Three-phase equilibration (NVT → NPT → NPT+Zn)
│   ├── 03_production_md.py      # 200 ns conventional MD
│   ├── 04_steered_md.py         # Steered MD (H179 → K506 pulling)
│   ├── 05_relaxation_md.py      # Relaxation MD (20 ns unbiased)
│   ├── 06_umbrella_sampling.py  # Umbrella sampling (9 windows, 4–12 Å)
│   ├── 07_wham_analysis.py      # WHAM/MBAR PMF reconstruction
│   ├── 08_bootstrap_error.py    # Bootstrap error estimation for PMF
│   └── 09_convergence_check.py  # Convergence diagnostics
│
├── analysis/                    # Post-processing and figure generation
│   ├── chipseq_analysis.py      # ChIP-seq peak calling and enrichment
│   ├── wgcnna_analysis.R        # WGCNA co-expression network (R)
│   ├── md_distance_analysis.py  # H179-K506 distance distribution
│   ├── zinc_coordination.py     # Zn²⁺ coordination integrity check
│   ├── pmf_plot.py              # PMF profile with bootstrap CI
│   ├── docking_comparison.py    # Multi-model docking metrics comparison
│   └── constraint_paradox.py    # Constraint paradox analysis
│
├── docking/                     # Docking input/output
│   ├── hdock/                   # HDOCK results
│   ├── boltz2/                  # Boltz-2 results (unconstrained + constrained)
│   └── chai1/                   # Chai-1 results (unconstrained + constrained)
│
├── md_simulation/               # MD simulation parameters
│   ├── openmm_config.py         # OpenMM system configuration
│   ├── forcefield_params.py     # ff14SB + TIP3P + Zn²⁺ flat-bottom parameters
│   └── equilibration_protocol.py # Three-phase equilibration protocol
│
├── enhanced_sampling/           # Enhanced sampling parameters
│   ├── smd_config.py            # SMD pulling parameters (k=5.0 kcal/mol/Å²)
│   ├── umbrella_windows.py      # Window generation (9 windows, 4–12 Å)
│   └── wham_config.py           # WHAM iteration parameters
│
├── figures/                     # Publication-quality figure scripts
│   ├── fig1_omics.py            # Fig 1: ChIP-seq + WGCNA
│   ├── fig2_docking.py          # Fig 2: Docking + constraint paradox
│   ├── fig3_conventional_md.py  # Fig 3: 200 ns MD validation
│   ├── fig4_enhanced_sampling.py # Fig 4: Four-tier results
│   ├── fig5_dual_model.py       # Fig 5: Dual regulatory model
│   └── supplementary/           # S1–S10 Fig scripts
│
├── data/                        # Processed data (not raw trajectories)
│   ├── chipseq_peaks.tsv        # ChIP-seq peak coordinates and enrichment
│   ├── wgcnna_modules.tsv       # WGCNA module-trait correlations
│   ├── docking_metrics.tsv      # Docking scores and distances
│   ├── md_distances.tsv         # H179-K506 distance time series (1 ps/frame)
│   ├── pmf_profile.tsv          # PMF values with bootstrap errors
│   └── zinc_distances.tsv       # Zn²⁺ coordination distances
│
└── docs/                        # Documentation
    ├── methods_supplement.md     # Extended methods description
    └── parameter_justification.md # Zn²⁺ flat-bottom and equilibration rationale
```

## Key Results

| Tier | Method | Key Finding |
|------|--------|-------------|
| 1 | Conventional MD (200 ns) | 0 frames < 5 Å; mean 11.11 ± 1.48 Å |
| 2 | Steered MD | Minimum 4.64 Å; terminal 5.20 Å (requires external force) |
| 3 | Relaxation MD (20 ns) | Rebound to > 8 Å within 0.01 ns |
| 4 | Umbrella sampling + WHAM | 9.59 kcal/mol barrier at 5 Å; P = 1.03 × 10⁻⁷ |

## Dependencies

- **OpenMM ≥ 7.7** (GPU-accelerated MD)
- **MDAnalysis** (trajectory analysis)
- **NumPy / SciPy / Matplotlib** (numerical computing and plotting)
- **PyMOL** (structure visualization)
- **R ≥ 4.0 + WGCNA package** (co-expression analysis)
- **WHAM** (free energy estimation; g_wham implementation)

```bash
# Create environment
conda env create -f environment.yml
conda activate hdac2-nrf2
```

## Reproducing the Results

### 1. System Preparation
```bash
python scripts/01_prepare_complex.py --pdb HDAC2_NRF2_complex_fixed.pdb
```

### 2. Equilibration (Three-Phase Protocol)
```bash
python scripts/02_equilibrate.py --system solvated_system.xml
```
- Phase 1: 100 ps NVT (300 K, protein heavy atoms restrained, k=5 kcal/mol/Å²)
- Phase 2: 1 ns NPT (1 atm, 300 K, reduced restraints k=1 kcal/mol/Å²)
- Phase 3: 500 ps NPT + Zn²⁺ flat-bottom restraint (k=0.5 kcal/mol/Å² protein, k=10 kcal/mol Zn)

### 3. Production MD (200 ns)
```bash
python scripts/03_production_md.py --equilibrated state.xml --length 200ns
```

### 4. Enhanced Sampling
```bash
# Steered MD
python scripts/04_steered_md.py --start md_final.xml --target 4.0 --k 5.0

# Relaxation MD
python scripts/05_relaxation_md.py --smd_final smd_final.xml --length 20ns

# Umbrella Sampling (9 windows)
python scripts/06_umbrella_sampling.py --smd_traj smd_trajectory.dcd --windows 4,5,6,7,8,9,10,11,12

# WHAM Analysis
python scripts/07_wham_analysis.py --windows umbrella_output/ --bins 0.1

# Bootstrap Errors (200 replicates)
python scripts/08_bootstrap_error.py --pmf pmf_profile.tsv --n_bootstrap 200
```

### 5. Figure Generation
```bash
python figures/fig1_omics.py
python figures/fig2_docking.py
python figures/fig3_conventional_md.py
python figures/fig4_enhanced_sampling.py
python figures/fig5_dual_model.py
```

## Data Availability

- **Processed data**: Available in `data/` directory
- **Raw trajectories**: Deposited at Zenodo (DOI: [to be assigned upon publication])
- **PDB structures**: Will be deposited to the Protein Data Bank upon acceptance

## Citation

If you use this code, please cite:

```bibtex
@article{HDAC2_NRF2_Barrier_2026,
  title={A 9.59 kcal/mol Energy Barrier Prevents HDAC2-Catalyzed NRF2 Deacetylation: Convergent Evidence from Multi-Model Docking and Enhanced Sampling},
  author={[Authors]},
  journal={PLOS Computational Biology},
  year={2026},
  doi={[to be assigned]}
}
```

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.

## Contact

For questions about the code or methods, please open an issue on this repository.
