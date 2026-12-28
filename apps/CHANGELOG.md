# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [2026-12-15]

### Added

- rdkit_2026_12_15: Added a shared RDKit 2026.09.1 app (conda-forge on micromamba, with pandas, numpy, scipy; CPU only, runs as any host UID) for cheminformatics nodes; existing workflows are not migrated yet

## [2026-12-05]

### Added

- gromacs_2026_12_05: Added GROMACS 2025.3 (conda-forge CUDA 12.9 build on micromamba; NGC images stop at 2023.2); the catalog `gromacs` entry now points at this tag

## [2026-02-13]

### Added

- boltzgen_2026_02_13: Added BoltzGen application for AI-based protein/peptide binder design (nvidia/cuda:12.1.1, boltzgen)
- boltz_report_2026_02_13: Added Boltz report generator for Boltz-2 and BoltzGen dashboards (Python 3.8, pandas, plotly, numpy)

## [2026-01-17]

### Added

- qsar_20260107_v1: Added QSAR workflow environment (RDKit, TensorFlow, Scikit-learn) for quantitative structure-activity relationship modeling

## [2025-12-08]

### Added

- pocketeer_2025_12_08: Added pocketeer application for protein pocket detection (pocketeer v0.1.0, PyMOL, imageio)
