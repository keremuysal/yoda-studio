# Changelog

All notable changes to **Yoda Studio** will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [3.1.1] - 2026-12-28

### Added
- **PyPI & CLI Distribution:** Published `yoda-studio` to PyPI with PEP 740 attestations and `yoda-studio` CLI launcher (`yoda_ui/cli.py`).
- **Zenodo & Academic Citation:** Added `CITATION.cff` and `.zenodo.json` for automated Zenodo DOI archival and GitHub citation metadata.
- **Cross-Platform Packaging & GHCR:** Added `Dockerfile`, GitHub Container Registry (`ghcr.io/keremuysal/yoda-studio`), and cross-platform PyInstaller spec for Windows, macOS, and Linux.
- **Visual Showcase:** Added real 3D renders, 360° turntable GIF, vector 2D PoseView SVG diagram, and GitHub Social Preview.

## [3.1.0] - 2026-12-28

Global public release of **Yoda Studio v3.1.0**.

### Added
- **Multi-Format Structure I/O:** RCSB PDB (`.pdb`, `.cif` / mmCIF) and EBI AlphaFold DB (UniProt ID) async fetcher with local disk cache; full & selection export to `.pdb`, `.cif`, and `.sdf`.
- **3D Biomolecular Visualization:** Cartoon/Ribbon (protein + nucleic acid), Ball & Stick, Spacefill (VDW), Taubin-smoothed Molecular Surface, and Wireframe representations; 5 studio shaders (Cinematic PBR, Glossy PyMOL, Scientific Matte, Outline/Toon, Flat); orthographic camera, opacity slider, and Z-clipping planes.
- **Biophysical Coloring & Analysis:** CPK, Rainbow, By Chain, PyMOL Emerald, B-factor, AlphaFold pLDDT, cKDTree Electrostatic Potential (ESP), Fibonacci-sphere SASA/RSA, Ramachandran analysis, non-covalent interaction detection (H-bonds, salt bridges, disulfide bridges, hydrophobic contacts, π-stacking), 2D PoseView-style Ligand Interaction Diagrams (SVG/PNG), and HTML/CSV/PDF biophysical reports.
- **AST Selection & Sequence Inspector:** 6-mode PyMOL-style selection engine (`within`, `backbone`, `sidechain`, boolean `AND`/`OR`, Binding Pocket, Zoom to Selection), synchronized Sequence-Structure Inspector, and 3D click modes (`Inspect`, `Select`, `Measure`).
- **3D Measurement Ruler:** Inter-atomic Distance (2 atoms), Bond Angle (3 atoms), and Dihedral/Torsion (4 atoms).
- **Molecular Docking & SMILES Builder:** AutoDock Vina `.pdbqt` pose viewer with affinity/RMSD table and pocket contacts; SMILES-to-3D geometry-optimized ligand generator.
- **Trajectories & Conformational Morphing:** NMR/trajectory player with 256 MB LRU VTK cache, GIF/MP4 animation export, Trajectory Analysis Dashboard (RMSD, Rg, RMSF, Pairwise RMSD Heatmap), and Kabsch-aligned Conformational Morphing Wizard.
- **Alignment & NCBI BLAST:** Iterative outlier-pruned Kabsch 3D structural alignment (RMSD & TM-Score), Gotoh affine-gap Needleman-Wunsch/Smith-Waterman pairwise alignment, UPGMA progressive profile-profile MSA, and cancellable NCBI BLAST client with TSV export and one-click 3D hit loading.
- **3D Printing & Publication Export:** Manifold/watertight-checked STL, OBJ, PLY meshes and HD PNG/SVG renders.
- **Internationalization (i18n):** Full English (`en`, default) and Turkish (`tr`) UI localization with automated parity tests (`tests/test_i18n.py`), plus bilingual documentation (`README.md` & `README.tr.md`).
- **Modular Architecture:** Qt-free, VTK-isolated `yoda_core` scientific package (PEP 562 lazy exports) and modular 4-tab `yoda_ui` desktop application with 297+ automated tests.
