---
title: 'Yoda Studio: An Open-Source Cross-Platform Desktop Suite and Core Library for Biomolecular 3D Visualization, Structural Bioinformatics, Docking, and Trajectory Analysis'
tags:
  - Python
  - bioinformatics
  - structural biology
  - molecular visualization
  - alphafold
  - molecular docking
  - biophysics
authors:
  - name: Alimalp Kerem Uysal
    orcid: 0009-0000-8173-4230
    corresponding: true
    affiliation: "1, 2"
affiliations:
  - name: Department of Bioengineering, Bursa Technical University, Bursa, Türkiye
    index: 1
  - name: Koç University Center for Structural Biology and Innovative Drug Design (Kuybiigst-M), Istanbul, Türkiye
    index: 2
date: 28 December 2026
bibliography: paper.bib
---

# Summary

**Yoda Studio** is an open-source, cross-platform desktop application and Qt-free Python core library (`yoda_core`) for interactive 3D biomolecular visualization, biophysical surface analysis, structural and sequence alignment, molecular docking pose inspection, SMILES-to-3D ligand construction, and conformational trajectory analysis. Built on NumPy [@harris2020numpy], SciPy [@virtanen2020scipy], PyVista/VTK [@sullivan2019pyvista], and PySide6, Yoda Studio integrates workflows that typically require multiple disparate desktop and web tools into a single, responsive, offline-capable environment distributed under the MIT License.

The platform is engineered around two cleanly separated layers: (1) `yoda_core`, a strictly Qt-free scientific Python package with PEP 562 lazy VTK isolation suitable for headless servers, automated pipelines, and Jupyter notebooks, and (2) `yoda_ui`, a modular desktop graphical interface featuring asynchronous `QThreadPool` computation, cancellation tokens, 256 MB LRU VTK geometry caching, and runtime English/Turkish internationalization (i18n).

# Statement of Need

Structural biologists, computational chemists, bioinformaticians, and students routinely combine 3D structure visualization with sequence/structural alignments, non-covalent interaction mapping, docking inspection, and conformational trajectory analysis. Existing tools leave practical gaps across research and educational workflows:

- **Commercial licensing and installation friction:** Industry-standard desktop viewers such as PyMOL rely on commercial licensing for prebuilt binaries, while complex command-line ecosystems create steep onboarding barriers for students and wet-lab researchers.
- **Fragmented workflows:** Inspecting an AlphaFold model [@jumper2021alphafold; @varadi2022alphafolddb], computing electrostatic potential (ESP) or solvent-accessible surface area (SASA), generating 2D PoseView-style ligand interaction diagrams, reviewing AutoDock Vina `.pdbqt` docking poses [@eberhardt2021vina], performing iterative Kabsch 3D superposition [@kabsch1976], running Gotoh pairwise or progressive multiple sequence alignments [@gotoh1982], and exporting watertight 3D-printable STL meshes normally require switching between four or five separate applications.
- **Offline privacy and scriptability:** Browser-only viewers do not always permit air-gapped analysis of proprietary drug-discovery structures or direct integration into local Python scripts.

Yoda Studio addresses these needs by offering zero-cost standalone binaries for Windows, macOS, and Linux, a `pip install yoda-studio` Python distribution, an OCI container image (`ghcr.io/keremuysal/yoda-studio`), and an importable scientific library backed by 297 automated offline unit and GUI tests.

# Architecture and Implementation

Yoda Studio enforces strict modular boundaries to keep scientific computations deterministic, fast, and testable without a display server:

- **Qt-Free, VTK-Isolated Core (`yoda_core`):** Pure scientific modules (`io/pdb.py`, `io/mmcif.py`, `io/sdf.py`, `analysis/interactions.py`, `geometry/primitives.py`, `alignment.py`, `structure_align.py`, `electrostatics.py`, `sasa.py`, `interaction_2d.py`, `docking_io.py`, `smiles_builder.py`, `trajectory.py`, `morphing.py`, `selection.py`) depend exclusively on the Python standard library, NumPy, SciPy, and Requests. Visualization helpers (`meshing.py`, `viz/docking_mesh.py`) are isolated behind PEP 562 module-level `__getattr__` lazy imports in `yoda_core/__init__.py`, enforced by `tests/test_package_isolation.py`.
- **Responsive Modular Desktop GUI (`yoda_ui`):** The 3D viewer delegates responsibilities across six focused controllers (`SceneController`, `ExportController`, `RulerController`, `DockingController`, `TrajectoryController`, and `StructureReportBuilder`) organized into a four-tab sidebar (`Render`, `Selection & Seq`, `Analysis & Interact`, `Docking & Traj`). Expensive meshing, surface smoothing, alignment, and network fetches run off the main thread via `ComputeWorker` and `FetchWorker` (`QThreadPool`) with generation guards to prevent stale-result races.
- **Internationalization (i18n):** All 277 UI strings reside in `yoda_ui/i18n.py` with automated key, type, dropdown-length, and format-placeholder parity verification (`tests/test_i18n.py`).

# Key Scientific Features

1. **Multi-Format Structure I/O & AlphaFold DB Integration:** Asynchronous fetching and local disk caching of RCSB PDB [@berman2000pdb] (`.pdb`, `.cif`/mmCIF) and EBI AlphaFold DB UniProt models with automatic 4-tier `pLDDT` confidence coloring, plus full-structure and selection export to PDB, mmCIF, and SDF.
2. **3D Visualization & Biophysical Surface Analytics:** Protein (`CA`) and nucleic acid (`C4'`) Cartoon/Ribbon, Ball & Stick, Spacefill (VDW), Taubin-smoothed Molecular Surface, and Wireframe modes; five studio shaders (Cinematic PBR, Glossy PyMOL, Scientific Matte, Outline/Toon, Flat); orthographic projection, opacity, and Z-clipping; cKDTree Coulomb Electrostatic Potential (ESP) and Fibonacci-sphere SASA/RSA coloring.
3. **AST Selection Engine, Sequence Strip & 3D Rulers:** Six-mode PyMOL-style AST selection engine supporting spatial queries (`within 5.0 of organic`, `backbone`, `sidechain`), boolean composition (`AND`/`OR`), binding-pocket detection, a bidirectionally synchronized Sequence-Structure Inspector, and inter-atomic Distance, Bond Angle, and Dihedral/Torsion rulers.
4. **Non-Covalent Interactions, 2D Diagrams & Docking:** Automated detection of hydrogen bonds, salt bridges, disulfide bridges, hydrophobic contacts, and $\pi$-stacking; pure-Python PCA + force-directed 2D PoseView-style SVG ligand interaction diagrams; HTML/CSV/PDF biophysical reports; AutoDock Vina `.pdbqt` pose inspection with affinity/RMSD tables; and a SMILES-to-3D geometry-relaxed ligand builder.
5. **Trajectories, Morphing, Alignments & BLAST:** NMR/trajectory playback with interactive RMSD, radius of gyration ($R_g$), per-atom RMSF, and pairwise RMSD heatmap analytics; GIF/MP4 animation export; Kabsch-pre-aligned conformational morphing with bond/clash relaxation; iterative outlier-pruned Kabsch SVD 3D structural alignment with TM-Score [@zhang2004tmscore]; Needleman-Wunsch [@needleman1970] and Smith-Waterman [@smith1981] pairwise alignment with Gotoh affine gap penalties [@gotoh1982]; progressive UPGMA profile-profile MSA; and an asynchronous, cancellable NCBI BLAST client with one-click 3D hit loading.
6. **3D Printing & Publication Output:** Manifold/watertight-checked STL, OBJ, and PLY mesh exports alongside high-resolution PNG and vector SVG renders.

![Representative real-time outputs rendered by Yoda Studio: SARS-CoV-2 Main Protease (PDB: 6LU7) rainbow cartoon with organic ligand, AlphaFold DB Hemoglobin (P69905) automatic pLDDT confidence coloring, and Crambin (PDB: 1CRN) Taubin-smoothed cKDTree electrostatic potential surface.](../docs/assets/demo_3d_cartoon.png)

# Acknowledgements

The author thanks the open-source Python scientific computing community, particularly the maintainers of NumPy, SciPy, PyVista, VTK, Trimesh, and Qt/PySide6. The author also gratefully acknowledges Dr. Hasan Demirci and the Drug Innovation and Cancer Research Lab at the Koç University Center for Structural Biology and Innovative Drug Design (Kuybiigst-M, Istanbul, Türkiye) where Yoda Studio was developed during structural biology research, as well as the Department of Bioengineering at Bursa Technical University.

# References
