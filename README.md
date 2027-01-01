<p align="center">
  <img src="yoda.png" alt="Yoda Studio Logo" width="180" />
</p>

<h1 align="center">Yoda Studio</h1>

<p align="center">
  <strong>Open-Source Biomolecular 3D Visualization, Structural Bioinformatics, Docking &amp; Trajectory Analysis Suite</strong>
</p>

<p align="center">
  <b>English</b> &nbsp;|&nbsp; <a href="README.tr.md">Türkçe</a>
</p>

<p align="center">
  <a href="https://github.com/keremuysal/yoda-studio/releases/tag/v3.1.0"><img src="https://img.shields.io/badge/release-v3.1.0-2ea043?style=flat-square" alt="Release v3.1.0"></a>
  <a href="https://pypi.org/project/yoda-studio/"><img src="https://img.shields.io/pypi/v/yoda-studio?style=flat-square&color=3776AB" alt="PyPI yoda-studio"></a>
  <a href="https://doi.org/10.5281/zenodo.25729465"><img src="https://zenodo.org/badge/1422271091.svg" alt="DOI 10.5281/zenodo.25729465"></a>
  <img src="https://img.shields.io/badge/python-3.10%2B-3776AB?style=flat-square&logo=python&logoColor=white" alt="Python 3.10+">
  <img src="https://img.shields.io/badge/UI-PySide6%20%2B%20PyVista-41CD52?style=flat-square" alt="PySide6 + PyVista">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-blue?style=flat-square" alt="MIT License"></a>
  <img src="https://img.shields.io/badge/i18n-EN%20%7C%20TR-8957e5?style=flat-square" alt="i18n EN | TR">
  <a href="https://youtu.be/S9LoJICyt6A"><img src="https://img.shields.io/badge/YouTube-5--Min%20Tour-FF0000?style=flat-square&logo=youtube&logoColor=white" alt="YouTube 5-Min Tour"></a>
</p>

---

**Yoda Studio** is a cross-platform scientific desktop application and Qt-free Python core library (`yoda_core`) for 3D biomolecular visualization, biophysical analysis, structural and sequence alignment, molecular docking pose inspection, conformational morphing, and publication-ready figure/3D-print export.

Built with **PySide6**, **PyVista / VTK**, **NumPy**, and **SciPy**, Yoda Studio delivers a fast, responsive, zero-cloud-lock-in desktop environment designed for structural biologists, bioinformaticians, medicinal chemists, and students worldwide.

---

## Video Walkthrough

<p align="center">
  <a href="https://youtu.be/S9LoJICyt6A">
    <img src="docs/assets/youtube_thumb_en.png" alt="Watch Yoda Studio v3.1.1 5-Minute Tour on YouTube" width="640" />
  </a>
  <br>
  <strong><a href="https://youtu.be/S9LoJICyt6A">▶ Watch 5-Minute Full Tour (EN)</a></strong>
  &nbsp;•&nbsp;
  <a href="https://youtube.com/shorts/stZH3a5A4tM">⚡ 60s YouTube Shorts (EN)</a>
  &nbsp;•&nbsp;
  <a href="https://youtu.be/CXwzsUqPJEQ">🇹🇷 Türkçe 5dk Tanıtım</a>
</p>

---

## Visual Showcase

<p align="center">
  <img src="docs/assets/demo_turntable.gif" alt="Yoda Studio 3D Turntable — SARS-CoV-2 Main Protease (6LU7)" width="540" />
  <br>
  <em>Real-time 3D Cartoon/Ribbon rendering of SARS-CoV-2 Main Protease (PDB: <code>6LU7</code>) in Yoda Studio</em>
</p>

<table>
  <tr>
    <td align="center" width="50%">
      <img src="docs/assets/demo_alphafold_plddt.png" alt="AlphaFold pLDDT Confidence Coloring" width="100%" />
      <br><sub><b>AlphaFold DB Integration</b> — Automatic 4-tier <code>pLDDT</code> confidence coloring (<code>P69905</code>)</sub>
    </td>
    <td align="center" width="50%">
      <img src="docs/assets/demo_esp_surface.png" alt="Electrostatic Potential Surface" width="100%" />
      <br><sub><b>Electrostatic Potential (ESP)</b> — Taubin-smoothed molecular surface (<code>1CRN</code>)</sub>
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="docs/assets/demo_3d_cartoon.png" alt="Cartoon Ribbon Studio Shading" width="100%" />
      <br><sub><b>Studio 3D Shading</b> — Rainbow N→C cartoon with organic ligand sticks (<code>6LU7</code>)</sub>
    </td>
    <td align="center" width="50%">
      <img src="docs/assets/demo_interaction_2d.svg" alt="2D Ligand Interaction Diagram (PoseView)" width="100%" />
      <br><sub><b>2D Ligand Interaction Map</b> — PoseView-style H-bonds, hydrophobic &amp; pocket contacts (SVG)</sub>
    </td>
  </tr>
</table>

---

## Key Features

### 1. Multi-Format Structure I/O & Local Caching
- **RCSB PDB & EBI AlphaFold DB:** Asynchronous fetching of `.pdb`, `.cif` (mmCIF), and AlphaFold UniProt entries (e.g., `1CRN`, `6LU7`, `P69905`) with transparent disk caching.
- **AlphaFold pLDDT Support:** Automatically detects AlphaFold models and activates the 4-tier `pLDDT` confidence color scheme and legend.
- **Structure Export:** Export full structures or active selections to `.pdb`, `.cif` (mmCIF), and `.sdf` (MOL/SDF).

### 2. Studio-Grade 3D Molecular Visualization
- **Representations:** Cartoon / Ribbon (protein `CA` & nucleic acid `C4'` backbones with secondary-structure awareness), Ball & Stick, Spacefill (VDW), Taubin-smoothed Molecular Surface, and Wireframe.
- **Shaders & Camera:** 5 shading presets (`Cinematic PBR`, `Glossy / Specular PyMOL`, `Scientific Matte`, `Outline / Toon`, `Flat`), dark/light canvas toggle, orthographic/perspective projection, mesh opacity, Z-clipping planes, and quick PyMOL-style presets.
- **Biophysical Coloring:** CPK Element, Rainbow (N → C), By Chain, PyMOL Emerald, B-Factor, AlphaFold `pLDDT`, **cKDTree Electrostatic Potential (ESP)**, and **Fibonacci-sphere Solvent Accessibility (SASA / RSA)**.

### 3. Selection Engine, Sequence Strip & 3D Ruler
- **6-Mode AST Selection Engine:** Query by `Chain`, `Residue Range` (`10-50, 60`), `Residue Name`, `Atom Name`, `Element`, or **PyMOL-style spatial queries** (`within 5.0 of organic`, `backbone`, `sidechain`) with boolean `AND`/`OR`, Binding Pocket detection, and **Zoom to Selection**.
- **Synchronized Sequence-Structure Inspector:** Interactive residue strip colored by secondary structure or physicochemical class, bidirectionally linked with 3D picking (`Inspect`, `Select`, and `Measure` click modes).
- **3D Measurement Ruler:** Measure inter-atomic **Distance** (2 atoms), **Bond Angle** (3 atoms), and **Dihedral / Torsion Angle** (4 atoms) directly in the viewport or by atom index.

### 4. Biophysical Analysis, Docking & Ligand Design
- **Non-Covalent Interactions & Reports:** Detect hydrogen bonds, salt bridges, disulfide bridges, hydrophobic contacts, and π-stacking; generate **2D PoseView-style Ligand Interaction Diagrams** (SVG / 300 DPI PNG) and export full biophysical & binding-pocket reports as **HTML, CSV, or PDF**.
- **Molecular Docking Pose Viewer:** Load AutoDock Vina `.pdbqt` pose files, inspect affinity ($\Delta G$, kcal/mol) and RMSD tables, toggle poses, and visualize receptor pocket contacts and H-bonds.
- **SMILES-to-3D Ligand Builder:** Generate geometry-optimized 3D ligands directly from SMILES strings or built-in drug templates (Aspirin, Caffeine, Ibuprofen, etc.) and place them at the origin or inside a loaded protein pocket.

### 5. Trajectories, NMR Ensembles & Conformational Morphing
- **Trajectory & NMR Player:** Smooth playback with 256 MB LRU VTK geometry caching, FPS/loop controls, and **GIF / MP4 animation export**.
- **Trajectory Analysis Dashboard:** Interactive plots for **Frame RMSD**, **Radius of Gyration ($R_g$)**, **Per-Atom RMSF**, and **Pairwise RMSD Heatmap** with CSV export.
- **Conformational Morphing Wizard:** Generate Kabsch-pre-aligned apo-to-holo transitions with sinusoidal/linear pacing and bond/clash relaxation, preview in 3D, and export as multi-model PDB.

### 6. Structural Alignment, Sequence Alignment & NCBI BLAST
- **3D Structural Alignment:** Iterative outlier-pruned Kabsch SVD superposition with RMSD, TM-Score, automatic best-chain matching, aligned PDB export, and per-residue distance tables (`.tsv`).
- **Pairwise & Multiple Sequence Alignment:** BLOSUM62 / DNA Needleman-Wunsch (global) and Smith-Waterman (local) with Gotoh affine gap penalties; progressive UPGMA profile-profile MSA with Clustal (`.aln`) and aligned FASTA (`.fasta`) export.
- **NCBI BLAST Client:** Asynchronous, cancellable BLAST search with TSV export and one-click **Open Hit in 3D Viewer**.

### 7. Publication & 3D Printing Export
- Watertight/manifold-checked **STL**, **OBJ**, and **PLY** mesh exports for 3D printing and Blender/CAD pipelines.
- High-resolution **PNG** and vector **SVG** renders.

### 8. Internationalization (i18n)
- Built-in runtime language switching between **English (`en`)** and **Turkish (`tr`)** from both the Home Launcher and the `Language` menu in every window.
- Centralized dictionary in [`yoda_ui/i18n.py`](yoda_ui/i18n.py) verified by automated parity tests (`tests/test_i18n.py`) — adding a new language requires only a single dictionary entry.

---

## Quick Start

### Option A: Download Prebuilt Binaries (Windows / macOS / Linux)
1. Go to the [Releases](https://github.com/keremuysal/yoda-studio/releases/latest) page.
2. Download the archive for your platform:
   - **Windows (x64):** `YodaStudio-v3.1.0-win64.zip` → extract and run `YodaStudio.exe`.
   - **macOS (Apple Silicon):** `YodaStudio-v3.1.0-macos-arm64.zip` → extract and open `YodaStudio.app`.
   - **Linux (x64):** `YodaStudio-v3.1.0-linux-x64.tar.gz` → extract (`tar -xzf YodaStudio-v3.1.0-linux-x64.tar.gz`) and run `./YodaStudio/YodaStudio`.

### Option B: Install via PyPI (`pip`) — Windows / macOS / Linux
Requires **Python 3.10+**.

```bash
# Full desktop GUI application (PySide6 + PyVista):
pip install "yoda-studio[gui]"
yoda-studio
```

### Option C: Install & Run from Source
Requires **Python 3.10+**.

```bash
git clone https://github.com/keremuysal/yoda-studio.git
cd yoda-studio

python -m venv .venv
# Windows:
.venv\Scripts\activate
# macOS / Linux:
source .venv/bin/activate

pip install -e ".[gui]"
# Or using requirements.txt:
# pip install -r requirements.txt

python app.py
```

### Headless / Library-Only Usage (`yoda_core`)
`yoda_core` is strictly Qt-free and lazily isolates VTK/PyVista imports (PEP 562), so you can install and use it in headless servers, Jupyter notebooks, Docker containers, or bioinformatics pipelines:

```bash
# Install headless scientific core from PyPI:
pip install yoda-studio

# Or pull the official GitHub Packages container image (GHCR):
docker pull ghcr.io/keremuysal/yoda-studio:3.1.0
docker run --rm ghcr.io/keremuysal/yoda-studio:3.1.0
```

```python
from yoda_core import fetch_structure, parse_structure_text, analyze_structure

result = fetch_structure("1CRN")
atoms = parse_structure_text(result.text, filename_hint=result.filename)[0]
report = analyze_structure(atoms)
print(f"Loaded {len(atoms)} atoms from {result.label}")
```

---

## Architecture

```text
yoda-studio/
├── app.py                   # Application entry point & splash launcher
├── yoda_core/               # Qt-free, VTK-isolated scientific core library
│   ├── io/                  # PDB, mmCIF, SDF parsers & writers
│   ├── analysis/            # Interactions, Ramachandran, binding pockets
│   ├── geometry/            # Coordinates, backbone extraction, rulers
│   ├── viz/                 # Isolated PyVista/VTK mesh builders
│   ├── alignment.py         # Pairwise (NW/SW Gotoh) & progressive MSA
│   ├── docking_io.py        # AutoDock PDBQT parser & contact analysis
│   ├── electrostatics.py    # cKDTree Coulomb ESP
│   ├── interaction_2d.py    # 2D PoseView-style SVG diagram engine
│   ├── meshing.py           # Cartoon, surface, VDW, wireframe meshing
│   ├── morphing.py          # Conformational morphing & relaxation
│   ├── pdb_io.py            # RCSB PDB & AlphaFold DB async-ready client
│   ├── sasa.py              # Fibonacci-sphere SASA & RSA
│   ├── selection.py         # PyMOL-style AST selection engine
│   ├── smiles_builder.py    # SMILES-to-3D ligand generator
│   ├── structure_align.py   # Iterative Kabsch SVD & TM-Score
│   └── trajectory.py        # RMSD, Rg, RMSF, pairwise RMSD analytics
├── yoda_ui/                 # Modular PySide6 desktop interface
│   ├── i18n.py              # Multi-language localization (EN / TR)
│   ├── theme.py             # Dark/light QSS themes & color helpers
│   ├── workers.py           # QThreadPool async workers & LRU VTK cache
│   ├── windows/             # Home, Viewer, Alignment, MSA, BLAST, StructAlign
│   ├── viewer/              # 6 focused controllers (scene, export, ruler, etc.)
│   ├── dialogs/             # Ligand 2D, Morphing, SMILES, Trajectory Analysis
│   └── widgets/             # Sequence Inspector, Trajectory Player
└── tests/                   # 290+ unit, headless core, i18n & GUI tests
```

---

## Development & Packaging

Run the full test suite (runs offline with headless Qt support):

```bash
pip install -e ".[gui,dev]"
pytest -v
```

Build a standalone Windows executable bundle with PyInstaller:

```bash
pip install pyinstaller
pyinstaller --clean -y yoda_studio.spec
```

The distributable folder is generated at `dist/YodaStudio/`.

---

## Contributing & Documentation

- **Contributing Guide:** See [`CONTRIBUTING.md`](CONTRIBUTING.md) for setup, coding standards, architecture rules, and how to add new languages (i18n).
- **Changelog:** See [`CHANGELOG.md`](CHANGELOG.md) for release history.
- **Code of Conduct:** See [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md).
- **Roadmap & Architecture Report:** See [`ROADMAP.md`](ROADMAP.md) and [`ANALYSIS_REPORT.md`](ANALYSIS_REPORT.md).

---

## License

Released under the [MIT License](LICENSE). Copyright © 2026 A. Kerem Uysal (Kuybiigst-M).
