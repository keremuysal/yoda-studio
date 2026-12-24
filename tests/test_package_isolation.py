"""MV-3 Package Isolation, PEP 562 Lazy __init__, Subpackage Equivalence, and pyproject.toml Tests."""
from __future__ import annotations

import os
import pkgutil
import subprocess
import sys
import tomllib
from pathlib import Path

import numpy as np
import pytest

PROJECT_ROOT = Path(__file__).resolve().parent.parent


def _run_clean_python(code: str) -> subprocess.CompletedProcess:
    env = os.environ.copy()
    env["PYTHONPATH"] = str(PROJECT_ROOT) + (
        os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else ""
    )
    return subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        cwd=str(PROJECT_ROOT),
        env=env,
        timeout=30,
    )


def test_import_yoda_core_does_not_load_pyvista_or_vtk():
    """Clean subprocess: `import yoda_core` must not import pyvista or vtk."""
    code = (
        "import sys, yoda_core\n"
        "bad = [m for m in sys.modules if m == 'pyvista' or m.startswith('pyvista.') "
        "or m == 'vtk' or m.startswith('vtk.') or m == 'vtkmodules' or m.startswith('vtkmodules.')]\n"
        "assert not bad, f'Unexpected VTK/PyVista modules loaded: {bad}'\n"
        "assert hasattr(yoda_core, '__version__')\n"
        "assert 'fetch_structure' in yoda_core.__all__\n"
    )
    proc = _run_clean_python(code)
    assert proc.returncode == 0, f"stdout={proc.stdout}\nstderr={proc.stderr}"


def test_docking_io_parse_pdbqt_does_not_load_pyvista_or_vtk():
    """Clean subprocess: `from yoda_core.docking_io import parse_pdbqt` must not import pyvista or vtk."""
    code = (
        "import sys\n"
        "from yoda_core.docking_io import parse_pdbqt\n"
        "bad = [m for m in sys.modules if m == 'pyvista' or m.startswith('pyvista.') "
        "or m == 'vtk' or m.startswith('vtk.') or m == 'vtkmodules' or m.startswith('vtkmodules.')]\n"
        "assert not bad, f'Unexpected VTK/PyVista modules loaded: {bad}'\n"
        "sample = 'MODEL 1\\nREMARK VINA RESULT: -7.5 0.0 0.0\\n"
        "ATOM      1  C1  LIG A   1       1.000   2.000   3.000  1.00  0.00     0.000 C\\nENDMDL\\n'\n"
        "poses = parse_pdbqt(sample)\n"
        "assert len(poses) == 1 and poses[0].affinity == -7.5\n"
    )
    proc = _run_clean_python(code)
    assert proc.returncode == 0, f"stdout={proc.stdout}\nstderr={proc.stderr}"


def test_lazy_core_exports_including_pdb_io_remain_vtk_free():
    """Clean subprocess: accessing non-viz lazy exports from yoda_core (including pdb_io) keeps VTK out."""
    code = (
        "import sys\n"
        "from yoda_core import (\n"
        "    fetch_structure, FetchError, FetchResult, classify_code,\n"
        "    PDBParser, parse_mmcif_text, parse_structure_text, format_pdb,\n"
        "    analyze_structure, detect_non_covalent_interactions, find_binding_site_residues,\n"
        "    parse_pdbqt, compute_distance, fibonacci_sphere,\n"
        ")\n"
        "assert classify_code('1CRN') == 'pdb'\n"
        "bad = [m for m in sys.modules if m == 'pyvista' or m.startswith('pyvista.') "
        "or m == 'vtk' or m.startswith('vtk.') or m == 'vtkmodules' or m.startswith('vtkmodules.')]\n"
        "assert not bad, f'Unexpected VTK/PyVista modules loaded: {bad}'\n"
    )
    proc = _run_clean_python(code)
    assert proc.returncode == 0, f"stdout={proc.stdout}\nstderr={proc.stderr}"


def test_pep562_unknown_attribute_raises_attribute_error():
    import yoda_core
    with pytest.raises(AttributeError):
        _ = getattr(yoda_core, "nonexistent_symbol_mv3")


def test_submodules_and_structure_facade_equivalence():
    """Verify yoda_core.io, yoda_core.analysis, yoda_core.geometry, and yoda_core.structure facade are identical."""
    import yoda_core.structure as facade
    from yoda_core.io.pdb import PDBParser, ParseReport, format_pdb, infer_element
    from yoda_core.io.mmcif import parse_mmcif_text, parse_structure_text
    from yoda_core.analysis.interactions import (
        analyze_structure,
        detect_disulfide_bridges,
        detect_hydrogen_bonds,
        detect_non_covalent_interactions,
        detect_salt_bridges,
        find_binding_site_residues,
    )
    from yoda_core.geometry.primitives import (
        compute_angle,
        compute_dihedral,
        compute_distance,
        extract_backbone_segments,
        extract_coords,
        extract_vdw_radii,
        fibonacci_sphere,
    )

    assert facade.PDBParser is PDBParser
    assert facade.ParseReport is ParseReport
    assert facade.format_pdb is format_pdb
    assert facade.infer_element is infer_element
    assert facade.parse_mmcif_text is parse_mmcif_text
    assert facade.parse_structure_text is parse_structure_text
    assert facade.analyze_structure is analyze_structure
    assert facade.detect_disulfide_bridges is detect_disulfide_bridges
    assert facade.detect_salt_bridges is detect_salt_bridges
    assert facade.detect_hydrogen_bonds is detect_hydrogen_bonds
    assert facade.detect_non_covalent_interactions is detect_non_covalent_interactions
    assert facade.find_binding_site_residues is find_binding_site_residues
    assert facade.compute_distance is compute_distance
    assert facade.compute_angle is compute_angle
    assert facade.compute_dihedral is compute_dihedral

    # Functional smoke check on geometry primitives
    atoms = [
        {'x': 0.0, 'y': 0.0, 'z': 0.0, 'elem': 'C', 'category': 'polymer', 'name': 'CA', 'is_ca': True, 'chain': 'A', 'resi': 1, 'icode': ''},
        {'x': 3.8, 'y': 0.0, 'z': 0.0, 'elem': 'N', 'category': 'polymer', 'name': 'CA', 'is_ca': True, 'chain': 'A', 'resi': 2, 'icode': ''},
    ]
    coords = extract_coords(atoms)
    assert coords.shape == (2, 3)
    radii = extract_vdw_radii(atoms)
    assert radii.shape == (2,) and np.all(radii > 0)
    segs = list(extract_backbone_segments(atoms))
    assert len(segs) == 1 and segs[0][0] == [0, 1]
    assert fibonacci_sphere(32).shape == (32, 3)


def test_docking_mesh_viz_and_lazy_facade_equivalence():
    """yoda_core.docking_io.build_pose_stick_mesh lazily forwards to yoda_core.viz.docking_mesh."""
    from yoda_core.docking_io import build_pose_stick_mesh as facade_builder, parse_pdbqt_text
    from yoda_core.viz.docking_mesh import build_pose_stick_mesh as viz_builder

    sample = (
        "MODEL 1\n"
        "REMARK VINA RESULT:      -8.2      0.000      0.000\n"
        "ATOM      1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n"
        "ATOM      2  O1  LIG A   1       1.400   0.000   0.000  1.00  0.00    -0.300 OA\n"
        "ENDMDL\n"
    )
    pose = parse_pdbqt_text(sample)[0]
    m1 = viz_builder(pose, thickness=1.0)
    m2 = facade_builder(pose, thickness=1.0)
    assert m1 is not None and m2 is not None
    assert m1.n_points == m2.n_points
    assert m1.n_cells == m2.n_cells


def test_subpackages_collected_by_spec_and_pkgutil():
    """Verify yoda_core.{io,analysis,geometry,viz} are discoverable packages and spec uses collect_submodules."""
    import yoda_core

    discovered = {
        mod.name
        for mod in pkgutil.walk_packages(yoda_core.__path__, prefix="yoda_core.")
    }
    expected = {
        "yoda_core.io",
        "yoda_core.io.pdb",
        "yoda_core.io.mmcif",
        "yoda_core.analysis",
        "yoda_core.analysis.interactions",
        "yoda_core.geometry",
        "yoda_core.geometry.primitives",
        "yoda_core.viz",
        "yoda_core.viz.docking_mesh",
    }
    assert expected.issubset(discovered)

    spec_text = (PROJECT_ROOT / "yoda_studio.spec").read_text(encoding="utf-8")
    assert "collect_submodules('yoda_core')" in spec_text


def test_pyproject_toml_structure_and_extras():
    """Verify pyproject.toml defines requires-python >=3.10, core deps, and [gui]/[dev] extras."""
    pyproject_path = PROJECT_ROOT / "pyproject.toml"
    assert pyproject_path.exists()
    data = tomllib.loads(pyproject_path.read_text(encoding="utf-8"))
    proj = data["project"]
    assert proj["requires-python"] == ">=3.10"

    core_deps = [d.split(">=")[0].split("==")[0].strip().lower() for d in proj["dependencies"]]
    assert set(core_deps) == {"numpy", "scipy", "requests"}

    gui_deps = [d.split(">=")[0].split("==")[0].strip().lower() for d in proj["optional-dependencies"]["gui"]]
    for pkg in ("pyside6", "pyvista", "pyvistaqt", "vtk", "trimesh", "pillow"):
        assert pkg in gui_deps

    dev_deps = [d.split(">=")[0].split("==")[0].strip().lower() for d in proj["optional-dependencies"]["dev"]]
    for pkg in ("pytest", "pytest-cov", "ruff", "mypy"):
        assert pkg in dev_deps
