import numpy as np
import pytest
from helpers import atom_line, ca_pdb, helix_ca

pv = pytest.importorskip("pyvista")
pytest.importorskip("trimesh")

from yoda_core.meshing import (  # noqa: E402
    COL_BFACTOR, COL_CHAIN, COL_CPK, COL_EMERALD, COL_PLDDT, COL_RAINBOW,
    REP_BALLSTICK, REP_CARTOON, REP_SPACEFILL, REP_SURFACE, REP_WIRE, MeshParams,
    base_colors, build_mesh,
)
from yoda_core.structure import PDBParser  # noqa: E402


def make_system():
    lines = []
    ser = 1
    # chain A: 14-residue helix, chain B: a separate 10-residue helix shifted away
    for ch, n, dx in (('A', 14, 0.0), ('B', 10, 30.0)):
        for k, (x, y, z) in enumerate(helix_ca(n)):
            lines.append(atom_line(ser, 'CA', 'ALA', ch, k + 1, x + dx, y, z, elem='C',
                                   b=95.0 - 3 * k))
            ser += 1
    # organic ligand (ethanol-like), a zinc ion and two waters
    for k, (nm, el, x) in enumerate([('C1', 'C', 0.0), ('C2', 'C', 1.5), ('O1', 'O', 2.7)]):
        lines.append(atom_line(ser, nm, 'LIG', 'A', 50, 5 + x, 6, 3, elem=el, het=True))
        ser += 1
    lines.append(atom_line(ser, 'ZN', 'ZN', 'A', 51, 8, 8, 3, elem='ZN', het=True)); ser += 1
    lines.append(atom_line(ser, 'O', 'HOH', 'A', 52, 10, 0, 3, elem='O', het=True)); ser += 1
    atoms = PDBParser.parse_text("\n".join(lines) + "\n")
    return atoms, PDBParser.find_bonds(atoms)


@pytest.fixture(scope='module')
def system():
    return make_system()


@pytest.mark.parametrize("rep", [REP_CARTOON, REP_BALLSTICK, REP_SPACEFILL, REP_SURFACE, REP_WIRE])
@pytest.mark.parametrize("color", [COL_CPK, COL_RAINBOW, COL_CHAIN, COL_EMERALD, COL_BFACTOR, COL_PLDDT])
def test_every_representation_and_colour_mode_builds_coloured_mesh(system, rep, color):
    atoms, bonds = system
    res = build_mesh(atoms, bonds, range(len(atoms)), MeshParams(rep=rep, color_mode=color))
    assert res is not None and res.n_faces > 0
    rgb = np.asarray(res.poly['RGB'])
    assert rgb.dtype == np.uint8 and rgb.shape == (res.poly.n_points, 3)
    assert len(res.tmesh.vertices) == res.poly.n_points
    assert res.tmesh.visual.vertex_colors.shape == (len(res.tmesh.vertices), 4)


def test_model_is_centred_on_active_atoms(system):
    atoms, bonds = system
    res = build_mesh(atoms, bonds, range(len(atoms)), MeshParams(rep=REP_SPACEFILL))
    xyz = np.array([[a['x'], a['y'], a['z']] for a in atoms])
    assert np.allclose(res.centroid, xyz.mean(axis=0))
    assert np.abs(res.poly.points.mean(axis=0)).max() < 6.0


def test_spacefill_instancing_vertex_count_matches_atom_count(system):
    atoms, bonds = system
    res = build_mesh(atoms, bonds, range(len(atoms)), MeshParams(rep=REP_SPACEFILL))
    per = pv.Sphere(radius=1, theta_resolution=20, phi_resolution=20).n_points
    assert res.poly.n_points == per * len(atoms)


def test_cartoon_has_no_tube_between_chains_or_across_gaps(system):
    atoms, bonds = system
    res = build_mesh(atoms, bonds, [i for i, a in enumerate(atoms) if a['category'] == 'polymer'],
                     MeshParams(rep=REP_CARTOON))
    pts = res.poly.points + res.centroid
    # chain A spans x in ~[-2.3, 2.3], chain B is at x ~ [27.7, 32.3]; nothing may lie between
    assert not np.any((pts[:, 0] > 5) & (pts[:, 0] < 25))


def test_cartoon_draws_nucleic_acid_backbone():
    res_names = ['DA', 'DC', 'DG', 'DT'] * 3
    lines = [atom_line(i + 1, "C4'", res_names[i], 'A', i + 1, 6.0 * i, 0.5 * (i % 2), 0, elem='C')
             for i in range(len(res_names))]
    atoms = PDBParser.parse_text("\n".join(lines) + "\n")
    res = build_mesh(atoms, [], range(len(atoms)), MeshParams(rep=REP_CARTOON))
    assert res is not None and res.n_faces > 0          # used to be invisible


def test_surface_is_closed_and_has_positive_volume(system):
    atoms, bonds = system
    idx = [i for i, a in enumerate(atoms) if a['category'] == 'polymer' and a['chain'] == 'A']
    res = build_mesh(atoms, bonds, idx, MeshParams(rep=REP_SURFACE, smooth_iters=0))
    assert res.tmesh.is_watertight and res.tmesh.volume > 0


def test_surface_respects_mixed_radii():
    """A big atom next to a small one: the surface must reach the big atom's VDW radius."""
    lines = [atom_line(1, 'CL', 'LIG', 'A', 1, 0, 0, 0, elem='CL', het=True),
             atom_line(2, 'H', 'LIG', 'A', 1, 0.8, 0, 0, elem='H', het=True)]
    atoms = PDBParser.parse_text("\n".join(lines) + "\n")
    res = build_mesh(atoms, [], [0, 1], MeshParams(rep=REP_SURFACE, smooth_iters=0))
    pts = res.poly.points + res.centroid
    assert pts[:, 0].min() < -1.6                       # Cl VDW radius 1.75 A


def test_overrides_and_saturation_apply(system):
    atoms, bonds = system
    p = MeshParams(rep=REP_SPACEFILL, color_mode=COL_EMERALD, overrides={0: (1.0, 0.0, 1.0)})
    res = build_mesh(atoms, bonds, range(len(atoms)), p)
    first = np.asarray(res.poly['RGB'])[:5]
    assert (first == np.array([255, 0, 255], np.uint8)).all()
    gray = build_mesh(atoms, bonds, range(len(atoms)),
                      MeshParams(rep=REP_SPACEFILL, color_mode=COL_EMERALD, saturation=0.0))
    c = np.asarray(gray.poly['RGB'])[-1]
    assert c[0] == c[1] == c[2]


def test_plddt_bins_and_bfactor_direction(system):
    atoms, _ = system
    plddt = base_colors(atoms, COL_PLDDT)
    hi = [i for i, a in enumerate(atoms) if a['bfactor'] > 90][0]
    lo = [i for i, a in enumerate(atoms) if a['bfactor'] < 50][0]
    assert tuple(plddt[hi]) == (0.000, 0.325, 0.839) and tuple(plddt[lo]) == (1.000, 0.490, 0.271)
    bf = base_colors(atoms, COL_BFACTOR)
    # low B -> blue (hue ~0.667), high B -> red (hue ~0)
    import colorsys
    lowest = int(np.argmin([a['bfactor'] for a in atoms]))
    highest = int(np.argmax([a['bfactor'] for a in atoms]))
    assert colorsys.rgb_to_hsv(*bf[lowest])[0] > 0.5 and colorsys.rgb_to_hsv(*bf[highest])[0] < 0.1


def test_empty_selection_returns_none(system):
    atoms, bonds = system
    assert build_mesh(atoms, bonds, [], MeshParams()) is None


def test_large_structure_spacefill_is_fast_enough():
    import time
    rng = np.random.default_rng(0)
    pts = rng.uniform(0, 80, size=(20000, 3))
    lines = [atom_line(i + 1, 'C', 'LIG', 'A', 1, *p, elem='C', het=True) for i, p in enumerate(pts)]
    atoms = PDBParser.parse_text("\n".join(lines) + "\n")
    t = time.time()
    res = build_mesh(atoms, [], range(len(atoms)), MeshParams(rep=REP_SPACEFILL))
    assert res is not None and time.time() - t < 15


def test_coulomb_esp_skipped_for_non_esp_color_modes(system, monkeypatch):
    """Regression (QW-2): Coulomb ESP must not be computed unless color_mode == COL_ESP."""
    import yoda_core.meshing as meshing_mod
    from yoda_core.meshing import COL_ESP

    calls = []
    real_esp = meshing_mod.compute_coulomb_potential

    def spy_esp(*args, **kwargs):
        calls.append((args, kwargs))
        return real_esp(*args, **kwargs)

    monkeypatch.setattr(meshing_mod, "compute_coulomb_potential", spy_esp)
    atoms, bonds = system
    active = list(range(len(atoms)))

    # Surface with non-ESP color mode must NOT trigger ESP calculation
    res_cpk = build_mesh(atoms, bonds, active, MeshParams(rep=REP_SURFACE, color_mode=COL_CPK, smooth_iters=0))
    assert res_cpk is not None
    assert len(calls) == 0
    assert 'ESP' not in res_cpk.poly.point_data

    # Cartoon with non-ESP color mode must NOT trigger ESP calculation
    res_cartoon = build_mesh(atoms, bonds, active, MeshParams(rep=REP_CARTOON, color_mode=COL_CHAIN))
    assert res_cartoon is not None
    assert len(calls) == 0
    assert 'ESP' not in res_cartoon.poly.point_data

    # Surface with COL_ESP MUST compute ESP and attach point data
    res_esp = build_mesh(atoms, bonds, active, MeshParams(rep=REP_SURFACE, color_mode=COL_ESP, smooth_iters=0))
    assert res_esp is not None
    assert len(calls) == 1
    assert 'ESP' in res_esp.poly.point_data
    assert res_esp.tmesh.visual.vertex_colors.shape == (len(res_esp.tmesh.vertices), 4)


def test_trimesh_conversion_deferred_until_export_or_taubin(system, monkeypatch):
    """Regression (QW-2): polydata_to_trimesh must only run when Taubin smoothing or lazy tmesh export needs it."""
    import yoda_core.meshing as meshing_mod

    calls = []
    real_conv = meshing_mod.polydata_to_trimesh

    def spy_conv(*args, **kwargs):
        calls.append(1)
        return real_conv(*args, **kwargs)

    monkeypatch.setattr(meshing_mod, "polydata_to_trimesh", spy_conv)
    atoms, bonds = system
    active = list(range(len(atoms)))

    # Non-surface rep: no trimesh conversion during build_mesh
    res_sf = build_mesh(atoms, bonds, active, MeshParams(rep=REP_SPACEFILL, color_mode=COL_CPK))
    assert res_sf is not None and res_sf.n_faces > 0
    assert len(calls) == 0
    assert res_sf._tmesh is None

    # Accessing .tmesh (for export) triggers conversion once and caches it
    tm1 = res_sf.tmesh
    tm2 = res_sf.tmesh
    assert tm1 is tm2
    assert len(calls) == 1
    assert len(tm1.vertices) == res_sf.poly.n_points

    # Surface with smooth_iters=0: no trimesh conversion during build_mesh
    calls.clear()
    res_surf_raw = build_mesh(atoms, bonds, active, MeshParams(rep=REP_SURFACE, color_mode=COL_CPK, smooth_iters=0))
    assert res_surf_raw is not None and res_surf_raw.n_faces > 0
    assert len(calls) == 0
    assert res_surf_raw._tmesh is None

    # Surface with smooth_iters > 0 (Taubin required): converts during build_mesh and caches for export
    calls.clear()
    res_surf_smooth = build_mesh(atoms, bonds, active, MeshParams(rep=REP_SURFACE, color_mode=COL_CPK, smooth_iters=2))
    assert res_surf_smooth is not None and res_surf_smooth.n_faces > 0
    assert len(calls) == 1
    assert res_surf_smooth._tmesh is not None
    _ = res_surf_smooth.tmesh
    assert len(calls) == 1


def test_surface_narrow_band_watertight_across_large_extent_and_scale():
    """MV-1: Narrow-band voxel splatting stays watertight even when grid spacing scales up, and runs fast."""
    import time

    # Wide molecule (>180 A span) forces spacing to grow; padding must still keep mesh watertight
    coords = np.array([[0.0, 0.0, 0.0], [190.0, 0.0, 0.0], [95.0, 95.0, 0.0]], dtype=float)
    lines = [atom_line(i + 1, 'CA', 'ALA', 'A', i + 1, *p, elem='C') for i, p in enumerate(coords)]
    atoms_wide = PDBParser.parse_text("\n".join(lines) + "\n")
    res_wide = build_mesh(atoms_wide, [], range(len(atoms_wide)), MeshParams(rep=REP_SURFACE, smooth_iters=0))
    assert res_wide is not None
    assert res_wide.tmesh.is_watertight and res_wide.tmesh.volume > 0

    # Scale test: 3,000 atoms in a compact globular box
    rng = np.random.default_rng(11)
    pts = rng.uniform(0.0, 40.0, size=(3000, 3))
    lines_big = [atom_line(i + 1, 'C', 'LIG', 'A', 1, *p, elem='C', het=True) for i, p in enumerate(pts)]
    atoms_big = PDBParser.parse_text("\n".join(lines_big) + "\n")
    t0 = time.perf_counter()
    res_big = build_mesh(atoms_big, [], range(len(atoms_big)), MeshParams(rep=REP_SURFACE, smooth_iters=0))
    elapsed = time.perf_counter() - t0
    assert res_big is not None and res_big.n_faces > 0
    assert res_big.tmesh.is_watertight and res_big.tmesh.volume > 0
    assert elapsed < 10.0
