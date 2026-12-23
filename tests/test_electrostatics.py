"""Unit and GUI integration tests for the Electrostatic Surface Potential (ESP) engine."""
import sys
import numpy as np
import pytest
from PySide6.QtWidgets import QApplication

import app
from tests.helpers import ca_pdb, helix_ca, atom_line
from yoda_core.electrostatics import (
    AMBER_PARTIAL_CHARGES, FORMAL_CHARGES, assign_charges,
    compute_coulomb_potential, esp_to_rgb, get_partial_charge,
)
from yoda_core.meshing import (
    COL_ESP, REP_CARTOON, REP_SURFACE, MeshParams, build_mesh,
)


def test_basic_charge_potential_na_and_cl():
    """1. Temel Yük Testi: NA+ etrafında phi > 0, CL- etrafında phi < 0."""
    # Sphere of surface points around origin at radius 2.0 A
    theta = np.linspace(0, 2 * np.pi, 16, endpoint=False)
    phi = np.linspace(0, np.pi, 8)
    th_grid, ph_grid = np.meshgrid(theta, phi)
    r = 2.0
    pts = np.column_stack([
        r * np.sin(ph_grid.ravel()) * np.cos(th_grid.ravel()),
        r * np.sin(ph_grid.ravel()) * np.sin(th_grid.ravel()),
        r * np.cos(ph_grid.ravel())
    ]).astype(np.float32)

    # Positive ion NA+ at origin
    na_atom = [{'name': 'NA', 'res_name': 'NA', 'elem': 'NA', 'category': 'inorganic',
                'x': 0.0, 'y': 0.0, 'z': 0.0, 'het': True}]
    q_na = assign_charges(na_atom)
    assert np.isclose(q_na[0], 1.0)
    coords_na = np.array([[0.0, 0.0, 0.0]], dtype=np.float32)
    pot_na = compute_coulomb_potential(pts, coords_na, q_na, dielectric=78.5)
    assert np.all(pot_na > 0.0), "All points around NA+ must have positive potential"

    # Negative ion CL- at origin
    cl_atom = [{'name': 'CL', 'res_name': 'CL', 'elem': 'CL', 'category': 'inorganic',
                'x': 0.0, 'y': 0.0, 'z': 0.0, 'het': True}]
    q_cl = assign_charges(cl_atom)
    assert np.isclose(q_cl[0], -1.0)
    coords_cl = np.array([[0.0, 0.0, 0.0]], dtype=np.float32)
    pot_cl = compute_coulomb_potential(pts, coords_cl, q_cl, dielectric=78.5)
    assert np.all(pot_cl < 0.0), "All points around CL- must have negative potential"

    # Divalent cations MG2+ and ZN2+
    for ion in ('MG', 'ZN', 'CA'):
        atom = [{'name': ion, 'res_name': ion, 'elem': ion, 'category': 'inorganic',
                 'x': 0.0, 'y': 0.0, 'z': 0.0, 'het': True}]
        q_ion = assign_charges(atom)
        assert np.isclose(q_ion[0], 2.0)
        pot_ion = compute_coulomb_potential(pts, coords_na, q_ion, dielectric=78.5)
        assert np.all(pot_ion > pot_na), f"Divalent {ion}2+ must yield higher potential than NA+"


def test_dipole_gradient_asp_lys():
    """2. Dipol Testi: Yan yana duran ASP (asidik) ve LYS (bazik) kalıntıları arasında zıt kutup gradyanı."""
    # Place ASP centered around (-6, 0, 0) and LYS around (+6, 0, 0)
    asp_atoms = [
        {'name': 'N', 'res_name': 'ASP', 'elem': 'N', 'chain': 'A', 'resi': 1, 'x': -7.0, 'y': 0.0, 'z': 0.0},
        {'name': 'CA', 'res_name': 'ASP', 'elem': 'C', 'chain': 'A', 'resi': 1, 'x': -6.5, 'y': 0.0, 'z': 0.0},
        {'name': 'C', 'res_name': 'ASP', 'elem': 'C', 'chain': 'A', 'resi': 1, 'x': -6.0, 'y': 0.0, 'z': 0.0},
        {'name': 'O', 'res_name': 'ASP', 'elem': 'O', 'chain': 'A', 'resi': 1, 'x': -6.0, 'y': 1.0, 'z': 0.0},
        {'name': 'CB', 'res_name': 'ASP', 'elem': 'C', 'chain': 'A', 'resi': 1, 'x': -6.5, 'y': -1.0, 'z': 0.0},
        {'name': 'CG', 'res_name': 'ASP', 'elem': 'C', 'chain': 'A', 'resi': 1, 'x': -6.5, 'y': -2.0, 'z': 0.0},
        {'name': 'OD1', 'res_name': 'ASP', 'elem': 'O', 'chain': 'A', 'resi': 1, 'x': -7.0, 'y': -2.5, 'z': 0.0},
        {'name': 'OD2', 'res_name': 'ASP', 'elem': 'O', 'chain': 'A', 'resi': 1, 'x': -6.0, 'y': -2.5, 'z': 0.0},
    ]
    lys_atoms = [
        {'name': 'N', 'res_name': 'LYS', 'elem': 'N', 'chain': 'A', 'resi': 2, 'x': 6.0, 'y': 0.0, 'z': 0.0},
        {'name': 'CA', 'res_name': 'LYS', 'elem': 'C', 'chain': 'A', 'resi': 2, 'x': 6.5, 'y': 0.0, 'z': 0.0},
        {'name': 'C', 'res_name': 'LYS', 'elem': 'C', 'chain': 'A', 'resi': 2, 'x': 7.0, 'y': 0.0, 'z': 0.0},
        {'name': 'O', 'res_name': 'LYS', 'elem': 'O', 'chain': 'A', 'resi': 2, 'x': 7.0, 'y': 1.0, 'z': 0.0},
        {'name': 'CB', 'res_name': 'LYS', 'elem': 'C', 'chain': 'A', 'resi': 2, 'x': 6.5, 'y': -1.0, 'z': 0.0},
        {'name': 'CG', 'res_name': 'LYS', 'elem': 'C', 'chain': 'A', 'resi': 2, 'x': 6.5, 'y': -2.0, 'z': 0.0},
        {'name': 'CD', 'res_name': 'LYS', 'elem': 'C', 'chain': 'A', 'resi': 2, 'x': 6.5, 'y': -3.0, 'z': 0.0},
        {'name': 'CE', 'res_name': 'LYS', 'elem': 'C', 'chain': 'A', 'resi': 2, 'x': 6.5, 'y': -4.0, 'z': 0.0},
        {'name': 'NZ', 'res_name': 'LYS', 'elem': 'N', 'chain': 'A', 'resi': 2, 'x': 6.5, 'y': -5.0, 'z': 0.0},
    ]
    all_atoms = asp_atoms + lys_atoms
    q = assign_charges(all_atoms)
    coords = np.array([[a['x'], a['y'], a['z']] for a in all_atoms], dtype=np.float32)

    # Net charges should be -1.0 for ASP and +1.0 for LYS
    q_asp_sum = np.sum(q[:len(asp_atoms)])
    q_lys_sum = np.sum(q[len(asp_atoms):])
    assert np.isclose(q_asp_sum, -1.0)
    assert np.isclose(q_lys_sum, 1.0)

    # Probe points along the dipole bridge between -4 A and +4 A along x-axis
    x_line = np.linspace(-4.0, 4.0, 9, dtype=np.float32)
    pts_bridge = np.column_stack([x_line, np.zeros_like(x_line), np.zeros_like(x_line)])
    pot_bridge = compute_coulomb_potential(pts_bridge, coords, q, dielectric=78.5)

    # Point near ASP should be negative
    assert pot_bridge[0] < 0.0, f"Potential near ASP should be negative, got {pot_bridge[0]}"
    # Point near LYS should be positive
    assert pot_bridge[-1] > 0.0, f"Potential near LYS should be positive, got {pot_bridge[-1]}"
    # Monotonic gradient along the bridge: potential increases from ASP to LYS
    diffs = np.diff(pot_bridge)
    assert np.all(diffs > 0), f"Potential must monotonically increase from ASP to LYS: {pot_bridge}"


def test_unknown_atom_safety():
    """3. Bilinmeyen Atom Güvenliği: Bilinmeyen HETATM atomları 0.0 formal yük almalı ve çökmeye yol açmamalı."""
    # Unknown atom in unknown residue
    unknown_atom = {
        'name': 'FOO1',
        'res_name': 'UNX',
        'elem': 'Xx',
        'category': 'organic',
        'het': True,
        'x': 5.0, 'y': 5.0, 'z': 5.0
    }
    chg = get_partial_charge(
        res_name=unknown_atom['res_name'],
        atom_name=unknown_atom['name'],
        elem=unknown_atom['elem'],
        is_het=True
    )
    assert chg == 0.0

    # Charge assignment for a list containing standard and unknown atoms
    mixed_atoms = [
        unknown_atom,
        {'name': 'CA', 'res_name': 'ALA', 'elem': 'C', 'chain': 'A', 'resi': 1, 'x': 0, 'y': 0, 'z': 0},
        {'name': 'Z99', 'res_name': 'LIG', 'elem': 'Zz', 'category': 'organic', 'het': True, 'x': 1, 'y': 1, 'z': 1},
    ]
    q = assign_charges(mixed_atoms)
    assert q[0] == 0.0
    assert q[2] == 0.0

    # Potential calculation with unknown atoms completes without error
    pts = np.array([[0.0, 0.0, 2.0]], dtype=np.float32)
    coords = np.array([[a['x'], a['y'], a['z']] for a in mixed_atoms], dtype=np.float32)
    pot = compute_coulomb_potential(pts, coords, q)
    assert len(pot) == 1
    assert not np.isnan(pot[0])


def test_nucleic_acid_charges_and_aliases():
    """Test nucleic acids partial charges and phosphate aliases (O1P/OP1)."""
    # DNA nucleotide DA
    q_p = get_partial_charge('DA', 'P')
    q_op1 = get_partial_charge('DA', 'OP1')
    q_o1p = get_partial_charge('DA', 'O1P')
    assert np.isclose(q_p, 1.1659)
    assert np.isclose(q_op1, -0.7761)
    assert np.isclose(q_o1p, -0.7761)

    # RNA nucleotide A
    q_rna_o2p = get_partial_charge('A', 'O2P')
    assert np.isclose(q_rna_o2p, -0.7761)


def test_dielectric_models_and_clamping():
    """Test constant vs distance-dependent dielectric and clamping bounds [-10, +10]."""
    pts = np.array([[0.0, 0.0, 0.5]], dtype=np.float32)
    coords = np.array([[0.0, 0.0, 0.0]], dtype=np.float32)
    q = np.array([10.0], dtype=np.float32)  # Huge charge to trigger clamping

    # Clamping test
    pot = compute_coulomb_potential(pts, coords, q, dielectric=4.0, clamp=(-10.0, 10.0))
    assert pot[0] == 10.0

    # Negative clamping
    q_neg = np.array([-10.0], dtype=np.float32)
    pot_neg = compute_coulomb_potential(pts, coords, q_neg, dielectric=4.0, clamp=(-10.0, 10.0))
    assert pot_neg[0] == -10.0

    # Distance-dependent dielectric eps(r) = 4r
    pot_dist = compute_coulomb_potential(
        surface_points=np.array([[0.0, 0.0, 5.0]], dtype=np.float32),
        atom_coords=coords,
        charges=np.array([1.0], dtype=np.float32),
        dielectric='distance_dependent'
    )
    assert pot_dist[0] > 0.0


def test_esp_to_rgb_colormap():
    """Verify symmetric red-white-blue RGB values."""
    vals = np.array([-10.0, 0.0, 10.0], dtype=np.float32)
    rgb = esp_to_rgb(vals)
    # Min -> Red (#ef4444: 239, 68, 68)
    assert rgb[0, 0] > 200 and rgb[0, 1] < 100 and rgb[0, 2] < 100
    # Neutral -> White (#ffffff: 255, 255, 255)
    assert np.all(rgb[1] > 250)
    # Max -> Blue (#3b82f6: 59, 130, 246)
    assert rgb[2, 0] < 100 and rgb[2, 2] > 200


def test_meshing_build_mesh_esp_surface():
    """Verify build_mesh attaches ESP scalars when Surface rep or COL_ESP is requested."""
    helix = helix_ca(10)
    atoms = []
    for i, (x, y, z) in enumerate(helix):
        atoms.append({
            'name': 'CA',
            'res_name': 'ALA' if i % 2 == 0 else 'LYS',
            'elem': 'C',
            'chain': 'A',
            'resi': i + 1,
            'x': float(x), 'y': float(y), 'z': float(z),
            'category': 'polymer'
        })
    active = list(range(len(atoms)))

    # Surface mesh with COL_ESP
    params = MeshParams(rep=REP_SURFACE, color_mode=COL_ESP, thickness=1.0)
    res = build_mesh(atoms, [], active, params)
    assert res is not None
    assert 'ESP' in res.poly.point_data
    assert len(res.poly.point_data['ESP']) == res.poly.n_points
    assert np.min(res.poly.point_data['ESP']) >= -10.0
    assert np.max(res.poly.point_data['ESP']) <= 10.0


def test_gui_esp_color_mode_actor_and_legend(qapp):
    """4. GUI Entegrasyon Testi: ViewerWindow üzerinde ESP renk modu seçildiğinde aktör ve lejant doğrulanır."""
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer
    try:
        pdb_txt = (
            "MODEL        1\n"
            + ca_pdb(helix_ca(12), chain="A")
            + atom_line(20, "C1", "LIG", "A", 100, 10.0, 10.0, 10.0, elem="C", het=True)
            + "\nENDMDL\n"
        )
        v.load_pdb_text(pdb_txt, "1ESP")
        assert v.combo_color.count() >= 7

        # Select ESP color mode (index 6: ⚡ Elektrostatik Potansiyel (ESP))
        v.combo_color.setCurrentIndex(6)
        v.rebuild_scene()

        # Verify main mesh actor was created without error
        assert v.main_mesh_actor is not None

        # Verify scalar bar was added to the scene
        assert len(v.plotter.scalar_bars) >= 1
        assert "ESP (k_B T / e)" in v.plotter.scalar_bars

        # Switch back to another color mode (e.g. CPK = 0) and verify scalar bar is removed
        v.combo_color.setCurrentIndex(0)
        v.rebuild_scene()
        assert "ESP (k_B T / e)" not in v.plotter.scalar_bars

    finally:
        v.close()
        hw.close()


def test_arg_and_hip_amber_partial_charge_sums():
    """Regression (QW-1): ARG and HIP AMBER all-atom partial charges must sum to +1.00e."""
    arg_sum = sum(AMBER_PARTIAL_CHARGES['ARG'].values())
    hip_sum = sum(AMBER_PARTIAL_CHARGES['HIP'].values())
    assert arg_sum == pytest.approx(1.0, abs=1e-4)
    assert hip_sum == pytest.approx(1.0, abs=1e-4)

    for res_name in ('ARG', 'HIP'):
        atoms = [
            {
                'name': atom_name,
                'res_name': res_name,
                'elem': 'H' if atom_name.startswith('H') else atom_name[0],
                'chain': 'A',
                'resi': 1,
                'x': 0.0, 'y': 0.0, 'z': 0.0,
                'category': 'polymer',
            }
            for atom_name in AMBER_PARTIAL_CHARGES[res_name]
        ]
        charges = assign_charges(atoms)
        assert float(np.sum(charges)) == pytest.approx(1.0, abs=1e-4)


def test_polyatomic_po4_so4_and_modified_residue_ca_hetatm_charges():
    """Regression (QW-1): PO4 sums to -3e, SO4 sums to -2e, and HETATM alpha-carbon CA is not +2e Calcium."""
    po4_atoms = [
        {'name': 'P', 'res_name': 'PO4', 'elem': 'P', 'category': 'inorganic', 'het': True, 'x': 0.0, 'y': 0.0, 'z': 0.0},
        {'name': 'O1', 'res_name': 'PO4', 'elem': 'O', 'category': 'inorganic', 'het': True, 'x': 1.5, 'y': 0.0, 'z': 0.0},
        {'name': 'O2', 'res_name': 'PO4', 'elem': 'O', 'category': 'inorganic', 'het': True, 'x': -1.5, 'y': 0.0, 'z': 0.0},
        {'name': 'O3', 'res_name': 'PO4', 'elem': 'O', 'category': 'inorganic', 'het': True, 'x': 0.0, 'y': 1.5, 'z': 0.0},
        {'name': 'O4', 'res_name': 'PO4', 'elem': 'O', 'category': 'inorganic', 'het': True, 'x': 0.0, 'y': -1.5, 'z': 0.0},
    ]
    q_po4 = assign_charges(po4_atoms)
    assert q_po4[0] > 0.0
    assert np.all(q_po4[1:] < 0.0)
    assert float(np.sum(q_po4)) == pytest.approx(-3.0, abs=1e-4)

    so4_atoms = [
        {'name': 'S', 'res_name': 'SO4', 'elem': 'S', 'category': 'inorganic', 'het': True, 'x': 0.0, 'y': 0.0, 'z': 0.0},
        {'name': 'O1', 'res_name': 'SO4', 'elem': 'O', 'category': 'inorganic', 'het': True, 'x': 1.5, 'y': 0.0, 'z': 0.0},
        {'name': 'O2', 'res_name': 'SO4', 'elem': 'O', 'category': 'inorganic', 'het': True, 'x': -1.5, 'y': 0.0, 'z': 0.0},
        {'name': 'O3', 'res_name': 'SO4', 'elem': 'O', 'category': 'inorganic', 'het': True, 'x': 0.0, 'y': 1.5, 'z': 0.0},
        {'name': 'O4', 'res_name': 'SO4', 'elem': 'O', 'category': 'inorganic', 'het': True, 'x': 0.0, 'y': -1.5, 'z': 0.0},
    ]
    q_so4 = assign_charges(so4_atoms)
    assert q_so4[0] > 0.0
    assert np.all(q_so4[1:] < 0.0)
    assert float(np.sum(q_so4)) == pytest.approx(-2.0, abs=1e-4)

    # Modified HETATM residues (MSE, SEP, TPO) with alpha-carbon CA must NOT get Calcium +2.0e
    for mod_res in ('MSE', 'SEP', 'TPO'):
        assert get_partial_charge(mod_res, 'CA', elem='C', is_het=True) == 0.0
        assert get_partial_charge(mod_res, 'CA', elem='', is_het=True) == 0.0

    # Genuine monatomic Calcium ion must still get +2.0e
    assert get_partial_charge('CA', 'CA', elem='CA', is_het=True) == pytest.approx(2.0)
    assert get_partial_charge('CAL', 'CA', elem='CA', is_het=True) == pytest.approx(2.0)


def test_ckdtree_matches_bruteforce_and_cutoff_none_fallback():
    """MV-1: cKDTree cutoff path matches explicit brute-force and cutoff=None evaluates full range."""
    rng = np.random.default_rng(42)
    atom_coords = rng.uniform(-15.0, 15.0, size=(120, 3)).astype(np.float32)
    charges = rng.uniform(-0.8, 0.8, size=(120,)).astype(np.float32)
    surface_pts = rng.uniform(-16.0, 16.0, size=(60, 3)).astype(np.float32)
    # Include an exact-coincident point (distance == 0) to ensure MIN_DISTANCE clamping works
    surface_pts[0] = atom_coords[0]

    def _ref_coulomb(pts, coords, q, eps, cutoff, ionic_strength=0.0):
        diff = pts[:, None, :] - coords[None, :, :]
        d2 = np.sum(diff * diff, axis=-1)
        mask = (d2 <= cutoff * cutoff) if cutoff is not None else np.ones_like(d2, dtype=bool)
        eff_d2 = np.maximum(d2, 0.5 * 0.5)
        dist = np.sqrt(eff_d2)
        kappa = np.sqrt(ionic_strength) / 3.04 if ionic_strength > 0.0 else 0.0
        screen = np.exp(-kappa * dist) if kappa > 0.0 else 1.0
        if eps == 'distance_dependent':
            inv = np.where(mask, screen / (4.0 * eff_d2), 0.0)
        else:
            inv = np.where(mask, screen / (eps * dist), 0.0)
        return np.clip(560.4583 * (inv @ q), -10.0, 10.0).astype(np.float32)

    for dielectric in (78.5, 4.0, 'distance_dependent'):
        for cutoff in (10.0, None):
            got = compute_coulomb_potential(surface_pts, atom_coords, charges, dielectric=dielectric, cutoff=cutoff)
            ref = _ref_coulomb(surface_pts, atom_coords, charges, dielectric, cutoff)
            np.testing.assert_allclose(got, ref, atol=1e-4, rtol=1e-4)


def test_debye_huckel_ionic_screening_attenuation():
    """MV-1: Debye-Huckel screening reduces |phi| by exp(-kappa * r) and preserves ionic_strength=0."""
    coords = np.array([[0.0, 0.0, 0.0]], dtype=np.float32)
    q = np.array([1.0], dtype=np.float32)
    pts = np.array([[2.0, 0.0, 0.0], [6.0, 0.0, 0.0], [10.0, 0.0, 0.0]], dtype=np.float32)
    r = np.array([2.0, 6.0, 10.0], dtype=np.float32)

    pot_0 = compute_coulomb_potential(pts, coords, q, dielectric=78.5, ionic_strength=0.0)
    pot_phys = compute_coulomb_potential(pts, coords, q, dielectric=78.5, ionic_strength=0.15)
    pot_high = compute_coulomb_potential(pts, coords, q, dielectric=78.5, ionic_strength=0.50)

    kappa_phys = np.sqrt(0.15) / 3.04
    np.testing.assert_allclose(pot_phys, pot_0 * np.exp(-kappa_phys * r), atol=1e-5, rtol=1e-5)
    assert np.all(pot_0 > pot_phys)
    assert np.all(pot_phys > pot_high)
    assert np.all(pot_high > 0.0)

    # Full-range (cutoff=None) also applies Debye-Huckel identically
    pot_phys_full = compute_coulomb_potential(pts, coords, q, dielectric=78.5, cutoff=None, ionic_strength=0.15)
    np.testing.assert_allclose(pot_phys_full, pot_phys, atol=1e-5)

    with pytest.raises(ValueError):
        compute_coulomb_potential(pts, coords, q, ionic_strength=-0.1)
    with pytest.raises(ValueError):
        compute_coulomb_potential(pts, coords, q, dielectric=0.0)


def test_esp_ckdtree_scale_and_memory():
    """MV-1: Large ESP evaluation (8k charged atoms x 4k vertices) stays fast and low-memory."""
    import time
    import tracemalloc

    rng = np.random.default_rng(7)
    atom_coords = rng.uniform(0.0, 120.0, size=(8000, 3)).astype(np.float32)
    charges = rng.uniform(-0.5, 0.5, size=(8000,)).astype(np.float32)
    surface_pts = rng.uniform(0.0, 120.0, size=(4000, 3)).astype(np.float32)

    tracemalloc.start()
    t0 = time.perf_counter()
    pot = compute_coulomb_potential(
        surface_pts, atom_coords, charges, dielectric=78.5, cutoff=15.0, ionic_strength=0.15
    )
    elapsed = time.perf_counter() - t0
    _, peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    assert pot.shape == (4000,)
    assert np.all(np.isfinite(pot))
    assert elapsed < 5.0
    # Old brute-force chunked array would allocate >100 MB per chunk; cKDTree stays well below 64 MB
    assert peak_bytes < 64 * 1024 * 1024
