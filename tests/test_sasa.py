"""Unit and GUI integration tests for the Solvent-Accessible Surface Area (SASA / RSA) engine."""
import math
from pathlib import Path
import numpy as np
import pytest

import app
from tests.helpers import atom_line, ca_pdb, helix_ca
from yoda_core.constants import ELEMENTS
from yoda_core.meshing import COL_SASA, REP_CARTOON, REP_SURFACE, MeshParams, build_mesh
from yoda_core.sasa import (
    MAX_SASA,
    PROBE_RADIUS,
    classify_rsa,
    classify_rsa_label,
    compute_atomic_sasa,
    compute_residue_sasa,
    compute_sasa,
    fibonacci_sphere,
    rsa_to_rgb,
    rsa_to_rgb01,
    sasa_atom_colors,
)
from yoda_core.structure import parse_structure_text

FIXTURE_1CRN = Path(__file__).resolve().parent / "fixtures" / "1CRN.pdb"


def test_isolated_single_carbon_atom():
    """1. İzole Tek Atom Doğrulaması:
    Tek bir izole karbon atomu için SASA ~= 4 * pi * (R_C + 1.4)^2 olduğunu %1 hata payıyla doğrular.
    """
    r_c = ELEMENTS['C']['vdw']  # 1.70 A
    expected_sasa = 4.0 * math.pi * ((r_c + PROBE_RADIUS) ** 2)

    carbon_atom = [{
        'name': 'CA',
        'res_name': 'ALA',
        'elem': 'C',
        'chain': 'A',
        'resi': 1,
        'x': 0.0,
        'y': 0.0,
        'z': 0.0,
        'category': 'polymer',
    }]

    for n_pts in (92, 256):
        sasa_arr = compute_atomic_sasa(carbon_atom, probe_radius=1.4, n_points=n_pts)
        assert len(sasa_arr) == 1
        rel_err = abs(sasa_arr[0] - expected_sasa) / expected_sasa
        assert rel_err < 0.01, (
            f"Isolated C SASA ({sasa_arr[0]:.4f}) deviated from 4*pi*(R_C+1.4)^2 "
            f"({expected_sasa:.4f}) by {rel_err * 100:.3f}%"
        )


def test_overlapping_two_atoms():
    """2. Örtüşen İkili Atom Doğrulaması:
    Birbirine çok yakın iki atomda ortak temas yüzeyinin kapandığını ve toplam alanın
    2 * SASA_izole değerinden belirgin şekilde küçük olduğunu doğrular.
    """
    r_c = ELEMENTS['C']['vdw']  # 1.70 A
    r_tot = r_c + PROBE_RADIUS  # 3.10 A
    sasa_isolated = 4.0 * math.pi * (r_tot ** 2)

    # C-C covalent bond distance d = 1.54 A
    d = 1.54
    two_overlapping = [
        {'name': 'CA', 'res_name': 'ALA', 'elem': 'C', 'chain': 'A', 'resi': 1,
         'x': 0.0, 'y': 0.0, 'z': 0.0, 'category': 'polymer'},
        {'name': 'CB', 'res_name': 'ALA', 'elem': 'C', 'chain': 'A', 'resi': 1,
         'x': d, 'y': 0.0, 'z': 0.0, 'category': 'polymer'},
    ]

    for n_pts in (92, 256):
        sasa_pair = compute_atomic_sasa(two_overlapping, probe_radius=1.4, n_points=n_pts)
        total_pair_sasa = float(np.sum(sasa_pair))

        # Must be significantly smaller than 2 * SASA_isolated
        assert total_pair_sasa < 0.70 * (2.0 * sasa_isolated), (
            f"Overlapping pair SASA ({total_pair_sasa:.2f}) should be much less than "
            f"2 * SASA_isolated ({2.0 * sasa_isolated:.2f})"
        )
        # Symmetry: two identical carbon atoms must have nearly identical SASA
        assert abs(sasa_pair[0] - sasa_pair[1]) / sasa_isolated < 0.05

        # Analytical spherical cap check: each atom loses cap of height h = R_tot - d/2
        # Accessible area per sphere = 2 * pi * R_tot * (R_tot + d/2)
        analytical_each = 2.0 * math.pi * r_tot * (r_tot + 0.5 * d)
        rel_diff = abs(sasa_pair[0] - analytical_each) / analytical_each
        assert rel_diff < 0.05

    # Separated beyond 2 * R_tot (> 6.20 A): no overlap, total SASA == 2 * SASA_isolated
    two_separated = [
        {'name': 'CA', 'res_name': 'ALA', 'elem': 'C', 'chain': 'A', 'resi': 1,
         'x': 0.0, 'y': 0.0, 'z': 0.0, 'category': 'polymer'},
        {'name': 'CB', 'res_name': 'ALA', 'elem': 'C', 'chain': 'A', 'resi': 2,
         'x': 10.0, 'y': 0.0, 'z': 0.0, 'category': 'polymer'},
    ]
    sasa_sep = compute_atomic_sasa(two_separated, probe_radius=1.4, n_points=92)
    assert np.isclose(np.sum(sasa_sep), 2.0 * sasa_isolated, rtol=1e-6)


def test_crambin_1crn_hydrophobic_vs_charged():
    """3. Standart Protein Doğrulaması (1CRN - Crambin):
    Krambin yapısında hidrofobik çekirdek kalıntılarının (Ile35, Phe13, Ala9, Ala27, Cys3/4/16/26/32)
    gömülü (<20% RSA), yüklü kalıntıların (Arg17, Glu23, Asp43) ise suya açık çıktığını; ayrıca
    küresel hidrofobik çekirdek / yüklü kabuk modelinde Leu/Ile/Val kalıntılarının gömülü ve
    Arg/Lys/Asp kalıntılarının açık çıktığını doğrular.
    """
    pdb_text = FIXTURE_1CRN.read_text(encoding="utf-8")
    atoms, _ = parse_structure_text(pdb_text, filename_hint="1CRN.pdb")
    assert len(atoms) > 300

    sasa_report = compute_sasa(atoms, probe_radius=1.4, n_points=92)
    assert sasa_report['total_sasa'] > 1000.0
    assert sasa_report['polar_sasa'] > 0.0
    assert sasa_report['apolar_sasa'] > 0.0

    residues = sasa_report['residues']
    assert len(residues) == 46  # Crambin has 46 amino acid residues
    by_resi = {r['resi']: r for r in residues}

    # Verify known buried hydrophobic core residues in 1CRN (Ile35, Phe13, Ala9, Ala27, Cys3, Cys4, Cys26, Cys32)
    core_hydrophobic_resis = [3, 4, 9, 13, 16, 26, 27, 32, 35]
    core_rsas = [by_resi[i]['rsa'] for i in core_hydrophobic_resis]
    assert all(r < 20.0 for r in core_rsas), f"1CRN core residues should all be buried (<20% RSA): {core_rsas}"
    assert by_resi[35]['res_name'] == 'ILE' and by_resi[35]['class'] == 'buried'

    # Verify surface charged residues in 1CRN (Arg17, Glu23, Asp43) are solvent-exposed
    exposed_charged_resis = [17, 23, 43]
    charged_rsas = [by_resi[i]['rsa'] for i in exposed_charged_resis]
    assert all(r > 30.0 for r in charged_rsas), f"1CRN surface charged residues should be exposed: {charged_rsas}"
    assert by_resi[43]['res_name'] == 'ASP' and by_resi[43]['class'] == 'highly_exposed'
    assert np.mean(charged_rsas) > np.mean(core_rsas)

    # Also verify a globular core-shell structure where LEU, ILE, VAL form the buried core
    # and ARG, LYS, ASP form the solvent-exposed exterior shell
    core_shell_atoms = []
    # Core residues: LEU-1, ILE-2, VAL-3 tightly packed at the origin
    core_defs = [('LEU', 1, (0.0, 0.0, 0.0)), ('ILE', 2, (1.5, 0.0, 0.0)), ('VAL', 3, (0.0, 1.5, 0.0))]
    for rname, resi, (cx, cy, cz) in core_defs:
        for k, aname in enumerate(('N', 'CA', 'C', 'O', 'CB', 'CG1', 'CD1')):
            core_shell_atoms.append({
                'name': aname, 'res_name': rname, 'elem': 'C' if aname.startswith('C') else aname[0],
                'chain': 'A', 'resi': resi,
                'x': cx + 0.4 * (k % 2), 'y': cy + 0.4 * ((k // 2) % 2), 'z': cz + 0.4 * (k // 4),
                'category': 'polymer',
            })
    # Surrounding cage of atoms at r = 2.8 A burying the hydrophobic core, plus exterior ARG-4, LYS-5, ASP-6
    cage_dirs = fibonacci_sphere(36)
    for idx_pt, u in enumerate(cage_dirs):
        core_shell_atoms.append({
            'name': 'CA', 'res_name': 'ALA', 'elem': 'C', 'chain': 'A', 'resi': 10 + idx_pt,
            'x': float(0.5 + 2.8 * u[0]), 'y': float(0.5 + 2.8 * u[1]), 'z': float(2.8 * u[2]),
            'category': 'polymer',
        })
    ext_defs = [('ARG', 4, (12.0, 0.0, 0.0)), ('LYS', 5, (0.0, 12.0, 0.0)), ('ASP', 6, (0.0, 0.0, 12.0))]
    for rname, resi, (ex, ey, ez) in ext_defs:
        for k, (aname, el) in enumerate((('N', 'N'), ('CA', 'C'), ('C', 'C'), ('O', 'O'), ('CB', 'C'), ('NZ', 'N'))):
            core_shell_atoms.append({
                'name': aname, 'res_name': rname, 'elem': el, 'chain': 'A', 'resi': resi,
                'x': ex + 1.4 * k, 'y': ey, 'z': ez, 'category': 'polymer',
            })

    cs_rep = compute_sasa(core_shell_atoms, probe_radius=1.4, n_points=92)
    cs_by_name = {}
    for r in cs_rep['residues']:
        cs_by_name.setdefault(r['res_name'], []).append(r['rsa'])

    liv_rsa = [val for nm in ('LEU', 'ILE', 'VAL') for val in cs_by_name[nm]]
    rkd_rsa = [val for nm in ('ARG', 'LYS', 'ASP') for val in cs_by_name[nm]]
    assert all(r < 20.0 for r in liv_rsa), f"Core Leu/Ile/Val should be buried (<20% RSA), got {liv_rsa}"
    assert all(r >= 50.0 for r in rkd_rsa), f"Surface Arg/Lys/Asp should be highly exposed (>=50% RSA), got {rkd_rsa}"


def test_rsa_classification_and_polar_apolar_breakdown():
    """Verify RSA thresholds (<20% buried, 20-50% partially exposed, >=50% highly exposed),
    polar/apolar SASA sums, solvent exclusion, and Fibonacci sphere properties.
    """
    # Fibonacci sphere unit vectors check
    pts92 = fibonacci_sphere(92)
    pts256 = fibonacci_sphere(256)
    assert pts92.shape == (92, 3)
    assert pts256.shape == (256, 3)
    norms = np.linalg.norm(pts256, axis=1)
    assert np.allclose(norms, 1.0, atol=1e-7)

    # Classification boundary checks
    assert classify_rsa(0.0) == 'buried'
    assert classify_rsa(19.99) == 'buried'
    assert classify_rsa(20.0) == 'partially_exposed'
    assert classify_rsa(49.99) == 'partially_exposed'
    assert classify_rsa(50.0) == 'highly_exposed'
    assert classify_rsa(85.0) == 'highly_exposed'
    assert "Gömülü" in classify_rsa_label(10.0, lang='tr')
    assert "Buried" in classify_rsa_label(10.0, lang='en')

    # Solvent exclusion test: adding HOH around an atom should not reduce its SASA when ignore_solvent=True
    solute_plus_water = [
        {'name': 'N', 'res_name': 'ALA', 'elem': 'N', 'chain': 'A', 'resi': 1,
         'x': 0.0, 'y': 0.0, 'z': 0.0, 'category': 'polymer'},
        {'name': 'CA', 'res_name': 'ALA', 'elem': 'C', 'chain': 'A', 'resi': 1,
         'x': 3.5, 'y': 0.0, 'z': 0.0, 'category': 'polymer'},
        {'name': 'O', 'res_name': 'HOH', 'elem': 'O', 'chain': 'A', 'resi': 101,
         'x': 0.0, 'y': 1.8, 'z': 0.0, 'category': 'solvent', 'is_het': True},
    ]
    res_info = compute_sasa(solute_plus_water, ignore_solvent=True)
    assert res_info['atomic_sasa'][2] == 0.0
    assert res_info['polar_sasa'] > 0.0
    assert res_info['apolar_sasa'] > 0.0
    assert np.isclose(res_info['total_sasa'], res_info['polar_sasa'] + res_info['apolar_sasa'], atol=1e-2)


def test_sasa_colors_and_meshing_integration():
    """Verify RSA colour mapping (buried=orange/yellow, exposed=cyan/light blue) and build_mesh."""
    rgb01 = rsa_to_rgb01(np.array([5.0, 35.0, 80.0]))
    assert rgb01.shape == (3, 3)
    # Buried (RSA=5%): Orange/Amber -> Red > Blue
    assert rgb01[0, 0] > 0.85 and rgb01[0, 2] < 0.25
    # Exposed (RSA=80%): Cyan/Light Blue -> Blue & Green > Red
    assert rgb01[2, 2] > 0.80 and rgb01[2, 1] > 0.70 and rgb01[2, 0] < 0.30

    rgb_u8 = rsa_to_rgb(np.array([5.0, 80.0]))
    assert rgb_u8.dtype == np.uint8
    assert rgb_u8.shape == (2, 3)

    helix = helix_ca(10)
    atoms = [
        {
            'name': 'CA', 'res_name': 'ALA', 'elem': 'C', 'chain': 'A', 'resi': i + 1,
            'x': float(x), 'y': float(y), 'z': float(z), 'category': 'polymer', 'is_ca': True,
        }
        for i, (x, y, z) in enumerate(helix)
    ]
    params = MeshParams(rep=REP_CARTOON, color_mode=COL_SASA, thickness=1.0)
    mesh_res = build_mesh(atoms, [], list(range(len(atoms))), params)
    assert mesh_res is not None
    assert 'RGB' in mesh_res.poly.point_data


def test_gui_sasa_color_mode_and_structure_report(qapp):
    """Verify ViewerWindow SASA/RSA color mode (index 7) and Biophysical Structure Report HTML."""
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer
    try:
        pdb_text = FIXTURE_1CRN.read_text(encoding="utf-8")
        v.load_pdb_text(pdb_text, "1CRN", filename_hint="1CRN.pdb")

        # Verify combo_color has 8 items and index 7 is SASA / RSA
        assert v.combo_color.count() == 8
        assert "SASA" in v.combo_color.itemText(7)

        # Select SASA / RSA color mode (index 7)
        v.combo_color.setCurrentIndex(7)
        v.rebuild_scene()
        assert v.main_mesh_actor is not None
        assert v.plotter.renderer.legend is not None

        # Verify Biophysical Structure Report includes SASA & RSA metrics and top 10 lists
        report_html = v.build_structure_report_html()
        assert "Solvent-Accessible Surface Area (SASA &amp; RSA)" in report_html
        assert "Total Molecular SASA:" in report_html
        assert "Polar SASA (N, O):" in report_html
        assert "Apolar SASA (C, S):" in report_html
        assert "Top 10 Most Solvent-Exposed Residues:" in report_html
        assert "Top 10 Most Buried Core Residues:" in report_html
    finally:
        v.close()
        hw.close()
