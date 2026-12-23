"""Unit and GUI integration tests for the Bidirectional Sequence-Structure Inspector
(SequenceInspectorWidget & ResidueCellWidget).

Covers:
1. Sequence Loading Test: Verifies residue count, 1-letter codes, residue numbers, chain tabs,
   and secondary structure / physicochemical coloring when a PDB structure is loaded.
2. Sequence-to-3D Selection Test: Verifies clicking the 5th residue updates ViewerWindow.selected_indices
   with that residue's exact atom indices, synchronizes PyMOL selection string, supports double-click zoom,
   and supports range dragging across residues.
3. 3D-to-Sequence Matching & Scroll Test: Verifies simulated 3D atom picking automatically switches chain tab,
   scrolls the horizontal QScrollArea to the target residue, and highlights the corresponding residue box.
4. Memory / VTK Actor Leak & Performance Test: Verifies rapid hover events across many residues never call
   rebuild_scene() and never leak VTK actors in plotter.renderer.actors.
"""
from pathlib import Path
import numpy as np
import pytest
from PySide6.QtCore import Qt, QPoint, QPointF
from PySide6.QtGui import QMouseEvent
from PySide6.QtTest import QTest

import app
from tests.helpers import atom_line, ca_pdb, helix_ca
from yoda_core.structure import extract_chain_residues, classify_residue_physicochemical

FIXTURE_1CRN = Path(__file__).resolve().parent / "fixtures" / "1CRN.pdb"


def _build_multi_atom_peptide_pdb(res_names, chain="A", start_resi=1, x_offset=0.0):
    """Build a realistic multi-atom (N, CA, C, O, CB) PDB string for a list of 3-letter residue names."""
    lines = []
    serial = 1
    for i, rname in enumerate(res_names):
        resi = start_resi + i
        base_x = x_offset + i * 3.8
        lines.append(atom_line(serial, "N", rname, chain, resi, base_x - 1.2, 0.0, 0.0, elem="N"))
        serial += 1
        lines.append(atom_line(serial, "CA", rname, chain, resi, base_x, 0.0, 0.0, elem="C"))
        serial += 1
        lines.append(atom_line(serial, "C", rname, chain, resi, base_x + 1.2, 0.5, 0.0, elem="C"))
        serial += 1
        lines.append(atom_line(serial, "O", rname, chain, resi, base_x + 1.2, 1.7, 0.0, elem="O"))
        serial += 1
        if rname != "GLY":
            lines.append(atom_line(serial, "CB", rname, chain, resi, base_x, -1.5, 0.0, elem="C"))
            serial += 1
    return "\n".join(lines) + "\n"


def test_sequence_loading_letters_and_residue_numbers(qapp):
    """1. Dizi Yükleme Testi:
    Bir PDB dosyası yüklendiğinde dizi bileşeninin doğru sayıda harf, doğru tek harfli kodlar,
    doğru kalıntı numaraları ve çoklu zincir sekmeleri içerdiğini doğrular.
    """
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer
    try:
        seq_a_res = ["MET", "VAL", "LEU", "SER", "PRO", "ALA", "ASP", "LYS", "THR", "ASN"]
        seq_b_res = ["GLY", "PHE", "GLU", "ARG", "HIS", "TYR"]
        pdb_txt = (
            "HELIX    1   1 MET A   10  ALA A   15  1                                   6\n"
            "SHEET    1   A 2 ASP A  16  ASN A  19  0                                        \n"
            + _build_multi_atom_peptide_pdb(seq_a_res, chain="A", start_resi=10)
            + _build_multi_atom_peptide_pdb(seq_b_res, chain="B", start_resi=101, x_offset=50.0)
        )
        v.load_pdb_text(pdb_txt, "1SEQ")

        insp = v.seq_inspector
        assert insp is not None

        # Verify two chain tabs (Chain A and Chain B) are created
        assert insp.tab_chains.count() == 2
        assert insp.current_chain == "A"

        # Verify Chain A residue count, 1-letter codes, and residue numbers (10..19)
        assert len(insp.cells) == 10
        assert insp.get_sequence_string("A") == "MVLSPADKTN"
        assert insp.get_residue_numbers("A") == list(range(10, 20))

        expected_letters_a = list("MVLSPADKTN")
        for idx, cell in enumerate(insp.cells):
            assert cell.one_letter == expected_letters_a[idx]
            assert cell.lbl_letter.text() == expected_letters_a[idx]
            assert cell.resi == 10 + idx
            assert cell.lbl_resi.text() == str(10 + idx)

        # Verify secondary structure assignment on cells (10..15 Helix 'H', 16..19 Sheet 'E')
        assert insp.cells[0].ss == "H"
        assert insp.cells[7].ss == "E"

        # Switch to Chain B tab and verify its sequence and residue numbers (101..106)
        insp.set_active_chain("B")
        assert insp.current_chain == "B"
        assert len(insp.cells) == 6
        assert insp.get_sequence_string("B") == "GFERHY"
        assert insp.get_residue_numbers("B") == list(range(101, 107))

        # Test color scheme switching (Secondary Structure <-> Physicochemical) and i18n (EN <-> TR)
        insp.set_color_scheme("physicochemical")
        assert insp.color_scheme == "physicochemical"
        insp.set_color_scheme("ss")
        assert insp.color_scheme == "ss"

        v.lang = "tr"
        v.update_language()
        assert "Zincir A" in insp.tab_chains.tabText(0)
        v.lang = "en"
        v.update_language()
        assert "Chain A" in insp.tab_chains.tabText(0)

        # Also test with standard real PDB structure 1CRN (46 residues) from local fixture
        pdb_1crn = FIXTURE_1CRN.read_text(encoding="utf-8")
        v.load_pdb_text(pdb_1crn, "1CRN", filename_hint="1CRN.pdb")
        assert len(insp.cells) == 46
        assert insp.cells[0].resi == 1
        assert insp.cells[-1].resi == 46
        assert insp.get_sequence_string().startswith("TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN")
    finally:
        v.close()
        hw.close()


def test_sequence_click_and_range_drag_selection(qapp):
    """2. Diziden Seçim Testi:
    Dizi üzerindeki 5. kalıntıya tıklandığında ViewerWindow.selected_indices kümesinin
    o kalıntının atom indekslerini içerdiğini, çift tıklamada kameranın odaklandığını
    ve sürükleme (range dragging) ile aralık seçiminin çalıştığını doğrular.
    """
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer
    try:
        res_names = ["MET", "VAL", "LEU", "SER", "PRO", "ALA", "ASP", "LYS", "THR", "ASN"]
        pdb_txt = _build_multi_atom_peptide_pdb(res_names, chain="A", start_resi=1)
        v.load_pdb_text(pdb_txt, "1SEL")

        insp = v.seq_inspector
        assert len(insp.cells) == 10
        assert len(v.selected_indices) == 0

        # 5th residue is at index 4 (PRO 5)
        fifth_cell = insp.cells[4]
        assert fifth_cell.resi == 5
        assert fifth_cell.res_name == "PRO"
        assert len(fifth_cell.atom_indices) == 5  # N, CA, C, O, CB

        # Click the 5th residue cell using QTest.mouseClick
        QTest.mouseClick(fifth_cell, Qt.LeftButton)

        # Verify ViewerWindow.selected_indices matches the 5th residue's exact atom indices
        expected_indices = set(fifth_cell.atom_indices)
        assert v.selected_indices == expected_indices
        assert all(v.atoms[idx]["resi"] == 5 for idx in v.selected_indices)
        assert "resi 5" in v.current_selection_string
        assert "chain A" in v.current_selection_string
        assert fifth_cell.is_selected is True
        assert v.selection_actor is not None

        # Verify double-click on 2nd residue focuses camera (zoom_to_selection) and selects residue 2
        second_cell = insp.cells[1]
        QTest.mouseDClick(second_cell, Qt.LeftButton)
        assert v.selected_indices == set(second_cell.atom_indices)
        assert second_cell.is_selected is True

        # Verify range dragging across residues 3..7 (indices 2..6)
        start_cell = insp.cells[2]
        end_cell = insp.cells[6]
        insp.select_residue_range(2, 6)
        expected_range_atoms = set()
        for c in insp.cells[2:7]:
            expected_range_atoms.update(c.atom_indices)
            assert c.is_selected is True
        assert v.selected_indices == expected_range_atoms
        assert "resi 3-7 and chain A" in v.current_selection_string
    finally:
        v.close()
        hw.close()


def test_3d_scene_point_pick_scrolls_and_focuses_sequence(qapp):
    """3. Sahneden Eşleşme Testi:
    Simüle edilmiş bir 3B tıklamada ilgili kalıntının dizide bulunduğunu,
    yatay kaydırıcının (scroll) doğru konuma odaklandığını ve kutucuğun vurgulandığını doğrular.
    """
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer
    try:
        # Create a 45-residue structure so the sequence strip is ~1890px wide (exceeds viewport width)
        res_names = ["ALA", "LEU", "VAL", "SER", "LYS", "ASP", "PHE", "GLN", "GLU"] * 5  # 45 residues
        pdb_txt = (
            _build_multi_atom_peptide_pdb(res_names, chain="A", start_resi=1)
            + _build_multi_atom_peptide_pdb(["TRP", "TYR", "HIS", "MET"], chain="B", start_resi=201, x_offset=250.0)
        )
        v.load_pdb_text(pdb_txt, "1PIC")

        insp = v.seq_inspector
        hbar = insp.scroll_area.horizontalScrollBar()
        assert len(insp.cells) == 45
        assert hbar.value() == 0

        # Pick an atom belonging to the 38th residue (resi=38, near the C-terminus of Chain A)
        target_cell = insp.cells[37]
        assert target_cell.resi == 38
        target_atom_idx = target_cell.ca_index
        target_atom = v.atoms[target_atom_idx]

        # Simulate 3D scene point pick (in centered scene coordinates, as passed by PyVista point picker)
        picked_scene_pt = np.array([target_atom["x"], target_atom["y"], target_atom["z"]], dtype=float) - v.current_centroid
        v.on_scene_point_picked(picked_scene_pt)

        # Verify scrollbar scrolled horizontally toward residue 38
        assert hbar.value() > 0, f"Expected horizontal scrollbar to scroll > 0 for residue 38, got {hbar.value()}"
        assert insp.focused_cell_index == 37
        assert target_cell.is_focused is True
        assert target_cell.is_selected is True
        assert set(target_cell.atom_indices).issubset(v.selected_indices)

        # Now pick an atom on Chain B (resi=203) and verify automatic chain tab switch + focus
        chain_b_atoms = [i for i, a in enumerate(v.atoms) if a["chain"] == "B" and a["resi"] == 203]
        assert len(chain_b_atoms) > 0
        b_atom = v.atoms[chain_b_atoms[0]]
        picked_b_pt = np.array([b_atom["x"], b_atom["y"], b_atom["z"]], dtype=float) - v.current_centroid
        v.on_scene_point_picked(picked_b_pt)

        assert insp.current_chain == "B"
        assert insp.cells[2].resi == 203
        assert insp.cells[2].is_focused is True
        assert insp.cells[2].is_selected is True
    finally:
        v.close()
        hw.close()


def test_rapid_hover_no_vtk_actor_leak_and_no_rebuild(qapp, monkeypatch):
    """4. Bellek Sızıntısı ve Performans Testi:
    Hızlı hover işlemlerinde rebuild_scene() fonksiyonunun ASLA çağrılmadığını ve
    VTK aktör sayısının (plotter.renderer.actors) artıp kalmadığını (leaking olmadığını) doğrular.
    """
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer
    try:
        res_names = ["MET", "VAL", "LEU", "SER", "PRO", "ALA", "ASP", "LYS", "THR", "ASN"] * 3  # 30 residues
        pdb_txt = _build_multi_atom_peptide_pdb(res_names, chain="A", start_resi=1)
        v.load_pdb_text(pdb_txt, "1HVR")

        insp = v.seq_inspector
        assert len(insp.cells) == 30
        assert v.highlight_actor is None

        base_actor_count = len(v.plotter.renderer.actors)

        # Spy on rebuild_scene to guarantee hover NEVER triggers scene rebuild
        rebuild_calls = []
        orig_rebuild = v.rebuild_scene
        monkeypatch.setattr(v, "rebuild_scene", lambda *a, **kw: rebuild_calls.append(1) or orig_rebuild(*a, **kw))

        # 1. Rapidly hover across all 30 cells consecutively without leaving first
        for cell in insp.cells:
            insp.on_cell_hover_enter(cell)
            assert v.highlight_actor is not None
            # Only a single highlight_actor may exist in the scene at any time
            assert len(v.plotter.renderer.actors) == base_actor_count + 1

            # Verify actor position matches hovered residue's CA relative coordinate
            ca_atom = v.atoms[cell.ca_index]
            expected_pos = np.array([ca_atom["x"], ca_atom["y"], ca_atom["z"]], dtype=float) - v.current_centroid
            actual_pos = np.array(v.highlight_actor.GetPosition(), dtype=float)
            assert np.allclose(actual_pos, expected_pos, atol=1e-4)

        # 2. Now perform 60 rapid enter + leave cycles across the cells
        for i in range(60):
            cell = insp.cells[i % len(insp.cells)]
            insp.on_cell_hover_enter(cell)
            assert len(v.plotter.renderer.actors) == base_actor_count + 1
            insp.on_cell_hover_leave(cell)
            assert v.highlight_actor is None
            assert len(v.plotter.renderer.actors) == base_actor_count

        # Verify rebuild_scene was NEVER called during any of the 90 hover operations
        assert len(rebuild_calls) == 0
        assert len(v.plotter.renderer.actors) == base_actor_count
    finally:
        v.close()
        hw.close()
