"""End-to-end GUI integration tests for app.py (HomeWindow, ViewerWindow,
StructuralAlignmentWindow, AlignmentWindow, MSAWindow, BlastWindow)."""
import sys
import pytest
from PySide6.QtWidgets import QApplication

import app
from tests.helpers import ca_pdb, helix_ca, atom_line


@pytest.fixture(scope="session")
def qapp():
    inst = QApplication.instance()
    if inst is None:
        inst = QApplication(sys.argv)
    return inst


def test_home_window_and_mnemonic_escaping(qapp):
    hw = app.HomeWindow()
    for lang_idx in (0, 1):
        hw.combo_lang.setCurrentIndex(lang_idx)
        # Ensure '&' in "3D Molecule && PDB Viewer" is escaped so no Alt+Space shortcut is created
        assert "&&" in hw.btn_viewer.text()
        assert hw.btn_viewer.shortcut().isEmpty()
    hw.close()


def test_viewer_window_opens_and_renders_all_modes_without_actor_leaks(qapp):
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer
    try:
        pdb_txt = (
            "MODEL        1\n"
            + ca_pdb(helix_ca(12), chain="A")
            + atom_line(20, "C1", "LIG", "A", 100, 10.0, 10.0, 10.0, elem="C", het=True)
            + "\nENDMDL\n"
            + "MODEL        2\n"
            + ca_pdb(helix_ca(12, phase=0.4), chain="A")
            + "ENDMDL\n"
        )
        v.load_pdb_text(pdb_txt, "1NMR")
        assert v.n_models == 2
        assert v.spin_model.isEnabled()

        # Switch to model 2 and back to 1
        v.spin_model.setValue(2)
        assert "Model 2/2" in v.last_load_info["label"]
        v.spin_model.setValue(1)

        # Verify all 6 color modes exist (including separated B-factor and AlphaFold pLDDT)
        assert v.combo_color.count() == 6

        # Test all shader modes (especially Toon/Silhouette mode 3) and color modes
        for sh in range(5):
            v.combo_shader.setCurrentIndex(sh)
            for col in (0, 2, 4, 5, 1):
                v.combo_color.setCurrentIndex(col)
                v.rebuild_scene()

        # After switching away from Toon (sh=4) and away from legend modes (col=1),
        # there should be no leaked silhouette or legend actors, only the 1 main mesh actor
        assert v.silhouette_actor is None
        assert len(v.plotter.renderer.actors) == 1

        # Test selection lifecycle & ensure selection halo actor never leaks across rebuilds
        v.combo_sel_type.setCurrentIndex(1)  # Residue Range
        v.combo_sel_val.setEditText("2-6, 10")
        v.build_and_execute_cmd("NEW")
        assert len(v.selected_indices) == 6
        assert v.selection_actor is not None

        # Rebuild scene while selection is active: old selection actor must be replaced, not leaked
        v.rebuild_scene()
        assert len(v.plotter.renderer.actors) == 2  # main_mesh_actor + selection_actor

        # Test Residue Name (Resn) and Custom/Spatial (PyMOL) selection modes
        v.combo_sel_type.setCurrentIndex(2)  # Resn
        v.combo_sel_val.setEditText("LIG")
        v.build_and_execute_cmd("OR")
        assert len(v.selected_indices) == 7

        v.combo_sel_type.setCurrentIndex(5)  # Custom PyMOL query
        v.combo_sel_val.setEditText("within 5.0 of organic")
        v.build_and_execute_cmd("NEW")
        assert len(v.selected_indices) >= 1

        # Test binding pocket quick-select button and biophysical Structure & Pocket Report
        v.select_binding_pocket()
        report_html = v.build_structure_report_html()
        assert "Radius of Gyration" in report_html
        assert "Polymer Chain Sequences" in report_html
        v.show_structure_report()
        assert hasattr(v, "_last_report_dialog") and v._last_report_dialog.isVisible()
        v._last_report_dialog.close()

        v.zoom_to_selection()
        v.clear_selection()
        assert v.selection_actor is None
        assert len(v.plotter.renderer.actors) == 1

        # Test IEEE-754 float slider-spinbox sync (e.g. 57 -> 0.57 -> 57, not 56)
        v.slider_thick.setValue(57)
        assert v.slider_thick.value() == 57
        assert abs(v.spin_thick.value() - 0.57) < 1e-6

        # Test presets execute cleanly
        v.apply_preset_publication()
        v.apply_preset_stick()
        v.apply_preset_vdw()
        v.apply_preset_print()
        assert v.combo_rep.currentIndex() == 3
    finally:
        v.go_home()
        hw.close()


def test_structural_alignment_window_protein_and_chains(qapp):
    hw = app.HomeWindow()
    hw.open_str_alignment()
    sa = hw.str_aligner
    try:
        atoms_a, _ = app.parse_structure_text(ca_pdb(helix_ca(16), chain="A"))
        atoms_b, _ = app.parse_structure_text(ca_pdb(helix_ca(16, phase=0.3), chain="B"))
        sa._set_atoms("A", atoms_a, "1AAA")
        sa._set_atoms("B", atoms_b, "1BBB")
        assert sa.combo_chain_a.count() == 2  # Auto + Chain A
        assert sa.combo_chain_b.count() == 2  # Auto + Chain B

        sa.run_alignment()
        assert sa.last_align_result is not None
        assert sa.last_align_result.rmsd < 0.05
        assert sa.last_align_result.tm_score > 0.99
        assert sa.btn_save_pdb.isEnabled()
        assert sa.btn_save_tsv.isEnabled()
    finally:
        sa.go_home()
        hw.close()


def test_pairwise_and_msa_and_blast_windows(qapp):
    hw = app.HomeWindow()

    # Pairwise AlignmentWindow (including HTML special characters in header)
    hw.open_alignment()
    aw = hw.aligner
    aw.txt_seq1.setPlainText(">Alpha_<tag>\nMVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSH")
    aw.txt_seq2.setPlainText(">Beta_&1\nMVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDLST")
    aw.run_alignment()
    html = aw.txt_browser.toPlainText()
    assert "Identity:" in html and "Similarity:" in html
    assert "Alpha_<tag>" in html
    aw.go_home()

    # MSAWindow (including <tag> characters in FASTA header to verify HTML escaping)
    hw.open_msa()
    mw = hw.msa_window
    mw.txt_fasta.setPlainText(
        ">Dup<Tag>\nMVLSPADKTNVKAAW\n>Dup<Tag>\nMVLSPADKTNVKAAW\n>Third\nMVLSGEDKSNIKAAW"
    )
    mw.run_msa()
    msa_txt = mw.txt_browser.toPlainText()
    assert "CLUSTAL multiple sequence alignment" in msa_txt
    assert "Dup<Tag>_2" in msa_txt
    assert mw.btn_exp_clustal.isEnabled()
    assert mw.btn_exp_fasta.isEnabled()
    mw.go_home()

    # BlastWindow
    hw.open_blast()
    bw = hw.blast_window
    bw.on_blast_finished("Query= test <gene_x> & score > 50")
    assert "<gene_x>" in bw.txt_browser.toPlainText()
    bw.cancel_blast()
    bw.go_home()
    hw.close()

