import sys
import os
import re
import html as _html
import hashlib
import threading
import time
import ctypes
import colorsys
from collections import OrderedDict
from typing import Any
import requests
import numpy as np
from PySide6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QDialog, QVBoxLayout, QHBoxLayout,
    QLabel, QLineEdit, QPushButton, QCheckBox, QSlider, QComboBox,
    QFileDialog, QMessageBox, QGroupBox, QScrollArea, QSplitter,
    QSpinBox, QDoubleSpinBox, QSplashScreen, QTextBrowser, QTextEdit,
    QTabBar, QFrame, QTableWidget, QTableWidgetItem, QHeaderView,
    QAbstractItemView, QProgressBar
)
from PySide6.QtGui import QPixmap, QIcon, QImage, QPainter, QColor, QBrush, QAction, QKeySequence
from PySide6.QtCore import Qt, QTimer, QThread, QObject, QRunnable, QThreadPool, Signal, QByteArray, QEvent
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtSvgWidgets import QSvgWidget
import pyvista as pv
from pyvistaqt import QtInteractor

if os.environ.get("QT_QPA_PLATFORM") == "offscreen":
    pv.OFF_SCREEN = True

import yoda_core.constants as _core_const
import yoda_core.structure as _core_str
import yoda_core.selection as _core_sel
import yoda_core.alignment as _core_aln
import yoda_core.structure_align as _core_str_aln
import yoda_core.meshing as _core_mesh
import yoda_core.pdb_io as _core_io
import yoda_core.sasa as _core_sasa
import yoda_core.interaction_2d as _core_i2d
import yoda_core.docking_io as _core_dock
import yoda_core.smiles_builder as _core_smiles
import yoda_core.trajectory as _core_traj
import yoda_core.morphing as _core_morph
from vtkmodules.util.numpy_support import numpy_to_vtk

ELEMENTS = _core_const.ELEMENTS
CHAIN_COLORS = _core_const.CHAIN_COLORS
WATER_RESIDUES = _core_const.WATER_RESIDUES
PLDDT_BINS = _core_const.PLDDT_BINS
RSA_BINS = _core_sasa.RSA_BINS
MAX_SASA = _core_sasa.MAX_SASA

PDBParser = _core_str.PDBParser
parse_structure_text = _core_str.parse_structure_text
format_pdb = _core_str.format_pdb
analyze_structure = _core_str.analyze_structure
extract_chain_residues = _core_str.extract_chain_residues
classify_residue_physicochemical = _core_str.classify_residue_physicochemical
compute_distance = _core_str.compute_distance
compute_angle = _core_str.compute_angle
compute_dihedral = _core_str.compute_dihedral
detect_non_covalent_interactions = _core_str.detect_non_covalent_interactions
detect_hydrogen_bonds = _core_str.detect_hydrogen_bonds
detect_salt_bridges = _core_str.detect_salt_bridges
detect_disulfide_bridges = _core_str.detect_disulfide_bridges
compute_sasa = _core_sasa.compute_sasa
compute_atomic_sasa = _core_sasa.compute_atomic_sasa
compute_residue_sasa = _core_sasa.compute_residue_sasa
project_ligand_2d = _core_i2d.project_ligand_2d
analyze_ligand_interactions = _core_i2d.analyze_ligand_interactions
generate_interaction_svg = _core_i2d.generate_interaction_svg
list_structure_ligands = _core_i2d.list_structure_ligands
DockingPose = _core_dock.DockingPose
PDBQTParser = _core_dock.PDBQTParser
parse_pdbqt = _core_dock.parse_pdbqt
parse_pdbqt_text = _core_dock.parse_pdbqt_text
parse_pdbqt_file = _core_dock.parse_pdbqt_file
affinity_to_rgb = _core_dock.affinity_to_rgb
compute_pose_colors = _core_dock.compute_pose_colors
build_pose_stick_mesh = _core_dock.build_pose_stick_mesh
analyze_pose_contacts = _core_dock.analyze_pose_contacts
SelectionEngine = _core_sel.SelectionEngine
SequenceAligner = _core_aln.SequenceAligner
MSAAligner = _core_aln.MSAAligner
format_alignment_blocks = _core_aln.format_alignment_blocks
parse_fasta = _core_aln.parse_fasta
StructuralAligner = _core_str_aln.StructuralAligner
write_alignment_table = _core_str_aln.write_alignment_table
fetch_structure = _core_io.fetch_structure
FetchError = _core_io.FetchError
build_mesh = _core_mesh.build_mesh
MeshParams = _core_mesh.MeshParams
cartoon_tubes = _core_mesh.cartoon_tubes
build_ligand_from_smiles = _core_smiles.build_ligand_from_smiles
SMILESParseError = _core_smiles.SMILESParseError
SMILES_TEMPLATES = _core_smiles.SMILES_TEMPLATES
Trajectory = _core_traj.Trajectory
compute_frame_rmsd = _core_traj.compute_frame_rmsd
compute_pairwise_rmsd = _core_traj.compute_pairwise_rmsd
compute_radius_of_gyration = _core_traj.compute_radius_of_gyration
compute_rmsf = _core_traj.compute_rmsf
MorphResult = _core_morph.MorphResult
interpolate_conformations = _core_morph.interpolate_conformations
match_structure_atoms = _core_morph.match_structure_atoms
relax_frame_geometry = _core_morph.relax_frame_geometry

# =====================================================================
# Çeviri Sözlüğü (i18n)
# Not: QPushButton, QGroupBox ve QLabel içinde '&' karakteri Qt tarafından
# kısayol (mnemonic) olarak yorumlandığından '&&' şeklinde kaçışlı yazılır.
# =====================================================================
TRANSLATIONS = {
    'en': {
        'app_title': "Yoda Studio",
        'lang_label': "Language / Dil:",
        'home_welcome': "Welcome to Yoda Studio",
        'btn_tool_viewer': "🧬 3D Molecule && PDB Viewer",
        'btn_tool_align': "🧬 Pairwise Sequence Alignment",
        'btn_tool_str_align': "🧩 Structural Alignment (3D)",
        'btn_tool_msa': "📊 Multiple Sequence Alignment (MSA)",
        'btn_tool_blast': "🔍 NCBI BLAST Search",
        'menu_file': "File",
        'menu_home': "Back to Home",
        'menu_add_smiles': "Add Molecule from SMILES...",
        'menu_exit': "Exit",
        'menu_help': "Help",
        'menu_about': "About Yoda Studio",
        'about_title': "About Yoda Studio",
        'about_text': """<h2>Yoda Studio</h2>
                      <p><b>Coder:</b> A. Kerem Uysal<br>
                      <b>Lab:</b> Kuybiigst-M</p>
                      <hr>
                      <p><b>License:</b> MIT License</p>
                      <p>Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software...</p>""",
        'grp_overview': "Overview",
        'ov_title': "Yoda Studio - 3D Viewer",
        'ov_subtitle': "Load a structure, switch representations, and export publishable views.",
        'ov_source_empty': "Source: nothing loaded yet",
        'ov_source_loaded': "Source: {source}",
        'ov_structure_empty': "Structure: waiting for a PDB / mmCIF file",
        'ov_structure_loaded': "Structure: {atoms} atoms | {poly} polymer | {lig} ligands",
        'ov_meta_empty': "Metadata: waiting for PDB / mmCIF header",
        'ov_meta_loaded': "Method: {method} | Res: {res} | Class: {classification}",
        'ov_render_summary': "View: {rep} | {color} | {theme}",
        'ov_mesh_empty': "Mesh: no generated surface yet",
        'ov_mesh_summary': "Mesh: {faces} faces | {watertight}",
        'ov_theme_dark': "Dark canvas",
        'ov_theme_light': "Light canvas",
        'ov_mesh_watertight': "watertight",
        'ov_mesh_not_watertight': "needs cleanup",
        'btn_struct_report': "📊 Structure && Pocket Report",
        'struct_report_title': "Biophysical Structure & Pocket Report",
        'btn_interaction_2d': "🗺️ 2D Interaction Diagram",
        'interaction_2d_title': "2D Ligand Interaction Diagram (PoseView)",
        'lbl_select_ligand': "Ligand:",
        'lbl_pocket_cutoff': "Pocket Cutoff (Å):",
        'chk_diagram_dark': "Dark Canvas",
        'btn_save_svg_2d': "💾 Save as SVG",
        'btn_save_png_2d': "📸 Save as PNG (300 DPI)",
        'chk_interactions': "🔗 Show Non-Covalent Interactions",
        'seq_inspector_title': "🧬 Sequence-Structure Inspector",
        'seq_color_label': "Color:",
        'seq_color_modes': [
            "Secondary Structure (Helix / Sheet / Coil)",
            "Physicochemical (Charged / Hydrophobic / Polar)"
        ],
        'seq_empty': "Load a structure to inspect its primary sequence.",
        'seq_chain_tab': "Chain {chain} ({count})",
        'seq_info_hover': "Chain {chain} | {resn} {resi} ({letter}) | SS: {ss} | {phys}",
        'seq_info_selected': "Selected: {count} residues ({atoms} atoms)",
        'seq_ss_helix': "Helix",
        'seq_ss_sheet': "Sheet",
        'seq_ss_coil': "Coil",
        'seq_phys_hydrophobic': "Hydrophobic",
        'seq_phys_charged_pos': "Charged (+)",
        'seq_phys_charged_neg': "Charged (-)",
        'seq_phys_polar': "Polar",
        'seq_phys_nucleic': "Nucleic",
        'seq_phys_other': "Other",
        'grp_ruler': "7. Distance && Angle Ruler",
        'lbl_ruler_mode': "Mode:",
        'ruler_mode_dist': "Distance (2 Atoms)",
        'ruler_mode_angle': "Bond Angle (3 Atoms)",
        'ruler_mode_dihedral': "Dihedral / Torsion (4 Atoms)",
        'btn_ruler_apply': "Measure Atom Indices",
        'btn_ruler_clear': "Clear Ruler",
        'lbl_ruler_atom1': "Atom 1: {atom}",
        'lbl_ruler_atom2': "Atom 2: {atom}",
        'lbl_ruler_atom3': "Atom 3: {atom}",
        'lbl_ruler_atom4': "Atom 4: {atom}",
        'lbl_ruler_result_dist': "Distance: {dist:.3f} Å",
        'lbl_ruler_result_angle': "Angle: {angle:.2f}° (Leg 1: {d1:.2f} Å, Leg 2: {d2:.2f} Å)",
        'lbl_ruler_result_dihedral': "Dihedral: {dihedral:.2f}° (d12: {d1:.2f} Å, d23: {d2:.2f} Å, d34: {d3:.2f} Å)",
        'lbl_ruler_empty': "Click 3D atoms or enter indices below",
        'grp_docking': "8. Molecular Docking (Pose Viewer)",
        'btn_load_pdbqt': "📂 Open .pdbqt Pose File",
        'btn_docking_show_all': "👁️ Show All",
        'btn_docking_clear': "🗑️ Clear",
        'docking_col_mode': "Mode #",
        'docking_col_affinity': "Affinity (kcal/mol)",
        'docking_col_rmsd': "RMSD l.b. (Å)",
        'docking_col_visible': "Visible",
        'docking_status_empty': "No .pdbqt docking poses loaded.",
        'docking_status_loaded': "Loaded {count} poses ({source}) | Best ΔG: {best:.2f} kcal/mol",
        'docking_contacts_info': "Pocket Contacts: {pocket} residues | H-Bonds: {hbonds}",
        'docking_contacts_no_receptor': "Active Poses: {active}/{total} (Load receptor PDB/CIF for pocket contacts)",
        'grp_presets': "🌟 Quick PyMOL Presets",
        'pre_pub': "📝 Publication Ribbon",
        'pre_print': "🖨️ 3D Print Surface",
        'pre_stick': "🧪 Ball && Stick",
        'pre_vdw': "☁️ VDW Volume",
        'grp_load': "1. Load Structure (PDB / mmCIF / AlphaFold)",
        'pdb_placeholder': "PDB or UniProt ID (e.g. 1CRN, 6LU7, P69905)",
        'btn_fetch': "Fetch",
        'btn_file': "Open Local .pdb / .cif File",
        'lbl_model': "NMR Model:",
        'status_empty': "No molecule loaded yet.",
        'status_fetching': "Fetching {code} from server...",
        'status_loaded': "Loaded: {label} | Total: {total} atoms",
        'grp_rep': "2. Model && Coloring",
        'lbl_rep': "Visual Model:",
        'rep_modes': [
            "Cartoon / Ribbon",
            "Ball & Stick",
            "Spacefill (VDW)",
            "Molecular Surface",
            "Wireframe (Bonds)"
        ],
        'lbl_color': "Color Scheme:",
        'color_modes': [
            "CPK Element Colors",
            "Rainbow (N -> C Spectrum)",
            "By Chain",
            "PyMOL Emerald Green",
            "B-factor (Flexibility)",
            "pLDDT (AlphaFold Confidence)",
            "⚡ Electrostatic Potential (ESP)",
            "💧 Solvent Accessibility (SASA / RSA)"
        ],
        'lbl_shader': "Shading && Shader:",
        'shader_modes': [
            "✨ Cinematic PBR (Studio)",
            "💎 Glossy / Specular (PyMOL)",
            "🔬 Scientific Matte (Mol*)",
            "🖋️ Outline / Toon (Cel)",
            "💡 Flat (Unlit)"
        ],
        'grp_comp': "3. Components",
        'chk_polymer': "Main Chain (Polymer / Protein / DNA)",
        'chk_organic': "Organic Groups (Ligands)",
        'chk_inorganic': "Inorganic Ions",
        'chk_solvent': "Solvent (Water - HOH)",
        'grp_settings': "4. Appearance && Settings",
        'lbl_thick': "Model Thickness / Size:",
        'lbl_sat': "Color Saturation:",
        'lbl_smooth': "Taubin Smoothing (Iter):",
        'btn_bg': "🌗 Toggle Background",
        'chk_autorotate': "🔄 Auto-Rotate Camera",
        'grp_exp': "5. Export && Render",
        'btn_stl': "STL (3D Print)",
        'btn_obj': "OBJ",
        'btn_ply': "PLY",
        'btn_png': "📸 Save HD Image (PNG / SVG)",
        'grp_cmd': "6. Selection Builder && Query",
        'sel_types': [
            "Chain",
            "Residue Range (Resi)",
            "Residue Name (Resn)",
            "Atom Name",
            "Element",
            "Custom / Spatial (PyMOL)"
        ],
        'btn_sel_new': "New Selection",
        'btn_sel_and': "+ AND",
        'btn_sel_or': "+ OR",
        'btn_sel_pocket': "🎯 Binding Pocket",
        'btn_sel_zoom': "🔍 Zoom to Selection",
        'btn_sel_clear': "Clear",
        'cmd_log_empty': "No atoms selected.",
        'cmd_log_success': "Selected {count} atoms.",
        'sa_title': "Pairwise Sequence Alignment",
        'lbl_seq1': "Sequence A (FASTA / Raw):",
        'lbl_seq2': "Sequence B (FASTA / Raw):",
        'lbl_seq_mode': "Alignment Algorithm:",
        'seq_modes': ["Global (Needleman-Wunsch / Gotoh)", "Local (Smith-Waterman / Gotoh)"],
        'lbl_gap_open': "Gap Open Penalty:",
        'lbl_gap_ext': "Gap Extend Penalty:",
        'btn_align': "Run Alignment",
        'dlg_align_res': "Alignment Result",
        'dlg_align_score': "Alignment Score",
        'err_seq_empty': "Please enter both sequences.",
        'msa_title': "Multiple Sequence Alignment (MSA)",
        'grp_msa_in': "Input Sequences (FASTA format)",
        'btn_run_msa': "Run Progressive MSA (UPGMA + Profile)",
        'btn_exp_clustal': "💾 Export Clustal (.aln)",
        'btn_exp_fasta': "💾 Export Aligned FASTA (.fasta)",
        'err_msa_format': "Please provide at least 2 sequences in FASTA format (>Header\nSequence).",
        'blast_title': "NCBI BLAST Search",
        'grp_blast_in': "Query Sequence",
        'lbl_blast_prog': "Program:",
        'lbl_blast_db': "Database:",
        'btn_run_blast': "Submit to NCBI BLAST",
        'btn_cancel_blast': "⏹ Cancel Search",
        'blast_status_idle': "Ready to search.",
        'blast_status_cancelled': "Search cancelled.",
        'err_blast_empty': "Please enter a query sequence.",
        'str_title': "Structural Alignment (3D)",
        'grp_str_a': "Structure A (Target / Reference)",
        'grp_str_b': "Structure B (Mobile)",
        'lbl_chain_sel': "Chain:",
        'chain_auto': "Auto (Best TM-Score)",
        'btn_run_str_align': "Run Structural Alignment (Iterative Kabsch)",
        'btn_save_aligned_pdb': "💾 Save Aligned PDB (Structure B)",
        'btn_save_align_tsv': "📊 Export Residue Distances (.tsv)",
        'lbl_rmsd': "RMSD: {rmsd:.3f} Å (Matched {cnt} CA atoms)",
        'lbl_rmsd_empty': "RMSD: Not aligned yet",
        'err_str_missing': "Please load both Structure A and Structure B.",
        'err_str_align': "Alignment failed. Not enough common backbone atoms.",
        'dlg_err_code': "Please enter a valid 4-character PDB code (e.g. 1CRN) or UniProt ID (e.g. P69905).",
        'dlg_err_no_atoms': "No readable atoms found.",
        'dlg_err_no_mesh': "No model found to export.",
        'dlg_success': "Success",
        'dlg_saved': "File saved successfully:\n{path}\n\n{status}\nPolygon Count: {faces}",
        'dlg_watertight': "✅ Model is Manifold / Watertight",
        'dlg_not_watertight': "⚠️ Model exported to slicer.",
        'dlg_img_saved': "High-resolution image saved:\n{path}",
        'dlg_error': "Error",
        'smiles_dialog_title': "Generate 3D Ligand from SMILES",
        'smiles_lbl_template': "Predefined Molecule Template:",
        'smiles_template_custom': "-- Custom SMILES / Enter manually --",
        'smiles_lbl_input': "SMILES String:",
        'smiles_placeholder': "e.g. CC(=O)Oc1ccccc1C(=O)O (Aspirin)",
        'smiles_lbl_name': "Ligand Code / Name:",
        'smiles_lbl_placement': "3D Placement:",
        'smiles_place_protein': "Center on Loaded Protein / Binding Pocket",
        'smiles_place_origin': "Place at Origin (0, 0, 0)",
        'btn_generate_3d': "⚡ Generate 3D Molecule",
        'smiles_err_title': "SMILES Parsing Error",
        'smiles_err_empty': "Please enter a valid SMILES formula.",
        'smiles_success_title': "3D Ligand Generated",
        'smiles_success_msg': "Ligand '{name}' successfully generated with {count} atoms and added to the scene.",
        'traj_title': "Trajectory && NMR Ensemble Player",
        'traj_rewind': "⏮ Rewind",
        'traj_play': "▶ Play",
        'traj_pause': "⏸ Pause",
        'traj_end': "⏭ End",
        'traj_loop': "🔁 Loop",
        'traj_fps': "FPS",
        'traj_single_model': "Single Model",
        'traj_info': "Frame: {frame}/{total} | RMSD: {rmsd:.2f} Å",
        'btn_tool_morph': "🌀 Conformational Morphing (Transition)",
        'morph_dialog_title': "Conformational Transition & Morphing Wizard",
        'morph_grp_a': "1. Starting Conformation (Structure A / Apo)",
        'morph_grp_b': "2. Target Conformation (Structure B / Holo)",
        'morph_btn_use_active': "📌 Use Active Viewer Structure",
        'morph_grp_params': "3. Interpolation & Physics Parameters",
        'morph_lbl_frames': "Number of Frames:",
        'morph_lbl_loop': "Trajectory Loop:",
        'morph_loop_oneway': "A → B (One-Way)",
        'morph_loop_bounce': "A → B → A (Bounce / Oscillation)",
        'morph_lbl_pacing': "Trajectory Pacing:",
        'morph_pacing_sinusoidal': "Sinusoidal (Ease-in / Ease-out)",
        'morph_pacing_linear': "Linear Interpolation",
        'morph_lbl_filter': "Atom Matching:",
        'morph_filter_auto': "Auto (All Shared Atoms)",
        'morph_filter_backbone': "Backbone Only (N, CA, C, O)",
        'morph_chk_prealign': "Rigid Superposition (Kabsch Pre-Alignment)",
        'morph_chk_relax': "Clash & Bond Length Relaxation (>10% Strain)",
        'morph_btn_generate': "🌀 Calculate Morph Trajectory",
        'morph_btn_preview': "▶ Play in 3D Scene",
        'morph_btn_export': "💾 Export Multi-Model PDB...",
        'morph_status_computing': "Calculating Kabsch alignment and intermediate frames...",
        'morph_summary_empty': "Select two structures and click 'Calculate Morph Trajectory'.",
        'morph_summary_ready': "Trajectory Ready: {frames} frames | {atoms} matched atoms | Endpoints RMSD: {rmsd} Å",
        'morph_err_missing_structures': "Please provide both Structure A and Structure B.",
        'morph_err_failed': "Conformational morphing failed:",
        'morph_saved_success': "Multi-model PDB successfully saved:",
        'btn_cancel_task': "Cancel",
        'status_computing_scene': "Building 3D scene...",
        'status_loading_structure': "Loading structure...",
        'status_computing_report': "Computing biophysical report...",
        'status_computing_interactions': "Analyzing non-covalent interactions...",
        'status_computing_docking': "Updating docking poses...",
        'status_computing_msa': "Running Multiple Sequence Alignment...",
        'status_task_cancelled': "Cancelled"
    },
    'tr': {
        'app_title': "Yoda Studio",
        'lang_label': "Dil / Language:",
        'home_welcome': "Yoda Studio'ya Hoş Geldiniz",
        'btn_tool_viewer': "🧬 3B Molekül && PDB Görüntüleyici",
        'btn_tool_align': "🧬 İkili Dizi Hizalama (Pairwise)",
        'btn_tool_str_align': "🧩 Yapısal Hizalama (3B Structural)",
        'btn_tool_msa': "📊 Çoklu Dizi Hizalama (MSA)",
        'btn_tool_blast': "🔍 NCBI BLAST Arama",
        'menu_file': "Dosya",
        'menu_home': "Ana Menüye Dön",
        'menu_add_smiles': "SMILES'tan Molekül Ekle...",
        'menu_exit': "Çıkış",
        'menu_help': "Yardım",
        'menu_about': "Yoda Studio Hakkında",
        'about_title': "Yoda Studio Hakkında",
        'about_text': """<h2>Yoda Studio</h2>
                      <p><b>Geliştirici:</b> A. Kerem Uysal<br>
                      <b>Laboratuvar:</b> Kuybiigst-M</p>
                      <hr>
                      <p><b>Lisans:</b> MIT Lisansı</p>
                      <p>Bu yazılımın bir kopyasını ve ilişkili belgelendirme dosyalarını elde eden herkese ücretsiz olarak kullanım, kopyalama, değiştirme ve dağıtma izni verilmektedir...</p>""",
        'grp_overview': "Genel Bakış",
        'ov_title': "Yoda Studio - 3B Görüntüleyici",
        'ov_subtitle': "Bir yapı yükle, gösterim modunu değiştir ve yayınlanabilir çıktılar al.",
        'ov_source_empty': "Kaynak: henüz hiçbir şey yüklenmedi",
        'ov_source_loaded': "Kaynak: {source}",
        'ov_structure_empty': "Yapı: bir PDB / mmCIF dosyası bekleniyor",
        'ov_structure_loaded': "Yapı: {atoms} atom | {poly} polimer | {lig} ligand",
        'ov_meta_empty': "Üstveri: PDB / mmCIF başlığı bekleniyor",
        'ov_meta_loaded': "Yöntem: {method} | Çözünürlük: {res} | Sınıf: {classification}",
        'ov_render_summary': "Görünüm: {rep} | {color} | {theme}",
        'ov_mesh_empty': "Mesh: henüz üretilmiş yüzey yok",
        'ov_mesh_summary': "Mesh: {faces} yüz | {watertight}",
        'ov_theme_dark': "Koyu tuval",
        'ov_theme_light': "Açık tuval",
        'ov_mesh_watertight': "su geçirmez",
        'ov_mesh_not_watertight': "temizleme gerekiyor",
        'btn_struct_report': "📊 Yapı && Bağlanma Cebi Raporu",
        'struct_report_title': "Biyofiziksel Yapı ve Bağlanma Cebi Raporu",
        'btn_interaction_2d': "🗺️ 2B Etkileşim Haritası",
        'interaction_2d_title': "2B Ligand Etkileşim Haritası (PoseView)",
        'lbl_select_ligand': "Ligand:",
        'lbl_pocket_cutoff': "Cep Mesafesi (Å):",
        'chk_diagram_dark': "Koyu Tuval",
        'btn_save_svg_2d': "💾 SVG Olarak Kaydet",
        'btn_save_png_2d': "📸 PNG Olarak Kaydet (300 DPI)",
        'chk_interactions': "🔗 Kovalent Olmayan Etkileşimler",
        'seq_inspector_title': "🧬 Eşzamanlı Dizi-Yapı Gezinti Çubuğu",
        'seq_color_label': "Renk:",
        'seq_color_modes': [
            "İkincil Yapı (Sarmal / Tabaka / İlmek)",
            "Fizikokimyasal (Yüklü / Hidrofobik / Polar)"
        ],
        'seq_empty': "Birincil diziyi incelemek için bir yapı yükleyin.",
        'seq_chain_tab': "Zincir {chain} ({count})",
        'seq_info_hover': "Zincir {chain} | {resn} {resi} ({letter}) | SS: {ss} | {phys}",
        'seq_info_selected': "Seçili: {count} kalıntı ({atoms} atom)",
        'seq_ss_helix': "Sarmal (Helix)",
        'seq_ss_sheet': "Tabaka (Sheet)",
        'seq_ss_coil': "İlmek (Coil)",
        'seq_phys_hydrophobic': "Hidrofobik",
        'seq_phys_charged_pos': "Pozitif Yüklü (+)",
        'seq_phys_charged_neg': "Negatif Yüklü (-)",
        'seq_phys_polar': "Polar",
        'seq_phys_nucleic': "Nükleik",
        'seq_phys_other': "Diğer",
        'grp_ruler': "7. Mesafe && Açı Cetveli",
        'lbl_ruler_mode': "Mod:",
        'ruler_mode_dist': "Mesafe (2 Atom)",
        'ruler_mode_angle': "Bağ Açısı (3 Atom)",
        'ruler_mode_dihedral': "Dihedral / Torsiyon (4 Atom)",
        'btn_ruler_apply': "Atom İndekslerini Ölç",
        'btn_ruler_clear': "Cetveli Temizle",
        'lbl_ruler_atom1': "Atom 1: {atom}",
        'lbl_ruler_atom2': "Atom 2: {atom}",
        'lbl_ruler_atom3': "Atom 3: {atom}",
        'lbl_ruler_atom4': "Atom 4: {atom}",
        'lbl_ruler_result_dist': "Mesafe: {dist:.3f} Å",
        'lbl_ruler_result_angle': "Açı: {angle:.2f}° (Kol 1: {d1:.2f} Å, Kol 2: {d2:.2f} Å)",
        'lbl_ruler_result_dihedral': "Dihedral: {dihedral:.2f}° (d12: {d1:.2f} Å, d23: {d2:.2f} Å, d34: {d3:.2f} Å)",
        'lbl_ruler_empty': "3B sahnede atomlara tıklayın veya indeks girin",
        'grp_docking': "8. Moleküler Yerleştirme (Docking)",
        'btn_load_pdbqt': "📂 .pdbqt Pose Dosyası Aç",
        'btn_docking_show_all': "👁️ Tümünü Göster",
        'btn_docking_clear': "🗑️ Temizle",
        'docking_col_mode': "Mod #",
        'docking_col_affinity': "Afinite (kcal/mol)",
        'docking_col_rmsd': "RMSD l.b. (Å)",
        'docking_col_visible': "Görünür",
        'docking_status_empty': "Henüz .pdbqt yerleştirme dosyası yüklenmedi.",
        'docking_status_loaded': "{count} pose yüklendi ({source}) | En İyi ΔG: {best:.2f} kcal/mol",
        'docking_contacts_info': "Cep Teması: {pocket} kalıntı | H-Bağları: {hbonds}",
        'docking_contacts_no_receptor': "Aktif Pose: {active}/{total} (Cep teması için reseptör PDB/CIF yükleyin)",
        'grp_presets': "🌟 PyMOL Şablonları",
        'pre_pub': "📝 Yayın Karikatürü",
        'pre_print': "🖨️ 3B Baskı Yüzeyi",
        'pre_stick': "🧪 Atomik Çubuk",
        'pre_vdw': "☁️ VDW Hacmi",
        'grp_load': "1. Yapı Yükle (PDB / mmCIF / AlphaFold)",
        'pdb_placeholder': "PDB veya UniProt Kodu (örn. 1CRN, 6LU7, P69905)",
        'btn_fetch': "İndir",
        'btn_file': "Yerel .pdb / .cif Dosyası Aç",
        'lbl_model': "NMR Modeli:",
        'status_empty': "Henüz molekül yüklenmedi.",
        'status_fetching': "{code} sunucudan indiriliyor...",
        'status_loaded': "Yüklendi: {label} | Toplam: {total} atom",
        'grp_rep': "2. Model && Renklendirme",
        'lbl_rep': "Görsel Model:",
        'rep_modes': [
            "Karikatür / Şerit (Ribbon / Cartoon)",
            "Çubuk (Ball & Stick)",
            "Küre (Spacefill / VDW)",
            "Moleküler Yüzey (Surface)",
            "Tel Kafes (Wireframe)"
        ],
        'lbl_color': "Renk Şeması:",
        'color_modes': [
            "CPK Element Renkleri",
            "Gökkuşağı (N -> C Spectrum)",
            "Zincir Bazlı (By Chain)",
            "PyMOL Zümrüt Yeşili",
            "B-Faktörü (Esneklik / Sıcaklık)",
            "pLDDT (AlphaFold Güven Skoru)",
            "⚡ Elektrostatik Potansiyel (ESP)",
            "💧 Çözücü Erişilebilirliği (SASA / RSA)"
        ],
        'lbl_shader': "Gölgelendirme && Shader:",
        'shader_modes': [
            "✨ Sinematik PBR (Studio)",
            "💎 Parlak / Cilalı (PyMOL)",
            "🔬 Bilimsel Mat (Mol*)",
            "🖋️ Çizgisel / Toon (Cel)",
            "💡 Düz (Işıksız)"
        ],
        'grp_comp': "3. Bileşenler",
        'chk_polymer': "Ana Zincir (Polimer / Protein / DNA)",
        'chk_organic': "Organik Gruplar (Ligandlar)",
        'chk_inorganic': "İnorganik İyonlar",
        'chk_solvent': "Çözücü (Su Molekülleri - HOH)",
        'grp_settings': "4. Görünüm && 3B Baskı Ayarları",
        'lbl_thick': "Model Kalınlığı / Boyut:",
        'lbl_sat': "Renk Doygunluğu:",
        'lbl_smooth': "Taubin Yüzey Yumuşatma (İter):",
        'btn_bg': "🌗 Arka Planı Değiştir",
        'chk_autorotate': "🔄 Otomatik Döndür (Animasyon)",
        'grp_exp': "5. Dışa Aktar && Render",
        'btn_stl': "STL (3B Yazıcı)",
        'btn_obj': "OBJ",
        'btn_ply': "PLY",
        'btn_png': "📸 HD Yayın Görseli Kaydet (PNG / SVG)",
        'grp_cmd': "6. Seçim Oluşturucu && Sorgu",
        'sel_types': [
            "Zincir (Chain)",
            "Kalıntı Aralığı (Resi)",
            "Kalıntı Adı (Resn)",
            "Atom Adı (Name)",
            "Element (Elem)",
            "Özel / Uzaysal Sorgu (PyMOL)"
        ],
        'btn_sel_new': "Yeni Seçim",
        'btn_sel_and': "+ VE (Kesişim)",
        'btn_sel_or': "+ VEYA (Ekle)",
        'btn_sel_pocket': "🎯 Bağlanma Cebi",
        'btn_sel_zoom': "🔍 Seçime Odaklan",
        'btn_sel_clear': "Temizle",
        'cmd_log_empty': "Seçili atom yok.",
        'cmd_log_success': "{count} atom seçildi.",
        'sa_title': "İkili Dizi Hizalama (Pairwise Sequence Alignment)",
        'lbl_seq1': "Dizi A (FASTA / Ham):",
        'lbl_seq2': "Dizi B (FASTA / Ham):",
        'lbl_seq_mode': "Hizalama Algoritması:",
        'seq_modes': ["Küresel (Needleman-Wunsch / Gotoh)", "Yerel (Smith-Waterman / Gotoh)"],
        'lbl_gap_open': "Boşluk Açma Cezası (Gap Open):",
        'lbl_gap_ext': "Boşluk Uzatma Cezası (Gap Extend):",
        'btn_align': "Hizalamayı Çalıştır",
        'dlg_align_res': "Hizalama Sonucu",
        'dlg_align_score': "Hizalama Skoru",
        'err_seq_empty': "Lütfen hizalama için iki diziyi de girin.",
        'msa_title': "Çoklu Dizi Hizalama (MSA)",
        'grp_msa_in': "Girdi Dizileri (FASTA formatında)",
        'btn_run_msa': "İlerlemeli MSA Çalıştır (UPGMA + Profil)",
        'btn_exp_clustal': "💾 Clustal Kaydet (.aln)",
        'btn_exp_fasta': "💾 Hizalanmış FASTA Kaydet (.fasta)",
        'err_msa_format': "Lütfen FASTA formatında (>Başlık\\nDizi) en az 2 dizi girin.",
        'blast_title': "NCBI BLAST Arama",
        'grp_blast_in': "Sorgu Dizisi (Query Sequence)",
        'lbl_blast_prog': "Program:",
        'lbl_blast_db': "Veritabanı:",
        'btn_run_blast': "NCBI BLAST'a Gönder",
        'btn_cancel_blast': "⏹ Aramayı İptal Et",
        'blast_status_idle': "Arama yapmak için hazır.",
        'blast_status_cancelled': "Arama iptal edildi.",
        'err_blast_empty': "Lütfen aranacak diziyi girin.",
        'str_title': "Yapısal Hizalama (3B Structural)",
        'grp_str_a': "Yapı A (Hedef / Sabit)",
        'grp_str_b': "Yapı B (Hareketli)",
        'lbl_chain_sel': "Zincir:",
        'chain_auto': "Otomatik (En İyi TM-Score)",
        'btn_run_str_align': "Yapısal Hizalamayı Çalıştır (İteratif Kabsch)",
        'btn_save_aligned_pdb': "💾 Hizalanmış PDB Kaydet (Yapı B)",
        'btn_save_align_tsv': "📊 Kalıntı Mesafe Tablosu (.tsv)",
        'lbl_rmsd': "RMSD: {rmsd:.3f} Å (Eşleşen CA: {cnt})",
        'lbl_rmsd_empty': "RMSD: Henüz hizalanmadı",
        'err_str_missing': "Lütfen her iki PDB/mmCIF yapısını da yükleyin.",
        'err_str_align': "Hizalama başarısız oldu. Yeterli ortak omurga atomu bulunamadı.",
        'dlg_err_code': "Lütfen geçerli bir 4 haneli PDB kodu (örn. 1CRN) veya UniProt kodu (örn. P69905) girin.",
        'dlg_err_no_atoms': "Dosyada okunabilir atom bulunamadı.",
        'dlg_err_no_mesh': "Dışa aktarılacak model bulunamadı.",
        'dlg_success': "Başarılı",
        'dlg_saved': "Dosya başarıyla kaydedildi:\n{path}\n\n{status}\nPoligon Sayısı: {faces}",
        'dlg_watertight': "✅ Model Manifold / Su Geçirmez",
        'dlg_not_watertight': "⚠️ Model dilimleyiciye hazır kaydedildi.",
        'dlg_img_saved': "Yüksek çözünürlüklü görsel kaydedildi:\n{path}",
        'dlg_error': "Hata",
        'smiles_dialog_title': "SMILES ile 3B Ligand Üretimi",
        'smiles_lbl_template': "Önceden Tanımlı Şablon:",
        'smiles_template_custom': "-- Özel SMILES / Kendiniz Yazın --",
        'smiles_lbl_input': "SMILES Dizgesi:",
        'smiles_placeholder': "örn. CC(=O)Oc1ccccc1C(=O)O (Aspirin)",
        'smiles_lbl_name': "Ligand Kodu / Adı:",
        'smiles_lbl_placement': "3B Konumlandırma:",
        'smiles_place_protein': "Mevcut Protein Merkezine / Cebi Yakınına Yerleştir",
        'smiles_place_origin': "Merkeze Yerleştir (0, 0, 0)",
        'btn_generate_3d': "⚡ 3B Molekül Üret",
        'smiles_err_title': "SMILES Ayrıştırma Hatası",
        'smiles_err_empty': "Lütfen geçerli bir SMILES formülü girin.",
        'smiles_success_title': "3B Ligand Üretildi",
        'smiles_success_msg': "'{name}' ligandı {count} atomla başarıyla üretildi ve 3B sahneye eklendi.",
        'traj_title': "Yörünge ve NMR Oynatıcısı",
        'traj_rewind': "⏮ Başa Sar",
        'traj_play': "▶ Oynat",
        'traj_pause': "⏸ Duraklat",
        'traj_end': "⏭ Son Kare",
        'traj_loop': "🔁 Döngü",
        'traj_fps': "FPS",
        'traj_single_model': "Tek Model",
        'traj_info': "Kare: {frame}/{total} | RMSD: {rmsd:.2f} Å",
        'btn_tool_morph': "🌀 Konformasyonel Geçiş (Morphing)",
        'morph_dialog_title': "Konformasyonel Geçiş ve Morfoloji (Morphing) Sihirbazı",
        'morph_grp_a': "1. Başlangıç Konformasyonu (Yapı A / Apo)",
        'morph_grp_b': "2. Hedef Konformasyon (Yapı B / Holo)",
        'morph_btn_use_active': "📌 Aktif Görüntüleyici Yapısını Kullan",
        'morph_grp_params': "3. Enterpolasyon ve Fizik Parametreleri",
        'morph_lbl_frames': "Ara Kare Sayısı:",
        'morph_lbl_loop': "Yörünge Döngü Tipi:",
        'morph_loop_oneway': "A → B (Tek Yön)",
        'morph_loop_bounce': "A → B → A (Gidiş-Dönüş Salınım)",
        'morph_lbl_pacing': "Yörünge Hızı / Yumuşatma:",
        'morph_pacing_sinusoidal': "Sinüzoidal (Ease-in / Ease-out)",
        'morph_pacing_linear': "Doğrusal Enterpolasyon",
        'morph_lbl_filter': "Atom Eşleme:",
        'morph_filter_auto': "Otomatik (Tüm Ortak Atomlar)",
        'morph_filter_backbone': "Sadece Omurga (N, CA, C, O)",
        'morph_chk_prealign': "Küresel Ön-Hizalama (Kabsch Superposition)",
        'morph_chk_relax': "Kovalent Bağ ve Çarpışma Rahatlatması (>%10 Sapma)",
        'morph_btn_generate': "🌀 Geçiş Yörüngesini Hesapla",
        'morph_btn_preview': "▶ 3B Sahnede Oynat",
        'morph_btn_export': "💾 Çok Modelli PDB Olarak Dışa Aktar...",
        'morph_status_computing': "Kabsch hizalaması ve ara kareler hesaplanıyor...",
        'morph_summary_empty': "İki yapıyı belirleyip 'Geçiş Yörüngesini Hesapla' butonuna tıklayın.",
        'morph_summary_ready': "Yörünge Hazır: {frames} kare | {atoms} eşleşen atom | Uç Nokta RMSD: {rmsd} Å",
        'morph_err_missing_structures': "Lütfen hem Yapı A hem de Yapı B'yi yükleyin.",
        'morph_err_failed': "Konformasyonel geçiş hesaplanamadı:",
        'morph_saved_success': "Çok modelli PDB başarıyla kaydedildi:",
        'btn_cancel_task': "İptal",
        'status_computing_scene': "3B sahne oluşturuluyor...",
        'status_loading_structure': "Yapı yükleniyor...",
        'status_computing_report': "Biyofiziksel rapor hesaplanıyor...",
        'status_computing_interactions': "Kovalent olmayan etkileşimler analiz ediliyor...",
        'status_computing_docking': "Docking pozları güncelleniyor...",
        'status_computing_msa': "Çoklu Dizi Hizalama (MSA) hesaplanıyor...",
        'status_task_cancelled': "İptal edildi"
    }
}

# =====================================================================
# GLOBAL CSS STYLE
# =====================================================================
DARK_THEME_CSS = """
    QMainWindow { background-color: #09111f; }
    QWidget { background-color: #111827; color: #e5eefc; font-family: 'Segoe UI', sans-serif; font-size: 13px; }
    QGroupBox { background-color: rgba(255, 255, 255, 0.03); border: 1px solid #253246; border-radius: 14px; margin-top: 12px; padding: 14px 12px 12px 12px; font-weight: 700; color: #8de5b8; }
    QGroupBox::title { subcontrol-origin: margin; left: 12px; padding: 0 4px; }
    QLabel#overviewTitle { font-size: 22px; font-weight: 800; color: #f8fafc; padding-bottom: 2px; }
    QLabel#overviewSubtitle { color: #a7b5c9; padding-bottom: 4px; }
    QLineEdit, QTextEdit { background-color: #0f172a; border: 1px solid #314158; border-radius: 10px; padding: 8px 10px; color: #f8fafc; }
    QPushButton { background-color: #152238; border: 1px solid #314158; border-radius: 10px; padding: 10px; font-weight: 700; color: #eef6ff; font-size: 14px; }
    QPushButton:hover { background-color: #1d2d49; border-color: #8de5b8; }
    QPushButton:pressed { background-color: #0f172a; }
    QPushButton:disabled { background-color: #0d1524; color: #52637a; border-color: #1e293b; }
    QComboBox { background-color: #0f172a; border: 1px solid #314158; border-radius: 10px; padding: 8px 10px; }
    QComboBox::drop-down { border: none; width: 24px; }
    QCheckBox { spacing: 8px; background-color: transparent; margin-left: 4px; }
    QSlider::groove:horizontal { height: 5px; background: #273244; border-radius: 2px; }
    QSlider::handle:horizontal { background: #8de5b8; width: 16px; margin: -6px 0; border-radius: 8px; }
    QScrollArea { border: none; background: transparent; }
    QSplitter::handle { background: #253246; width: 2px; }
    QTableWidget { background-color: #0f172a; border: 1px solid #314158; border-radius: 8px; gridline-color: #1e293b; color: #e5eefc; font-size: 12px; }
    QHeaderView::section { background-color: #152238; color: #8de5b8; font-weight: 700; border: 1px solid #253246; padding: 4px; font-size: 11px; }
    
    QSpinBox, QDoubleSpinBox {
        background-color: #0f172a; border: 1px solid #314158; border-radius: 6px; color: #8de5b8; font-weight: bold; padding: 3px 6px;
    }
    QSpinBox:disabled, QDoubleSpinBox:disabled {
        color: #52637a; border-color: #1e293b;
    }
    
    QMenuBar { background-color: #09111f; color: #e5eefc; font-size: 13px; font-weight: 600; }
    QMenuBar::item { background: transparent; padding: 4px 10px; }
    QMenuBar::item:selected { background: #152238; border-radius: 4px; }
    QMenu { background-color: #111827; color: #e5eefc; border: 1px solid #314158; }
    QMenu::item { padding: 6px 24px; }
    QMenu::item:selected { background-color: #1d2d49; }
    
    QDialog { background-color: #09111f; }
    QTextBrowser { background-color: #0f172a; border: 1px solid #314158; border-radius: 10px; padding: 10px; color: #8de5b8; font-family: 'Consolas', 'Courier New', monospace; }
"""


def get_app_icon():
    dirs = [
        getattr(sys, '_MEIPASS', ''),
        os.path.dirname(os.path.abspath(__file__)),
        os.path.abspath('.'),
    ]
    for d in dirs:
        if not d:
            continue
        for fname in ("yoda.png", "yoda.jpg", "yoda.ico"):
            candidate = os.path.join(d, fname)
            if os.path.exists(candidate):
                return candidate
    return ""


def adjust_saturation(rgb, factor):
    h, s, v = colorsys.rgb_to_hsv(*rgb)
    return colorsys.hsv_to_rgb(h, float(np.clip(s * factor, 0.0, 1.0)), v)


# =====================================================================
# Asenkron Hesaplama Altyapısı (QThreadPool / QRunnable + CancelToken + LRU)
# =====================================================================
class TaskCancelledError(Exception):
    """Raised internally when a background ComputeWorker detects cancellation."""


class CancelToken:
    """Thread-safe cooperative cancellation token tagged with a generation id."""

    def __init__(self, generation: int = 0):
        self.generation = int(generation)
        self._event = threading.Event()

    def cancel(self) -> None:
        self._event.set()

    def is_cancelled(self) -> bool:
        return self._event.is_set()

    def check(self) -> None:
        if self._event.is_set():
            raise TaskCancelledError()


class ComputeWorkerSignals(QObject):
    """Qt signals for ComputeWorker (delivered to the main GUI thread)."""

    result_ready = Signal(int, object)
    error = Signal(int, str)
    cancelled = Signal(int)
    progress = Signal(int, str)
    finished = Signal(int)


class ComputeWorker(QRunnable):
    """Generic QRunnable background worker that computes pure data off the GUI thread.

    Workers must NEVER touch QWidget, self.plotter, vtkActor, or live VTK scenes.
    """

    def __init__(
        self,
        fn,
        *args,
        generation: int = 0,
        cancel_token: CancelToken | None = None,
        pass_token: bool = False,
        **kwargs,
    ):
        super().__init__()
        self.setAutoDelete(True)
        self.fn = fn
        self.args = args
        self.kwargs = kwargs
        self.generation = int(generation)
        self.cancel_token = cancel_token if cancel_token is not None else CancelToken(generation)
        self.pass_token = pass_token
        self.signals = ComputeWorkerSignals()

    def _safe_emit(self, sig, *payload) -> None:
        try:
            sig.emit(*payload)
        except RuntimeError:
            pass

    def run(self) -> None:
        try:
            if self.cancel_token.is_cancelled():
                self._safe_emit(self.signals.cancelled, self.generation)
                return
            call_kwargs = dict(self.kwargs)
            if self.pass_token:
                call_kwargs['cancel_token'] = self.cancel_token
            result = self.fn(*self.args, **call_kwargs)
            if self.cancel_token.is_cancelled():
                self._safe_emit(self.signals.cancelled, self.generation)
                return
            self._safe_emit(self.signals.result_ready, self.generation, result)
        except TaskCancelledError:
            self._safe_emit(self.signals.cancelled, self.generation)
        except Exception as exc:
            if self.cancel_token.is_cancelled():
                self._safe_emit(self.signals.cancelled, self.generation)
            else:
                self._safe_emit(self.signals.error, self.generation, str(exc))
        finally:
            self._safe_emit(self.signals.finished, self.generation)


def _estimate_vtk_entry_bytes(obj: Any) -> int:
    """Estimate memory footprint in bytes for VTK arrays, PolyData, or NumPy arrays."""
    if obj is None:
        return 0
    if isinstance(obj, np.ndarray):
        return int(obj.nbytes)
    if isinstance(obj, pv.DataSet):
        total = 0
        try:
            pts = obj.points
            if pts is not None:
                total += int(pts.nbytes)
        except Exception:
            pass
        try:
            for name in obj.point_data.keys():
                arr = obj.point_data[name]
                if hasattr(arr, 'nbytes'):
                    total += int(arr.nbytes)
        except Exception:
            pass
        try:
            if hasattr(obj, 'faces') and obj.faces is not None:
                total += int(obj.faces.nbytes)
            if hasattr(obj, 'lines') and obj.lines is not None:
                total += int(obj.lines.nbytes)
        except Exception:
            pass
        return max(total, 64)
    # VTK data array (vtkDataArray)
    if hasattr(obj, 'GetNumberOfTuples') and hasattr(obj, 'GetNumberOfComponents') and hasattr(obj, 'GetDataTypeSize'):
        try:
            return max(
                int(obj.GetNumberOfTuples()) * int(obj.GetNumberOfComponents()) * int(obj.GetDataTypeSize()),
                64,
            )
        except Exception:
            pass
    if isinstance(obj, (bytes, bytearray, memoryview)):
        return len(obj)
    return 64


class TrajectoryVTKCache:
    """Byte-bounded LRU cache (default 256 MB) for trajectory VTK point/mesh data."""

    DEFAULT_MAX_BYTES = 256 * 1024 * 1024  # 256 MB

    def __init__(self, max_bytes: int = DEFAULT_MAX_BYTES):
        self.max_bytes = max(1, int(max_bytes))
        self._data: OrderedDict[int, Any] = OrderedDict()
        self._sizes: dict[int, int] = {}
        self._current_bytes: int = 0

    @property
    def current_bytes(self) -> int:
        return self._current_bytes

    def get(self, key: int, default: Any = None) -> Any:
        if key not in self._data:
            return default
        self._data.move_to_end(key)
        return self._data[key]

    def put(self, key: int, value: Any, nbytes: int | None = None) -> bool:
        size = int(nbytes) if nbytes is not None else _estimate_vtk_entry_bytes(value)
        size = max(0, size)
        if key in self._data:
            self._current_bytes -= self._sizes.pop(key, 0)
            del self._data[key]
        if size > self.max_bytes:
            # Single entry exceeds cache budget: do not store so invariant holds.
            return False
        while self._data and (self._current_bytes + size > self.max_bytes):
            old_key, _ = self._data.popitem(last=False)
            self._current_bytes -= self._sizes.pop(old_key, 0)
        self._data[key] = value
        self._sizes[key] = size
        self._current_bytes += size
        return True

    def __setitem__(self, key: int, value: Any) -> None:
        self.put(key, value)

    def __getitem__(self, key: int) -> Any:
        if key not in self._data:
            raise KeyError(key)
        self._data.move_to_end(key)
        return self._data[key]

    def __contains__(self, key: object) -> bool:
        return key in self._data

    def __len__(self) -> int:
        return len(self._data)

    def keys(self):
        return self._data.keys()

    def clear(self) -> None:
        self._data.clear()
        self._sizes.clear()
        self._current_bytes = 0


def _structure_cache_key(atoms: list[dict]) -> str:
    """Compute a fast deterministic cache key for a structure's coordinates and atom identity."""
    if not atoms:
        return "empty"
    h = hashlib.blake2b(digest_size=16)
    coords = np.empty((len(atoms), 3), dtype=np.float32)
    meta_parts = []
    for i, a in enumerate(atoms):
        coords[i, 0] = float(a.get('x', 0.0))
        coords[i, 1] = float(a.get('y', 0.0))
        coords[i, 2] = float(a.get('z', 0.0))
        meta_parts.append(
            f"{a.get('chain', '')}:{a.get('resi', 0)}:{a.get('icode', '')}:"
            f"{a.get('res_name', '')}:{a.get('name', '')}:{a.get('elem', '')}:{a.get('category', '')}"
        )
    h.update(coords.tobytes())
    h.update("|".join(meta_parts).encode("utf-8", errors="ignore"))
    return h.hexdigest()


# =====================================================================
# Asenkron Veri İndirme ve NCBI BLAST İşçileri (Workers)
# =====================================================================
class FetchWorker(QThread):
    result_ready = Signal(str, str)
    finished_result = Signal(object)
    error = Signal(str)

    def __init__(self, code: str):
        super().__init__()
        self.code = code
        self._is_cancelled = False

    def cancel(self):
        self._is_cancelled = True

    def run(self):
        try:
            res = fetch_structure(self.code)
            if not self._is_cancelled:
                self.finished_result.emit(res)
                self.result_ready.emit(res.text, res.label)
        except Exception as e:
            if not self._is_cancelled:
                self.error.emit(str(e))


class BlastWorker(QThread):
    result_ready = Signal(str)
    error = Signal(str)
    progress = Signal(str)

    def __init__(self, sequence, program, database):
        super().__init__()
        self.sequence = sequence
        self.program = program
        self.database = database
        self._is_cancelled = False

    def cancel(self):
        self._is_cancelled = True

    def run(self):
        try:
            self.progress.emit("Submitting to NCBI BLAST...")
            params = {
                'CMD': 'Put',
                'PROGRAM': self.program,
                'DATABASE': self.database,
                'QUERY': self.sequence,
                'TOOL': 'YodaStudio',
                'EMAIL': 'user@yodastudio.org'
            }
            res = requests.post('https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi', data=params, timeout=20)
            if self._is_cancelled:
                return

            rid_match = re.search(r'RID = (.*)', res.text)
            if not rid_match:
                self.error.emit("Failed to get RID from NCBI.")
                return
            rid = rid_match.group(1).strip()

            poll_params = {'CMD': 'Get', 'FORMAT_OBJECT': 'SearchInfo', 'RID': rid}
            wait_time = 0
            while not self._is_cancelled:
                for _ in range(15):
                    if self._is_cancelled:
                        return
                    time.sleep(1)
                wait_time += 15
                self.progress.emit(f"Waiting for NCBI server... (RID: {rid}, Elapsed: {wait_time}s)")

                poll_res = requests.get('https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi', params=poll_params, timeout=20)
                if self._is_cancelled:
                    return
                if 'Status=WAITING' in poll_res.text:
                    continue
                if 'Status=FAILED' in poll_res.text or 'Status=UNKNOWN' in poll_res.text:
                    self.error.emit("BLAST search failed or expired on server.")
                    return
                if 'Status=READY' in poll_res.text:
                    if 'ThereAreHits=yes' in poll_res.text:
                        break
                    else:
                        self.result_ready.emit("No hits found.")
                        return

            if self._is_cancelled:
                return

            self.progress.emit("Retrieving results...")
            retrieve_params = {
                'CMD': 'Get',
                'FORMAT_TYPE': 'Text',
                'ALIGNMENT_VIEW': 'Tabular',
                'RID': rid
            }
            final_res = requests.get('https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi', params=retrieve_params, timeout=25)
            if self._is_cancelled:
                return

            pre_match = re.search(r'<PRE>(.*?)</PRE>', final_res.text, re.DOTALL | re.IGNORECASE)
            self.result_ready.emit(pre_match.group(1) if pre_match else final_res.text)

        except Exception as e:
            if not self._is_cancelled:
                self.error.emit(str(e))


# =====================================================================
# 1. Ana Menü (Launcher) Modülü
# =====================================================================
class HomeWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.lang = 'en'
        icon_path = get_app_icon()
        if os.path.exists(icon_path):
            self.setWindowIcon(QIcon(icon_path))
        self.setup_ui()
        self.update_language()
        self.resize(800, 750)

    def t(self, key):
        return TRANSLATIONS.get(self.lang, TRANSLATIONS['en']).get(key, key)

    def setup_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        lay = QVBoxLayout(central)
        lay.setAlignment(Qt.AlignCenter)
        lay.setSpacing(15)

        icon_path = get_app_icon()
        if os.path.exists(icon_path):
            lbl_img = QLabel()
            lbl_img.setPixmap(QPixmap(icon_path).scaled(200, 200, Qt.KeepAspectRatio, Qt.SmoothTransformation))
            lbl_img.setAlignment(Qt.AlignCenter)
            lay.addWidget(lbl_img)

        self.lbl_title = QLabel()
        self.lbl_title.setObjectName('overviewTitle')
        self.lbl_title.setAlignment(Qt.AlignCenter)
        self.lbl_title.setStyleSheet("font-size: 32px; padding-bottom: 20px;")
        lay.addWidget(self.lbl_title)

        self.btn_viewer = QPushButton()
        self.btn_viewer.setMinimumHeight(55)
        self.btn_viewer.clicked.connect(self.open_viewer)
        lay.addWidget(self.btn_viewer)

        self.btn_str_align = QPushButton()
        self.btn_str_align.setMinimumHeight(55)
        self.btn_str_align.clicked.connect(self.open_str_alignment)
        lay.addWidget(self.btn_str_align)

        self.btn_align = QPushButton()
        self.btn_align.setMinimumHeight(55)
        self.btn_align.clicked.connect(self.open_alignment)
        lay.addWidget(self.btn_align)

        self.btn_msa = QPushButton()
        self.btn_msa.setMinimumHeight(55)
        self.btn_msa.clicked.connect(self.open_msa)
        lay.addWidget(self.btn_msa)

        self.btn_blast = QPushButton()
        self.btn_blast.setMinimumHeight(55)
        self.btn_blast.clicked.connect(self.open_blast)
        lay.addWidget(self.btn_blast)

        lay.addSpacing(20)
        row_lang = QHBoxLayout()
        row_lang.setAlignment(Qt.AlignCenter)
        self.lbl_lang = QLabel()
        self.lbl_lang.setStyleSheet("font-weight: bold; color: #7ee787;")
        self.combo_lang = QComboBox()
        self.combo_lang.addItems(["English (EN)", "Türkçe (TR)"])
        self.combo_lang.currentIndexChanged.connect(self.change_language)
        row_lang.addWidget(self.lbl_lang)
        row_lang.addWidget(self.combo_lang)
        lay.addLayout(row_lang)

    def update_language(self):
        self.setWindowTitle(self.t('app_title'))
        self.lbl_title.setText(self.t('home_welcome'))
        self.btn_viewer.setText(self.t('btn_tool_viewer'))
        self.btn_align.setText(self.t('btn_tool_align'))
        self.btn_str_align.setText(self.t('btn_tool_str_align'))
        self.btn_msa.setText(self.t('btn_tool_msa'))
        self.btn_blast.setText(self.t('btn_tool_blast'))
        self.lbl_lang.setText(self.t('lang_label'))

    def change_language(self, idx):
        self.lang = 'en' if idx == 0 else 'tr'
        self.update_language()

    def open_viewer(self):
        self.viewer = ViewerWindow(self, self.lang)
        self.viewer.showMaximized()
        self.hide()

    def open_str_alignment(self):
        self.str_aligner = StructuralAlignmentWindow(self, self.lang)
        self.str_aligner.showMaximized()
        self.hide()

    def open_alignment(self):
        self.aligner = AlignmentWindow(self, self.lang)
        self.aligner.showMaximized()
        self.hide()

    def open_msa(self):
        self.msa_window = MSAWindow(self, self.lang)
        self.msa_window.showMaximized()
        self.hide()

    def open_blast(self):
        self.blast_window = BlastWindow(self, self.lang)
        self.blast_window.showMaximized()
        self.hide()


# =====================================================================
# Ortak Modül Şablonu (Menüler vb.)
# =====================================================================
class BaseAppWindow(QMainWindow):
    def __init__(self, home_window, lang):
        super().__init__()
        self.home_window = home_window
        self.lang = lang
        icon_path = get_app_icon()
        if os.path.exists(icon_path):
            self.setWindowIcon(QIcon(icon_path))
        self.setup_menus()

    def t(self, key, **kwargs):
        text = TRANSLATIONS.get(self.lang, TRANSLATIONS['en']).get(key, key)
        return text.format(**kwargs) if kwargs else text

    def setup_menus(self):
        menubar = self.menuBar()
        self.menu_file = menubar.addMenu("")
        self.act_home = self.menu_file.addAction("")
        self.act_home.triggered.connect(self.go_home)
        self.menu_file.addSeparator()
        self.act_exit = self.menu_file.addAction("")
        self.act_exit.triggered.connect(self.close)

        self.menu_lang = menubar.addMenu("")
        self.act_lang_en = QAction("English (EN)", self)
        self.act_lang_en.setCheckable(True)
        self.act_lang_en.triggered.connect(lambda: self.set_language('en'))
        self.menu_lang.addAction(self.act_lang_en)
        self.act_lang_tr = QAction("Türkçe (TR)", self)
        self.act_lang_tr.setCheckable(True)
        self.act_lang_tr.triggered.connect(lambda: self.set_language('tr'))
        self.menu_lang.addAction(self.act_lang_tr)

        self.menu_help = menubar.addMenu("")
        self.act_about = self.menu_help.addAction("")
        self.act_about.triggered.connect(self.show_about_dialog)

    def set_language(self, lang: str):
        if lang not in TRANSLATIONS:
            return
        self.lang = lang
        if self.home_window is not None and hasattr(self.home_window, 'combo_lang'):
            self.home_window.lang = lang
            self.home_window.combo_lang.blockSignals(True)
            self.home_window.combo_lang.setCurrentIndex(0 if lang == 'en' else 1)
            self.home_window.combo_lang.blockSignals(False)
            self.home_window.update_language()
        if hasattr(self, 'update_language'):
            self.update_language()
        else:
            self.update_base_language()

    def update_base_language(self):
        self.menu_file.setTitle(self.t('menu_file'))
        self.act_home.setText(self.t('menu_home'))
        self.act_exit.setText(self.t('menu_exit'))
        self.menu_lang.setTitle("🌐 Language" if self.lang == 'en' else "🌐 Dil")
        self.act_lang_en.setChecked(self.lang == 'en')
        self.act_lang_tr.setChecked(self.lang == 'tr')
        self.menu_help.setTitle(self.t('menu_help'))
        self.act_about.setText(self.t('menu_about'))

    def show_about_dialog(self):
        QMessageBox.about(self, self.t('about_title'), self.t('about_text'))

    def go_home(self):
        if self.home_window is not None:
            self.home_window.showMaximized()
        self.close()


# =====================================================================
# Modül: MSA (Çoklu Dizi Hizalama)
# =====================================================================
class MSAWindow(BaseAppWindow):
    def __init__(self, home_window, lang):
        super().__init__(home_window, lang)
        self.last_aligned = None
        self.thread_pool = QThreadPool(self)
        self._msa_gen = 0
        self._msa_token: CancelToken | None = None
        self._inflight_signals: set[QObject] = set()
        self.setup_ui()
        self.update_language()

    def closeEvent(self, event):
        self.cancel_msa()
        self.thread_pool.clear()
        self.thread_pool.waitForDone(5000)
        super().closeEvent(event)

    def setup_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        lay = QVBoxLayout(central)
        lay.setContentsMargins(16, 16, 16, 16)

        self.grp_msa = QGroupBox()
        vlay = QVBoxLayout(self.grp_msa)
        self.txt_fasta = QTextEdit()
        self.txt_fasta.setPlaceholderText(">Seq1\nMVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSH\n>Seq2\nMVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDLST\n>Seq3\nMVLSGEDKSNIKAAWGKIGGHGAEYGAEALERMFASFPTTKTYFPHFDVSH")
        self.txt_fasta.setAcceptRichText(False)
        vlay.addWidget(self.txt_fasta)

        row_btn = QHBoxLayout()
        self.btn_run = QPushButton()
        self.btn_run.clicked.connect(lambda: self.run_msa(async_run=True))
        self.btn_exp_clustal = QPushButton()
        self.btn_exp_clustal.setEnabled(False)
        self.btn_exp_clustal.clicked.connect(self.export_clustal)
        self.btn_exp_fasta = QPushButton()
        self.btn_exp_fasta.setEnabled(False)
        self.btn_exp_fasta.clicked.connect(self.export_fasta)
        row_btn.addWidget(self.btn_run, 2)
        row_btn.addWidget(self.btn_exp_clustal, 1)
        row_btn.addWidget(self.btn_exp_fasta, 1)
        vlay.addLayout(row_btn)
        lay.addWidget(self.grp_msa, 1)

        self.txt_browser = QTextBrowser()
        lay.addWidget(self.txt_browser, 2)

        # Status bar progress & cancel controls
        sb = self.statusBar()
        self.lbl_async_status = QLabel("")
        self.progress_bar = QProgressBar()
        self.progress_bar.setRange(0, 0)
        self.progress_bar.setFixedWidth(160)
        self.progress_bar.setFixedHeight(14)
        self.progress_bar.setVisible(False)
        self.btn_cancel_task = QPushButton()
        self.btn_cancel_task.setFixedHeight(22)
        self.btn_cancel_task.setStyleSheet("padding: 2px 10px; font-size: 11px;")
        self.btn_cancel_task.clicked.connect(self.cancel_msa)
        self.btn_cancel_task.setVisible(False)
        sb.addPermanentWidget(self.lbl_async_status)
        sb.addPermanentWidget(self.progress_bar)
        sb.addPermanentWidget(self.btn_cancel_task)

    def update_language(self):
        self.update_base_language()
        self.setWindowTitle(self.t('msa_title'))
        self.grp_msa.setTitle(self.t('grp_msa_in'))
        self.btn_run.setText(self.t('btn_run_msa'))
        self.btn_exp_clustal.setText(self.t('btn_exp_clustal'))
        self.btn_exp_fasta.setText(self.t('btn_exp_fasta'))
        if hasattr(self, 'btn_cancel_task'):
            self.btn_cancel_task.setText(self.t('btn_cancel_task'))

    def cancel_msa(self):
        if self._msa_token is not None:
            self._msa_token.cancel()
            self._msa_token = None
        self._msa_gen += 1
        self.btn_run.setEnabled(True)
        self.progress_bar.setVisible(False)
        self.btn_cancel_task.setVisible(False)
        self.lbl_async_status.setText("")

    def _apply_msa_result(self, aligned: dict, warnings: list[str]):
        self.last_aligned = aligned
        self.btn_exp_clustal.setEnabled(True)
        self.btn_exp_fasta.setEnabled(True)

        cons = MSAAligner.conservation_line(aligned)
        n_seqs = len(aligned)
        aln_len = len(next(iter(aligned.values()))) if aligned else 0
        exact_cols = cons.count('*')
        pct_conserved = (exact_cols / max(1, aln_len)) * 100.0

        clustal_txt = _html.escape(MSAAligner.format_clustal(aligned, width=60))
        html = f"<h3 style='color: #f8fafc;'>{self.t('dlg_align_res')}</h3>"
        html += (
            f"<p style='color: #a7b5c9;'><b>Sequences:</b> {n_seqs} &nbsp;|&nbsp; "
            f"<b>Alignment Length:</b> {aln_len} &nbsp;|&nbsp; "
            f"<b>Identical Columns (*):</b> {exact_cols} ({pct_conserved:.1f}%)</p>"
        )
        if warnings:
            warn_str = _html.escape("; ".join(warnings))
            html += f"<p style='color: #f5a623; font-size: 12px;'>⚠️ {warn_str}</p>"
        html += f"<pre style='font-size: 14px; font-weight: bold; background-color: #09111f; padding: 12px; color: #8de5b8;'>{clustal_txt}</pre>"
        self.txt_browser.setHtml(html)

    def run_msa(self, async_run: bool = False):
        text = self.txt_fasta.toPlainText().strip()
        records, warnings = parse_fasta(text)
        if len(records) < 2:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('err_msa_format'))
            return

        if self._msa_token is not None:
            self._msa_token.cancel()
        self._msa_gen += 1
        job_gen = self._msa_gen
        token = CancelToken(job_gen)
        self._msa_token = token

        if not async_run:
            try:
                aligned = MSAAligner.align(records)
            except Exception as e:
                QMessageBox.critical(self, self.t('dlg_error'), str(e))
                return
            self._apply_msa_result(aligned, warnings)
            return

        self.btn_run.setEnabled(False)
        self.lbl_async_status.setText(self.t('status_computing_msa'))
        self.progress_bar.setVisible(True)
        self.btn_cancel_task.setVisible(True)

        worker = ComputeWorker(MSAAligner.align, records, generation=job_gen, cancel_token=token)
        sig = worker.signals
        self._inflight_signals.add(sig)

        def _on_ok(g, aligned):
            if g != self._msa_gen or token.is_cancelled():
                return
            self._apply_msa_result(aligned, warnings)

        def _on_err(g, err_msg):
            if g != self._msa_gen or token.is_cancelled():
                return
            QMessageBox.critical(self, self.t('dlg_error'), err_msg)

        def _on_done(g):
            self._inflight_signals.discard(sig)
            if g != self._msa_gen:
                return
            self.btn_run.setEnabled(True)
            self.progress_bar.setVisible(False)
            self.btn_cancel_task.setVisible(False)
            self.lbl_async_status.setText("")

        sig.result_ready.connect(_on_ok)
        sig.error.connect(_on_err)
        sig.finished.connect(_on_done)
        self.thread_pool.start(worker)

    def export_clustal(self):
        if not self.last_aligned:
            return
        path, _ = QFileDialog.getSaveFileName(self, self.t('btn_exp_clustal'), "alignment.aln", "Clustal Alignment (*.aln *.txt)")
        if path:
            try:
                with open(path, 'w', encoding='utf-8') as f:
                    f.write(MSAAligner.format_clustal(self.last_aligned))
                QMessageBox.information(self, self.t('dlg_success'), f"Saved:\n{path}")
            except OSError as e:
                QMessageBox.critical(self, self.t('dlg_error'), str(e))

    def export_fasta(self):
        if not self.last_aligned:
            return
        path, _ = QFileDialog.getSaveFileName(self, self.t('btn_exp_fasta'), "aligned.fasta", "FASTA Files (*.fasta *.fa)")
        if path:
            try:
                with open(path, 'w', encoding='utf-8') as f:
                    f.write(MSAAligner.format_fasta(self.last_aligned))
                QMessageBox.information(self, self.t('dlg_success'), f"Saved:\n{path}")
            except OSError as e:
                QMessageBox.critical(self, self.t('dlg_error'), str(e))


# =====================================================================
# Modül: NCBI BLAST
# =====================================================================
class BlastWindow(BaseAppWindow):
    def __init__(self, home_window, lang):
        super().__init__(home_window, lang)
        self.worker = None
        self.setup_ui()
        self.update_language()

    def setup_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        lay = QVBoxLayout(central)
        lay.setContentsMargins(16, 16, 16, 16)

        self.grp_in = QGroupBox()
        vlay = QVBoxLayout(self.grp_in)

        self.txt_query = QTextEdit()
        self.txt_query.setAcceptRichText(False)
        self.txt_query.setMaximumHeight(150)
        vlay.addWidget(self.txt_query)

        hlay = QHBoxLayout()
        self.lbl_prog = QLabel()
        self.combo_prog = QComboBox()
        self.combo_prog.addItems(["blastp (Protein)", "blastn (Nucleotide)"])
        hlay.addWidget(self.lbl_prog)
        hlay.addWidget(self.combo_prog)

        self.lbl_db = QLabel()
        self.combo_db = QComboBox()
        self.combo_db.addItems(["swissprot", "pdb", "nr"])
        hlay.addWidget(self.lbl_db)
        hlay.addWidget(self.combo_db)
        hlay.addStretch()
        vlay.addLayout(hlay)

        row_btns = QHBoxLayout()
        self.btn_run = QPushButton()
        self.btn_run.clicked.connect(self.run_blast)
        self.btn_cancel = QPushButton()
        self.btn_cancel.setEnabled(False)
        self.btn_cancel.clicked.connect(self.cancel_blast)
        row_btns.addWidget(self.btn_run, 3)
        row_btns.addWidget(self.btn_cancel, 1)
        vlay.addLayout(row_btns)

        self.lbl_status = QLabel()
        self.lbl_status.setStyleSheet("color: #a7b5c9; font-weight: bold;")
        vlay.addWidget(self.lbl_status)
        lay.addWidget(self.grp_in)

        self.txt_browser = QTextBrowser()
        lay.addWidget(self.txt_browser, 1)

    def update_language(self):
        self.update_base_language()
        self.setWindowTitle(self.t('blast_title'))
        self.grp_in.setTitle(self.t('grp_blast_in'))
        self.lbl_prog.setText(self.t('lbl_blast_prog'))
        self.lbl_db.setText(self.t('lbl_blast_db'))
        self.btn_run.setText(self.t('btn_run_blast'))
        self.btn_cancel.setText(self.t('btn_cancel_blast'))
        self.lbl_status.setText(self.t('blast_status_idle'))

    def run_blast(self):
        seq = self.txt_query.toPlainText().strip()
        if not seq:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('err_blast_empty'))
            return

        prog = self.combo_prog.currentText().split()[0]
        db = self.combo_db.currentText()

        self.btn_run.setEnabled(False)
        self.btn_cancel.setEnabled(True)
        self.txt_browser.clear()

        self.worker = BlastWorker(seq, prog, db)
        self.worker.progress.connect(self.lbl_status.setText)
        self.worker.error.connect(self.on_blast_error)
        self.worker.result_ready.connect(self.on_blast_finished)
        self.worker.start()

    def cancel_blast(self):
        if self.worker and self.worker.isRunning():
            self.worker.cancel()
        self.btn_run.setEnabled(True)
        self.btn_cancel.setEnabled(False)
        self.lbl_status.setText(self.t('blast_status_cancelled'))

    def on_blast_error(self, err_str):
        self.lbl_status.setText(f"Error: {err_str}")
        self.btn_run.setEnabled(True)
        self.btn_cancel.setEnabled(False)
        QMessageBox.critical(self, self.t('dlg_error'), err_str)

    def on_blast_finished(self, res_text):
        self.lbl_status.setText(self.t('blast_status_idle'))
        self.btn_run.setEnabled(True)
        self.btn_cancel.setEnabled(False)
        self.txt_browser.setHtml(f"<pre style='font-size: 13px; color: #8de5b8;'>{_html.escape(res_text)}</pre>")

    def closeEvent(self, event):
        if self.worker and self.worker.isRunning():
            self.worker.cancel()
            self.worker.wait(1500)
        super().closeEvent(event)


# =====================================================================
# Modül: İkili Dizi Hizalama (Pairwise)
# =====================================================================
class AlignmentWindow(BaseAppWindow):
    def __init__(self, home_window, lang):
        super().__init__(home_window, lang)
        self.setup_ui()
        self.update_language()

    def setup_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        main_layout = QHBoxLayout(central)
        main_layout.setContentsMargins(0, 0, 0, 0)

        splitter = QSplitter(Qt.Horizontal)
        main_layout.addWidget(splitter)

        left_panel = QWidget()
        left_lay = QVBoxLayout(left_panel)
        left_lay.setContentsMargins(16, 16, 16, 16)

        self.grp_seq = QGroupBox()
        lay_seq = QVBoxLayout(self.grp_seq)

        self.lbl_seq1 = QLabel()
        self.txt_seq1 = QTextEdit()
        self.txt_seq1.setAcceptRichText(False)
        self.txt_seq1.setPlaceholderText(">SeqA\nHEAGAWGHEE")
        lay_seq.addWidget(self.lbl_seq1)
        lay_seq.addWidget(self.txt_seq1)

        self.lbl_seq2 = QLabel()
        self.txt_seq2 = QTextEdit()
        self.txt_seq2.setAcceptRichText(False)
        self.txt_seq2.setPlaceholderText(">SeqB\nPAWHEAE")
        lay_seq.addWidget(self.lbl_seq2)
        lay_seq.addWidget(self.txt_seq2)

        self.lbl_seq_mode = QLabel()
        self.combo_seq_mode = QComboBox()
        lay_seq.addWidget(self.lbl_seq_mode)
        lay_seq.addWidget(self.combo_seq_mode)

        row_gaps = QHBoxLayout()
        self.lbl_gap_open = QLabel()
        self.spin_gap_open = QDoubleSpinBox()
        self.spin_gap_open.setRange(0.5, 50.0)
        self.spin_gap_open.setSingleStep(0.5)
        self.spin_gap_open.setValue(10.0)
        self.lbl_gap_ext = QLabel()
        self.spin_gap_ext = QDoubleSpinBox()
        self.spin_gap_ext.setRange(0.1, 20.0)
        self.spin_gap_ext.setSingleStep(0.1)
        self.spin_gap_ext.setValue(0.5)
        row_gaps.addWidget(self.lbl_gap_open)
        row_gaps.addWidget(self.spin_gap_open)
        row_gaps.addWidget(self.lbl_gap_ext)
        row_gaps.addWidget(self.spin_gap_ext)
        lay_seq.addLayout(row_gaps)

        self.btn_align = QPushButton()
        self.btn_align.clicked.connect(self.run_alignment)
        lay_seq.addWidget(self.btn_align)

        left_lay.addWidget(self.grp_seq)
        splitter.addWidget(left_panel)

        right_panel = QWidget()
        right_lay = QVBoxLayout(right_panel)
        right_lay.setContentsMargins(16, 16, 16, 16)
        self.txt_browser = QTextBrowser()
        right_lay.addWidget(self.txt_browser)
        splitter.addWidget(right_panel)

        splitter.setSizes([450, 930])

    def update_language(self):
        self.update_base_language()
        self.setWindowTitle(self.t('sa_title'))
        self.grp_seq.setTitle(self.t('sa_title'))
        self.lbl_seq1.setText(self.t('lbl_seq1'))
        self.lbl_seq2.setText(self.t('lbl_seq2'))
        self.lbl_seq_mode.setText(self.t('lbl_seq_mode'))
        self.lbl_gap_open.setText(self.t('lbl_gap_open'))
        self.lbl_gap_ext.setText(self.t('lbl_gap_ext'))

        cur = self.combo_seq_mode.currentIndex()
        self.combo_seq_mode.blockSignals(True)
        self.combo_seq_mode.clear()
        self.combo_seq_mode.addItems(TRANSLATIONS[self.lang]['seq_modes'])
        self.combo_seq_mode.setCurrentIndex(max(0, cur))
        self.combo_seq_mode.blockSignals(False)

        self.btn_align.setText(self.t('btn_align'))

    def run_alignment(self):
        rec1, _ = parse_fasta(self.txt_seq1.toPlainText())
        rec2, _ = parse_fasta(self.txt_seq2.toPlainText())
        if not rec1 or not rec2:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('err_seq_empty'))
            return

        name1, seq1 = rec1[0]
        name2, seq2 = rec2[0]
        if name1 == "Sequence_1":
            name1 = "SeqA"
        if name2 == "Sequence_1":
            name2 = "SeqB"

        mode = 'global' if self.combo_seq_mode.currentIndex() == 0 else 'local'
        go = self.spin_gap_open.value()
        ge = self.spin_gap_ext.value()

        try:
            res = SequenceAligner.align_detailed(seq1, seq2, mode=mode, gap_open=go, gap_extend=ge)
        except Exception as e:
            QMessageBox.critical(self, self.t('dlg_error'), str(e))
            return

        blocks_txt = _html.escape(format_alignment_blocks(res, name1=name1[:16], name2=name2[:16], width=60))
        html_result = (
            f"<h3 style='color: #f8fafc;'>{self.t('dlg_align_res')}</h3>"
            f"<p style='color: #a7b5c9;'>"
            f"<b>{self.t('dlg_align_score')}:</b> <span style='color:#7ee787;'>{res.score:.1f}</span> &nbsp;|&nbsp; "
            f"<b>Identity:</b> {res.identity * 100:.1f}% &nbsp;|&nbsp; "
            f"<b>Similarity:</b> {res.similarity * 100:.1f}% &nbsp;|&nbsp; "
            f"<b>Gaps:</b> {res.gaps}/{res.length} &nbsp;|&nbsp; "
            f"<b>Type:</b> {res.seq_type.upper()}</p>"
            f"<pre style='font-size: 14px; font-weight: bold; background-color: #09111f; padding: 12px; color: #8de5b8;'>"
            f"{blocks_txt}</pre>"
        )
        self.txt_browser.setHtml(html_result)


# =====================================================================
# Modül: Yapısal Hizalama (Structural Alignment 3D)
# =====================================================================
class StructuralAlignmentWindow(BaseAppWindow):
    def __init__(self, home_window, lang):
        super().__init__(home_window, lang)
        self.atoms_A = []
        self.atoms_B = []
        self.last_align_result = None
        self._fetch_worker_A = None
        self._fetch_worker_B = None
        self.setup_ui()
        self.update_language()

    def closeEvent(self, event):
        for w_attr in ('_fetch_worker_A', '_fetch_worker_B'):
            w = getattr(self, w_attr, None)
            if w is not None and w.isRunning():
                w.cancel()
                w.wait(1000)
        if hasattr(self, 'plotter'):
            try:
                self.plotter.close()
            except Exception:
                pass
        super().closeEvent(event)

    def setup_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        main_layout = QHBoxLayout(central)
        main_layout.setContentsMargins(0, 0, 0, 0)
        splitter = QSplitter(Qt.Horizontal)
        main_layout.addWidget(splitter)

        left_panel = QWidget()
        left_lay = QVBoxLayout(left_panel)
        left_lay.setContentsMargins(16, 16, 16, 16)

        self.grp_str_a = QGroupBox()
        lay_a = QVBoxLayout(self.grp_str_a)
        row_a = QHBoxLayout()
        self.txt_pdb_a = QLineEdit()
        self.btn_fetch_a = QPushButton()
        self.txt_pdb_a.returnPressed.connect(lambda: self.fetch_pdb('A'))
        row_a.addWidget(self.txt_pdb_a)
        row_a.addWidget(self.btn_fetch_a)
        lay_a.addLayout(row_a)
        self.btn_file_a = QPushButton()
        lay_a.addWidget(self.btn_file_a)
        row_ca = QHBoxLayout()
        self.lbl_chain_a = QLabel()
        self.combo_chain_a = QComboBox()
        row_ca.addWidget(self.lbl_chain_a)
        row_ca.addWidget(self.combo_chain_a, 1)
        lay_a.addLayout(row_ca)
        self.lbl_status_a = QLabel()
        self.lbl_status_a.setStyleSheet("color: #8992a0; font-size: 11px;")
        lay_a.addWidget(self.lbl_status_a)
        left_lay.addWidget(self.grp_str_a)

        self.grp_str_b = QGroupBox()
        lay_b = QVBoxLayout(self.grp_str_b)
        row_b = QHBoxLayout()
        self.txt_pdb_b = QLineEdit()
        self.btn_fetch_b = QPushButton()
        self.txt_pdb_b.returnPressed.connect(lambda: self.fetch_pdb('B'))
        row_b.addWidget(self.txt_pdb_b)
        row_b.addWidget(self.btn_fetch_b)
        lay_b.addLayout(row_b)
        self.btn_file_b = QPushButton()
        lay_b.addWidget(self.btn_file_b)
        row_cb = QHBoxLayout()
        self.lbl_chain_b = QLabel()
        self.combo_chain_b = QComboBox()
        row_cb.addWidget(self.lbl_chain_b)
        row_cb.addWidget(self.combo_chain_b, 1)
        lay_b.addLayout(row_cb)
        self.lbl_status_b = QLabel()
        self.lbl_status_b.setStyleSheet("color: #8992a0; font-size: 11px;")
        lay_b.addWidget(self.lbl_status_b)
        left_lay.addWidget(self.grp_str_b)

        self.btn_align = QPushButton()
        self.btn_align.clicked.connect(self.run_alignment)
        left_lay.addWidget(self.btn_align)

        self.lbl_rmsd = QLabel()
        self.lbl_rmsd.setWordWrap(True)
        self.lbl_rmsd.setStyleSheet("font-size: 14px; font-weight: bold; color: #7ee787; padding: 6px 0;")
        left_lay.addWidget(self.lbl_rmsd)

        self.btn_save_pdb = QPushButton()
        self.btn_save_pdb.setEnabled(False)
        self.btn_save_pdb.clicked.connect(self.save_aligned_pdb)
        left_lay.addWidget(self.btn_save_pdb)

        self.btn_save_tsv = QPushButton()
        self.btn_save_tsv.setEnabled(False)
        self.btn_save_tsv.clicked.connect(self.save_alignment_tsv)
        left_lay.addWidget(self.btn_save_tsv)

        self.btn_morph = QPushButton()
        self.btn_morph.setEnabled(False)
        self.btn_morph.setStyleSheet("background-color: #0284c7; color: white; font-weight: bold; margin-top: 6px;")
        self.btn_morph.clicked.connect(self.open_morph_dialog)
        left_lay.addWidget(self.btn_morph)

        left_lay.addStretch()
        splitter.addWidget(left_panel)

        self.plotter = QtInteractor(central)
        self.plotter.set_background("#0a0c10")
        splitter.addWidget(self.plotter.interactor)
        splitter.setSizes([420, 960])

        self.btn_fetch_a.clicked.connect(lambda: self.fetch_pdb('A'))
        self.btn_fetch_b.clicked.connect(lambda: self.fetch_pdb('B'))
        self.btn_file_a.clicked.connect(lambda: self.open_file('A'))
        self.btn_file_b.clicked.connect(lambda: self.open_file('B'))

    def _populate_chain_combo(self, combo, atoms):
        combo.blockSignals(True)
        combo.clear()
        combo.addItem(self.t('chain_auto'), userData=None)
        chains = sorted({a['chain'] for a in atoms if a.get('category') == 'polymer'})
        for ch in chains:
            combo.addItem(f"Chain {ch}", userData=ch)
        combo.blockSignals(False)

    def update_language(self):
        self.update_base_language()
        self.setWindowTitle(self.t('str_title'))
        self.grp_str_a.setTitle(self.t('grp_str_a'))
        self.grp_str_b.setTitle(self.t('grp_str_b'))
        self.txt_pdb_a.setPlaceholderText(self.t('pdb_placeholder'))
        self.txt_pdb_b.setPlaceholderText(self.t('pdb_placeholder'))
        self.btn_fetch_a.setText(self.t('btn_fetch'))
        self.btn_fetch_b.setText(self.t('btn_fetch'))
        self.btn_file_a.setText(self.t('btn_file'))
        self.btn_file_b.setText(self.t('btn_file'))
        self.lbl_chain_a.setText(self.t('lbl_chain_sel'))
        self.lbl_chain_b.setText(self.t('lbl_chain_sel'))
        self._populate_chain_combo(self.combo_chain_a, self.atoms_A)
        self._populate_chain_combo(self.combo_chain_b, self.atoms_B)
        self.btn_align.setText(self.t('btn_run_str_align'))
        self.btn_save_pdb.setText(self.t('btn_save_aligned_pdb'))
        self.btn_save_tsv.setText(self.t('btn_save_align_tsv'))
        self.btn_morph.setText(self.t('btn_tool_morph'))
        if self.last_align_result is None:
            self.lbl_rmsd.setText(self.t('lbl_rmsd_empty'))
        if not self.atoms_A:
            self.lbl_status_a.setText(self.t('status_empty'))
        if not self.atoms_B:
            self.lbl_status_b.setText(self.t('status_empty'))

    def fetch_pdb(self, sid):
        txt_w = self.txt_pdb_a if sid == 'A' else self.txt_pdb_b
        lbl_s = self.lbl_status_a if sid == 'A' else self.lbl_status_b
        btn_f = self.btn_fetch_a if sid == 'A' else self.btn_fetch_b
        code = txt_w.text().strip().upper()
        if len(code) < 4:
            return QMessageBox.warning(self, self.t('dlg_error'), self.t('dlg_err_code'))
        lbl_s.setText(self.t('status_fetching', code=code))
        btn_f.setEnabled(False)
        worker = FetchWorker(code)
        setattr(self, f'_fetch_worker_{sid}', worker)
        worker.finished_result.connect(lambda res: (
            btn_f.setEnabled(True),
            self._set_atoms(sid, parse_structure_text(res.text, filename_hint=res.filename)[0], res.label)
        ))
        worker.error.connect(lambda err: (
            btn_f.setEnabled(True),
            lbl_s.setText(self.t('status_empty')),
            QMessageBox.critical(self, self.t('dlg_error'), err)
        ))
        worker.start()

    def open_file(self, sid):
        path, _ = QFileDialog.getOpenFileName(self, self.t('btn_file'), "", "Structure Files (*.pdb *.cif *.mmcif *.ent *.txt)")
        if path:
            try:
                with open(path, 'r', encoding='utf-8', errors='ignore') as f:
                    atoms, _ = parse_structure_text(f.read(), filename_hint=os.path.basename(path))
            except OSError as e:
                QMessageBox.critical(self, self.t('dlg_error'), str(e))
                return
            self._set_atoms(sid, atoms, os.path.basename(path))

    def _set_atoms(self, sid, atoms, lbl):
        if not atoms:
            return QMessageBox.warning(self, self.t('dlg_error'), self.t('dlg_err_no_atoms'))
        if sid == 'A':
            self.atoms_A = atoms
            self.lbl_status_a.setText(self.t('status_loaded', label=lbl, total=len(atoms)))
            self._populate_chain_combo(self.combo_chain_a, atoms)
        else:
            self.atoms_B = atoms
            self.lbl_status_b.setText(self.t('status_loaded', label=lbl, total=len(atoms)))
            self._populate_chain_combo(self.combo_chain_b, atoms)
        self.last_align_result = None
        self.btn_save_pdb.setEnabled(False)
        self.btn_save_tsv.setEnabled(False)
        self.btn_morph.setEnabled(bool(self.atoms_A and self.atoms_B))
        self.lbl_rmsd.setText(self.t('lbl_rmsd_empty'))
        self.render_structures(self.atoms_A, self.atoms_B)

    def run_alignment(self):
        if not self.atoms_A or not self.atoms_B:
            return QMessageBox.warning(self, self.t('dlg_error'), self.t('err_str_missing'))
        try:
            ch_a = self.combo_chain_a.currentData() if self.combo_chain_a.count() > 0 else None
            ch_b = self.combo_chain_b.currentData() if self.combo_chain_b.count() > 0 else None
            res = StructuralAligner.align_detailed(self.atoms_A, self.atoms_B, chain_a=ch_a, chain_b=ch_b)
            self.last_align_result = res
            self.btn_save_pdb.setEnabled(True)
            self.btn_save_tsv.setEnabled(True)
            self.btn_morph.setEnabled(True)
            self.lbl_rmsd.setText(
                f"RMSD: {res.rmsd:.3f} Å | TM-Score: {res.tm_score:.4f} (Matched: {res.n_pairs} CA)\n"
                f"All-Pairs RMSD: {res.rmsd_all:.3f} Å ({res.n_all} pairs) | "
                f"Chains: {res.chain_a}:{res.chain_b} | Seq ID: {res.seq_identity * 100:.1f}%"
            )
            self.render_structures(self.atoms_A, res.atoms_b)
        except Exception as e:
            QMessageBox.critical(self, self.t('dlg_error'), self.t('err_str_align') + f"\n{str(e)}")

    def open_morph_dialog(self):
        target_b = self.last_align_result.atoms_b if self.last_align_result else self.atoms_B
        dlg = MorphDialog(self, atoms_A=self.atoms_A, atoms_B=target_b, lang=self.lang)
        self._last_morph_dialog = dlg
        dlg.exec()

    def save_aligned_pdb(self):
        if not self.last_align_result:
            return
        path, _ = QFileDialog.getSaveFileName(self, self.t('btn_save_aligned_pdb'), "aligned_mobile.pdb", "PDB Files (*.pdb)")
        if path:
            try:
                with open(path, 'w', encoding='utf-8') as f:
                    f.write(format_pdb(self.last_align_result.atoms_b))
                QMessageBox.information(self, self.t('dlg_success'), f"Saved:\n{path}")
            except OSError as e:
                QMessageBox.critical(self, self.t('dlg_error'), str(e))

    def save_alignment_tsv(self):
        if not self.last_align_result:
            return
        path, _ = QFileDialog.getSaveFileName(self, self.t('btn_save_align_tsv'), "residue_distances.tsv", "TSV Files (*.tsv *.txt)")
        if path:
            try:
                with open(path, 'w', encoding='utf-8') as f:
                    f.write(write_alignment_table(self.last_align_result))
                QMessageBox.information(self, self.t('dlg_success'), f"Saved:\n{path}")
            except OSError as e:
                QMessageBox.critical(self, self.t('dlg_error'), str(e))

    def render_structures(self, a_A, a_B):
        self.plotter.clear()
        try:
            self.plotter.renderer.remove_all_lights()
            headlight = pv.Light(light_type='headlight')
            headlight.intensity = 0.55
            self.plotter.add_light(headlight)
            key_l = pv.Light(position=(30, 45, 50), focal_point=(0, 0, 0), light_type='cameralight')
            key_l.intensity = 0.85
            self.plotter.add_light(key_l)
            self.plotter.enable_anti_aliasing('fxaa')
        except Exception:
            pass

        all_atoms = (a_A or []) + (a_B or [])
        if not all_atoms:
            self.plotter.render()
            return

        centroid = np.array([[a['x'], a['y'], a['z']] for a in all_atoms], float).mean(axis=0)

        def add_structure_cartoon(atoms, color):
            if not atoms:
                return
            active = list(range(len(atoms)))
            cols = np.tile(color, (len(atoms), 1))
            tubes = cartoon_tubes(atoms, active, cols, centroid, thickness=1.0)
            for t in tubes:
                t.cell_data.clear()
            if tubes:
                merged = tubes[0] if len(tubes) == 1 else pv.merge(tubes, merge_points=False).extract_surface(
                    pass_pointid=False, pass_cellid=False, algorithm='dataset_surface'
                )
                self.plotter.add_mesh(
                    merged, color=color, smooth_shading=True, lighting=True,
                    specular=0.6, specular_power=30.0, ambient=0.25, diffuse=0.75
                )

        col_a = (0.20, 0.80, 0.80)
        col_b = (0.95, 0.50, 0.20)
        if a_A:
            add_structure_cartoon(a_A, col_a)
        if a_B:
            add_structure_cartoon(a_B, col_b)

        legs = []
        if a_A:
            legs.append(["Structure A (Target)", col_a])
        if a_B:
            legs.append(["Structure B (Mobile)", col_b])
        if legs:
            self.plotter.add_legend(labels=legs, loc='upper right', bcolor=None)

        self.plotter.reset_camera()
        self.plotter.render()


# =====================================================================
# Modül: Eşzamanlı Dizi-Yapı Gezinti Çubuğu (Sequence-Structure Inspector)
# =====================================================================
class ResidueCellWidget(QFrame):
    """Interactive residue tile displaying 1-letter code on top and residue number below."""

    # Secondary structure soft background tones (Helix: Pink, Sheet: Yellow, Coil: Gray)
    SS_PALETTE = {
        'H': ('#4a1d3a', '#ec4899', '#fce7f3'),  # Helix: Soft Pink
        'E': ('#453815', '#eab308', '#fef08a'),  # Sheet: Soft Yellow
        'C': ('#1e293b', '#64748b', '#e2e8f0'),  # Coil: Soft Gray
    }

    # Physicochemical soft background tones (Charged, Hydrophobic, Polar, Nucleic)
    PHYS_PALETTE = {
        'hydrophobic': ('#3b2a18', '#f59e0b', '#fde68a'),  # Hydrophobic: Warm Amber
        'charged_pos': ('#172e54', '#3b82f6', '#bfdbfe'),  # Charged (+): Soft Blue
        'charged_neg': ('#471b24', '#ef4444', '#fecaca'),  # Charged (-): Soft Coral/Red
        'polar':       ('#13383c', '#14b8a6', '#99f6e4'),  # Polar: Soft Teal/Cyan
        'nucleic':     ('#2e1d4c', '#a855f7', '#e9d5ff'),  # Nucleic: Soft Purple
        'other':       ('#1e293b', '#64748b', '#e2e8f0'),
    }

    CELL_WIDTH = 38
    CELL_HEIGHT = 46

    def __init__(self, inspector, index: int, res_info: dict, parent=None):
        super().__init__(parent)
        self.inspector = inspector
        self.index = index
        self.chain = res_info['chain']
        self.resi = int(res_info['resi'])
        self.icode = res_info.get('icode', '') or ''
        self.res_name = res_info['res_name']
        self.one_letter = res_info['one_letter']
        self.letter = self.one_letter
        self.ss = res_info.get('ss', 'C') or 'C'
        self.phys_class = res_info.get('phys_class', 'other')
        self.atom_indices = list(res_info.get('atom_indices', []))
        self.ca_index = int(res_info.get('ca_index', self.atom_indices[0] if self.atom_indices else 0))
        self.ca_coord = tuple(res_info.get('ca_coord', (0.0, 0.0, 0.0)))

        self.is_selected = False
        self.is_hovered = False
        self.is_focused = False

        self.setFixedSize(self.CELL_WIDTH, self.CELL_HEIGHT)
        self.setCursor(Qt.PointingHandCursor)
        self.setMouseTracking(True)

        lay = QVBoxLayout(self)
        lay.setContentsMargins(2, 2, 2, 2)
        lay.setSpacing(0)

        self.lbl_letter = QLabel(self.one_letter, self)
        self.lbl_letter.setAlignment(Qt.AlignCenter)
        self.lbl_letter.setAttribute(Qt.WA_TransparentForMouseEvents, True)

        resi_text = f"{self.resi}{self.icode}"
        self.lbl_resi = QLabel(resi_text, self)
        self.lbl_resi.setAlignment(Qt.AlignCenter)
        self.lbl_resi.setAttribute(Qt.WA_TransparentForMouseEvents, True)

        lay.addWidget(self.lbl_letter)
        lay.addWidget(self.lbl_resi)

        self.setToolTip(f"Chain {self.chain} | {self.res_name} {resi_text} ({self.one_letter}) | SS: {self.ss}")
        self.update_visual_style()

    def update_visual_style(self, scheme: str | None = None):
        if scheme is None and self.inspector is not None:
            scheme = self.inspector.color_scheme
        if scheme == 'physicochemical':
            bg, border, fg = self.PHYS_PALETTE.get(self.phys_class, self.PHYS_PALETTE['other'])
        else:
            bg, border, fg = self.SS_PALETTE.get(self.ss, self.SS_PALETTE['C'])

        border_width = 1
        if self.is_selected and (self.is_hovered or self.is_focused):
            border = '#38bdf8'
            bg = '#701a75'
            fg = '#ffffff'
            border_width = 2
        elif self.is_selected:
            border = '#f43f5e'
            bg = '#581c87'
            fg = '#ffffff'
            border_width = 2
        elif self.is_hovered or self.is_focused:
            border = '#38bdf8'
            border_width = 2

        self.setStyleSheet(
            f"ResidueCellWidget {{ background-color: {bg}; border: {border_width}px solid {border}; border-radius: 6px; }}"
        )
        self.lbl_letter.setStyleSheet(
            f"color: {fg}; font-size: 13px; font-weight: 800; background: transparent; border: none;"
        )
        self.lbl_resi.setStyleSheet(
            "color: #cbd5e1; font-size: 9px; font-weight: 600; background: transparent; border: none;"
        )

    def set_selected(self, state: bool):
        if self.is_selected != state:
            self.is_selected = state
            self.update_visual_style()

    def set_focused(self, state: bool):
        if self.is_focused != state:
            self.is_focused = state
            self.update_visual_style()

    def click(self, additive: bool = False):
        if self.inspector is not None:
            self.inspector.select_cell(self.index, additive=additive)

    def enterEvent(self, event):
        self.is_hovered = True
        self.update_visual_style()
        if self.inspector is not None:
            self.inspector.on_cell_hover_enter(self)
        super().enterEvent(event)

    def leaveEvent(self, event):
        self.is_hovered = False
        self.update_visual_style()
        if self.inspector is not None:
            self.inspector.on_cell_hover_leave(self)
        super().leaveEvent(event)

    def mousePressEvent(self, event):
        if event.button() == Qt.LeftButton and self.inspector is not None:
            self.inspector.on_cell_mouse_press(self, event)
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event):
        if (event.buttons() & Qt.LeftButton) and self.inspector is not None:
            self.inspector.on_cell_mouse_move(self, event)
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event):
        if event.button() == Qt.LeftButton and self.inspector is not None:
            self.inspector.on_cell_mouse_release(self, event)
        super().mouseReleaseEvent(event)

    def mouseDoubleClickEvent(self, event):
        if event.button() == Qt.LeftButton and self.inspector is not None:
            self.inspector.on_cell_double_click(self, event)
        super().mouseDoubleClickEvent(event)


class SequenceInspectorWidget(QGroupBox):
    """Bidirectional Sequence-Structure Inspector bar with chain tabs, horizontal scroll,
    hover highlighting, click/double-click selection, and mouse range dragging.
    """

    def __init__(self, viewer_window, parent=None):
        super().__init__(parent)
        self.viewer = viewer_window
        self.lang = getattr(viewer_window, 'lang', 'en') if viewer_window is not None else 'en'
        self.chain_data: dict[str, list[dict]] = {}
        self.current_chain: str = ""
        self.cells: list[ResidueCellWidget] = []
        self.cell_by_key: dict[tuple[str, int, str], ResidueCellWidget] = {}
        self.color_scheme: str = 'ss'  # 'ss' | 'physicochemical'
        self.focused_cell_index: int | None = None

        self._drag_start_idx: int | None = None
        self._drag_end_idx: int | None = None
        self._is_dragging: bool = False

        self._setup_ui()
        self.update_language(self.lang)

    def t(self, key, **kwargs):
        if self.viewer is not None and hasattr(self.viewer, 't'):
            return self.viewer.t(key, **kwargs)
        txt = TRANSLATIONS.get(self.lang, TRANSLATIONS['en']).get(key, key)
        return txt.format(**kwargs) if kwargs and isinstance(txt, str) else txt

    def _setup_ui(self):
        self.setMaximumHeight(130)
        self.setMinimumHeight(108)
        main_lay = QVBoxLayout(self)
        main_lay.setContentsMargins(10, 8, 10, 6)
        main_lay.setSpacing(4)

        # Top header bar: Chain tabs + Color scheme selector + Info label
        header_row = QHBoxLayout()
        header_row.setContentsMargins(0, 0, 0, 0)
        header_row.setSpacing(8)

        self.tab_chains = QTabBar(self)
        self.chain_tabs = self.tab_chains
        self.tab_chains.setExpanding(False)
        self.tab_chains.setDrawBase(False)
        self.tab_chains.setStyleSheet(
            "QTabBar::tab { background: #152238; color: #a7b5c9; border: 1px solid #314158; "
            "border-radius: 6px; padding: 3px 10px; margin-right: 4px; font-weight: 700; font-size: 11px; } "
            "QTabBar::tab:selected { background: #1d2d49; color: #8de5b8; border-color: #8de5b8; }"
        )
        self.tab_chains.currentChanged.connect(self._on_chain_tab_changed)
        header_row.addWidget(self.tab_chains)

        header_row.addStretch(1)

        self.lbl_seq_info = QLabel(self)
        self.lbl_seq_info.setStyleSheet("color: #94a3b8; font-size: 11px; font-weight: 600;")
        header_row.addWidget(self.lbl_seq_info)

        self.lbl_color_mode = QLabel(self)
        self.lbl_color_mode.setStyleSheet("color: #cbd5e1; font-size: 11px;")
        header_row.addWidget(self.lbl_color_mode)

        self.combo_seq_color = QComboBox(self)
        self.combo_seq_color.setFixedHeight(24)
        self.combo_seq_color.setStyleSheet(
            "QComboBox { padding: 2px 8px; font-size: 11px; border-radius: 6px; }"
        )
        self.combo_seq_color.currentIndexChanged.connect(self._on_color_mode_changed)
        header_row.addWidget(self.combo_seq_color)

        main_lay.addLayout(header_row)

        # Horizontal scrollable sequence strip
        self.scroll_area = QScrollArea(self)
        self.scroll_area.setWidgetResizable(True)
        self.scroll_area.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.scroll_area.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self.scroll_area.setFixedHeight(62)

        self.seq_container = QWidget()
        self.seq_layout = QHBoxLayout(self.seq_container)
        self.seq_layout.setContentsMargins(6, 4, 6, 4)
        self.seq_layout.setSpacing(4)
        self.seq_layout.setAlignment(Qt.AlignLeft | Qt.AlignVCenter)
        self.scroll_area.setWidget(self.seq_container)

        main_lay.addWidget(self.scroll_area)

    def update_language(self, lang: str | None = None):
        if lang is not None:
            self.lang = lang
        elif self.viewer is not None:
            self.lang = self.viewer.lang

        self.setTitle(self.t('seq_inspector_title'))
        self.lbl_color_mode.setText(self.t('seq_color_label'))

        cur_c = max(0, self.combo_seq_color.currentIndex())
        self.combo_seq_color.blockSignals(True)
        self.combo_seq_color.clear()
        self.combo_seq_color.addItems(TRANSLATIONS.get(self.lang, TRANSLATIONS['en'])['seq_color_modes'])
        self.combo_seq_color.setCurrentIndex(cur_c)
        self.combo_seq_color.blockSignals(False)

        for i in range(self.tab_chains.count()):
            ch = self.tab_chains.tabData(i)
            if ch and ch in self.chain_data:
                self.tab_chains.setTabText(i, self.t('seq_chain_tab', chain=ch, count=len(self.chain_data[ch])))

        if not self.chain_data:
            self.lbl_seq_info.setText(self.t('seq_empty'))
        else:
            self._update_selection_summary_label()

    def _on_color_mode_changed(self, idx: int):
        self.color_scheme = 'physicochemical' if idx == 1 else 'ss'
        for cell in self.cells:
            cell.update_visual_style(self.color_scheme)

    def set_color_scheme(self, scheme: str):
        self.color_scheme = 'physicochemical' if scheme == 'physicochemical' else 'ss'
        self.combo_seq_color.blockSignals(True)
        self.combo_seq_color.setCurrentIndex(1 if self.color_scheme == 'physicochemical' else 0)
        self.combo_seq_color.blockSignals(False)
        for cell in self.cells:
            cell.update_visual_style(self.color_scheme)

    def load_atoms(self, atoms: list[dict]):
        """Populate chain tabs and sequence strip from parsed structure atoms."""
        self.chain_data = extract_chain_residues(atoms)
        self.focused_cell_index = None
        self._drag_start_idx = None
        self._drag_end_idx = None
        self._is_dragging = False

        self.tab_chains.blockSignals(True)
        while self.tab_chains.count() > 0:
            self.tab_chains.removeTab(0)

        chains = list(self.chain_data.keys())
        for ch in chains:
            tab_idx = self.tab_chains.addTab(
                self.t('seq_chain_tab', chain=ch, count=len(self.chain_data[ch]))
            )
            self.tab_chains.setTabData(tab_idx, ch)
        self.tab_chains.blockSignals(False)

        if chains:
            self.current_chain = chains[0]
            self.tab_chains.setCurrentIndex(0)
            self._rebuild_chain_strip(self.current_chain)
        else:
            self.current_chain = ""
            self._clear_strip()
            self.lbl_seq_info.setText(self.t('seq_empty'))

    def _clear_strip(self):
        self.cells.clear()
        self.cell_by_key.clear()
        while self.seq_layout.count():
            item = self.seq_layout.takeAt(0)
            w = item.widget()
            if w is not None:
                w.setParent(None)
                w.deleteLater()

    def _rebuild_chain_strip(self, chain_id: str):
        self._clear_strip()
        residues = self.chain_data.get(chain_id, [])
        step = ResidueCellWidget.CELL_WIDTH + self.seq_layout.spacing()
        margin_left = 6
        for idx, res_info in enumerate(residues):
            cell = ResidueCellWidget(self, idx, res_info, self.seq_container)
            cell.update_visual_style(self.color_scheme)
            # Explicitly set deterministic geometry so headless/offscreen tests have exact x-coordinates immediately
            cell.setGeometry(margin_left + idx * step, 4, ResidueCellWidget.CELL_WIDTH, ResidueCellWidget.CELL_HEIGHT)
            self.seq_layout.addWidget(cell)
            self.cells.append(cell)
            self.cell_by_key[(chain_id, int(res_info['resi']), res_info.get('icode', '') or '')] = cell

        total_w = margin_left * 2 + max(0, len(self.cells) * step)
        self.seq_container.setMinimumWidth(total_w)
        self.seq_container.resize(max(total_w, self.scroll_area.viewport().width()), 56)
        self.seq_layout.activate()

        hbar = self.scroll_area.horizontalScrollBar()
        vp_w = max(200, self.scroll_area.viewport().width())
        if total_w > vp_w and hbar.maximum() < total_w - vp_w:
            hbar.setRange(0, total_w - vp_w)
        hbar.setValue(0)

        if self.viewer is not None:
            self.sync_selection_from_indices(self.viewer.selected_indices)
        self._update_selection_summary_label()

    def _on_chain_tab_changed(self, tab_idx: int):
        if tab_idx < 0:
            return
        ch = self.tab_chains.tabData(tab_idx)
        if ch and ch != self.current_chain:
            self.current_chain = ch
            self._rebuild_chain_strip(ch)

    def set_active_chain(self, chain_id: str):
        for i in range(self.tab_chains.count()):
            if self.tab_chains.tabData(i) == chain_id:
                if self.tab_chains.currentIndex() != i:
                    self.tab_chains.setCurrentIndex(i)
                elif self.current_chain != chain_id:
                    self.current_chain = chain_id
                    self._rebuild_chain_strip(chain_id)
                return

    def get_sequence_string(self, chain_id: str | None = None) -> str:
        ch = chain_id or self.current_chain
        if ch == self.current_chain and self.cells:
            return "".join(c.one_letter for c in self.cells)
        return "".join(r['one_letter'] for r in self.chain_data.get(ch, []))

    def get_residue_numbers(self, chain_id: str | None = None) -> list[int]:
        ch = chain_id or self.current_chain
        if ch == self.current_chain and self.cells:
            return [c.resi for c in self.cells]
        return [int(r['resi']) for r in self.chain_data.get(ch, [])]

    def on_cell_hover_enter(self, cell: ResidueCellWidget):
        ss_map = {
            'H': self.t('seq_ss_helix'),
            'E': self.t('seq_ss_sheet'),
            'C': self.t('seq_ss_coil'),
        }
        phys_map = {
            'hydrophobic': self.t('seq_phys_hydrophobic'),
            'charged_pos': self.t('seq_phys_charged_pos'),
            'charged_neg': self.t('seq_phys_charged_neg'),
            'polar': self.t('seq_phys_polar'),
            'nucleic': self.t('seq_phys_nucleic'),
            'other': self.t('seq_phys_other'),
        }
        self.lbl_seq_info.setText(
            self.t(
                'seq_info_hover',
                chain=cell.chain,
                resn=cell.res_name,
                resi=f"{cell.resi}{cell.icode}",
                letter=cell.one_letter,
                ss=ss_map.get(cell.ss, cell.ss),
                phys=phys_map.get(cell.phys_class, cell.phys_class),
            )
        )
        if self.viewer is not None:
            self.viewer.show_residue_hover_highlight(cell.ca_index)

    def on_cell_hover_leave(self, cell: ResidueCellWidget):
        if self.viewer is not None:
            self.viewer.clear_residue_hover_highlight()
        self._update_selection_summary_label()

    def on_cell_mouse_press(self, cell: ResidueCellWidget, event):
        self._drag_start_idx = cell.index
        self._drag_end_idx = cell.index
        self._is_dragging = True
        additive = bool(event.modifiers() & Qt.ControlModifier)
        if bool(event.modifiers() & Qt.ShiftModifier) and self.focused_cell_index is not None:
            self.select_residue_range(self.focused_cell_index, cell.index, additive=additive)
        else:
            self.select_cell(cell.index, additive=additive)

    def on_cell_mouse_move(self, cell: ResidueCellWidget, event):
        if not self._is_dragging or self._drag_start_idx is None or not self.cells:
            return
        try:
            global_pt = event.globalPosition().toPoint()
        except AttributeError:
            global_pt = event.globalPos()
        local_pt = self.seq_container.mapFromGlobal(global_pt)
        target_idx = self._cell_index_at_x(local_pt.x())
        if target_idx is not None and target_idx != self._drag_end_idx:
            self._drag_end_idx = target_idx
            self.select_residue_range(self._drag_start_idx, target_idx, additive=False)

    def on_cell_mouse_release(self, cell: ResidueCellWidget, event):
        if self._is_dragging and self._drag_start_idx is not None:
            try:
                global_pt = event.globalPosition().toPoint()
            except AttributeError:
                global_pt = event.globalPos()
            local_pt = self.seq_container.mapFromGlobal(global_pt)
            target_idx = self._cell_index_at_x(local_pt.x())
            if target_idx is not None and target_idx != self._drag_start_idx:
                self.select_residue_range(self._drag_start_idx, target_idx, additive=False)
        self._is_dragging = False
        self._drag_start_idx = None
        self._drag_end_idx = None

    def on_cell_double_click(self, cell: ResidueCellWidget, event):
        self.select_cell(cell.index, additive=False, zoom=True)

    def _cell_index_at_x(self, x_pos: int) -> int | None:
        if not self.cells:
            return None
        best_idx = 0
        best_dist = float('inf')
        for idx, c in enumerate(self.cells):
            cx = c.x() + c.width() // 2
            d = abs(x_pos - cx)
            if d < best_dist:
                best_dist = d
                best_idx = idx
        return best_idx

    def select_cell(self, index: int, additive: bool = False, zoom: bool = False):
        if not (0 <= index < len(self.cells)):
            return
        cell = self.cells[index]
        self.focused_cell_index = index
        for i, c in enumerate(self.cells):
            c.set_focused(i == index)
        cmd = f"resi {cell.resi} and chain {cell.chain}"
        if self.viewer is not None:
            self.viewer.select_from_sequence_inspector(
                cell.atom_indices, cmd, additive=additive, zoom=zoom
            )

    def select_residue_range(self, start_idx: int, end_idx: int, additive: bool = False):
        if not self.cells:
            return
        lo = max(0, min(start_idx, end_idx))
        hi = min(len(self.cells) - 1, max(start_idx, end_idx))
        selected_cells = self.cells[lo:hi + 1]
        if not selected_cells:
            return
        self.focused_cell_index = end_idx
        atom_indices = []
        for c in selected_cells:
            atom_indices.extend(c.atom_indices)
        chain = selected_cells[0].chain
        r_start = selected_cells[0].resi
        r_end = selected_cells[-1].resi
        if r_start <= r_end and r_start >= 0:
            cmd = f"resi {r_start}-{r_end} and chain {chain}"
        else:
            resi_list = ",".join(str(c.resi) for c in selected_cells)
            cmd = f"resi {resi_list} and chain {chain}"
        if self.viewer is not None:
            self.viewer.select_from_sequence_inspector(
                atom_indices, cmd, additive=additive, zoom=False
            )

    def sync_selection_from_indices(self, selected_atom_indices: set[int]):
        for cell in self.cells:
            has_sel = any(idx in selected_atom_indices for idx in cell.atom_indices)
            cell.set_selected(has_sel)
        self._update_selection_summary_label()

    def _update_selection_summary_label(self):
        if not self.cells:
            self.lbl_seq_info.setText(self.t('seq_empty'))
            return
        sel_res = sum(1 for c in self.cells if c.is_selected)
        sel_atoms = len(self.viewer.selected_indices) if self.viewer is not None else 0
        self.lbl_seq_info.setText(self.t('seq_info_selected', count=sel_res, atoms=sel_atoms))

    def scroll_to_residue(self, chain: str, resi: int, icode: str = "") -> ResidueCellWidget | None:
        """Locate residue in sequence strip, switch chain tab if needed, scroll horizontally,
        and highlight the corresponding cell.
        """
        if chain in self.chain_data and chain != self.current_chain:
            self.set_active_chain(chain)

        key = (chain, int(resi), icode or "")
        cell = self.cell_by_key.get(key)
        if cell is None:
            for c in self.cells:
                if c.resi == int(resi):
                    cell = c
                    break
        if cell is None:
            return None

        self.focused_cell_index = cell.index
        for c in self.cells:
            c.set_focused(c is cell)

        self.seq_layout.activate()
        step = ResidueCellWidget.CELL_WIDTH + self.seq_layout.spacing()
        target_x = cell.x() if cell.x() > 0 else (6 + cell.index * step)

        self.scroll_area.ensureWidgetVisible(cell, 50, 0)

        # Ensure deterministic scroll bar position even in headless / unshown widgets
        hbar = self.scroll_area.horizontalScrollBar()
        total_w = max(self.seq_container.width(), 12 + len(self.cells) * step)
        vp_w = self.scroll_area.viewport().width()
        if vp_w <= 100 or vp_w >= total_w:
            vp_w = min(400, max(120, total_w // 2))
        max_scroll = max(0, total_w - vp_w)
        if hbar.maximum() < max_scroll:
            hbar.setRange(0, max_scroll)
        desired_val = max(0, min(max_scroll, target_x - vp_w // 2 + cell.width() // 2))
        if cell.index > 0 and desired_val == 0 and max_scroll > 0 and target_x > 0:
            desired_val = min(max_scroll, target_x)
        hbar.setValue(desired_val)
        return cell


# =====================================================================
# Modül: 2B Ligand Etkileşim Haritası Diyaloğu (PoseView / SVG)
# =====================================================================
class LigandDiagramDialog(QDialog):
    """Interactive 2D Ligand Interaction Diagram (PoseView style) dialog with
    QSvgWidget rendering and publication-grade SVG / 300 DPI PNG export.
    """

    def __init__(self, parent=None, atoms: list[dict] | None = None, lang: str | None = None, cutoff: float = 4.0):
        super().__init__(parent)
        if atoms is None and parent is not None and hasattr(parent, 'atoms'):
            atoms = parent.atoms
        if lang is None:
            lang = getattr(parent, 'lang', 'en') if parent is not None else 'en'
        self.atoms = list(atoms) if atoms else []
        self.lang = lang if lang in TRANSLATIONS else 'en'
        self.ligands = list_structure_ligands(self.atoms, include_inorganic=True)
        self.svg_content = ""
        self.current_analysis = None

        self.setWindowTitle(self.t('interaction_2d_title'))
        self.resize(960, 760)
        self._setup_ui(cutoff)
        self.refresh_diagram()

    def t(self, key: str, **kwargs) -> str:
        text = TRANSLATIONS.get(self.lang, TRANSLATIONS['en']).get(key, key)
        return text.format(**kwargs) if kwargs else text

    def _setup_ui(self, cutoff: float):
        lay = QVBoxLayout(self)
        lay.setContentsMargins(12, 12, 12, 12)
        lay.setSpacing(10)

        # Top control bar
        top_bar = QHBoxLayout()
        self.lbl_ligand = QLabel(self.t('lbl_select_ligand'))
        self.combo_ligand = QComboBox()
        for lig in self.ligands:
            self.combo_ligand.addItem(lig['label'], userData=lig)
        self.combo_ligand.currentIndexChanged.connect(self.refresh_diagram)
        top_bar.addWidget(self.lbl_ligand)
        top_bar.addWidget(self.combo_ligand, 1)

        self.lbl_cutoff = QLabel(self.t('lbl_pocket_cutoff'))
        self.spin_cutoff = QDoubleSpinBox()
        self.spin_cutoff.setRange(2.5, 6.0)
        self.spin_cutoff.setSingleStep(0.2)
        self.spin_cutoff.setDecimals(1)
        self.spin_cutoff.setValue(float(cutoff))
        self.spin_cutoff.valueChanged.connect(self.refresh_diagram)
        top_bar.addWidget(self.lbl_cutoff)
        top_bar.addWidget(self.spin_cutoff)

        self.chk_dark = QCheckBox(self.t('chk_diagram_dark'))
        self.chk_dark.setChecked(False)
        self.chk_dark.stateChanged.connect(self.refresh_diagram)
        top_bar.addWidget(self.chk_dark)
        lay.addLayout(top_bar)

        # Center SVG Vector Viewport
        self.svg_widget = QSvgWidget(self)
        self.svg_widget.setMinimumSize(760, 560)
        lay.addWidget(self.svg_widget, 1)

        # Bottom Export Bar
        bot_bar = QHBoxLayout()
        bot_bar.addStretch()
        self.btn_save_svg = QPushButton(self.t('btn_save_svg_2d'))
        self.btn_save_svg.clicked.connect(lambda: self.save_svg())
        self.btn_save_png = QPushButton(self.t('btn_save_png_2d'))
        self.btn_save_png.clicked.connect(lambda: self.save_png())
        bot_bar.addWidget(self.btn_save_svg)
        bot_bar.addWidget(self.btn_save_png)
        lay.addLayout(bot_bar)

    def refresh_diagram(self, *_):
        lig_chain, lig_resi, lig_name = None, None, None
        idx = self.combo_ligand.currentIndex()
        if 0 <= idx < len(self.ligands):
            sel = self.ligands[idx]
            lig_chain = sel['chain']
            lig_resi = sel['resi']
            lig_name = sel['res_name']

        cutoff = float(self.spin_cutoff.value())
        dark_mode = bool(self.chk_dark.isChecked())

        self.current_analysis = analyze_ligand_interactions(
            self.atoms,
            ligand_chain=lig_chain,
            ligand_resi=lig_resi,
            ligand_name=lig_name,
            cutoff=cutoff,
        )
        self.svg_content = generate_interaction_svg(
            self.current_analysis,
            cutoff=cutoff,
            width=920,
            height=700,
            dark_mode=dark_mode,
        )
        self.svg_widget.load(QByteArray(self.svg_content.encode('utf-8')))

    def save_svg(self, filepath: str | None = None) -> str | None:
        if not filepath:
            filepath, _ = QFileDialog.getSaveFileName(
                self,
                self.t('btn_save_svg_2d'),
                "ligand_interaction_2d.svg",
                "SVG Vector Graphics (*.svg)",
            )
        if not filepath:
            return None
        if not filepath.lower().endswith(".svg"):
            filepath += ".svg"
        try:
            with open(filepath, "w", encoding="utf-8") as f:
                f.write(self.svg_content)
        except OSError as e:
            QMessageBox.critical(self, self.t('dlg_error'), str(e))
            return None
        return filepath

    def save_png(self, filepath: str | None = None, dpi: int = 300) -> str | None:
        if not filepath:
            filepath, _ = QFileDialog.getSaveFileName(
                self,
                self.t('btn_save_png_2d'),
                "ligand_interaction_2d_300dpi.png",
                "PNG Image (*.png)",
            )
        if not filepath:
            return None
        if not filepath.lower().endswith(".png"):
            filepath += ".png"

        renderer = QSvgRenderer(QByteArray(self.svg_content.encode("utf-8")))
        scale_factor = max(1.0, float(dpi) / 96.0)
        w_px = int(round(920 * scale_factor))
        h_px = int(round(700 * scale_factor))

        image = QImage(w_px, h_px, QImage.Format_ARGB32)
        dpm = int(round(dpi / 0.0254))
        image.setDotsPerMeterX(dpm)
        image.setDotsPerMeterY(dpm)
        image.fill(Qt.white if not self.chk_dark.isChecked() else Qt.black)

        painter = QPainter(image)
        renderer.render(painter)
        painter.end()
        if not image.save(filepath, "PNG"):
            QMessageBox.critical(self, self.t('dlg_error'), f"Could not save PNG:\n{filepath}")
            return None
        return filepath


# =====================================================================
# Modül: SMILES ile 3B Molekül / Ligand Giriş Diyalogu
# =====================================================================
class SmilesInputDialog(QDialog):
    """Dialog for inputting or selecting a SMILES string and generating an optimized 3D ligand."""

    def __init__(self, parent=None, lang: str | None = None, has_protein: bool = False):
        super().__init__(parent)
        self.parent_viewer = parent
        if lang is None:
            lang = getattr(parent, 'lang', 'tr') if parent is not None else 'tr'
        self.lang = lang if lang in TRANSLATIONS else 'tr'
        self.has_protein = has_protein
        self.generated_atoms = []

        self.setWindowTitle(self.t('smiles_dialog_title'))
        self.setMinimumWidth(560)
        self._setup_ui()

    def t(self, key: str, **kwargs) -> str:
        text = TRANSLATIONS.get(self.lang, TRANSLATIONS['tr']).get(key, key)
        return text.format(**kwargs) if kwargs else text

    def _setup_ui(self):
        lay = QVBoxLayout(self)
        lay.setSpacing(12)
        lay.setContentsMargins(16, 16, 16, 16)

        # Template dropdown
        lbl_temp = QLabel(f"<b>{self.t('smiles_lbl_template')}</b>")
        lay.addWidget(lbl_temp)

        self.combo_template = QComboBox()
        self.combo_template.addItem(self.t('smiles_template_custom'), userData="")
        for name, smi in SMILES_TEMPLATES.items():
            self.combo_template.addItem(f"{name} ({smi})", userData=smi)
        self.combo_template.currentIndexChanged.connect(self._on_template_changed)
        lay.addWidget(self.combo_template)

        # SMILES Input
        lbl_smi = QLabel(f"<b>{self.t('smiles_lbl_input')}</b>")
        lay.addWidget(lbl_smi)

        self.txt_smiles = QLineEdit()
        self.txt_smiles.setPlaceholderText(self.t('smiles_placeholder'))
        self.txt_smiles.setText(SMILES_TEMPLATES.get('Aspirin', 'CC(=O)Oc1ccccc1C(=O)O'))
        self.combo_template.setCurrentIndex(1)  # Default Aspirin
        lay.addWidget(self.txt_smiles)

        # Name and placement options
        row_opt = QHBoxLayout()
        lbl_name = QLabel(f"<b>{self.t('smiles_lbl_name')}</b>")
        row_opt.addWidget(lbl_name)
        self.txt_name = QLineEdit("ASP")
        self.txt_name.setMaximumWidth(80)
        row_opt.addWidget(self.txt_name)
        row_opt.addStretch()
        lay.addLayout(row_opt)

        self.chk_place_protein = QCheckBox(
            self.t('smiles_place_protein') if self.has_protein else self.t('smiles_place_origin')
        )
        self.chk_place_protein.setChecked(True)
        lay.addWidget(self.chk_place_protein)

        # Action Buttons
        row_btn = QHBoxLayout()
        row_btn.addStretch()
        cancel_txt = "İptal" if self.lang == 'tr' else "Cancel"
        self.btn_cancel = QPushButton(cancel_txt)
        self.btn_cancel.clicked.connect(self.reject)
        row_btn.addWidget(self.btn_cancel)

        self.btn_generate = QPushButton(self.t('btn_generate_3d'))
        self.btn_generate.setDefault(True)
        self.btn_generate.clicked.connect(self.generate_molecule)
        row_btn.addWidget(self.btn_generate)
        lay.addLayout(row_btn)

    def _on_template_changed(self, idx: int):
        smi = self.combo_template.currentData()
        if smi:
            self.txt_smiles.setText(smi)
            text = self.combo_template.currentText().split(' ')[0]
            code_map = {'Aspirin': 'ASP', 'Kafein': 'CAF', 'Parasetamol': 'TYL', 'İbuprofen': 'IBU', 'ATP': 'ATP', 'Benzen': 'BNZ', 'Bütan': 'BUT'}
            self.txt_name.setText(code_map.get(text, 'LIG'))

    def generate_molecule(self):
        smiles = self.txt_smiles.text().strip()
        if not smiles:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('smiles_err_empty'))
            return

        res_name = self.txt_name.text().strip() or "LIG"
        center = None
        if self.chk_place_protein.isChecked() and self.has_protein and self.parent_viewer is not None:
            if self.parent_viewer.selected_indices and len(self.parent_viewer.selected_indices) > 0:
                coords = np.array([
                    [self.parent_viewer.atoms[i]['x'], self.parent_viewer.atoms[i]['y'], self.parent_viewer.atoms[i]['z']]
                    for i in self.parent_viewer.selected_indices if i < len(self.parent_viewer.atoms)
                ])
                if len(coords) > 0:
                    center = np.mean(coords, axis=0)
            if center is None and self.parent_viewer.atoms:
                coords = np.array([[a['x'], a['y'], a['z']] for a in self.parent_viewer.atoms])
                center = np.mean(coords, axis=0)

        try:
            atoms = build_ligand_from_smiles(smiles, res_name=res_name, center=center)
        except SMILESParseError as e:
            QMessageBox.warning(self, self.t('smiles_err_title'), f"SMILES Ayrıştırma Hatası:\n{e}")
            return
        except Exception as e:
            QMessageBox.warning(self, self.t('smiles_err_title'), f"3B Model Üretim Hatası:\n{e}")
            return

        self.generated_atoms = atoms
        self.accept()


# =====================================================================
# Modül: Konformasyonel Geçiş ve Morfoloji Sihirbazı (MorphDialog)
# =====================================================================
class MorphDialog(QDialog):
    """Conformational Transition and Morphing Wizard dialog."""

    def __init__(self, parent=None, atoms_A=None, atoms_B=None, lang: str | None = None):
        super().__init__(parent)
        self.parent_viewer = parent
        if lang is None:
            lang = getattr(parent, 'lang', 'tr') if parent is not None else 'tr'
        self.lang = lang if lang in TRANSLATIONS else 'tr'

        self.atoms_A = list(atoms_A) if atoms_A else []
        self.atoms_B = list(atoms_B) if atoms_B else []
        self.label_A = "Structure A" if self.atoms_A else ""
        self.label_B = "Structure B" if self.atoms_B else ""
        self.morph_result: MorphResult | None = None
        self._fetch_worker_A = None
        self._fetch_worker_B = None
        self.thread_pool = QThreadPool(self)
        self._morph_gen = 0
        self._morph_token: CancelToken | None = None
        self._inflight_signals: set[QObject] = set()

        self.setWindowTitle(self.t('morph_dialog_title'))
        self.setMinimumWidth(640)
        self._setup_ui()
        self._update_status_display()

    def t(self, key: str, **kwargs) -> str:
        text = TRANSLATIONS.get(self.lang, TRANSLATIONS['tr']).get(key, key)
        return text.format(**kwargs) if kwargs else text

    def cancel_morph(self):
        if self._morph_token is not None:
            self._morph_token.cancel()
            self._morph_token = None
        self._morph_gen += 1
        if hasattr(self, 'btn_generate'):
            self.btn_generate.setEnabled(True)
        if hasattr(self, 'progress_bar'):
            self.progress_bar.setVisible(False)
        if hasattr(self, 'btn_cancel_morph'):
            self.btn_cancel_morph.setVisible(False)

    def closeEvent(self, event):
        self.cancel_morph()
        self.thread_pool.clear()
        self.thread_pool.waitForDone(5000)
        for w_attr in ('_fetch_worker_A', '_fetch_worker_B'):
            w = getattr(self, w_attr, None)
            if w is not None and w.isRunning():
                w.cancel()
                w.wait(1000)
        super().closeEvent(event)

    def _setup_ui(self):
        lay = QVBoxLayout(self)
        lay.setSpacing(12)
        lay.setContentsMargins(16, 16, 16, 16)

        # Group A: Initial Structure
        self.grp_a = QGroupBox(self.t('morph_grp_a'))
        lay_a = QVBoxLayout(self.grp_a)
        row_a_top = QHBoxLayout()
        self.txt_pdb_a = QLineEdit()
        self.txt_pdb_a.setPlaceholderText(self.t('pdb_placeholder'))
        self.txt_pdb_a.returnPressed.connect(lambda: self._fetch_pdb('A'))
        self.btn_fetch_a = QPushButton(self.t('btn_fetch'))
        self.btn_fetch_a.clicked.connect(lambda: self._fetch_pdb('A'))
        self.btn_file_a = QPushButton(self.t('btn_file'))
        self.btn_file_a.clicked.connect(lambda: self._open_file('A'))
        row_a_top.addWidget(self.txt_pdb_a, 1)
        row_a_top.addWidget(self.btn_fetch_a)
        row_a_top.addWidget(self.btn_file_a)
        lay_a.addLayout(row_a_top)

        row_a_bot = QHBoxLayout()
        self.lbl_status_a = QLabel(self.t('status_empty'))
        self.lbl_status_a.setStyleSheet("color: #8992a0; font-size: 11px;")
        row_a_bot.addWidget(self.lbl_status_a, 1)

        has_viewer_atoms = (
            self.parent_viewer is not None
            and hasattr(self.parent_viewer, 'atoms')
            and bool(self.parent_viewer.atoms)
        )
        if has_viewer_atoms:
            self.btn_use_active_a = QPushButton(self.t('morph_btn_use_active'))
            self.btn_use_active_a.clicked.connect(self._use_active_for_a)
            row_a_bot.addWidget(self.btn_use_active_a)
        lay_a.addLayout(row_a_bot)
        lay.addWidget(self.grp_a)

        # Group B: Target Structure
        self.grp_b = QGroupBox(self.t('morph_grp_b'))
        lay_b = QVBoxLayout(self.grp_b)
        row_b_top = QHBoxLayout()
        self.txt_pdb_b = QLineEdit()
        self.txt_pdb_b.setPlaceholderText(self.t('pdb_placeholder'))
        self.txt_pdb_b.returnPressed.connect(lambda: self._fetch_pdb('B'))
        self.btn_fetch_b = QPushButton(self.t('btn_fetch'))
        self.btn_fetch_b.clicked.connect(lambda: self._fetch_pdb('B'))
        self.btn_file_b = QPushButton(self.t('btn_file'))
        self.btn_file_b.clicked.connect(lambda: self._open_file('B'))
        row_b_top.addWidget(self.txt_pdb_b, 1)
        row_b_top.addWidget(self.btn_fetch_b)
        row_b_top.addWidget(self.btn_file_b)
        lay_b.addLayout(row_b_top)

        self.lbl_status_b = QLabel(self.t('status_empty'))
        self.lbl_status_b.setStyleSheet("color: #8992a0; font-size: 11px;")
        lay_b.addWidget(self.lbl_status_b)
        lay.addWidget(self.grp_b)

        # Group Parameters
        self.grp_params = QGroupBox(self.t('morph_grp_params'))
        lay_params = QVBoxLayout(self.grp_params)

        row_p1 = QHBoxLayout()
        lbl_frames = QLabel(self.t('morph_lbl_frames'))
        self.spin_frames = QSpinBox()
        self.spin_frames.setRange(5, 120)
        self.spin_frames.setValue(30)
        self.spin_frames.setFixedWidth(70)

        lbl_loop = QLabel(self.t('morph_lbl_loop'))
        self.combo_loop = QComboBox()
        self.combo_loop.addItem(self.t('morph_loop_oneway'), userData='one_way')
        self.combo_loop.addItem(self.t('morph_loop_bounce'), userData='bounce')

        row_p1.addWidget(lbl_frames)
        row_p1.addWidget(self.spin_frames)
        row_p1.addSpacing(16)
        row_p1.addWidget(lbl_loop)
        row_p1.addWidget(self.combo_loop, 1)
        lay_params.addLayout(row_p1)

        row_p2 = QHBoxLayout()
        lbl_pacing = QLabel(self.t('morph_lbl_pacing'))
        self.combo_pacing = QComboBox()
        self.combo_pacing.addItem(self.t('morph_pacing_sinusoidal'), userData='sinusoidal')
        self.combo_pacing.addItem(self.t('morph_pacing_linear'), userData='linear')

        lbl_filter = QLabel(self.t('morph_lbl_filter'))
        self.combo_filter = QComboBox()
        self.combo_filter.addItem(self.t('morph_filter_auto'), userData='auto')
        self.combo_filter.addItem(self.t('morph_filter_backbone'), userData='backbone')

        row_p2.addWidget(lbl_pacing)
        row_p2.addWidget(self.combo_pacing, 1)
        row_p2.addSpacing(16)
        row_p2.addWidget(lbl_filter)
        row_p2.addWidget(self.combo_filter, 1)
        lay_params.addLayout(row_p2)

        row_p3 = QHBoxLayout()
        self.chk_pre_align = QCheckBox(self.t('morph_chk_prealign'))
        self.chk_pre_align.setChecked(True)
        self.chk_relax = QCheckBox(self.t('morph_chk_relax'))
        self.chk_relax.setChecked(True)
        row_p3.addWidget(self.chk_pre_align)
        row_p3.addWidget(self.chk_relax)
        lay_params.addLayout(row_p3)

        lay.addWidget(self.grp_params)

        # Status & Metrics
        self.lbl_summary = QLabel(self.t('morph_summary_empty'))
        self.lbl_summary.setStyleSheet("color: #7ee787; font-weight: bold; font-size: 12px; padding: 4px 0;")
        self.lbl_summary.setWordWrap(True)
        lay.addWidget(self.lbl_summary)

        row_prog = QHBoxLayout()
        self.progress_bar = QProgressBar()
        self.progress_bar.setRange(0, 0)
        self.progress_bar.setFixedHeight(14)
        self.progress_bar.setVisible(False)
        self.btn_cancel_morph = QPushButton(self.t('btn_cancel_task'))
        self.btn_cancel_morph.setFixedHeight(24)
        self.btn_cancel_morph.setStyleSheet("padding: 2px 10px; font-size: 11px;")
        self.btn_cancel_morph.clicked.connect(self.cancel_morph)
        self.btn_cancel_morph.setVisible(False)
        row_prog.addWidget(self.progress_bar, 1)
        row_prog.addWidget(self.btn_cancel_morph, 0)
        lay.addLayout(row_prog)

        # Action Buttons
        row_act = QHBoxLayout()
        self.btn_generate = QPushButton(self.t('morph_btn_generate'))
        self.btn_generate.setStyleSheet("background-color: #0284c7; color: white; font-weight: bold; padding: 6px 12px;")
        self.btn_generate.clicked.connect(lambda: self.generate_morph(async_run=True))

        self.btn_preview = QPushButton(self.t('morph_btn_preview'))
        self.btn_preview.setEnabled(False)
        self.btn_preview.setStyleSheet("background-color: #16a34a; color: white; font-weight: bold; padding: 6px 12px;")
        self.btn_preview.clicked.connect(self.preview_animation)

        self.btn_export = QPushButton(self.t('morph_btn_export'))
        self.btn_export.setEnabled(False)
        self.btn_export.clicked.connect(self.export_multi_model_pdb)

        self.btn_close = QPushButton("Close" if self.lang == 'en' else "Kapat")
        self.btn_close.clicked.connect(self.reject)

        row_act.addWidget(self.btn_generate)
        row_act.addWidget(self.btn_preview)
        row_act.addWidget(self.btn_export)
        row_act.addStretch()
        row_act.addWidget(self.btn_close)
        lay.addLayout(row_act)

    def _use_active_for_a(self):
        if self.parent_viewer is not None and getattr(self.parent_viewer, 'atoms', None):
            self.atoms_A = list(self.parent_viewer.atoms)
            label = getattr(self.parent_viewer, 'last_load_info', {}).get('base_label', 'Active Viewer Structure')
            self.label_A = label
            self._update_status_display()

    def _update_status_display(self):
        if self.atoms_A:
            lbl = self.label_A or "Loaded"
            self.lbl_status_a.setText(self.t('status_loaded', label=lbl, total=len(self.atoms_A)))
        else:
            self.lbl_status_a.setText(self.t('status_empty'))

        if self.atoms_B:
            lbl = self.label_B or "Loaded"
            self.lbl_status_b.setText(self.t('status_loaded', label=lbl, total=len(self.atoms_B)))
        else:
            self.lbl_status_b.setText(self.t('status_empty'))

    def _open_file(self, sid: str):
        path, _ = QFileDialog.getOpenFileName(
            self,
            self.t('btn_file'),
            "",
            "Structure Files (*.pdb *.cif *.mmcif *.ent *.txt)"
        )
        if path:
            try:
                with open(path, 'r', encoding='utf-8', errors='ignore') as f:
                    atoms, _ = parse_structure_text(f.read(), filename_hint=os.path.basename(path))
            except OSError as e:
                QMessageBox.critical(self, self.t('dlg_error'), str(e))
                return
            if not atoms:
                QMessageBox.warning(self, self.t('dlg_error'), self.t('dlg_err_no_atoms'))
                return
            if sid == 'A':
                self.atoms_A = atoms
                self.label_A = os.path.basename(path)
            else:
                self.atoms_B = atoms
                self.label_B = os.path.basename(path)
            self._update_status_display()
            self.morph_result = None
            self.btn_preview.setEnabled(False)
            self.btn_export.setEnabled(False)

    def _fetch_pdb(self, sid: str):
        txt_w = self.txt_pdb_a if sid == 'A' else self.txt_pdb_b
        lbl_s = self.lbl_status_a if sid == 'A' else self.lbl_status_b
        btn_f = self.btn_fetch_a if sid == 'A' else self.btn_fetch_b
        code = txt_w.text().strip().upper()
        if len(code) < 4:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('dlg_err_code'))
            return
        lbl_s.setText(self.t('status_fetching', code=code))
        btn_f.setEnabled(False)
        worker = FetchWorker(code)
        setattr(self, f'_fetch_worker_{sid}', worker)

        def on_ok(res):
            btn_f.setEnabled(True)
            atoms, _ = parse_structure_text(res.text, filename_hint=res.filename)
            if sid == 'A':
                self.atoms_A = atoms
                self.label_A = res.label
            else:
                self.atoms_B = atoms
                self.label_B = res.label
            self._update_status_display()
            self.morph_result = None
            self.btn_preview.setEnabled(False)
            self.btn_export.setEnabled(False)

        def on_err(err):
            btn_f.setEnabled(True)
            self._update_status_display()
            QMessageBox.critical(self, self.t('dlg_error'), err)

        worker.finished_result.connect(on_ok)
        worker.error.connect(on_err)
        worker.start()

    def _apply_morph_result(self, res: MorphResult):
        self.morph_result = res
        self.btn_preview.setEnabled(True)
        self.btn_export.setEnabled(True)
        relax_str = " (Relaxed)" if res.relaxation_applied else ""
        self.lbl_summary.setText(
            f"✅ {self.t('morph_summary_ready', frames=res.n_frames, atoms=res.n_atoms, rmsd=f'{res.rmsd_endpoints:.3f}')}{relax_str}"
        )

    def generate_morph(self, async_run: bool = False):
        if not self.atoms_A or not self.atoms_B:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('morph_err_missing_structures'))
            return

        n_frames = self.spin_frames.value()
        loop_mode = str(self.combo_loop.currentData() or 'one_way')
        method = str(self.combo_pacing.currentData() or 'sinusoidal')
        atom_filter = str(self.combo_filter.currentData() or 'auto')
        pre_align = self.chk_pre_align.isChecked()
        relax = self.chk_relax.isChecked()

        if self._morph_token is not None:
            self._morph_token.cancel()
        self._morph_gen += 1
        job_gen = self._morph_gen
        token = CancelToken(job_gen)
        self._morph_token = token

        if not async_run:
            try:
                self.btn_generate.setEnabled(False)
                self.lbl_summary.setText(self.t('morph_status_computing'))
                res = interpolate_conformations(
                    self.atoms_A,
                    self.atoms_B,
                    n_frames=n_frames,
                    method=method,
                    loop_mode=loop_mode,
                    pre_align=pre_align,
                    atom_filter=atom_filter,
                    relax=relax
                )
                self._apply_morph_result(res)
            except Exception as e:
                QMessageBox.critical(self, self.t('dlg_error'), f"{self.t('morph_err_failed')}\n{str(e)}")
                self.lbl_summary.setText(self.t('morph_summary_empty'))
            finally:
                self.btn_generate.setEnabled(True)
            return

        self.btn_generate.setEnabled(False)
        self.btn_preview.setEnabled(False)
        self.btn_export.setEnabled(False)
        self.lbl_summary.setText(self.t('morph_status_computing'))
        self.progress_bar.setVisible(True)
        self.btn_cancel_morph.setVisible(True)

        atoms_a_snap = [dict(a) for a in self.atoms_A]
        atoms_b_snap = [dict(a) for a in self.atoms_B]
        worker = ComputeWorker(
            interpolate_conformations,
            atoms_a_snap,
            atoms_b_snap,
            n_frames=n_frames,
            method=method,
            loop_mode=loop_mode,
            pre_align=pre_align,
            atom_filter=atom_filter,
            relax=relax,
            generation=job_gen,
            cancel_token=token,
        )
        sig = worker.signals
        self._inflight_signals.add(sig)

        def _on_ok(g, res):
            if g != self._morph_gen or token.is_cancelled():
                return
            self._apply_morph_result(res)

        def _on_err(g, err_msg):
            if g != self._morph_gen or token.is_cancelled():
                return
            QMessageBox.critical(self, self.t('dlg_error'), f"{self.t('morph_err_failed')}\n{err_msg}")
            self.lbl_summary.setText(self.t('morph_summary_empty'))

        def _on_done(g):
            self._inflight_signals.discard(sig)
            if g != self._morph_gen:
                return
            self.btn_generate.setEnabled(True)
            self.progress_bar.setVisible(False)
            self.btn_cancel_morph.setVisible(False)

        sig.result_ready.connect(_on_ok)
        sig.error.connect(_on_err)
        sig.finished.connect(_on_done)
        self.thread_pool.start(worker)

    def preview_animation(self):
        if not self.morph_result:
            return
        viewer = self.parent_viewer
        if viewer is not None and hasattr(viewer, 'load_morph_trajectory'):
            viewer.load_morph_trajectory(self.morph_result)
            self.accept()
        elif viewer is not None and hasattr(viewer, 'home_window') and hasattr(viewer.home_window, 'viewer'):
            v = viewer.home_window.viewer
            v.load_morph_trajectory(self.morph_result)
            v.showMaximized()
            self.accept()
        elif hasattr(viewer, 'home_window') and hasattr(viewer.home_window, 'open_viewer'):
            viewer.home_window.open_viewer()
            viewer.home_window.viewer.load_morph_trajectory(self.morph_result)
            self.accept()
        else:
            self.accept()

    def export_multi_model_pdb(self):
        if not self.morph_result:
            return
        default_name = f"morph_{self.morph_result.n_frames}frames.pdb"
        path, _ = QFileDialog.getSaveFileName(
            self,
            self.t('morph_btn_export'),
            default_name,
            "PDB Files (*.pdb)"
        )
        if path:
            try:
                self.morph_result.save_pdb(path)
                QMessageBox.information(
                    self,
                    self.t('dlg_success'),
                    f"{self.t('morph_saved_success')}\n{path}"
                )
            except Exception as e:
                QMessageBox.critical(self, self.t('dlg_error'), f"Save failed:\n{str(e)}")


# =====================================================================
# Modül: Yörünge ve Çoklu Model Oynatıcısı Kontrol Çubuğu (Playback Bar)
# =====================================================================
class TrajectoryPlayerBar(QWidget):
    """Modern playback control bar for MD trajectories and NMR multi-model ensembles."""
    def __init__(self, viewer, parent=None):
        super().__init__(parent)
        self.viewer = viewer
        self.setObjectName("TrajectoryPlayerBar")
        self.setFixedHeight(76)
        self.setup_ui()

    def setup_ui(self):
        main_layout = QVBoxLayout(self)
        main_layout.setContentsMargins(12, 6, 12, 6)
        main_layout.setSpacing(4)

        # Row 1: Timeline Scrubber + Frame / RMSD Info
        row_scrub = QHBoxLayout()
        row_scrub.setSpacing(10)
        self.slider_scrubber = QSlider(Qt.Horizontal)
        self.slider_scrubber.setRange(0, 0)
        self.slider_scrubber.setValue(0)
        self.slider_scrubber.setEnabled(False)
        self.slider_scrubber.setToolTip("Timeline Scrubber (Kare Zaman Çubuğu)")
        self.slider_scrubber.valueChanged.connect(self.viewer.on_scrubber_changed)

        self.lbl_info = QLabel("Single Model")
        self.lbl_info.setStyleSheet("color: #38bdf8; font-family: monospace; font-size: 11px; font-weight: bold;")
        self.lbl_info.setMinimumWidth(180)
        self.lbl_info.setAlignment(Qt.AlignRight | Qt.AlignVCenter)

        row_scrub.addWidget(self.slider_scrubber, 1)
        row_scrub.addWidget(self.lbl_info, 0)
        main_layout.addLayout(row_scrub)

        # Row 2: Playback Buttons + Loop + FPS Slider
        row_ctrl = QHBoxLayout()
        row_ctrl.setSpacing(8)

        self.btn_rewind = QPushButton("⏮")
        self.btn_rewind.setToolTip("Başa Sar / Rewind")
        self.btn_rewind.setFixedWidth(38)
        self.btn_rewind.setEnabled(False)
        self.btn_rewind.clicked.connect(self.viewer.on_traj_rewind)

        self.btn_step_back = QPushButton("◀")
        self.btn_step_back.setToolTip("Önceki Kare / Previous Frame")
        self.btn_step_back.setFixedWidth(32)
        self.btn_step_back.setEnabled(False)
        self.btn_step_back.clicked.connect(self.viewer.on_traj_prev_frame)

        self.btn_play = QPushButton("▶")
        self.btn_play.setToolTip("Oynat / Play")
        self.btn_play.setFixedWidth(42)
        self.btn_play.setEnabled(False)
        self.btn_play.clicked.connect(self.viewer.toggle_traj_play)

        self.btn_step_fwd = QPushButton("▸|")
        self.btn_step_fwd.setToolTip("Sonraki Kare / Next Frame")
        self.btn_step_fwd.setFixedWidth(32)
        self.btn_step_fwd.setEnabled(False)
        self.btn_step_fwd.clicked.connect(self.viewer.on_traj_next_frame)

        self.btn_end = QPushButton("⏭")
        self.btn_end.setToolTip("Son Kare / End")
        self.btn_end.setFixedWidth(38)
        self.btn_end.setEnabled(False)
        self.btn_end.clicked.connect(self.viewer.on_traj_end)

        self.btn_loop = QPushButton("🔁")
        self.btn_loop.setCheckable(True)
        self.btn_loop.setChecked(True)
        self.btn_loop.setToolTip("Döngü Açık/Kapalı (Loop On/Off)")
        self.btn_loop.setFixedWidth(38)
        self.btn_loop.setEnabled(False)

        row_ctrl.addWidget(self.btn_rewind)
        row_ctrl.addWidget(self.btn_step_back)
        row_ctrl.addWidget(self.btn_play)
        row_ctrl.addWidget(self.btn_step_fwd)
        row_ctrl.addWidget(self.btn_end)
        row_ctrl.addWidget(self.btn_loop)

        row_ctrl.addSpacing(16)

        self.lbl_fps_title = QLabel("FPS:")
        self.lbl_fps_title.setStyleSheet("color: #94a3b8; font-size: 11px;")
        self.slider_fps = QSlider(Qt.Horizontal)
        self.slider_fps.setRange(1, 60)
        self.slider_fps.setValue(30)
        self.slider_fps.setFixedWidth(90)
        self.slider_fps.setEnabled(False)
        self.slider_fps.valueChanged.connect(self.viewer.on_traj_fps_changed)

        self.lbl_fps_val = QLabel("30")
        self.lbl_fps_val.setStyleSheet("color: #f8fafc; font-family: monospace; font-size: 11px; font-weight: bold;")
        self.lbl_fps_val.setFixedWidth(24)

        row_ctrl.addWidget(self.lbl_fps_title)
        row_ctrl.addWidget(self.slider_fps)
        row_ctrl.addWidget(self.lbl_fps_val)

        row_ctrl.addSpacing(16)
        self.btn_morph = QPushButton("🌀 Morph")
        self.btn_morph.setToolTip("Conformational Morphing Wizard (Konformasyonel Geçiş Sihirbazı)")
        self.btn_morph.setStyleSheet("background-color: #0284c7; color: #ffffff; font-weight: bold; padding: 4px 10px;")
        self.btn_morph.clicked.connect(self.viewer.open_morph_dialog)
        row_ctrl.addWidget(self.btn_morph)

        row_ctrl.addStretch()

        self.setStyleSheet("""
            QWidget#TrajectoryPlayerBar {
                background: #0d1117;
                border-top: 1px solid #1f2937;
                border-bottom: 1px solid #1f2937;
            }
            QPushButton {
                background-color: #1e293b;
                color: #f8fafc;
                border: 1px solid #334155;
                border-radius: 5px;
                padding: 4px 6px;
                font-size: 12px;
                font-weight: bold;
            }
            QPushButton:hover {
                background-color: #334155;
                border-color: #38bdf8;
            }
            QPushButton:checked {
                background-color: #0284c7;
                border-color: #38bdf8;
                color: #ffffff;
            }
            QPushButton:disabled {
                background-color: #111827;
                border-color: #1f2937;
                color: #4b5563;
            }
            QSlider::groove:horizontal {
                height: 5px;
                background: #1e293b;
                border-radius: 2px;
                border: 1px solid #334155;
            }
            QSlider::sub-page:horizontal {
                background: #38bdf8;
                border-radius: 2px;
            }
            QSlider::handle:horizontal {
                background: #f8fafc;
                border: 2px solid #0284c7;
                width: 12px;
                margin-top: -4px;
                margin-bottom: -4px;
                border-radius: 6px;
            }
            QSlider::handle:horizontal:hover {
                background: #38bdf8;
            }
            QSlider:disabled {
                opacity: 0.5;
            }
        """)
        main_layout.addLayout(row_ctrl)

    def update_language(self, lang: str):
        tr = (lang == 'tr')
        self.btn_rewind.setToolTip("Başa Sar" if tr else "Rewind")
        self.btn_step_back.setToolTip("Önceki Kare" if tr else "Previous Frame")
        if hasattr(self.viewer, 'traj_timer') and self.viewer.traj_timer.isActive():
            self.btn_play.setText("⏸")
            self.btn_play.setToolTip("Duraklat" if tr else "Pause")
        else:
            self.btn_play.setText("▶")
            self.btn_play.setToolTip("Oynat" if tr else "Play")
        self.btn_step_fwd.setToolTip("Sonraki Kare" if tr else "Next Frame")
        self.btn_end.setToolTip("Son Kare" if tr else "End")
        self.btn_loop.setToolTip("Döngü Açık/Kapalı" if tr else "Loop On/Off")
        self.lbl_fps_title.setText("FPS:")
        if hasattr(self.viewer, 'trajectory') and self.viewer.trajectory and self.viewer.trajectory.n_frames > 1:
            k = self.viewer.current_frame + 1
            total = self.viewer.trajectory.n_frames
            rmsd = self.viewer.trajectory.get_rmsd(self.viewer.current_frame)
            self.lbl_info.setText(f"Kare: {k}/{total} | RMSD: {rmsd:.2f} Å" if tr else f"Frame: {k}/{total} | RMSD: {rmsd:.2f} Å")
        else:
            self.lbl_info.setText("Tek Model" if tr else "Single Model")


# =====================================================================
# Modül: 3B Molekül Görüntüleyici
# =====================================================================
class ViewerWindow(BaseAppWindow):
    SUPPORTED_DROP_EXTS = ('.pdb', '.cif', '.mmcif', '.ent', '.pdbqt')

    def setup_menus(self):
        super().setup_menus()
        self.act_open = QAction(self)
        self.act_open.setShortcut(QKeySequence.Open)
        self.act_open.triggered.connect(self.open_file_dialog)
        self.menu_file.insertAction(self.act_home, self.act_open)
        self.act_smiles = QAction(self)
        self.act_smiles.triggered.connect(self.open_smiles_dialog)
        self.menu_file.insertAction(self.act_exit, self.act_smiles)
        self.act_morph = QAction(self)
        self.act_morph.triggered.connect(self.open_morph_dialog)
        self.menu_file.insertAction(self.act_exit, self.act_morph)

    def __init__(self, home_window=None, lang='tr'):
        super().__init__(home_window, lang)
        self.setAcceptDrops(True)
        self.atoms, self.bonds = [], []
        self.current_mesh_result, self.current_mesh, self.last_load_info = None, None, None
        self.is_dark_bg = True
        self.export_scale = 2
        self.raw_structure_text = ""
        self.n_models = 1
        self.main_mesh_actor = None
        self.silhouette_actor = None
        self.highlight_actor = None
        self.fetch_worker = None
        self._in_preset = False

        # State Management (Seçim Motoru Entegrasyonu)
        self.selected_indices = set()
        self.selection_actor = None
        self.current_selection_string = ""
        self.current_centroid = np.array([0.0, 0.0, 0.0])

        # Phase 4: Non-covalent interactions & Ruler state
        self.last_parse_report = None
        self.interactions_actor = None
        self.interactions_actors = []
        self.ruler_actors = []
        self.ruler_selected_atoms = []

        # Phase 5: Molecular Docking Pose Viewer state
        self.docking_poses: list[DockingPose] = []
        self.docking_pose_colors: list[tuple[int, int, int]] = []
        self.docking_filename = ""
        self.docking_source_label = ""
        self.docking_pose_actors = []
        self.docking_hbond_actors = []
        self.docking_last_contacts = {'pocket_atom_indices': set(), 'pocket_residues': [], 'hbonds': []}
        self._updating_docking_table = False

        self.rot_timer = QTimer(self)
        self.rot_timer.timeout.connect(self.do_autorotate)

        # Trajectory & NMR Ensemble Player state
        self.trajectory: Trajectory | None = None
        self.current_frame = 0
        self._trajectory_vtk_cache = TrajectoryVTKCache()
        self.traj_timer = QTimer(self)
        self.traj_timer.timeout.connect(self._on_traj_timer_tick)

        # Async compute infrastructure (QThreadPool + generation counters + structure caches)
        self.thread_pool = QThreadPool(self)
        self._scene_gen = 0
        self._load_gen = 0
        self._report_gen = 0
        self._interactions_gen = 0
        self._docking_gen = 0
        self._active_tokens: dict[str, CancelToken] = {}
        self._inflight_signals: set[QObject] = set()
        self._highlight_atom_idx: int | None = None
        self._interactions_cache: OrderedDict[str, dict] = OrderedDict()
        self._sasa_cache: OrderedDict[str, dict] = OrderedDict()
        self._cache_max_entries = 8

        self.rebuild_timer = QTimer(self)
        self.rebuild_timer.setSingleShot(True)
        self.rebuild_timer.setInterval(120)
        self.rebuild_timer.timeout.connect(self._on_debounced_rebuild)

        self.setup_ui()
        self.update_language()

    def _next_generation(self, kind: str) -> tuple[int, CancelToken]:
        prev = self._active_tokens.pop(kind, None)
        if prev is not None:
            prev.cancel()
        attr = f'_{kind}_gen'
        new_gen = getattr(self, attr, 0) + 1
        setattr(self, attr, new_gen)
        token = CancelToken(new_gen)
        self._active_tokens[kind] = token
        return new_gen, token

    def _finish_task_token(self, kind: str, generation: int) -> None:
        tok = self._active_tokens.get(kind)
        if tok is not None and tok.generation == generation:
            self._active_tokens.pop(kind, None)
        if not self._active_tokens:
            self._set_busy_ui("")

    def _set_busy_ui(self, message: str = "") -> None:
        busy = bool(message)
        if hasattr(self, 'lbl_async_status'):
            self.lbl_async_status.setText(message)
        if hasattr(self, 'progress_bar'):
            self.progress_bar.setVisible(busy)
        if hasattr(self, 'btn_cancel_task'):
            self.btn_cancel_task.setVisible(busy)

    def cancel_active_tasks(self) -> None:
        for kind, tok in list(self._active_tokens.items()):
            tok.cancel()
            attr = f'_{kind}_gen'
            setattr(self, attr, getattr(self, attr, 0) + 1)
        self._active_tokens.clear()
        self._set_busy_ui("")

    def _on_debounced_rebuild(self):
        self.rebuild_scene(async_build=True)

    def get_cached_interactions(self, atoms=None) -> dict:
        target = self.atoms if atoms is None else atoms
        key = _structure_cache_key(target)
        if key in self._interactions_cache:
            self._interactions_cache.move_to_end(key)
            return self._interactions_cache[key]
        res = detect_non_covalent_interactions(target)
        self._interactions_cache[key] = res
        while len(self._interactions_cache) > self._cache_max_entries:
            self._interactions_cache.popitem(last=False)
        return res

    def get_cached_sasa(self, atoms=None) -> dict:
        target = self.atoms if atoms is None else atoms
        key = _structure_cache_key(target)
        if key in self._sasa_cache:
            self._sasa_cache.move_to_end(key)
            return self._sasa_cache[key]
        res = compute_sasa(target)
        self._sasa_cache[key] = res
        while len(self._sasa_cache) > self._cache_max_entries:
            self._sasa_cache.popitem(last=False)
        return res

    def closeEvent(self, event):
        self.cancel_active_tasks()
        if hasattr(self, 'traj_timer') and self.traj_timer.isActive():
            self.traj_timer.stop()
        if hasattr(self, 'rot_timer'):
            self.rot_timer.stop()
        if hasattr(self, 'rebuild_timer'):
            self.rebuild_timer.stop()
        if self.fetch_worker is not None and self.fetch_worker.isRunning():
            self.fetch_worker.cancel()
            self.fetch_worker.wait(1000)
        if hasattr(self, 'thread_pool') and self.thread_pool is not None:
            self.thread_pool.clear()
            self.thread_pool.waitForDone(5000)
        if hasattr(self, '_trajectory_vtk_cache'):
            self._trajectory_vtk_cache.clear()
        if hasattr(self, '_interactions_cache'):
            self._interactions_cache.clear()
        if hasattr(self, '_sasa_cache'):
            self._sasa_cache.clear()
        if hasattr(self, 'plotter'):
            try:
                self.plotter.close()
            except Exception:
                pass
        super().closeEvent(event)

    def setup_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        main_layout = QHBoxLayout(central)
        main_layout.setContentsMargins(0, 0, 0, 0)

        splitter = QSplitter(Qt.Horizontal)
        main_layout.addWidget(splitter)

        scroll = QScrollArea()
        scroll.setMinimumWidth(390)
        scroll.setWidgetResizable(True)

        panel = QWidget()
        panel_layout = QVBoxLayout(panel)
        panel_layout.setSpacing(12)

        self.grp_overview = QGroupBox()
        lay_ov = QVBoxLayout(self.grp_overview)
        self.lbl_overview_title = QLabel()
        self.lbl_overview_title.setObjectName('overviewTitle')
        lay_ov.addWidget(self.lbl_overview_title)
        self.lbl_overview_subtitle = QLabel()
        self.lbl_overview_subtitle.setObjectName('overviewSubtitle')
        self.lbl_overview_subtitle.setWordWrap(True)
        lay_ov.addWidget(self.lbl_overview_subtitle)
        self.lbl_overview_source = QLabel()
        lay_ov.addWidget(self.lbl_overview_source)
        self.lbl_overview_structure = QLabel()
        lay_ov.addWidget(self.lbl_overview_structure)
        self.lbl_overview_meta = QLabel()
        self.lbl_overview_meta.setWordWrap(True)
        self.lbl_overview_meta.setStyleSheet("color: #a7b5c9; font-size: 11px;")
        lay_ov.addWidget(self.lbl_overview_meta)
        self.lbl_overview_render = QLabel()
        self.lbl_overview_render.setWordWrap(True)
        lay_ov.addWidget(self.lbl_overview_render)
        self.lbl_overview_mesh = QLabel()
        lay_ov.addWidget(self.lbl_overview_mesh)
        self.btn_struct_report = QPushButton()
        self.btn_struct_report.clicked.connect(lambda: self.show_structure_report(async_report=True))
        lay_ov.addWidget(self.btn_struct_report)
        self.btn_interaction_2d = QPushButton()
        self.btn_interaction_2d.clicked.connect(self.show_interaction_diagram)
        lay_ov.addWidget(self.btn_interaction_2d)
        panel_layout.addWidget(self.grp_overview)

        self.grp_presets = QGroupBox()
        lay_pre = QVBoxLayout(self.grp_presets)
        row_p1, row_p2 = QHBoxLayout(), QHBoxLayout()
        self.btn_pre_pub = QPushButton()
        self.btn_pre_print = QPushButton()
        self.btn_pre_stick = QPushButton()
        self.btn_pre_vdw = QPushButton()
        self.btn_pre_pub.clicked.connect(lambda: self.apply_preset_publication(async_build=True))
        self.btn_pre_print.clicked.connect(lambda: self.apply_preset_print(async_build=True))
        self.btn_pre_stick.clicked.connect(lambda: self.apply_preset_stick(async_build=True))
        self.btn_pre_vdw.clicked.connect(lambda: self.apply_preset_vdw(async_build=True))
        row_p1.addWidget(self.btn_pre_pub)
        row_p1.addWidget(self.btn_pre_print)
        row_p2.addWidget(self.btn_pre_stick)
        row_p2.addWidget(self.btn_pre_vdw)
        lay_pre.addLayout(row_p1)
        lay_pre.addLayout(row_p2)
        panel_layout.addWidget(self.grp_presets)

        self.grp_load = QGroupBox()
        lay_load = QVBoxLayout(self.grp_load)
        row_pdb = QHBoxLayout()
        self.txt_pdb = QLineEdit()
        self.btn_fetch = QPushButton()
        self.txt_pdb.returnPressed.connect(self.fetch_pdb)
        self.btn_fetch.clicked.connect(self.fetch_pdb)
        row_pdb.addWidget(self.txt_pdb)
        row_pdb.addWidget(self.btn_fetch)
        lay_load.addLayout(row_pdb)
        self.btn_file = QPushButton()
        self.btn_file.clicked.connect(self.open_file_dialog)
        lay_load.addWidget(self.btn_file)

        row_model = QHBoxLayout()
        self.lbl_model = QLabel()
        self.spin_model = QSpinBox()
        self.spin_model.setRange(1, 1)
        self.spin_model.setEnabled(False)
        self.spin_model.valueChanged.connect(self.on_model_changed)
        row_model.addWidget(self.lbl_model)
        row_model.addWidget(self.spin_model)
        row_model.addStretch()
        lay_load.addLayout(row_model)

        self.lbl_status = QLabel()
        self.lbl_status.setStyleSheet("color: #8992a0; font-size: 11px;")
        self.lbl_status.setWordWrap(True)
        lay_load.addWidget(self.lbl_status)
        panel_layout.addWidget(self.grp_load)

        self.grp_rep = QGroupBox()
        lay_rep = QVBoxLayout(self.grp_rep)
        self.lbl_rep_title = QLabel()
        self.combo_rep = QComboBox()
        self.combo_rep.currentIndexChanged.connect(self._on_control_rebuild)
        lay_rep.addWidget(self.lbl_rep_title)
        lay_rep.addWidget(self.combo_rep)
        self.lbl_color_title = QLabel()
        self.combo_color = QComboBox()
        self.combo_color.currentIndexChanged.connect(self._on_control_rebuild)
        lay_rep.addWidget(self.lbl_color_title)
        lay_rep.addWidget(self.combo_color)
        self.lbl_shader_title = QLabel()
        self.combo_shader = QComboBox()
        self.combo_shader.currentIndexChanged.connect(self._on_control_rebuild)
        lay_rep.addWidget(self.lbl_shader_title)
        lay_rep.addWidget(self.combo_shader)
        panel_layout.addWidget(self.grp_rep)

        self.grp_comp = QGroupBox()
        lay_comp = QVBoxLayout(self.grp_comp)
        self.chk_polymer = QCheckBox()
        self.chk_organic = QCheckBox()
        self.chk_inorganic = QCheckBox()
        self.chk_solvent = QCheckBox()
        for chk, state in zip(
            [self.chk_polymer, self.chk_organic, self.chk_inorganic, self.chk_solvent],
            [True, True, True, False]
        ):
            chk.setChecked(state)
            chk.stateChanged.connect(self._on_control_rebuild)
            lay_comp.addWidget(chk)
        self.chk_interactions = QCheckBox()
        self.chk_interactions.setChecked(False)
        self.chk_interactions.stateChanged.connect(self.toggle_interactions)
        lay_comp.addWidget(self.chk_interactions)
        panel_layout.addWidget(self.grp_comp)

        self.grp_settings = QGroupBox()
        lay_settings = QVBoxLayout(self.grp_settings)

        def add_slider(lbl_widget, spin_w, sld_w, min_v, max_v, val, is_float=False):
            r = QHBoxLayout()
            spin_w.setRange(min_v if not is_float else min_v / 100.0, max_v if not is_float else max_v / 100.0)
            if is_float:
                spin_w.setSingleStep(0.05)
                spin_w.setDecimals(2)
            spin_w.setKeyboardTracking(False)
            r.addWidget(lbl_widget)
            r.addWidget(spin_w)
            r.addStretch()
            lay_settings.addLayout(r)
            sld_w.setRange(min_v, max_v)
            sld_w.setValue(val)
            spin_w.setValue(val if not is_float else val / 100.0)

            def on_sld(v):
                spin_w.blockSignals(True)
                spin_w.setValue(v / 100.0 if is_float else v)
                spin_w.blockSignals(False)
                self.on_param_change()

            def on_spin(v):
                sld_w.blockSignals(True)
                sld_w.setValue(int(round(v * 100.0)) if is_float else int(v))
                sld_w.blockSignals(False)
                self.on_param_change()

            sld_w.valueChanged.connect(on_sld)
            spin_w.valueChanged.connect(on_spin)
            lay_settings.addWidget(sld_w)

        self.lbl_thick = QLabel()
        self.spin_thick, self.slider_thick = QDoubleSpinBox(), QSlider(Qt.Horizontal)
        self.spin_thick.setSuffix("x")
        add_slider(self.lbl_thick, self.spin_thick, self.slider_thick, 30, 220, 100, True)

        self.lbl_sat = QLabel()
        self.spin_sat, self.slider_sat = QSpinBox(), QSlider(Qt.Horizontal)
        self.spin_sat.setSuffix("%")
        add_slider(self.lbl_sat, self.spin_sat, self.slider_sat, 0, 200, 100)

        self.lbl_smooth = QLabel()
        self.spin_smooth, self.slider_smooth = QSpinBox(), QSlider(Qt.Horizontal)
        add_slider(self.lbl_smooth, self.spin_smooth, self.slider_smooth, 0, 40, 6)

        self.chk_autorotate = QCheckBox()
        self.chk_autorotate.stateChanged.connect(self.toggle_autorotate)
        lay_settings.addWidget(self.chk_autorotate)
        self.btn_bg_toggle = QPushButton()
        self.btn_bg_toggle.clicked.connect(self.toggle_background)
        lay_settings.addWidget(self.btn_bg_toggle)
        panel_layout.addWidget(self.grp_settings)

        # ==============================================
        # Modül: Seçim Oluşturucu (Selection Builder)
        # ==============================================
        self.grp_cmd = QGroupBox()
        lay_cmd = QVBoxLayout(self.grp_cmd)

        row_sel1 = QHBoxLayout()
        self.combo_sel_type = QComboBox()
        self.combo_sel_type.currentIndexChanged.connect(self.update_sel_values)
        self.combo_sel_val = QComboBox()
        self.combo_sel_val.setEditable(True)
        row_sel1.addWidget(self.combo_sel_type, 1)
        row_sel1.addWidget(self.combo_sel_val, 2)
        lay_cmd.addLayout(row_sel1)

        row_sel2 = QHBoxLayout()
        self.btn_sel_new = QPushButton()
        self.btn_sel_and = QPushButton()
        self.btn_sel_or = QPushButton()
        self.btn_sel_new.clicked.connect(lambda: self.build_and_execute_cmd("NEW"))
        self.btn_sel_and.clicked.connect(lambda: self.build_and_execute_cmd("AND"))
        self.btn_sel_or.clicked.connect(lambda: self.build_and_execute_cmd("OR"))
        row_sel2.addWidget(self.btn_sel_new)
        row_sel2.addWidget(self.btn_sel_and)
        row_sel2.addWidget(self.btn_sel_or)
        lay_cmd.addLayout(row_sel2)

        row_sel3 = QHBoxLayout()
        self.btn_sel_pocket = QPushButton()
        self.btn_sel_pocket.clicked.connect(self.select_binding_pocket)
        self.btn_sel_zoom = QPushButton()
        self.btn_sel_zoom.clicked.connect(self.zoom_to_selection)
        self.btn_sel_clear = QPushButton()
        self.btn_sel_clear.clicked.connect(self.clear_selection)
        row_sel3.addWidget(self.btn_sel_pocket)
        row_sel3.addWidget(self.btn_sel_zoom)
        row_sel3.addWidget(self.btn_sel_clear)
        lay_cmd.addLayout(row_sel3)

        self.lbl_cmd_log = QLabel()
        self.lbl_cmd_log.setStyleSheet("color: #f5a623; font-weight: bold;")
        self.lbl_cmd_log.setWordWrap(True)
        lay_cmd.addWidget(self.lbl_cmd_log)
        panel_layout.addWidget(self.grp_cmd)

        # ==============================================
        # Modül: Mesafe & Açı Cetveli (Ruler)
        # ==============================================
        self.grp_ruler = QGroupBox()
        lay_ruler = QVBoxLayout(self.grp_ruler)

        row_rmode = QHBoxLayout()
        self.lbl_ruler_mode = QLabel()
        self.combo_ruler_mode = QComboBox()
        self.combo_ruler_mode.currentIndexChanged.connect(self.on_ruler_mode_changed)
        row_rmode.addWidget(self.lbl_ruler_mode)
        row_rmode.addWidget(self.combo_ruler_mode, 1)
        lay_ruler.addLayout(row_rmode)

        self.lbl_ruler_atom1 = QLabel()
        self.lbl_ruler_atom2 = QLabel()
        self.lbl_ruler_atom3 = QLabel()
        self.lbl_ruler_atom4 = QLabel()
        for albl in (self.lbl_ruler_atom1, self.lbl_ruler_atom2, self.lbl_ruler_atom3, self.lbl_ruler_atom4):
            albl.setStyleSheet("color: #cbd5e1; font-size: 11px;")
            lay_ruler.addWidget(albl)

        self.lbl_ruler_result = QLabel()
        self.lbl_ruler_result.setStyleSheet("color: #7ee787; font-weight: bold; font-size: 12px;")
        self.lbl_ruler_result.setWordWrap(True)
        lay_ruler.addWidget(self.lbl_ruler_result)

        row_rspins = QHBoxLayout()
        self.spin_ruler_a1 = QSpinBox()
        self.spin_ruler_a2 = QSpinBox()
        self.spin_ruler_a3 = QSpinBox()
        self.spin_ruler_a4 = QSpinBox()
        for sp in (self.spin_ruler_a1, self.spin_ruler_a2, self.spin_ruler_a3, self.spin_ruler_a4):
            sp.setRange(0, 999999)
            row_rspins.addWidget(sp)
        lay_ruler.addLayout(row_rspins)

        row_rbtns = QHBoxLayout()
        self.btn_ruler_apply = QPushButton()
        self.btn_ruler_apply.clicked.connect(self.apply_ruler_spins)
        self.btn_ruler_clear = QPushButton()
        self.btn_ruler_clear.clicked.connect(self.clear_ruler)
        row_rbtns.addWidget(self.btn_ruler_apply)
        row_rbtns.addWidget(self.btn_ruler_clear)
        lay_ruler.addLayout(row_rbtns)

        panel_layout.addWidget(self.grp_ruler)

        # ==============================================
        # Modül: Moleküler Yerleştirme (Docking Pose Viewer)
        # ==============================================
        self.grp_docking = QGroupBox()
        lay_dock = QVBoxLayout(self.grp_docking)

        row_dock_btns = QHBoxLayout()
        self.btn_load_pdbqt = QPushButton()
        self.btn_load_pdbqt.clicked.connect(self.open_pdbqt_dialog)
        self.btn_docking_show_all = QPushButton()
        self.btn_docking_show_all.clicked.connect(self.check_all_docking_poses)
        self.btn_docking_clear = QPushButton()
        self.btn_docking_clear.clicked.connect(self.clear_docking_poses)
        row_dock_btns.addWidget(self.btn_load_pdbqt, 2)
        row_dock_btns.addWidget(self.btn_docking_show_all, 1)
        row_dock_btns.addWidget(self.btn_docking_clear, 1)
        lay_dock.addLayout(row_dock_btns)

        self.lbl_docking_status = QLabel()
        self.lbl_docking_status.setStyleSheet("color: #94a3b8; font-size: 11px;")
        self.lbl_docking_status.setWordWrap(True)
        lay_dock.addWidget(self.lbl_docking_status)

        self.tbl_docking = QTableWidget(0, 4)
        self.docking_table = self.tbl_docking
        self.table_docking = self.tbl_docking
        self.tbl_docking.setMinimumHeight(175)
        self.tbl_docking.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.tbl_docking.setSelectionMode(QAbstractItemView.SingleSelection)
        self.tbl_docking.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.tbl_docking.verticalHeader().setVisible(False)
        self.tbl_docking.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.tbl_docking.itemChanged.connect(self.on_docking_item_changed)
        self.tbl_docking.itemSelectionChanged.connect(self.on_docking_selection_changed)
        self.tbl_docking.cellClicked.connect(self.on_docking_cell_clicked)
        lay_dock.addWidget(self.tbl_docking)

        self.lbl_docking_contacts = QLabel()
        self.lbl_docking_contacts.setStyleSheet("color: #4ade80; font-weight: bold; font-size: 11px;")
        self.lbl_docking_contacts.setWordWrap(True)
        lay_dock.addWidget(self.lbl_docking_contacts)

        panel_layout.addWidget(self.grp_docking)

        self.grp_exp = QGroupBox()
        lay_exp = QVBoxLayout(self.grp_exp)
        row_exp = QHBoxLayout()
        self.btn_stl = QPushButton()
        self.btn_obj = QPushButton()
        self.btn_ply = QPushButton()
        self.btn_stl.clicked.connect(lambda: self.export_mesh('stl'))
        self.btn_obj.clicked.connect(lambda: self.export_mesh('obj'))
        self.btn_ply.clicked.connect(lambda: self.export_mesh('ply'))
        row_exp.addWidget(self.btn_stl)
        row_exp.addWidget(self.btn_obj)
        row_exp.addWidget(self.btn_ply)
        lay_exp.addLayout(row_exp)
        self.btn_ray_png = QPushButton()
        self.btn_ray_png.clicked.connect(self.export_image)
        lay_exp.addWidget(self.btn_ray_png)
        panel_layout.addWidget(self.grp_exp)

        panel_layout.addStretch()
        scroll.setWidget(panel)
        splitter.addWidget(scroll)

        right_panel = QWidget(central)
        right_layout = QVBoxLayout(right_panel)
        right_layout.setContentsMargins(0, 0, 0, 0)
        right_layout.setSpacing(0)

        self.plotter = QtInteractor(right_panel)
        self.plotter.set_background("#0a0c10")
        self.configure_3d_shading()
        try:
            self.plotter.enable_point_picking(
                callback=self.on_scene_point_picked,
                show_message=False,
                show_point=False
            )
        except Exception:
            pass
        right_layout.addWidget(self.plotter.interactor, 1)
        self.plotter.interactor.installEventFilter(self)

        self.player_bar = TrajectoryPlayerBar(self, right_panel)
        self.slider_scrubber = self.player_bar.slider_scrubber
        self.btn_rewind = self.player_bar.btn_rewind
        self.btn_step_back = self.player_bar.btn_step_back
        self.btn_play = self.player_bar.btn_play
        self.btn_step_fwd = self.player_bar.btn_step_fwd
        self.btn_end = self.player_bar.btn_end
        self.btn_loop = self.player_bar.btn_loop
        self.slider_fps = self.player_bar.slider_fps
        self.lbl_traj_info = self.player_bar.lbl_info
        right_layout.addWidget(self.player_bar, 0)

        self.seq_inspector = SequenceInspectorWidget(self, right_panel)
        self.sequence_inspector = self.seq_inspector
        right_layout.addWidget(self.seq_inspector, 0)

        splitter.addWidget(right_panel)
        splitter.setSizes([450, 930])

        # Status bar progress bar & cancel button for async background jobs
        sb = self.statusBar()
        self.lbl_async_status = QLabel("")
        self.lbl_async_status.setStyleSheet("color: #94a3b8; font-size: 11px; padding-right: 6px;")
        self.progress_bar = QProgressBar()
        self.progress_bar.setRange(0, 0)
        self.progress_bar.setFixedWidth(160)
        self.progress_bar.setFixedHeight(14)
        self.progress_bar.setVisible(False)
        self.btn_cancel_task = QPushButton()
        self.btn_cancel_task.setFixedHeight(22)
        self.btn_cancel_task.setStyleSheet("padding: 2px 10px; font-size: 11px;")
        self.btn_cancel_task.clicked.connect(self.cancel_active_tasks)
        self.btn_cancel_task.setVisible(False)
        sb.addPermanentWidget(self.lbl_async_status)
        sb.addPermanentWidget(self.progress_bar)
        sb.addPermanentWidget(self.btn_cancel_task)

    def _is_text_input_focused(self) -> bool:
        fw = QApplication.focusWidget() or self.focusWidget()
        if fw is None:
            return False
        if isinstance(fw, (QLineEdit, QTextEdit, QSpinBox, QDoubleSpinBox)):
            return True
        if isinstance(fw, QComboBox) and fw.isEditable():
            return True
        return False

    def _handle_shortcut_key(self, event) -> bool:
        if self._is_text_input_focused():
            return False
        if event.modifiers() != Qt.NoModifier:
            return False
        key = event.key()
        if key == Qt.Key_Space:
            if self.trajectory is not None and self.trajectory.n_frames > 1:
                self.toggle_traj_play()
            return True
        if key == Qt.Key_Left:
            if self.trajectory is not None and self.trajectory.n_frames > 1:
                self.on_traj_prev_frame()
            return True
        if key == Qt.Key_Right:
            if self.trajectory is not None and self.trajectory.n_frames > 1:
                self.on_traj_next_frame()
            return True
        if key == Qt.Key_R:
            self.plotter.reset_camera()
            self.plotter.render()
            return True
        if key == Qt.Key_Escape:
            self.clear_selection()
            self.clear_ruler()
            return True
        return False

    def keyPressEvent(self, event):
        if self._handle_shortcut_key(event):
            event.accept()
            return
        super().keyPressEvent(event)

    def eventFilter(self, watched, event):
        if (
            hasattr(self, 'plotter')
            and watched is self.plotter.interactor
            and event.type() == QEvent.KeyPress
        ):
            if self._handle_shortcut_key(event):
                event.accept()
                return True
        return super().eventFilter(watched, event)

    def dragEnterEvent(self, event):
        if event.mimeData().hasUrls():
            for url in event.mimeData().urls():
                if url.isLocalFile() and url.toLocalFile().lower().endswith(self.SUPPORTED_DROP_EXTS):
                    event.acceptProposedAction()
                    return
        event.ignore()

    def dropEvent(self, event):
        if not event.mimeData().hasUrls():
            event.ignore()
            return
        for url in event.mimeData().urls():
            if not url.isLocalFile():
                continue
            path = url.toLocalFile()
            if not path.lower().endswith(self.SUPPORTED_DROP_EXTS):
                continue
            event.acceptProposedAction()
            if path.lower().endswith('.pdbqt'):
                self.load_pdbqt_file(path)
            else:
                try:
                    with open(path, 'r', encoding='utf-8', errors='ignore') as f:
                        text = f.read()
                except OSError as e:
                    QMessageBox.critical(self, self.t('dlg_error'), str(e))
                    return
                self.load_pdb_text(text, os.path.basename(path), filename_hint=os.path.basename(path))
            return
        event.ignore()

    def _on_control_rebuild(self, *_):
        if not self._in_preset:
            self.rebuild_timer.start()

    def refresh_overview(self):
        self.grp_overview.setTitle(self.t('grp_overview'))
        self.lbl_overview_title.setText(self.t('ov_title'))
        self.lbl_overview_subtitle.setText(self.t('ov_subtitle'))
        if self.last_load_info:
            self.lbl_overview_source.setText(self.t('ov_source_loaded', source=self.last_load_info['label']))
            self.lbl_overview_structure.setText(
                self.t(
                    'ov_structure_loaded',
                    atoms=self.last_load_info['total'],
                    poly=self.last_load_info['poly'],
                    lig=self.last_load_info['lig']
                )
            )
        else:
            self.lbl_overview_source.setText(self.t('ov_source_empty'))
            self.lbl_overview_structure.setText(self.t('ov_structure_empty'))

        if self.last_parse_report is not None and (self.last_parse_report.exp_method != 'Unknown' or self.last_parse_report.title or self.last_parse_report.classification):
            res_str = f"{self.last_parse_report.resolution:.2f} Å" if self.last_parse_report.resolution is not None else "N/A"
            self.lbl_overview_meta.setText(
                self.t(
                    'ov_meta_loaded',
                    method=self.last_parse_report.exp_method or "N/A",
                    res=res_str,
                    classification=self.last_parse_report.classification or "N/A"
                )
            )
        else:
            self.lbl_overview_meta.setText(self.t('ov_meta_empty'))

        r_mod = TRANSLATIONS[self.lang]['rep_modes']
        c_mod = TRANSLATIONS[self.lang]['color_modes']
        r_idx = min(max(0, self.combo_rep.currentIndex()), len(r_mod) - 1)
        c_idx = min(max(0, self.combo_color.currentIndex()), len(c_mod) - 1)
        self.lbl_overview_render.setText(
            self.t(
                'ov_render_summary',
                rep=r_mod[r_idx],
                color=c_mod[c_idx],
                theme=self.t('ov_theme_dark' if self.is_dark_bg else 'ov_theme_light')
            )
        )

        if self.current_mesh_result is not None and self.current_mesh_result.n_faces > 0:
            cached_tmesh = self.current_mesh_result._tmesh
            if cached_tmesh is not None and len(cached_tmesh.vertices) > 0:
                faces = len(cached_tmesh.faces)
                watertight_txt = self.t('ov_mesh_watertight' if cached_tmesh.is_watertight else 'ov_mesh_not_watertight')
            else:
                faces = self.current_mesh_result.n_faces
                watertight_txt = self.t('ov_mesh_not_watertight')
            self.lbl_overview_mesh.setText(
                self.t('ov_mesh_summary', faces=faces, watertight=watertight_txt)
            )
        elif self.current_mesh is not None and len(self.current_mesh.vertices) > 0:
            self.lbl_overview_mesh.setText(
                self.t(
                    'ov_mesh_summary',
                    faces=len(self.current_mesh.faces),
                    watertight=self.t('ov_mesh_watertight' if self.current_mesh.is_watertight else 'ov_mesh_not_watertight')
                )
            )
        else:
            self.lbl_overview_mesh.setText(self.t('ov_mesh_empty'))

    def update_language(self):
        self.update_base_language()
        if hasattr(self, 'act_open'):
            self.act_open.setText(self.t('btn_file'))
        if hasattr(self, 'act_smiles'):
            self.act_smiles.setText(self.t('menu_add_smiles'))
        if hasattr(self, 'act_morph'):
            self.act_morph.setText(self.t('btn_tool_morph'))
        self.setWindowTitle(self.t('ov_title'))
        if hasattr(self, 'btn_cancel_task'):
            self.btn_cancel_task.setText(self.t('btn_cancel_task'))
        self.refresh_overview()
        self.btn_struct_report.setText(self.t('btn_struct_report'))
        self.btn_interaction_2d.setText(self.t('btn_interaction_2d'))

        self.grp_presets.setTitle(self.t('grp_presets'))
        self.btn_pre_pub.setText(self.t('pre_pub'))
        self.btn_pre_print.setText(self.t('pre_print'))
        self.btn_pre_stick.setText(self.t('pre_stick'))
        self.btn_pre_vdw.setText(self.t('pre_vdw'))

        self.grp_load.setTitle(self.t('grp_load'))
        self.txt_pdb.setPlaceholderText(self.t('pdb_placeholder'))
        self.btn_fetch.setText(self.t('btn_fetch'))
        self.btn_file.setText(self.t('btn_file'))
        self.lbl_model.setText(self.t('lbl_model'))
        if self.last_load_info:
            self.lbl_status.setText(self.t('status_loaded', **self.last_load_info))
        else:
            self.lbl_status.setText(self.t('status_empty'))

        self.grp_rep.setTitle(self.t('grp_rep'))
        self.lbl_rep_title.setText(self.t('lbl_rep'))
        self.lbl_color_title.setText(self.t('lbl_color'))

        c1, c2 = self.combo_rep.currentIndex(), self.combo_color.currentIndex()
        self.combo_rep.blockSignals(True)
        self.combo_rep.clear()
        self.combo_rep.addItems(TRANSLATIONS[self.lang]['rep_modes'])
        self.combo_rep.setCurrentIndex(max(0, c1))
        self.combo_rep.blockSignals(False)

        self.combo_color.blockSignals(True)
        self.combo_color.clear()
        self.combo_color.addItems(TRANSLATIONS[self.lang]['color_modes'])
        self.combo_color.setCurrentIndex(max(0, c2))
        self.combo_color.blockSignals(False)

        self.lbl_shader_title.setText(self.t('lbl_shader'))
        c_sh = self.combo_shader.currentIndex()
        self.combo_shader.blockSignals(True)
        self.combo_shader.clear()
        self.combo_shader.addItems(TRANSLATIONS[self.lang]['shader_modes'])
        self.combo_shader.setCurrentIndex(max(0, c_sh))
        self.combo_shader.blockSignals(False)

        self.grp_comp.setTitle(self.t('grp_comp'))
        self.chk_polymer.setText(self.t('chk_polymer'))
        self.chk_organic.setText(self.t('chk_organic'))
        self.chk_inorganic.setText(self.t('chk_inorganic'))
        self.chk_solvent.setText(self.t('chk_solvent'))
        self.chk_interactions.setText(self.t('chk_interactions'))

        self.grp_settings.setTitle(self.t('grp_settings'))
        self.lbl_thick.setText(self.t('lbl_thick'))
        self.lbl_sat.setText(self.t('lbl_sat'))
        self.lbl_smooth.setText(self.t('lbl_smooth'))
        self.btn_bg_toggle.setText(self.t('btn_bg'))
        self.chk_autorotate.setText(self.t('chk_autorotate'))

        self.grp_cmd.setTitle(self.t('grp_cmd'))
        c3 = self.combo_sel_type.currentIndex()
        self.combo_sel_type.blockSignals(True)
        self.combo_sel_type.clear()
        self.combo_sel_type.addItems(TRANSLATIONS[self.lang]['sel_types'])
        self.combo_sel_type.setCurrentIndex(max(0, c3))
        self.combo_sel_type.blockSignals(False)
        self.update_sel_values()
        self.btn_sel_new.setText(self.t('btn_sel_new'))
        self.btn_sel_and.setText(self.t('btn_sel_and'))
        self.btn_sel_or.setText(self.t('btn_sel_or'))
        self.btn_sel_pocket.setText(self.t('btn_sel_pocket'))
        self.btn_sel_zoom.setText(self.t('btn_sel_zoom'))
        self.btn_sel_clear.setText(self.t('btn_sel_clear'))
        if not self.selected_indices:
            self.lbl_cmd_log.setText(self.t('cmd_log_empty'))
        else:
            self.lbl_cmd_log.setText(self.t('cmd_log_success', count=len(self.selected_indices)) + f"\n[{self.current_selection_string}]")

        self.grp_ruler.setTitle(self.t('grp_ruler'))
        self.lbl_ruler_mode.setText(self.t('lbl_ruler_mode'))
        rmode_idx = self.combo_ruler_mode.currentIndex()
        self.combo_ruler_mode.blockSignals(True)
        self.combo_ruler_mode.clear()
        self.combo_ruler_mode.addItems([
            self.t('ruler_mode_dist'),
            self.t('ruler_mode_angle'),
            self.t('ruler_mode_dihedral'),
        ])
        self.combo_ruler_mode.setCurrentIndex(max(0, rmode_idx))
        self.combo_ruler_mode.blockSignals(False)
        self.btn_ruler_apply.setText(self.t('btn_ruler_apply'))
        self.btn_ruler_clear.setText(self.t('btn_ruler_clear'))
        self.update_ruler_display()

        self.grp_docking.setTitle(self.t('grp_docking'))
        self.btn_load_pdbqt.setText(self.t('btn_load_pdbqt'))
        self.btn_docking_show_all.setText(self.t('btn_docking_show_all'))
        self.btn_docking_clear.setText(self.t('btn_docking_clear'))
        self.tbl_docking.setHorizontalHeaderLabels([
            self.t('docking_col_mode'),
            self.t('docking_col_affinity'),
            self.t('docking_col_rmsd'),
            self.t('docking_col_visible'),
        ])
        if not self.docking_poses:
            self.lbl_docking_status.setText(self.t('docking_status_empty'))
            self.lbl_docking_contacts.setText("")
        else:
            best_aff = min(p.affinity for p in self.docking_poses)
            self.lbl_docking_status.setText(
                self.t(
                    'docking_status_loaded',
                    count=len(self.docking_poses),
                    source=self.docking_filename or "PDBQT",
                    best=best_aff,
                )
            )

        self.grp_exp.setTitle(self.t('grp_exp'))
        self.btn_stl.setText(self.t('btn_stl'))
        self.btn_obj.setText(self.t('btn_obj'))
        self.btn_ply.setText(self.t('btn_ply'))
        self.btn_ray_png.setText(self.t('btn_png'))

        if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
            self.seq_inspector.update_language(self.lang)
        if hasattr(self, 'player_bar') and self.player_bar is not None:
            self.player_bar.update_language(self.lang)

    def update_sel_values(self):
        idx = self.combo_sel_type.currentIndex()
        self.combo_sel_val.clear()
        if self.combo_sel_val.lineEdit():
            self.combo_sel_val.lineEdit().setPlaceholderText("")

        if idx == 1:
            placeholder = "e.g. 10-50, 60" if self.lang == 'en' else "örn. 10-50, 60"
            if self.combo_sel_val.lineEdit():
                self.combo_sel_val.lineEdit().setPlaceholderText(placeholder)
            return
        if idx == 5:
            presets = [
                "within 4.5 of organic and polymer",
                "within 5.0 of organic",
                "backbone",
                "sidechain",
                "organic",
                "inorganic",
                "hetatm and not solvent",
                "protein",
                "nucleic"
            ]
            self.combo_sel_val.addItems(presets)
            return

        if not self.atoms:
            return

        if idx == 0:
            chains = sorted(list(set(a['chain'] for a in self.atoms)))
            self.combo_sel_val.addItems(chains)
        elif idx == 2:
            resns = sorted(list(set(a['res_name'] for a in self.atoms)))
            self.combo_sel_val.addItems(resns)
        elif idx == 3:
            names = sorted(list(set(a['name'] for a in self.atoms)))
            self.combo_sel_val.addItems(names)
        elif idx == 4:
            elems = sorted(list(set(a['elem'] for a in self.atoms)))
            self.combo_sel_val.addItems(elems)

    def build_and_execute_cmd(self, op):
        if not self.atoms:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('status_empty'))
            return

        idx = self.combo_sel_type.currentIndex()
        val = self.combo_sel_val.currentText().strip()
        if not val:
            return

        if idx == 5:
            new_cmd = val
        else:
            type_map = {0: "chain", 1: "resi", 2: "resn", 3: "name", 4: "elem"}
            type_str = type_map.get(idx, "chain")
            new_cmd = f"{type_str} {val}"

        if op == "NEW" or not self.current_selection_string:
            self.current_selection_string = new_cmd
        elif op == "AND":
            self.current_selection_string = f"({self.current_selection_string}) and ({new_cmd})"
        elif op == "OR":
            self.current_selection_string = f"({self.current_selection_string}) or ({new_cmd})"

        self.execute_engine_command(self.current_selection_string)

    def execute_engine_command(self, cmd):
        result = SelectionEngine.execute(cmd, self.atoms)
        if isinstance(result, str):
            self.lbl_cmd_log.setText(f"Error: {result}")
        else:
            self.selected_indices = result
            self.lbl_cmd_log.setText(self.t('cmd_log_success', count=len(self.selected_indices)) + f"\n[{cmd}]")
            self.render_selection()
            if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
                self.seq_inspector.sync_selection_from_indices(self.selected_indices)

    def select_binding_pocket(self):
        if not self.atoms:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('status_empty'))
            return
        cmd = "within 4.5 of (organic or inorganic) and polymer"
        self.current_selection_string = cmd
        self.execute_engine_command(cmd)
        if self.selected_indices:
            self.zoom_to_selection()

    @staticmethod
    def _format_structure_report_html(
        atoms: list[dict],
        bonds: list,
        parse_report=None,
        load_info: dict | None = None,
        sasa_info: dict | None = None,
        interactions: dict | None = None,
    ) -> str:
        inter_val = interactions if interactions is not None else detect_non_covalent_interactions(atoms)
        sasa_val = sasa_info if sasa_info is not None else compute_sasa(atoms)
        info = analyze_structure(atoms, bonds, interactions=inter_val, sasa=sasa_val)
        cats = info['counts_by_category']
        ss_cnt = info['ss_counts']
        ss_pct = info['ss_fractions']
        rama = info['ramachandran_summary']
        bx, by, bz = info['bbox_dims']
        label = _html.escape(load_info['label'] if load_info else "Structure")

        parts = [
            f"<h2 style='color:#8de5b8; margin-bottom:4px;'>🧬 {label}</h2>",
            f"<p style='color:#a7b5c9;'>"
            f"<b>Total Atoms:</b> {info['n_atoms']} &nbsp;|&nbsp; "
            f"<b>Covalent Bonds:</b> {info['n_bonds']} &nbsp;|&nbsp; "
            f"<b>Chains:</b> {_html.escape(', '.join(info['chains']) or '-')}</p>",
            "<hr style='border:1px solid #253246;'/>",
        ]

        if parse_report is not None:
            rep = parse_report
            res_val = f"{rep.resolution:.2f} Å" if rep.resolution is not None else "N/A"
            parts.append("<h3 style='color:#f8fafc;'>🔬 Experimental &amp; Identification Metadata</h3>")
            parts.append(
                f"<p><b>Structure ID:</b> {_html.escape(rep.structure_id or 'N/A')} &nbsp;|&nbsp; "
                f"<b>Method:</b> <span style='color:#38bdf8;'>{_html.escape(rep.exp_method or 'N/A')}</span> &nbsp;|&nbsp; "
                f"<b>Resolution:</b> <span style='color:#7ee787;'>{_html.escape(res_val)}</span><br/>"
                f"<b>Classification:</b> {_html.escape(rep.classification or 'N/A')}<br/>"
                f"<b>Deposition Date:</b> {_html.escape(rep.dep_date or 'N/A')}<br/>"
                f"<b>Title:</b> <i style='color:#cbd5e1;'>{_html.escape(rep.title or 'N/A')}</i></p>"
            )

        parts.extend([
            "<h3 style='color:#f8fafc;'>📐 Biophysical &amp; Geometric Metrics</h3>",
            f"<p><b>Radius of Gyration (R<sub>g</sub>):</b> <span style='color:#7ee787;'>{info['radius_of_gyration']:.2f} Å</span><br/>"
            f"<b>Bounding Box:</b> {bx:.1f} × {by:.1f} × {bz:.1f} Å<br/>"
            f"<b>B-Factor / pLDDT:</b> mean {info['mean_bfactor']:.1f} (min {info['min_bfactor']:.1f}, max {info['max_bfactor']:.1f})<br/>"
            f"<b>Composition:</b> Polymer={cats.get('polymer', 0)}, Organic Ligands={cats.get('organic', 0)}, "
            f"Inorganic Ions={cats.get('inorganic', 0)}, Solvent={cats.get('solvent', 0)}</p>",
            "<h3 style='color:#f8fafc;'>🎗️ Secondary Structure &amp; Ramachandran Quality</h3>",
            f"<p><b>Helix (H):</b> {ss_cnt['H']} res ({ss_pct['H']}%) &nbsp;|&nbsp; "
            f"<b>Sheet (E):</b> {ss_cnt['E']} res ({ss_pct['E']}%) &nbsp;|&nbsp; "
            f"<b>Coil (C):</b> {ss_cnt['C']} res ({ss_pct['C']}%)</p>",
        ])
        if rama['n_evaluated'] > 0:
            parts.append(
                f"<p><b>Ramachandran (φ, ψ):</b> {rama['n_evaluated']} evaluated residues — "
                f"<span style='color:#7ee787;'>Favored: {rama['n_favored']} ({rama['favored_pct']}%)</span>, "
                f"Allowed: {rama['n_allowed']}, Outliers: {rama['n_outlier']}</p>"
            )
        else:
            parts.append("<p><b>Ramachandran (φ, ψ):</b> Cα-only or non-protein model (full N-CA-C backbone required).</p>")

        sasa_res = info.get('sasa') or sasa_val
        cls_cnt = sasa_res.get('counts_by_class', {})
        parts.append("<h3 style='color:#f8fafc;'>💧 Solvent-Accessible Surface Area (SASA &amp; RSA)</h3>")
        parts.append(
            f"<p><b>Total Molecular SASA:</b> <span style='color:#38bdf8;'>{sasa_res['total_sasa']:.2f} Å²</span> &nbsp;|&nbsp; "
            f"<b>Polar SASA (N, O):</b> <span style='color:#22d3ee;'>{sasa_res['polar_sasa']:.2f} Å² ({sasa_res['polar_pct']:.1f}%)</span> &nbsp;|&nbsp; "
            f"<b>Apolar SASA (C, S):</b> <span style='color:#fb923c;'>{sasa_res['apolar_sasa']:.2f} Å² ({sasa_res['apolar_pct']:.1f}%)</span><br/>"
            f"<b>Residue Classification:</b> "
            f"<span style='color:#fb923c;'>Buried (&lt;20% RSA): {cls_cnt.get('buried', 0)}</span> &nbsp;|&nbsp; "
            f"<span style='color:#facc15;'>Partially Exposed (20–50% RSA): {cls_cnt.get('partially_exposed', 0)}</span> &nbsp;|&nbsp; "
            f"<span style='color:#22d3ee;'>Highly Exposed (≥50% RSA): {cls_cnt.get('highly_exposed', 0)}</span></p>"
        )
        most_exp = sasa_res.get('most_exposed', [])
        if most_exp:
            exp_tags = [
                _html.escape(f"{r['chain']}:{r['res_name']}{r['resi']}{r['icode']} ({r['sasa']:.1f} Å², RSA {r['rsa']:.1f}%)")
                for r in most_exp[:10]
            ]
            parts.append(f"<p><b>Top 10 Most Solvent-Exposed Residues:</b> {', '.join(exp_tags)}</p>")
        most_bur = sasa_res.get('most_buried', [])
        if most_bur:
            bur_tags = [
                _html.escape(f"{r['chain']}:{r['res_name']}{r['resi']}{r['icode']} ({r['sasa']:.1f} Å², RSA {r['rsa']:.1f}%)")
                for r in most_bur[:10]
            ]
            parts.append(f"<p><b>Top 10 Most Buried Core Residues:</b> {', '.join(bur_tags)}</p>")

        inter = info.get('interactions') or inter_val
        disulf = inter.get('disulfide_bridges', [])
        salts = inter.get('salt_bridges', [])
        hbonds = inter.get('hydrogen_bonds', [])
        parts.append("<h3 style='color:#f8fafc;'>🔗 Non-Covalent Interactions Network</h3>")
        parts.append(
            f"<p><b>Disulfide Bridges (S–S):</b> <span style='color:#fbbf24;'>{len(disulf)}</span> &nbsp;|&nbsp; "
            f"<b>Salt Bridges (+ / -):</b> <span style='color:#38bdf8;'>{len(salts)}</span> &nbsp;|&nbsp; "
            f"<b>Hydrogen Bonds (N/O…O/N):</b> <span style='color:#4ade80;'>{len(hbonds)}</span></p>"
        )
        if disulf:
            dis_tags = [
                _html.escape(f"{b['chain1']}:{b['res1']} — {b['chain2']}:{b['res2']} ({b['distance']:.2f} Å)")
                for b in disulf[:15]
            ]
            parts.append(f"<p><b>Disulfide Bridges:</b> {', '.join(dis_tags)}{' ...' if len(disulf) > 15 else ''}</p>")
        if salts:
            salt_tags = [
                _html.escape(f"{s['chain_cat']}:{s['cation_res']} ↔ {s['chain_an']}:{s['anion_res']} ({s['distance']:.2f} Å)")
                for s in salts[:20]
            ]
            parts.append(f"<p><b>Salt Bridges:</b> {', '.join(salt_tags)}{' ...' if len(salts) > 20 else ''}</p>")
        if hbonds:
            h_tags = [
                _html.escape(f"{h['chain_d']}:{h['donor_res']} → {h['chain_a']}:{h['acceptor_res']} ({h['distance']:.2f} Å)")
                for h in hbonds[:25]
            ]
            parts.append(f"<p><b>Hydrogen Bonds (first 25 shown):</b> {', '.join(h_tags)}{' ...' if len(hbonds) > 25 else ''}</p>")

        parts.append("<h3 style='color:#f8fafc;'>🎯 Ligand / Cofactor Binding Pockets (≤ 4.5 Å)</h3>")
        if info['binding_sites']:
            for site in info['binding_sites']:
                lig_tag = _html.escape(f"{site['ligand_name']} (Chain {site['ligand_chain']} #{site['ligand_resi']}, {site['ligand_category']})")
                res_tags = [
                    _html.escape(f"{r['chain']}:{r['res_name']}{r['resi']}{r['icode']} ({r['min_dist']:.2f}Å)")
                    for r in site['pocket_residues']
                ]
                res_line = ", ".join(res_tags) if res_tags else "No polymer contacts within 4.5 Å"
                parts.append(f"<p><b>• {lig_tag}:</b> {res_line}</p>")
        else:
            parts.append("<p style='color:#8992a0;'>No organic ligands or inorganic ions present in the active model.</p>")

        if info['sequences']:
            parts.append("<h3 style='color:#f8fafc;'>📜 Polymer Chain Sequences (FASTA)</h3>")
            fasta_lines = []
            for ch, seq in info['sequences'].items():
                fasta_lines.append(f"&gt;Chain_{_html.escape(ch)} (length {len(seq)})\n{_html.escape(seq)}")
            parts.append(
                "<pre style='background-color:#09111f; padding:10px; color:#8de5b8;'>"
                + "\n".join(fasta_lines)
                + "</pre>"
            )
        return "\n".join(parts)

    def build_structure_report_html(self) -> str:
        sasa_info = self.get_cached_sasa(self.atoms)
        inter_info = self.get_cached_interactions(self.atoms)
        return self._format_structure_report_html(
            self.atoms,
            self.bonds,
            parse_report=self.last_parse_report,
            load_info=self.last_load_info,
            sasa_info=sasa_info,
            interactions=inter_info,
        )

    def show_structure_report(self, async_report: bool = False):
        if not self.atoms:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('status_empty'))
            return
        job_gen, token = self._next_generation('report')

        dlg = QDialog(self)
        dlg.setWindowTitle(self.t('struct_report_title'))
        dlg.resize(740, 620)
        lay = QVBoxLayout(dlg)
        browser = QTextBrowser(dlg)
        lay.addWidget(browser, 1)
        btn_row = QHBoxLayout()
        btn_row.addStretch()
        btn_2d = QPushButton(self.t('btn_interaction_2d'), dlg)
        btn_2d.clicked.connect(self.show_interaction_diagram)
        btn_row.addWidget(btn_2d)
        lay.addLayout(btn_row)
        self._last_report_dialog = dlg

        if not async_report:
            browser.setHtml(self.build_structure_report_html())
            self._finish_task_token('report', job_gen)
            dlg.show()
            return

        browser.setHtml(f"<p style='color:#94a3b8; padding:16px;'>⏳ {_html.escape(self.t('status_computing_report'))}</p>")
        dlg.show()
        self._set_busy_ui(self.t('status_computing_report'))

        atoms_snap = [dict(a) for a in self.atoms]
        bonds_snap = list(self.bonds)
        parse_rep_snap = self.last_parse_report
        load_info_snap = dict(self.last_load_info) if self.last_load_info else None
        cache_key = _structure_cache_key(atoms_snap)
        cached_sasa = self._sasa_cache.get(cache_key)
        cached_inter = self._interactions_cache.get(cache_key)

        def _compute_report():
            sasa_val = cached_sasa if cached_sasa is not None else compute_sasa(atoms_snap)
            token.check()
            inter_val = cached_inter if cached_inter is not None else detect_non_covalent_interactions(atoms_snap)
            token.check()
            html_out = ViewerWindow._format_structure_report_html(
                atoms_snap,
                bonds_snap,
                parse_report=parse_rep_snap,
                load_info=load_info_snap,
                sasa_info=sasa_val,
                interactions=inter_val,
            )
            return html_out, sasa_val, inter_val

        worker = ComputeWorker(_compute_report, generation=job_gen, cancel_token=token)
        sig = worker.signals
        self._inflight_signals.add(sig)

        def _on_ok(g, payload):
            if g != self._report_gen or token.is_cancelled():
                return
            html_out, sasa_val, inter_val = payload
            self._sasa_cache[cache_key] = sasa_val
            self._interactions_cache[cache_key] = inter_val
            while len(self._sasa_cache) > self._cache_max_entries:
                self._sasa_cache.popitem(last=False)
            while len(self._interactions_cache) > self._cache_max_entries:
                self._interactions_cache.popitem(last=False)
            try:
                browser.setHtml(html_out)
            except RuntimeError:
                pass

        def _on_err(g, err_msg):
            if g != self._report_gen or token.is_cancelled():
                return
            try:
                browser.setHtml(f"<p style='color:#f87171;'>{_html.escape(err_msg)}</p>")
            except RuntimeError:
                pass

        def _on_done(g):
            self._inflight_signals.discard(sig)
            self._finish_task_token('report', g)

        sig.result_ready.connect(_on_ok)
        sig.error.connect(_on_err)
        sig.finished.connect(_on_done)
        self.thread_pool.start(worker)

    def show_interaction_diagram(self):
        if not self.atoms and not self.docking_poses:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('status_empty'))
            return
        combined_atoms = list(self.atoms)
        if self.docking_poses:
            active_pairs = self.get_active_docking_poses()
            for _, pose in active_pairs:
                for a in pose.atoms:
                    ac = dict(a)
                    ac['category'] = 'organic'
                    ac['is_het'] = True
                    ac['chain'] = ac.get('chain') or 'D'
                    ac['resi'] = 900 + int(pose.model_index)
                    ac['res_name'] = ac.get('res_name') or f"P{pose.model_index:02d}"
                    combined_atoms.append(ac)
        dlg = LigandDiagramDialog(self, combined_atoms, self.lang)
        self._last_diagram_dialog = dlg
        dlg.show()
        return dlg

    def open_morph_dialog(self):
        dlg = MorphDialog(self, atoms_A=self.atoms, lang=self.lang)
        self._last_morph_dialog = dlg
        dlg.exec()
        return dlg

    def load_morph_trajectory(self, morph_res: MorphResult):
        """Load a multi-model morph trajectory into the 3D viewer and start playback."""
        if not morph_res or not morph_res.frames_atoms:
            return
        self.pause_trajectory()
        self.cancel_active_tasks()

        self.raw_structure_text = ""
        self.last_parse_report = None
        self.atoms = [dict(a) for a in morph_res.frames_atoms[0]]
        self.bonds = PDBParser.find_bonds(self.atoms)
        self.n_models = morph_res.n_frames
        self.trajectory = morph_res.trajectory
        self.current_frame = 0
        if hasattr(self, '_trajectory_vtk_cache'):
            self._trajectory_vtk_cache.clear()

        self.ruler_selected_atoms = []
        self.clear_ruler()
        max_idx = max(0, len(self.atoms) - 1)
        for sp in (self.spin_ruler_a1, self.spin_ruler_a2, self.spin_ruler_a3, self.spin_ruler_a4):
            sp.setRange(0, max_idx)

        self.selected_indices = set()
        self.clear_selection()
        self.update_sel_values()
        if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
            self.seq_inspector.load_atoms(self.atoms)

        self.update_trajectory_ui_state()

        self.spin_model.blockSignals(True)
        self.spin_model.setRange(1, self.n_models)
        self.spin_model.setValue(1)
        self.spin_model.setEnabled(True)
        self.spin_model.blockSignals(False)

        self.last_load_info = {
            'base_label': f"Morph ({morph_res.n_frames} frames)",
            'label': f"Morph [{morph_res.method}, {morph_res.n_frames} frames]",
            'total': len(self.atoms),
            'poly': sum(1 for a in self.atoms if a.get('category') == 'polymer'),
            'lig': sum(1 for a in self.atoms if a.get('category') == 'organic')
        }
        self.lbl_status.setText(
            f"Morph Animation: {morph_res.n_frames} frames ({morph_res.loop_mode}) | "
            f"Atoms: {morph_res.n_atoms} | RMSD: {morph_res.rmsd_endpoints:.3f} Å"
        )
        self.refresh_overview()
        self.configure_3d_shading(reset_camera=True)
        self.rebuild_scene()
        self.plotter.reset_camera()
        self.play_trajectory()

    def open_smiles_dialog(self):

        has_protein = bool(self.atoms and any(a.get('category') == 'polymer' for a in self.atoms))
        dlg = SmilesInputDialog(self, lang=self.lang, has_protein=has_protein)
        self._last_smiles_dialog = dlg
        if dlg.exec() == QDialog.Accepted and dlg.generated_atoms:
            label = dlg.txt_name.text().strip() or "LIG"
            self.add_smiles_ligand(dlg.generated_atoms, label=label)

    @staticmethod
    def _allocate_unique_chain_id(existing_chains: set[str]) -> str:
        """Pick an unused chain ID without colliding even when all 26 A-Z letters are taken."""
        candidates = (
            ['L']
            + list("ZYXWVUTSRQPONMKJHGFEDCBA")
            + list("abcdefghijklmnopqrstuvwxyz")
            + list("0123456789")
        )
        for ch in candidates:
            if ch not in existing_chains:
                return ch
        idx = 1
        while f"L{idx}" in existing_chains:
            idx += 1
        return f"L{idx}"

    def add_smiles_ligand(self, ligand_atoms: list[dict], label: str = "LIG"):
        if not ligand_atoms:
            return

        is_first_load = (len(self.atoms) == 0)

        # Invalidate any active multi-frame trajectory (atom count changes)
        self.pause_trajectory()
        self.trajectory = None
        self.current_frame = 0
        self.n_models = 1
        if hasattr(self, '_trajectory_vtk_cache'):
            self._trajectory_vtk_cache.clear()
        if hasattr(self, 'spin_model'):
            self.spin_model.blockSignals(True)
            self.spin_model.setRange(1, 1)
            self.spin_model.setValue(1)
            self.spin_model.setEnabled(False)
            self.spin_model.blockSignals(False)
        self.update_trajectory_ui_state()

        existing_chains = {str(a.get('chain', '')) for a in self.atoms}
        chain = self._allocate_unique_chain_id(existing_chains)

        start_serial = max([a.get('serial', 0) for a in self.atoms], default=0) + 1
        prepared_atoms = []
        for idx, atom in enumerate(ligand_atoms):
            ac = dict(atom)
            ac['chain'] = chain
            ac['serial'] = start_serial + idx
            prepared_atoms.append(ac)

        self.atoms.extend(prepared_atoms)
        self.bonds = PDBParser.find_bonds(self.atoms)

        self.clear_ruler()
        max_idx = max(0, len(self.atoms) - 1)
        for sp in (self.spin_ruler_a1, self.spin_ruler_a2, self.spin_ruler_a3, self.spin_ruler_a4):
            sp.setRange(0, max_idx)

        self.clear_selection()
        self.update_sel_values()
        if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
            self.seq_inspector.load_atoms(self.atoms)

        prev_label = self.last_load_info.get('base_label', 'Structure') if self.last_load_info else 'Structure'
        self.last_load_info = {
            'base_label': prev_label,
            'label': f"{prev_label} + {label}" if not is_first_load else f"Ligand ({label})",
            'total': len(self.atoms),
            'poly': sum(1 for a in self.atoms if a.get('category') == 'polymer'),
            'lig': sum(1 for a in self.atoms if a.get('category') == 'organic')
        }
        self.lbl_status.setText(self.t('status_loaded', **self.last_load_info))
        self.refresh_overview()
        if is_first_load:
            self.configure_3d_shading(reset_camera=True)
            self.rebuild_scene()
            self.plotter.reset_camera()
        else:
            self.rebuild_scene()
        self.plotter.render()

        QMessageBox.information(
            self,
            self.t('smiles_success_title'),
            self.t('smiles_success_msg', name=label, count=len(prepared_atoms))
        )

    def clear_selection(self):
        self.current_selection_string = ""
        self.selected_indices = set()
        self.lbl_cmd_log.setText(self.t('cmd_log_empty'))
        self.render_selection()
        if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
            self.seq_inspector.sync_selection_from_indices(self.selected_indices)

    def select_from_sequence_inspector(self, atom_indices: list[int], pymol_cmd: str, additive: bool = False, zoom: bool = False):
        if not self.atoms:
            return
        if additive and self.current_selection_string:
            full_cmd = f"({self.current_selection_string}) or ({pymol_cmd})"
        else:
            full_cmd = pymol_cmd
        self.current_selection_string = full_cmd
        res = SelectionEngine.execute(full_cmd, self.atoms)
        if isinstance(res, set):
            if additive:
                self.selected_indices = set(self.selected_indices) | res | set(atom_indices)
            else:
                self.selected_indices = res | set(atom_indices)
        else:
            if additive:
                self.selected_indices = set(self.selected_indices) | set(atom_indices)
            else:
                self.selected_indices = set(atom_indices)
        self.lbl_cmd_log.setText(self.t('cmd_log_success', count=len(self.selected_indices)) + f"\n[{full_cmd}]")
        self.render_selection()
        if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
            self.seq_inspector.sync_selection_from_indices(self.selected_indices)
        if zoom and self.selected_indices:
            self.zoom_to_selection()

    def _remove_highlight_actor(self):
        if self.highlight_actor is not None:
            try:
                self.plotter.remove_actor(self.highlight_actor)
            except Exception:
                pass
            self.highlight_actor = None
        self._highlight_atom_idx = None

    def show_residue_hover_highlight(self, atom_idx: int):
        """Show or update a lightweight single VTK actor around the residue's CA atom without rebuilding the scene."""
        if not self.atoms or not (0 <= atom_idx < len(self.atoms)):
            return
        self._highlight_atom_idx = atom_idx
        a = self.atoms[atom_idx]
        rel = np.array([a['x'], a['y'], a['z']], dtype=float) - self.current_centroid
        if self.highlight_actor is None:
            thk = self.slider_thick.value() / 100.0
            sphere = pv.Sphere(radius=2.5 * thk, center=(0.0, 0.0, 0.0), theta_resolution=16, phi_resolution=16)
            self.highlight_actor = self.plotter.add_mesh(
                sphere,
                color='#38bdf8',
                opacity=0.65,
                lighting=False,
                show_edges=False,
                reset_camera=False
            )
        try:
            self.highlight_actor.SetPosition(float(rel[0]), float(rel[1]), float(rel[2]))
            self.highlight_actor.SetVisibility(True)
        except Exception:
            pass
        self.plotter.render()

    def clear_residue_hover_highlight(self):
        """Remove the temporary hover highlight actor safely."""
        self._remove_highlight_actor()
        self.plotter.render()

    def zoom_to_selection(self):
        if not self.selected_indices or not self.atoms:
            self.plotter.reset_camera()
            self.plotter.render()
            return
        coords = np.array([
            [self.atoms[i]['x'], self.atoms[i]['y'], self.atoms[i]['z']]
            for i in self.selected_indices if i < len(self.atoms)
        ], float)
        if len(coords) == 0:
            return
        rel = coords - self.current_centroid
        mn = rel.min(axis=0) - 4.0
        mx = rel.max(axis=0) + 4.0
        bounds = (float(mn[0]), float(mx[0]), float(mn[1]), float(mx[1]), float(mn[2]), float(mx[2]))
        self.plotter.reset_camera(bounds=bounds)
        self.plotter.render()

    def _remove_selection_actor(self):
        if self.selection_actor is not None:
            try:
                self.plotter.remove_actor(self.selection_actor)
            except Exception:
                pass
            self.selection_actor = None

    def render_selection(self):
        self._remove_selection_actor()

        if not self.selected_indices or not self.atoms:
            self.plotter.render()
            return

        active_cats = set()
        if self.chk_polymer.isChecked():
            active_cats.add('polymer')
        if self.chk_organic.isChecked():
            active_cats.add('organic')
        if self.chk_inorganic.isChecked():
            active_cats.add('inorganic')
        if self.chk_solvent.isChecked():
            active_cats.add('solvent')

        valid_coords = []
        for i in self.selected_indices:
            if i < len(self.atoms) and self.atoms[i]['category'] in active_cats:
                valid_coords.append([self.atoms[i]['x'], self.atoms[i]['y'], self.atoms[i]['z']])

        if not valid_coords:
            self.plotter.render()
            return

        sel_coords = np.array(valid_coords) - self.current_centroid
        thk = self.slider_thick.value() / 100.0
        poly = pv.PolyData(sel_coords)

        sphere_geom = pv.Sphere(radius=2.2 * thk, theta_resolution=12, phi_resolution=12)
        halo_mesh = poly.glyph(geom=sphere_geom, orient=False, scale=False)

        self.selection_actor = self.plotter.add_mesh(
            halo_mesh,
            color='#ff00ff',
            opacity=0.45,
            lighting=False,
            show_edges=False
        )
        self.plotter.render()

    def configure_3d_shading(self, reset_camera=False):
        try:
            self.plotter.renderer.remove_all_lights()
        except Exception:
            pass

        # 1. Headlight (Camera view light so rotating structure is always illuminated from viewer's eye)
        headlight = pv.Light(light_type='headlight')
        headlight.intensity = 0.50
        self.plotter.add_light(headlight)

        # 2. Key Light (front-top-right, warm white, camera-relative studio rig)
        key_l = pv.Light(position=(40, 50, 60), focal_point=(0, 0, 0), light_type='cameralight')
        key_l.intensity = 0.90
        key_l.diffuse_color = (1.0, 0.98, 0.95)
        key_l.specular_color = (1.0, 1.0, 1.0)
        self.plotter.add_light(key_l)

        # 3. Fill Light (front-left, soft cool tone)
        fill_l = pv.Light(position=(-50, 20, 30), focal_point=(0, 0, 0), light_type='cameralight')
        fill_l.intensity = 0.60
        fill_l.diffuse_color = (0.88, 0.93, 1.0)
        self.plotter.add_light(fill_l)

        # 4. Rim Light (back-top, edge definition)
        rim_l = pv.Light(position=(0, -60, -40), focal_point=(0, 0, 0), light_type='cameralight')
        rim_l.intensity = 0.70
        rim_l.diffuse_color = (0.90, 0.95, 1.0)
        self.plotter.add_light(rim_l)

        try:
            self.plotter.enable_anti_aliasing('fxaa')
        except Exception:
            pass

        self.plotter.set_background('#0a0c10' if self.is_dark_bg else '#f8f9fb')
        if reset_camera:
            self.plotter.camera_position = 'iso'
            self.plotter.camera.zoom(1.25)

    def toggle_background(self):
        self.is_dark_bg = not self.is_dark_bg
        self.plotter.set_background("#0a0c10" if self.is_dark_bg else "#f8f9fb")
        if self.silhouette_actor is not None:
            try:
                col = (0.88, 0.91, 0.94) if self.is_dark_bg else (0.06, 0.09, 0.16)
                self.silhouette_actor.GetProperty().SetColor(*col)
            except Exception:
                pass
        self.plotter.render()
        self.refresh_overview()

    def toggle_autorotate(self, state):
        self.rot_timer.start(30) if state else self.rot_timer.stop()

    def do_autorotate(self):
        self.plotter.camera.azimuth += 0.5
        self.plotter.render()

    def on_param_change(self):
        if self._in_preset:
            return
        self.refresh_overview()
        self.rebuild_timer.start()

    def _apply_preset_safely(self, rep, col, smooth=None, poly=True, org=True, inorg=True, solv=False, async_build: bool = False):
        self._in_preset = True
        try:
            self.combo_rep.setCurrentIndex(rep)
            self.combo_color.setCurrentIndex(col)
            if smooth is not None:
                self.slider_smooth.setValue(smooth)
            self.chk_polymer.setChecked(poly)
            self.chk_organic.setChecked(org)
            self.chk_inorganic.setChecked(inorg)
            self.chk_solvent.setChecked(solv)
        finally:
            self._in_preset = False
        self.refresh_overview()
        self.rebuild_scene(async_build=async_build)

    def apply_preset_publication(self, async_build: bool = False):
        self._apply_preset_safely(rep=0, col=1, poly=True, org=True, inorg=True, solv=False, async_build=async_build)

    def apply_preset_print(self, async_build: bool = False):
        self._apply_preset_safely(rep=3, col=0, smooth=40, poly=True, org=True, inorg=False, solv=False, async_build=async_build)

    def apply_preset_stick(self, async_build: bool = False):
        self._apply_preset_safely(rep=1, col=0, poly=True, org=True, inorg=True, solv=False, async_build=async_build)

    def apply_preset_vdw(self, async_build: bool = False):
        self._apply_preset_safely(rep=2, col=0, poly=True, org=True, inorg=True, solv=False, async_build=async_build)

    def fetch_pdb(self):
        code = self.txt_pdb.text().strip().upper()
        if len(code) < 4:
            return QMessageBox.warning(self, self.t('dlg_error'), self.t('dlg_err_code'))
        self.lbl_status.setText(self.t('status_fetching', code=code))
        self.btn_fetch.setEnabled(False)
        self.fetch_worker = FetchWorker(code)
        self.fetch_worker.finished_result.connect(self._on_fetch_result)
        self.fetch_worker.error.connect(lambda err: (
            self.btn_fetch.setEnabled(True),
            self.lbl_status.setText(self.t('status_empty')),
            QMessageBox.critical(self, self.t('dlg_error'), err)
        ))
        self.fetch_worker.start()

    def _on_fetch_result(self, res):
        self.btn_fetch.setEnabled(True)
        if getattr(res, 'is_alphafold', False):
            self.combo_color.blockSignals(True)
            self.combo_color.setCurrentIndex(5)  # pLDDT (AlphaFold Confidence)
            self.combo_color.blockSignals(False)
        self.load_pdb_text(res.text, res.label, filename_hint=res.filename, async_load=True)

    def open_file_dialog(self):
        p, _ = QFileDialog.getOpenFileName(
            self,
            self.t('btn_file'),
            "",
            "Structure Files (*.pdb *.cif *.mmcif *.ent *.pdbqt *.txt)"
        )
        if p:
            if p.lower().endswith('.pdbqt'):
                self.load_pdbqt_file(p)
            else:
                try:
                    with open(p, 'r', encoding='utf-8', errors='ignore') as f:
                        text = f.read()
                except OSError as e:
                    QMessageBox.critical(self, self.t('dlg_error'), str(e))
                    return
                self.load_pdb_text(text, os.path.basename(p), filename_hint=os.path.basename(p), async_load=True)

    @staticmethod
    def _parse_structure_payload(text: str, label: str, filename_hint: str = "", cancel_token: CancelToken | None = None):
        if cancel_token is not None:
            cancel_token.check()
        atoms, report = parse_structure_text(text, filename_hint=filename_hint or label)
        if not atoms:
            return None
        if cancel_token is not None:
            cancel_token.check()
        bonds = PDBParser.find_bonds(atoms)
        n_models = getattr(report, 'n_models', 1)
        traj = None
        if n_models > 1:
            if cancel_token is not None:
                cancel_token.check()
            try:
                traj = Trajectory.from_structure_text(
                    text, filename_hint=filename_hint or label, base_atoms=atoms, label=label
                )
            except Exception:
                traj = None
        return (atoms, report, bonds, n_models, traj)

    def _apply_loaded_structure_payload(self, payload, text: str, label: str, async_build: bool = False):
        if payload is None:
            return QMessageBox.warning(self, self.t('dlg_error'), self.t('dlg_err_no_atoms'))
        atoms, report, bonds, n_models, traj = payload
        self.pause_trajectory()
        self.raw_structure_text = text
        self.atoms = atoms
        self.last_parse_report = report
        self.bonds = bonds

        self.clear_ruler()
        max_idx = max(0, len(self.atoms) - 1)
        for sp in (self.spin_ruler_a1, self.spin_ruler_a2, self.spin_ruler_a3, self.spin_ruler_a4):
            sp.setRange(0, max_idx)

        self.clear_selection()
        self.update_sel_values()
        if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
            self.seq_inspector.load_atoms(self.atoms)

        self.n_models = n_models
        self.spin_model.blockSignals(True)
        self.spin_model.setRange(1, max(1, self.n_models))
        self.spin_model.setValue(1)
        self.spin_model.setEnabled(self.n_models > 1)
        self.spin_model.blockSignals(False)

        self.trajectory = traj
        self.current_frame = 0
        if hasattr(self, '_trajectory_vtk_cache'):
            self._trajectory_vtk_cache.clear()
        self.update_trajectory_ui_state()

        self.last_load_info = {
            'base_label': label,
            'label': f"{label} [Model 1/{self.n_models}]" if self.n_models > 1 else label,
            'total': len(self.atoms),
            'poly': sum(1 for a in self.atoms if a['category'] == 'polymer'),
            'lig': sum(1 for a in self.atoms if a['category'] == 'organic')
        }
        self.lbl_status.setText(self.t('status_loaded', **self.last_load_info))
        self.refresh_overview()
        self.configure_3d_shading(reset_camera=True)
        self.rebuild_scene(async_build=async_build)
        if not async_build:
            self.plotter.reset_camera()

    def load_pdb_text(self, text, label, filename_hint="", async_load: bool = False):
        if (filename_hint or label).lower().endswith('.pdbqt'):
            return self.load_pdbqt_text(text, label=label)

        job_gen, token = self._next_generation('load')
        if not async_load:
            payload = self._parse_structure_payload(text, label, filename_hint=filename_hint)
            self._finish_task_token('load', job_gen)
            return self._apply_loaded_structure_payload(payload, text, label, async_build=False)

        self._set_busy_ui(self.t('status_loading_structure'))
        worker = ComputeWorker(
            self._parse_structure_payload,
            text,
            label,
            filename_hint=filename_hint,
            generation=job_gen,
            cancel_token=token,
            pass_token=True,
        )
        sig = worker.signals
        self._inflight_signals.add(sig)

        def _on_ok(g, payload):
            if g != self._load_gen or token.is_cancelled():
                return
            self._apply_loaded_structure_payload(payload, text, label, async_build=True)

        def _on_err(g, err_msg):
            if g != self._load_gen or token.is_cancelled():
                return
            QMessageBox.critical(self, self.t('dlg_error'), err_msg)

        def _on_done(g):
            self._inflight_signals.discard(sig)
            self._finish_task_token('load', g)

        sig.result_ready.connect(_on_ok)
        sig.error.connect(_on_err)
        sig.finished.connect(_on_done)
        self.thread_pool.start(worker)

    def on_model_changed(self, model_num):
        if not self.raw_structure_text or self.n_models <= 1:
            return
        frame_idx = model_num - 1
        if hasattr(self, 'trajectory') and self.trajectory is not None and self.trajectory.n_frames > 1:
            self.set_trajectory_frame(frame_idx)
            return
        atoms, rep = parse_structure_text(self.raw_structure_text, model=model_num)
        if not atoms:
            return
        self.atoms = atoms
        if rep:
            self.last_parse_report = rep
        self.bonds = PDBParser.find_bonds(self.atoms)
        self.clear_ruler()
        max_idx = max(0, len(self.atoms) - 1)
        for sp in (self.spin_ruler_a1, self.spin_ruler_a2, self.spin_ruler_a3, self.spin_ruler_a4):
            sp.setRange(0, max_idx)
        self.clear_selection()
        self.update_sel_values()
        if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
            self.seq_inspector.load_atoms(self.atoms)
        base = self.last_load_info.get('base_label', self.last_load_info['label'].split(' [')[0])
        self.last_load_info = {
            'base_label': base,
            'label': f"{base} [Model {model_num}/{self.n_models}]",
            'total': len(self.atoms),
            'poly': sum(1 for a in self.atoms if a['category'] == 'polymer'),
            'lig': sum(1 for a in self.atoms if a['category'] == 'organic')
        }
        self.lbl_status.setText(self.t('status_loaded', **self.last_load_info))
        self.refresh_overview()
        self.rebuild_scene()

    def _clear_scene_actors(self):
        if hasattr(self, '_trajectory_vtk_cache'):
            self._trajectory_vtk_cache.clear()
        if self.main_mesh_actor is not None:
            try:
                self.plotter.remove_actor(self.main_mesh_actor)
            except Exception:
                pass
            self.main_mesh_actor = None
        if self.silhouette_actor is not None:
            try:
                self.plotter.remove_actor(self.silhouette_actor)
            except Exception:
                pass
            self.silhouette_actor = None
        self._remove_highlight_actor()
        self._remove_selection_actor()
        self._clear_interactions_actor()
        self._clear_ruler_actors()
        self._clear_docking_actors()
        try:
            self.plotter.remove_legend()
        except Exception:
            pass
        try:
            for bar_title in list(self.plotter.scalar_bars.keys()):
                self.plotter.remove_scalar_bar(bar_title)
        except Exception:
            pass

    def _apply_mesh_result(
        self,
        res,
        active_indices: list[int],
        r_mode: int,
        c_mode: int,
        s_mode: int,
        sat: float,
        reset_camera: bool = False,
    ):
        self._clear_scene_actors()

        if len(self.plotter.renderer.lights) == 0:
            self.configure_3d_shading(reset_camera=False)

        self.current_mesh_result = res
        self.current_mesh = None
        if res is not None:
            self.current_centroid = res.centroid

            if c_mode == 6:  # ⚡ Elektrostatik Potansiyel (ESP)
                mesh_kwargs = {
                    'scalars': 'ESP',
                    'cmap': ['#ef4444', '#ffffff', '#3b82f6'],
                    'clim': [-10.0, 10.0],
                    'show_edges': False,
                    'opacity': 1.0,
                    'show_scalar_bar': False,
                }
            else:
                mesh_kwargs = {
                    'scalars': "RGB",
                    'rgb': True,
                    'show_edges': False,
                    'opacity': 1.0,
                }
            if s_mode == 0:  # ✨ Cinematic PBR (Studio)
                mesh_kwargs.update({
                    'pbr': True,
                    'metallic': 0.06,
                    'roughness': 0.35,
                    'smooth_shading': True,
                    'lighting': True,
                })
            elif s_mode == 1:  # 💎 Glossy / Specular (PyMOL)
                mesh_kwargs.update({
                    'pbr': False,
                    'smooth_shading': True,
                    'lighting': True,
                    'specular': 0.70,
                    'specular_power': 35.0,
                    'ambient': 0.25,
                    'diffuse': 0.75,
                })
            elif s_mode == 2:  # 🔬 Scientific Matte (Mol*)
                mesh_kwargs.update({
                    'pbr': False,
                    'smooth_shading': True,
                    'lighting': True,
                    'specular': 0.15,
                    'specular_power': 10.0,
                    'ambient': 0.40,
                    'diffuse': 0.70,
                })
            elif s_mode == 3:  # 🖋️ Outline / Toon (Cel)
                mesh_kwargs.update({
                    'pbr': False,
                    'smooth_shading': True,
                    'lighting': True,
                    'specular': 0.30,
                    'ambient': 0.45,
                    'diffuse': 0.60,
                })
            else:  # 💡 Flat (Unlit)
                mesh_kwargs.update({
                    'pbr': False,
                    'smooth_shading': False,
                    'lighting': False,
                })

            self.main_mesh_actor = self.plotter.add_mesh(res.poly, **mesh_kwargs)
            if hasattr(self, '_trajectory_vtk_cache') and hasattr(self, 'current_frame'):
                if r_mode == 3:
                    self._trajectory_vtk_cache.put(self.current_frame, res.poly.copy(deep=True))
                else:
                    self._trajectory_vtk_cache.put(self.current_frame, numpy_to_vtk(res.poly.points, deep=True))
            if s_mode == 3:
                sil_col = '#e2e8f0' if self.is_dark_bg else '#0f172a'
                try:
                    self.silhouette_actor = self.plotter.add_silhouette(res.poly, color=sil_col, line_width=2.0)
                except Exception:
                    self.silhouette_actor = None

        filt = [self.atoms[i] for i in active_indices if i < len(self.atoms)]
        if c_mode == 0 and len(filt) > 0:
            tr_dict = {'H': 'Hidrojen', 'C': 'Karbon', 'N': 'Azot', 'O': 'Oksijen', 'S': 'Kükürt', 'P': 'Fosfor', 'F': 'Flor'}
            en_dict = {'H': 'Hydrogen', 'C': 'Carbon', 'N': 'Nitrogen', 'O': 'Oxygen', 'S': 'Sulfur', 'P': 'Phosphorus', 'F': 'Fluorine'}
            legs = [
                [
                    f"{el} - {tr_dict.get(el, el) if self.lang == 'tr' else en_dict.get(el, el)}",
                    adjust_saturation(ELEMENTS.get(el, ELEMENTS['DEFAULT'])['color'], sat)
                ]
                for el in sorted(set(a['elem'] for a in filt))
            ]
            if legs:
                self.plotter.add_legend(labels=legs, loc='upper right', bcolor=None)
        elif c_mode == 2 and len(filt) > 0:
            all_chains = sorted({a['chain'] for a in self.atoms})
            ch_idx = {c: i for i, c in enumerate(all_chains)}
            legs = [
                [f"Chain {ch}", adjust_saturation(CHAIN_COLORS[ch_idx[ch] % len(CHAIN_COLORS)], sat)]
                for ch in sorted({a['chain'] for a in filt})
            ]
            if legs:
                self.plotter.add_legend(labels=legs, loc='upper right', bcolor=None)
        elif c_mode == 5 and len(filt) > 0:
            legs = [
                ["> 90 (Very High)", adjust_saturation(PLDDT_BINS[0][1], sat)],
                ["70 - 90 (Confident)", adjust_saturation(PLDDT_BINS[1][1], sat)],
                ["50 - 70 (Low)", adjust_saturation(PLDDT_BINS[2][1], sat)],
                ["< 50 (Very Low)", adjust_saturation(PLDDT_BINS[3][1], sat)],
            ]
            self.plotter.add_legend(labels=legs, loc='upper right', bcolor=None)
        elif c_mode == 6 and len(filt) > 0:
            title_text = "ESP (k_B T / e)"
            txt_color = '#0f172a' if not self.is_dark_bg else '#e2e8f0'
            try:
                self.plotter.add_scalar_bar(
                    title=title_text,
                    n_labels=5,
                    color=txt_color,
                    italic=False,
                    bold=False,
                    title_font_size=12,
                    label_font_size=10,
                )
            except Exception:
                pass
        elif c_mode == 7 and len(filt) > 0:
            if self.lang == 'tr':
                legs = [
                    [">= %50 RSA (Suya Açık)", adjust_saturation(RSA_BINS[0][1], sat)],
                    ["%20 - 50 RSA (Orta Erişilebilir)", adjust_saturation(RSA_BINS[1][1], sat)],
                    ["< %20 RSA (Gömülü Çekirdek)", adjust_saturation(RSA_BINS[2][1], sat)],
                ]
            else:
                legs = [
                    [">= 50% RSA (Highly Exposed)", adjust_saturation(RSA_BINS[0][1], sat)],
                    ["20 - 50% RSA (Partially Exposed)", adjust_saturation(RSA_BINS[1][1], sat)],
                    ["< 20% RSA (Buried Core)", adjust_saturation(RSA_BINS[2][1], sat)],
                ]
            self.plotter.add_legend(labels=legs, loc='upper right', bcolor=None)

        self.render_selection()
        if self.chk_interactions.isChecked():
            self.render_interactions()
        if self.ruler_selected_atoms:
            self.render_ruler()
        if self.docking_poses:
            self.render_docking_poses(render=False)
        if reset_camera:
            self.plotter.reset_camera()
        self.plotter.render()
        self.refresh_overview()

    def rebuild_scene(self, async_build: bool = False):
        if self.rebuild_timer.isActive():
            self.rebuild_timer.stop()
        job_gen, token = self._next_generation('scene')
        if not self.atoms:
            self._finish_task_token('scene', job_gen)
            if self.docking_poses:
                self.render_docking_poses(render=True)
            return

        cats = set()
        if self.chk_polymer.isChecked():
            cats.add('polymer')
        if self.chk_organic.isChecked():
            cats.add('organic')
        if self.chk_inorganic.isChecked():
            cats.add('inorganic')
        if self.chk_solvent.isChecked():
            cats.add('solvent')
        active_indices = [i for i, a in enumerate(self.atoms) if a.get('category') in cats]
        if not active_indices:
            self._clear_scene_actors()
            self.current_mesh_result = None
            self.current_mesh = None
            self.refresh_overview()
            self._finish_task_token('scene', job_gen)
            return self.plotter.render()

        r_mode = self.combo_rep.currentIndex()
        c_mode = self.combo_color.currentIndex()
        s_mode = self.combo_shader.currentIndex() if hasattr(self, 'combo_shader') else 0
        thk = self.slider_thick.value() / 100.0
        sat = self.slider_sat.value() / 100.0
        smt = self.slider_smooth.value()

        params = MeshParams(
            rep=r_mode,
            color_mode=c_mode,
            thickness=thk,
            saturation=sat,
            smooth_iters=smt
        )

        if not async_build:
            res = build_mesh(self.atoms, self.bonds, active_indices, params)
            self._finish_task_token('scene', job_gen)
            self._apply_mesh_result(res, active_indices, r_mode, c_mode, s_mode, sat)
            return

        self._set_busy_ui(self.t('status_computing_scene'))
        atoms_snap = [dict(a) for a in self.atoms]
        bonds_snap = list(self.bonds)
        worker = ComputeWorker(
            build_mesh,
            atoms_snap,
            bonds_snap,
            active_indices,
            params,
            generation=job_gen,
            cancel_token=token,
        )
        sig = worker.signals
        self._inflight_signals.add(sig)

        def _on_ok(g, res):
            if g != self._scene_gen or token.is_cancelled():
                return
            self._apply_mesh_result(res, active_indices, r_mode, c_mode, s_mode, sat)

        def _on_err(g, err_msg):
            if g != self._scene_gen or token.is_cancelled():
                return
            self.lbl_status.setText(err_msg)

        def _on_done(g):
            self._inflight_signals.discard(sig)
            self._finish_task_token('scene', g)

        sig.result_ready.connect(_on_ok)
        sig.error.connect(_on_err)
        sig.finished.connect(_on_done)
        self.thread_pool.start(worker)

    def _clear_interactions_actor(self):
        if self.interactions_actor is not None:
            try:
                self.plotter.remove_actor(self.interactions_actor)
            except Exception:
                pass
            self.interactions_actor = None
        if hasattr(self, 'interactions_actors') and self.interactions_actors:
            for act in self.interactions_actors:
                try:
                    self.plotter.remove_actor(act)
                except Exception:
                    pass
            self.interactions_actors.clear()

    def toggle_interactions(self, *_):
        if self.chk_interactions.isChecked():
            self.render_interactions()
        else:
            self._clear_interactions_actor()
            self.plotter.render()

    def _apply_interactions_result(self, inter: dict):
        self._clear_interactions_actor()
        if not self.atoms or not self.chk_interactions.isChecked():
            self.plotter.render()
            return

        thk = self.slider_thick.value() / 100.0

        # 1. Disulfide bridges (Yellow)
        disulfides = inter.get('disulfide_bridges', [])
        if disulfides:
            pts = []
            lines = []
            cur_p = 0
            for item in disulfides:
                a1, a2 = item.get('atom1'), item.get('atom2')
                if a1 and a2:
                    p1 = np.array([a1['x'], a1['y'], a1['z']], float) - self.current_centroid
                    p2 = np.array([a2['x'], a2['y'], a2['z']], float) - self.current_centroid
                    pts.extend([p1, p2])
                    lines.extend([2, cur_p, cur_p + 1])
                    cur_p += 2
            if pts:
                poly = pv.PolyData(np.array(pts, float), lines=np.array(lines))
                tube = poly.tube(radius=0.25 * thk, n_sides=8)
                act = self.plotter.add_mesh(tube, color='#fbbf24', opacity=0.95, lighting=False)
                self.interactions_actors.append(act)
                self.interactions_actor = act

        # 2. Salt bridges (Cyan / Blue)
        salts = inter.get('salt_bridges', [])
        if salts:
            pts = []
            lines = []
            cur_p = 0
            for item in salts:
                a1, a2 = item.get('atom1'), item.get('atom2')
                if a1 and a2:
                    p1 = np.array([a1['x'], a1['y'], a1['z']], float) - self.current_centroid
                    p2 = np.array([a2['x'], a2['y'], a2['z']], float) - self.current_centroid
                    pts.extend([p1, p2])
                    lines.extend([2, cur_p, cur_p + 1])
                    cur_p += 2
            if pts:
                poly = pv.PolyData(np.array(pts, float), lines=np.array(lines))
                tube = poly.tube(radius=0.18 * thk, n_sides=8)
                act = self.plotter.add_mesh(tube, color='#38bdf8', opacity=0.85, lighting=False)
                self.interactions_actors.append(act)

        # 3. Hydrogen bonds (Green)
        hbonds = inter.get('hydrogen_bonds', [])
        if hbonds:
            pts = []
            lines = []
            cur_p = 0
            for item in hbonds:
                a1, a2 = item.get('atom1'), item.get('atom2')
                if a1 and a2:
                    p1 = np.array([a1['x'], a1['y'], a1['z']], float) - self.current_centroid
                    p2 = np.array([a2['x'], a2['y'], a2['z']], float) - self.current_centroid
                    pts.extend([p1, p2])
                    lines.extend([2, cur_p, cur_p + 1])
                    cur_p += 2
            if pts:
                poly = pv.PolyData(np.array(pts, float), lines=np.array(lines))
                tube = poly.tube(radius=0.14 * thk, n_sides=8)
                act = self.plotter.add_mesh(tube, color='#4ade80', opacity=0.80, lighting=False)
                self.interactions_actors.append(act)

        self.plotter.render()

    def render_interactions(self, async_compute: bool = False):
        job_gen, token = self._next_generation('interactions')
        if not self.atoms or not self.chk_interactions.isChecked():
            self._clear_interactions_actor()
            self._finish_task_token('interactions', job_gen)
            self.plotter.render()
            return

        cache_key = _structure_cache_key(self.atoms)
        if cache_key in self._interactions_cache:
            self._interactions_cache.move_to_end(cache_key)
            inter = self._interactions_cache[cache_key]
            self._finish_task_token('interactions', job_gen)
            self._apply_interactions_result(inter)
            return

        if not async_compute:
            inter = self.get_cached_interactions(self.atoms)
            self._finish_task_token('interactions', job_gen)
            self._apply_interactions_result(inter)
            return

        self._set_busy_ui(self.t('status_computing_interactions'))
        atoms_snap = [dict(a) for a in self.atoms]
        worker = ComputeWorker(
            detect_non_covalent_interactions,
            atoms_snap,
            generation=job_gen,
            cancel_token=token,
        )
        sig = worker.signals
        self._inflight_signals.add(sig)

        def _on_ok(g, inter):
            if g != self._interactions_gen or token.is_cancelled():
                return
            self._interactions_cache[cache_key] = inter
            while len(self._interactions_cache) > self._cache_max_entries:
                self._interactions_cache.popitem(last=False)
            self._apply_interactions_result(inter)

        def _on_done(g):
            self._inflight_signals.discard(sig)
            self._finish_task_token('interactions', g)

        sig.result_ready.connect(_on_ok)
        sig.finished.connect(_on_done)
        self.thread_pool.start(worker)

    def _clear_ruler_actors(self):
        if hasattr(self, 'ruler_actors') and self.ruler_actors:
            for act in self.ruler_actors:
                try:
                    self.plotter.remove_actor(act)
                except Exception:
                    pass
            self.ruler_actors.clear()

    def clear_ruler(self):
        self.ruler_selected_atoms = []
        self._clear_ruler_actors()
        self.update_ruler_display()
        self.plotter.render()

    def _ruler_max_atoms(self) -> int:
        mode = self.combo_ruler_mode.currentIndex()
        return 2 if mode == 0 else (3 if mode == 1 else 4)

    def on_ruler_mode_changed(self, *_):
        mode = self.combo_ruler_mode.currentIndex()
        self.lbl_ruler_atom3.setVisible(mode >= 1)
        self.spin_ruler_a3.setVisible(mode >= 1)
        self.lbl_ruler_atom4.setVisible(mode == 2)
        self.spin_ruler_a4.setVisible(mode == 2)
        max_atoms = self._ruler_max_atoms()
        if len(self.ruler_selected_atoms) > max_atoms:
            self.ruler_selected_atoms = self.ruler_selected_atoms[:max_atoms]
        self.update_ruler_display()
        self.render_ruler()

    def on_scene_point_picked(self, point):
        if not self.atoms or point is None:
            return
        try:
            if isinstance(point, (int, np.integer)):
                nearest_idx = int(point)
                if 0 <= nearest_idx < len(self.atoms):
                    self.add_ruler_atom(nearest_idx)
                    self.sync_sequence_to_atom(nearest_idx)
                return
            pt = np.asarray(point, dtype=float) + self.current_centroid
            coords = np.array([[a['x'], a['y'], a['z']] for a in self.atoms], dtype=float)
            dists = np.linalg.norm(coords - pt, axis=1)
            nearest_idx = int(np.argmin(dists))
            if dists[nearest_idx] < 6.0:
                self.add_ruler_atom(nearest_idx)
                self.sync_sequence_to_atom(nearest_idx)
        except Exception:
            pass

    def sync_sequence_to_atom(self, atom_idx: int):
        """Synchronize SequenceInspectorWidget when an atom is picked in the 3D scene."""
        if not self.atoms or not (0 <= atom_idx < len(self.atoms)):
            return None
        a = self.atoms[atom_idx]
        ch = a.get('chain') or 'A'
        resi = int(a.get('resi', 0))
        icode = a.get('icode', '') or ''
        cell = None
        if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
            cell = self.seq_inspector.scroll_to_residue(ch, resi, icode)
            if cell is not None:
                cmd = f"resi {cell.resi} and chain {cell.chain}"
                self.select_from_sequence_inspector(cell.atom_indices, cmd, additive=False, zoom=False)
                cell.set_focused(True)
        return cell

    def add_ruler_atom(self, atom_idx: int):
        if not self.atoms or not (0 <= atom_idx < len(self.atoms)):
            return
        max_atoms = self._ruler_max_atoms()
        if len(self.ruler_selected_atoms) >= max_atoms:
            self.ruler_selected_atoms = [atom_idx]
        else:
            self.ruler_selected_atoms.append(atom_idx)
        self.update_ruler_display()
        self.render_ruler()

    def set_ruler_atoms(self, indices):
        if not self.atoms:
            return
        max_atoms = self._ruler_max_atoms()
        valid = [i for i in indices if 0 <= i < len(self.atoms)]
        self.ruler_selected_atoms = valid[:max_atoms]
        self.update_ruler_display()
        self.render_ruler()

    def apply_ruler_spins(self):
        if not self.atoms:
            return
        mode = self.combo_ruler_mode.currentIndex()
        if mode == 0:
            indices = [self.spin_ruler_a1.value(), self.spin_ruler_a2.value()]
        elif mode == 1:
            indices = [self.spin_ruler_a1.value(), self.spin_ruler_a2.value(), self.spin_ruler_a3.value()]
        else:
            indices = [
                self.spin_ruler_a1.value(),
                self.spin_ruler_a2.value(),
                self.spin_ruler_a3.value(),
                self.spin_ruler_a4.value(),
            ]
        self.set_ruler_atoms(indices)

    def update_ruler_display(self):
        mode = self.combo_ruler_mode.currentIndex()
        n = len(self.ruler_selected_atoms)

        def _atom_desc(idx):
            if 0 <= idx < len(self.atoms):
                a = self.atoms[idx]
                return f"#{idx} {a.get('chain', '')}:{a.get('res_name', '')}{a.get('resi', '')} ({a.get('name', '')})"
            return "-"

        a1_text = _atom_desc(self.ruler_selected_atoms[0]) if n > 0 else "-"
        a2_text = _atom_desc(self.ruler_selected_atoms[1]) if n > 1 else "-"
        a3_text = _atom_desc(self.ruler_selected_atoms[2]) if n > 2 else "-"
        a4_text = _atom_desc(self.ruler_selected_atoms[3]) if n > 3 else "-"

        self.lbl_ruler_atom1.setText(self.t('lbl_ruler_atom1', atom=a1_text))
        self.lbl_ruler_atom2.setText(self.t('lbl_ruler_atom2', atom=a2_text))
        self.lbl_ruler_atom3.setText(self.t('lbl_ruler_atom3', atom=a3_text))
        self.lbl_ruler_atom4.setText(self.t('lbl_ruler_atom4', atom=a4_text))
        self.lbl_ruler_atom3.setVisible(mode >= 1)
        self.spin_ruler_a3.setVisible(mode >= 1)
        self.lbl_ruler_atom4.setVisible(mode == 2)
        self.spin_ruler_a4.setVisible(mode == 2)

        if n > 0 and self.ruler_selected_atoms[0] <= self.spin_ruler_a1.maximum():
            self.spin_ruler_a1.setValue(self.ruler_selected_atoms[0])
        if n > 1 and self.ruler_selected_atoms[1] <= self.spin_ruler_a2.maximum():
            self.spin_ruler_a2.setValue(self.ruler_selected_atoms[1])
        if n > 2 and self.ruler_selected_atoms[2] <= self.spin_ruler_a3.maximum():
            self.spin_ruler_a3.setValue(self.ruler_selected_atoms[2])
        if n > 3 and self.ruler_selected_atoms[3] <= self.spin_ruler_a4.maximum():
            self.spin_ruler_a4.setValue(self.ruler_selected_atoms[3])

        if mode == 0:
            if n == 2:
                idx1, idx2 = self.ruler_selected_atoms[0], self.ruler_selected_atoms[1]
                p1 = np.array([self.atoms[idx1]['x'], self.atoms[idx1]['y'], self.atoms[idx1]['z']], float)
                p2 = np.array([self.atoms[idx2]['x'], self.atoms[idx2]['y'], self.atoms[idx2]['z']], float)
                dist = compute_distance(p1, p2)
                self.lbl_ruler_result.setText(self.t('lbl_ruler_result_dist', dist=dist))
            else:
                self.lbl_ruler_result.setText(self.t('lbl_ruler_empty'))
        elif mode == 1:
            if n == 3:
                idx1, idx2, idx3 = self.ruler_selected_atoms[0], self.ruler_selected_atoms[1], self.ruler_selected_atoms[2]
                p1 = np.array([self.atoms[idx1]['x'], self.atoms[idx1]['y'], self.atoms[idx1]['z']], float)
                p2 = np.array([self.atoms[idx2]['x'], self.atoms[idx2]['y'], self.atoms[idx2]['z']], float)
                p3 = np.array([self.atoms[idx3]['x'], self.atoms[idx3]['y'], self.atoms[idx3]['z']], float)
                ang = compute_angle(p1, p2, p3)
                d1 = compute_distance(p1, p2)
                d2 = compute_distance(p2, p3)
                self.lbl_ruler_result.setText(self.t('lbl_ruler_result_angle', angle=ang, d1=d1, d2=d2))
            else:
                self.lbl_ruler_result.setText(self.t('lbl_ruler_empty'))
        else:
            if n == 4:
                idx1, idx2, idx3, idx4 = self.ruler_selected_atoms[:4]
                p1 = np.array([self.atoms[idx1]['x'], self.atoms[idx1]['y'], self.atoms[idx1]['z']], float)
                p2 = np.array([self.atoms[idx2]['x'], self.atoms[idx2]['y'], self.atoms[idx2]['z']], float)
                p3 = np.array([self.atoms[idx3]['x'], self.atoms[idx3]['y'], self.atoms[idx3]['z']], float)
                p4 = np.array([self.atoms[idx4]['x'], self.atoms[idx4]['y'], self.atoms[idx4]['z']], float)
                dih = compute_dihedral(p1, p2, p3, p4)
                d1 = compute_distance(p1, p2)
                d2 = compute_distance(p2, p3)
                d3 = compute_distance(p3, p4)
                self.lbl_ruler_result.setText(
                    self.t('lbl_ruler_result_dihedral', dihedral=dih, d1=d1, d2=d2, d3=d3)
                )
            else:
                self.lbl_ruler_result.setText(self.t('lbl_ruler_empty'))

    def render_ruler(self):
        self._clear_ruler_actors()
        if not self.atoms or not self.ruler_selected_atoms:
            self.plotter.render()
            return

        thk = self.slider_thick.value() / 100.0
        coords = []
        for idx in self.ruler_selected_atoms:
            if idx < len(self.atoms):
                a = self.atoms[idx]
                coords.append(np.array([a['x'], a['y'], a['z']], float) - self.current_centroid)
        if not coords:
            return

        pts = np.array(coords, float)
        poly = pv.PolyData(pts)
        sphere = pv.Sphere(radius=1.8 * thk, theta_resolution=12, phi_resolution=12)
        spheres_mesh = poly.glyph(geom=sphere, orient=False, scale=False)
        act1 = self.plotter.add_mesh(spheres_mesh, color='#facc15', lighting=False)
        self.ruler_actors.append(act1)

        if len(pts) >= 2:
            segs = []
            for k in range(len(pts) - 1):
                segs.extend([2, k, k + 1])
            lines = np.array(segs)
            line_poly = pv.PolyData(pts, lines=lines)
            tube_mesh = line_poly.tube(radius=0.22 * thk, n_sides=8)
            act2 = self.plotter.add_mesh(tube_mesh, color='#38bdf8', lighting=False)
            self.ruler_actors.append(act2)

        self.plotter.render()

    # ==============================================
    # Moleküler Yerleştirme (Docking Pose Viewer)
    # ==============================================
    def open_pdbqt_dialog(self):
        path, _ = QFileDialog.getOpenFileName(
            self,
            self.t('btn_load_pdbqt'),
            "",
            "AutoDock PDBQT Files (*.pdbqt *.pdb *.txt)"
        )
        if path:
            self.load_pdbqt_file(path)

    def load_pdbqt_file(self, path: str):
        try:
            with open(path, 'r', encoding='utf-8', errors='ignore') as f:
                text = f.read()
        except OSError as e:
            QMessageBox.critical(self, self.t('dlg_error'), str(e))
            return []
        return self.load_pdbqt_text(text, label=os.path.basename(path))

    def load_pdbqt_text(self, text: str, label: str = "ligand_out.pdbqt"):
        poses = parse_pdbqt_text(text)
        if not poses:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('dlg_err_no_atoms'))
            return []

        self.docking_poses = poses
        self.docking_filename = label
        self.docking_pose_colors = compute_pose_colors(poses)

        best_idx = min(range(len(poses)), key=lambda idx: poses[idx].affinity)
        best_aff = poses[best_idx].affinity

        self._updating_docking_table = True
        try:
            self.tbl_docking.setRowCount(len(poses))
            best_bg = QBrush(QColor('#14532d'))
            best_fg = QBrush(QColor('#4ade80'))

            for r, pose in enumerate(poses):
                it_mode = QTableWidgetItem(f"{pose.model_index}")
                it_aff = QTableWidgetItem(f"{pose.affinity:.2f}")
                it_rmsd = QTableWidgetItem(f"{pose.rmsd_lb:.3f}")
                it_vis = QTableWidgetItem()
                it_vis.setFlags(Qt.ItemIsUserCheckable | Qt.ItemIsEnabled | Qt.ItemIsSelectable)
                it_vis.setCheckState(Qt.Checked if r == best_idx else Qt.Unchecked)

                for it in (it_mode, it_aff, it_rmsd):
                    it.setTextAlignment(Qt.AlignCenter)

                if r == best_idx:
                    for it in (it_mode, it_aff, it_rmsd, it_vis):
                        it.setBackground(best_bg)
                        it.setForeground(best_fg)
                        fnt = it.font()
                        fnt.setBold(True)
                        it.setFont(fnt)

                self.tbl_docking.setItem(r, 0, it_mode)
                self.tbl_docking.setItem(r, 1, it_aff)
                self.tbl_docking.setItem(r, 2, it_rmsd)
                self.tbl_docking.setItem(r, 3, it_vis)

            self.tbl_docking.selectRow(best_idx)
        finally:
            self._updating_docking_table = False

        self.lbl_docking_status.setText(
            self.t('docking_status_loaded', count=len(poses), source=label, best=best_aff)
        )

        if not self.atoms and poses[best_idx].atoms:
            pts = np.array([[a['x'], a['y'], a['z']] for a in poses[best_idx].atoms], dtype=float)
            self.current_centroid = pts.mean(axis=0)
            self.configure_3d_shading(reset_camera=True)

        self.update_docking_scene(focus_row=best_idx)
        if not self.atoms:
            self.plotter.reset_camera()
        return poses

    def select_docking_pose(self, row: int, exclusive: bool = True):
        if row < 0 or row >= len(self.docking_poses):
            return
        self._updating_docking_table = True
        try:
            for r in range(self.tbl_docking.rowCount()):
                it_vis = self.tbl_docking.item(r, 3)
                if it_vis is not None:
                    if r == row:
                        it_vis.setCheckState(Qt.Checked)
                    elif exclusive:
                        it_vis.setCheckState(Qt.Unchecked)
            self.tbl_docking.selectRow(row)
        finally:
            self._updating_docking_table = False
        self.update_docking_scene(focus_row=row)

    def on_docking_cell_clicked(self, row: int, col: int):
        if self._updating_docking_table or not self.docking_poses:
            return
        if col != 3:
            self.select_docking_pose(row, exclusive=True)

    def on_docking_selection_changed(self):
        if self._updating_docking_table or not self.docking_poses:
            return
        row = self.tbl_docking.currentRow()
        if 0 <= row < len(self.docking_poses):
            checked_rows = [
                r for r in range(self.tbl_docking.rowCount())
                if self.tbl_docking.item(r, 3) is not None
                and self.tbl_docking.item(r, 3).checkState() == Qt.Checked
            ]
            if len(checked_rows) <= 1:
                self._updating_docking_table = True
                try:
                    for r in range(self.tbl_docking.rowCount()):
                        it_vis = self.tbl_docking.item(r, 3)
                        if it_vis is not None:
                            it_vis.setCheckState(Qt.Checked if r == row else Qt.Unchecked)
                finally:
                    self._updating_docking_table = False
            self.update_docking_scene(focus_row=row)

    def on_docking_item_changed(self, item):
        if self._updating_docking_table or not self.docking_poses:
            return
        if item is not None and item.column() == 3:
            self.update_docking_scene(focus_row=item.row())

    def check_all_docking_poses(self):
        if not self.docking_poses:
            return
        self._updating_docking_table = True
        try:
            for r in range(self.tbl_docking.rowCount()):
                it_vis = self.tbl_docking.item(r, 3)
                if it_vis is not None:
                    it_vis.setCheckState(Qt.Checked)
        finally:
            self._updating_docking_table = False
        self.update_docking_scene()

    def clear_docking_poses(self):
        self.docking_poses = []
        self.docking_pose_colors = []
        self.docking_filename = ""
        self._updating_docking_table = True
        try:
            self.tbl_docking.setRowCount(0)
        finally:
            self._updating_docking_table = False
        self.lbl_docking_status.setText(self.t('docking_status_empty'))
        self.lbl_docking_contacts.setText("")
        self._clear_docking_actors()
        self.plotter.render()

    def get_active_docking_poses(self):
        if not self.docking_poses:
            return []
        active = []
        for r in range(min(len(self.docking_poses), self.tbl_docking.rowCount())):
            it_vis = self.tbl_docking.item(r, 3)
            if it_vis is not None and it_vis.checkState() == Qt.Checked:
                active.append((r, self.docking_poses[r]))
        if not active:
            cur = self.tbl_docking.currentRow()
            if 0 <= cur < len(self.docking_poses):
                active.append((cur, self.docking_poses[cur]))
        return active

    def _clear_docking_actors(self):
        if hasattr(self, 'docking_pose_actors') and self.docking_pose_actors:
            for act in self.docking_pose_actors:
                try:
                    self.plotter.remove_actor(act)
                except Exception:
                    pass
            self.docking_pose_actors.clear()
        if hasattr(self, 'docking_hbond_actors') and self.docking_hbond_actors:
            for act in self.docking_hbond_actors:
                try:
                    self.plotter.remove_actor(act)
                except Exception:
                    pass
            self.docking_hbond_actors.clear()

    def update_docking_scene(self, focus_row=None):
        self.render_docking_poses(focus_row=focus_row, render=True)

    def _apply_docking_result(self, pose_polys: list, contact_info: dict | None, active_count: int, thk: float, render: bool):
        self._clear_docking_actors()
        if len(self.plotter.renderer.lights) == 0:
            self.configure_3d_shading(reset_camera=False)

        for poly in pose_polys:
            if poly is not None and poly.n_points > 0:
                act = self.plotter.add_mesh(
                    poly,
                    scalars='RGB',
                    rgb=True,
                    opacity=0.8,
                    smooth_shading=True,
                    lighting=True
                )
                self.docking_pose_actors.append(act)

        if contact_info is not None:
            self.docking_last_contacts = contact_info
            pocket_residues = contact_info['pocket_residues']
            all_hbonds = contact_info['hbonds']

            self.selected_indices = set(contact_info['pocket_atom_indices'])
            self.render_selection()
            if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
                self.seq_inspector.sync_selection_from_indices(self.selected_indices)

            if all_hbonds:
                pts = []
                lines = []
                cur_p = 0
                for hb in all_hbonds:
                    a1, a2 = hb.get('atom1'), hb.get('atom2')
                    if a1 and a2:
                        p1 = np.array([a1['x'], a1['y'], a1['z']], float) - self.current_centroid
                        p2 = np.array([a2['x'], a2['y'], a2['z']], float) - self.current_centroid
                        pts.extend([p1, p2])
                        lines.extend([2, cur_p, cur_p + 1])
                        cur_p += 2
                if pts:
                    hb_poly = pv.PolyData(np.array(pts, float), lines=np.array(lines))
                    hb_tube = hb_poly.tube(radius=0.16 * thk, n_sides=8)
                    hb_act = self.plotter.add_mesh(hb_tube, color='#22d3ee', opacity=0.92, lighting=False)
                    self.docking_hbond_actors.append(hb_act)

            self.lbl_docking_contacts.setText(
                self.t('docking_contacts_info', pocket=len(pocket_residues), hbonds=len(all_hbonds))
            )
        else:
            self.lbl_docking_contacts.setText(
                self.t('docking_contacts_no_receptor', active=active_count, total=len(self.docking_poses))
            )

        if render:
            self.plotter.render()

    def render_docking_poses(self, focus_row=None, render: bool = True, async_compute: bool = False):
        job_gen, token = self._next_generation('docking')
        if not self.docking_poses:
            self._clear_docking_actors()
            self._finish_task_token('docking', job_gen)
            if render:
                self.plotter.render()
            return

        active_pairs = self.get_active_docking_poses()
        if not active_pairs:
            self._clear_docking_actors()
            self.lbl_docking_contacts.setText("")
            self._finish_task_token('docking', job_gen)
            if render:
                self.plotter.render()
            return

        if not self.atoms and active_pairs[0][1].atoms:
            pts = np.array([[a['x'], a['y'], a['z']] for a in active_pairs[0][1].atoms], dtype=float)
            self.current_centroid = pts.mean(axis=0)

        thk = self.slider_thick.value() / 100.0
        if not self.docking_pose_colors or len(self.docking_pose_colors) != len(self.docking_poses):
            self.docking_pose_colors = compute_pose_colors(self.docking_poses)

        centroid_snap = np.array(self.current_centroid, dtype=float)
        pose_specs = [(pose, self.docking_pose_colors[r_idx]) for r_idx, pose in active_pairs]
        target_poses = [p for _, p in active_pairs]
        if focus_row is not None and 0 <= focus_row < len(self.docking_poses):
            if any(r == focus_row for r, _ in active_pairs):
                target_poses = [self.docking_poses[focus_row]]
        atoms_snap = [dict(a) for a in self.atoms] if self.atoms else None

        def _compute_docking():
            polys = []
            for pose, col_rgb in pose_specs:
                token.check()
                polys.append(
                    build_pose_stick_mesh(pose, centroid=centroid_snap, color_rgb=col_rgb, thickness=thk)
                )
            contact_info = None
            if atoms_snap:
                token.check()
                contact_info = analyze_pose_contacts(atoms_snap, target_poses, pocket_cutoff=4.5, hbond_cutoff=3.5)
            return polys, contact_info

        if not async_compute:
            polys, contact_info = _compute_docking()
            self._finish_task_token('docking', job_gen)
            self._apply_docking_result(polys, contact_info, len(active_pairs), thk, render)
            return

        self._set_busy_ui(self.t('status_computing_docking'))
        worker = ComputeWorker(_compute_docking, generation=job_gen, cancel_token=token)
        sig = worker.signals
        self._inflight_signals.add(sig)

        def _on_ok(g, payload):
            if g != self._docking_gen or token.is_cancelled():
                return
            polys, contact_info = payload
            self._apply_docking_result(polys, contact_info, len(active_pairs), thk, render)

        def _on_done(g):
            self._inflight_signals.discard(sig)
            self._finish_task_token('docking', g)

        sig.result_ready.connect(_on_ok)
        sig.finished.connect(_on_done)
        self.thread_pool.start(worker)

    def export_mesh(self, ext):
        tmesh = self.current_mesh_result.tmesh if self.current_mesh_result is not None else self.current_mesh
        if tmesh is None or len(tmesh.vertices) == 0:
            return QMessageBox.warning(self, self.t('dlg_error'), self.t('dlg_err_no_mesh'))
        self.current_mesh = tmesh
        path, _ = QFileDialog.getSaveFileName(self, "Save 3D Print File", f"molecule.{ext}", f"Files (*.{ext})")
        if path:
            try:
                tmesh.fix_normals()
                tmesh.export(path)
                QMessageBox.information(
                    self,
                    self.t('dlg_success'),
                    self.t(
                        'dlg_saved',
                        path=path,
                        status=self.t('dlg_watertight') if tmesh.is_watertight else self.t('dlg_not_watertight'),
                        faces=len(tmesh.faces)
                    )
                )
            except Exception as e:
                QMessageBox.critical(self, self.t('dlg_error'), str(e))

    def export_image(self):
        path, _ = QFileDialog.getSaveFileName(self, self.t('btn_png'), "molecule_render.png", "PNG Image (*.png);;SVG Image (*.svg)")
        if path:
            try:
                if path.lower().endswith('.svg'):
                    try:
                        self.plotter.save_graphic(path)
                    except Exception:
                        ppath = path[:-4] + '.png'
                        self.plotter.screenshot(ppath, scale=self.export_scale)
                        with open(path, 'w', encoding='utf-8') as f:
                            f.write(
                                f'<?xml version="1.0" encoding="UTF-8"?>\n'
                                f'<svg xmlns="http://www.w3.org/2000/svg" width="3200" height="2400">\n'
                                f'<image href="{os.path.basename(ppath)}" width="3200" height="2400"/>\n'
                                f'</svg>\n'
                            )
                else:
                    self.plotter.screenshot(path, scale=self.export_scale)
                QMessageBox.information(self, self.t('dlg_success'), self.t('dlg_img_saved', path=path))
            except Exception as e:
                QMessageBox.critical(self, self.t('dlg_error'), str(e))

    # -------------------------------------------------------------------------
    # Trajectory & NMR Ensemble Playback Engine (60 FPS In-Place GPU Point Updates)
    # -------------------------------------------------------------------------
    def update_trajectory_ui_state(self):
        """Update playback controls based on loaded trajectory state."""
        if not hasattr(self, 'player_bar') or self.player_bar is None:
            return
        has_traj = hasattr(self, 'trajectory') and self.trajectory is not None and self.trajectory.n_frames > 1
        self.player_bar.slider_scrubber.setEnabled(has_traj)
        self.player_bar.btn_rewind.setEnabled(has_traj)
        self.player_bar.btn_step_back.setEnabled(has_traj)
        self.player_bar.btn_play.setEnabled(has_traj)
        self.player_bar.btn_step_fwd.setEnabled(has_traj)
        self.player_bar.btn_end.setEnabled(has_traj)
        self.player_bar.btn_loop.setEnabled(has_traj)
        self.player_bar.slider_fps.setEnabled(has_traj)

        if has_traj:
            n = self.trajectory.n_frames
            self.player_bar.slider_scrubber.blockSignals(True)
            self.player_bar.slider_scrubber.setRange(0, n - 1)
            self.player_bar.slider_scrubber.setValue(0)
            self.player_bar.slider_scrubber.blockSignals(False)
            rmsd = self.trajectory.get_rmsd(0)
            tr = (self.lang == 'tr')
            self.player_bar.lbl_info.setText(
                f"Kare: 1/{n} | RMSD: {rmsd:.2f} Å" if tr else f"Frame: 1/{n} | RMSD: {rmsd:.2f} Å"
            )
        else:
            self.player_bar.slider_scrubber.setRange(0, 0)
            self.player_bar.slider_scrubber.setValue(0)
            tr = (self.lang == 'tr')
            self.player_bar.lbl_info.setText("Tek Model" if tr else "Single Model")

    def toggle_traj_play(self):
        """Toggle playback between Play and Pause."""
        if not hasattr(self, 'trajectory') or self.trajectory is None or self.trajectory.n_frames <= 1:
            return
        if self.traj_timer.isActive():
            self.pause_trajectory()
        else:
            self.play_trajectory()

    def play_trajectory(self):
        """Start trajectory playback using QTimer."""
        if not hasattr(self, 'trajectory') or self.trajectory is None or self.trajectory.n_frames <= 1:
            return
        fps = self.slider_fps.value() if hasattr(self, 'slider_fps') else 30
        interval = max(1, int(1000.0 / fps))
        self.traj_timer.setInterval(interval)
        self.traj_timer.start()
        self.btn_play.setText("⏸")
        self.btn_play.setToolTip(self.t('traj_pause'))

    def pause_trajectory(self):
        """Pause trajectory playback."""
        if hasattr(self, 'traj_timer') and self.traj_timer.isActive():
            self.traj_timer.stop()
        if hasattr(self, 'btn_play'):
            self.btn_play.setText("▶")
            self.btn_play.setToolTip(self.t('traj_play'))

    def stop_trajectory(self):
        """Stop playback and rewind to frame 0."""
        self.pause_trajectory()
        self.set_trajectory_frame(0)

    def _on_traj_timer_tick(self):
        """Handle timer timeout to advance to next frame."""
        if not hasattr(self, 'trajectory') or self.trajectory is None or self.trajectory.n_frames <= 1:
            self.pause_trajectory()
            return
        next_frame = self.current_frame + 1
        if next_frame >= self.trajectory.n_frames:
            if hasattr(self, 'btn_loop') and self.btn_loop.isChecked():
                next_frame = 0
            else:
                self.pause_trajectory()
                return
        self.set_trajectory_frame(next_frame)

    def on_traj_rewind(self):
        """Rewind to the first frame (0)."""
        self.set_trajectory_frame(0)

    def on_traj_end(self):
        """Jump to the last frame."""
        if hasattr(self, 'trajectory') and self.trajectory is not None:
            self.set_trajectory_frame(self.trajectory.n_frames - 1)

    def on_traj_prev_frame(self):
        """Step one frame backward."""
        if hasattr(self, 'trajectory') and self.trajectory is not None:
            self.set_trajectory_frame(max(0, self.current_frame - 1))

    def on_traj_next_frame(self):
        """Step one frame forward."""
        if hasattr(self, 'trajectory') and self.trajectory is not None:
            self.set_trajectory_frame(min(self.trajectory.n_frames - 1, self.current_frame + 1))

    def on_scrubber_changed(self, value: int):
        """Handle scrubber slider change for immediate frame seeking."""
        self.set_trajectory_frame(value)

    def on_traj_fps_changed(self, value: int):
        """Update playback speed (1-60 FPS)."""
        if hasattr(self, 'player_bar') and hasattr(self.player_bar, 'lbl_fps_val'):
            self.player_bar.lbl_fps_val.setText(str(value))
        if hasattr(self, 'traj_timer') and self.traj_timer.isActive():
            self.traj_timer.setInterval(max(1, int(1000.0 / value)))

    def set_trajectory_frame(self, frame_idx: int):
        """Set active frame and update mesh points directly in-place on GPU."""
        if not hasattr(self, 'trajectory') or self.trajectory is None:
            return
        if frame_idx < 0 or frame_idx >= self.trajectory.n_frames:
            return
        self.current_frame = frame_idx

        # GPU In-Place Point Updates
        self._apply_frame_points(frame_idx)

        # Synchronize UI components without signal feedback loops
        if hasattr(self, 'slider_scrubber'):
            self.slider_scrubber.blockSignals(True)
            self.slider_scrubber.setValue(frame_idx)
            self.slider_scrubber.blockSignals(False)

        if hasattr(self, 'spin_model'):
            self.spin_model.blockSignals(True)
            self.spin_model.setValue(frame_idx + 1)
            self.spin_model.blockSignals(False)

        rmsd = self.trajectory.get_rmsd(frame_idx)
        k = frame_idx + 1
        total = self.trajectory.n_frames
        if hasattr(self, 'lbl_traj_info'):
            info_txt = (
                f"Kare: {k}/{total} | RMSD: {rmsd:.2f} Å" if self.lang == 'tr'
                else f"Frame: {k}/{total} | RMSD: {rmsd:.2f} Å"
            )
            self.lbl_traj_info.setText(info_txt)

        if self.last_load_info:
            base = self.last_load_info.get('base_label', self.last_load_info['label'].split(' [')[0])
            self.last_load_info['label'] = f"{base} [Model {k}/{total}]"
            self.lbl_status.setText(self.t('status_loaded', **self.last_load_info))

    def _apply_frame_points(self, frame_idx: int):
        """Update main mesh and synchronized overlay actors for the target trajectory frame.

        Uses fast in-place VTK point updates for fixed-topology modes when vertex counts match,
        and safely swaps full PolyData on variable-topology modes (e.g. REP_SURFACE).
        """
        if self.main_mesh_actor is None or not hasattr(self, 'trajectory') or self.trajectory is None:
            return

        # 1. Update in-memory atom coordinates first so overlays & inspection read current frame
        frame_coords = self.trajectory.get_frame_coords(frame_idx)
        for i, a in enumerate(self.atoms):
            if i < len(frame_coords):
                a['x'] = float(frame_coords[i, 0])
                a['y'] = float(frame_coords[i, 1])
                a['z'] = float(frame_coords[i, 2])
                a['model'] = frame_idx + 1

        r_mode = self.combo_rep.currentIndex()
        variable_topology = (r_mode == 3)  # REP_SURFACE has variable marching-cubes topology

        cached = self._trajectory_vtk_cache.get(frame_idx)
        res_frame = None
        if cached is None or (variable_topology and not isinstance(cached, pv.PolyData)):
            frame_atoms = self.trajectory.get_frame_atoms(frame_idx)
            cats = set()
            if self.chk_polymer.isChecked():
                cats.add('polymer')
            if self.chk_organic.isChecked():
                cats.add('organic')
            if self.chk_inorganic.isChecked():
                cats.add('inorganic')
            if self.chk_solvent.isChecked():
                cats.add('solvent')
            active_indices = [i for i, a in enumerate(frame_atoms) if a.get('category') in cats]
            if active_indices:
                c_mode = self.combo_color.currentIndex()
                thk = self.slider_thick.value() / 100.0
                sat = self.slider_sat.value() / 100.0
                smt = self.slider_smooth.value()
                params = MeshParams(
                    rep=r_mode,
                    color_mode=c_mode,
                    thickness=thk,
                    saturation=sat,
                    smooth_iters=smt
                )
                res_frame = build_mesh(
                    frame_atoms, self.bonds, active_indices, params, centroid=self.current_centroid
                )
                if res_frame is not None and res_frame.poly is not None:
                    if variable_topology:
                        cached = res_frame.poly.copy(deep=True)
                    else:
                        cached = numpy_to_vtk(res_frame.poly.points, deep=True)
                    self._trajectory_vtk_cache.put(frame_idx, cached)

        # 2. Apply geometry update to main_mesh_actor safely
        updated_poly = None
        mapper = self.main_mesh_actor.GetMapper()
        if cached is not None and mapper is not None:
            inp = mapper.GetInput()
            if isinstance(cached, pv.PolyData):
                mapper.SetInputData(cached)
                mapper.Modified()
                updated_poly = cached
            elif inp is not None and inp.GetPoints() is not None and cached.GetNumberOfTuples() == inp.GetNumberOfPoints():
                inp.GetPoints().SetData(cached)
                inp.Modified()
                updated_poly = inp
            else:
                # Point count mismatch in non-surface mode (e.g. dynamic cartoon tessellation):
                # safely swap full PolyData instead of corrupting VTK point buffer.
                if res_frame is None:
                    frame_atoms = self.trajectory.get_frame_atoms(frame_idx)
                    cats = {
                        c for c, chk in (
                            ('polymer', self.chk_polymer),
                            ('organic', self.chk_organic),
                            ('inorganic', self.chk_inorganic),
                            ('solvent', self.chk_solvent),
                        ) if chk.isChecked()
                    }
                    active_indices = [i for i, a in enumerate(frame_atoms) if a.get('category') in cats]
                    if active_indices:
                        params = MeshParams(
                            rep=r_mode,
                            color_mode=self.combo_color.currentIndex(),
                            thickness=self.slider_thick.value() / 100.0,
                            saturation=self.slider_sat.value() / 100.0,
                            smooth_iters=self.slider_smooth.value(),
                        )
                        res_frame = build_mesh(
                            frame_atoms, self.bonds, active_indices, params, centroid=self.current_centroid
                        )
                if res_frame is not None and res_frame.poly is not None:
                    poly_copy = res_frame.poly.copy(deep=True)
                    self._trajectory_vtk_cache.put(frame_idx, poly_copy)
                    mapper.SetInputData(poly_copy)
                    mapper.Modified()
                    updated_poly = poly_copy

            self.current_mesh = None
            if res_frame is not None:
                self.current_mesh_result = res_frame
            elif self.current_mesh_result is not None and updated_poly is not None:
                self.current_mesh_result.poly = pv.wrap(updated_poly)
                self.current_mesh_result._tmesh = None

        # 3. Synchronize dependent overlay actors with updated frame coordinates
        if self.silhouette_actor is not None and updated_poly is not None:
            try:
                self.plotter.remove_actor(self.silhouette_actor)
            except Exception:
                pass
            sil_col = '#e2e8f0' if self.is_dark_bg else '#0f172a'
            try:
                self.silhouette_actor = self.plotter.add_silhouette(
                    pv.wrap(updated_poly), color=sil_col, line_width=2.0
                )
            except Exception:
                self.silhouette_actor = None

        if self.selected_indices:
            self.render_selection()

        if self.chk_interactions.isChecked():
            self.render_interactions()

        if self.ruler_selected_atoms:
            self.update_ruler_display()
            self.render_ruler()

        if (
            self.highlight_actor is not None
            and self._highlight_atom_idx is not None
            and 0 <= self._highlight_atom_idx < len(self.atoms)
        ):
            ha = self.atoms[self._highlight_atom_idx]
            rel = np.array([ha['x'], ha['y'], ha['z']], dtype=float) - self.current_centroid
            try:
                self.highlight_actor.SetPosition(float(rel[0]), float(rel[1]), float(rel[2]))
            except Exception:
                pass

        self.plotter.render()


if __name__ == "__main__":
    try:
        myappid = 'yodastudio.app.1.0'
        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID(myappid)
    except Exception:
        pass

    app = QApplication(sys.argv)
    app.setStyleSheet(DARK_THEME_CSS)
    icon_path = get_app_icon()
    if os.path.exists(icon_path):
        app.setWindowIcon(QIcon(icon_path))

    pixmap = QPixmap(icon_path) if os.path.exists(icon_path) else QPixmap(600, 600)
    if pixmap.isNull() or not os.path.exists(icon_path):
        pixmap.fill(Qt.black)
    else:
        pixmap = pixmap.scaled(600, 600, Qt.KeepAspectRatio, Qt.SmoothTransformation)

    splash = QSplashScreen(pixmap, Qt.WindowStaysOnTopHint)
    splash.showMessage("Yoda Studio is Starting...", Qt.AlignBottom | Qt.AlignCenter, Qt.white)
    splash.show()
    app.processEvents()

    home_window = HomeWindow()
    home_window.show()
    splash.finish(home_window)
    sys.exit(app.exec())