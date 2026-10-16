import sys
import os
import re
import html as _html
import time
import ctypes
import colorsys
import requests
import numpy as np
from PySide6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QDialog, QVBoxLayout, QHBoxLayout,
    QLabel, QLineEdit, QPushButton, QCheckBox, QSlider, QComboBox,
    QFileDialog, QMessageBox, QGroupBox, QScrollArea, QSplitter,
    QSpinBox, QDoubleSpinBox, QSplashScreen, QTextBrowser, QTextEdit
)
from PySide6.QtGui import QPixmap, QIcon
from PySide6.QtCore import Qt, QTimer, QThread, Signal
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

ELEMENTS = _core_const.ELEMENTS
CHAIN_COLORS = _core_const.CHAIN_COLORS
WATER_RESIDUES = _core_const.WATER_RESIDUES
PLDDT_BINS = _core_const.PLDDT_BINS

PDBParser = _core_str.PDBParser
parse_structure_text = _core_str.parse_structure_text
format_pdb = _core_str.format_pdb
analyze_structure = _core_str.analyze_structure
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
        'ov_render_summary': "View: {rep} | {color} | {theme}",
        'ov_mesh_empty': "Mesh: no generated surface yet",
        'ov_mesh_summary': "Mesh: {faces} faces | {watertight}",
        'ov_theme_dark': "Dark canvas",
        'ov_theme_light': "Light canvas",
        'ov_mesh_watertight': "watertight",
        'ov_mesh_not_watertight': "needs cleanup",
        'btn_struct_report': "📊 Structure && Pocket Report",
        'struct_report_title': "Biophysical Structure & Pocket Report",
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
            "pLDDT (AlphaFold Confidence)"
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
        'dlg_error': "Error"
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
        'ov_render_summary': "Görünüm: {rep} | {color} | {theme}",
        'ov_mesh_empty': "Mesh: henüz üretilmiş yüzey yok",
        'ov_mesh_summary': "Mesh: {faces} yüz | {watertight}",
        'ov_theme_dark': "Koyu tuval",
        'ov_theme_light': "Açık tuval",
        'ov_mesh_watertight': "su geçirmez",
        'ov_mesh_not_watertight': "temizleme gerekiyor",
        'btn_struct_report': "📊 Yapı && Bağlanma Cebi Raporu",
        'struct_report_title': "Biyofiziksel Yapı ve Bağlanma Cebi Raporu",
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
            "pLDDT (AlphaFold Güven Skoru)"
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
        'dlg_error': "Hata"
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
# Asenkron Veri İndirme ve NCBI BLAST İşçileri (Workers)
# =====================================================================
class FetchWorker(QThread):
    finished = Signal(str, str)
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
                self.finished.emit(res.text, res.label)
        except Exception as e:
            if not self._is_cancelled:
                self.error.emit(str(e))


class BlastWorker(QThread):
    finished = Signal(str)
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
                        self.finished.emit("No hits found.")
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
            self.finished.emit(pre_match.group(1) if pre_match else final_res.text)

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

        self.menu_help = menubar.addMenu("")
        self.act_about = self.menu_help.addAction("")
        self.act_about.triggered.connect(self.show_about_dialog)

    def update_base_language(self):
        self.menu_file.setTitle(self.t('menu_file'))
        self.act_home.setText(self.t('menu_home'))
        self.act_exit.setText(self.t('menu_exit'))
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
        self.setup_ui()
        self.update_language()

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
        self.btn_run.clicked.connect(self.run_msa)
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

    def update_language(self):
        self.update_base_language()
        self.setWindowTitle(self.t('msa_title'))
        self.grp_msa.setTitle(self.t('grp_msa_in'))
        self.btn_run.setText(self.t('btn_run_msa'))
        self.btn_exp_clustal.setText(self.t('btn_exp_clustal'))
        self.btn_exp_fasta.setText(self.t('btn_exp_fasta'))

    def run_msa(self):
        text = self.txt_fasta.toPlainText().strip()
        records, warnings = parse_fasta(text)
        if len(records) < 2:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('err_msa_format'))
            return

        try:
            aligned = MSAAligner.align(records)
        except Exception as e:
            QMessageBox.critical(self, self.t('dlg_error'), str(e))
            return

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

    def export_clustal(self):
        if not self.last_aligned:
            return
        path, _ = QFileDialog.getSaveFileName(self, self.t('btn_exp_clustal'), "alignment.aln", "Clustal Alignment (*.aln *.txt)")
        if path:
            with open(path, 'w', encoding='utf-8') as f:
                f.write(MSAAligner.format_clustal(self.last_aligned))
            QMessageBox.information(self, self.t('dlg_success'), f"Saved:\n{path}")

    def export_fasta(self):
        if not self.last_aligned:
            return
        path, _ = QFileDialog.getSaveFileName(self, self.t('btn_exp_fasta'), "aligned.fasta", "FASTA Files (*.fasta *.fa)")
        if path:
            with open(path, 'w', encoding='utf-8') as f:
                f.write(MSAAligner.format_fasta(self.last_aligned))
            QMessageBox.information(self, self.t('dlg_success'), f"Saved:\n{path}")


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
        self.worker.finished.connect(self.on_blast_finished)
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
            with open(path, 'r', encoding='utf-8', errors='ignore') as f:
                atoms, _ = parse_structure_text(f.read(), filename_hint=os.path.basename(path))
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
            self.lbl_rmsd.setText(
                f"RMSD: {res.rmsd:.3f} Å | TM-Score: {res.tm_score:.4f} (Matched: {res.n_pairs} CA)\n"
                f"All-Pairs RMSD: {res.rmsd_all:.3f} Å ({res.n_all} pairs) | "
                f"Chains: {res.chain_a}:{res.chain_b} | Seq ID: {res.seq_identity * 100:.1f}%"
            )
            self.render_structures(self.atoms_A, res.atoms_b)
        except Exception as e:
            QMessageBox.critical(self, self.t('dlg_error'), self.t('err_str_align') + f"\n{str(e)}")

    def save_aligned_pdb(self):
        if not self.last_align_result:
            return
        path, _ = QFileDialog.getSaveFileName(self, self.t('btn_save_aligned_pdb'), "aligned_mobile.pdb", "PDB Files (*.pdb)")
        if path:
            with open(path, 'w', encoding='utf-8') as f:
                f.write(format_pdb(self.last_align_result.atoms_b))
            QMessageBox.information(self, self.t('dlg_success'), f"Saved:\n{path}")

    def save_alignment_tsv(self):
        if not self.last_align_result:
            return
        path, _ = QFileDialog.getSaveFileName(self, self.t('btn_save_align_tsv'), "residue_distances.tsv", "TSV Files (*.tsv *.txt)")
        if path:
            with open(path, 'w', encoding='utf-8') as f:
                f.write(write_alignment_table(self.last_align_result))
            QMessageBox.information(self, self.t('dlg_success'), f"Saved:\n{path}")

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
# Modül: 3B Molekül Görüntüleyici
# =====================================================================
class ViewerWindow(BaseAppWindow):
    def __init__(self, home_window, lang):
        super().__init__(home_window, lang)
        self.atoms, self.bonds = [], []
        self.current_mesh, self.last_load_info = None, None
        self.is_dark_bg = True
        self.export_scale = 2
        self.raw_structure_text = ""
        self.n_models = 1
        self.main_mesh_actor = None
        self.silhouette_actor = None
        self.fetch_worker = None
        self._in_preset = False

        # State Management (Seçim Motoru Entegrasyonu)
        self.selected_indices = set()
        self.selection_actor = None
        self.current_selection_string = ""
        self.current_centroid = np.array([0.0, 0.0, 0.0])

        self.rot_timer = QTimer(self)
        self.rot_timer.timeout.connect(self.do_autorotate)

        self.rebuild_timer = QTimer(self)
        self.rebuild_timer.setSingleShot(True)
        self.rebuild_timer.setInterval(35)
        self.rebuild_timer.timeout.connect(self.rebuild_scene)

        self.setup_ui()
        self.update_language()

    def closeEvent(self, event):
        if hasattr(self, 'rot_timer'):
            self.rot_timer.stop()
        if hasattr(self, 'rebuild_timer'):
            self.rebuild_timer.stop()
        if self.fetch_worker is not None and self.fetch_worker.isRunning():
            self.fetch_worker.cancel()
            self.fetch_worker.wait(1000)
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
        self.lbl_overview_render = QLabel()
        self.lbl_overview_render.setWordWrap(True)
        lay_ov.addWidget(self.lbl_overview_render)
        self.lbl_overview_mesh = QLabel()
        lay_ov.addWidget(self.lbl_overview_mesh)
        self.btn_struct_report = QPushButton()
        self.btn_struct_report.clicked.connect(self.show_structure_report)
        lay_ov.addWidget(self.btn_struct_report)
        panel_layout.addWidget(self.grp_overview)

        self.grp_presets = QGroupBox()
        lay_pre = QVBoxLayout(self.grp_presets)
        row_p1, row_p2 = QHBoxLayout(), QHBoxLayout()
        self.btn_pre_pub = QPushButton()
        self.btn_pre_print = QPushButton()
        self.btn_pre_stick = QPushButton()
        self.btn_pre_vdw = QPushButton()
        self.btn_pre_pub.clicked.connect(self.apply_preset_publication)
        self.btn_pre_print.clicked.connect(self.apply_preset_print)
        self.btn_pre_stick.clicked.connect(self.apply_preset_stick)
        self.btn_pre_vdw.clicked.connect(self.apply_preset_vdw)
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

        self.plotter = QtInteractor(central)
        self.plotter.set_background("#0a0c10")
        self.configure_3d_shading()
        splitter.addWidget(self.plotter.interactor)
        splitter.setSizes([450, 930])

    def _on_control_rebuild(self, *_):
        if not self._in_preset:
            self.rebuild_scene()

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

        if self.current_mesh is not None and len(self.current_mesh.vertices) > 0:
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
        self.setWindowTitle(self.t('ov_title'))
        self.refresh_overview()
        self.btn_struct_report.setText(self.t('btn_struct_report'))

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

        self.grp_exp.setTitle(self.t('grp_exp'))
        self.btn_stl.setText(self.t('btn_stl'))
        self.btn_obj.setText(self.t('btn_obj'))
        self.btn_ply.setText(self.t('btn_ply'))
        self.btn_ray_png.setText(self.t('btn_png'))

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

    def select_binding_pocket(self):
        if not self.atoms:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('status_empty'))
            return
        cmd = "within 4.5 of (organic or inorganic) and polymer"
        self.current_selection_string = cmd
        self.execute_engine_command(cmd)
        if self.selected_indices:
            self.zoom_to_selection()

    def build_structure_report_html(self) -> str:
        info = analyze_structure(self.atoms, self.bonds)
        cats = info['counts_by_category']
        ss_cnt = info['ss_counts']
        ss_pct = info['ss_fractions']
        rama = info['ramachandran_summary']
        bx, by, bz = info['bbox_dims']
        label = _html.escape(self.last_load_info['label'] if self.last_load_info else "Structure")

        parts = [
            f"<h2 style='color:#8de5b8; margin-bottom:4px;'>🧬 {label}</h2>",
            f"<p style='color:#a7b5c9;'>"
            f"<b>Total Atoms:</b> {info['n_atoms']} &nbsp;|&nbsp; "
            f"<b>Covalent Bonds:</b> {info['n_bonds']} &nbsp;|&nbsp; "
            f"<b>Chains:</b> {_html.escape(', '.join(info['chains']) or '-')}</p>",
            "<hr style='border:1px solid #253246;'/>",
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
        ]
        if rama['n_evaluated'] > 0:
            parts.append(
                f"<p><b>Ramachandran (φ, ψ):</b> {rama['n_evaluated']} evaluated residues — "
                f"<span style='color:#7ee787;'>Favored: {rama['n_favored']} ({rama['favored_pct']}%)</span>, "
                f"Allowed: {rama['n_allowed']}, Outliers: {rama['n_outlier']}</p>"
            )
        else:
            parts.append("<p><b>Ramachandran (φ, ψ):</b> Cα-only or non-protein model (full N-CA-C backbone required).</p>")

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

    def show_structure_report(self):
        if not self.atoms:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('status_empty'))
            return
        dlg = QDialog(self)
        dlg.setWindowTitle(self.t('struct_report_title'))
        dlg.resize(740, 580)
        lay = QVBoxLayout(dlg)
        browser = QTextBrowser(dlg)
        browser.setHtml(self.build_structure_report_html())
        lay.addWidget(browser)
        self._last_report_dialog = dlg
        dlg.show()

    def clear_selection(self):
        self.current_selection_string = ""
        self.selected_indices = set()
        self.lbl_cmd_log.setText(self.t('cmd_log_empty'))
        self.render_selection()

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

    def _apply_preset_safely(self, rep, col, smooth=None, poly=True, org=True, inorg=True, solv=False):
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
        self.rebuild_scene()

    def apply_preset_publication(self):
        self._apply_preset_safely(rep=0, col=1, poly=True, org=True, inorg=True, solv=False)

    def apply_preset_print(self):
        self._apply_preset_safely(rep=3, col=0, smooth=40, poly=True, org=True, inorg=False, solv=False)

    def apply_preset_stick(self):
        self._apply_preset_safely(rep=1, col=0, poly=True, org=True, inorg=True, solv=False)

    def apply_preset_vdw(self):
        self._apply_preset_safely(rep=2, col=0, poly=True, org=True, inorg=True, solv=False)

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
        self.load_pdb_text(res.text, res.label, filename_hint=res.filename)

    def open_file_dialog(self):
        p, _ = QFileDialog.getOpenFileName(self, self.t('btn_file'), "", "Structure Files (*.pdb *.cif *.mmcif *.ent *.txt)")
        if p:
            with open(p, 'r', encoding='utf-8', errors='ignore') as f:
                self.load_pdb_text(f.read(), os.path.basename(p), filename_hint=os.path.basename(p))

    def load_pdb_text(self, text, label, filename_hint=""):
        self.raw_structure_text = text
        atoms, report = parse_structure_text(text, filename_hint=filename_hint or label)
        self.atoms = atoms
        if not self.atoms:
            return QMessageBox.warning(self, self.t('dlg_error'), self.t('dlg_err_no_atoms'))
        self.bonds = PDBParser.find_bonds(self.atoms)

        self.clear_selection()
        self.update_sel_values()

        self.n_models = getattr(report, 'n_models', 1)
        self.spin_model.blockSignals(True)
        self.spin_model.setRange(1, max(1, self.n_models))
        self.spin_model.setValue(1)
        self.spin_model.setEnabled(self.n_models > 1)
        self.spin_model.blockSignals(False)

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
        self.rebuild_scene()
        self.plotter.reset_camera()

    def on_model_changed(self, model_num):
        if not self.raw_structure_text or self.n_models <= 1:
            return
        atoms, _ = parse_structure_text(self.raw_structure_text, model=model_num)
        if not atoms:
            return
        self.atoms = atoms
        self.bonds = PDBParser.find_bonds(self.atoms)
        self.clear_selection()
        self.update_sel_values()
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
        self._remove_selection_actor()
        try:
            self.plotter.remove_legend()
        except Exception:
            pass

    def rebuild_scene(self):
        if self.rebuild_timer.isActive():
            self.rebuild_timer.stop()
        if not self.atoms:
            return

        self._clear_scene_actors()

        if len(self.plotter.renderer.lights) == 0:
            self.configure_3d_shading(reset_camera=False)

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
            self.current_mesh = None
            self.refresh_overview()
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
        res = build_mesh(self.atoms, self.bonds, active_indices, params)
        if res is not None:
            self.current_mesh = res.tmesh
            self.current_centroid = res.centroid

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
            if s_mode == 3:
                sil_col = '#e2e8f0' if self.is_dark_bg else '#0f172a'
                try:
                    self.silhouette_actor = self.plotter.add_silhouette(res.poly, color=sil_col, line_width=2.0)
                except Exception:
                    self.silhouette_actor = None

        filt = [self.atoms[i] for i in active_indices]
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

        self.render_selection()
        self.plotter.render()
        self.refresh_overview()

    def export_mesh(self, ext):
        if not self.current_mesh or len(self.current_mesh.vertices) == 0:
            return QMessageBox.warning(self, self.t('dlg_error'), self.t('dlg_err_no_mesh'))
        path, _ = QFileDialog.getSaveFileName(self, "Save 3D Print File", f"molecule.{ext}", f"Files (*.{ext})")
        if path:
            try:
                self.current_mesh.fix_normals()
                self.current_mesh.export(path)
                QMessageBox.information(
                    self,
                    self.t('dlg_success'),
                    self.t(
                        'dlg_saved',
                        path=path,
                        status=self.t('dlg_watertight') if self.current_mesh.is_watertight else self.t('dlg_not_watertight'),
                        faces=len(self.current_mesh.faces)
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
    time.sleep(1.5)

    home_window = HomeWindow()
    home_window.show()
    splash.finish(home_window)
    sys.exit(app.exec())