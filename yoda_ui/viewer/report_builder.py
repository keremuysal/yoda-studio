"""Biophysical Structure & Pocket Report HTML builder and async dialog controller."""
from __future__ import annotations

import csv
import html as _html
from PySide6.QtGui import QTextDocument
from PySide6.QtPrintSupport import QPrinter
from PySide6.QtWidgets import (
    QDialog, QFileDialog, QHBoxLayout, QMessageBox, QPushButton, QTextBrowser, QVBoxLayout,
)

from yoda_core.sasa import compute_sasa as _core_compute_sasa
from yoda_core.structure import (
    analyze_structure,
    detect_non_covalent_interactions as _core_detect_interactions,
)
from ..workers import ComputeWorker, _structure_cache_key
from ._compat import resolve_app_attr


class StructureReportBuilder:
    """Formats biophysical HTML reports and manages the async Structure Report dialog."""

    def __init__(self, viewer):
        self.v = viewer

    @staticmethod
    def format_structure_report_html(
        atoms: list[dict],
        bonds: list,
        parse_report=None,
        load_info: dict | None = None,
        sasa_info: dict | None = None,
        interactions: dict | None = None,
    ) -> str:
        detect_fn = resolve_app_attr("detect_non_covalent_interactions", _core_detect_interactions)
        sasa_fn = resolve_app_attr("compute_sasa", _core_compute_sasa)
        inter_val = interactions if interactions is not None else detect_fn(atoms)
        sasa_val = sasa_info if sasa_info is not None else sasa_fn(atoms)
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
        v = self.v
        sasa_info = v.get_cached_sasa(v.atoms)
        inter_info = v.get_cached_interactions(v.atoms)
        return self.format_structure_report_html(
            v.atoms,
            v.bonds,
            parse_report=v.last_parse_report,
            load_info=v.last_load_info,
            sasa_info=sasa_info,
            interactions=inter_info,
        )

    def build_structure_report_csv_rows(self) -> list[list[str]]:
        v = self.v
        sasa_info = v.get_cached_sasa(v.atoms)
        inter_info = v.get_cached_interactions(v.atoms)
        info = analyze_structure(v.atoms, v.bonds, interactions=inter_info, sasa=sasa_info)
        rows = [
            ["Metric", "Value"],
            ["Label", (v.last_load_info or {}).get("label", "Structure")],
            ["Total Atoms", str(info["n_atoms"])],
            ["Covalent Bonds", str(info["n_bonds"])],
            ["Chains", ",".join(info["chains"])],
            ["Radius of Gyration (A)", f"{info['radius_of_gyration']:.3f}"],
            ["Mean B-Factor", f"{info['mean_bfactor']:.2f}"],
            ["Helix Residues", str(info["ss_counts"]["H"])],
            ["Sheet Residues", str(info["ss_counts"]["E"])],
            ["Coil Residues", str(info["ss_counts"]["C"])],
            ["Total SASA (A^2)", f"{sasa_info['total_sasa']:.2f}"],
            ["Polar SASA (A^2)", f"{sasa_info['polar_sasa']:.2f}"],
            ["Apolar SASA (A^2)", f"{sasa_info['apolar_sasa']:.2f}"],
            ["Disulfide Bridges", str(len(inter_info.get("disulfide_bridges", [])))],
            ["Salt Bridges", str(len(inter_info.get("salt_bridges", [])))],
            ["Hydrogen Bonds", str(len(inter_info.get("hydrogen_bonds", [])))],
        ]
        return rows

    def export_report_html(self, html_text: str, path: str | None = None) -> bool:
        v = self.v
        if not path:
            path, _ = QFileDialog.getSaveFileName(v, v.t('btn_export_html'), "structure_report.html", "HTML (*.html)")
        if not path:
            return False
        try:
            doc = f"<!DOCTYPE html><html><head><meta charset='utf-8'><title>Yoda Studio Report</title></head><body style='background:#0d1117;color:#e2e8f0;font-family:sans-serif;padding:20px;'>{html_text}</body></html>"
            with open(path, "w", encoding="utf-8") as f:
                f.write(doc)
            return True
        except OSError as exc:
            QMessageBox.critical(v, v.t('dlg_error'), str(exc))
            return False

    def export_report_csv(self, path: str | None = None) -> bool:
        v = self.v
        if not path:
            path, _ = QFileDialog.getSaveFileName(v, v.t('btn_export_csv'), "structure_report.csv", "CSV (*.csv)")
        if not path:
            return False
        try:
            rows = self.build_structure_report_csv_rows()
            with open(path, "w", encoding="utf-8", newline="") as f:
                csv.writer(f).writerows(rows)
            return True
        except OSError as exc:
            QMessageBox.critical(v, v.t('dlg_error'), str(exc))
            return False

    def export_report_pdf(self, html_text: str, path: str | None = None) -> bool:
        v = self.v
        if not path:
            path, _ = QFileDialog.getSaveFileName(v, v.t('btn_export_pdf'), "structure_report.pdf", "PDF (*.pdf)")
        if not path:
            return False
        try:
            # Verify destination is writable before invoking QPrinter
            with open(path, "wb"):
                pass
            printer = QPrinter(QPrinter.PrinterMode.HighResolution)
            printer.setOutputFormat(QPrinter.OutputFormat.PdfFormat)
            printer.setOutputFileName(path)
            doc = QTextDocument()
            doc.setHtml(html_text)
            doc.print_(printer)
            return True
        except OSError as exc:
            QMessageBox.critical(v, v.t('dlg_error'), str(exc))
            return False

    def show_structure_report(self, async_report: bool = False):
        v = self.v
        if not v.atoms:
            QMessageBox.warning(v, v.t('dlg_error'), v.t('status_empty'))
            return
        job_gen, token = v._next_generation('report')

        dlg = QDialog(v)
        dlg.setWindowTitle(v.t('struct_report_title'))
        dlg.resize(740, 620)
        lay = QVBoxLayout(dlg)
        browser = QTextBrowser(dlg)
        lay.addWidget(browser, 1)
        btn_row = QHBoxLayout()
        btn_html = QPushButton(v.t('btn_export_html'), dlg)
        btn_html.clicked.connect(lambda: self.export_report_html(browser.toHtml()))
        btn_csv = QPushButton(v.t('btn_export_csv'), dlg)
        btn_csv.clicked.connect(lambda: self.export_report_csv())
        btn_pdf = QPushButton(v.t('btn_export_pdf'), dlg)
        btn_pdf.clicked.connect(lambda: self.export_report_pdf(browser.toHtml()))
        btn_row.addWidget(btn_html)
        btn_row.addWidget(btn_csv)
        btn_row.addWidget(btn_pdf)
        btn_row.addStretch()
        btn_2d = QPushButton(v.t('btn_interaction_2d'), dlg)
        btn_2d.clicked.connect(v.show_interaction_diagram)
        btn_row.addWidget(btn_2d)
        lay.addLayout(btn_row)
        dlg.btn_export_html = btn_html
        dlg.btn_export_csv = btn_csv
        dlg.btn_export_pdf = btn_pdf
        v._last_report_dialog = dlg

        if not async_report:
            browser.setHtml(self.build_structure_report_html())
            v._finish_task_token('report', job_gen)
            dlg.show()
            return

        browser.setHtml(f"<p style='color:#94a3b8; padding:16px;'>⏳ {_html.escape(v.t('status_computing_report'))}</p>")
        dlg.show()
        v._set_busy_ui(v.t('status_computing_report'))

        atoms_snap = [dict(a) for a in v.atoms]
        bonds_snap = list(v.bonds)
        parse_rep_snap = v.last_parse_report
        load_info_snap = dict(v.last_load_info) if v.last_load_info else None
        cache_key = _structure_cache_key(atoms_snap)
        cached_sasa = v._sasa_cache.get(cache_key)
        cached_inter = v._interactions_cache.get(cache_key)
        sasa_fn = resolve_app_attr("compute_sasa", _core_compute_sasa)
        detect_fn = resolve_app_attr("detect_non_covalent_interactions", _core_detect_interactions)

        def _compute_report():
            sasa_val = cached_sasa if cached_sasa is not None else sasa_fn(atoms_snap)
            token.check()
            inter_val = cached_inter if cached_inter is not None else detect_fn(atoms_snap)
            token.check()
            html_out = StructureReportBuilder.format_structure_report_html(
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
        v._inflight_signals.add(sig)

        def _on_ok(g, payload):
            if g != v._report_gen or token.is_cancelled():
                return
            html_out, sasa_val, inter_val = payload
            v._sasa_cache[cache_key] = sasa_val
            v._interactions_cache[cache_key] = inter_val
            while len(v._sasa_cache) > v._cache_max_entries:
                v._sasa_cache.popitem(last=False)
            while len(v._interactions_cache) > v._cache_max_entries:
                v._interactions_cache.popitem(last=False)
            try:
                browser.setHtml(html_out)
            except RuntimeError:
                pass

        def _on_err(g, err_msg):
            if g != v._report_gen or token.is_cancelled():
                return
            try:
                browser.setHtml(f"<p style='color:#f87171;'>{_html.escape(err_msg)}</p>")
            except RuntimeError:
                pass

        def _on_done(g):
            v._inflight_signals.discard(sig)
            v._finish_task_token('report', g)

        sig.result_ready.connect(_on_ok)
        sig.error.connect(_on_err)
        sig.finished.connect(_on_done)
        v.thread_pool.start(worker)
