"""Bidirectional 1D Sequence-Structure Inspector widgets."""
from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox, QFrame, QGroupBox, QHBoxLayout, QLabel, QScrollArea, QTabBar,
    QVBoxLayout, QWidget,
)

from yoda_core.structure import extract_chain_residues
from ..i18n import TRANSLATIONS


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


