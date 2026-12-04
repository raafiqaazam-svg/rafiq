#!/usr/bin/env python3
"""
AzDebye  -  desktop program (VESTA-style window) around debye_callaway_tool.py

  1. Open an input file (Excel / CSV, or drop it on the window)  -> the data check appears, the fit runs.
  2. Graph 1 / Graph 2 are LIVE graphs: the "Style editor" panel on the right changes colours, lines, fonts,
     axes, legend, themes ... and the graph redraws at once. Zoom / pan / save with the toolbar above each graph.
  3. File > Save results exports the Excel workbook and the images (with your style).

Needs:  pip install PySide6 numpy pandas scipy matplotlib openpyxl xlsxwriter
Keep debye_callaway_gui.py and debye_callaway_tool.py in the same folder.
"""
import os
import sys
import json
import shutil
import tempfile
import traceback

os.environ.setdefault("QT_API", "pyside6")
from PySide6.QtCore import Qt, QThread, Signal, QTimer
from PySide6.QtGui import QAction, QColor
from PySide6.QtWidgets import (QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout, QLabel, QPushButton, QFileDialog,
                               QComboBox, QSpinBox, QDoubleSpinBox, QCheckBox, QTabWidget, QTableWidget, QTableWidgetItem,
                               QPlainTextEdit, QGroupBox, QFormLayout, QProgressBar, QMessageBox, QScrollArea, QLineEdit,
                               QSplitter, QHeaderView, QDockWidget, QColorDialog, QGridLayout, QDialog, QDialogButtonBox)
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as Canvas, NavigationToolbar2QT as Toolbar
from matplotlib.figure import Figure

import debye_callaway_tool as T
import dc_import


# ============================================================================ helpers
class Worker(QThread):
    line = Signal(str)
    done = Signal(object)
    failed = Signal(str)

    def __init__(self, inp, out, so, mo, po, meta=None):
        super().__init__()
        self.inp, self.out, self.so, self.mo, self.po, self.meta = inp, out, so, mo, po, meta

    def run(self):
        try:
            res = T.run_pipeline(self.inp, self.out, self.so, self.mo, log=lambda *a: self.line.emit(" ".join(str(x) for x in a)), param_over=self.po, meta=self.meta)
            self.done.emit(res)
        except Exception as e:
            self.failed.emit(f"{e}\n\n{traceback.format_exc()}")


class ColorButton(QPushButton):
    changed = Signal(str)

    def __init__(self, color="#1f77b4"):
        super().__init__()
        self.setFixedWidth(64)
        self.set_color(color, emit=False)
        self.clicked.connect(self.pick)

    def set_color(self, color, emit=True):
        self.color = str(color)
        fg = "#000" if QColor(self.color).lightness() > 128 else "#fff"
        self.setStyleSheet(f"background:{self.color}; color:{fg}; border:1px solid #555;")
        self.setText(self.color)
        if emit:
            self.changed.emit(self.color)

    def pick(self):
        c = QColorDialog.getColor(QColor(self.color), self, "Choose colour")
        if c.isValid():
            self.set_color(c.name())


class GraphPanel(QWidget):
    def __init__(self):
        super().__init__()
        self.fig = Figure(figsize=(6, 4), dpi=100)
        self.canvas = Canvas(self.fig)
        self.bar = Toolbar(self.canvas, self)
        self.top = QHBoxLayout()
        lay = QVBoxLayout(self)
        lay.addLayout(self.top)
        lay.addWidget(self.bar)
        lay.addWidget(self.canvas, 1)


# ============================================================================ style editor
class StyleEditor(QWidget):
    """All graph options. Holds the style dict (same keys as debye_callaway_tool.DEFAULT_STYLE) and emits `changed`."""
    changed = Signal()

    def __init__(self):
        super().__init__()
        self.style = T.make_style("Classic")
        self.reg = {}                      # key -> (kind, widget) for refresh
        self.layer_checks = {}
        self.sample_box = QGridLayout()
        self.tabs = QTabWidget()
        lay = QVBoxLayout(self)
        lay.addWidget(self.tabs)
        self._theme_tab(); self._text_tab(); self._g1_tab(); self._g2_tab(); self._color_tab(); self._export_tab()

    # ---- generic bound widgets
    def _set(self, key, v):
        self.style[key] = v
        self.changed.emit()

    def spin(self, key, lo, hi, step=0.1, dec=1):
        w = QDoubleSpinBox(); w.setRange(lo, hi); w.setSingleStep(step); w.setDecimals(dec); w.setValue(float(self.style[key]))
        w.valueChanged.connect(lambda v: self._set(key, v)); self.reg[key] = ("spin", w); return w

    def check(self, key, text):
        w = QCheckBox(text); w.setChecked(bool(self.style[key]))
        w.toggled.connect(lambda v: self._set(key, bool(v))); self.reg[key] = ("check", w); return w

    def combo(self, key, items, editable=False):
        w = QComboBox(); w.setEditable(editable); w.addItems(items); w.setCurrentText(str(self.style[key]))
        w.currentTextChanged.connect(lambda v: self._set(key, v)); self.reg[key] = ("combo", w); return w

    def text(self, key):
        w = QLineEdit(str(self.style[key] or ""))
        w.editingFinished.connect(lambda: self._set(key, w.text())); self.reg[key] = ("text", w); return w

    def num(self, key, hint="auto"):
        v = self.style[key]
        w = QLineEdit("" if v is None else str(v)); w.setPlaceholderText(hint); w.setMaximumWidth(80)

        def done():
            t = w.text().strip()
            try:
                self._set(key, float(t) if t else None)
            except ValueError:
                w.setText("")
                self._set(key, None)
        w.editingFinished.connect(done); self.reg[key] = ("num", w); return w

    def color(self, key, sub=None):
        cur = self.style[key] if sub is None else self.style[key].get(sub, "#888888")
        w = ColorButton(cur)

        def setc(c):
            if sub is None:
                self.style[key] = c
            else:
                self.style[key][sub] = c
            self.changed.emit()
        w.changed.connect(setc); self.reg[(key, sub)] = ("color", w); return w

    def refresh(self):
        """After a preset / loaded style: push the style values into the widgets without triggering redraw loops."""
        for k, (kind, w) in self.reg.items():
            w.blockSignals(True)
            if kind == "color":
                key, sub = k
                w.set_color(self.style[key] if sub is None else self.style[key].get(sub, "#888888"), emit=False)
            else:
                v = self.style[k]
                if kind == "spin":
                    w.setValue(float(v))
                elif kind == "check":
                    w.setChecked(bool(v))
                elif kind == "combo":
                    w.setCurrentText(str(v))
                elif kind == "text":
                    w.setText(str(v or ""))
                elif kind == "num":
                    w.setText("" if v is None else str(v))
            w.blockSignals(False)
        for m, cb in self.layer_checks.items():
            cb.blockSignals(True); cb.setChecked(m not in self.style["hide_layers"]); cb.blockSignals(False)

    @staticmethod
    def _form(parent_tabs, title):
        w = QWidget(); f = QFormLayout(w)
        sc = QScrollArea(); sc.setWidget(w); sc.setWidgetResizable(True)
        parent_tabs.addTab(sc, title)
        return f

    # ---- tabs
    def _theme_tab(self):
        f = self._form(self.tabs, "Theme")
        self.preset = QComboBox(); self.preset.addItems(list(T.STYLE_PRESETS))
        self.preset.activated.connect(self.apply_preset)
        f.addRow("Theme preset", self.preset)
        f.addRow(self.check("grid", "Grid lines"))
        f.addRow("Grid strength", self.spin("grid_alpha", 0.0, 1.0, 0.05, 2))
        f.addRow(self.check("box", "Full box (all four sides)"))
        f.addRow("Tick direction", self.combo("tick_dir", ["out", "in"]))
        f.addRow("Background", self.color("bg"))
        f.addRow("Text / axes colour", self.color("fg"))
        f.addRow("Saved image DPI", self.spin("dpi", 50, 1200, 10, 0))
        bs = QPushButton("Save style to file..."); bl = QPushButton("Load style from file...")
        bs.clicked.connect(self.save_style); bl.clicked.connect(self.load_style)
        f.addRow(bs); f.addRow(bl)
        f.addRow(QLabel("A theme resets colours, fonts and line settings;\nchange single items afterwards."))

    def _text_tab(self):
        f = self._form(self.tabs, "Text")
        f.addRow("Font", self.combo("font", ["DejaVu Sans", "DejaVu Serif", "Arial", "Times New Roman", "Calibri", "Helvetica", "Verdana", "Cambria"], True))
        for k, lab in (("fs_label", "Axis label size"), ("fs_tick", "Tick label size"), ("fs_legend", "Legend size"), ("fs_title", "Title size"), ("fs_annot", "Annotation size")):
            f.addRow(lab, self.spin(k, 5, 30, 0.5, 1))
        f.addRow(QLabel("Graph 1"))
        f.addRow("Title", self.text("g1_title")); f.addRow("X label", self.text("g1_xlabel")); f.addRow("Y label", self.text("g1_ylabel"))
        f.addRow(QLabel("Graph 2  (empty title = automatic)"))
        f.addRow("Title", self.text("g2_title")); f.addRow("X label", self.text("g2_xlabel")); f.addRow("Y label", self.text("g2_ylabel")); f.addRow("Right axis label", self.text("g2_y2label"))
        f.addRow(QLabel("Labels accept LaTeX like $\\kappa_L$."))

    def _g1_tab(self):
        f = self._form(self.tabs, "Graph 1")
        f.addRow("Measured line width", self.spin("g1_meas_lw", 0.3, 8, 0.2))
        f.addRow("Model line width", self.spin("g1_model_lw", 0.3, 8, 0.2))
        f.addRow("Marker size", self.spin("g1_ms", 0, 20, 0.5))
        f.addRow(self.check("g1_dashed", "Model line dashed"))
        f.addRow(self.check("g1_markers", "Show markers on the model"))
        f.addRow(self.check("g1_resid", "Residuals panel (model - measured, %)"))
        f.addRow(self.check("g1_r2", "Show R2 in legend"))
        f.addRow("Legend", self.combo("g1_legend", T.LEGEND_LOCS)); f.addRow(self.check("g1_legend_frame", "Legend frame"))
        for k, lab in (("g1_xmin", "X min"), ("g1_xmax", "X max"), ("g1_ymin", "Y min"), ("g1_ymax", "Y max")):
            f.addRow(lab, self.num(k))
        f.addRow("Figure width / height (in)", self._pair("g1_w", "g1_h"))

    def _g2_tab(self):
        f = self._form(self.tabs, "Graph 2")
        f.addRow("Layer line width", self.spin("g2_line_lw", 0.3, 8, 0.2))
        f.addRow(self.check("g2_fill", "Fill colour under each layer"))
        f.addRow("Fill opacity", self.spin("g2_fill_alpha", 0.05, 1.0, 0.05, 2))
        f.addRow("Fill paleness", self.spin("g2_fill_mix", 0.0, 0.95, 0.05, 2))
        f.addRow(self.check("g2_cum", "Cumulative-% line (right axis)"))
        f.addRow("Cumulative colour", self.color("g2_cum_color"))
        f.addRow("Cumulative line width", self.spin("g2_cum_lw", 0.3, 6, 0.2))
        f.addRow("Star size", self.spin("g2_star", 0, 25, 1))
        f.addRow(self.check("g2_marks", "50 % / 90 % frequency marks"))
        f.addRow(self.check("g2_cross", "B = PD crossover line"))
        f.addRow(self.check("g2_inactive", "List switched-OFF mechanisms in legend"))
        f.addRow("Legend", self.combo("g2_legend", T.LEGEND_LOCS)); f.addRow(self.check("g2_legend_frame", "Legend frame"))
        for k, lab in (("g2_xmin", "X min"), ("g2_xmax", "X max"), ("g2_ymax", "Y max")):
            f.addRow(lab, self.num(k))
        f.addRow("Figure width / height (in)", self._pair("g2_w", "g2_h"))

    def _pair(self, a, b):
        w = QWidget(); h = QHBoxLayout(w); h.setContentsMargins(0, 0, 0, 0)
        h.addWidget(self.spin(a, 2, 20, 0.2)); h.addWidget(self.spin(b, 2, 20, 0.2))
        return w

    def _color_tab(self):
        w = QWidget(); v = QVBoxLayout(w)
        g = QGroupBox("Mechanism colours (Graph 2)  -  tick = show this layer"); gl = QGridLayout(g)
        for i, m in enumerate(T.MECHS):
            cb = QCheckBox(f"{m}  {T.MECH_NAMES[m]}"); cb.setChecked(True)
            cb.toggled.connect(lambda on, mm=m: self._toggle_layer(mm, on))
            self.layer_checks[m] = cb
            gl.addWidget(cb, i, 0); gl.addWidget(self.color("mech_colors", m), i, 1)
        v.addWidget(g)
        self.sample_group = QGroupBox("Sample colours (Graph 1)"); self.sample_group.setLayout(self.sample_box)
        v.addWidget(self.sample_group)
        v.addStretch(1)
        sc = QScrollArea(); sc.setWidget(w); sc.setWidgetResizable(True)
        self.tabs.addTab(sc, "Colours")

    def _toggle_layer(self, m, on):
        h = self.style["hide_layers"]
        if on and m in h:
            h.remove(m)
        if not on and m not in h:
            h.append(m)
        self.changed.emit()

    def set_samples(self, names):
        while self.sample_box.count():
            it = self.sample_box.takeAt(0)
            if it.widget():
                it.widget().deleteLater()
        for k in [k for k in self.reg if isinstance(k, tuple) and k[0] == "sample_colors"]:
            self.reg.pop(k)
        for i, n in enumerate(names):
            default = self.style["palette"][i % len(self.style["palette"])]
            self.style["sample_colors"].setdefault(n, default)
            self.sample_box.addWidget(QLabel(n), i, 0)
            self.sample_box.addWidget(self.color("sample_colors", n), i, 1)

    def _export_tab(self):
        w = QWidget(); v = QVBoxLayout(w)
        for key, text in (("g1", "Save Graph 1 as image..."), ("g2", "Save Graph 2 (selected sample) as image...")):
            b = QPushButton(text); b.clicked.connect(lambda _, k=key: self.export_request(k)); v.addWidget(b)
        b = QPushButton("Copy visible graph to clipboard"); b.clicked.connect(lambda: self.export_request("clip")); v.addWidget(b)
        v.addWidget(QLabel("PNG, SVG, PDF, TIFF and EPS are supported (choose the\nfile type in the save window). Size and DPI come from the\nTheme / Graph tabs."))
        v.addStretch(1)
        self.tabs.addTab(w, "Export")

    export_request = None   # set by the main window

    # ---- presets / files
    def apply_preset(self, *_):
        names = list(self.style["sample_colors"])
        self.style = T.make_style(self.preset.currentText())
        for i, n in enumerate(names):
            self.style["sample_colors"][n] = self.style["palette"][i % len(self.style["palette"])]
        self.refresh()
        self.set_samples(names)
        self.changed.emit()

    def save_style(self):
        p, _ = QFileDialog.getSaveFileName(self, "Save style", "graph_style.json", "JSON (*.json)")
        if p:
            with open(p, "w", encoding="utf-8") as fh:
                json.dump(self.style, fh, indent=1)

    def load_style(self):
        p, _ = QFileDialog.getOpenFileName(self, "Load style", "", "JSON (*.json)")
        if not p:
            return
        try:
            with open(p, encoding="utf-8") as fh:
                loaded = json.load(fh)
            names = list(self.style["sample_colors"])
            self.style = T.make_style(loaded.get("preset", "Classic"), **loaded)
            self.refresh(); self.set_samples(names); self.changed.emit()
        except Exception as e:
            QMessageBox.warning(self, "Style file", f"Cannot read this style file: {e}")



FILE_FILTER = "Data files (*.xlsx *.xlsm *.xls *.ods *.csv *.tsv *.txt *.dat);;All files (*)"


class ImportDialog(QDialog):
    """Shows what the importer understood and asks ONLY for the material data it cannot read from the file."""
    FIELDS = [("Formula", "Formula *", "e.g. Pb0.98Na0.02Te"), ("Density_gcm3", "Density (g/cm3) *", "e.g. 8.1"),
              ("vL_ms", "vL (m/s)", "optional"), ("vT_ms", "vT (m/s)", "optional"), ("L_um", "Grain size (um)", "optional")]

    def __init__(self, parent, result, missing):
        super().__init__(parent)
        self.setWindowTitle("Import - what the program understood")
        self.resize(900, 620)
        self.result, self.missing = result, missing
        lay = QVBoxLayout(self)
        tabs = QTabWidget()
        rep = QPlainTextEdit(); rep.setReadOnly(True)
        txt = ["READ AUTOMATICALLY:"] + ["  " + r for r in result.report]
        if result.assumed:
            txt += ["", "ASSUMED (please check):"] + ["  " + a for a in result.assumed]
        if result.warnings:
            txt += ["", "WARNINGS:"] + ["  " + w for w in result.warnings]
        rep.setPlainText("\n".join(txt))
        tabs.addTab(rep, "What was understood")
        prev = QTableWidget(); Main.fill_table(prev, result.frame[[c for c in dc_import.TIDY_COLS if result.frame[c].notna().any()]])
        tabs.addTab(prev, "Arranged data")
        lay.addWidget(tabs, 1)
        box = QGroupBox("Material information the file does not contain (* = required)")
        bl = QVBoxLayout(box)
        bl.addWidget(QLabel("The measured data are arranged. Fill in the material once - the formula decides which atoms scatter phonons, "
                            "the density gives the cell volume. Sound velocities and grain size are optional (defaults and warnings are used if empty)."))
        self.tb = QTableWidget(len(result.samples), 1 + len(self.FIELDS))
        self.tb.setHorizontalHeaderLabels(["Sample"] + [f[1] for f in self.FIELDS])
        for i, nm in enumerate(result.samples):
            it = QTableWidgetItem(nm); it.setFlags(Qt.ItemIsEnabled); self.tb.setItem(i, 0, it)
            g = result.frame[result.frame["Sample"] == nm]
            for j, (k, _lab, hint) in enumerate(self.FIELDS):
                v = g[k].dropna().iloc[0] if (k in g.columns and g[k].notna().any()) else ""
                cell = QTableWidgetItem(str(v)); cell.setToolTip(hint); self.tb.setItem(i, 1 + j, cell)
        self.tb.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        bl.addWidget(self.tb)
        row = QHBoxLayout()
        b = QPushButton("Copy first row to all samples"); b.clicked.connect(self.copy_down); row.addWidget(b); row.addStretch(1)
        bl.addLayout(row)
        lay.addWidget(box)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self.check); bb.rejected.connect(self.reject)
        lay.addWidget(bb)

    def copy_down(self):
        for i in range(1, self.tb.rowCount()):
            for j in range(1, self.tb.columnCount()):
                src = self.tb.item(0, j)
                self.tb.setItem(i, j, QTableWidgetItem(src.text() if src else ""))

    def values(self):
        out = {}
        for i in range(self.tb.rowCount()):
            d = {}
            for j, (k, _l, _h) in enumerate(self.FIELDS):
                t = self.tb.item(i, 1 + j).text().strip() if self.tb.item(i, 1 + j) else ""
                if t:
                    d[k] = t if k == "Formula" else t
            out[self.tb.item(i, 0).text()] = d
        return out

    def check(self):
        v = self.values()
        for nm, d in v.items():
            try:
                for k in ("Density_gcm3", "vL_ms", "vT_ms", "L_um"):
                    if k in d:
                        d[k] = float(d[k])
            except ValueError:
                QMessageBox.warning(self, "Number expected", f"Sample '{nm}': density, velocities and grain size must be numbers.")
                return
            if not d.get("Formula") or not d.get("Density_gcm3"):
                QMessageBox.warning(self, "Missing", f"Sample '{nm}': formula and density are required.")
                return
            try:
                T.parse_formula(d["Formula"])
            except Exception as e:
                QMessageBox.warning(self, "Formula", f"Sample '{nm}': {e}")
                return
        self.meta = v
        self.accept()



# ============================================================================ slider explorer
import math
import numpy as np
from PySide6.QtWidgets import QSlider

# mechanism -> [(E key, label, low, high, scale)]
SLIDER_DEFS = {
    "N":   [("NP", "N-process strength", 1e-32, 1e-18, "log")],
    "U":   [("Um", "Umklapp strength", 1e-24, 1e-15, "log")],
    "B":   [("L_um", "Grain size L (um)", 0.01, 1000.0, "log")],
    "PD":  [("Gamma", "Point-defect Gamma", 1e-5, 1.0, "log")],
    "EP":  [("Ceph", "Electron-phonon strength", 1e-46, 1e-30, "log")],
    "NI":  [("Anano", "Inclusion strength", 1e-56, 1e-40, "log"), ("f_incl", "Inclusion fraction", 1e-4, 0.3, "log"),
            ("r_incl_nm", "Inclusion radius (nm)", 0.5, 2000.0, "log")],
    "VAC": [("s2", "Vacancy strength s2", 0.0, 2.0, "lin"), ("fvac", "Vacancy fraction", 1e-5, 0.2, "log")],
    "DC":  [("ND_cm2", "Dislocation density (cm-2)", 1e6, 1e13, "log")],
    "DS":  [("A", "Strain strength A", 0.0, 10.0, "lin"), ("BD_nm", "Burgers vector (nm)", 0.05, 2.0, "lin"),
            ("gamma_G", "Gruneisen parameter", 0.1, 5.0, "lin")],
    "SF":  [("A_SF", "Fault reflection A_SF", 0.0, 1.0, "lin"), ("d_SF_nm", "Fault spacing (nm)", 1.0, 2000.0, "log")],
    "RES": [("CR", "Resonance strength", 1e5, 1e13, "log"), ("nu0_THz", "Resonance frequency (THz)", 0.1, 10.0, "lin")],
    "FP":  [("B4", "Four-phonon strength", 1e-26, 1e-17, "log")],
}


class ExplorePanel(QWidget):
    """Move a parameter -> the kappa_L(T) curve and R2 update at once. Starts from the fitted values."""
    N_STEPS = 1000

    def __init__(self, get_style):
        super().__init__()
        self.get_style = get_style
        self.R = None
        self.E0 = None
        self.rows = {}           # key -> (slider, edit, lo, hi, scale)
        self.mech_cb = {}
        self.fig = Figure(figsize=(6, 4), dpi=100)
        self.canvas = Canvas(self.fig)
        self.bar = Toolbar(self.canvas, self)
        lay = QHBoxLayout(self)
        left = QVBoxLayout()
        top = QHBoxLayout()
        top.addWidget(QLabel("Sample:"))
        self.combo = QComboBox(); self.combo.currentTextChanged.connect(self._pick)
        top.addWidget(self.combo, 1)
        left.addLayout(top)
        self.box = QWidget(); self.form = QVBoxLayout(self.box)
        sc = QScrollArea(); sc.setWidget(self.box); sc.setWidgetResizable(True); sc.setMinimumWidth(430)
        left.addWidget(sc, 1)
        self.r2 = QLabel(""); self.r2.setStyleSheet("font-weight:bold;")
        left.addWidget(self.r2)
        row = QHBoxLayout()
        b1 = QPushButton("Reset to fitted values"); b1.clicked.connect(self.reset)
        b2 = QPushButton("Copy values"); b2.clicked.connect(self.copy_values)
        row.addWidget(b1); row.addWidget(b2)
        left.addLayout(row)
        lay.addLayout(left)
        right = QVBoxLayout(); right.addWidget(self.bar); right.addWidget(self.canvas, 1)
        lay.addLayout(right, 1)
        self.results = []

    # ---- data
    def set_results(self, results):
        self.results = results
        self.combo.blockSignals(True); self.combo.clear(); self.combo.addItems([R["name"] for R in results]); self.combo.blockSignals(False)
        if results:
            self._pick(results[0]["name"])

    def _pick(self, name):
        for R in self.results:
            if R["name"] == name:
                self.R = R
                self.E0 = dict(R["E"])
                self.E = dict(R["E"])
                self.active = list(R["active"])
                self._build()
                self.update_plot()
                return

    def _build(self):
        while self.form.count():
            it = self.form.takeAt(0)
            if it.widget():
                it.widget().deleteLater()
        self.rows, self.mech_cb = {}, {}
        for m in T.MECHS:
            if m not in self.R["active"]:
                continue
            g = QGroupBox(f"{m}  {T.MECH_NAMES[m]}")
            g.setCheckable(True); g.setChecked(True)
            g.toggled.connect(lambda on, mm=m: self._toggle(mm, on))
            self.mech_cb[m] = g
            gl = QGridLayout(g)
            r = 0
            for key, lab, lo, hi, sc in SLIDER_DEFS.get(m, []):
                if key in self.rows or self.E0.get(key) is None:
                    continue
                try:
                    v0 = float(self.E0[key])
                except (TypeError, ValueError):
                    continue
                if v0 > 0 or sc != "log":
                    lo, hi = (min(lo, v0), max(hi, v0))
                sl = QSlider(Qt.Horizontal); sl.setRange(0, self.N_STEPS)
                ed = QLineEdit(); ed.setMaximumWidth(90)
                self.rows[key] = (sl, ed, lo, hi, sc)
                self._set_widgets(key, v0)
                sl.valueChanged.connect(lambda pos, k=key: self._moved(k, pos))
                ed.editingFinished.connect(lambda k=key: self._typed(k))
                gl.addWidget(QLabel(lab), r, 0, 1, 2)
                gl.addWidget(sl, r + 1, 0)
                gl.addWidget(ed, r + 1, 1)
                r += 2
            if r == 0:
                gl.addWidget(QLabel("(no adjustable inputs)"), 0, 0)
            self.form.addWidget(g)
        self.form.addStretch(1)

    # ---- slider <-> value
    def _pos_to_val(self, key, pos):
        _s, _e, lo, hi, sc = self.rows[key]
        f = pos / self.N_STEPS
        return 10 ** (math.log10(lo) + f * (math.log10(hi) - math.log10(lo))) if sc == "log" else lo + f * (hi - lo)

    def _val_to_pos(self, key, v):
        _s, _e, lo, hi, sc = self.rows[key]
        if sc == "log":
            f = (math.log10(max(v, lo)) - math.log10(lo)) / (math.log10(hi) - math.log10(lo))
        else:
            f = (v - lo) / (hi - lo)
        return int(round(min(max(f, 0.0), 1.0) * self.N_STEPS))

    def _set_widgets(self, key, v):
        sl, ed, *_ = self.rows[key]
        sl.blockSignals(True); sl.setValue(self._val_to_pos(key, v)); sl.blockSignals(False)
        ed.setText(f"{v:.4g}")

    def _moved(self, key, pos):
        v = self._pos_to_val(key, pos)
        self.rows[key][1].setText(f"{v:.4g}")
        self._apply(key, v)

    def _typed(self, key):
        try:
            v = float(self.rows[key][1].text())
        except ValueError:
            return
        self._set_widgets(key, v)
        self._apply(key, v)

    def _apply(self, key, v):
        self.E[key] = v
        if key in ("f_incl", "rho_matrix", "rho_incl") or key == "rho_c":
            pass
        self.update_plot()

    def _toggle(self, m, on):
        if on and m not in self.active:
            self.active.append(m)
        if not on and m in self.active:
            self.active.remove(m)
        self.update_plot()

    def reset(self):
        self.E = dict(self.E0)
        self.active = list(self.R["active"])
        for k in self.rows:
            self._set_widgets(k, float(self.E0[k]))
        for m, g in self.mech_cb.items():
            g.blockSignals(True); g.setChecked(True); g.blockSignals(False)
        self.update_plot()

    def copy_values(self):
        txt = "\n".join(f"{k} = {float(self.E[k]):.6g}" for k in self.rows) + "\nactive: " + "+".join(self.active)
        QApplication.clipboard().setText(txt)

    # ---- plot
    def update_plot(self):
        if self.R is None:
            return
        R, st = self.R, self.get_style()
        try:
            Tg = R["Tg"]
            k_live = T.kappa_T(self.E, Tg, self.active)
            k_live_exp = T.kappa_T(self.E, R["Texp"], self.active)
        except Exception as e:
            self.r2.setText(f"Model cannot be evaluated: {e}")
            return
        stt = T.fit_stats(R["kexp"], k_live_exp)
        self.r2.setText(f"Live model:  R2 = {stt['r2']:.4f}   RMSE = {stt['rmse']:.3g} W/mK     (fitted: R2 = {R['stats']['r2']:.4f})")
        import matplotlib as _m
        with _m.rc_context({"font.family": st["font"]}):
            self.fig.clear()
            self.fig.set_facecolor(st["bg"])
            ax = self.fig.add_subplot(111)
            ax.plot(R["Texp"], R["kexp"], "o", color=st["fg"], ms=6, label="Measured")
            ax.plot(R["Tg"], R["kfull"], "--", color="#888888", lw=1.3, label="Fitted model")
            c = st["palette"][0]
            ax.plot(Tg, k_live, "-", color=c, lw=2.2, label="Live (sliders)")
            ax.set_xlabel(st["g1_xlabel"], fontsize=st["fs_label"])
            ax.set_ylabel(st["g1_ylabel"], fontsize=st["fs_label"])
            ax.set_ylim(0, None)
            T._style_axes(ax, st)
            ax.legend(fontsize=st["fs_legend"], frameon=False, labelcolor=st["fg"])
            ax.set_title(f"{R['name']}  -  active: {'+'.join(self.active)}", fontsize=st["fs_title"])
            self.fig.tight_layout()
        self.canvas.draw_idle()


# ============================================================================ main window
class Main(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("AzDebye 1.6  -  Debye-Callaway lattice thermal conductivity")
        self.resize(1500, 860)
        self.inp = None
        self.meta = None
        self.result = None
        self.workdir = tempfile.mkdtemp(prefix="azdebye_")
        self.worker = None
        self.mech_boxes = {}
        self.extra = {}
        self.editor = StyleEditor()
        self.editor.export_request = self.export_graph
        self._timer = QTimer(self); self._timer.setSingleShot(True); self._timer.timeout.connect(self.redraw)
        self.editor.changed.connect(lambda: self._timer.start(80))
        self._menus()
        sp = QSplitter()
        sp.addWidget(self._left())
        sp.addWidget(self._right())
        sp.setStretchFactor(1, 1)
        sp.setSizes([430, 1050])
        self.setCentralWidget(sp)
        dock = QDockWidget("Style editor", self)
        dock.setWidget(self.editor)
        dock.setFeatures(QDockWidget.DockWidgetMovable | QDockWidget.DockWidgetFloatable | QDockWidget.DockWidgetClosable)
        dock.setMinimumWidth(330)
        self.addDockWidget(Qt.RightDockWidgetArea, dock)
        self.dock = dock
        self.setAcceptDrops(True)
        self.statusBar().showMessage("Open any Excel / CSV / text file with your measurements (or drop it on this window).")

    # ---- menus
    def _menus(self):
        m = self.menuBar().addMenu("&File")
        for text, fn in (("Open data file (any Excel / CSV / text)...", self.open_excel), ("Open folder of CSV files...", self.open_csv),
                         ("Create example input (Excel)...", self.make_xlsx), ("Save arranged data (clean Excel)...", self.save_tidy), (None, None),
                         ("Save results (Excel + images)...", self.save_results), ("Export graph data (CSV)...", self.export_csv), (None, None), ("Quit", self.close)):
            if text is None:
                m.addSeparator(); continue
            a = QAction(text, self); a.triggered.connect(fn); m.addAction(a)
        v = self.menuBar().addMenu("&View")
        a = QAction("Show / hide style editor", self); a.triggered.connect(lambda: self.dock.setVisible(not self.dock.isVisible())); v.addAction(a)
        s = self.menuBar().addMenu("&Style")
        for name in T.STYLE_PRESETS:
            a = QAction(f"Theme: {name}", self); a.triggered.connect(lambda _, n=name: self.quick_preset(n)); s.addAction(a)
        s.addSeparator()
        a = QAction("Save style...", self); a.triggered.connect(self.editor.save_style); s.addAction(a)
        a = QAction("Load style...", self); a.triggered.connect(self.editor.load_style); s.addAction(a)
        h = self.menuBar().addMenu("&Help")
        a = QAction("About / input format", self); a.triggered.connect(self.about); h.addAction(a)

    def quick_preset(self, name):
        self.editor.preset.setCurrentText(name)
        self.editor.apply_preset()

    # ---- left panel
    def _left(self):
        w = QWidget(); lay = QVBoxLayout(w)
        g = QGroupBox("1  Input"); gl = QVBoxLayout(g)
        self.path_lab = QLineEdit("(nothing loaded)"); self.path_lab.setReadOnly(True)
        b1, b2 = QPushButton("Open data file (any format)..."), QPushButton("Open folder of CSV...")
        b1.clicked.connect(self.open_excel); b2.clicked.connect(self.open_csv)
        r = QHBoxLayout(); r.addWidget(b1); r.addWidget(b2)
        gl.addWidget(self.path_lab); gl.addLayout(r)
        self.sample_lab = QLabel(""); self.sample_lab.setWordWrap(True); gl.addWidget(self.sample_lab)
        self.check_lab = QLabel(""); self.check_lab.setWordWrap(True); self.check_lab.setTextFormat(Qt.RichText); gl.addWidget(self.check_lab)
        self.auto_run = QCheckBox("Run automatically after opening a file"); self.auto_run.setChecked(True); gl.addWidget(self.auto_run)
        hint = QLabel("Any layout works: the program finds the header, units and samples by itself. Drag a file onto this window."); hint.setStyleSheet("color:#666;"); gl.addWidget(hint)
        lay.addWidget(g)

        g = QGroupBox("2  Phonon-scattering mechanisms"); fl = QFormLayout(g)
        for m in T.MECHS:
            cb = QComboBox(); cb.addItems(["Auto (from input file)", "Force ON", "Force OFF"])
            cb.setToolTip(f"{T.MECH_NAMES[m]}\nAuto = ON when its inputs exist.\nForce ON needs the inputs of section 4 (or the input file).")
            self.mech_boxes[m] = cb
            fl.addRow(f"{m}  {T.MECH_NAMES[m]}", cb)
        lay.addWidget(g)

        g = QGroupBox("3  Options"); fl = QFormLayout(g)
        self.lorenz = QComboBox(); self.lorenz.addItems(["SPB", "Kim", "fixed"])
        self.lorenz_fixed = QLineEdit(); self.lorenz_fixed.setPlaceholderText("e.g. 1.9  (only for 'fixed')")
        self.spT = QLineEdit(); self.spT.setPlaceholderText("blank = middle of data")
        self.seed = QSpinBox(); self.seed.setRange(0, 99999); self.seed.setValue(1)
        self.maxit = QSpinBox(); self.maxit.setRange(20, 5000); self.maxit.setValue(300)
        self.pop = QSpinBox(); self.pop.setRange(4, 100); self.pop.setValue(15)
        self.npts = QSpinBox(); self.npts.setRange(20, 300); self.npts.setValue(60)
        self.floor = QComboBox(); self.floor.addItems(["ON: model never below the minimum kappa", "OFF: allow kappa below the minimum"])
        self.floor.setToolTip("The Cahill / diffuson minimum kappa is computed from vL, vT and atoms per volume.\nIf your measured kappa_L is BELOW it, the model is pinned at the floor and R2 turns negative.\nThat usually means vL/vT are too high (e.g. calculated values) - switch the floor OFF to see the unconstrained fit.")
        self.kmin_model = QComboBox(); self.kmin_model.addItems(["glass (Cahill, 1.21)", "diffuson (0.76)"])
        fl.addRow("Lorenz number", self.lorenz); fl.addRow("Fixed L (1e-8)", self.lorenz_fixed); fl.addRow("Graph-2 temperature (K)", self.spT)
        fl.addRow("Minimum-kappa floor", self.floor); fl.addRow("Minimum-kappa model", self.kmin_model)
        fl.addRow("Optimiser seed", self.seed); fl.addRow("Optimiser generations", self.maxit); fl.addRow("Population factor", self.pop); fl.addRow("Model curve points", self.npts)
        lay.addWidget(g)

        g = QGroupBox("4  Extra inputs for mechanisms (optional, all samples)"); fl = QFormLayout(g)
        for key, lab, hint in (("f_incl", "NI  inclusion volume fraction", "e.g. 0.01"), ("r_incl_nm", "NI  inclusion radius (nm)", "e.g. 20"),
                               ("rho_matrix", "NI  matrix density (g/cm3)", "e.g. 8.2"), ("rho_incl", "NI  inclusion density (g/cm3)", "e.g. 6.5"),
                               ("f_vac", "VAC  vacancy fraction", "e.g. 0.002"), ("ND_cm2", "DC/DS  dislocation density (cm-2)", "e.g. 1e10"),
                               ("BD_nm", "DS  Burgers vector (nm)", "e.g. 0.45"), ("gamma_G", "DS  Gruneisen parameter", "e.g. 1.5"),
                               ("d_SF_nm", "SF  fault spacing (nm)", "e.g. 20"), ("nu0_THz", "RES  resonance frequency (THz)", "e.g. 1.0")):
            e = QLineEdit(); e.setPlaceholderText(hint); self.extra[key] = e; fl.addRow(lab, e)
        fl.addRow(QLabel("Filled values switch the mechanism ON automatically;\nits strength is fitted to your data."))
        lay.addWidget(g)

        self.run_btn = QPushButton("RUN  Debye-Callaway fit")
        self.run_btn.setStyleSheet("font-weight:bold; padding:8px; background:#1f77b4; color:white;")
        self.run_btn.clicked.connect(self.run)
        self.prog = QProgressBar(); self.prog.setRange(0, 1)
        lay.addWidget(self.run_btn); lay.addWidget(self.prog); lay.addStretch(1)
        sc = QScrollArea(); sc.setWidget(w); sc.setWidgetResizable(True); sc.setMinimumWidth(420)
        return sc

    # ---- right panel (live graphs)
    def _right(self):
        self.tabs = QTabWidget()
        self.g1 = GraphPanel()
        self.g2 = GraphPanel()
        self.g2.top.addWidget(QLabel("Sample:"))
        self.samp_combo = QComboBox(); self.samp_combo.currentTextChanged.connect(lambda _: self.redraw())
        self.g2.top.addWidget(self.samp_combo, 1)
        self.g3 = GraphPanel()
        self.unc_tab = QTableWidget()
        self.table = QTableWidget(); self.data_tab = QTableWidget()
        self.log = QPlainTextEdit(); self.log.setReadOnly(True)
        self.tabs.addTab(self.g1, "Graph 1: kappa_L model vs experiment")
        self.tabs.addTab(self.g2, "Graph 2: kappa_s(freq) + cumulative %")
        self.tabs.addTab(self.g3, "Compare samples")
        self.explore = ExplorePanel(lambda: self.editor.style)
        self.tabs.addTab(self.explore, "Explore (sliders)")
        self.tabs.addTab(self.table, "Fit results")
        self.tabs.addTab(self.unc_tab, "Parameters +/- error")
        self.tabs.addTab(self.data_tab, "Input data")
        self.tabs.addTab(self.log, "Log / notes")
        return self.tabs

    def redraw(self):
        if not self.result:
            return
        st = self.editor.style
        try:
            T.draw_overview(self.g1.fig, self.result["results"], st)
            self.g1.canvas.draw_idle()
            T.draw_compare(self.g3.fig, self.result["results"], st)
            self.g3.canvas.draw_idle()
            self.explore.update_plot()
            R = self.current_R()
            if R is not None:
                T.draw_spectral(self.g2.fig, R, st)
                self.g2.canvas.draw_idle()
        except Exception as e:
            self.statusBar().showMessage(f"Graph style problem: {e}")

    def current_R(self):
        name = self.samp_combo.currentText()
        for R in self.result["results"]:
            if R["name"] == name:
                return R
        return self.result["results"][0] if self.result else None

    # ---- input
    def open_excel(self):
        p, _ = QFileDialog.getOpenFileName(self, "Open data file", "", FILE_FILTER)
        if p:
            self.load(p)

    def open_csv(self):
        p = QFileDialog.getExistingDirectory(self, "Folder with Samples.csv and Data.csv")
        if p:
            self.load(p)

    def open_csvfile(self):
        p, _ = QFileDialog.getOpenFileName(self, "Open data file", "", FILE_FILTER)
        if p:
            self.load(p)

    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls():
            e.acceptProposedAction()

    def dropEvent(self, e):
        urls = e.mimeData().urls()
        if urls:
            self.load(urls[0].toLocalFile())

    def load(self, path):
        meta = None
        try:
            try:
                samples, comps, exp, trans, pairs, settings, bounds, notes = T.read_input(path)
            except dc_import.MissingInfo as mi:
                dlg = ImportDialog(self, mi.result, mi.missing)
                if dlg.exec() != QDialog.Accepted:
                    self.statusBar().showMessage("Import cancelled.")
                    return
                meta = dlg.meta
                samples, comps, exp, trans, pairs, settings, bounds, notes = T.read_input(path, meta=meta)
        except Exception as e:
            QMessageBox.critical(self, "Cannot read this file", str(e))
            return
        self.meta = meta
        self.inp = path
        self.path_lab.setText(path)
        self.sample_lab.setText("Samples: " + ", ".join(samples))
        imp = [n for n in notes if n.startswith("IMPORT")]
        checks = [("NOTE", n) for n in notes if not n.startswith("IMPORT")]
        if imp:
            checks.append(("OK", "File arranged automatically (details: Log tab, or File > Save arranged data)."))
            checks += [("WARNING", n.replace("IMPORT ASSUMPTION: ", "Assumed: ").replace("IMPORT WARNING: ", "")) for n in imp if "ASSUMPTION" in n or "WARNING" in n]
            self.log.appendPlainText("Import report:\n" + "\n".join("  " + n for n in imp))
        checks += T.check_input(samples, trans, settings)
        col = {"OK": "#1a7f37", "NOTE": "#555", "WARNING": "#b35900", "ERROR": "#c00000"}
        self.check_lab.setText("<br>".join(f"<span style='color:{col[l]}'><b>{l}</b> {m}</span>" for l, m in checks))
        self.log.appendPlainText("Input check:\n" + "\n".join(f"  {l}: {m}" for l, m in checks))
        has_error = any(l == "ERROR" for l, _ in checks)
        frames = [df.assign(Sample=n) for n, df in trans.items()]
        if frames:
            import pandas as pd
            self.fill_table(self.data_tab, pd.concat(frames, ignore_index=True))
        self.lorenz.setCurrentText(str(settings.get("Lorenz_method", "SPB")))
        for k, sb in (("fit_seed", self.seed), ("fit_maxiter", self.maxit), ("fit_popsize", self.pop), ("T_points", self.npts)):
            try:
                sb.setValue(int(float(settings[k])))
            except Exception:
                pass
        self.editor.set_samples(list(samples))
        self.statusBar().showMessage(f"Loaded {len(samples)} sample(s).")
        if self.auto_run.isChecked() and not has_error:
            self.run()

    @staticmethod
    def fill_table(tb, df, fmt="{:.4g}"):
        tb.clear(); tb.setRowCount(len(df)); tb.setColumnCount(len(df.columns))
        tb.setHorizontalHeaderLabels([str(c) for c in df.columns])
        for i in range(len(df)):
            for j in range(len(df.columns)):
                v = df.iloc[i, j]
                tb.setItem(i, j, QTableWidgetItem(fmt.format(v) if isinstance(v, float) else str(v)))
        tb.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)

    # ---- run
    def collect(self):
        so = dict(Lorenz_method=self.lorenz.currentText(), fit_seed=self.seed.value(), fit_maxiter=self.maxit.value(),
                  fit_popsize=self.pop.value(), T_points=self.npts.value())
        try:
            if self.lorenz_fixed.text().strip():
                so["Lorenz_default_1e8"] = float(self.lorenz_fixed.text())
            if self.spT.text().strip():
                so["spectral_T_K"] = float(self.spT.text())
        except ValueError:
            raise ValueError("Fixed L and Graph-2 temperature must be numbers.")
        mo = {m: (1 if cb.currentIndex() == 1 else 0) for m, cb in self.mech_boxes.items() if cb.currentIndex() in (1, 2)}
        po = {}
        if self.floor.currentIndex() == 1:
            po["kmin_floor"] = 0
        if self.kmin_model.currentIndex() == 1:
            po["kmin_model"] = "diff"
        for k, e in self.extra.items():
            t = e.text().strip()
            if t:
                try:
                    po[k] = float(t)
                except ValueError:
                    raise ValueError(f"'{k}' must be a number.")
        return so, mo, po

    def run(self):
        if not self.inp:
            QMessageBox.information(self, "No input", "Import an Excel file or a CSV folder first.")
            return
        try:
            so, mo, po = self.collect()
        except ValueError as e:
            QMessageBox.warning(self, "Option error", str(e))
            return
        out = os.path.join(self.workdir, "output_results.xlsx")
        self.run_btn.setEnabled(False)
        self.prog.setRange(0, 0)
        self.statusBar().showMessage("Fitting ... (this can take a minute)")
        self.worker = Worker(self.inp, out, so, mo, po, self.meta)
        self.worker.line.connect(self.log.appendPlainText)
        self.worker.done.connect(self.finished)
        self.worker.failed.connect(self.error)
        self.worker.start()

    def error(self, msg):
        self.run_btn.setEnabled(True)
        self.prog.setRange(0, 1)
        self.log.appendPlainText("ERROR: " + msg)
        self.tabs.setCurrentIndex(self.tabs.count() - 1)
        self.statusBar().showMessage("Failed - see the log.")

    def finished(self, res):
        import pandas as pd
        self.result = res
        self.run_btn.setEnabled(True)
        self.prog.setRange(0, 1); self.prog.setValue(1)
        warn = [n for n in res["notes"] if "WARNING" in n]
        if res["notes"]:
            self.log.appendPlainText("\nNotes:\n" + "\n".join("  - " + n for n in res["notes"]))
        names = [R["name"] for R in res["results"]]
        self.samp_combo.blockSignals(True); self.samp_combo.clear(); self.samp_combo.addItems(names); self.samp_combo.blockSignals(False)
        rows = []
        for R in res["results"]:
            st, L = R["stats"], R["lay"]
            off = [m for m in T.MECHS if m not in R["active"] and m != "N"]
            rows.append({"Sample": R["name"], "R2": st["r2"], "RMSE (W/mK)": st["rmse"], "MAPE %": st["mape"],
                         "Active": "+".join(R["active"]), "Switched off": " ".join(off),
                         "Fitted": ", ".join(R["fitinfo"]["keys"]) if R["fitinfo"] else "-",
                         "50% heat below (THz)": L["f50"], "90% heat below (THz)": L["f90"],
                         "B=PD crossover (THz)": L["cross"] if L["cross"] is not None else float("nan")})
        self.fill_table(self.table, pd.DataFrame(rows))
        urows = []
        for R in res["results"]:
            for kk, d in ((R["fitinfo"] or {}).get("unc") or {}).items():
                urows.append({"Sample": R["name"], "Parameter": kk, "Value": d["value"],
                              "Low (-1 sigma)": d["low"] if d["low"] is not None else "-", "High (+1 sigma)": d["high"] if d["high"] is not None else "-",
                              "Status": d["status"], "Comment": d["note"]})
            for a_, b_, c_ in (R["fitinfo"] or {}).get("corr_pairs", []):
                urows.append({"Sample": R["name"], "Parameter": f"{a_} / {b_}", "Value": "", "Low (-1 sigma)": "", "High (+1 sigma)": "",
                              "Status": "correlated", "Comment": f"correlation {c_:+.2f}: the data cannot separate these"})
        self.fill_table(self.unc_tab, pd.DataFrame(urows) if urows else pd.DataFrame({"Info": ["No parameters were fitted."]}))
        bad = QColor("#fde2e2")
        for i, r_ in enumerate(urows):
            if r_["Status"] != "ok":
                for j in range(self.unc_tab.columnCount()):
                    it = self.unc_tab.item(i, j)
                    if it:
                        it.setBackground(bad)
        self.editor.set_samples(names)
        self.explore.set_results(res["results"])
        self.redraw()
        self.tabs.setCurrentIndex(0)
        msg = "Done. Style editor (right) changes the graphs live; File > Save results exports everything."
        if warn:
            msg = f"Done with {len(warn)} warning(s) - see the Log tab. " + msg
        self.statusBar().showMessage(msg)

    # ---- export
    def export_graph(self, which):
        if not self.result:
            QMessageBox.information(self, "Nothing to save", "Run the analysis first.")
            return
        if which == "clip":
            panel = (self.g1, self.g2, self.g3)[min(self.tabs.currentIndex(), 2)]
            QApplication.clipboard().setPixmap(panel.canvas.grab())
            self.statusBar().showMessage("Graph copied to the clipboard.")
            return
        flt = "PNG (*.png);;SVG (*.svg);;PDF (*.pdf);;TIFF (*.tif);;EPS (*.eps)"
        p, _ = QFileDialog.getSaveFileName(self, "Save graph", "Graph1.png" if which == "g1" else "Graph2.png", flt)
        if not p:
            return
        if which == "g1":
            T.plot_kappa_all(self.result["results"], p, style=self.editor.style)
        else:
            T.plot_spectral(self.current_R(), p, style=self.editor.style)
        self.statusBar().showMessage(f"Saved {p}")

    def save_results(self):
        if not self.result:
            QMessageBox.information(self, "Nothing to save", "Run the analysis first.")
            return
        p, _ = QFileDialog.getSaveFileName(self, "Save results", "output_results.xlsx", "Excel (*.xlsx)")
        if not p:
            return
        res, st = self.result, self.editor.style
        try:                                          # re-draw the image files with the CURRENT style
            T.plot_kappa_all(res["results"], res["imgs"]["overview"], style=st)
            for R in res["results"]:
                T.plot_spectral(R, res["imgs"][R["name"]]["spec"], style=st)
        except Exception as e:
            self.log.appendPlainText(f"Could not restyle images: {e}")
        try:
            T.plot_compare(res["results"], os.path.join(res["img_dir"], "Graph3_sample_comparison.png"), style=st)
        except Exception as e:
            self.log.appendPlainText(f"Could not draw comparison: {e}")
        shutil.copyfile(res["out"], p)
        img_out = os.path.join(os.path.dirname(os.path.abspath(p)), "output_images")
        os.makedirs(img_out, exist_ok=True)
        for f in os.listdir(res["img_dir"]):
            shutil.copyfile(os.path.join(res["img_dir"], f), os.path.join(img_out, f))
        try:
            T.export_graph_data(res["results"], os.path.join(os.path.dirname(os.path.abspath(p)), "graph_data"))
        except Exception as e:
            self.log.appendPlainText(f"Could not export data: {e}")
        self.statusBar().showMessage(f"Saved {p}, the styled images in {img_out} and the graph data (CSV) in graph_data")

    def export_csv(self):
        if not self.result:
            QMessageBox.information(self, "Nothing to save", "Run the analysis first.")
            return
        d = QFileDialog.getExistingDirectory(self, "Folder for the CSV files")
        if d:
            files = T.export_graph_data(self.result["results"], os.path.join(d, "graph_data"))
            self.statusBar().showMessage(f"{len(files)} CSV files written to {os.path.join(d, 'graph_data')}")

    def save_tidy(self):
        if not self.inp:
            QMessageBox.information(self, "Nothing loaded", "Open a data file first.")
            return
        try:
            try:
                r = dc_import.smart_load(self.inp, meta=self.meta)
            except dc_import.MissingInfo as mi:
                r = mi.result
        except Exception as e:
            QMessageBox.warning(self, "Cannot arrange", str(e))
            return
        p, _ = QFileDialog.getSaveFileName(self, "Save arranged data", "arranged_data.xlsx", "Excel (*.xlsx);;CSV (*.csv)")
        if p:
            dc_import.write_tidy(r, p)
            self.statusBar().showMessage(f"Arranged data (with an Import_report sheet) saved to {p}")

    def make_xlsx(self):
        p, _ = QFileDialog.getSaveFileName(self, "Save example input", "input_data.xlsx", "Excel (*.xlsx)")
        if p:
            T.make_template(p)
            self.load(p)

    def about(self):
        QMessageBox.information(self, "About AzDebye 1.6 / input format",
            "EASIEST: one sheet (or one CSV file), one row per sample and temperature:\n"
            "Formula, Density_gcm3, T_K, kappa_total_WmK, sigma_Scm, Seebeck_uVK  (+ vL_ms, vT_ms, L_um, RH_cm3C, Sample).\n"
            "See the README sheet of the template.\n\n"
            "Graphs: use the Style editor on the right (themes, colours, fonts, axes, legend). Switched-off mechanisms are listed in grey; "
            "fill section 4 on the left to switch more of the 12 mechanisms on.\n\n"
            "Based on the Debye-Callaway framework of npj Comput. Mater. 12, 118 (2026), extended with resonant, four-phonon and stacking-fault channels.")


def main():
    if len(sys.argv) > 3 and sys.argv[1] == "--run":      # headless check of an installed copy
        T.run_pipeline(sys.argv[2], sys.argv[3])
        return
    app = QApplication(sys.argv)
    w = Main()
    w.show()
    if len(sys.argv) > 1 and os.path.exists(sys.argv[1]):
        w.load(sys.argv[1])
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
