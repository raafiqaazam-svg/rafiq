#!/usr/bin/env python3
"""
Debye-Callaway Studio  -  desktop program (VESTA-style window) around debye_callaway_tool.py

  1. File > Open input (Excel .xlsx, or a folder / .csv holding Samples.csv + Data.csv)
  2. Choose options on the left (mechanisms: Auto / On / Off, optimiser, Lorenz method ...)
  3. Press RUN.  Graph 1, Graph 2, the fit table and the log appear on the right.
  4. File > Save results (Excel + images)

Needs:  pip install PySide6 numpy pandas scipy matplotlib openpyxl xlsxwriter
Keep debye_callaway_gui.py and debye_callaway_tool.py in the same folder.
Windows .exe:  pyinstaller --noconsole --onefile --name DebyeCallawayStudio debye_callaway_gui.py   (run this on Windows)
"""
import os
import sys
import shutil
import tempfile
import traceback

from PySide6.QtCore import Qt, QThread, Signal
from PySide6.QtGui import QPixmap, QAction
from PySide6.QtWidgets import (QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout, QLabel, QPushButton,
                               QFileDialog, QComboBox, QSpinBox, QCheckBox, QTabWidget, QTableWidget, QTableWidgetItem,
                               QPlainTextEdit, QGroupBox, QFormLayout, QProgressBar, QMessageBox, QScrollArea,
                               QLineEdit, QSplitter, QHeaderView)

import debye_callaway_tool as T


class Worker(QThread):
    line = Signal(str)
    done = Signal(object)
    failed = Signal(str)

    def __init__(self, inp, out, settings_over, mech_over):
        super().__init__()
        self.inp, self.out, self.so, self.mo = inp, out, settings_over, mech_over

    def run(self):
        try:
            res = T.run_pipeline(self.inp, self.out, self.so, self.mo, log=lambda *a: self.line.emit(" ".join(str(x) for x in a)))
            self.done.emit(res)
        except Exception as e:       # shown in the log, the window stays alive
            self.failed.emit(f"{e}\n\n{traceback.format_exc()}")


class ImageView(QScrollArea):
    """Shows a PNG, scaled to the window width."""
    def __init__(self):
        super().__init__()
        self.lab = QLabel("Run the analysis to see this graph.")
        self.lab.setAlignment(Qt.AlignCenter)
        self.setWidget(self.lab)
        self.setWidgetResizable(True)
        self.pm = None

    def set_path(self, path):
        self.pm = QPixmap(path) if path and os.path.exists(path) else None
        self._fit()

    def _fit(self):
        if self.pm is None or self.pm.isNull():
            return
        w = max(300, self.viewport().width() - 10)
        self.lab.setPixmap(self.pm.scaledToWidth(w, Qt.SmoothTransformation))

    def resizeEvent(self, e):
        super().resizeEvent(e)
        self._fit()


class Main(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("Debye-Callaway Studio")
        self.resize(1280, 800)
        self.inp = None
        self.result = None
        self.workdir = tempfile.mkdtemp(prefix="dcstudio_")
        self.worker = None
        self.mech_boxes = {}
        self._menus()
        sp = QSplitter()
        sp.addWidget(self._left())
        sp.addWidget(self._right())
        sp.setStretchFactor(1, 1)
        sp.setSizes([450, 830])
        self.setCentralWidget(sp)
        self.setAcceptDrops(True)
        self.statusBar().showMessage("Open an input file (or drop it on this window) to begin.")

    # ---------------------------------------------------------------- menus
    def _menus(self):
        m = self.menuBar().addMenu("&File")
        for text, fn in (("Open input (Excel)...", self.open_excel), ("Open input (CSV folder)...", self.open_csv), ("Open input (single CSV file)...", self.open_csvfile),
                         ("Create example input (Excel)...", self.make_xlsx), ("Create example input (CSV folder)...", self.make_csv),
                         (None, None), ("Save results (Excel + images)...", self.save_results), (None, None), ("Quit", self.close)):
            if text is None:
                m.addSeparator()
                continue
            a = QAction(text, self)
            a.triggered.connect(fn)
            m.addAction(a)
        h = self.menuBar().addMenu("&Help")
        a = QAction("About / input format", self)
        a.triggered.connect(self.about)
        h.addAction(a)

    # ---------------------------------------------------------------- left panel
    def _left(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        g = QGroupBox("1  Input")
        gl = QVBoxLayout(g)
        self.path_lab = QLineEdit("(nothing loaded)")
        self.path_lab.setReadOnly(True)
        b1, b2 = QPushButton("Import Excel..."), QPushButton("Import CSV folder...")
        b1.clicked.connect(self.open_excel)
        b2.clicked.connect(self.open_csv)
        r = QHBoxLayout()
        r.addWidget(b1)
        r.addWidget(b2)
        gl.addWidget(self.path_lab)
        gl.addLayout(r)
        self.sample_lab = QLabel("")
        self.sample_lab.setWordWrap(True)
        gl.addWidget(self.sample_lab)
        self.check_lab = QLabel("")
        self.check_lab.setWordWrap(True)
        self.check_lab.setTextFormat(Qt.RichText)
        gl.addWidget(self.check_lab)
        self.auto_run = QCheckBox("Run automatically after opening a file")
        self.auto_run.setChecked(True)
        gl.addWidget(self.auto_run)
        hint = QLabel("Tip: you can also drag a .xlsx or .csv file onto this window.")
        hint.setStyleSheet("color:#666;")
        gl.addWidget(hint)
        lay.addWidget(g)

        g = QGroupBox("2  Phonon-scattering mechanisms")
        fl = QFormLayout(g)
        for m in T.MECHS:
            cb = QComboBox()
            cb.addItems(["Auto (from input file)", "Force ON", "Force OFF"])
            cb.setToolTip(f"{T.MECH_NAMES[m]}\nAuto = use the switch / inputs written in the input file.")
            self.mech_boxes[m] = cb
            fl.addRow(f"{m}  {T.MECH_NAMES[m]}", cb)
        lay.addWidget(g)

        g = QGroupBox("3  Options")
        fl = QFormLayout(g)
        self.lorenz = QComboBox()
        self.lorenz.addItems(["SPB", "Kim", "fixed"])
        self.lorenz.setToolTip("How the Lorenz number is obtained (SPB = from the Seebeck coefficient).")
        self.lorenz_fixed = QLineEdit("")
        self.lorenz_fixed.setPlaceholderText("e.g. 1.9  (only for 'fixed')")
        self.spT = QLineEdit("")
        self.spT.setPlaceholderText("blank = middle of data")
        self.seed = QSpinBox(); self.seed.setRange(0, 99999); self.seed.setValue(1)
        self.maxit = QSpinBox(); self.maxit.setRange(20, 5000); self.maxit.setValue(300)
        self.pop = QSpinBox(); self.pop.setRange(4, 100); self.pop.setValue(15)
        self.npts = QSpinBox(); self.npts.setRange(20, 300); self.npts.setValue(60)
        self.extra = QCheckBox("also draw diagnostic graphs (Excel only)")
        fl.addRow("Lorenz number", self.lorenz)
        fl.addRow("Fixed L (1e-8)", self.lorenz_fixed)
        fl.addRow("Graph-2 temperature (K)", self.spT)
        fl.addRow("Optimiser seed", self.seed)
        fl.addRow("Optimiser generations", self.maxit)
        fl.addRow("Population factor", self.pop)
        fl.addRow("Model curve points", self.npts)
        fl.addRow(self.extra)
        lay.addWidget(g)

        self.run_btn = QPushButton("RUN  Debye-Callaway fit")
        self.run_btn.setStyleSheet("font-weight:bold; padding:8px; background:#1f77b4; color:white;")
        self.run_btn.clicked.connect(self.run)
        self.prog = QProgressBar()
        self.prog.setRange(0, 1)
        lay.addWidget(self.run_btn)
        lay.addWidget(self.prog)
        lay.addStretch(1)
        sc = QScrollArea()
        sc.setWidget(w)
        sc.setWidgetResizable(True)
        sc.setMinimumWidth(440)
        return sc

    # ---------------------------------------------------------------- right panel
    def _right(self):
        self.tabs = QTabWidget()
        self.g1 = ImageView()
        self.g2 = ImageView()
        w2 = QWidget()
        l2 = QVBoxLayout(w2)
        top = QHBoxLayout()
        top.addWidget(QLabel("Sample:"))
        self.samp_combo = QComboBox()
        self.samp_combo.currentTextChanged.connect(self.show_g2)
        top.addWidget(self.samp_combo, 1)
        l2.addLayout(top)
        l2.addWidget(self.g2)
        self.table = QTableWidget()
        self.data_tab = QTableWidget()
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.tabs.addTab(self.g1, "Graph 1: kappa_L model vs experiment")
        self.tabs.addTab(w2, "Graph 2: kappa_s(freq) + cumulative %")
        self.tabs.addTab(self.table, "Fit results")
        self.tabs.addTab(self.data_tab, "Input data")
        self.tabs.addTab(self.log, "Log / notes")
        return self.tabs

    # ---------------------------------------------------------------- actions
    def open_excel(self):
        p, _ = QFileDialog.getOpenFileName(self, "Open input Excel", "", "Excel (*.xlsx *.xlsm)")
        if p:
            self.load(p)

    def open_csv(self):
        p = QFileDialog.getExistingDirectory(self, "Folder with Samples.csv and Data.csv")
        if p:
            self.load(p)

    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls():
            e.acceptProposedAction()

    def dropEvent(self, e):
        urls = e.mimeData().urls()
        if urls:
            self.load(urls[0].toLocalFile())

    def open_csvfile(self):
        p, _ = QFileDialog.getOpenFileName(self, "Open single-sheet CSV", "", "CSV (*.csv)")
        if p:
            self.load(p)

    def load(self, path):
        try:
            samples, comps, exp, trans, pairs, settings, bounds, notes = T.read_input(path)
        except Exception as e:
            QMessageBox.critical(self, "Cannot read input", str(e))
            return
        self.inp = path
        self.path_lab.setText(path)
        self.sample_lab.setText("Samples: " + ", ".join(samples))
        checks = [("NOTE", n) for n in notes] + T.check_input(samples, trans, settings)
        col = {"OK": "#1a7f37", "NOTE": "#555", "WARNING": "#b35900", "ERROR": "#c00000"}
        self.check_lab.setText("<br>".join(f"<span style='color:{col[l]}'><b>{l}</b> {m}</span>" for l, m in checks))
        self.log.appendPlainText("Input check:\n" + "\n".join(f"  {l}: {m}" for l, m in checks))
        self.statusBar().showMessage(f"Loaded {len(samples)} sample(s).")
        has_error = any(l == "ERROR" for l, _ in checks)
        # show the measured data
        frames = [df.assign(Sample=n) for n, df in trans.items()]
        if frames:
            import pandas as pd
            self.fill_table(self.data_tab, pd.concat(frames, ignore_index=True))
        # defaults of the file -> controls
        self.lorenz.setCurrentText(str(settings.get("Lorenz_method", "SPB")))
        for k, sb in (("fit_seed", self.seed), ("fit_maxiter", self.maxit), ("fit_popsize", self.pop), ("T_points", self.npts)):
            try:
                sb.setValue(int(float(settings[k])))
            except Exception:
                pass
        if self.auto_run.isChecked() and not has_error:
            self.run()

    @staticmethod
    def fill_table(tb, df, fmt="{:.4g}"):
        tb.clear()
        tb.setRowCount(len(df))
        tb.setColumnCount(len(df.columns))
        tb.setHorizontalHeaderLabels([str(c) for c in df.columns])
        for i in range(len(df)):
            for j, c in enumerate(df.columns):
                v = df.iloc[i, j]
                tb.setItem(i, j, QTableWidgetItem(fmt.format(v) if isinstance(v, float) else str(v)))
        tb.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)

    def collect(self):
        so = dict(Lorenz_method=self.lorenz.currentText(), fit_seed=self.seed.value(), fit_maxiter=self.maxit.value(),
                  fit_popsize=self.pop.value(), T_points=self.npts.value(), extra_plots=1 if self.extra.isChecked() else 0)
        try:
            if self.lorenz_fixed.text().strip():
                so["Lorenz_default_1e8"] = float(self.lorenz_fixed.text())
            if self.spT.text().strip():
                so["spectral_T_K"] = float(self.spT.text())
        except ValueError:
            raise ValueError("Fixed L and Graph-2 temperature must be numbers.")
        mo = {}
        for m, cb in self.mech_boxes.items():
            i = cb.currentIndex()
            if i == 1:
                mo[m] = 1
            elif i == 2:
                mo[m] = 0
        return so, mo

    def run(self):
        if not self.inp:
            QMessageBox.information(self, "No input", "Import an Excel file or a CSV folder first.")
            return
        try:
            so, mo = self.collect()
        except ValueError as e:
            QMessageBox.warning(self, "Option error", str(e))
            return
        out = os.path.join(self.workdir, "output_results.xlsx")
        self.log.clear()
        self.run_btn.setEnabled(False)
        self.prog.setRange(0, 0)
        self.statusBar().showMessage("Fitting ... (this can take a minute)")
        self.worker = Worker(self.inp, out, so, mo)
        self.worker.line.connect(self.log.appendPlainText)
        self.worker.done.connect(self.finished)
        self.worker.failed.connect(self.error)
        self.worker.start()

    def error(self, msg):
        self.run_btn.setEnabled(True)
        self.prog.setRange(0, 1)
        self.log.appendPlainText("ERROR: " + msg)
        self.tabs.setCurrentWidget(self.log)
        self.statusBar().showMessage("Failed - see the log.")

    def finished(self, res):
        import pandas as pd
        self.result = res
        self.run_btn.setEnabled(True)
        self.prog.setRange(0, 1)
        self.prog.setValue(1)
        if res["notes"]:
            self.log.appendPlainText("\nNotes:\n" + "\n".join("  - " + n for n in res["notes"]))
        self.g1.set_path(res["imgs"]["overview"])
        names = [R["name"] for R in res["results"]]
        self.samp_combo.blockSignals(True)
        self.samp_combo.clear()
        self.samp_combo.addItems(names)
        self.samp_combo.blockSignals(False)
        self.show_g2(names[0])
        rows = []
        for R in res["results"]:
            st, L = R["stats"], R["lay"]
            rows.append({"Sample": R["name"], "R2": st["r2"], "RMSE (W/mK)": st["rmse"], "MAPE %": st["mape"],
                         "Active mechanisms": "+".join(R["active"]),
                         "Fitted": ", ".join(R["fitinfo"]["keys"]) if R["fitinfo"] else "-",
                         "50% heat below (THz)": L["f50"], "90% heat below (THz)": L["f90"],
                         "B=PD crossover (THz)": L["cross"] if L["cross"] is not None else float("nan")})
        self.fill_table(self.table, pd.DataFrame(rows))
        self.tabs.setCurrentIndex(0)
        self.statusBar().showMessage("Done. File > Save results to export the Excel workbook and images.")

    def show_g2(self, name):
        if self.result and name:
            self.g2.set_path(self.result["imgs"][name]["spec"])

    def save_results(self):
        if not self.result:
            QMessageBox.information(self, "Nothing to save", "Run the analysis first.")
            return
        p, _ = QFileDialog.getSaveFileName(self, "Save results", "output_results.xlsx", "Excel (*.xlsx)")
        if not p:
            return
        shutil.copyfile(self.result["out"], p)
        img_out = os.path.join(os.path.dirname(os.path.abspath(p)), "output_images")
        if os.path.exists(img_out):
            for f in os.listdir(self.result["img_dir"]):
                shutil.copyfile(os.path.join(self.result["img_dir"], f), os.path.join(img_out, f))
        else:
            shutil.copytree(self.result["img_dir"], img_out)
        self.statusBar().showMessage(f"Saved {p} and {img_out}")

    def make_xlsx(self):
        p, _ = QFileDialog.getSaveFileName(self, "Save example input", "input_data.xlsx", "Excel (*.xlsx)")
        if p:
            T.make_template(p)
            self.load(p)

    def make_csv(self):
        d = QFileDialog.getExistingDirectory(self, "Choose a folder for the example CSV files")
        if not d:
            return
        import pandas as pd
        tmp = os.path.join(tempfile.mkdtemp(), "t.xlsx")
        T.make_template(tmp)
        xl = pd.ExcelFile(tmp)
        for sh in ("Samples", "Data", "Settings"):
            if sh in xl.sheet_names:
                xl.parse(sh, header=0).to_csv(os.path.join(d, sh + ".csv"), index=False)
        self.load(d)

    def about(self):
        QMessageBox.information(self, "Input format",
            "EASIEST: one sheet (or one CSV file) where every row is one sample at one temperature, with columns Sample, Sites, V_cell_A3, N_atoms_cell, vL_ms, vT_ms, L_um, T_K, kappa_total_WmK, sigma_Scm, Seebeck_uVK, RH_cm3C. See the README sheet of the single-sheet template.\n\nOR Excel: sheets 'Samples' (one row per sample: composition, cell volume, velocities, grain size ...) and "
            "'Data' (Sample, T_K, kappa_total_WmK, sigma_Scm, Seebeck_uVK, RH_cm3C ...).\n\n"
            "CSV: a folder with Samples.csv and Data.csv (same columns).\n\n"
            "Use File > Create example input to get a ready-to-edit file. Only fill what you measured; blank = not used.\n\n"
            "Based on the Debye-Callaway framework of npj Comput. Mater. 12, 118 (2026), extended with resonant, "
            "four-phonon and stacking-fault channels.")


def main():
    if len(sys.argv) > 3 and sys.argv[1] == "--run":      # headless check of an installed copy: DebyeCallawayStudio --run input out.xlsx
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
