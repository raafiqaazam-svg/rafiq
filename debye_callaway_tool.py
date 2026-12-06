#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Debye-Callaway lattice thermal conductivity  --  one-click fitting & deconvolution tool
=======================================================================================
Based on: Kahiu & Lee, "Debye-Callaway model simulator: an interactive slider-based
program for fitting theoretical and experimental lattice thermal conductivity",
npj Computational Materials 12, 118 (2026), doi:10.1038/s41524-026-01992-4.

HOW TO USE (one run):
    1.  Put your data in  input_data.xlsx  (same folder as this script).
        Run  python debye_callaway_tool.py --make-template  to create a dummy example first.
    2.  Run   python debye_callaway_tool.py        (or double-click the file)
    3.  Open  output_results.xlsx  (tables + embedded images + short explanations).
        The same images are also saved as PNG files in  output_images/.

Other options:
    python debye_callaway_tool.py --input my.xlsx --output my_out.xlsx
    python debye_callaway_tool.py --selftest        (checks the equations against the paper's Table 2)
"""
import os
import sys
import math
import re
AZDEBYE_VERSION = "1.7"
import argparse
import subprocess
import warnings

# ----------------------------------------------------------------------------- auto-install
def _ensure(pkgs):
    import importlib
    missing = []
    for mod, pipname in pkgs:
        try:
            importlib.import_module(mod)
        except ImportError:
            missing.append(pipname)
    if missing:
        print("Installing missing packages:", ", ".join(missing))
        subprocess.check_call([sys.executable, "-m", "pip", "install", "--quiet"] + missing)

_ensure([("numpy", "numpy"), ("scipy", "scipy"), ("pandas", "pandas"),
         ("matplotlib", "matplotlib"), ("openpyxl", "openpyxl"), ("xlsxwriter", "xlsxwriter")])

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import differential_evolution
try:
    from scipy.integrate import trapezoid as _trapezoid
except ImportError:          # old SciPy
    _trapezoid = np.trapz

warnings.filterwarnings("ignore")

# ----------------------------------------------------------------------------- constants
kB = 1.380649e-23         # J/K
hbar = 1.054571817e-34    # J s
NA = 6.02214076e23

# Standard atomic masses (g/mol) and Slater empirical atomic radii (pm) for common TE elements.
# (Blank Mass/Radius cells in the Composition sheet are looked up here.)
ELEMENTS = {
    "H": (1.008, 25), "Li": (6.94, 145), "Be": (9.012, 105), "B": (10.81, 85), "C": (12.011, 70),
    "N": (14.007, 65), "O": (15.999, 60), "F": (18.998, 50), "Na": (22.990, 180), "Mg": (24.305, 150),
    "Al": (26.982, 125), "Si": (28.085, 110), "P": (30.974, 100), "S": (32.06, 100), "Cl": (35.45, 100),
    "K": (39.098, 220), "Ca": (40.078, 180), "Sc": (44.956, 160), "Ti": (47.867, 140), "V": (50.942, 135),
    "Cr": (51.996, 140), "Mn": (54.938, 140), "Fe": (55.845, 140), "Co": (58.933, 135), "Ni": (58.693, 135),
    "Cu": (63.546, 135), "Zn": (65.38, 135), "Ga": (69.723, 130), "Ge": (72.630, 125), "As": (74.922, 115),
    "Se": (78.971, 115), "Br": (79.904, 115), "Sr": (87.62, 200), "Y": (88.906, 180), "Zr": (91.224, 155),
    "Nb": (92.906, 145), "Mo": (95.95, 145), "Ru": (101.07, 130), "Rh": (102.91, 135), "Pd": (106.42, 140),
    "Ag": (107.87, 160), "Cd": (112.41, 155), "In": (114.82, 155), "Sn": (118.71, 145), "Sb": (121.76, 145),
    "Te": (127.60, 140), "I": (126.90, 140), "Ba": (137.33, 215), "La": (138.91, 195), "Ce": (140.12, 185),
    "Yb": (173.05, 175), "Hf": (178.49, 155), "Ta": (180.95, 145), "W": (183.84, 135), "Re": (186.21, 135),
    "Ir": (192.22, 135), "Pt": (195.08, 135), "Au": (196.97, 135), "Hg": (200.59, 150), "Tl": (204.38, 190),
    "Pb": (207.2, 180), "Bi": (208.98, 160),
}

MECHS = ["N", "U", "B", "PD", "EP", "NI", "VAC", "DC", "DS", "SF", "RES", "FP"]
MECH_NAMES = {
    "N": "Normal (N) phonon-phonon", "U": "Umklapp (U) phonon-phonon", "B": "Grain boundary",
    "PD": "Point defects (mass+strain)", "EP": "Electron-phonon", "NI": "Nano-inclusions",
    "VAC": "Vacancies", "DC": "Dislocation core", "DS": "Dislocation strain",
    "SF": "Stacking / planar faults", "RES": "Resonant (rattler / low-lying mode)", "FP": "Four-phonon (T^2)",
}
MECH_FLAG = {m: "use_" + m for m in MECHS}

# key, unit, explanation, default (None = must be provided if the mechanism is used)
PARAM_TABLE = [
    ("#STRUCTURE / MEASURED PHYSICAL INPUTS", None, None, None),
    ("N_atoms_cell", "-", "Number of atoms per unit cell (e.g. Bi2Te3 hexagonal cell = 15).", None),
    ("V_cell_A3", "A^3", "Unit-cell volume in cubic angstrom (from XRD/lattice parameters).", None),
    ("vL_ms", "m/s", "Longitudinal sound velocity (pulse-echo). Needed for kappa_min and, with vT, gives vs.", None),
    ("vT_ms", "m/s", "Transverse sound velocity (pulse-echo).", None),
    ("vs_ms", "m/s", "Mean sound velocity. LEAVE BLANK to compute it from vL, vT (Eq. 5).", None),
    ("L_um", "um", "Average grain size (SEM/EBSD) -> boundary scattering (Eq. 9).", None),
    ("n_cm3", "cm^-3", "Carrier concentration (positive). LEAVE BLANK if the Transport sheet has Hall data: n(T) = 1/(e|R_H|) is then used (Eq. 18).", None),
    ("f_incl", "-", "Volume fraction of nano-inclusions (0-1) -> Eq. 19.", None),
    ("r_incl_nm", "nm", "Mean inclusion radius.", None),
    ("rho_matrix", "g/cm3", "Matrix density.", None),
    ("rho_incl", "g/cm3", "Inclusion density (density contrast, Eq. 20).", None),
    ("f_vac", "per atom", "Vacancy concentration per atom. LEAVE BLANK to estimate it from n and q (Eq. 23).", None),
    ("q_vac", "-", "Effective charge of a vacancy (e.g. 2 for V2+), used only if f_vac is blank.", 2),
    ("ND_cm2", "cm^-2", "Dislocation density (TEM) -> Eqs. 24, 26.", None),
    ("BD_nm", "nm", "Burgers vector magnitude.", None),
    ("gamma_G", "-", "Gruneisen parameter -> dislocation strain scattering (Eq. 26).", None),
    ("d_SF_nm", "nm", "NEW. Mean spacing between stacking / planar faults (TEM) -> planar-fault scattering.", None),
    ("nu0_THz", "THz", "NEW. Frequency of the localised / low-lying (rattler, Einstein-like) mode, from Raman, neutron scattering or DFT -> resonant scattering.", None),
    ("res_width", "-", "NEW. Relative width of the resonance (dimensionless, default 0.3; keeps the resonance finite).", 0.3),
    ("#EMPIRICAL CONSTANTS", None, None, None),
    ("a_exp", "-", "Frequency exponent of normal-process scattering (Eq. 7). Default 2.", 2),
    ("b_umklapp", "-", "Umklapp parameter b in exp(-Theta_D/(bT)) (Eq. 8). Default 2.", 2),
    ("c_exp", "-", "Temperature exponent of normal-process scattering (Eq. 7). Default 1.", 1),
    ("#SCATTERING STRENGTHS. A strength left BLANK for a switched-ON mechanism is fitted automatically (except NP, which has a default only if you fill it). A value you type is kept fixed unless its fit_ switch is 1", None, None, None),
    ("NP", "s^(a-1)K^-c", "Normal-process strength (Eq. 7).", None),
    ("Um", "s K^-1", "Umklapp strength (Eq. 8).", None),
    ("Gamma", "-", "Point-defect parameter. LEAVE BLANK to compute it from the Composition sheet (Eqs. 13-15).", None),
    ("eps", "-", "Strain-field parameter epsilon in Eq. 13/15 (used with the Composition sheet). Default 1.", 1),
    ("Ceph", "s cm^3", "Electron-phonon strength (Eq. 18).", None),
    ("Anano", "-", "Nano-inclusion strength (Eq. 19).", None),
    ("s2", "-", "Phonon-vacancy strength s^2 (Eq. 22).", None),
    ("A", "-", "Dislocation-strain pre-factor (Eq. 26).", None),
    ("A_SF", "0-1", "NEW. Planar-fault strength: fraction of phonons reflected per fault at the Debye frequency (grows as omega^2).", None),
    ("CR", "s^-1", "NEW. Resonant-scattering amplitude (rate = CR w^2 w0^2 / ((w0^2-w^2)^2 + (width w0 w)^2)).", None),
    ("B4", "s K^-2", "NEW. Four-phonon strength: rate = B4 w^2 T^2.", None),
    ("#SWITCHES: which scattering mechanisms are ON (1) or OFF (0)", None, None, None),
    ("use_N", "0/1", "Normal processes.", 1),
    ("use_U", "0/1", "Umklapp processes.", 1),
    ("use_B", "0/1", "Grain boundaries.", 1),
    ("use_PD", "0/1", "Point defects.", 1),
    ("use_EP", "0/1", "Electron-phonon.", 1),
    ("use_NI", "0/1", "Nano-inclusions. Blank = automatic: ON if its inputs are given, OFF otherwise. 0 forces OFF.", None),
    ("use_VAC", "0/1", "Vacancies. Blank = automatic: ON if its inputs are given, OFF otherwise. 0 forces OFF.", None),
    ("use_DC", "0/1", "Dislocation core. Blank = automatic: ON if its inputs are given, OFF otherwise. 0 forces OFF.", None),
    ("use_DS", "0/1", "Dislocation strain. Blank = automatic: ON if its inputs are given, OFF otherwise. 0 forces OFF.", None),
    ("use_SF", "0/1", "NEW. Stacking / planar faults. Blank = automatic: ON if d_SF_nm is given.", None),
    ("use_RES", "0/1", "NEW. Resonant scattering. Blank = automatic: ON if nu0_THz is given.", None),
    ("use_FP", "0/1", "NEW. Four-phonon scattering. OFF unless you set 1 (only sensible for data well above Theta_D/3 - see Notes).", None),
    ("#AUTO-FIT SWITCHES: 1 = let the optimiser find this parameter (bounds in sheet Fit_bounds)", None, None, None),
    ("fit_NP", "0/1", "Fit NP.", 0),
    ("fit_Um", "0/1", "Fit Um.", 0),
    ("fit_Gamma", "0/1", "Fit Gamma (or eps if Gamma comes from the Composition sheet).", 0),
    ("fit_Ceph", "0/1", "Fit Ceph.", 0),
    ("fit_Anano", "0/1", "Fit Anano.", 0),
    ("fit_s2", "0/1", "Fit s2.", 0),
    ("fit_A", "0/1", "Fit A.", 0),
    ("fit_A_SF", "0/1", "Fit A_SF.", 0),
    ("fit_CR", "0/1", "Fit CR.", 0),
    ("fit_B4", "0/1", "Fit B4.", 0),
    ("#LOWER LIMIT", None, None, None),
    ("kmin_model", "glass/diff", "Lower limit model: glass (Cahill, Eq. 27) or diff (diffuson, Eq. 28).", "glass"),
    ("kmin_floor", "0/1", "1 = model kappa is never allowed below kappa_min (as in the paper).", 1),
]
PARAM_KEYS = [p[0] for p in PARAM_TABLE if not p[0].startswith("#")]
PARAM_DEFAULT = {p[0]: p[3] for p in PARAM_TABLE if not p[0].startswith("#")}

FIT_KEYS = ["NP", "Um", "Gamma", "Ceph", "Anano", "s2", "A", "A_SF", "CR", "B4"]
DEFAULT_BOUNDS = {   # key: (min, max, scale)
    "NP": (1e-32, 1e-18, "log"), "Um": (1e-24, 1e-15, "log"), "Gamma": (1e-5, 1.0, "log"),
    "eps": (0.1, 150.0, "linear"), "Ceph": (1e-46, 1e-30, "log"), "Anano": (1e-56, 1e-40, "log"),
    "s2": (0.0, 2.0, "linear"), "A": (0.0, 10.0, "linear"),
    "A_SF": (0.0, 1.0, "linear"), "CR": (1e5, 1e13, "log"), "B4": (1e-26, 1e-17, "log"),
}
SETTINGS_DEFAULT = [
    ("T_points", 60, "Number of temperature points of the smooth model curve."),
    ("spectral_T_K", "", "Temperature (K) for the frequency-resolved plots. Blank = middle of your data range."),
    ("fit_seed", 1, "Random seed of the global optimiser (change it to test robustness of the fit)."),
    ("fit_maxiter", 300, "Max generations of the differential-evolution optimiser."),
    ("fit_popsize", 15, "Population size factor of the optimiser."),
    ("x_nodes", 200, "Integration nodes for the Debye-Callaway integral (200 is plenty)."),
    ("Lorenz_method", "SPB", "How the Lorenz number L is obtained when it is not measured: SPB = single parabolic band (acoustic-phonon scattering) from the Seebeck coefficient; Kim = L=1.5+exp(-|S|/116); fixed = value in Lorenz_default_1e8."),
    ("Lorenz_default_1e8", "", "Lorenz number (1e-8 W Ohm/K^2), used when Lorenz_method = fixed (or when no Seebeck data exist)."),
    ("extra_plots", 0, "0 = only the two main graphs (kappa_L model vs experiment, frequency-resolved kappa_s). 1 = also draw the extra diagnostic graphs (mechanism strength, without-one-mechanism, scattering rates, pair deconvolution, transport)."),
]
COLORS = ["#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd", "#8c564b", "#e377c2", "#17becf", "#7f7f7f", "#bcbd22", "#393b79", "#843c39"]
MECH_COLOR = dict(zip(MECHS, COLORS))


# ----------------------------------------------------------------------------- helpers
def isnum(v):
    try:
        return v is not None and not (isinstance(v, str) and v.strip() == "") and np.isfinite(float(v))
    except Exception:
        return False


def fnum(v, default=None):
    return float(v) if isnum(v) else default


def safe_name(s, n=40):
    out = "".join(ch if (ch.isalnum() or ch in "-_.") else "_" for ch in str(s))
    return out[:n]


def sheet_name(prefix, s):
    bad = '[]:*?/\\'
    s = "".join("_" if c in bad else c for c in str(s))
    return (prefix + s)[:31]


# ----------------------------------------------------------------------------- composition -> Gamma
def gamma_from_composition(sites, eps):
    """Eqs. 13-15 generalised to several sites.
    sites: list of dicts {mult, species:[(x, mass, radius), ...]}
    Gamma = (1/N) sum_s mult_s (mbar_s/Mbar)^2 [ sum_i x_i (1-m_i/mbar_s)^2 + eps sum_i x_i (1-r_i/rbar_s)^2 ]"""
    N = sum(s["mult"] for s in sites)
    mbar = []
    rbar = []
    for s in sites:
        tx = sum(x for x, _, _ in s["species"])
        mbar.append(sum(x * m for x, m, _ in s["species"]) / tx)
        rbar.append(sum(x * r for x, _, r in s["species"]) / tx)
    Mbar = sum(s["mult"] * mb for s, mb in zip(sites, mbar)) / N
    Gm = 0.0
    Gs = 0.0
    for s, mb, rb in zip(sites, mbar, rbar):
        tx = sum(x for x, _, _ in s["species"])
        sm = sum((x / tx) * (1 - m / mb) ** 2 for x, m, _ in s["species"])
        sr = sum((x / tx) * (1 - r / rb) ** 2 for x, _, r in s["species"])
        Gm += s["mult"] * (mb / Mbar) ** 2 * sm / N
        Gs += s["mult"] * (mb / Mbar) ** 2 * sr / N
    return Gm, eps * Gs, Gm + eps * Gs, Mbar


# ----------------------------------------------------------------------------- the physics
def mean_velocity(vL, vT):
    return ((1.0 / 3.0) * (1.0 / vL ** 3 + 2.0 / vT ** 3)) ** (-1.0 / 3.0)   # Eq. 5


def build_E(p, comp_sites=None, notes=None):
    """Turn raw parameters p into the 'effective' set E (all derived quantities included)."""
    E = dict(p)
    N = fnum(p.get("N_atoms_cell"))
    V = fnum(p.get("V_cell_A3"))
    if N is None or V is None:
        raise ValueError("N_atoms_cell and V_cell_A3 are required for every sample.")
    Vcell = V * 1e-30
    E["Vcell"] = Vcell
    E["Vatom"] = Vcell / N                                  # V_atom = V/N
    E["n_atom"] = N / Vcell
    vL, vT, vs = fnum(p.get("vL_ms")), fnum(p.get("vT_ms")), fnum(p.get("vs_ms"))
    if vs is None:
        if vL is None or vT is None:
            raise ValueError("Give vL_ms and vT_ms, or vs_ms.")
        vs = mean_velocity(vL, vT)                            # Eq. 5
    if vL is None or vT is None:                              # only vs known: assume vL/vT = 1.8
        vT = vs / 1.1
        vL = 1.8 * vT
        if notes is not None:
            notes.append("vL/vT not given: assumed vL/vT = 1.8 for kappa_min only.")
    E["vs"], E["vL"], E["vT"] = vs, vL, vT
    E["theta"] = hbar / kB * (6 * math.pi ** 2 * N / Vcell) ** (1 / 3) * vs    # Eq. 4
    # point defects
    if comp_sites:
        eps = fnum(p.get("eps"), 1.0)
        Gm, Gs, G, Mbar = gamma_from_composition(comp_sites, eps)
        E["Gamma_m"], E["Gamma_s"], E["Gamma"], E["Mbar"] = Gm, Gs, G, Mbar
    else:
        E["Gamma"] = fnum(p.get("Gamma"))
    # vacancy concentration (Eq. 23, written per atom: n*Vcell/(N*q))
    fv = fnum(p.get("f_vac"))
    if fv is None and isnum(p.get("n_cm3")):
        q = fnum(p.get("q_vac"), 2.0)
        fv = abs(float(p["n_cm3"])) * 1e6 * Vcell / (N * q)
    E["fvac"] = fv
    # density contrast Eq. 20
    rm, ri = fnum(p.get("rho_matrix")), fnum(p.get("rho_incl"))
    E["rho_c"] = (rm - ri) / rm if (rm and ri is not None) else None
    # kappa_min (Eq. 27 / 28)
    pref = 1.21 / 3 if str(p.get("kmin_model", "glass")).strip().lower().startswith("g") else 0.76 / 3
    E["kmin"] = pref * kB * E["n_atom"] ** (2 / 3) * (2 * vT + vL)
    E["kmin_glass"] = (1.21 / 3) * kB * E["n_atom"] ** (2 / 3) * (2 * vT + vL)
    E["kmin_diff"] = (0.76 / 3) * kB * E["n_atom"] ** (2 / 3) * (2 * vT + vL)
    return E


def determine_active(p, E, fit_params, notes=None, name=""):
    """Mechanism is active if switched on AND all its inputs exist (or are being fitted)."""
    need = {
        "N": [("NP", "NP")], "U": [("Um", "Um")], "B": [("L_um", None)],
        "PD": [("Gamma", "Gamma")], "EP": [("Ceph", "Ceph"), ("n_cm3", None)],
        "NI": [("Anano", "Anano"), ("f_incl", None), ("r_incl_nm", None), ("rho_c", None)],
        "VAC": [("s2", "s2"), ("fvac", None)],
        "DC": [("ND_cm2", None)],
        "DS": [("A", "A"), ("ND_cm2", None), ("BD_nm", None), ("gamma_G", None)],
        "SF": [("A_SF", "A_SF"), ("d_SF_nm", None)],
        "RES": [("CR", "CR"), ("nu0_THz", None)],
        "FP": [("B4", "B4")],
    }
    active = []
    for m in MECHS:
        if int(fnum(p.get(MECH_FLAG[m]), 0)) != 1:
            continue
        ok = True
        missing = []
        for key, fitkey in need[m]:
            val = E.get(key) if key in ("Gamma", "rho_c", "fvac") else fnum(p.get(key))
            if fitkey is not None and fitkey in fit_params:
                continue
            if m == "PD" and "Gamma" in fit_params:
                continue
            if val is None:
                ok = False
                missing.append(key)
        if ok:
            active.append(m)
        elif notes is not None:
            notes.append(f"[{name}] {MECH_NAMES[m]} is switched ON but missing input(s): {', '.join(missing)} -> mechanism skipped.")
    return active


def n_at(E, T):
    """Carrier concentration (cm^-3) at temperature T: measured n(T) curve if present, else the single value."""
    nc = E.get("n_curve")
    if nc is not None:
        return np.abs(np.interp(T, nc[0], nc[1]))
    return abs(E["n_cm3"])


def rates(E, omega, T, active, n_eff=None):
    r = {}
    vs, Va = E["vs"], E["Vatom"]
    if "N" in active:
        r["N"] = E["NP"] * omega ** E["a_exp"] * T ** E["c_exp"]                       # Eq. 7
    if "U" in active:
        r["U"] = E["Um"] * omega ** 2 * T * np.exp(-E["theta"] / (E["b_umklapp"] * T))   # Eq. 8
    if "B" in active:
        r["B"] = vs / (E["L_um"] * 1e-6) * np.ones_like(omega)                          # Eq. 9
    if "PD" in active:
        r["PD"] = Va * omega ** 4 * E["Gamma"] / (4 * math.pi * vs ** 3)                 # Eq. 12
    if "EP" in active:
        nn = abs(E["n_cm3"]) if n_eff is None else n_eff
        r["EP"] = E["Ceph"] * nn * omega ** 2                                           # Eq. 18 (n in cm^-3)
    if "NI" in active:
        r["NI"] = E["Anano"] * E["f_incl"] * (vs / (E["r_incl_nm"] * 1e-9)) * E["rho_c"] ** 2 * omega ** 4   # Eq. 19
    if "VAC" in active:
        # Eq. 22; V_atom added so the units are s^-1 (same convention as Eq. 12)
        r["VAC"] = E["fvac"] * 3 * Va * omega ** 4 * E["s2"] / (math.pi * vs ** 3)
    if "DC" in active:
        r["DC"] = E["ND_cm2"] * 1e4 * Va ** (4 / 3) / vs ** 2 * omega ** 3                # Eq. 24
    if "DS" in active:
        r["DS"] = E["A"] * (E["BD_nm"] * 1e-9) ** 2 * E["ND_cm2"] * E["gamma_G"] ** 2 * omega ** 2 / vs ** 2   # Eq. 26
    if "SF" in active:
        # planar faults: rate of meeting a fault (vs/d) x reflection probability A_SF (omega/omega_D)^2   [phenomenological, see Notes]
        wD = kB * E["theta"] / hbar
        r["SF"] = E["A_SF"] * vs / (E["d_SF_nm"] * 1e-9) * (omega / wD) ** 2
    if "RES" in active:
        # resonant scattering (Pohl form with a finite width): CR w^2 w0^2 / ((w0^2-w^2)^2 + (eta w0 w)^2)
        w0 = 2 * math.pi * E["nu0_THz"] * 1e12
        eta = fnum(E.get("res_width"), 0.3)
        r["RES"] = E["CR"] * omega ** 2 * w0 ** 2 / ((w0 ** 2 - omega ** 2) ** 2 + (eta * w0 * omega) ** 2)
    if "FP" in active:
        r["FP"] = E["B4"] * omega ** 2 * T ** 2                                         # four-phonon: ~ w^2 T^2
    return r


_GLX, _GLW = np.polynomial.legendre.leggauss(200)


def set_nodes(n):
    global _GLX, _GLW
    _GLX, _GLW = np.polynomial.legendre.leggauss(int(n))


def kappa_T(E, T, active, floor=True, drop=None):
    """Debye-Callaway Eq. 3. drop = mechanism (or list) removed from tau_total."""
    T = np.atleast_1d(np.asarray(T, float))
    use = [m for m in active if (drop is None or m not in ([drop] if isinstance(drop, str) else drop))]
    Tc = T[:, None]
    xmax = E["theta"] / Tc
    x = 0.5 * xmax * (_GLX[None, :] + 1.0)
    w = 0.5 * xmax * _GLW[None, :]
    omega = x * kB * Tc / hbar
    rr = rates(E, omega, Tc, use, n_eff=(n_at(E, Tc) if "EP" in use else None))
    tot = sum(rr.values()) if rr else np.full_like(x, 1e-30)
    tot = np.maximum(tot, 1e-30)
    integ = x ** 4 / (4 * np.sinh(x / 2) ** 2) / tot
    k = kB ** 4 * T ** 3 / (2 * math.pi ** 2 * hbar ** 3 * E["vs"]) * np.sum(integ * w, axis=1)
    if floor and int(fnum(E.get("kmin_floor"), 1)) == 1:
        k = np.maximum(k, E["kmin"])
    return k


def spectral(E, T0, active, nx=400):
    """Frequency-resolved quantities at one temperature."""
    xmax = E["theta"] / T0
    x = np.linspace(xmax * 1e-3, xmax, nx)
    omega = x * kB * T0 / hbar
    rr = rates(E, omega, T0, active, n_eff=(n_at(E, T0) if "EP" in active else None))
    tot = np.maximum(sum(rr.values()), 1e-30)
    ks = kB ** 4 * T0 ** 3 / (2 * math.pi ** 2 * hbar ** 3 * E["vs"]) * x ** 4 / (4 * np.sinh(x / 2) ** 2) / tot   # per unit x
    nu = omega / (2 * math.pi) / 1e12
    cum = np.concatenate([[0], np.cumsum(0.5 * (ks[1:] + ks[:-1]) * np.diff(x))])
    return nu, rr, tot, ks, cum


LAYER_ORDER = ["PD", "B", "EP", "NI", "VAC", "DC", "DS", "SF", "RES", "FP"]      # added one after the other on top of U (+N)


def spectral_layers(E, T0, active, nx=500):
    """Frequency-resolved kappa_s(nu) in W m^-1 K^-1 THz^-1 for cumulative layers U, U+PD, U+PD+B, ...
    plus cumulative % of the full kappa_L, f50 / f90 and the B = PD crossover frequency."""
    h = 2 * math.pi * hbar
    xmax = E["theta"] / T0
    x = np.linspace(xmax * 1e-3, xmax, nx)
    omega = x * kB * T0 / hbar
    nu = omega / (2 * math.pi) / 1e12
    rr = rates(E, omega, T0, active, n_eff=(n_at(E, T0) if "EP" in active else None))
    pref = kB ** 4 * T0 ** 3 / (2 * math.pi ** 2 * hbar ** 3 * E["vs"]) * x ** 4 / (4 * np.sinh(x / 2) ** 2)   # per unit x
    conv = h * 1e12 / (kB * T0)                                                                                   # dx/dnu[THz]

    def ks_of(mechs):
        tot = np.maximum(sum(rr[m] for m in mechs), 1e-30) if mechs else np.full_like(x, 1e-30)
        return pref / tot * conv

    base = [m for m in ("N", "U") if m in active]          # normal processes are always part of the base layer
    layers = []
    cur = list(base)
    names = [m for m in base if m != "N"] or list(base)    # label: N is implied (U+N shown as "U")
    if base:
        layers.append(("+".join(names), list(cur), ks_of(cur)))
    for m in LAYER_ORDER:
        if m in active:
            cur.append(m)
            names.append(m)
            layers.append(("+".join(names), list(cur), ks_of(cur)))
    full = layers[-1][2]
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (full[1:] + full[:-1]) * np.diff(nu))])
    pct = cum / cum[-1] * 100.0
    f50 = float(np.interp(50.0, pct, nu))
    f90 = float(np.interp(90.0, pct, nu))
    cross = None
    if "B" in active and "PD" in active:
        Va, vs = E["Vatom"], E["vs"]
        w4 = (vs / (E["L_um"] * 1e-6)) * 4 * math.pi * vs ** 3 / (Va * max(E["Gamma"], 1e-12))
        cross = float(w4 ** 0.25 / (2 * math.pi) / 1e12)
        if not (nu[0] < cross < nu[-1]):
            cross = None
    return dict(nu=nu, layers=layers, full=full, cum=cum, pct=pct, f50=f50, f90=f90, cross=cross, rates=rr,
                kappa_spec=float(cum[-1]))


def fit_stats(kexp, kmod):
    res = kexp - kmod
    chi2 = float(np.sum(res ** 2 / np.maximum(kmod, 1e-12)))           # Pearson chi-square (W/mK)
    rmse = float(np.sqrt(np.mean(res ** 2)))
    mape = float(np.mean(np.abs(res) / kexp) * 100)
    ss_res, ss_tot = np.sum(res ** 2), np.sum((kexp - np.mean(kexp)) ** 2)
    r2 = float(1 - ss_res / ss_tot) if ss_tot > 0 else float("nan")
    return dict(chi2=chi2, rmse=rmse, mape=mape, r2=r2)


# ----------------------------------------------------------------------------- fitting
AUTO_FIT = {"U": "Um", "PD": "Gamma", "EP": "Ceph", "NI": "Anano", "VAC": "s2", "DS": "A", "SF": "A_SF", "RES": "CR", "FP": "B4"}


def auto_fit_flags(p, comp_sites, notes, name):
    """A switched-ON mechanism whose strength is blank is fitted automatically (NP is never auto-fitted)."""
    q = dict(p)
    for m, k in AUTO_FIT.items():
        if int(fnum(q.get(MECH_FLAG[m]), 0)) != 1:
            continue
        if k == "Gamma" and comp_sites:
            continue
        if not isnum(q.get(k)) and int(fnum(q.get("fit_" + k), 0)) != 1:
            q["fit_" + k] = 1
            notes.append(f"[{name}] {k} left blank -> fitted automatically to your data.")
    return q


AUTO_ON = {"SF": ["d_SF_nm"], "RES": ["nu0_THz"], "NI": ["f_incl", "r_incl_nm", "rho_matrix", "rho_incl"], "VAC": ["s2"], "DC": ["ND_cm2"], "DS": ["ND_cm2", "BD_nm", "gamma_G"]}


def resolve_switches(p, notes, name):
    """Switch left BLANK for NI / VAC / DC / DS = automatic: ON when all its structural inputs are given."""
    q = dict(p)
    for m, need in AUTO_ON.items():
        if isnum(q.get(MECH_FLAG[m])):
            continue
        if all(isnum(q.get(k)) for k in need):
            q[MECH_FLAG[m]] = 1
            notes.append(f"[{name}] {MECH_NAMES[m]} switched ON automatically (its inputs are given).")
        else:
            q[MECH_FLAG[m]] = 0
    return q


def fit_uncertainty(keys, x, bnds, logflag, decode, comp_sites, Texp, kexp, active):
    """1-sigma errors of the fitted strengths from the Jacobian of the relative residuals (linearised least squares).
    Returns ({key: dict(value, low, high, rel_err, status, note)}, [(key1, key2, corr)]).
    status: 'ok' | 'poor' (error larger than ~3x / value) | 'free' (practically undetermined) | 'at bound' | 'n/a' (no spare data points)."""
    n, k = len(Texp), len(keys)
    out = {}

    def resid(v):
        q = decode(v)
        km = kappa_T(build_E(q, comp_sites), Texp, active)
        return (np.asarray(kexp) - km) / np.asarray(kexp)

    x = np.asarray(x, float)
    r0 = resid(x)
    for i, kk in enumerate(keys):
        lo, hi = bnds[i]
        val = 10 ** x[i] if logflag[i] else x[i]
        edge = (x[i] - lo) < 0.01 * (hi - lo) or (hi - x[i]) < 0.01 * (hi - lo)
        out[kk] = dict(value=float(val), low=None, high=None, rel_err=None, status="at bound" if edge else "ok",
                       note="sits on the edge of its allowed range - the data may want a value outside it, or it is not constrained" if edge else "")
    dof = n - k
    if dof <= 0:
        for kk in keys:
            out[kk]["status"] = "n/a" if out[kk]["status"] == "ok" else out[kk]["status"]
            out[kk]["note"] = out[kk]["note"] or "as many parameters as data points - no error estimate possible"
        return out, []
    try:
        J = np.zeros((n, k))
        for i in range(k):
            h = 1e-3 * (bnds[i][1] - bnds[i][0])
            xp, xm = x.copy(), x.copy()
            xp[i] += h
            xm[i] -= h
            J[:, i] = (resid(xp) - resid(xm)) / (2 * h)
        s2 = float(np.sum(r0 ** 2) / dof)
        cov = np.linalg.pinv(J.T @ J, rcond=1e-10) * s2
        sig = np.sqrt(np.maximum(np.diag(cov), 0))
        sv = np.linalg.svd(J / np.maximum(np.linalg.norm(J, axis=0), 1e-30), compute_uv=False)
        weak = sv.min() / sv.max() < 1e-3 if sv.max() > 0 else True
    except Exception:
        return out, []
    for i, kk in enumerate(keys):
        d = out[kk]
        if logflag[i]:           # x is log10(value): sigma is in decades
            d["low"], d["high"] = float(10 ** (x[i] - sig[i])), float(10 ** (x[i] + sig[i]))
            d["rel_err"] = float(10 ** sig[i] - 1)
            bad_free = sig[i] > 1.0           # more than a factor 10
            bad_poor = sig[i] > 0.3           # more than a factor 2
        else:
            d["low"], d["high"] = float(max(x[i] - sig[i], 0.0)) if x[i] >= 0 else float(x[i] - sig[i]), float(x[i] + sig[i])
            d["rel_err"] = float(sig[i] / abs(x[i])) if x[i] != 0 else None
            bad_free = d["rel_err"] is None or d["rel_err"] > 3
            bad_poor = d["rel_err"] is not None and d["rel_err"] > 1
        if bad_free:
            d["status"], d["note"] = "free", "practically undetermined by these data - do not interpret its value"
        elif bad_poor and d["status"] == "ok":
            d["status"], d["note"] = "poor", "error is larger than the value's own scale - treat as an estimate only"
    corr = []
    try:
        dd = np.sqrt(np.maximum(np.diag(cov), 1e-300))
        C = cov / np.outer(dd, dd)
        for i in range(k):
            for j in range(i + 1, k):
                if abs(C[i, j]) > 0.95:
                    corr.append((keys[i], keys[j], float(C[i, j])))
    except Exception:
        pass
    if weak and not corr and k > 1:
        corr = [(keys[0], "(several)", 1.0)]
    return out, corr


def run_fit(p, comp_sites, Texp, kexp, bounds, settings, notes, name):
    p = resolve_switches(p, notes, name)
    p = auto_fit_flags(p, comp_sites, notes, name)
    fit_flags = {k: int(fnum(p.get("fit_" + k), 0)) for k in FIT_KEYS}
    todo = [k for k, v in fit_flags.items() if v == 1]
    # Gamma fitted -> fit eps if composition given
    keys = []
    for k in todo:
        if k == "Gamma" and comp_sites:
            keys.append("eps")
        else:
            keys.append(k)
    E0 = build_E(p, comp_sites, notes)
    active = determine_active(p, E0, todo, notes, name)
    if not keys:
        return p, active, None
    # drop fit keys whose mechanism is not active
    mech_of = {"NP": "N", "Um": "U", "Gamma": "PD", "eps": "PD", "Ceph": "EP", "Anano": "NI", "s2": "VAC", "A": "DS", "A_SF": "SF", "CR": "RES", "B4": "FP"}
    keys = [k for k in keys if mech_of[k] in active]
    if not keys:
        notes.append(f"[{name}] fit switches set but the related mechanisms are inactive -> no fit done.")
        return p, active, None
    if len(keys) >= len(Texp) - 1:
        notes.append(f"WARNING [{name}]: {len(keys)} fitted parameters for {len(Texp)} data points - the fit is poorly constrained. Give some strengths as fixed values.")
    bnds, logflag = [], []
    for k in keys:
        lo, hi, sc = bounds.get(k, DEFAULT_BOUNDS[k])
        if sc == "log":
            bnds.append((math.log10(lo), math.log10(hi)))
            logflag.append(True)
        else:
            bnds.append((lo, hi))
            logflag.append(False)

    def decode(v):
        q = dict(p)
        for k, val, lg in zip(keys, v, logflag):
            q[k] = 10 ** val if lg else val
        return q

    def obj(v):
        q = decode(v)
        try:
            E = build_E(q, comp_sites)
            km = kappa_T(E, Texp, active)
        except Exception:
            return 1e6
        if not np.all(np.isfinite(km)):
            return 1e6
        return float(np.sum(((kexp - km) / kexp) ** 2))

    x0 = None
    start = []
    for k, (lo, hi), lg in zip(keys, bnds, logflag):
        sv = fnum(p.get(k))
        if sv is None or (lg and sv <= 0):
            start = None
            break
        v = math.log10(sv) if lg else sv
        start.append(min(max(v, lo), hi))
    if start:
        x0 = np.array(start)
    res = differential_evolution(obj, bnds, seed=int(settings["fit_seed"]), maxiter=int(settings["fit_maxiter"]),
                                 popsize=int(settings["fit_popsize"]), tol=1e-8, polish=True, x0=x0, updating="immediate")
    q = decode(res.x)
    unc, corr_pairs = fit_uncertainty(keys, res.x, bnds, logflag, decode, comp_sites, Texp, kexp, active)
    return q, active, dict(keys=keys, cost=res.fun, nfev=res.nfev, unc=unc, corr_pairs=corr_pairs)


# ----------------------------------------------------------------------------- reading the Excel input
import re as _re


def parse_sites(text):
    """'(Ag0.99Cu0.01)2(Se)1'  ->  list of sites [{mult, species:[(fraction, mass, radius), ...]}]. Used for ANY material."""
    sites = []
    for grp, mult in _re.findall(r"\(([^)]*)\)\s*([0-9]*\.?[0-9]*)", str(text)):
        sp = []
        for el, fr in _re.findall(r"([A-Z][a-z]?)\s*([0-9]*\.?[0-9]*)", grp):
            if el not in ELEMENTS:
                raise ValueError(f"Sites: element '{el}' is not in the built-in table.")
            sp.append((float(fr) if fr else 1.0, ELEMENTS[el][0], ELEMENTS[el][1]))
        if not sp:
            raise ValueError(f"Sites: nothing readable in '({grp})'.")
        sites.append(dict(mult=float(mult) if mult else 1.0, species=sp))
    if not sites:
        raise ValueError("Sites: write the structure like (Ag)2(Se)1 or (Ag0.99Cu0.01)2(Se)1 - one bracket per crystallographic site, number after it = atoms per formula unit.")
    return sites


def _read_simple(xl, path):
    """SIMPLE input: sheet 'Samples' (one row per sample: structure + doping) and sheet 'Data' (measured points)."""
    notes = []
    settings = {k: v for k, v, _ in SETTINGS_DEFAULT}
    if "Settings" in xl.sheet_names:
        st = xl.parse("Settings", header=0)
        for _, row in st.iterrows():
            if isinstance(row.iloc[0], str) and row.iloc[0] in settings and not pd.isna(row.iloc[1]):
                settings[row.iloc[0]] = row.iloc[1]
    S = xl.parse("Samples", header=0)
    S.columns = [str(c).strip() for c in S.columns]
    lc = {c.lower(): c for c in S.columns}

    def g(row, key, default=None):
        c = lc.get(key.lower())
        return fnum(row[c], default) if c is not None else default
    samples, comps = {}, {}
    for _, row in S.iterrows():
        name = str(row[S.columns[0]]).strip()
        if name in ("", "nan") or g(row, "V_cell_A3") is None:
            continue                       # empty row or the explanatory note row
        d = {k: PARAM_DEFAULT[k] for k in PARAM_KEYS}
        d["N_atoms_cell"] = g(row, "N_atoms_cell", 15)
        d["V_cell_A3"] = g(row, "V_cell_A3")
        vL, vT = g(row, "vL_ms"), g(row, "vT_ms")
        if (vL is None or vT is None) and g(row, "vs_ms") is not None:
            d["vs_ms"] = g(row, "vs_ms")
            vL, vT = None, None
            notes.append(f"[{name}] only the average sound velocity vs_ms was given: vL/vT = 1.8 assumed for kappa_min only.")
        elif vL is None or vT is None:
            vL, vT = 2900.0, 1700.0
            notes.append(f"[{name}] sound velocities not given -> Bi2Te3-family values vL=2900, vT=1700 m/s used (affects Theta_D and kappa_min).")
        d["vL_ms"], d["vT_ms"] = vL, vT
        d["L_um"] = g(row, "L_um")
        if d["L_um"] is None:
            d["use_B"] = 0
            notes.append(f"[{name}] grain size L_um not given -> boundary scattering skipped.")
        d["NP"] = 1e-24
        for k_ in ("d_SF_nm", "nu0_THz", "ND_cm2"):
            if g(row, k_) is not None:
                d[k_] = g(row, k_)
        if g(row, "use_FP") == 1:
            d["use_FP"] = 1
        if "sites" in lc and not pd.isna(row[lc["sites"]]) and str(row[lc["sites"]]).strip():
            comps[name] = parse_sites(row[lc["sites"]])      # general material: Gamma from the site formula
            samples[name] = d
            continue
        x = g(row, "x_dopant", 0.0) or 0.0
        y = g(row, "y_Se", 0.0) or 0.0
        dop = str(row[lc["dopant"]]).strip() if "dopant" in lc and not pd.isna(row[lc["dopant"]]) else "Pb"
        if dop not in ELEMENTS:
            raise ValueError(f"Samples: element '{dop}' not in the built-in table.")
        bi = [(1 - x / 2.0, "Bi")] + ([(x / 2.0, dop)] if x > 0 else [])
        te = [(1 - y / 3.0, "Te")] + ([(y / 3.0, "Se")] if y > 0 else [])
        comps[name] = [dict(mult=2, species=[(f, ELEMENTS[e][0], ELEMENTS[e][1]) for f, e in bi]),
                       dict(mult=3, species=[(f, ELEMENTS[e][0], ELEMENTS[e][1]) for f, e in te])]
        samples[name] = d
    Dt = xl.parse("Data", header=0)
    Dt[Dt.columns[1]] = pd.to_numeric(Dt[Dt.columns[1]], errors="coerce")
    Dt = Dt.dropna(subset=[Dt.columns[1]])
    trans = {}
    for sname, gdf in Dt.groupby(Dt.columns[0]):
        if str(sname) in samples:
            trans[str(sname)] = gdf.sort_values(Dt.columns[1]).reset_index(drop=True)
    names = list(samples)
    pairs = [(names[0], n) for n in names[1:]]
    return samples, comps, {}, trans, pairs, settings, dict(DEFAULT_BOUNDS), notes


class CsvBook:
    """Lets the SIMPLE input be given as CSV files instead of Excel. Pass a folder holding Samples.csv and Data.csv
    (Settings.csv optional), or the path of Samples.csv / Data.csv (the other one must sit next to it)."""
    def __init__(self, path):
        folder = path if os.path.isdir(path) else os.path.dirname(os.path.abspath(path))
        self.files = {}
        for f in os.listdir(folder):
            stem, ext = os.path.splitext(f)
            if ext.lower() == ".csv" and stem.lower() in ("samples", "data", "settings"):
                self.files[stem.capitalize()] = os.path.join(folder, f)
        for need in ("Samples", "Data"):
            if need not in self.files:
                raise ValueError(f"CSV input: '{need}.csv' not found in {folder}. Run --make-template-csv to see the layout.")
        self.sheet_names = list(self.files)

    def parse(self, name, header=0):
        return pd.read_csv(self.files[name], header=header, sep=None, engine="python", encoding="utf-8-sig")


_DATA_COLS = ("t_k", "kappa_total_wmk", "sigma_scm", "seebeck_uvk", "rh_cm3c", "kappa_latt_wmk")

# column-name tolerance: many spellings -> (canonical name, unit factor)
_ALIASES = {
    "sample": ("sample", 1), "name": ("sample", 1), "samplename": ("sample", 1), "id": ("sample", 1),
    "formula": ("formula", 1), "composition": ("formula", 1), "sites": ("sites", 1),
    "density": ("density_gcm3", 1), "densitygcm3": ("density_gcm3", 1), "rho": ("density_gcm3", 1), "densityg": ("density_gcm3", 1),
    "vcella3": ("v_cell_a3", 1), "vcell": ("v_cell_a3", 1), "cellvolume": ("v_cell_a3", 1),
    "natomscell": ("n_atoms_cell", 1), "natoms": ("n_atoms_cell", 1),
    "vlms": ("vl_ms", 1), "vl": ("vl_ms", 1), "vtms": ("vt_ms", 1), "vt": ("vt_ms", 1), "vsms": ("vs_ms", 1), "vs": ("vs_ms", 1),
    "lum": ("l_um", 1), "grainsize": ("l_um", 1), "grainsizeum": ("l_um", 1), "grain": ("l_um", 1),
    "tk": ("t_k", 1), "t": ("t_k", 1), "temperature": ("t_k", 1), "temp": ("t_k", 1), "temperaturek": ("t_k", 1), "tempk": ("t_k", 1),
    "kappatotalwmk": ("kappa_total_wmk", 1), "kappa": ("kappa_total_wmk", 1), "kappatotal": ("kappa_total_wmk", 1), "kappat": ("kappa_total_wmk", 1),
    "ktotal": ("kappa_total_wmk", 1), "k": ("kappa_total_wmk", 1), "thermalconductivity": ("kappa_total_wmk", 1), "κ": ("kappa_total_wmk", 1), "kappawmk": ("kappa_total_wmk", 1),
    "sigmascm": ("sigma_scm", 1), "sigma": ("sigma_scm", 1), "σ": ("sigma_scm", 1), "conductivity": ("sigma_scm", 1), "electricalconductivity": ("sigma_scm", 1),
    "sigmasm": ("sigma_scm", 0.01), "sigmasperm": ("sigma_scm", 0.01),
    "seebeckuvk": ("seebeck_uvk", 1), "seebeck": ("seebeck_uvk", 1), "s": ("seebeck_uvk", 1), "alpha": ("seebeck_uvk", 1), "seebeckcoefficient": ("seebeck_uvk", 1),
    "seebeckvk": ("seebeck_uvk", 1e6), "seebeckmvk": ("seebeck_uvk", 1e3),
    "rhcm3c": ("rh_cm3c", 1), "rh": ("rh_cm3c", 1), "hall": ("rh_cm3c", 1), "hallcoefficient": ("rh_cm3c", 1), "rhm3c": ("rh_cm3c", 1e6),
    "kappalattwmk": ("kappa_latt_wmk", 1), "kappalatt": ("kappa_latt_wmk", 1), "kappal": ("kappa_latt_wmk", 1),
    "kappalattice": ("kappa_latt_wmk", 1), "klattice": ("kappa_latt_wmk", 1), "kl": ("kappa_latt_wmk", 1),
}
_ANIONS = {"O", "S", "Se", "Te", "F", "Cl", "Br", "I", "N"}


def _unit_factor(canon, unit):
    u = _re.sub(r"[\s\u00b7]", "", str(unit).lower()).replace("μ", "u").replace("µ", "u")
    if canon == "sigma_scm":
        return 0.01 if ("s/m" in u and "s/cm" not in u) else 1.0
    if canon == "seebeck_uvk":
        if "mv/k" in u:
            return 1e3
        if "uv/k" in u:
            return 1.0
        return 1e6 if "v/k" in u else 1.0
    if canon == "rh_cm3c":
        return 1e6 if ("m3/c" in u and "cm3" not in u) else 1.0
    return 1.0


def normalise_columns(df):
    """Rename columns to the canonical names (any spelling in _ALIASES, units in brackets are understood) and convert units."""
    out, seen, ren = df.copy(), set(), {}
    for c in out.columns:
        raw = str(c).lower().replace("μ", "u").replace("µ", "u")
        base = _re.split(r"[\(\[]", raw)[0]
        unit = raw[len(base):]
        kfull = _re.sub(r"[^a-z0-9σκ]", "", raw)
        kbase = _re.sub(r"[^a-z0-9σκ]", "", base)
        if kfull in _ALIASES:
            canon, fac = _ALIASES[kfull]
        elif kbase in _ALIASES:
            canon, fac = _ALIASES[kbase]
            if unit:
                fac = _unit_factor(canon, unit)
        else:
            continue
        if canon in seen:
            continue
        seen.add(canon)
        ren[c] = canon
        if fac != 1:
            out[c] = pd.to_numeric(out[c], errors="coerce") * fac
    return out.rename(columns=ren)


def parse_formula(text):
    """'Pb0.98Na0.02Te' -> {'Pb':0.98,'Na':0.02,'Te':1.0}   (no brackets; use the Sites column for those)"""
    t = str(text).strip()
    if "(" in t or ")" in t:
        raise ValueError(f"Formula '{t}': brackets are not allowed here - write it without brackets, or use the Sites column.")
    pairs = _re.findall(r"([A-Z][a-z]?)\s*([0-9]*\.?[0-9]*)", t)
    if not pairs or "".join(a + b for a, b in pairs).replace(" ", "") != t.replace(" ", ""):
        raise ValueError(f"Formula '{t}' cannot be read. Example: Bi1.97Pb0.03Te2.7Se0.3 or Ag2Se.")
    comp = {}
    for el, n in pairs:
        if el not in ELEMENTS:
            raise ValueError(f"Formula: element '{el}' is not in the built-in table.")
        comp[el] = comp.get(el, 0.0) + (float(n) if n else 1.0)
    return comp


def sites_from_formula(comp):
    """Automatic site split: all anions (O,S,Se,Te,F,Cl,Br,I,N) on one site, everything else on a cation site."""
    an = {e: a for e, a in comp.items() if e in _ANIONS}
    ca = {e: a for e, a in comp.items() if e not in _ANIONS}
    if not an or not ca:
        raise ValueError("Formula without both a cation and an anion (O, S, Se, Te, F, Cl, Br, I, N) cannot be split into sites "
                         "automatically - write the Sites column instead, e.g. (Mg)2(Si0.6Sn0.4)1.")
    sites = []
    for grp in (ca, an):
        tot = sum(grp.values())
        sites.append(dict(mult=tot, species=[(a / tot, ELEMENTS[e][0], ELEMENTS[e][1]) for e, a in grp.items()]))
    return sites


def _fill_structure(S):
    """From Formula (+ Density) fill Sites, V_cell_A3, N_atoms_cell when the user did not write them."""
    S = S.copy()
    for c in ("sites", "v_cell_a3", "n_atoms_cell"):
        if c not in S.columns:
            S[c] = np.nan
    S["sites"] = S["sites"].astype(object)
    for i, row in S.iterrows():
        f = row.get("formula")
        if isinstance(f, str) and f.strip():
            comp = parse_formula(f)
            if pd.isna(row["sites"]) or not str(row["sites"]).strip():
                sites = sites_from_formula(comp)
                S.at[i, "sites"] = "".join("(" + "".join(f"{e}{a/ sum(g.values()):.6g}" for e, a in g.items()) + f"){sum(g.values()):.6g}"
                                           for g in ({e: a for e, a in comp.items() if e not in _ANIONS}, {e: a for e, a in comp.items() if e in _ANIONS}))
            nat = sum(comp.values())
            mass = sum(ELEMENTS[e][0] * a for e, a in comp.items())
            rho = fnum(row.get("density_gcm3"))
            if pd.isna(row["v_cell_a3"]) and rho:
                S.at[i, "v_cell_a3"] = mass / (rho * 6.02214076e23) * 1e24          # A^3 per formula unit
                S.at[i, "n_atoms_cell"] = nat
    return S


class SingleSheetBook:
    """ONE table (any column spelling): rows = measurements; columns Sample (optional), Formula or Sites, Density_gcm3 (or V_cell_A3 + N_atoms_cell),
    vL_ms, vT_ms (or vs_ms), L_um, T_K, kappa_total_WmK, sigma_Scm, Seebeck_uVK, RH_cm3C, kappa_latt_WmK."""
    def __init__(self, df, settings_frame=None):
        df = normalise_columns(df)
        if "sample" not in df.columns:
            df.insert(0, "sample", "Sample1")
        df = df[df["sample"].notna() & (df["sample"].astype(str).str.strip() != "")]
        if len(df) == 0:
            raise ValueError("The Input sheet has headers but no data rows yet. Fill in your measurements (see the README sheet) and open it again.")
        data_cols = ["sample"] + [c for c in df.columns if c in _DATA_COLS]
        samp_cols = [c for c in df.columns if c == "sample" or (c not in _DATA_COLS and not str(c).lower().startswith("unnamed"))]
        S = df[samp_cols].groupby("sample", sort=False, as_index=False).first()
        S = _fill_structure(S).rename(columns={"sample": "Sample"})
        self.frames = {"Samples": S, "Data": df[data_cols].rename(columns={"sample": "Sample"})}
        if settings_frame is not None:
            self.frames["Settings"] = settings_frame
        self.sheet_names = list(self.frames)

    def parse(self, name, header=0):
        return self.frames[name]


def _is_single(df):
    try:
        d = normalise_columns(df)
    except Exception:
        return False
    c = set(d.columns)
    return "t_k" in c and ("v_cell_a3" in c or "formula" in c or "sites" in c) and ("kappa_total_wmk" in c or "kappa_latt_wmk" in c)


def read_input(path, meta=None):
    """Read the input. First the strict layouts (template / one-sheet files with known column names); if that does not give usable samples,
    the SMART importer (dc_import) reads almost any table by itself. `meta` = {sample: {Formula, Density_gcm3, vL_ms, vT_ms, L_um}} from the user.
    Raises dc_import.MissingInfo (a ValueError) when only the formula / density are missing."""
    strict_err = None
    if not meta:
        try:
            out = _read_input_strict(path)
            if out[0]:
                return out
            strict_err = ValueError("no usable samples")
        except Exception as e:                       # fall through to the smart importer
            strict_err = e
    import dc_import
    try:
        res = dc_import.smart_load(path, meta=meta)
    except dc_import.MissingInfo:
        raise
    except Exception as e2:
        raise ValueError(f"{e2}" + (f"  (strict reader said: {strict_err})" if strict_err else ""))
    out = _read_simple(SingleSheetBook(res.frame), path)
    out[7].extend(res.all_notes())
    if not out[0]:
        raise ValueError("The data were read but no sample could be built - check formula and density.")
    return out


def _read_input_strict(path):
    if os.path.isfile(path) and str(path).lower().endswith(".csv"):
        df = pd.read_csv(path, sep=None, engine="python", encoding="utf-8-sig")
        if _is_single(df):
            return _read_simple(SingleSheetBook(df), path)
    if os.path.isdir(path) or str(path).lower().endswith(".csv"):
        return _read_simple(CsvBook(path), path)
    xl = pd.ExcelFile(path)
    if "Samples" not in xl.sheet_names:
        for sh in xl.sheet_names:
            df = xl.parse(sh, header=0)
            if _is_single(df):
                st = xl.parse("Settings", header=0) if "Settings" in xl.sheet_names else None
                return _read_simple(SingleSheetBook(df, st), path)
    if "Samples" in xl.sheet_names and "Parameters" not in xl.sheet_names:
        return _read_simple(xl, path)
    need = ["Parameters"]
    for s in need:
        if s not in xl.sheet_names:
            raise ValueError(f"Sheet '{s}' not found in {path}. Run --make-template to see the required layout.")
    notes = []
    # settings
    settings = {k: v for k, v, _ in SETTINGS_DEFAULT}
    if "Settings" in xl.sheet_names:
        s = xl.parse("Settings", header=0)
        for _, row in s.iterrows():
            if isinstance(row.iloc[0], str) and row.iloc[0] in settings and not pd.isna(row.iloc[1]):
                settings[row.iloc[0]] = row.iloc[1]
    # bounds
    bounds = dict(DEFAULT_BOUNDS)
    if "Fit_bounds" in xl.sheet_names:
        b = xl.parse("Fit_bounds", header=0)
        for _, row in b.iterrows():
            k = str(row.iloc[0]).strip()
            if k in bounds and isnum(row.iloc[1]) and isnum(row.iloc[2]):
                sc = str(row.iloc[3]).strip().lower() if len(row) > 3 and not pd.isna(row.iloc[3]) else bounds[k][2]
                bounds[k] = (float(row.iloc[1]), float(row.iloc[2]), "log" if sc.startswith("l") else "linear")
    # parameters (rows = parameters, columns = samples)
    P = xl.parse("Parameters", header=0)
    cols = list(P.columns)
    sample_cols = cols[3:]
    keycol = cols[0]
    samples = {}
    for sc in sample_cols:
        if str(sc).startswith("Unnamed"):
            continue
        d = {}
        for _, row in P.iterrows():
            k = str(row[keycol]).strip()
            if k in PARAM_DEFAULT:
                v = row[sc]
                if isinstance(v, str) and v.strip() == "":
                    v = None
                if pd.isna(v) if not isinstance(v, str) else False:
                    v = None
                if v is None and PARAM_DEFAULT[k] is not None:
                    v = PARAM_DEFAULT[k]
                d[k] = v
        for k in PARAM_KEYS:
            d.setdefault(k, PARAM_DEFAULT[k])
        samples[str(sc)] = d
    # composition
    comps = {}
    if "Composition" in xl.sheet_names:
        C = xl.parse("Composition", header=0)
        for _, row in C.iterrows():
            if pd.isna(row.iloc[0]) or pd.isna(row.iloc[3]):
                continue
            sname, site, mult, sp, frac = str(row.iloc[0]), str(row.iloc[1]), fnum(row.iloc[2], 1.0), str(row.iloc[3]).strip(), fnum(row.iloc[4])
            mass = fnum(row.iloc[5]) if len(row) > 5 else None
            rad = fnum(row.iloc[6]) if len(row) > 6 else None
            if (mass is None or rad is None):
                if sp not in ELEMENTS:
                    raise ValueError(f"Composition: element '{sp}' not in built-in table; give Mass_gmol and Radius_pm.")
                mass = mass if mass is not None else ELEMENTS[sp][0]
                rad = rad if rad is not None else ELEMENTS[sp][1]
            comps.setdefault(sname, {}).setdefault(site, {"mult": mult, "species": []})["species"].append((frac, mass, rad))
        for sname in comps:
            comps[sname] = list(comps[sname].values())
    # experimental data
    exp = {}
    X = xl.parse("Exp_kappa", header=0) if "Exp_kappa" in xl.sheet_names else pd.DataFrame(columns=["Sample", "T_K", "kappa"])
    for c in X.columns[1:3]:
        X[c] = pd.to_numeric(X[c], errors="coerce")
    for sname, g in (X.groupby(X.columns[0]) if len(X) else []):
        g = g.dropna(subset=[X.columns[1], X.columns[2]]).sort_values(X.columns[1])
        if len(g):
            exp[str(sname)] = (g[X.columns[1]].to_numpy(float), g[X.columns[2]].to_numpy(float))
    # optional transport
    trans = {}
    if "Transport" in xl.sheet_names:
        Tr = xl.parse("Transport", header=0)
        Tr[Tr.columns[1]] = pd.to_numeric(Tr[Tr.columns[1]], errors="coerce")
        Tr = Tr.dropna(subset=[Tr.columns[1]])
        for sname, g in Tr.groupby(Tr.columns[0]):
            if str(sname) not in samples:
                continue
            g = g.sort_values(Tr.columns[1])
            trans[str(sname)] = g.reset_index(drop=True)
    pairs = []
    if "Pairs" in xl.sheet_names:
        Pa = xl.parse("Pairs", header=0)
        for _, row in Pa.iterrows():
            if not pd.isna(row.iloc[0]) and not pd.isna(row.iloc[1]):
                pairs.append((str(row.iloc[0]), str(row.iloc[1])))
    return samples, comps, exp, trans, pairs, settings, bounds, notes


_E_CHARGE = 1.602176634e-19
_H_PLANCK = 2 * math.pi * hbar
_SPB_CACHE = {}


def spb_tables():
    """Single parabolic band, acoustic-phonon scattering. Reduced Fermi level eta in [-8, 40].
    Returns eta, |S| (uV/K), L (W Ohm/K^2), F_1/2 (unnormalised Fermi integral)."""
    if "t" in _SPB_CACHE:
        return _SPB_CACHE["t"]
    eta = np.linspace(-8, 40, 961)
    u = np.linspace(0, 1, 40001)[None, :] * np.sqrt(np.max(eta) + 60.0)      # x = u^2 (removes the sqrt singularity)
    x = u ** 2
    from scipy.special import expit
    f = expit(eta[:, None] - x)
    def F(j):
        return _trapezoid(2 * u ** (2 * j + 1) * f, u[0], axis=1)
    F0 = np.log1p(np.exp(eta))
    F1, F2, F12 = F(1.0), F(2.0), F(0.5)
    kbe = kB / _E_CHARGE
    S = kbe * (2 * F1 / F0 - eta) * 1e6
    L = kbe ** 2 * (3 * F2 / F0 - (2 * F1 / F0) ** 2)
    _SPB_CACHE["t"] = (eta, S, L, F12)
    return _SPB_CACHE["t"]


def spb_from_seebeck(S_uVK):
    """eta and Lorenz number from |S| (SPB, acoustic scattering)."""
    eta, S, L, _ = spb_tables()
    s = np.clip(np.abs(np.asarray(S_uVK, float)), S.min() + 1e-9, S.max() - 1e-9)
    e = np.interp(s, S[::-1], eta[::-1])
    return e, np.interp(e, eta, L)


def spb_eta_from_n(n_m3, T, mstar_me):
    """eta from carrier density (m^-3), temperature and band mass (used by the dummy-data generator)."""
    _, _, _, F12 = spb_tables()
    eta = spb_tables()[0]
    m = mstar_me * 9.1093837e-31
    target = n_m3 / (4 * math.pi * (2 * m * kB * T / _H_PLANCK ** 2) ** 1.5)
    return np.interp(target, F12, eta)


def spb_mstar(n_cm3, T, eta):
    """Density-of-states mass (m_e) from n, T and eta."""
    _, _, _, F12 = spb_tables()
    f12 = np.interp(eta, spb_tables()[0], F12)
    n = np.asarray(n_cm3, float) * 1e6
    m = _H_PLANCK ** 2 / (2 * kB * np.asarray(T, float)) * (n / (4 * math.pi * f12)) ** (2.0 / 3.0)
    return m / 9.1093837e-31


def transport_derive(df, settings):
    """Everything that follows from the measured transport data.
    Accepts (case-insensitive columns): kappa_total_WmK, sigma_Sm or sigma_Scm, Seebeck_uVK, RH_cm3C, n_cm3,
    mobility_cm2Vs, kappa_latt_WmK (measured), Lorenz_1e8.
    Derives n=1/(e|RH|), Hall mobility=|RH|*sigma, PF, Lorenz number L (measured / SPB / Kim / fixed), kappa_e=L sigma T,
    kappa_latt=kappa_total-kappa_e, zT, eta and band mass m*."""
    cols = {c.strip().lower(): c for c in df.columns}

    def col(*names):
        for nme in names:
            if nme.lower() in cols:
                return pd.to_numeric(df[cols[nme.lower()]], errors="coerce").to_numpy(float)
        return None

    T = pd.to_numeric(df[df.columns[1]], errors="coerce").to_numpy(float)
    kt = col("kappa_total_WmK")
    sig_Sm = col("sigma_Sm")
    sig_Scm = col("sigma_Scm")
    if sig_Sm is None and sig_Scm is not None:
        sig_Sm = sig_Scm * 100.0
    if sig_Scm is None and sig_Sm is not None:
        sig_Scm = sig_Sm / 100.0
    S = col("Seebeck_uVK")
    RH = col("RH_cm3C")
    n = col("n_cm3")
    mu = col("mobility_cm2Vs")
    kl_given = col("kappa_latt_WmK")
    L_meas = col("Lorenz_1e8")
    out = pd.DataFrame({"T_K": T})
    if kt is not None:
        out["kappa_total"] = kt
    if sig_Sm is not None:
        out["sigma_Scm"] = sig_Scm
    if S is not None:
        out["Seebeck_uVK"] = S
    # ---- carriers
    if n is not None and np.all(~np.isfinite(n)):
        n = None
    if RH is not None and np.all(~np.isfinite(RH)):
        RH = None
    if RH is not None:
        out["RH_cm3C"] = RH
        if n is None:
            n = 1.0 / (_E_CHARGE * np.abs(RH))
        else:
            n = np.where(np.isfinite(n), np.abs(n), 1.0 / (_E_CHARGE * np.abs(RH)))
    if n is not None:
        out["n_cm3"] = np.abs(n)
    mu_h = None
    if RH is not None and sig_Scm is not None:
        mu_h = np.abs(RH) * sig_Scm
    if mu is not None and not np.all(~np.isfinite(mu)):
        out["mobility_cm2Vs"] = mu if mu_h is None else np.where(np.isfinite(mu), mu, mu_h)
    elif mu_h is not None:
        out["mobility_cm2Vs"] = mu_h
    # ---- power factor
    if sig_Sm is not None and S is not None:
        out["PF_uWcmK2"] = (S * 1e-6) ** 2 * sig_Sm * 1e4          # W m^-1 K^-2 -> uW cm^-1 K^-2
        out["PF_mWmK2"] = (S * 1e-6) ** 2 * sig_Sm * 1e3
    # ---- Lorenz number
    method = str(settings.get("Lorenz_method", "SPB")).strip().lower()
    L = None
    src = ""
    eta = None
    if S is not None:
        eta, L_spb = spb_from_seebeck(S)
        out["eta_reduced_EF"] = eta
    if L_meas is not None and np.any(np.isfinite(L_meas)):
        L = L_meas * 1e-8
        src = "measured"
    if L is None or not np.all(np.isfinite(L)):
        if method.startswith("fix") and isnum(settings.get("Lorenz_default_1e8")):
            Lf = np.full_like(T, float(settings["Lorenz_default_1e8"]) * 1e-8)
            src = "fixed"
        elif method.startswith("kim") and S is not None:
            Lf = (1.5 + np.exp(-np.abs(S) / 116.0)) * 1e-8
            src = "Kim"
        elif S is not None:
            Lf = L_spb
            src = "SPB"
        elif isnum(settings.get("Lorenz_default_1e8")):
            Lf = np.full_like(T, float(settings["Lorenz_default_1e8"]) * 1e-8)
            src = "fixed"
        else:
            Lf = np.full_like(T, 1.5e-8)
            src = "1.5 (no Seebeck given)"
        L = Lf if L is None else np.where(np.isfinite(L), L, Lf)
    out["Lorenz_1e8"] = L * 1e8
    out.attrs["lorenz_source"] = src
    out.attrs["has_given"] = bool(kl_given is not None and np.any(np.isfinite(kl_given)))
    # ---- thermal
    if sig_Sm is not None:
        out["kappa_e"] = L * sig_Sm * T
    kl_der = (kt - out["kappa_e"].to_numpy()) if (kt is not None and sig_Sm is not None) else None
    if kl_der is not None:
        out["kappa_latt_derived"] = kl_der
    if kl_given is not None and np.any(np.isfinite(kl_given)):
        out["kappa_latt"] = np.where(np.isfinite(kl_given), kl_given, kl_der if kl_der is not None else np.nan)
    elif kl_der is not None:
        out["kappa_latt"] = kl_der
    if kt is not None and sig_Sm is not None and S is not None:
        out["zT"] = (S * 1e-6) ** 2 * sig_Sm * T / kt
    if eta is not None and n is not None:
        out["m_eff_me"] = spb_mstar(np.abs(n), T, eta)
    return out


# ----------------------------------------------------------------------------- analysis for one sample
SWAP_GROUPS = {
    "Sound velocity (vs, Theta_D)": ["vs", "theta"],
    "Carrier conc. n (electron-phonon)": ["n_cm3"],
    "Vacancies (f_vac)": ["fvac"],
    "Point defects (Gamma)": ["Gamma"],
    "Umklapp (Um)": ["Um"],
    "Normal processes (NP)": ["NP"],
    "Electron-phonon strength (Ceph)": ["Ceph"],
    "Grain size (L)": ["L_um"],
    "Inclusions (Anano,f,r,rho)": ["Anano", "f_incl", "r_incl_nm", "rho_c"],
    "Vacancy strength (s2)": ["s2"],
    "Dislocations (ND,BD,gamma,A)": ["ND_cm2", "BD_nm", "gamma_G", "A"],
    "Planar faults (A_SF, d_SF)": ["A_SF", "d_SF_nm"],
    "Resonance (CR, nu0)": ["CR", "nu0_THz"],
    "Four-phonon (B4)": ["B4"],
}


def analyse_sample(name, p, comp, Texp, kexp, bounds, settings, notes):
    pf, active, fitinfo = run_fit(p, comp, Texp, kexp, bounds, settings, notes, name)
    E = build_E(pf, comp, notes)
    if not active:
        raise ValueError(f"[{name}] no active scattering mechanism - check the switches and inputs.")
    if fitinfo and fitinfo.get("keys") and 2 * len(fitinfo["keys"]) > len(kexp):
        notes.append(f"WARNING [{name}]: {len(fitinfo['keys'])} parameters are fitted to only {len(kexp)} data points - a very good R2 can then be overfitting, "
                     f"not physics. Switch off mechanisms you cannot justify, or add data.")
    if fitinfo and fitinfo.get("unc"):
        for kk, d in fitinfo["unc"].items():
            if d["status"] in ("free", "at bound"):
                notes.append(f"WARNING [{name}]: fitted parameter {kk} is {d['status']} - {d['note']}.")
            elif d["status"] == "poor":
                notes.append(f"NOTE [{name}]: parameter {kk} is only roughly determined (about +/-{100 * (d['rel_err'] or 0):.0f} %).")
        cp = fitinfo.get("corr_pairs", [])
        if cp:
            pairs_txt = ", ".join(f"{a_}/{b_}" for a_, b_, _c in cp[:6]) + (" ..." if len(cp) > 6 else "")
            notes.append(f"WARNING [{name}]: these fitted strengths are almost interchangeable (|correlation| > 0.95): {pairs_txt}. The data cannot separate them - "
                         f"fix some strengths as inputs, switch a mechanism off, or measure over a wider temperature range.")
    Ta, ka = np.asarray(Texp, float), np.asarray(kexp, float)
    if len(ka) >= 4 and np.argmin(ka) < len(ka) - 1 and ka[-1] > 1.08 * ka.min() and Ta[-1] > Ta[np.argmin(ka)]:
        notes.append(f"WARNING [{name}]: measured kappa_L rises again above {Ta[np.argmin(ka)]:.0f} K (minimum {ka.min():.3g}, last point {ka[-1]:.3g} W/mK). "
                     f"This is usually a bipolar contribution or a phase transition - a Debye-Callaway model without it cannot follow the upturn. "
                     f"Restrict the fit to the lower temperatures or use data from a single phase.")
    NEEDS = {"NI": "f_incl, r_incl_nm, rho_matrix, rho_incl", "VAC": "f_vac (or carrier density n_cm3 / Hall data)", "DC": "ND_cm2 (dislocation density)",
             "DS": "ND_cm2, BD_nm, gamma_G", "SF": "d_SF_nm (fault spacing)", "RES": "nu0_THz (resonance frequency)", "EP": "carrier density n_cm3 or Hall data (RH_cm3C)"}
    for m_ in MECHS:
        if int(fnum(p.get(MECH_FLAG[m_]), 0)) == 1 and m_ not in active and m_ in NEEDS:
            notes.append(f"WARNING [{name}]: {MECH_NAMES[m_]} ({m_}) is switched ON but NOT used - missing input: {NEEDS[m_]}. Fill it in (left panel, section 4 / input sheet) to include it.")
    nT = int(settings["T_points"])
    Tg = np.linspace(Texp.min(), Texp.max(), nT)
    kfull = kappa_T(E, Tg, active)
    kexpmodel = kappa_T(E, Texp, active)
    stats = fit_stats(kexp, kexpmodel)
    n_below = int(np.sum(np.asarray(kexp) < 0.98 * E["kmin"]))
    if n_below >= 1 and int(fnum(E.get("kmin_floor"), 1)) == 1:
        notes.append(f"WARNING [{name}]: {n_below} of {len(kexp)} measured kappa_L values are below kappa_min = {E['kmin']:.3f} W/mK "
                     f"(computed from vL, vT and atoms per volume). The model cannot go below this floor, so R2 is poor. Check vL / vT / N_atoms_cell / V_cell_A3, "
                     f"the Lorenz number (kappa_L may be over-subtracted), or set kmin_floor = 0.")
    without = {m: kappa_T(E, Tg, active, drop=m) for m in active}
    # contribution of each mechanism: relative increase of kappa when removed
    contrib_T = {m: (without[m] - kfull) / np.maximum(without[m], 1e-12) * 100 for m in active}
    contrib_mean = {m: float(np.mean(contrib_T[m])) for m in active}
    only = {}
    # spectral
    T0 = fnum(settings.get("spectral_T_K"), float(np.median(Texp)))
    spec = spectral(E, T0, active)
    lay = spectral_layers(E, T0, active)
    return dict(name=name, p=pf, E=E, active=active, fitinfo=fitinfo, Tg=Tg, kfull=kfull, Texp=Texp, kexp=kexp,
                kexp_model=kexpmodel, stats=stats, without=without, contrib_T=contrib_T, contrib_mean=contrib_mean,
                T0=T0, spec=spec, lay=lay)


def analyse_pair(ref, tgt, settings):
    """Sequential-perturbation deconvolution (paper, Methods): move ONE group of parameters from the reference
    (e.g. pristine) value to the target (e.g. doped) value, others kept at reference."""
    Er, Et = ref["E"], tgt["E"]
    act = [m for m in MECHS if m in set(ref["active"]) | set(tgt["active"])]
    Tlo = max(ref["Texp"].min(), tgt["Texp"].min())
    Thi = min(ref["Texp"].max(), tgt["Texp"].max())
    if Thi <= Tlo:
        Tlo, Thi = ref["Texp"].min(), ref["Texp"].max()
    Tg = np.linspace(Tlo, Thi, int(settings["T_points"]))
    kr = kappa_T(Er, Tg, act)
    kt = kappa_T(Et, Tg, act)
    tot = kr - kt
    rows = []
    curves = {}
    group_mech = {"Carrier conc. n (electron-phonon)": ["EP"], "Vacancies (f_vac)": ["VAC"], "Point defects (Gamma)": ["PD"],
                  "Umklapp (Um)": ["U"], "Normal processes (NP)": ["N"], "Electron-phonon strength (Ceph)": ["EP"],
                  "Grain size (L)": ["B"], "Inclusions (Anano,f,r,rho)": ["NI"], "Vacancy strength (s2)": ["VAC"],
                  "Dislocations (ND,BD,gamma,A)": ["DC", "DS"], "Planar faults (A_SF, d_SF)": ["SF"],
                  "Resonance (CR, nu0)": ["RES"], "Four-phonon (B4)": ["FP"]}
    for g, keys in SWAP_GROUPS.items():
        if g in group_mech and not any(m in act for m in group_mech[g]):
            continue
        diff = False
        E2 = dict(Er)
        for k in keys:
            a, b = Er.get(k), Et.get(k)
            if a is None or b is None:
                continue
            if abs(a - b) > 1e-9 * max(abs(a), abs(b), 1e-300):
                diff = True
            E2[k] = b
        if "n_cm3" in keys and Et.get("n_curve") is not None:
            E2["n_curve"] = Et["n_curve"]
            diff = True
        if not diff:
            continue
        km = kappa_T(E2, Tg, act)
        curves[g] = km
        ok = np.abs(tot) > 1e-3 * np.max(np.abs(tot)) if np.any(np.abs(tot) > 0) else np.zeros_like(tot, bool)
        pct = np.where(ok, (kr - km) / np.where(ok, tot, 1) * 100, np.nan)
        rows.append((g, float(np.nanmean(pct)), float(np.nanmean((kr - km) / kr * 100)), pct))
    s = sum(r[1] for r in rows)
    out = dict(ref=ref["name"], tgt=tgt["name"], Tg=Tg, kref=kr, ktgt=kt, curves=curves, rows=rows,
               total_reduction_pct=float(np.mean((kr - kt) / kr * 100)), sum_pct=s)
    return out


# ----------------------------------------------------------------------------- plots
def style_ax(ax):
    ax.grid(alpha=0.25)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def plot_fit(R, path):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.5, 3.9), gridspec_kw={"width_ratios": [2, 1]})
    a1.plot(R["Texp"], R["kexp"], "o", color="k", ms=6, label="experiment")
    a1.plot(R["Tg"], R["kfull"], "-", color="#1f77b4", lw=2.2, label="Debye-Callaway model")
    a1.axhline(R["E"]["kmin"], ls="--", color="#ff7f0e", lw=1.3, label="kappa_min")
    a1.set_xlabel("Temperature (K)")
    a1.set_ylabel(r"$\kappa_{latt}$ (W m$^{-1}$ K$^{-1}$)")
    a1.set_title(f"{R['name']}:  chi2 = {R['stats']['chi2']:.3g},  R2 = {R['stats']['r2']:.3f}", fontsize=10)
    a1.legend(frameon=False, fontsize=8)
    style_ax(a1)
    res = (R["kexp"] - R["kexp_model"]) / R["kexp"] * 100
    a2.axhline(0, color="gray", lw=1)
    a2.plot(R["Texp"], res, "o-", color="#d62728", ms=4)
    a2.set_xlabel("Temperature (K)")
    a2.set_ylabel("Residual (exp-model)/exp (%)")
    a2.set_title("Residuals", fontsize=10)
    style_ax(a2)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def plot_without(R, path):
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    ax.plot(R["Texp"], R["kexp"], "o", color="k", ms=5, label="experiment", zorder=5)
    ax.plot(R["Tg"], R["kfull"], "-", color="k", lw=2.4, label="full model")
    for m in R["active"]:
        ax.plot(R["Tg"], R["without"][m], "--", color=MECH_COLOR[m], lw=1.6, label=f"without {MECH_NAMES[m]}")
    ax.axhline(R["E"]["kmin"], ls=":", color="gray", lw=1.2, label="kappa_min")
    ax.set_xlabel("Temperature (K)")
    ax.set_ylabel(r"$\kappa_{latt}$ (W m$^{-1}$ K$^{-1}$)")
    ax.set_title("What happens to kappa if one mechanism is switched off", fontsize=10)
    ax.legend(frameon=False, fontsize=7, ncol=2)
    style_ax(ax)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def plot_contrib(R, path):
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    ms = sorted(R["active"], key=lambda m: R["contrib_mean"][m])
    vals = [R["contrib_mean"][m] for m in ms]
    ax.barh([MECH_NAMES[m] for m in ms], vals, color=[MECH_COLOR[m] for m in ms])
    for i, v in enumerate(vals):
        ax.text(v + 0.5, i, f"{v:.1f}%", va="center", fontsize=8)
    ax.set_xlabel("Average % of kappa that this mechanism removes (over the T range)")
    ax.set_title(f"{R['name']}: strength of each scattering channel", fontsize=10)
    style_ax(ax)
    ax.set_xlim(0, max(vals) * 1.2 + 1)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def plot_tau(R, path):
    nu, rr, tot, ks, cum = R["spec"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.5, 3.9))
    for m, v in rr.items():
        a1.loglog(nu, v, color=MECH_COLOR[m], lw=1.6, label=MECH_NAMES[m])
    a1.loglog(nu, tot, "k-", lw=2.4, label="total (Matthiessen)")
    a1.set_xlabel("Frequency (THz)")
    a1.set_ylabel(r"Scattering rate $\tau^{-1}$ (s$^{-1}$)")
    a1.set_title(f"Scattering rates at {R['T0']:.0f} K", fontsize=10)
    a1.legend(frameon=False, fontsize=7)
    style_ax(a1)
    a2.plot(nu, cum / cum[-1] * 100, color="#1f77b4", lw=2)
    a2.set_xlabel("Frequency (THz)")
    a2.set_ylabel("Cumulative kappa (%)")
    a2.set_title("Which phonon frequencies carry the heat?", fontsize=10)
    a2.set_ylim(0, 102)
    style_ax(a2)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def plot_overview(results, path):
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    for i, R in enumerate(results):
        c = COLORS[i % len(COLORS)]
        ax.plot(R["Texp"], R["kexp"], "o", color=c, ms=5)
        ax.plot(R["Tg"], R["kfull"], "-", color=c, lw=2, label=R["name"])
    ax.set_xlabel("Temperature (K)")
    ax.set_ylabel(r"$\kappa_{latt}$ (W m$^{-1}$ K$^{-1}$)")
    ax.set_title("All samples: experiment (points) and model (lines)", fontsize=10)
    ax.legend(frameon=False, fontsize=8)
    style_ax(ax)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


MARKERS = ["o", "s", "^", "D", "v", "P", "X", "<", ">", "h"]
PASTEL = ["#c6dbef", "#fdd0a2", "#c7e9c0", "#dadaeb", "#fcbba1", "#d9d9d9", "#fee391", "#b3e2cd", "#f4c7e3", "#d4e6a5", "#c9b8e8", "#f7d6a0"]
LAYER_DARK = ["#08519c", "#a63603", "#006d2c", "#54278f", "#99000d", "#252525", "#8c6d00", "#0b6e4f", "#a1187a", "#4d7c0f", "#5b3fa0", "#b45309"]


# ----------------------------------------------------------------------------- graph styling
MECH_DARK = {"N": "#7f7f7f", "U": "#08519c", "PD": "#a63603", "B": "#006d2c", "EP": "#54278f", "NI": "#0e7c86",
             "VAC": "#99000d", "DC": "#8c6d00", "DS": "#b45309", "SF": "#a1187a", "RES": "#4d7c0f", "FP": "#252525"}
OKABE = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000", "#999999", "#882255", "#44AA99", "#117733"]
VIVID = ["#e6194b", "#3cb44b", "#4363d8", "#f58231", "#911eb4", "#008080", "#f032e6", "#9a6324", "#800000", "#808000", "#000075", "#469990"]
SOFT = ["#6baed6", "#fd8d3c", "#74c476", "#9e9ac8", "#fb6a4a", "#969696", "#fdae6b", "#66c2a4", "#df65b0", "#a1d99b", "#bcbddc", "#fdd0a2"]
GREYS = ["#000000", "#555555", "#8a8a8a", "#b0b0b0", "#2b2b2b", "#707070", "#9a9a9a", "#c4c4c4", "#404040", "#606060", "#808080", "#a0a0a0"]
LEGEND_LOCS = ["below", "best", "upper right", "upper left", "lower left", "lower right", "center right", "off"]

DEFAULT_STYLE = {
    "preset": "Classic", "font": "DejaVu Sans", "fs_label": 11, "fs_tick": 9, "fs_legend": 8.5, "fs_title": 10, "fs_annot": 9,
    "bg": "#ffffff", "fg": "#000000", "grid": True, "grid_alpha": 0.2, "tick_dir": "out", "box": False, "dpi": 130,
    "palette": list(COLORS), "mech_colors": dict(MECH_DARK), "sample_colors": {}, "hide_layers": [],
    "g1_w": 6.6, "g1_h": 4.8, "g1_title": "", "g1_xlabel": "Temperature (K)", "g1_ylabel": r"$\kappa_{lattice}$ (W m$^{-1}$ K$^{-1}$)",
    "g1_meas_lw": 2.2, "g1_model_lw": 2.0, "g1_ms": 7.5, "g1_dashed": True, "g1_markers": True, "g1_r2": True,
    "g1_resid": False, "g1_xmin": None, "g1_xmax": None, "g1_ymin": 0.0, "g1_ymax": None, "g1_legend": "best", "g1_legend_frame": False,
    "g2_w": 7.2, "g2_h": 4.8, "g2_title": "", "g2_xlabel": "Frequency (THz)", "g2_ylabel": r"$\kappa_s$ (W m$^{-1}$ K$^{-1}$ THz$^{-1}$)",
    "g2_y2label": r"% of total $\kappa_L$ (cumulative)", "g2_line_lw": 1.8, "g2_fill": True, "g2_fill_alpha": 0.95, "g2_fill_mix": 0.78,
    "g2_cum": True, "g2_cum_color": "#ff7f0e", "g2_cum_lw": 1.2, "g2_star": 9.0, "g2_marks": True, "g2_cross": True, "g2_inactive": True,
    "g2_xmin": None, "g2_xmax": None, "g2_ymax": None, "g2_legend": "below", "g2_legend_frame": False,
}
STYLE_PRESETS = {
    "Classic": {},
    "Publication": {"font": "DejaVu Serif", "grid": False, "tick_dir": "in", "box": True, "palette": OKABE, "g1_model_lw": 1.4,
                   "mech_colors": dict(zip(["N", "U", "PD", "B", "EP", "NI", "VAC", "DC", "DS", "SF", "RES", "FP"], ["#999999"] + OKABE[:11])),
                   "g2_cum_color": "#000000", "g2_fill_mix": 0.82, "dpi": 300},
    "Vivid": {"palette": VIVID, "g1_meas_lw": 2.8, "g1_model_lw": 1.8, "g1_ms": 7.5, "g2_line_lw": 2.4, "g2_fill_mix": 0.6, "bg": "#fbfbfd",
              "mech_colors": dict(zip(["N", "U", "PD", "B", "EP", "NI", "VAC", "DC", "DS", "SF", "RES", "FP"], ["#7f7f7f"] + VIVID[:11]))},
    "Soft pastel": {"palette": SOFT, "g1_meas_lw": 2.0, "g2_fill_mix": 0.55, "g2_fill_alpha": 0.9, "grid_alpha": 0.12, "bg": "#fffdf9",
                    "mech_colors": dict(zip(["N", "U", "PD", "B", "EP", "NI", "VAC", "DC", "DS", "SF", "RES", "FP"], ["#aaaaaa"] + SOFT[:11]))},
    "Dark": {"bg": "#1b1f27", "fg": "#e8eaed", "palette": VIVID, "grid_alpha": 0.15, "g2_fill_mix": 0.25, "g2_cum_color": "#ffd166",
             "mech_colors": dict(zip(["N", "U", "PD", "B", "EP", "NI", "VAC", "DC", "DS", "SF", "RES", "FP"], ["#9aa0a6", "#4dabf7", "#ff922b", "#51cf66", "#b197fc", "#22b8cf", "#ff6b6b", "#fcc419", "#f783ac", "#e599f7", "#a9e34b", "#ced4da"]))},
    "Greyscale (print)": {"palette": GREYS, "g2_cum_color": "#000000", "g2_fill_mix": 0.88, "grid": False,
                          "mech_colors": dict(zip(["N", "U", "PD", "B", "EP", "NI", "VAC", "DC", "DS", "SF", "RES", "FP"], ["#999999"] + GREYS[:11]))},
}


def make_style(preset="Classic", **over):
    """Complete style dict: defaults, then the preset, then any individual changes."""
    import copy
    st = copy.deepcopy(DEFAULT_STYLE)
    for k, v in copy.deepcopy(STYLE_PRESETS.get(preset, {})).items():
        st[k] = v
    st["preset"] = preset
    for k, v in over.items():
        if k in ("mech_colors", "sample_colors") and isinstance(v, dict):
            st[k] = {**st[k], **v}
        else:
            st[k] = v
    return st


def _blend(hex_color, mix):
    """Mix a colour with the background-ish white (mix=0 -> the colour itself, 1 -> white)."""
    from matplotlib.colors import to_rgb
    r, g, b = to_rgb(hex_color)
    return (r + (1 - r) * mix, g + (1 - g) * mix, b + (1 - b) * mix)


def _style_axes(ax, st, grid=True):
    ax.set_facecolor(st["bg"])
    for sp in ax.spines.values():
        sp.set_color(st["fg"])
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(bool(st["box"]))
    ax.tick_params(axis="both", direction=st["tick_dir"], labelsize=st["fs_tick"], colors=st["fg"])
    ax.xaxis.label.set_color(st["fg"])
    ax.yaxis.label.set_color(st["fg"])
    ax.title.set_color(st["fg"])
    if grid and st["grid"]:
        ax.grid(alpha=st["grid_alpha"], color="#808080")
    else:
        ax.grid(False)


def _place_legend(ax, handles, loc, st, ncol=None, title=None, frame=False, below_dy=-0.15):
    if loc == "off" or not handles:
        return None
    kw = dict(frameon=bool(frame), fontsize=st["fs_legend"], labelcolor=st["fg"])
    if title:
        kw["title"], kw["title_fontsize"] = title, st["fs_legend"] - 0.5
    if loc == "below":
        leg = ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, below_dy), ncol=ncol or min(len(handles), 6), **kw)
    else:
        leg = ax.legend(handles=handles, loc=loc, ncol=ncol or 1, **kw)
    if leg is not None:
        if title:
            leg.get_title().set_color(st["fg"])
        if frame:
            leg.get_frame().set_facecolor(st["bg"])
            leg.get_frame().set_edgecolor(st["fg"])
    return leg


def draw_overview(fig, results, st, title=None):
    """Graph 1 on a matplotlib Figure: measured kappa_L (solid) and model (dashed + markers), all samples."""
    from matplotlib.lines import Line2D
    import matplotlib as _m
    with _m.rc_context({"font.family": st["font"]}):
        fig.clear()
        fig.set_facecolor(st["bg"])
        if st.get("g1_resid"):
            ax, axr = fig.subplots(2, 1, sharex=True, gridspec_kw={"height_ratios": [3.2, 1], "hspace": 0.08})
            axr.axhline(0, color=st["fg"], lw=0.8)
            for i, R in enumerate(results):
                c = st["sample_colors"].get(R["name"], st["palette"][i % len(st["palette"])])
                axr.plot(R["Texp"], (np.asarray(R["kexp_model"]) / np.asarray(R["kexp"]) - 1) * 100, "o-", color=c, ms=4, lw=0.9)
            axr.set_ylabel("Model - meas. (%)", fontsize=max(st["fs_label"] - 2, 6))
            axr.set_xlabel(st["g1_xlabel"], fontsize=st["fs_label"])
            _style_axes(axr, st)
        else:
            ax = fig.add_subplot(111)
            axr = None
        handles = []
        for i, R in enumerate(results):
            c = st["sample_colors"].get(R["name"], st["palette"][i % len(st["palette"])])
            mk = MARKERS[i % len(MARKERS)] if st["g1_markers"] else None
            ax.plot(R["Texp"], R["kexp"], "-", color=c, lw=st["g1_meas_lw"])
            ax.plot(R["Tg"], R["kfull"], "--" if st["g1_dashed"] else "-", color=c, lw=st["g1_model_lw"])   # smooth model curve
            ax.plot(R["Texp"], R["kexp_model"], linestyle="none", color=c, marker=mk,
                    ms=st["g1_ms"], mfc=c, mec=st["bg"], mew=0.6)                                          # model at the measured temperatures
            lab = f"{R['name']}  (R$^2$={R['stats']['r2']:.3f})" if st["g1_r2"] else str(R["name"])
            if len(results) > 1:
                handles.append(Line2D([0], [0], color=c, lw=st["g1_meas_lw"], label=lab))
        if len(results) == 1:
            # one sample: two entries only, in the sample colour (no duplicate grey keys)
            R = results[0]; c = st["sample_colors"].get(R["name"], st["palette"][0])
            r2txt = f"  (R$^2$={R['stats']['r2']:.3f})" if st["g1_r2"] else ""
            handles = [Line2D([0], [0], color=c, lw=st["g1_meas_lw"], label="Measured"),
                       Line2D([0], [0], color=c, lw=st["g1_model_lw"], ls="--" if st["g1_dashed"] else "-",
                              marker="o" if st["g1_markers"] else None, ms=5, label="Debye-Callaway model" + r2txt)]
        else:
            handles += [Line2D([0], [0], color="0.45", lw=st["g1_meas_lw"], label="Solid line: measured"),
                        Line2D([0], [0], color="0.45", lw=st["g1_model_lw"], ls="--" if st["g1_dashed"] else "-", marker="o" if st["g1_markers"] else None,
                               ms=5, label="Dashed line + markers: model")]
        if axr is None:
            ax.set_xlabel(st["g1_xlabel"], fontsize=st["fs_label"])
        else:
            ax.tick_params(labelbottom=False)
        ax.set_ylabel(st["g1_ylabel"], fontsize=st["fs_label"])
        ax.set_xlim(st["g1_xmin"], st["g1_xmax"])
        ax.set_ylim(st["g1_ymin"], st["g1_ymax"])
        _style_axes(ax, st)
        _place_legend(ax, handles, st["g1_legend"], st, frame=st["g1_legend_frame"], below_dy=-0.15 if axr is None else -0.05)
        t = st["g1_title"] or title
        if t:
            ax.set_title(t, fontsize=st["fs_title"])
        if axr is None:
            fig.tight_layout()
    return ax


def draw_compare(fig, results, st):
    """Which mechanism lowers kappa_L how much, sample by sample: grouped bars of the mean % of kappa removed by each active channel
    (left) and kappa_L at the middle temperature of the common range (right)."""
    import matplotlib as _m
    with _m.rc_context({"font.family": st["font"]}):
        fig.clear()
        fig.set_facecolor(st["bg"])
        ax, ax2 = fig.subplots(1, 2, gridspec_kw={"width_ratios": [2.6, 1]})
        mechs = [m for m in MECHS if any(m in R["contrib_mean"] for R in results) and m not in st["hide_layers"]]
        n, w = len(results), 0.8 / max(len(results), 1)
        for i, R in enumerate(results):
            c = st["sample_colors"].get(R["name"], st["palette"][i % len(st["palette"])])
            vals = [R["contrib_mean"].get(m, 0.0) for m in mechs]
            ax.bar(np.arange(len(mechs)) + (i - (n - 1) / 2) * w, vals, w * 0.92, color=c, label=R["name"], edgecolor=st["bg"], lw=0.5)
        ax.set_xticks(np.arange(len(mechs)))
        ax.set_xticklabels(mechs, fontsize=st["fs_tick"])
        ax.set_ylabel("Mean % of $\\kappa_L$ removed by the channel", fontsize=st["fs_label"])
        ax.set_title("Contribution of each mechanism", fontsize=st["fs_title"])
        _style_axes(ax, st)
        if n > 1:
            ax.legend(fontsize=st["fs_legend"], frameon=st["g1_legend_frame"], labelcolor=st["fg"])
        Tlo, Thi = max(R["Texp"].min() for R in results), min(R["Texp"].max() for R in results)
        if Thi < Tlo:
            Tlo, Thi = min(R["Texp"].min() for R in results), max(R["Texp"].max() for R in results)
        Tm = 0.5 * (Tlo + Thi)
        meas = [float(np.interp(Tm, R["Texp"], R["kexp"])) for R in results]
        mod = [float(np.interp(Tm, R["Tg"], R["kfull"])) for R in results]
        x = np.arange(n)
        cols = [st["sample_colors"].get(R["name"], st["palette"][i % len(st["palette"])]) for i, R in enumerate(results)]
        ax2.bar(x - 0.2, meas, 0.38, color=cols, edgecolor=st["bg"], label="Measured")
        ax2.bar(x + 0.2, mod, 0.38, color=cols, alpha=0.5, hatch="//", edgecolor=st["fg"], lw=0.4, label="Model")
        ax2.set_xticks(x)
        ax2.set_xticklabels([R["name"] for R in results], rotation=30, ha="right", fontsize=st["fs_tick"] - 1)
        ax2.set_ylabel("$\\kappa_L$ at %.0f K (W m$^{-1}$ K$^{-1}$)" % Tm, fontsize=st["fs_label"])
        ax2.set_title("Measured vs model", fontsize=st["fs_title"])
        _style_axes(ax2, st)
        fig.tight_layout()
    return ax


def export_graph_data(results, folder):
    """CSV files with the numbers behind every graph, for re-plotting in Origin / Excel."""
    import os
    os.makedirs(folder, exist_ok=True)
    out = []
    rows = []
    for R in results:
        for t, km, mm in zip(R["Texp"], R["kexp"], R["kexp_model"]):
            rows.append(dict(Sample=R["name"], T_K=t, kappa_L_measured=km, kappa_L_model=mm, residual_pct=(mm / km - 1) * 100))
    f = os.path.join(folder, "Graph1_kappa_vs_T.csv"); pd.DataFrame(rows).to_csv(f, index=False); out.append(f)
    for R in results:
        L = R["lay"]
        d = {"frequency_THz": L["nu"]}
        for nm, _mm, y in L["layers"]:
            d["kappa_s_layer_" + str(nm)] = y
        d["kappa_s_full"] = L["full"]
        d["cumulative_pct"] = L["pct"]
        safe = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in str(R["name"]))
        f = os.path.join(folder, f"Graph2_spectral_{safe}.csv"); pd.DataFrame(d).to_csv(f, index=False); out.append(f)
    rows = [dict(Sample=R["name"], **{m: R["contrib_mean"].get(m, float("nan")) for m in MECHS}) for R in results]
    f = os.path.join(folder, "Mechanism_contribution_pct.csv"); pd.DataFrame(rows).to_csv(f, index=False); out.append(f)
    rows = []
    for R in results:
        for kk, d in ((R["fitinfo"] or {}).get("unc") or {}).items():
            rows.append(dict(Sample=R["name"], Parameter=kk, Value=d["value"], Low=d["low"], High=d["high"], Status=d["status"]))
    if rows:
        f = os.path.join(folder, "Fitted_parameters_with_uncertainty.csv"); pd.DataFrame(rows).to_csv(f, index=False); out.append(f)
    return out


def plot_compare(results, path, style=None):
    from matplotlib.figure import Figure
    st = style or make_style("Classic")
    fig = Figure(figsize=(9.5, 4.6))
    draw_compare(fig, results, st)
    fig.savefig(path, dpi=st["dpi"], facecolor=st["bg"], bbox_inches="tight")


def draw_spectral(fig, R, st):
    """Graph 2 on a Figure: kappa_s(nu) for cumulative mechanism layers + cumulative-% line, 50/90 % marks, B=PD crossover.
    Each mechanism keeps ITS OWN colour (set in the style) in every sample; inactive mechanisms can be listed greyed in the legend."""
    from matplotlib.lines import Line2D
    import matplotlib as _m
    L = R["lay"]
    nu = L["nu"]
    with _m.rc_context({"font.family": st["font"]}):
        fig.clear()
        fig.set_facecolor(st["bg"])
        ax = fig.add_subplot(111)
        prev = np.zeros_like(nu)
        layers = L["layers"]
        handles = []
        for i, (lab, mechs, ks) in enumerate(layers):
            m = lab.split("+")[-1]
            if m in st["hide_layers"]:
                continue
            dark = st["mech_colors"].get(m, st["palette"][i % len(st["palette"])])
            if st["g2_fill"]:
                ax.fill_between(nu, prev, ks, color=_blend(dark, st["g2_fill_mix"]), alpha=st["g2_fill_alpha"], lw=0, zorder=1)
            ax.plot(nu, ks, color=dark, lw=st["g2_line_lw"], zorder=3)
            handles.append(Line2D([0], [0], color=dark, lw=st["g2_line_lw"], label=(m if i == 0 else "+" + m)))
            prev = ks
        if st["g2_inactive"]:
            active_set = set(R["active"])
            for m in ["U"] + LAYER_ORDER:
                if m not in active_set:
                    handles.append(Line2D([0], [0], color="#9a9a9a", lw=1.2, ls=":", label=f"{m} (off)"))
        ymax = max(l[2].max() for l in layers)
        ymax_plot = st["g2_ymax"] if st["g2_ymax"] else ymax * 1.12
        ax.set_ylim(0, ymax_plot)
        ax.set_xlim(st["g2_xmin"] if st["g2_xmin"] is not None else nu[0], st["g2_xmax"] if st["g2_xmax"] else nu[-1])
        ax.set_xlabel(st["g2_xlabel"], fontsize=st["fs_label"])
        ax.set_ylabel(st["g2_ylabel"], fontsize=st["fs_label"])
        _style_axes(ax, st)
        _place_legend(ax, handles, st["g2_legend"], st, ncol=min(len(handles), 6) if st["g2_legend"] == "below" else 1,
                      title="cumulative layers: each curve adds the named mechanism to those below\n(normal processes always included; dotted = switched off)",
                      frame=st["g2_legend_frame"], below_dy=-0.15)
        if st["g2_cum"]:
            ax2 = ax.twinx()
            cc = st["g2_cum_color"]
            step = max(1, len(nu) // 14)
            ax2.plot(nu, L["pct"], "-", color=cc, lw=st["g2_cum_lw"], alpha=0.95, zorder=4)
            if st["g2_star"] > 0:
                ax2.plot(nu[::step], L["pct"][::step], "*", color=cc, ms=st["g2_star"], mec=st["fg"], mew=0.4, zorder=5)
            ax2.set_ylim(0, 105)
            ax2.set_ylabel(st["g2_y2label"], color=cc, fontsize=st["fs_label"])
            ax2.tick_params(axis="y", colors=cc, labelsize=st["fs_tick"], direction=st["tick_dir"])
            ax2.spines["top"].set_visible(False)
            for sp in ("left", "bottom"):
                ax2.spines[sp].set_visible(False)
            ax2.spines["right"].set_color(cc)
            if st["g2_marks"]:
                xr = ax.get_xlim()[1]
                for pc, f in ((50, L["f50"]), (90, L["f90"])):
                    ax2.plot([nu[0], f], [pc, pc], ":", color=cc, lw=1)
                    ax2.plot([f, f], [0, pc], ":", color=cc, lw=1)
                    ax2.annotate(f"{pc}%: {f:.2f} THz", xy=(f, pc), xytext=(0.04 * xr, pc + 3),
                                 ha="left", fontsize=st["fs_annot"], color=cc, arrowprops=dict(arrowstyle="->", color=cc, lw=0.9))
        if st["g2_cross"] and L["cross"] is not None:
            ax.axvline(L["cross"], color=st["fg"], ls="--", lw=1.1, zorder=2)
            ax.text(L["cross"], ymax * 1.07, f" B=PD: {L['cross']:.2f} THz", fontsize=st["fs_annot"] - 1, va="center", ha="left", color=st["fg"])
            ax.text(L["cross"] * 0.5, ymax * 1.02, "B > PD", fontsize=st["fs_annot"] - 1, ha="center", style="italic", color=st["fg"])
            ax.text(min(L["cross"] * 1.5, nu[-1] * 0.93), ymax * 1.02, "PD > B", fontsize=st["fs_annot"] - 1, ha="center", style="italic", color=st["fg"])
        ax.set_title(st["g2_title"] or f"{R['name']} at {R['T0']:.0f} K", fontsize=st["fs_title"])
        fig.tight_layout()
    return ax


def plot_kappa_all(results, path, title=None, style=None):
    """Graph 1 saved as an image (style = dict from make_style, or None for the default look)."""
    from matplotlib.figure import Figure
    st = style or make_style()
    fig = Figure(figsize=(st["g1_w"], st["g1_h"]))
    draw_overview(fig, results, st, title)
    fig.savefig(path, dpi=st["dpi"], facecolor=st["bg"])


def plot_spectral(R, path, style=None):
    """Graph 2 saved as an image."""
    from matplotlib.figure import Figure
    st = style or make_style()
    fig = Figure(figsize=(st["g2_w"], st["g2_h"]))
    draw_spectral(fig, R, st)
    fig.savefig(path, dpi=st["dpi"], facecolor=st["bg"], bbox_inches="tight")


def plot_pair(D, path):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"width_ratios": [1.3, 1]})
    a1.plot(D["Tg"], D["kref"], "k-", lw=2.4, label=f"{D['ref']} (reference)")
    a1.plot(D["Tg"], D["ktgt"], "-", color="#d62728", lw=2.4, label=f"{D['tgt']} (target)")
    for i, (g, km) in enumerate(D["curves"].items()):
        a1.plot(D["Tg"], km, "--", color=COLORS[(i + 2) % len(COLORS)], lw=1.4, label=f"only {g.split(' (')[0]}")
    a1.set_xlabel("Temperature (K)")
    a1.set_ylabel(r"$\kappa_{latt}$ (W m$^{-1}$ K$^{-1}$)")
    a1.legend(frameon=False, fontsize=7)
    a1.set_title("Change one parameter group at a time", fontsize=10)
    style_ax(a1)
    rows = sorted(D["rows"], key=lambda r: r[1])
    a2.barh([r[0].split(" (")[0] for r in rows], [r[1] for r in rows], color="#4c72b0")
    for i, r in enumerate(rows):
        a2.text(max(r[1], 0) + 1, i, f"{r[1]:.1f}%", va="center", fontsize=8)
    a2.axvline(0, color="gray", lw=1)
    a2.set_xlabel("% of the total kappa reduction")
    a2.set_title("Deconvolution", fontsize=10)
    style_ax(a2)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def plot_transport(name, df, path):
    cols = list(df.columns)
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.4))
    if "Seebeck_uVK" in cols:
        axs[0].plot(df["T_K"], df["Seebeck_uVK"], "o-", color="#1f77b4")
        axs[0].set_ylabel("S (uV/K)")
    if "sigma_Sm" in cols:
        axs[1].plot(df["T_K"], df["sigma_Sm"] / 100, "o-", color="#2ca02c")
        axs[1].set_ylabel("sigma (S/cm)")
    if "zT" in cols:
        axs[2].plot(df["T_K"], df["zT"], "o-", color="#d62728")
        axs[2].set_ylabel("zT")
    for a in axs:
        a.set_xlabel("T (K)")
        style_ax(a)
    fig.suptitle(name, fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


# ----------------------------------------------------------------------------- Excel output
EXPLAIN_EQ = [
    ("Eq. 3", "kappa_latt(T) = k^4 T^3 /(2 pi^2 hbar^3 vs) * Integral_0^(Theta_D/T) x^4 e^x/(e^x-1)^2 * tau_total dx", "Debye-Callaway: adds up the heat carried by every phonon frequency. This is what is fitted to your data."),
    ("Eq. 4,5", "Theta_D = (hbar/k)(6 pi^2 N/V)^(1/3) vs ;  vs = [ (1/3)(1/vL^3 + 2/vT^3) ]^(-1/3)", "Debye temperature and mean sound velocity from the unit cell and the measured sound velocities."),
    ("Eq. 6", "1/tau_total = sum of all 1/tau_i (Matthiessen)", "Scattering channels add up as rates: the fastest one dominates."),
    ("Eq. 7", "1/tau_N = NP * w^a * T^c", "Normal phonon-phonon collisions (redistribute momentum, no thermal resistance by themselves)."),
    ("Eq. 8", "1/tau_U = Um * w^2 * T * exp(-Theta_D/(b T))", "Umklapp phonon-phonon scattering: the intrinsic limit at high T. Grows with anharmonicity."),
    ("Eq. 9", "1/tau_B = vs / L", "Grain boundaries: smaller grains = more scattering of long-wavelength phonons."),
    ("Eq. 12-15", "1/tau_PD = Vatom w^4 Gamma /(4 pi vs^3); Gamma = Gamma_mass + eps*Gamma_strain", "Point defects (alloying, doping): mass difference and size mismatch of atoms on the same site. Strong at high frequency."),
    ("Eq. 18", "1/tau_EP = Ceph * n * w^2", "Phonons scattered by free carriers: matters in heavily doped samples."),
    ("Eq. 19,20", "1/tau_NI = Anano f (vs/r) rho_c^2 w^4", "Nano-precipitates: depends on volume fraction f, radius r and density contrast."),
    ("Eq. 22,23", "1/tau_vac = f_vac * 3 Vatom w^4 s^2 /(pi vs^3);  f_vac = n Vcell /(N q)", "Vacancies (missing atoms). NOTE: V_atom added to the printed Eq. 22 to make the units s^-1."),
    ("Eq. 24", "1/tau_DC = ND Vatom^(4/3) w^3 / vs^2", "Dislocation core."),
    ("Eq. 26", "1/tau_DS = A BD^2 ND gamma^2 w^2 / vs^2", "Dislocation strain field. B_D in m, N_D entered in cm^-2 as given; A (0-10) absorbs the remaining unit factors."),
    ("Eq. 27,28", "kappa_glass = (1.21/3) kB n^(2/3) (2vT+vL);  kappa_diff = (0.76/3) kB n^(2/3) (2vT+vL)", "Lowest possible kappa_latt (Cahill / diffuson). The model is not allowed to go below it."),
]


def write_workbook(path, results, pairs_res, trans_out, settings, notes, img_dir, imgs, derived_info):
    import xlsxwriter
    wb = xlsxwriter.Workbook(path, {"nan_inf_to_errors": True})
    F = dict(
        title=wb.add_format({"bold": True, "font_size": 15, "font_color": "#1F3864"}),
        h=wb.add_format({"bold": True, "bg_color": "#1F3864", "font_color": "white", "border": 1, "text_wrap": True, "valign": "vcenter"}),
        sec=wb.add_format({"bold": True, "bg_color": "#D9E2F3", "border": 1}),
        t=wb.add_format({"border": 1, "text_wrap": True, "valign": "top"}),
        n=wb.add_format({"border": 1, "num_format": "0.000"}),
        n2=wb.add_format({"border": 1, "num_format": "0.00"}),
        sci=wb.add_format({"border": 1, "num_format": "0.000E+00"}),
        b=wb.add_format({"bold": True}),
        cap=wb.add_format({"italic": True, "font_color": "#555555", "text_wrap": True, "valign": "top"}),
        warn=wb.add_format({"font_color": "#9C0006", "bg_color": "#FFC7CE", "text_wrap": True}),
        ok=wb.add_format({"bg_color": "#E2EFDA", "border": 1, "text_wrap": True}),
    )
    # --- README
    ws = wb.add_worksheet("README")
    ws.set_column(0, 0, 14)
    ws.set_column(1, 1, 70)
    ws.set_column(2, 2, 75)
    ws.write(0, 0, "Debye-Callaway lattice thermal conductivity - results", F["title"])
    lines = [
        "Model and equations follow Kahiu & Lee, npj Comput. Mater. 12, 118 (2026), doi:10.1038/s41524-026-01992-4.",
        "Sheets:  Figures (the two main graphs)  |  Summary (one row per sample)  |  S_<sample> (fit, parameters, curves, frequency-resolved data)  |  Contributions  |  Deconvolution (pristine -> doped)  |  Transport (derived n, mobility, Lorenz number, kappa_e, kappa_L, PF, zT)  |  Notes.",
        "GRAPH 1: kappa_lattice, Debye-Callaway model (dashed + markers) vs measurement (solid), all samples in one plot.   GRAPH 2 (one per sample): frequency-resolved kappa_s(nu) with cumulative scattering layers U, U+PD, U+PD+B, ...; orange stars (right axis) = cumulative % of the total kappa_L; dashed vertical line = frequency where boundary scattering equals point-defect scattering (B=PD); 50% and 90% = frequencies below which 50% / 90% of the heat is carried.",
        "Lattice thermal conductivity of the data: kappa_L = kappa_total - L*sigma*T (L from the single-parabolic-band model using the Seebeck coefficient, unless a Lorenz number is supplied or another method is chosen in Settings). A measured kappa_latt column, if given, is used directly. Carrier concentration n(T)=1/(e|R_H|) enters the electron-phonon term.",
        "Scattering strengths left blank for a switched-ON mechanism are fitted automatically; values you type stay fixed. Images are embedded in the sheets and also saved as PNG in the output_images folder.",
        "Fit quality: chi2 = Pearson chi-square sum[(exp-model)^2/model] (W/mK); RMSE in W/mK; MAPE in %; R2 = coefficient of determination. The optimiser minimises the sum of squared relative residuals.",
        "Mechanism strength = average % by which kappa_latt rises if that mechanism alone is switched off (large = important). Percentages do not add to 100 because the channels interact (Matthiessen).",
        "Deconvolution = paper's sequential perturbation: one parameter group of the reference sample is replaced by the target sample's value, all others unchanged; the kappa change is expressed as % of the total reduction (averaged over T).",
    ]
    for i, l in enumerate(lines):
        ws.merge_range(2 + i, 0, 2 + i, 2, l, F["t"])
        ws.set_row(2 + i, 32)
    r0 = 2 + len(lines) + 1
    ws.write(r0, 0, "Equation", F["h"])
    ws.write(r0, 1, "Formula", F["h"])
    ws.write(r0, 2, "Meaning in one line", F["h"])
    for i, (a, b, c) in enumerate(EXPLAIN_EQ):
        ws.write(r0 + 1 + i, 0, a, F["t"])
        ws.write(r0 + 1 + i, 1, b, F["t"])
        ws.write(r0 + 1 + i, 2, c, F["t"])
        ws.set_row(r0 + 1 + i, 32)

    # --- Figures (the two main graphs)
    ws = wb.add_worksheet("Figures")
    ws.set_column(0, 0, 3)
    ws.write(0, 1, "The two main graphs", F["title"])
    ov = imgs.get("overview")
    row = 2
    ws.merge_range(row, 1, row, 12, "GRAPH 1 - Lattice thermal conductivity: measured (solid lines) vs Debye-Callaway model (dashed lines with markers) for all samples. R2 of every sample is in the legend.", F["cap"])
    ws.set_row(row, 32)
    if ov:
        ws.insert_image(row + 1, 1, ov, {"x_scale": 0.9, "y_scale": 0.9})
    row += 28
    for R in results:
        L = R["lay"]
        cross = f"; B = PD crossover at {L['cross']:.2f} THz" if L["cross"] is not None else ""
        ws.merge_range(row, 1, row, 12, f"GRAPH 2 - {R['name']} at {R['T0']:.0f} K: heat carried per THz for cumulative scattering layers ({', '.join(l[0] for l in L['layers'])}). "
                       f"Orange stars (right axis) = cumulative % of the total kappa_L: 50% of the heat is carried below {L['f50']:.2f} THz, 90% below {L['f90']:.2f} THz{cross}.", F["cap"])
        ws.set_row(row, 46)
        ws.insert_image(row + 1, 1, imgs[R["name"]]["spec"], {"x_scale": 0.9, "y_scale": 0.9})
        row += 28

    # --- Summary
    ws = wb.add_worksheet("Summary")
    heads = ["Sample", "N points", "T range (K)", "chi2", "RMSE (W/mK)", "MAPE (%)", "R2", "vs (m/s)", "Theta_D (K)", "kappa_min (W/mK)",
             "kappa_exp @Tmin", "kappa_exp @Tmax", "Gamma", "Gamma_mass", "Gamma_strain", "f_vac", "Um", "NP", "Ceph", "Anano", "s2", "A", "eps",
             "Active mechanisms", "Fitted parameters", "Dominant mechanism", "f50 (THz)", "f90 (THz)", "B=PD crossover (THz)", "Spectral T (K)"]
    ws.set_row(0, 34)
    for j, h in enumerate(heads):
        ws.write(0, j, h, F["h"])
    ws.set_column(0, 0, 22)
    ws.set_column(1, len(heads) - 1, 13)
    ws.set_column(23, 25, 34)
    for i, R in enumerate(results, start=1):
        E, p = R["E"], R["p"]
        dom = max(R["contrib_mean"], key=R["contrib_mean"].get)
        vals = [R["name"], len(R["Texp"]), f"{R['Texp'].min():.0f}-{R['Texp'].max():.0f}", R["stats"]["chi2"], R["stats"]["rmse"], R["stats"]["mape"], R["stats"]["r2"],
                E["vs"], E["theta"], E["kmin"], R["kexp"][0], R["kexp"][-1], E.get("Gamma"), E.get("Gamma_m"), E.get("Gamma_s"), E.get("fvac"),
                fnum(p.get("Um")), fnum(p.get("NP")), fnum(p.get("Ceph")), fnum(p.get("Anano")), fnum(p.get("s2")), fnum(p.get("A")),
                fnum(p.get("eps")), ", ".join(R["active"]), ", ".join(R["fitinfo"]["keys"]) if R["fitinfo"] else "(none fitted)", MECH_NAMES[dom],
                R["lay"]["f50"], R["lay"]["f90"], R["lay"]["cross"], R["T0"]]
        for j, v in enumerate(vals):
            if v is None:
                ws.write_blank(i, j, None, F["t"])
            elif isinstance(v, str):
                ws.write(i, j, v, F["t"])
            else:
                ws.write_number(i, j, v, F["sci"] if (abs(v) < 1e-2 and v != 0) or abs(v) > 1e5 else F["n"])
    ov = imgs.get("overview")
    if ov:
        ws.write(len(results) + 3, 0, "Graph 1: measured kappa_L (solid) and Debye-Callaway model (dashed with markers), all samples.", F["cap"])
        ws.insert_image(len(results) + 4, 0, ov, {"x_scale": 0.9, "y_scale": 0.9})

    # --- per sample
    for R in results:
        name = R["name"]
        ws = wb.add_worksheet(sheet_name("S_", name))
        ws.set_column(0, 0, 30)
        ws.set_column(1, 3, 16)
        ws.set_column(4, 4, 46)
        ws.set_column(5, 16, 14)
        ws.write(0, 0, f"Sample: {name}", F["title"])
        st = R["stats"]
        ws.write(2, 0, "FIT QUALITY", F["sec"])
        for j, (k, v, tip) in enumerate([("chi2 (Pearson)", st["chi2"], "smaller = better"), ("RMSE (W/mK)", st["rmse"], "typical misfit"),
                                         ("MAPE (%)", st["mape"], "mean abs. % error"), ("R2", st["r2"], "1 = perfect"),
                                         ("kappa_min (W/mK)", R["E"]["kmin"], "lowest possible kappa_latt (selected model)"),
                                         ("Theta_D (K)", R["E"]["theta"], "Debye temperature from Eq. 4"), ("vs (m/s)", R["E"]["vs"], "mean sound velocity")]):
            ws.write(3 + j, 0, k, F["t"])
            ws.write_number(3 + j, 1, v, F["n"] if abs(v) > 1e-2 else F["sci"])
            ws.write(3 + j, 2, tip, F["t"])
        r = 12
        ws.write(r, 0, "PARAMETERS USED", F["sec"])
        ws.write(r, 1, "Value", F["h"])
        ws.write(r, 2, "Unit", F["h"])
        ws.write(r, 3, "Status", F["h"])
        ws.write(r, 4, "Meaning", F["h"])
        info = {k: (u, d) for k, u, d, _ in PARAM_TABLE if not k.startswith("#")}
        fitted = set(R["fitinfo"]["keys"]) if R["fitinfo"] else set()
        rr = r + 1
        show = ["N_atoms_cell", "V_cell_A3", "vL_ms", "vT_ms", "L_um", "n_cm3", "NP", "Um", "Gamma", "eps", "Ceph", "Anano", "s2", "A",
                "f_incl", "r_incl_nm", "f_vac", "ND_cm2", "BD_nm", "gamma_G", "a_exp", "b_umklapp", "c_exp"]
        Eall = R["E"]
        for k in show:
            if k == "Gamma":
                v = Eall.get("Gamma")
            elif k == "f_vac":
                v = Eall.get("fvac")
            else:
                v = fnum(R["p"].get(k))
            if v is None:
                continue
            kk = "eps" if (k == "Gamma" and "eps" in fitted) else k
            status = "FITTED" if (k in fitted or kk in fitted) else ("computed" if k in ("Gamma", "f_vac") and not isnum(R["p"].get(k)) else "input")
            ws.write(rr, 0, k, F["t"])
            ws.write_number(rr, 1, v, F["sci"] if (abs(v) < 1e-2 or abs(v) > 1e5) and v != 0 else F["n"])
            ws.write(rr, 2, info.get(k, ("", ""))[0], F["t"])
            ws.write(rr, 3, status, F["ok"] if status == "FITTED" else F["t"])
            ws.write(rr, 4, info.get(k, ("", ""))[1], F["t"])
            rr += 1
        if "eps" in fitted:
            ws.write(rr, 0, "eps (fitted)", F["t"])
            ws.write_number(rr, 1, R["p"]["eps"], F["n"])
            ws.write(rr, 3, "FITTED", F["ok"])
            ws.write(rr, 4, "Strain-field parameter that scales the size-mismatch part of Gamma.", F["t"])
            rr += 1
        ws.write(rr, 0, "Active mechanisms", F["t"])
        ws.merge_range(rr, 1, rr, 4, ", ".join(MECH_NAMES[m] for m in R["active"]), F["t"])
        rr += 2
        # contributions table
        ws.write(rr, 0, "MECHANISM STRENGTH", F["sec"])
        ws.write(rr, 1, "avg % kappa removed", F["h"])
        ws.write(rr, 2, "kappa @300K-ish w/o it", F["h"])
        rr += 1
        iT = int(np.argmin(np.abs(R["Tg"] - 300)))
        for m in sorted(R["active"], key=lambda m: -R["contrib_mean"][m]):
            ws.write(rr, 0, MECH_NAMES[m], F["t"])
            ws.write_number(rr, 1, R["contrib_mean"][m], F["n2"])
            ws.write_number(rr, 2, R["without"][m][iT], F["n"])
            rr += 1
        rr += 1
        # curves table
        ws.write(rr, 0, "MODEL CURVES (smooth)", F["sec"])
        rr += 1
        heads = ["T (K)", "kappa_model", "kappa_min"] + [f"kappa w/o {m}" for m in R["active"]] + [f"% removed by {m}" for m in R["active"]]
        for j, h in enumerate(heads):
            ws.write(rr, j, h, F["h"])
        ws.set_row(rr, 30)
        for i, T in enumerate(R["Tg"]):
            row = [T, R["kfull"][i], R["E"]["kmin"]] + [R["without"][m][i] for m in R["active"]] + [R["contrib_T"][m][i] for m in R["active"]]
            for j, v in enumerate(row):
                ws.write_number(rr + 1 + i, j, v, F["n"])
        rr2 = rr + len(R["Tg"]) + 3
        ws.write(rr2, 0, "EXPERIMENT vs MODEL AT YOUR TEMPERATURES", F["sec"])
        rr2 += 1
        for j, h in enumerate(["T (K)", "kappa_exp", "kappa_model", "residual %"]):
            ws.write(rr2, j, h, F["h"])
        for i, T in enumerate(R["Texp"]):
            ws.write_number(rr2 + 1 + i, 0, T, F["n"])
            ws.write_number(rr2 + 1 + i, 1, R["kexp"][i], F["n"])
            ws.write_number(rr2 + 1 + i, 2, R["kexp_model"][i], F["n"])
            ws.write_number(rr2 + 1 + i, 3, (R["kexp"][i] - R["kexp_model"][i]) / R["kexp"][i] * 100, F["n2"])
        rr3 = rr2 + len(R["Texp"]) + 3
        # spectral table (frequency-resolved layers)
        Ly = R["lay"]
        nu = Ly["nu"]
        ws.write(rr3, 0, f"FREQUENCY-RESOLVED kappa_s AT {R['T0']:.0f} K  (W m^-1 K^-1 THz^-1)", F["sec"])
        rr3 += 1
        heads = ["Frequency (THz)"] + [f"kappa_s {l[0]}" for l in Ly["layers"]] + ["cumulative % of kappa_L"] + [f"1/tau {m} (s^-1)" for m in Ly["rates"]]
        for j, h in enumerate(heads):
            ws.write(rr3, j, h, F["h"])
        ws.set_row(rr3, 30)
        step = max(1, len(nu) // 100)
        for i, idx in enumerate(range(0, len(nu), step)):
            row = [nu[idx]] + [l[2][idx] for l in Ly["layers"]] + [Ly["pct"][idx]] + [Ly["rates"][m][idx] for m in Ly["rates"]]
            for j, v in enumerate(row):
                ws.write_number(rr3 + 1 + i, j, float(v), F["sci"] if j > len(Ly["layers"]) + 1 else F["n"])
        # images to the right
        im = imgs[name]
        col = 18
        ws.set_column(col - 1, col - 1, 3)
        caps = [
            ("fit", "Graph 1 - kappa_lattice: measured (solid) vs Debye-Callaway model (dashed with markers)."),
            ("spec", f"Graph 2 - frequency-resolved kappa_s at {R['T0']:.0f} K with cumulative scattering layers; orange stars = cumulative % of kappa_L (right axis); 50%: {R['lay']['f50']:.2f} THz, 90%: {R['lay']['f90']:.2f} THz."),
            ("contrib", "Extra - strength of each scattering mechanism (average % of kappa removed by it)."),
            ("without", "Extra - kappa versus temperature with ONE mechanism removed at a time."),
            ("tau", f"Extra - scattering rate of every channel vs frequency at {R['T0']:.0f} K."),
        ]
        row = 2
        for key, cap in caps:
            if key not in im:
                continue
            ws.merge_range(row, col, row, col + 9, cap, F["cap"])
            ws.set_row(row, 32)
            ws.insert_image(row + 1, col, im[key], {"x_scale": 0.85, "y_scale": 0.85})
            row += 26

    # --- Mechanisms (all nine phonon-scattering channels)
    ws = wb.add_worksheet("Mechanisms")
    MECH_DESC = {
        "N": ("Eq. 7", "Phonon-phonon collisions that conserve momentum: no thermal resistance by themselves, but they redistribute phonon momentum."),
        "U": ("Eq. 8", "Phonon-phonon collisions that do not conserve momentum (reciprocal-lattice vector involved): dominant at high temperature, directly creates thermal resistance."),
        "B": ("Eq. 9", "Scattering by grain boundaries: significant at low temperature or small grain size."),
        "PD": ("Eq. 12-15", "Scattering by substitutional / interstitial atoms through mass difference and strain-field (size) difference."),
        "EP": ("Eq. 18", "Interaction of phonons with charge carriers (electrons / holes); uses the measured n(T)."),
        "NI": ("Eq. 19-20", "Scattering by nano-scale second-phase inclusions (volume fraction, radius, density contrast)."),
        "VAC": ("Eq. 22-23", "Scattering by vacancies."),
        "DC": ("Eq. 24", "Scattering by the atomic-scale distortion near the dislocation core."),
        "DS": ("Eq. 26", "Scattering by the long-range elastic strain field around dislocations."),
        "SF": ("NEW (phenomenological)", "Scattering by stacking faults / planar faults / out-of-phase boundaries: rate = A_SF (vs/d_SF) (w/w_D)^2."),
        "RES": ("NEW (Pohl form)", "Resonant scattering of acoustic phonons by a localised (rattler / low-lying optical) mode at w0: CR w^2 w0^2 / ((w0^2-w^2)^2 + (eta w0 w)^2)."),
        "FP": ("NEW (scaling form)", "Four-phonon processes, whose rate grows as T^2 (three-phonon: T): rate = B4 w^2 T^2. Only meaningful at high T."),
    }
    need_txt = {"N": "NP (default value or fixed)", "U": "Um (fitted if blank)", "B": "L_um (grain size)", "PD": "Composition sheet (or Gamma)",
                "EP": "Hall n(T) or n_cm3; Ceph (fitted if blank)", "NI": "f_incl, r_incl_nm, rho_matrix, rho_incl; Anano", "VAC": "s2; f_vac or n_cm3",
                "DC": "ND_cm2", "DS": "ND_cm2, BD_nm, gamma_G; A",
                "SF": "d_SF_nm (TEM); A_SF (fitted if blank)", "RES": "nu0_THz (Raman / neutron / DFT); CR (fitted if blank)", "FP": "use_FP = 1; B4 (fitted if blank)"}
    ws.set_column(0, 0, 4)
    ws.set_column(1, 1, 28)
    ws.set_column(2, 2, 11)
    ws.set_column(3, 3, 80)
    ws.set_column(4, 4, 42)
    ws.set_column(5, 5 + len(results), 18)
    ws.write(0, 1, "All nine phonon-scattering mechanisms of the Debye-Callaway model", F["title"])
    hd = ["#", "Mechanism", "Equation", "What it is", "Inputs needed"] + [R["name"] for R in results]
    for j, h in enumerate(hd):
        ws.write(2, j, h, F["h"])
    ws.set_row(2, 30)
    for i, m in enumerate(MECHS):
        ws.write(3 + i, 0, i + 1, F["t"])
        ws.write(3 + i, 1, MECH_NAMES[m], F["t"])
        ws.write(3 + i, 2, MECH_DESC[m][0], F["t"])
        ws.write(3 + i, 3, MECH_DESC[m][1], F["t"])
        ws.write(3 + i, 4, need_txt[m], F["t"])
        for j, R in enumerate(results):
            ws.write(3 + i, 5 + j, f"ON  ({R['contrib_mean'][m]:.1f}% of kappa)" if m in R["active"] else "off (inputs missing / switched off)", F["ok"] if m in R["active"] else F["t"])
        ws.set_row(3 + i, 34)
    ws.write(13, 1, "A mechanism that has all its inputs is switched on automatically (set use_<X> = 0 in 'Parameters' to force it off). Percentages = average rise of kappa_L if that channel alone is removed.", F["cap"])

    # --- Contributions overview
    ws = wb.add_worksheet("Contributions")
    ws.set_column(0, 0, 22)
    ws.set_column(1, 12, 20)
    ws.write(0, 0, "Average % of kappa_latt removed by each scattering mechanism", F["title"])
    ws.write(1, 0, "Larger = this mechanism lowers kappa more. Channels interact, so rows do not sum to 100%.", F["cap"])
    ws.write(3, 0, "Sample", F["h"])
    for j, m in enumerate(MECHS):
        ws.write(3, 1 + j, MECH_NAMES[m], F["h"])
    ws.set_row(3, 34)
    for i, R in enumerate(results):
        ws.write(4 + i, 0, R["name"], F["t"])
        for j, m in enumerate(MECHS):
            if m in R["contrib_mean"]:
                ws.write_number(4 + i, 1 + j, R["contrib_mean"][m], F["n2"])
            else:
                ws.write(4 + i, 1 + j, "off", F["t"])

    # --- Deconvolution
    if pairs_res:
        ws = wb.add_worksheet("Deconvolution")
        ws.set_column(0, 0, 36)
        ws.set_column(1, 8, 17)
        ws.write(0, 0, "Pristine -> doped deconvolution (sequential perturbation, paper Methods)", F["title"])
        row = 2
        for D in pairs_res:
            ws.write(row, 0, f"{D['ref']}  ->  {D['tgt']}", F["sec"])
            row += 1
            ws.write(row, 0, "Average total kappa reduction (%)", F["t"])
            ws.write_number(row, 1, D["total_reduction_pct"], F["n2"])
            row += 1
            for j, h in enumerate(["Parameter group changed", "% of total reduction", "kappa change (% of kappa_ref)"]):
                ws.write(row, j, h, F["h"])
            ws.set_row(row, 30)
            row += 1
            for g, pct, pct2, _ in sorted(D["rows"], key=lambda r: -abs(r[1])):
                ws.write(row, 0, g, F["t"])
                ws.write_number(row, 1, pct, F["n2"])
                ws.write_number(row, 2, pct2, F["n2"])
                row += 1
            ws.write(row, 0, "Sum of the groups (%)", F["t"])
            ws.write_number(row, 1, D["sum_pct"], F["n2"])
            ws.write(row, 2, "Values do not need to add to 100% (non-linear coupling of channels).", F["cap"])
            row += 2
            pk = "pair_" + D["ref"] + "_" + D["tgt"]
            if pk in imgs:
                ws.write(row, 0, "Image: left = kappa curves when ONE parameter group is moved from reference to target; right = share of the total reduction.", F["cap"])
                ws.insert_image(row + 1, 0, imgs[pk], {"x_scale": 0.85, "y_scale": 0.85})
                row += 24
            heads = ["T (K)", "kappa_ref", "kappa_target"] + [g.split(" (")[0] for g in D["curves"]]
            for j, h in enumerate(heads):
                ws.write(row, j, h, F["h"])
            ws.set_row(row, 30)
            for i, T in enumerate(D["Tg"]):
                vals = [T, D["kref"][i], D["ktgt"][i]] + [D["curves"][g][i] for g in D["curves"]]
                for j, v in enumerate(vals):
                    ws.write_number(row + 1 + i, j, v, F["n"])
            row += len(D["Tg"]) + 4

    # --- Transport
    if trans_out:
        ws = wb.add_worksheet("Transport")
        ws.set_column(0, 12, 16)
        ws.write(0, 0, "Derived electronic/thermal transport (kappa_e = L sigma T ; kappa_latt = kappa_total - kappa_e ; zT = S^2 sigma T / kappa)", F["title"])
        row = 2
        for name, df in trans_out.items():
            ws.write(row, 0, name, F["sec"])
            row += 1
            for j, h in enumerate(df.columns):
                ws.write(row, j, h, F["h"])
            ws.set_row(row, 30)
            for i in range(len(df)):
                for j, c in enumerate(df.columns):
                    v = df[c].iloc[i]
                    if np.isfinite(v):
                        ws.write_number(row + 1 + i, j, float(v), F["sci"] if (abs(v) > 1e5 or (abs(v) < 1e-2 and v != 0)) else F["n"])
            row += len(df) + 2
            if ("trans_" + name) in imgs:
                ws.insert_image(row, 0, imgs["trans_" + name], {"x_scale": 0.8, "y_scale": 0.8})
                row += 19

    # --- Fit uncertainty
    ws = wb.add_worksheet("Fit_uncertainty")
    ws.set_column(0, 0, 26); ws.set_column(1, 1, 10); ws.set_column(2, 5, 14); ws.set_column(6, 6, 90)
    ws.write(0, 0, "Fitted parameters with 1-sigma ranges (linearised least squares)", F["title"])
    ws.write(1, 0, "'free' = the data cannot determine the value; 'at bound' = sits on the edge of its allowed range; 'n/a' = no spare data points. Correlated pairs cannot be separated by these data.", F["cap"])
    for j, hd in enumerate(["Sample", "Parameter", "Value", "Lower (-1 sigma)", "Upper (+1 sigma)", "Status", "Comment"]):
        ws.write(3, j, hd, F["h"])
    rr = 4
    for R in results:
        fi = R["fitinfo"]
        if not fi or not fi.get("unc"):
            continue
        for kk, d in fi["unc"].items():
            ws.write(rr, 0, R["name"], F["t"]); ws.write(rr, 1, kk, F["t"])
            for j, key in ((2, "value"), (3, "low"), (4, "high")):
                if d.get(key) is None:
                    ws.write(rr, j, "-", F["t"])
                else:
                    ws.write_number(rr, j, d[key], F["sci"] if (abs(d[key]) < 1e-2 or abs(d[key]) > 1e5) and d[key] != 0 else F["n"])
            ws.write(rr, 5, d["status"], F["ok"] if d["status"] == "ok" else F["warn"]); ws.write(rr, 6, d["note"], F["t"])
            rr += 1
        for a_, b_, c_ in fi.get("corr_pairs", []):
            ws.write(rr, 0, R["name"], F["t"]); ws.write(rr, 1, f"{a_} / {b_}", F["t"]); ws.write(rr, 5, "correlated", F["warn"])
            ws.write(rr, 6, f"correlation {c_:+.2f}: cannot be separated", F["t"]); rr += 1
    if rr == 4:
        ws.write(4, 0, "No parameters were fitted.", F["t"])

    # --- Notes
    ws = wb.add_worksheet("Notes")
    ws.set_column(0, 0, 130)
    ws.write(0, 0, "Notes and warnings from this run", F["title"])
    allnotes = list(notes) + list(derived_info)
    if not allnotes:
        allnotes = ["No warnings."]
    for i, nline in enumerate(allnotes):
        ws.write(2 + i, 0, nline, F["warn"] if ("missing" in nline or "skipped" in nline or "WARNING" in nline) else F["t"])
    wb.close()


# ----------------------------------------------------------------------------- template / dummy data
def make_template(path, advanced=False):
    """Create the input Excel file (with synthetic DUMMY data that the tool itself generates)."""
    import xlsxwriter
    wb = xlsxwriter.Workbook(path)
    h = wb.add_format({"bold": True, "bg_color": "#1F3864", "font_color": "white", "border": 1, "text_wrap": True, "valign": "vcenter"})
    sec = wb.add_format({"bold": True, "bg_color": "#D9E2F3", "border": 1})
    t = wb.add_format({"border": 1, "text_wrap": True, "valign": "top"})
    inp = wb.add_format({"border": 1, "bg_color": "#FFF2CC"})
    inp_s = wb.add_format({"border": 1, "bg_color": "#FFF2CC", "num_format": "0.000E+00"})
    note = wb.add_format({"italic": True, "font_color": "#9C0006", "text_wrap": True})
    ttl = wb.add_format({"bold": True, "font_size": 13, "font_color": "#1F3864"})

    # dummy sample definitions (synthetic; replace with your own values)
    base = dict(N_atoms_cell=15, V_cell_A3=506.6, vL_ms=2900, vT_ms=1700, q_vac=2, a_exp=2, b_umklapp=2, c_exp=1,
                use_N=1, use_U=1, use_B=1, use_PD=1, use_EP=1, use_NI=1, use_VAC=1, use_DC=1, use_DS=1, use_FP=1, nu0_THz=1.0, CR=1e11, B4=4e-21, d_SF_nm=20.0, A_SF=0.8,
                f_incl=0.01, r_incl_nm=20.0, rho_matrix=7.7, rho_incl=6.5, s2=0.5, Anano=1e-49, ND_cm2=1e10, BD_nm=0.45, gamma_G=1.5, A=0.5, kmin_model="glass", kmin_floor=1, eps=5)
    truth = {
        "Sample_A_pristine": dict(L_um=3.0, n_cm3=1.0e19, NP=1.0e-24, Um=2.2e-17, Ceph=3.0e-36, eps=5),
        "Sample_B_lowdope": dict(L_um=2.5, n_cm3=4.0e19, NP=1.0e-24, Um=2.6e-17, Ceph=3.0e-36, eps=5),
        "Sample_C_highdope": dict(L_um=2.0, n_cm3=1.2e20, NP=1.0e-24, Um=3.0e-17, Ceph=3.0e-36, eps=5),
    }
    comp_def = {
        "Sample_A_pristine": [("Bi-site", 2, "Bi", 1.0), ("Te-site", 3, "Te", 0.9), ("Te-site", 3, "Se", 0.1)],
        "Sample_B_lowdope": [("Bi-site", 2, "Bi", 0.995), ("Bi-site", 2, "Pb", 0.005), ("Te-site", 3, "Te", 0.9), ("Te-site", 3, "Se", 0.1)],
        "Sample_C_highdope": [("Bi-site", 2, "Bi", 0.985), ("Bi-site", 2, "Pb", 0.015), ("Te-site", 3, "Te", 0.9), ("Te-site", 3, "Se", 0.1)],
    }
    if not advanced:      # simple file: only PD (from composition), U, B, N, EP are active
        base.update(use_NI=0, use_VAC=0, use_DC=0, use_DS=0, use_FP=0, use_RES=0, use_SF=0, eps=1)
        for t_ in truth.values():
            t_["eps"] = 1
    names = list(truth)
    # synthetic DUMMY measurements generated from the model itself (SPB for S, sigma = e n mu, kappa_total = kappa_L + L sigma T)
    rng = np.random.default_rng(7)
    Tdat = np.arange(300, 501, 25.0)
    dummy_el = {   # n0 (cm^-3), mu0 (cm2/Vs at 300 K), band mass, carrier type
        "Sample_A_pristine": (1.0e19, 250.0, 1.1, "n"),
        "Sample_B_lowdope": (4.0e19, 180.0, 1.0, "p"),
        "Sample_C_highdope": (1.2e20, 120.0, 1.0, "p"),
    }
    syn = {}
    for nme in names:
        n0, mu0, ms, typ = dummy_el[nme]
        nT = n0 * (1 + 0.0004 * (Tdat - 300))
        muT = mu0 * (Tdat / 300.0) ** -1.5
        sig_Scm = _E_CHARGE * nT * muT
        eta_ = np.array([float(spb_eta_from_n(n_ * 1e6, T_, ms)) for n_, T_ in zip(nT, Tdat)])
        _, S_tab, L_tab, _ = spb_tables()
        eg = spb_tables()[0]
        S_mag = np.interp(eta_, eg, S_tab) * (1 + 0.01 * rng.standard_normal(len(Tdat)))
        L_ = np.interp(eta_, eg, L_tab)
        sgn = -1.0 if typ == "n" else 1.0
        RH = sgn / (_E_CHARGE * nT)
        p = dict(base)
        p.update(truth[nme])
        p["n_curve"] = (Tdat, nT)
        sites = []
        for site, mult, sp, fr in comp_def[nme]:
            s_ = next((x for x in sites if x["site"] == site), None)
            if s_ is None:
                s_ = {"site": site, "mult": mult, "species": []}
                sites.append(s_)
            s_["species"].append((fr, ELEMENTS[sp][0], ELEMENTS[sp][1]))
        E = build_E(p, sites)
        act = [m for m in MECHS if p.get(MECH_FLAG[m]) == 1 or (m in ('RES', 'SF') and advanced)]
        kl = kappa_T(E, Tdat, act) * (1 + 0.015 * rng.standard_normal(len(Tdat)))
        kt = kl + L_ * sig_Scm * 100.0 * Tdat
        syn[nme] = dict(T=Tdat, kl=kl, kt=kt, sig=sig_Scm, S=sgn * S_mag, RH=RH, E=E, p=p)

    if not advanced:
        import xlsxwriter as _xw
        wb.close()
        wb = _xw.Workbook(path)
        h = wb.add_format({"bold": True, "bg_color": "#1F3864", "font_color": "white", "border": 1, "text_wrap": True, "valign": "vcenter"})
        inp = wb.add_format({"border": 1, "bg_color": "#FFF2CC"})
        note = wb.add_format({"italic": True, "font_color": "#9C0006", "text_wrap": True})
        ws = wb.add_worksheet("Samples")
        for j, hd in enumerate(["Sample", "x_dopant", "Dopant", "y_Se", "V_cell_A3", "N_atoms_cell", "vL_ms", "vT_ms", "L_um"]):
            ws.write(0, j, hd, h)
        ws.set_column(0, 0, 22)
        ws.set_column(1, 8, 14)
        xs = {"Sample_A_pristine": 0.0, "Sample_B_lowdope": 0.01, "Sample_C_highdope": 0.03}
        for i, nme in enumerate(names, start=1):
            vals = [nme, xs[nme], "Pb", 0.3, 506.6, 15, 2900, 1700, truth[nme]["L_um"]]
            for j, v in enumerate(vals):
                (ws.write_string if isinstance(v, str) else ws.write_number)(i, j, v, inp)
        ws.write(len(names) + 2, 0, "ONE ROW PER SAMPLE. x_dopant = dopant atoms per formula unit (Bi2-xPbxTe3-ySey: x); Dopant = element; y_Se = Se per formula unit; "
                 "V_cell_A3 = unit-cell volume from XRD (required). Optional: N_atoms_cell (default 15), vL_ms / vT_ms (blank = Bi2Te3-family values), L_um grain size (blank = boundary scattering skipped). "
                 "The first sample is the reference (pristine) for the pristine -> doped deconvolution.", note)
        ws = wb.add_worksheet("Data")
        heads = ["Sample", "T_K", "kappa_total_WmK", "sigma_Scm", "Seebeck_uVK", "RH_cm3C", "kappa_latt_WmK"]
        for j, hd in enumerate(heads):
            ws.write(0, j, hd, h)
        ws.set_column(0, 0, 22)
        ws.set_column(1, 6, 17)
        r = 1
        for nme in names:
            d_ = syn[nme]
            for i, Tv in enumerate(d_["T"]):
                kl_given = round(float(d_["kl"][i]), 4) if nme != "Sample_C_highdope" else None
                vals = [nme, float(Tv), round(float(d_["kt"][i]), 4), round(float(d_["sig"][i]), 2), round(float(d_["S"][i]), 2),
                        float(f"{d_['RH'][i]:.4g}"), kl_given]
                for j, v in enumerate(vals):
                    if v is None:
                        ws.write_blank(r, j, None, inp)
                    elif isinstance(v, str):
                        ws.write_string(r, j, v, inp)
                    else:
                        ws.write_number(r, j, v, inp)
                r += 1
        ws.write(r + 1, 0, "Put ONLY what you measured; any column may be left empty. Minimum per sample: kappa_latt_WmK, OR kappa_total + sigma + Seebeck (kappa_latt is then derived with the Lorenz number). "
                 "RH_cm3C (Hall) gives n(T), mobility and the electron-phonon term. sigma may also be given as sigma_Sm (S/m). The numbers here are DUMMY.", note)
        ws = wb.add_worksheet("Settings")
        for j, hd in enumerate(["Setting", "Value", "Explanation"]):
            ws.write(0, j, hd, h)
        ws.set_column(0, 0, 20)
        ws.set_column(2, 2, 90)
        for i, (k, v, dsc) in enumerate([x for x in SETTINGS_DEFAULT if x[0] in ("Lorenz_method", "spectral_T_K", "extra_plots")], start=1):
            ws.write(i, 0, k)
            (ws.write_blank(i, 1, None, inp) if v == "" else ws.write(i, 1, v, inp))
            ws.write(i, 2, dsc)
        wb.close()
        return truth

    # ---------- sheet Parameters
    ws = wb.add_worksheet("Parameters")
    ws.set_column(0, 0, 16)
    ws.set_column(1, 1, 11)
    ws.set_column(2, 2, 70)
    ws.set_column(3, 3 + len(names), 20)
    for j, hd in enumerate(["Parameter", "Unit", "What it is (yellow cells = your input; blank = not used / computed)"] + names):
        ws.write(0, j, hd, h)
    ws.freeze_panes(1, 3)
    starts = {"Ceph": 3e-36, "NP": 1e-24}      # Um is left BLANK -> fitted automatically
    fitflags = {n_: {} for n_ in names}
    r = 1
    for key, unit, desc, default in PARAM_TABLE:
        if key.startswith("#"):
            ws.merge_range(r, 0, r, 3 + len(names), key[1:], sec)
            r += 1
            continue
        ws.write(r, 0, key, t)
        ws.write(r, 1, unit, t)
        ws.write(r, 2, desc, t)
        for j, nme in enumerate(names):
            p = dict(base)
            p.update(truth[nme])
            val = None
            if key in ("Ceph", "NP"):
                val = starts[key]
            elif key in ("Um", "n_cm3", "use_NI", "use_VAC", "use_DC", "use_DS", "use_SF", "use_RES"):
                val = None
            elif key == "Gamma" or key == "vs_ms" or key == "f_vac":
                val = None
            elif key == "eps":
                val = 5.0
            elif key.startswith("fit_"):
                val = fitflags[nme].get(key, 0)
            elif key == "L_um":
                val = truth[nme][key]
            elif key in p:
                val = p[key]
            if val is None:
                ws.write_blank(r, 3 + j, None, inp)
            elif isinstance(val, str):
                ws.write_string(r, 3 + j, val, inp)
            else:
                ws.write_number(r, 3 + j, val, inp_s if (abs(val) < 1e-2 and val != 0) or abs(val) > 1e5 else inp)
        r += 1
    ws.data_validation(1, 3, r, 3 + len(names), {"validate": "any"})
    ws.write(r + 1, 0, "DUMMY DATA: all numbers in this file are synthetic examples. Replace them with your own sample values. Add more samples by adding columns to the right.", note)

    # ---------- sheet Exp_kappa (optional; empty in the dummy file)
    ws = wb.add_worksheet("Exp_kappa")
    for j, hd in enumerate(["Sample", "T_K", "kappa_latt_WmK"]):
        ws.write(0, j, hd, h)
    ws.set_column(0, 0, 22)
    ws.set_column(1, 2, 16)
    ws.write(2, 0, "OPTIONAL. Only needed if you have a separate kappa_lattice table (long format: one row per point). Otherwise use the Transport sheet. If a sample appears here, THIS data is used for the fit.", note)

    # ---------- Transport: measured data of all samples
    ws = wb.add_worksheet("Transport")
    heads = ["Sample", "T_K", "kappa_total_WmK", "sigma_Scm", "Seebeck_uVK", "RH_cm3C", "kappa_latt_WmK", "n_cm3", "mobility_cm2Vs", "Lorenz_1e8"]
    for j, hd in enumerate(heads):
        ws.write(0, j, hd, h)
    ws.set_column(0, 0, 22)
    ws.set_column(1, 9, 16)
    r = 1
    for nme in names:
        d_ = syn[nme]
        for i, Tv in enumerate(d_["T"]):
            # samples A and B: a measured kappa_latt column is given; sample C: left blank -> derived as kappa_total - L sigma T
            kl_given = round(float(d_["kl"][i]), 4) if nme != "Sample_C_highdope" else None
            vals = [nme, float(Tv), round(float(d_["kt"][i]), 4), round(float(d_["sig"][i]), 2), round(float(d_["S"][i]), 2),
                    float(f"{d_['RH'][i]:.4g}"), kl_given, None, None, None]
            for j, v in enumerate(vals):
                if v is None:
                    ws.write_blank(r, j, None, inp)
                elif isinstance(v, str):
                    ws.write(r, j, v, inp)
                else:
                    ws.write_number(r, j, v, inp)
            r += 1
    ws.write(r + 1, 0, "Main measured data. Required: kappa_total_WmK, sigma_Scm (or sigma_Sm in S/m), Seebeck_uVK. Hall: RH_cm3C (sign gives n/p type) -> n(T) and Hall mobility. "
             "Optional (blank = derived): kappa_latt_WmK (measured), n_cm3, mobility_cm2Vs, Lorenz_1e8. kappa_L = kappa_total - L sigma T with L from the Seebeck coefficient (single parabolic band).", note)

    # ---------- Composition
    ws = wb.add_worksheet("Composition")
    for j, hd in enumerate(["Sample", "Site", "Multiplicity", "Species", "Fraction_on_site", "Mass_gmol (optional)", "Radius_pm (optional)"]):
        ws.write(0, j, hd, h)
    ws.set_column(0, 6, 20)
    r = 1
    for nme in names:
        for site, mult, sp, fr in comp_def[nme]:
            for j, v in enumerate([nme, site, mult, sp, fr]):
                if isinstance(v, str):
                    ws.write(r, j, v, inp)
                else:
                    ws.write_number(r, j, v, inp)
            ws.write_blank(r, 5, None, inp)
            ws.write_blank(r, 6, None, inp)
            r += 1
    ws.write(r + 1, 0, "Used to compute Gamma (mass + size disorder). Site = a crystallographic site; Multiplicity = atoms of that site per formula unit (Bi2Te3: Bi site = 2, Te site = 3); Fraction_on_site must sum to 1 per site. Mass/Radius are looked up from a built-in table if blank. Delete the rows of a sample and fill 'Gamma' in Parameters to enter Gamma directly.", note)

    # ---------- Pairs
    ws = wb.add_worksheet("Pairs")
    ws.write(0, 0, "Reference_sample", h)
    ws.write(0, 1, "Target_sample", h)
    ws.set_column(0, 1, 24)
    for i, (a, b) in enumerate([("Sample_A_pristine", "Sample_B_lowdope"), ("Sample_A_pristine", "Sample_C_highdope")], start=1):
        ws.write(i, 0, a, inp)
        ws.write(i, 1, b, inp)
    ws.write(4, 0, "Each row = one pristine -> doped deconvolution (which parameter change causes what % of the kappa drop).", note)

    # ---------- Fit bounds
    ws = wb.add_worksheet("Fit_bounds")
    for j, hd in enumerate(["Parameter", "Min", "Max", "Scale (log/linear)"]):
        ws.write(0, j, hd, h)
    ws.set_column(0, 3, 18)
    for i, (k, (lo, hi, sc)) in enumerate(DEFAULT_BOUNDS.items(), start=1):
        ws.write(i, 0, k, t)
        ws.write_number(i, 1, lo, inp_s)
        ws.write_number(i, 2, hi, inp_s)
        ws.write(i, 3, sc, inp)
    ws.write(len(DEFAULT_BOUNDS) + 2, 0, "Search range of the auto-fit (used only for parameters whose fit_* switch is 1).", note)

    # ---------- Settings
    ws = wb.add_worksheet("Settings")
    for j, hd in enumerate(["Setting", "Value", "Explanation"]):
        ws.write(0, j, hd, h)
    ws.set_column(0, 0, 22)
    ws.set_column(1, 1, 12)
    ws.set_column(2, 2, 100)
    for i, (k, v, d) in enumerate(SETTINGS_DEFAULT, start=1):
        ws.write(i, 0, k, t)
        if v == "":
            ws.write_blank(i, 1, None, inp)
        else:
            ws.write(i, 1, v, inp)
        ws.write(i, 2, d, t)
    wb.close()
    return truth


# ----------------------------------------------------------------------------- self test vs paper
def selftest():
    print("Self-test: point-defect parameters against Table 2 of the paper")
    snte = [dict(mult=1, species=[(0.9, ELEMENTS["Sn"][0], ELEMENTS["Sn"][1]), (0.1, ELEMENTS["Ge"][0], ELEMENTS["Ge"][1])]),
            dict(mult=1, species=[(1.0, ELEMENTS["Te"][0], ELEMENTS["Te"][1])])]
    Gm, Gs, G, M = gamma_from_composition(snte, 4)
    print(f"  Sn0.9Ge0.1Te (eps=4):  Gamma_m = {Gm*1e3:.2f}e-3 (paper 6.54e-3)   Gamma_s = {Gs*1e4:.1f}e-4 (paper 31.4e-4)   Gamma = {G*1e3:.2f}e-3 (paper 9.7e-3)")
    g = []
    for sp, x in [("Ge", .85), ("Pd", .05), ("Bi", .06), ("Ga", .04)]:
        g.append((x, ELEMENTS[sp][0], ELEMENTS[sp][1]))
    gete = [dict(mult=1, species=g), dict(mult=1, species=[(1.0, ELEMENTS["Te"][0], ELEMENTS["Te"][1])])]
    Gm, Gs, G, M = gamma_from_composition(gete, 1)
    print(f"  Ge0.85Pd0.05Bi0.06Ga0.04Te (eps=1):  Gamma_m = {Gm*1e3:.1f}e-3 (paper 48.9e-3)   Gamma = {G*1e3:.1f}e-3 (paper 50.6e-3)")
    print("  (the paper's table lists Pd, not Pb, in the GeTe case - the Pd value reproduces the table.)")
    # kappa_min / integral sanity
    p = dict(N_atoms_cell=2, V_cell_A3=2 * 36.0, vL_ms=3400, vT_ms=1900, L_um=50, n_cm3=1e20, NP=0, Um=1e-18, Ceph=1e-38, a_exp=2, b_umklapp=2, c_exp=1,
             use_N=0, use_U=1, use_B=1, use_PD=0, use_EP=1, kmin_floor=1, kmin_model="glass")
    E = build_E(p)
    k = kappa_T(E, [300, 600], ["U", "B", "EP"])
    print(f"  Debye T = {E['theta']:.0f} K, kappa_min(glass) = {E['kmin']:.3f} W/mK, kappa(300,600 K) = {k.round(3)} W/mK")


def check_input(samples, trans, settings=None, comps=None):
    """Pre-flight check of the user's data. Returns a list of (level, text); level is OK / WARNING / ERROR."""
    out = []
    for n in samples:
        df = trans.get(n)
        if df is None or len(df) == 0:
            out.append(("ERROR", f"[{n}] no measured rows found (check the T_K column and the sample name)."))
            continue
        low = {str(c).lower(): c for c in df.columns}

        def col(name):
            c = low.get(name)
            return pd.to_numeric(df[c], errors="coerce").dropna() if c is not None else pd.Series(dtype=float)
        T, kt, sg, Sb, kl = col("t_k"), col("kappa_total_wmk"), col("sigma_scm"), col("seebeck_uvk"), col("kappa_latt_wmk")
        have_kl = len(kl) > 0
        have_el = len(kt) > 0 and len(sg) > 0 and len(Sb) > 0
        if len(T) < 6:
            out.append(("WARNING", f"[{n}] only {len(T)} temperature points - at least 6 are needed for a meaningful temperature dependence. With so few points only ONE or TWO mechanisms can be told apart: treat the fit as a consistency check, not as a mechanism analysis."))
        elif T.max() - T.min() < 50:
            out.append(("WARNING", f"[{n}] temperature range is only {T.max() - T.min():.0f} K - the fit will be poorly constrained."))
        if (T < 0).any():
            out.append(("ERROR", f"[{n}] negative temperatures: T_K must be in kelvin (not degrees C)."))
        if not have_kl and not have_el:
            out.append(("ERROR", f"[{n}] cannot get kappa_L: give kappa_total + sigma + Seebeck, or give kappa_latt directly."))
        if len(sg) and sg.median() > 5e5:
            out.append(("WARNING", f"[{n}] sigma values are huge (median {sg.median():.3g}) - is sigma in S/m instead of S/cm?"))
        if len(Sb) and Sb.abs().median() < 0.5:
            out.append(("WARNING", f"[{n}] Seebeck values are tiny (median {Sb.abs().median():.3g}) - is it in V/K instead of uV/K?"))
        if len(Sb) and Sb.abs().median() > 1500:
            out.append(("WARNING", f"[{n}] Seebeck values are very large (median {Sb.abs().median():.3g}) - check the unit (uV/K expected)."))
        if len(kt) and (kt.median() > 60 or kt.median() < 0.01):
            out.append(("WARNING", f"[{n}] kappa_total median {kt.median():.3g} W/mK looks unusual - check the unit."))
        p = samples[n]
        _els = set(re.findall(r"[A-Z][a-z]?", str((comps or {}).get(n, "")))) if comps else set()
        if (("ag2se" in str(n).lower().replace(" ", "").replace("_", "")) or {"Ag", "Se"} <= _els) and len(T) and T.max() > 400:
            out.append(("WARNING", f"[{n}] Ag2Se has a structural phase transition near 407 K (orthorhombic beta -> cubic alpha). Data above ~400 K belong to a different phase: fit only the beta-phase range."))
        if fnum(p.get("L_um")) is None:
            out.append(("WARNING", f"[{n}] no grain size L_um: grain-boundary scattering is switched off."))
    if not any(l == "ERROR" for l, _ in out):
        out.insert(0, ("OK", f"{len(samples)} sample(s) read; data layout is usable."))
    return out


def check_file(path):
    """Read the input and run the pre-flight check (used by the desktop program right after 'Open')."""
    samples, comps, exp, trans, pairs, settings, bounds, notes = read_input(path)
    return samples, trans, [("NOTE", n) for n in notes] + check_input(samples, trans, settings, comps)


def run_pipeline(inp, out, settings_over=None, mech_over=None, log=print, param_over=None, meta=None):
    """Whole analysis (used by the command line and by the desktop app). Returns a dict with the results."""
    img_dir = os.path.join(os.path.dirname(os.path.abspath(out)), "output_images")
    os.makedirs(img_dir, exist_ok=True)
    log("Reading", inp)
    samples, comps, exp, trans, pairs, settings, bounds, notes = read_input(inp, meta=meta)
    checks = check_input(samples, trans, settings, comps)
    for lvl_, msg_ in checks:
        log(f"  check {lvl_}: {msg_}")
        if lvl_ == "ERROR":
            raise RuntimeError("Input check failed:\n" + "\n".join(m for l, m in checks if l == "ERROR"))
    for k_, v_ in (settings_over or {}).items():
        settings[k_] = v_
    for k_, v_ in (param_over or {}).items():            # extra inputs typed in the desktop program (applied to every sample)
        for sn_ in samples:
            samples[sn_][k_] = v_
    for m_, v_ in (mech_over or {}).items():          # v_ = 0 (off) or 1 (on); None/absent = automatic
        if v_ in (0, 1):
            for sn_ in samples:
                samples[sn_][MECH_FLAG[m_]] = v_
    set_nodes(settings["x_nodes"])
    derived_info = []
    trans_out = {}
    for sname, df in trans.items():
        try:
            trans_out[sname] = transport_derive(df, settings)
        except Exception as e:
            notes.append(f"WARNING: Transport sheet for '{sname}' could not be processed: {e}")
    # carrier concentration n(T) from Hall data -> electron-phonon term
    for sname, d in trans_out.items():
        if sname in samples and "n_cm3" in d.columns:
            ok = np.isfinite(d["n_cm3"].to_numpy(float)) & np.isfinite(d["T_K"].to_numpy(float))
            if ok.sum() >= 1:
                Tn, nn = d["T_K"].to_numpy(float)[ok], d["n_cm3"].to_numpy(float)[ok]
                o = np.argsort(Tn)
                samples[sname]["n_curve"] = (Tn[o], nn[o])
                if not isnum(samples[sname].get("n_cm3")):
                    samples[sname]["n_cm3"] = float(np.mean(nn))
                    derived_info.append(f"{sname}: n(T) taken from the Hall coefficient of the Transport sheet (mean {np.mean(nn):.3g} cm^-3) for electron-phonon scattering.")
                else:
                    derived_info.append(f"{sname}: Transport n(T) overrides the single n_cm3 value in 'Parameters'.")
    # data per sample: Exp_kappa first, then measured/derived kappa_latt of the Transport sheet
    data = {}
    for sname in samples:
        if sname in exp:
            data[sname] = exp[sname]
        elif sname in trans_out and "kappa_latt" in trans_out[sname]:
            d = trans_out[sname]
            T_, k_ = d["T_K"].to_numpy(float), d["kappa_latt"].to_numpy(float)
            ok = np.isfinite(T_) & np.isfinite(k_) & (k_ > 0)
            if ok.sum() < 3:
                notes.append(f"WARNING: sample '{sname}': fewer than 3 usable kappa_latt points from the Transport sheet -> skipped.")
                continue
            data[sname] = (T_[ok], k_[ok])
            how = "measured kappa_latt_WmK column" if "kappa_latt_derived" in d.columns and d.attrs.get("has_given") else "kappa_total - L*sigma*T"
            derived_info.append(f"{sname}: kappa_latt from Transport sheet ({how}); Lorenz number source: {d.attrs.get('lorenz_source', '?')}.")
        else:
            notes.append(f"WARNING: no experimental kappa data for sample '{sname}' -> sample skipped.")
    results = []
    for i, (sname, (Texp, kexp)) in enumerate(data.items(), start=1):
        log(f"[{i}/{len(data)}] {sname}: fitting / analysing ...")
        try:
            R = analyse_sample(sname, samples[sname], comps.get(sname), Texp, kexp, bounds, settings, notes)
        except Exception as e:
            notes.append(f"WARNING: sample '{sname}' skipped: {e}")
            log("   skipped:", e)
            continue
        results.append(R)
        st = R["stats"]
        log(f"   chi2={st['chi2']:.4g}  R2={st['r2']:.4f}  active={R['active']}  fitted={R['fitinfo']['keys'] if R['fitinfo'] else '-'}")
    if not results:
        raise RuntimeError("Nothing could be analysed.\n" + "\n".join(notes))
    by_name = {R["name"]: R for R in results}
    pairs_res = []
    for ref, tgt in pairs:
        if ref in by_name and tgt in by_name:
            pairs_res.append(analyse_pair(by_name[ref], by_name[tgt], settings))
        else:
            notes.append(f"WARNING: pair {ref}->{tgt} skipped (sample not analysed).")
    # images: the two main graphs (+ optional extras)
    log("Drawing images ...")
    extra = int(fnum(settings.get("extra_plots"), 0)) == 1
    imgs = {}
    imgs["overview"] = os.path.join(img_dir, "Fig1_kappa_lattice_model_vs_experiment_ALL.png")
    plot_kappa_all(results, imgs["overview"])
    for R in results:
        s_ = safe_name(R["name"])
        d = {"fit": os.path.join(img_dir, f"{s_}_kappa_lattice.png"), "spec": os.path.join(img_dir, f"Fig2_{s_}_kappa_spectral.png")}
        plot_kappa_all([R], d["fit"], title=R["name"])
        plot_spectral(R, d["spec"])
        if extra:
            for k, fn in (("contrib", plot_contrib), ("without", plot_without), ("tau", plot_tau)):
                d[k] = os.path.join(img_dir, f"{s_}_{k}.png")
                fn(R, d[k])
        imgs[R["name"]] = d
    if extra:
        for D in pairs_res:
            pth = os.path.join(img_dir, f"pair_{safe_name(D['ref'])}_to_{safe_name(D['tgt'])}.png")
            plot_pair(D, pth)
            imgs["pair_" + D["ref"] + "_" + D["tgt"]] = pth
        for sname, df in trans_out.items():
            if "zT" in df.columns:
                pth = os.path.join(img_dir, f"transport_{safe_name(sname)}.png")
                plot_transport(sname, df, pth)
                imgs["trans_" + sname] = pth
    write_workbook(out, results, pairs_res, trans_out, settings, notes, img_dir, imgs, derived_info)
    log("\nDONE.\n  Excel :", out, "\n  Images:", img_dir)
    if notes:
        log("\nNotes:")
        for n in notes:
            log("  -", n)

    return dict(results=results, pairs=pairs_res, trans=trans_out, notes=notes, out=out, img_dir=img_dir, imgs=imgs,
                settings=settings, samples=samples, checks=checks)


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description="Debye-Callaway one-click tool")
    ap.add_argument("--input", default=None)
    ap.add_argument("--output", default=None)
    ap.add_argument("--make-template", action="store_true", help="create a dummy input_data.xlsx")
    ap.add_argument("--make-template-advanced", action="store_true", help="create the full (advanced) dummy input with every parameter")
    ap.add_argument("--make-template-csv", action="store_true", help="write a dummy CSV input folder (Samples.csv, Data.csv, Settings.csv)")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    here = os.path.dirname(os.path.abspath(sys.argv[0]))
    if a.selftest:
        selftest()
        return
    inp = a.input or os.path.join(here, "input_data.xlsx")
    if a.make_template_csv:
        import tempfile
        tmp = os.path.join(tempfile.mkdtemp(), "t.xlsx")
        make_template(tmp)
        xl_ = pd.ExcelFile(tmp)
        folder = a.input if a.input and not a.input.lower().endswith(".xlsx") else os.path.join(here, "input_csv")
        os.makedirs(folder, exist_ok=True)
        for sh in ("Samples", "Data", "Settings"):
            if sh in xl_.sheet_names:
                xl_.parse(sh, header=0).to_csv(os.path.join(folder, sh + ".csv"), index=False)
        print("Dummy CSV input folder written:", folder)
        return
    if a.make_template_advanced:
        make_template(inp, advanced=True)
        print("Advanced dummy input written:", inp)
        return
    if a.make_template:
        make_template(inp)
        print("Dummy input written:", inp)
        return
    if not os.path.exists(inp):
        cand = os.path.join(os.getcwd(), "input_data.xlsx")
        if os.path.exists(cand):
            inp = cand
        else:
            try:
                import tkinter as tk
                from tkinter import filedialog
                tk.Tk().withdraw()
                inp = filedialog.askopenfilename(title="Select your input Excel file", filetypes=[("Excel", "*.xlsx")])
            except Exception:
                inp = ""
            if not inp:
                make_template(os.path.join(here, "input_data.xlsx"))
                print("No input file found -> a dummy 'input_data.xlsx' was created next to this script. Edit it and run again.")
                return
    base_dir = os.path.abspath(inp) if os.path.isdir(inp) else os.path.dirname(os.path.abspath(inp))
    out = a.output or os.path.join(base_dir, "output_results.xlsx")
    img_dir = os.path.join(os.path.dirname(os.path.abspath(out)), "output_images")
    os.makedirs(img_dir, exist_ok=True)

    run_pipeline(inp, out)



if __name__ == "__main__":
    main()
