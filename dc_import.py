"""
dc_import - smart importer for AzDebye.

Reads almost any table of measured thermoelectric data (Excel .xlsx/.xlsm/.xls/.ods, CSV/TSV/TXT) WITHOUT a fixed template:
  * finds the header row (title lines, unit rows and comment rows above / below it are skipped),
  * recognises columns by meaning (English, symbols such as kappa/sigma/S, and common Chinese headers),
  * converts units (degC -> K, S/m -> S/cm, resistivity -> conductivity, V/K or mV/K -> uV/K, mW/cmK -> W/mK, m3/C -> cm3/C ...),
  * understands three layouts: one long table, several side-by-side blocks (one per sample, e.g. exported from Origin),
    and separate T / property column pairs that are merged onto one temperature grid,
  * uses sheet names / file name as sample names when the file has none,
  * returns a tidy table + a plain-language report of everything that was understood or assumed.
Material information that cannot be guessed (formula, density) is reported as missing so the program can ask for it.
"""
import os
import re
import numpy as np
import pandas as pd

TIDY_COLS = ["Sample", "Formula", "Density_gcm3", "vL_ms", "vT_ms", "L_um",
             "T_K", "kappa_total_WmK", "sigma_Scm", "Seebeck_uVK", "RH_cm3C", "kappa_latt_WmK"]
DATA_KEYS = ["T_K", "kappa_total_WmK", "sigma_Scm", "Seebeck_uVK", "RH_cm3C", "kappa_latt_WmK"]
META_KEYS = ["Formula", "Density_gcm3", "vL_ms", "vT_ms", "L_um"]
PRETTY = {"T_K": "temperature", "kappa_total_WmK": "total thermal conductivity", "sigma_Scm": "electrical conductivity",
          "Seebeck_uVK": "Seebeck coefficient", "RH_cm3C": "Hall coefficient", "kappa_latt_WmK": "lattice thermal conductivity",
          "Formula": "chemical formula", "Density_gcm3": "density", "vL_ms": "longitudinal sound velocity", "vT_ms": "transverse sound velocity",
          "L_um": "grain size", "Sample": "sample name", "resistivity": "resistivity", "carrier_n": "carrier concentration",
          "vs_ms": "average sound velocity", "ignore": "ignored"}


class MissingInfo(ValueError):
    """Raised when the data were read fine but material information (formula, density) is needed. `.missing` = {sample: [fields]}, `.result` = ImportResult."""
    def __init__(self, msg, missing, result):
        super().__init__(msg)
        self.missing, self.result = missing, result


class ImportResult:
    def __init__(self):
        self.frame = pd.DataFrame(columns=TIDY_COLS)
        self.report = []          # what was understood
        self.assumed = []         # things that were guessed
        self.warnings = []
        self.samples = []

    def all_notes(self):
        return ["IMPORT: " + r for r in self.report] + ["IMPORT ASSUMPTION: " + a for a in self.assumed] + ["IMPORT WARNING: " + w for w in self.warnings]


# ----------------------------------------------------------------------------------------------------- header recognition
def _prep(s):
    s = str(s).strip().lower()
    for a, b in (("κ", "kappa"), ("σ", "sigma"), ("ρ", "rho"), ("α", "alpha"), ("ω", "ohm"), ("μ", "u"), ("µ", "u"), ("·", " "), ("−", "-"),
                 ("×", "x"), ("℃", "degc"), ("°c", "degc"), ("° c", "degc"), ("°", "deg"), ("⁻¹", "-1"), ("⁻", "-"), ("³", "3"), ("²", "2"), ("¹", "1")):
        s = s.replace(a, b)
    return s


def _split_unit(h):
    m = re.search(r"[\(\[]([^\)\]]*)[\)\]]\s*$", h)
    if m:
        return h[:m.start()].strip(), m.group(1).strip()
    for sep in (" / ", ", ", " in "):
        if sep in h:
            a, b = h.split(sep, 1)
            return a.strip(), b.strip()
    return h.strip(), ""


_CN = (("晶格热导率", "kappalattice"), ("晶格", "lattice"), ("热导率", "thermalconductivity"), ("总热导", "thermalconductivity"),
       ("电导率", "electricalconductivity"), ("电阻率", "resistivity"), ("塞贝克", "seebeck"), ("泽贝克", "seebeck"), ("温差电动势率", "seebeck"),
       ("温度", "temperature"), ("样品", "sample"), ("密度", "density"), ("化学式", "formula"), ("成分", "composition"), ("晶粒", "grain"),
       ("霍尔", "hall"), ("载流子", "carrier"), ("纵波", "longitudinal velocity"), ("横波", "transverse velocity"))


def _key(s):
    return re.sub(r"[^a-z0-9]", "", s)


def classify(header, strict=False):
    """-> dict(canon, factor, offset, unit, weak) or None.  canon in DATA_KEYS+META_KEYS+Sample+resistivity+carrier_n+vs_ms+ignore+rho?"""
    if header is None or (isinstance(header, float) and np.isnan(header)):
        return None
    raw = str(header)
    for cn, en in _CN:
        if cn in raw:
            raw = raw.replace(cn, " " + en + " ")
    h = _prep(raw)
    name, unit = _split_unit(h)
    k = _key(name)
    u = re.sub(r"\s", "", unit)
    if not k:
        return None
    out = dict(canon=None, factor=1.0, offset=0.0, unit=unit, weak=False, key=k)

    def ret(canon, factor=1.0, offset=0.0, weak=False):
        out.update(canon=canon, factor=factor, offset=offset, weak=weak)
        return out

    if re.search(r"^zt|powerfactor|^pf$|^pf[^a-z]|lorenz|mobil|bipolar|^err|std|stdev|uncert|^kappae$|kappaelec|^ke$|kelec|electronic|^kappaetotal", k):
        return ret("ignore")
    if re.search(r"^(t|temp|temperature|tk|tempk|temperaturek|tc|tcelsius|tdegc)$", k) or k.startswith("temperature") or k.startswith("temp") and len(k) < 14:
        off = 273.15 if (re.search(r"degc|celsius", u) or re.search(r"degc|celsius", name) or re.fullmatch(r"c", u) or k in ("tc", "tcelsius", "tdegc")) else 0.0
        return ret("T_K", offset=off, weak=(k == "t"))
    if re.search(r"^(kappa|k)(l|lat|latt|lattice|ph|phonon)(wmk)?$", k) or ("lattice" in k and ("kappa" in k or "thermal" in k or "cond" in k)) or "klat" in k or "kappalat" in k:
        return ret("kappa_latt_WmK", factor=_kappa_factor(u))
    if k in ("kappa", "k", "kt", "ktot", "ktotal", "kappat", "kappatotal", "kappatot", "thermalconductivity", "thermalconductivitytotal", "totalthermalconductivity",
             "kappawmk", "thermalcond") or ("thermalcond" in k and "electr" not in k) or (k.startswith("kappa") and "e" != k[5:6]) or k.startswith("totalthermal"):
        return ret("kappa_total_WmK", factor=_kappa_factor(u), weak=(k == "k"))
    if re.search(r"^(sigma|sigmae|electricalconductivity|elecconductivity|econductivity|conductivity|electricconductivity|sigmatotal)$", k) or \
       ("conductivity" in k and "thermal" not in k):
        return ret("sigma_Scm", factor=_sigma_factor(u))
    if re.search(r"^(resistivity|electricalresistivity|electricresistivity|resist|rhoe|res)$", k) or ("resistivity" in k):
        return ret("resistivity", factor=_rho_to_ohmcm(u))
    if k in ("rho", "ro"):
        return ret("rho?", factor=1.0, weak=True)
    if re.search(r"seebeck|thermopower|thermoelectricpower|^alpha$|^sbk$", k) or k in ("s", "sa", "seebeckcoefficient"):
        return ret("Seebeck_uVK", factor=_seebeck_factor(u), weak=(k in ("s", "sa")))
    if "hall" in k and "carrier" not in k and "mobil" not in k or k in ("rh", "rhall", "rhcm3c"):
        return ret("RH_cm3C", factor=1e6 if ("m3/c" in u and "cm3" not in u) else 1.0)
    if "carrier" in k or k in ("nh", "np", "nhall", "n3d", "ncm3") or (k == "n" and u):
        f = 1.0
        if re.search(r"m-3|/m3|m\^-3", u) and not re.search(r"cm-3|cm\^-3|/cm3|cm3", u):
            f = 1e-6
        mm = re.search(r"10\^?(-?\d+)", u) or re.search(r"e(\d+)", u)
        if mm:
            f *= 10.0 ** int(mm.group(1))
        return ret("carrier_n", factor=f, weak=not u)
    if "density" in k and "carrier" not in k and "current" not in k or k in ("dgcm3", "densitygcm3"):
        return ret("Density_gcm3", factor=1e-3 if re.search(r"kg", u) else 1.0)
    if ("velocity" in k or "speed" in k or k in ("vl", "vt", "vs", "vlong", "vtrans", "vlms", "vtms", "vsms")):
        fac = 1e3 if "km" in u else 1.0
        if "long" in k or k in ("vl", "vlong", "vlms"):
            return ret("vL_ms", factor=fac)
        if "trans" in k or "shear" in k or k in ("vt", "vtrans", "vtms"):
            return ret("vT_ms", factor=fac)
        return ret("vs_ms", factor=fac)
    if "grain" in k or k in ("lum", "dgrain"):
        fac = 1e-3 if re.search(r"^nm$", u) else (1e3 if re.search(r"^mm$", u) else 1.0)
        return ret("L_um", factor=fac)
    if k in ("formula", "composition", "compound", "material", "chemicalformula", "nominalcomposition", "stoichiometry", "chemformula"):
        return ret("Formula")
    if k in ("sample", "samplename", "name", "id", "label", "samples", "sampleid", "specimen", "sampleno", "no") or (k == "x" and not u):
        return ret("Sample", weak=(k in ("x", "no", "id", "name")))
    return None


def _kappa_factor(u):
    if "mw" in u and "cm" in u:
        return 0.1
    if re.search(r"w/\(?cm|wcm|w/cm", u) and "mw" not in u:
        return 100.0
    if "mw" in u and "m" in u:
        return 1e-3
    return 1.0


def _sigma_factor(u):
    if re.search(r"s/m|sm-1|sm\^-1|ohm-?1m-?1|\(ohmm\)\^?-1|1/\(?ohm?m\)?|s\*m-1", u) and not re.search(r"cm", u):
        return 0.01
    if re.search(r"ms/cm", u):
        return 1e-3
    return 1.0


def _rho_to_ohmcm(u):
    """factor: value * factor = resistivity in ohm*cm ; 0 = unknown (decided later from magnitude)"""
    if re.search(r"uohm.?m|u.?ohm.?m|microohm.?m", u) and "cm" not in u:
        return 1e-6 * 100
    if re.search(r"uohm.?cm|u.?ohm.?cm", u):
        return 1e-6
    if re.search(r"mohm.?cm", u):
        return 1e-3
    if re.search(r"mohm.?m", u) and "cm" not in u:
        return 1e-3 * 100
    if re.search(r"ohm.?cm", u):
        return 1.0
    if re.search(r"ohm.?m", u):
        return 100.0
    return 0.0


def _seebeck_factor(u):
    if "mv" in u:
        return 1e3
    if "uv" in u:
        return 1.0
    if re.fullmatch(r"v/k|vk-1|v\*k-1|vk\^-1", u):
        return 1e6
    return 0.0       # unknown -> from magnitude


# ----------------------------------------------------------------------------------------------------- reading files
def read_tables(path):
    """-> [(sheet_name, raw DataFrame with header=None, all cells as read)]"""
    p = str(path)
    low = p.lower()
    if low.endswith((".opj", ".opju", ".ogg", ".ogw", ".otp", ".otpu")):
        raise ValueError("This is an Origin project file (.opj/.opju), a closed format that cannot be read outside Origin. Open it in Origin, copy each worksheet "
                         "into Excel (or File > Export > Excel) and open that file here. The columns you need: temperature, thermal conductivity, electrical conductivity, Seebeck.")
    if os.path.isdir(p):
        out = []
        for f in sorted(os.listdir(p)):
            if f.lower().endswith((".csv", ".tsv", ".txt", ".dat", ".xlsx", ".xlsm", ".xls", ".ods")):
                try:
                    out += [(os.path.splitext(f)[0] if n is None else n, d) for n, d in read_tables(os.path.join(p, f))]
                except Exception:
                    pass
        return out
    if low.endswith((".xlsx", ".xlsm", ".xls", ".ods")):
        try:
            book = pd.read_excel(p, sheet_name=None, header=None, dtype=object)
        except ImportError as e:
            raise ValueError(f"This file type needs an extra reader ({e}). Save the sheet as .xlsx or .csv and open it again.")
        return [(str(n), d) for n, d in book.items()]
    raw = open(p, "rb").read()
    text = None
    for enc in ("utf-8-sig", "utf-16", "gb18030", "latin-1"):
        try:
            text = raw.decode(enc)
            break
        except Exception:
            continue
    if text is None:
        raise ValueError("The text file could not be decoded.")
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if not lines:
        raise ValueError("The file is empty.")
    sample = "\n".join(lines[:40])
    best, bestn = ",", 0
    for sep in ("\t", ";", ",", "|"):
        n = min(ln.count(sep) for ln in lines[:20]) if lines[:20] else 0
        if n > bestn:
            best, bestn = sep, n
    if bestn == 0:
        best = r"\s+"
    dec_comma = best in (";", "\t", r"\s+") and bool(re.search(r"\d,\d", sample)) and not re.search(r"\d\.\d", sample)
    import io
    df = pd.read_csv(io.StringIO(text), sep=best, header=None, dtype=object, engine="python", skip_blank_lines=False, on_bad_lines="skip")
    if dec_comma:
        df = df.map(lambda v: v.replace(",", ".") if isinstance(v, str) and re.fullmatch(r"\s*-?\d+,\d+([eE][-+]?\d+)?\s*", v) else v)
    return [(None, df)]


def _num(v):
    if v is None:
        return np.nan
    if isinstance(v, (int, float, np.integer, np.floating)):
        return float(v)
    s = str(v).strip().replace("−", "-")
    if re.fullmatch(r"-?\d+,\d+", s):
        s = s.replace(",", ".")
    try:
        return float(s)
    except ValueError:
        return np.nan


def _is_text(v):
    return isinstance(v, str) and v.strip() != "" and np.isnan(_num(v))


# ----------------------------------------------------------------------------------------------------- one sheet
def _header_row(raw):
    best, bi = 0.0, None
    for i in range(min(len(raw), 40)):
        sc = 0.0
        for v in raw.iloc[i].tolist():
            if _is_text(v):
                c = classify(v)
                if c and c["canon"] not in (None, "ignore"):
                    sc += 0.5 if c["weak"] else 1.0
        if sc > best + 1e-9:
            best, bi = sc, i
    return (bi, best) if best >= 1.5 or (best >= 1.0 and bi is not None) else (None, best)


def _row_numeric_share(row):
    vals = [v for v in row.tolist() if not (v is None or (isinstance(v, float) and np.isnan(v)) or (isinstance(v, str) and not v.strip()))]
    if not vals:
        return 0.0, 0
    n = sum(1 for v in vals if not np.isnan(_num(v)))
    return n / len(vals), len(vals)


def parse_sheet(raw, sheet, res):
    """-> list of series dicts: dict(name, meta, df(canonical numeric cols), where) ; or [] for metadata-only / empty sheets."""
    raw = raw.copy()
    raw = raw.dropna(how="all").dropna(axis=1, how="all").reset_index(drop=True)
    if raw.empty:
        return []
    hi, score = _header_row(raw)
    if hi is None:
        return []
    header = [("" if (v is None or (isinstance(v, float) and np.isnan(v))) else str(v).strip()) for v in raw.iloc[hi].tolist()]
    r = hi + 1
    unit_cells = None
    while r < len(raw) and r < hi + 4:
        share, n = _row_numeric_share(raw.iloc[r])
        if n == 0:
            r += 1
            continue
        if share >= 0.5:
            break
        cells = ["" if (v is None or (isinstance(v, float) and np.isnan(v))) else str(v).strip() for v in raw.iloc[r].tolist()]
        # unit row if the cells look like units; otherwise a comment row (skipped)
        if sum(1 for c in cells if c and re.search(r"[/\^\-]|^[a-zA-Zµμ°℃Ω]{1,6}$|\d", c)) >= max(1, n // 2) and unit_cells is None:
            unit_cells = cells
        r += 1
    body = raw.iloc[r:].reset_index(drop=True)
    cols = list(body.columns)
    full = []
    for j, h in enumerate(header):
        u = unit_cells[j] if unit_cells and j < len(unit_cells) else ""
        full.append(h if (not u or "(" in h or "[" in h) else f"{h} ({u})")
    info = []
    for j, h in enumerate(full):
        c = classify(h) if h else None
        info.append(c)
    if not any(c and c["canon"] == "T_K" for c in info):
        # metadata-only table?
        if any(c and c["canon"] in ("Formula", "Density_gcm3", "vL_ms", "vT_ms", "L_um") for c in info) and any(c and c["canon"] == "Sample" for c in info):
            return [dict(kind="meta", df=body, info=info, header=full, sheet=sheet)]
        return []
    # which columns are used
    numeric = {}
    for j, c in enumerate(info):
        if c and c["canon"] not in (None, "ignore", "Sample", "Formula"):
            numeric[j] = body.iloc[:, j].map(_num).astype(float)
    t_cols = [j for j, c in enumerate(info) if c and c["canon"] == "T_K"]
    text_cols = {j: body.iloc[:, j] for j, c in enumerate(info) if c and c["canon"] in ("Sample", "Formula")}
    series = []
    # block layout
    starts = t_cols
    blocks = []
    for bi, s0 in enumerate(starts):
        e0 = starts[bi + 1] if bi + 1 < len(starts) else len(info)
        blocks.append((s0, e0))
    multi = len(blocks) > 1 and not any(c and c["canon"] == "Sample" for c in info)
    rows_above = raw.iloc[:hi]

    def name_above(s0, e0):
        for ri in range(hi - 1, -1, -1):
            for j in range(s0, e0):
                v = rows_above.iloc[ri, j]
                if _is_text(v) and not (classify(v) and classify(v)["canon"] not in (None,)) :
                    return str(v).strip()
        return None

    def block_frame(s0, e0, tag):
        d = {}
        used = []
        for j in range(s0, e0):
            c = info[j]
            if not c or j not in numeric:
                continue
            canon = c["canon"]
            if canon in d or canon == "ignore":
                continue
            d[canon] = (j, numeric[j], c)
        return d

    pieces = []
    for bi, (s0, e0) in enumerate(blocks):
        cols_here = block_frame(s0, e0, bi)
        if not cols_here:
            continue
        pieces.append(dict(span=(s0, e0), cols=cols_here, name=name_above(s0, e0) if multi else None))
    # paired layout: several blocks, each T + exactly one property, all property types different -> one sample, merged on the kappa grid
    kinds = [tuple(k for k in p["cols"] if k != "T_K") for p in pieces]
    paired = len(pieces) > 1 and all(len(k) == 1 for k in kinds) and len({k[0] for k in kinds}) == len(kinds)
    if paired:
        grid = None
        pref = [p for p in pieces if "kappa_total_WmK" in p["cols"] or "kappa_latt_WmK" in p["cols"]]
        base = pref[0] if pref else max(pieces, key=lambda p: p["cols"]["T_K"][1].notna().sum())
        tj, tser, tc = base["cols"]["T_K"]
        grid = (tser * tc["factor"] + tc["offset"]).to_numpy()
        data = {"T_K": grid}
        for p in pieces:
            T = p["cols"]["T_K"][1] * p["cols"]["T_K"][2]["factor"] + p["cols"]["T_K"][2]["offset"]
            for canon, (j, ser, c) in p["cols"].items():
                if canon == "T_K":
                    continue
                m = (T.notna() & ser.notna()).to_numpy()
                if m.sum() == 0:
                    continue
                order = np.argsort(T.to_numpy()[m])
                xs, ys = T.to_numpy()[m][order], ser.to_numpy()[m][order]
                if p is base:
                    data[canon] = ys
                else:
                    tol = max(10.0, 0.03 * (xs.max() - xs.min()))          # a few K of offset at the ends is filled with the nearest value
                    yi = np.interp(grid, xs, ys)
                    yi[(grid < xs.min() - tol) | (grid > xs.max() + tol)] = np.nan
                    data[canon] = yi
                if p is not base:
                    res.assumed.append(f"{sheet or 'file'}: '{full[j]}' was measured on its own temperature grid and was interpolated onto the temperatures of '{full[base['cols'][[k for k in base['cols'] if k != 'T_K'][0]][0]]}'.")
        nm = next((p["name"] for p in pieces if p["name"]), None)
        series.append(dict(kind="data", name=nm, raw=data, cols={k: v[2] for p in pieces for k, v in p["cols"].items()},
                           headers={k: full[v[0]] for p in pieces for k, v in p["cols"].items()}, sheet=sheet, rows=None, textcols={}))
    else:
        for p in pieces:
            data = {}
            for canon, (j, ser, c) in p["cols"].items():
                data[canon] = (ser * c["factor"] + c["offset"]).to_numpy() if canon == "T_K" else ser.to_numpy()
            tcs = {}
            for j, ser in text_cols.items():
                if p["span"][0] <= j < p["span"][1] or not multi:
                    tcs[info[j]["canon"]] = ser.to_numpy()
            series.append(dict(kind="data", name=p["name"], raw=data, cols={k: v[2] for k, v in p["cols"].items()},
                               headers={k: full[v[0]] for k, v in p["cols"].items()}, sheet=sheet, textcols=tcs))
    # long table split by sample column or blank-row groups happens in finish()
    for s in series:
        s["header_row"] = hi + 1
    return series


# ----------------------------------------------------------------------------------------------------- assembling
def _finish_series(s, res, label):
    """canonical data frame (units + magnitude heuristics) -> DataFrame with DATA_KEYS(+meta); splits by Sample column."""
    d = s["raw"]
    n = len(d["T_K"])
    cols = s["cols"]
    df = pd.DataFrame({"T_K": d["T_K"]})
    hdr = s["headers"]
    for canon, arr in d.items():
        if canon == "T_K":
            continue
        c = cols[canon]
        a = np.asarray(arr, float).copy()
        if canon in ("kappa_total_WmK", "kappa_latt_WmK", "sigma_Scm", "RH_cm3C", "Density_gcm3", "vL_ms", "vT_ms", "vs_ms", "L_um", "carrier_n"):
            a = a * c["factor"]
        med = np.nanmedian(np.abs(a)) if np.isfinite(a).any() else np.nan
        if canon == "Seebeck_uVK":
            f = c["factor"]
            if f == 0.0:
                if med < 1e-2:
                    f, why = 1e6, "values look like V/K"
                elif med < 1.5:
                    f, why = 1e3, "values look like mV/K"
                else:
                    f, why = 1.0, "values look like uV/K"
                res.assumed.append(f"'{hdr[canon]}' has no unit: {why} -> converted with factor {f:g} to uV/K.")
            a = a * f
        if canon == "resistivity":
            f = c["factor"]
            if f == 0.0:
                if med < 1e-4:
                    f, why = 100.0, "Ohm*m"
                elif med < 0.05:
                    f, why = 1.0, "Ohm*cm"
                else:
                    f, why = 1e-3, "mOhm*cm"
                res.assumed.append(f"'{hdr[canon]}' has no unit: assumed {why} (from the size of the numbers).")
            with np.errstate(divide="ignore", invalid="ignore"):
                sig = 1.0 / (a * f)
            sig[~np.isfinite(sig)] = np.nan
            if "sigma_Scm" not in df.columns:
                df["sigma_Scm"] = sig
            continue
        if canon == "rho?":
            if 1.0 < med < 25.0:
                df["Density_gcm3"] = a
                res.assumed.append(f"'{hdr[canon]}' was read as DENSITY in g/cm3 (values {med:.3g}).")
            else:
                f = 100.0 if med < 1e-4 else (1.0 if med < 0.05 else 1e-3)
                with np.errstate(divide="ignore", invalid="ignore"):
                    sg = 1.0 / (a * f)
                sg[~np.isfinite(sg)] = np.nan
                if "sigma_Scm" not in df.columns:
                    df["sigma_Scm"] = sg
                res.assumed.append(f"'{hdr[canon]}' was read as RESISTIVITY (assumed unit from the size of the numbers) and converted to conductivity.")
            continue
        if canon == "sigma_Scm" and c["factor"] == 1.0 and not c["unit"] and med > 2e4:
            a = a * 0.01
            res.assumed.append(f"'{hdr[canon]}' has no unit and very large values ({med:.3g}): taken as S/m and converted to S/cm.")
        if canon == "carrier_n":
            if "RH_cm3C" not in d and np.isfinite(med) and med > 1e10:
                sgn = -1.0 if ("Seebeck_uVK" in d and np.nanmedian(np.asarray(d["Seebeck_uVK"], float)) < 0) else 1.0
                df["RH_cm3C"] = sgn / (a * 1.602176634e-19)
                res.assumed.append(f"Hall coefficient was calculated from the carrier concentration '{hdr[canon]}' (R_H = 1/(n e), sign from the Seebeck sign).")
            elif not np.isfinite(med) or med <= 1e10:
                res.warnings.append(f"Carrier concentration '{hdr[canon]}' was ignored (unit unclear).")
            continue
        if canon in ("kappa_total_WmK", "kappa_latt_WmK", "sigma_Scm", "Seebeck_uVK", "RH_cm3C"):
            df[canon] = a
        else:
            df[canon] = a
    # sample / formula text columns
    for k, arr in s.get("textcols", {}).items():
        if len(arr) == n:
            df["__" + k] = arr
    df = df[df["T_K"].notna()]
    keep = [c for c in df.columns if c in DATA_KEYS or c.startswith("__") or c in META_KEYS or c in ("vs_ms",)]
    return df[[c for c in keep if c in df.columns]].reset_index(drop=True)


def _split_groups(df, s):
    """Split a long table: by Sample column; else keep as one."""
    if "__Sample" in df.columns:
        names = df["__Sample"].map(lambda v: "" if (v is None or (isinstance(v, float) and np.isnan(v))) else str(v).strip())
        names = names.replace("", np.nan).ffill()
        out = []
        for nm, g in df.groupby(names, sort=False):
            out.append((str(nm), g.drop(columns=["__Sample"]).reset_index(drop=True)))
        return out
    return [(s.get("name"), df)]


def smart_load(path, meta=None, default_name=None):
    """Read ANY supported file. meta = {sample: {Formula:..., Density_gcm3:..., vL_ms:..., vT_ms:..., L_um:...}} supplied by the user.
    Returns ImportResult; raises MissingInfo when a formula/density is needed (result attached), ValueError when nothing usable was found."""
    res = ImportResult()
    tables = read_tables(path)
    stem = os.path.splitext(os.path.basename(str(path).rstrip("/\\")))[0] or "Sample"
    parsed, metas = [], []
    for sheet, raw in tables:
        for s in parse_sheet(raw, sheet, res):
            (metas if s["kind"] == "meta" else parsed).append(s)
    if not parsed:
        raise ValueError("No temperature column and measured property columns were found. The file needs at least a temperature column (T, Temperature, "
                         "温度 ...) and one of: thermal conductivity, or electrical conductivity + Seebeck. Open it in the Import window to see how it was read.")
    n_data_sheets = len({s.get("sheet") for s in parsed})
    finals = []                                    # (name, df)
    for s in parsed:
        df = _finish_series(s, res, stem)
        groups = _split_groups(df, s)
        for nm, g in groups:
            name = nm
            if not name:
                name = (s.get("sheet") if (s.get("sheet") and len(tables) > 1 and n_data_sheets > 1) else None) or default_name or stem
            finals.append((str(name), g, s))
        for canon, hd in s["headers"].items():
            res.report.append(f"{('Sheet ' + repr(s['sheet']) + ': ') if s.get('sheet') else ''}column '{hd}' -> {PRETTY.get(canon, canon)}")
        res.report.append(f"{('Sheet ' + repr(s['sheet']) + ': ') if s.get('sheet') else ''}header found in row {s['header_row']}; {len(df)} data rows.")
    # unique names
    seen, rows = {}, []
    for name, g, s in finals:
        if name in seen:
            seen[name] += 1
            name = f"{name}_{seen[name]}"
        else:
            seen[name] = 1
        g = g.copy()
        # meta columns found in the data table
        if "__Formula" in g.columns:
            g["Formula"] = g.pop("__Formula")
        g.insert(0, "Sample", name)
        rows.append(g)
    big = pd.concat(rows, ignore_index=True)
    for c in TIDY_COLS:
        if c not in big.columns:
            big[c] = np.nan
    big["Formula"] = big["Formula"].astype(object)
    # meta sheets (Sample + Formula/Density...)
    for ms in metas:
        info, body = ms["info"], ms["df"]
        scol = next(j for j, c in enumerate(info) if c and c["canon"] == "Sample")
        for _, row in body.iterrows():
            nm = str(row.iloc[scol]).strip()
            for j, c in enumerate(info):
                if c and c["canon"] in META_KEYS + ["vs_ms"] and nm in set(big["Sample"]):
                    v = row.iloc[j]
                    if c["canon"] == "Formula":
                        if isinstance(v, str) and v.strip():
                            big.loc[(big["Sample"] == nm) & big["Formula"].isna(), "Formula"] = v.strip()
                    else:
                        x = _num(v)
                        if np.isfinite(x):
                            big.loc[(big["Sample"] == nm) & big[c["canon"]].isna(), c["canon"]] = x * c["factor"]
    # sample names that look like formulas
    for nm in big["Sample"].unique():
        m = big["Sample"] == nm
        if big.loc[m, "Formula"].isna().all() and re.fullmatch(r"(?:[A-Z][a-z]?\d*\.?\d*)+", nm) and len(re.findall(r"[A-Z][a-z]?", nm)) >= 2:
            big.loc[m, "Formula"] = nm
            res.assumed.append(f"Sample name '{nm}' looks like a chemical formula and is used as the formula.")
    # user supplied meta
    for nm, d in (meta or {}).items():
        m = big["Sample"] == nm
        for k, v in d.items():
            if v is None or (isinstance(v, str) and not v.strip()) or k not in META_KEYS:
                continue
            big.loc[m, k] = v if k == "Formula" else float(v)
    # per-sample constant meta: fill down
    for nm in big["Sample"].unique():
        m = big["Sample"] == nm
        for k in META_KEYS:
            vals = big.loc[m, k].dropna()
            if len(vals):
                big.loc[m, k] = vals.iloc[0]
    big = big[TIDY_COLS + [c for c in big.columns if c not in TIDY_COLS and not c.startswith("__")]]
    res.frame = big
    res.samples = list(dict.fromkeys(big["Sample"]))
    for nm in res.samples:
        g = big[big["Sample"] == nm]
        T = g["T_K"]
        res.report.append(f"Sample '{nm}': {len(g)} points, {T.min():.0f}-{T.max():.0f} K, columns: " + ", ".join(k for k in DATA_KEYS[1:] if g[k].notna().any()))
        if T.min() < 150 and T.max() > 1000 or T.max() < 100:
            res.warnings.append(f"Sample '{nm}': temperatures {T.min():.4g}-{T.max():.4g} look odd for Kelvin - check the temperature column/unit.")
        if not (g["kappa_total_WmK"].notna().any() or g["kappa_latt_WmK"].notna().any()):
            res.warnings.append(f"Sample '{nm}' has no thermal-conductivity column - the lattice part cannot be fitted.")
        elif not g["kappa_latt_WmK"].notna().any() and not (g["sigma_Scm"].notna().any() and g["Seebeck_uVK"].notna().any()):
            res.warnings.append(f"Sample '{nm}': total thermal conductivity without electrical conductivity AND Seebeck - the electronic part cannot be subtracted.")
    missing = {}
    for nm in res.samples:
        g = big[big["Sample"] == nm]
        need = [k for k in ("Formula", "Density_gcm3") if g[k].isna().all()]
        if need:
            missing[nm] = need
    if missing:
        raise MissingInfo("Formula and density are needed for: " + "; ".join(f"{n} ({', '.join(v)})" for n, v in missing.items()), missing, res)
    return res


def write_tidy(result, path):
    """Save the arranged data as a clean one-sheet file (Excel or CSV) that the program reads without any guessing."""
    f = result.frame[[c for c in TIDY_COLS if c in result.frame.columns]]
    f = f.dropna(axis=1, how="all")
    if str(path).lower().endswith(".csv"):
        f.to_csv(path, index=False)
    else:
        with pd.ExcelWriter(path, engine="xlsxwriter") as xw:
            f.to_excel(xw, sheet_name="Input", index=False)
            pd.DataFrame({"What the program understood": result.all_notes() or ["-"]}).to_excel(xw, sheet_name="Import_report", index=False)
            xw.sheets["Input"].set_column(0, len(f.columns), 16)
            xw.sheets["Import_report"].set_column(0, 0, 140)
    return path
