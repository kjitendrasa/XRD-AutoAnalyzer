# -*- coding: utf-8 -*-
"""
==============================================================================
 app_xrd.py  —  XRD AutoAnalyzer  ·  Version JIT1.0.0  (MatSci-AutoAnalyzer · XRD module)
 Developed by Dr. Jitendra Sambhaji Kounsalye
 Late Rajkamalji Bharti Arts, Commerce and Smt. Sushilabai R. Bharti Science College,
 Arni, Dist. Yavatmal (MS)  ·  kjitendrasa@gmail.com
==============================================================================

A publication-ready X-ray powder / thin-film diffraction analysis tool organised as a
4-stage workflow (only the active stage is computed; heavy steps run on button press):

  ① Data & Setup        universal file reader (any header, 2θ/I column detection, intensity-only
                         files with START/STEP), per-sample formula / molar mass / Z, series
                         values, 2θ range, low-resolution preview, reset button
  ② Peaks & Symmetry    background + smoothing, find_peaks with an expected number of peaks,
                         editable peak table (delete false / add missing peaks), reference-peak
                         tracking for a series (±window), crystal system, space group and (hkl)
                         assignment (CIF, trial cell, auto-indexing from the crystal system alone,
                         or manual); crystal-system suggestion from d-spacing / sin²θ ratios ranked by
                         a de Wolff-type figure of merit; least-squares lattice optimisation preview
  ③ Analysis & Fitting  Gaussian / Lorentzian / Pseudo-Voigt fitting of the validated peaks only,
                         Scherrer, Williamson–Hall (≥ 3 peaks), micro-strain, dislocation density,
                         lattice parameters for all 7 crystal systems, volume, X-ray density,
                         Nelson–Riley, texture coefficient, crystallinity
  ④ Series & Trends     peak tracking against sample 1, peak-shift, lattice-parameter, crystallite-
                         size (Scherrer / Williamson–Hall) and strain trends — standard previews
  ⑤ Output & Export     ALL design options and downloads: publication graphs (single, stacked,
                         peak fit, W–H combined / individual / panel, trends) as TIFF/PNG/JPEG
                         300–600 DPI; selectable parameters → .xlsx; Rietveld files for FullProf
                         (.dat/.xy, 2 columns) or GSAS-II (.xye/.csv, 2θ I √I) with matching .bgr

  Stages 1–4 show standard, non-editable previews only.

Version JIT1.0.0 (first official release; previously 4.0.1)
  • version label in the header, sidebar, About box, footer and every exported file
  • (hkl) indexing from the crystal system alone (cubic, tetragonal, hexagonal, trigonal-hexagonal axes,
    orthorhombic) — no CIF or trial cell needed; automatic suggestion of the most probable crystal system
    when none is given or when the chosen one indexes the peaks poorly
  • lattice parameters always optimised by least squares from the indexed peaks (Stage 2 preview and
    Stage 3), with or without a CIF; Nelson–Riley extrapolation on by default for cubic cells
  • (hkl) labels never cut off: ≥ 20 % head-room above the tallest peak plus a measured fit of every label
  • user-positioned legend (X, Y sliders 0–1) for every exported figure
  • redesigned interface: gradient header, pill navigation, elevated cards
  • Stage 2 split into 2A peak selection · 2B symmetry & space group (reflection-rule check with the full
    space-group conditions from gemmi) · 2C database matching (internal structure library offline, the
    Crystallography Open Database online) · 2D (hkl) assignment & refinement with manual (hkl) editing
  • lattice refinement by Cohen's least-squares method (linear normal equations, unique global minimum,
    optional drift term kept only when significant); indexing from a trial cell by a global search on an
    absolute 0.5 % grid iterated to a fixed point → the refined cell no longer depends on the starting values
  • guardrails: warning when leaving Stage 2 without (hkl); Stage 2 → 3 parameter summary (Set / Not set and
    impact) that must be acknowledged
  • publication defaults: axis line 3 pt, ticks outward on two sides, tick labels 18 pt, bold axis labels
    22 pt, data line 2.5 pt, (hkl) labels 14 pt; "Edit legend" panel (show/hide, rename, X/Y position,
    font size, frame)
  • header artwork (scientific grid + simulated diffractogram); mandatory set-up pop-up after every upload
    (symmetry, molar mass, wavelength — analysis stages stay locked until it is completed)
  • Step 2A renders into one placeholder that is cleared before each search (no stacked plots)
  • CIF export (basic template with cell/symmetry/indexed reflections, or the reference CIF with the refined
    cell); optional user log (user_log.csv) and "Analyzed by" in the Excel reports and the CIF
  • st.cache_data on all heavy kernels, a tooltip on every numeric input and selector, friendly warnings
    instead of tracebacks
  • doping series: formula with x (e.g. CexFe2-xO4) + list of x values → formula and molar mass per sample;
    molar-mass rule: formula given → calculated, otherwise the manually typed value of each sample
  • strict wizard: non-clickable breadcrumbs for the stages and for Steps 2A→2B→2C→2D; moving only with
    ← Back / Proceed →, which stay locked until the current step is complete ((hkl) required for Stage 3)
  • trial-cell inputs follow the chosen crystal system at once (locked b = a, γ = 120° for hexagonal, …)
  • FullProf .dat/.xy and .bgr written with numpy.savetxt (fmt '%10.5f %10.5f')
  • progressive accordion workflow (replaces the stage navigation): ✔ Confirm collapses a stage into a
    one-line summary and opens the next one; "✎ Edit / Jump back" re-opens any completed stage or step;
    later stages are shown locked
  • multi-phase identification: Step 2.1 Detect & track peaks → Step 2.2 Define phase structure (library,
    CIF, COD or auto) → Step 2.3 Indexing → "Add a secondary phase?" loop over the still-unindexed peaks;
    peaks left over are tagged "*" in the figures and "Impurity" in every table; colour-coded (hkl) per phase
    with a phase key below the plot
  • supercell fix: trial-cell search restricted to ±10 % of the trial edges, volume-penalised figure of merit,
    guess-free solutions outside 0.75–1.33 × the trial volume rejected, final reduction to the smallest cell
    (a trial of 16.8 Å for an 8.4 Å spinel returns 8.39 Å); near-equal solutions keep the one closest to
    the starting structure
  • mandatory "Confirm the parameters" dialog before Stage 3 (peaks, phases, molar mass, wavelength,
    profile function) with ✔ Confirm & Calculate
  • unindexed peaks: when every peak is indexed Stage 2 finishes without further questions; otherwise, after
    "No" to a secondary phase, the remaining peaks are labelled Impurity (default) / Phase 2 / Unknown, or
    "Skip the impurity" removes them from every later stage, table, calculation, graph and export (restored
    on Edit / Jump back)
  • Stage 5 "Unindexed peaks (*)" controls: show/hide the '*' markers and a global label that updates every
    figure, phase key, legend and the Excel/CSV tables (Phase column and column titles)
  • trend graphs (Stages 4 & 5): Line Type = Straight Line · Smooth (Cubic Spline, make_interp_spline) ·
    Smooth (B-Spline, splrep → BSpline, smoothing factor and degree adjustable) · Scatter (No lines)
  • indexing from a trial cell: the refined starting cell is always a candidate; solutions within one line
    (or 10 %) of the best count compete on the figure of merit weighted by a 5 % proximity prior, so an extra
    weak line no longer pulls the cell to a distorted solution
  • supercell reduction applied only when the starting cell may itself be a multiple cell (no reference structure,
    or a trial volume > 1.5 × the reference): a library/CIF cell is never halved merely because only reflections with
    even l are observed (fixes hematite indexed with c/2 = 6.87 Å instead of 13.75 Å)
  • final polish: a secondary phase may be confirmed when it is found in at least one sample (Phase 1 still in
    every sample) and every added phase can be removed again ("✖ Remove Phase k") — no dead end in Stage 2;
    structure from a CIF/COD entry: crystal system and space group are applied and locked automatically (also
    in the set-up window when a CIF is uploaded in the sidebar); COD search lists every returned entry;
    "Plain linear least squares" is the default lattice refinement; legend "Rename entries" boxes follow the
    selected sample; the figure package (.zip) uses exactly the options, legends and design active in Stage 5;
    prominent action buttons (pulsing next step, outlined Edit, red Remove) and a live progress tracker

Run
  pip install "streamlit>=1.40" numpy scipy pandas matplotlib openpyxl pillow altair gemmi requests
  streamlit run app_xrd.py --theme.base light
  (gemmi: complete space-group reflection conditions; requests: COD search. Both optional.)
==============================================================================
"""

import io
import re
import zipfile
import math
import struct
import hashlib
import datetime
import logging
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import AutoMinorLocator  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from scipy import sparse  # noqa: E402
from scipy.sparse.linalg import spsolve  # noqa: E402
from scipy.signal import savgol_filter, find_peaks, peak_widths, peak_prominences  # noqa: E402
from scipy.optimize import curve_fit, least_squares  # noqa: E402
from scipy.interpolate import make_interp_spline, splrep, BSpline  # noqa: E402
from PIL import Image  # noqa: E402
import streamlit as st  # noqa: E402

logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
Image.MAX_IMAGE_PIXELS = None

# =============================================================================
# CONSTANTS
# =============================================================================
APP_NAME = "XRD AutoAnalyzer"
APP_VERSION = "JIT1.0.0"
VERSION_LABEL = f"Version {APP_VERSION}"
DEVELOPER = "Dr. Jitendra Sambhaji Kounsalye"
ATTRIBUTION = f"Developed by {DEVELOPER}"
AFFILIATION = ("Late Rajkamalji Bharti Arts, Commerce and Smt. Sushilabai R. Bharti Science College, "
               "Arni, Dist. Yavatmal (MS)")
CONTACT = "kjitendrasa@gmail.com"
N_AVOGADRO = 6.02214076e23
DEFAULT_LW = 2.5        # data-curve line thickness of publication figures
DEFAULT_HKL_FS = 14     # (hkl) label font size of publication figures

# label: (wavelength used for calculations, Kα1, Kα2)
RADIATION = {
    "Cu Kα1 (1.540598 Å)": (1.540598, 1.540598, 1.544426),
    "Cu Kα weighted (1.541874 Å)": (1.541874, 1.540598, 1.544426),
    "Co Kα1 (1.788965 Å)": (1.788965, 1.788965, 1.792850),
    "Mo Kα1 (0.709300 Å)": (0.709300, 0.709300, 0.713590),
    "Cr Kα1 (2.289760 Å)": (2.289760, 2.289760, 2.293606),
    "Fe Kα1 (1.936042 Å)": (1.936042, 1.936042, 1.939980),
    "Ag Kα1 (0.559421 Å)": (0.559421, 0.559421, 0.563813),
    "Custom": None,
}

SYSTEMS = [
    "Cubic",
    "Tetragonal",
    "Orthorhombic",
    "Hexagonal",
    "Trigonal (hexagonal axes)",
    "Trigonal (rhombohedral axes)",
    "Monoclinic (b-unique, β ≠ 90°)",
    "Monoclinic (c-unique, γ ≠ 90°)",
    "Triclinic",
]

ELEMENTS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn "
    "Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf"
).split()
Z_OF = {s: i + 1 for i, s in enumerate(ELEMENTS)}
Z_OF["D"] = 1

DEFAULT_COLORS = ["#000000", "#C0392B", "#1F4E9C", "#1E7B34", "#7D3C98",
                  "#D35400", "#117A65", "#7F8C8D", "#B7950B", "#2C3E50"]

LATTICE_FORMULAS = {
    "Cubic": (r"\frac{1}{d^2}=\frac{h^2+k^2+l^2}{a^2}", r"V=a^3"),
    "Tetragonal": (r"\frac{1}{d^2}=\frac{h^2+k^2}{a^2}+\frac{l^2}{c^2}", r"V=a^2c"),
    "Orthorhombic": (r"\frac{1}{d^2}=\frac{h^2}{a^2}+\frac{k^2}{b^2}+\frac{l^2}{c^2}", r"V=abc"),
    "Hexagonal": (r"\frac{1}{d^2}=\frac{4}{3}\,\frac{h^2+hk+k^2}{a^2}+\frac{l^2}{c^2}",
                  r"V=\frac{\sqrt{3}}{2}a^2c"),
    "Trigonal (hexagonal axes)": (r"\frac{1}{d^2}=\frac{4}{3}\,\frac{h^2+hk+k^2}{a^2}+\frac{l^2}{c^2}",
                                  r"V=\frac{\sqrt{3}}{2}a^2c"),
    "Trigonal (rhombohedral axes)": (
        r"\frac{1}{d^2}=\frac{(h^2+k^2+l^2)\sin^2\alpha+2(hk+kl+hl)(\cos^2\alpha-\cos\alpha)}"
        r"{a^2(1-3\cos^2\alpha+2\cos^3\alpha)}",
        r"V=a^3\sqrt{1-3\cos^2\alpha+2\cos^3\alpha}"),
    "Monoclinic (b-unique, β ≠ 90°)": (
        r"\frac{1}{d^2}=\frac{1}{\sin^2\beta}\left(\frac{h^2}{a^2}+\frac{k^2\sin^2\beta}{b^2}"
        r"+\frac{l^2}{c^2}-\frac{2hl\cos\beta}{ac}\right)", r"V=abc\,\sin\beta"),
    "Monoclinic (c-unique, γ ≠ 90°)": (
        r"\frac{1}{d^2}=\frac{1}{\sin^2\gamma}\left(\frac{h^2}{a^2}+\frac{k^2}{b^2}"
        r"-\frac{2hk\cos\gamma}{ab}\right)+\frac{l^2}{c^2}", r"V=abc\,\sin\gamma"),
    "Triclinic": (r"\frac{1}{d^2}=\mathbf{h}^{T}\,G^{*}\,\mathbf{h}\quad(G^{*}=G^{-1},\ "
                  r"\text{reciprocal metric tensor})",
                  r"V=abc\sqrt{1-\cos^2\alpha-\cos^2\beta-\cos^2\gamma+2\cos\alpha\cos\beta\cos\gamma}"),
}


# =============================================================================
# 1. FILE PARSERS
# =============================================================================
def _finalize_xy(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    order = np.argsort(x, kind="mergesort")
    x, y = x[order], y[order]
    keep = np.concatenate([[True], np.diff(x) > 1e-9])
    return x[keep], y[keep]


_NUM_RE = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
_NUM_COMMA_RE = r"[-+]?\d+,\d+(?:[eE][-+]?\d+)?"


def _numeric_tokens(line):
    """Return the numbers of a purely numeric line (handles , ; tab space and decimal commas), else None."""
    s_ = re.split(r"[#!]", line, maxsplit=1)[0].strip().rstrip(",;")
    if not s_:
        return None
    if re.search(r"[;\t]", s_):  # possible decimal-comma file: 20,02;164,4  or  20,02<TAB>164,4
        parts = [p.strip() for p in re.split(r"[;\t]+", s_) if p.strip()]
        if parts and all(re.fullmatch(_NUM_COMMA_RE + "|" + _NUM_RE, p) for p in parts) \
                and any(re.fullmatch(_NUM_COMMA_RE, p) for p in parts):
            return [float(p.replace(",", ".")) for p in parts]
    parts = [p for p in re.split(r"[,;\s]+", s_) if p]
    if not parts or not all(re.fullmatch(_NUM_RE, p) for p in parts):
        return None
    return [float(p) for p in parts]


def _header_scan(lines):
    """Collect START / STOP / STEP / COUNT style keys from metadata lines."""
    h = {}
    for ln in lines:
        t = ln.strip().lstrip("*#!;_$ ").strip()
        if not t:
            continue
        m = re.match(r"([A-Za-z][A-Za-z0-9 _\-\(\)/θ]*?)\s*[=:]?\s*(" + _NUM_RE + r")(?:\s*[,;]\s*(" + _NUM_RE + r"))?", t)
        if not m:
            # FullProf/GSAS style first line: "start step stop  comment"
            nums = re.findall(_NUM_RE, t)
            lead = re.match(r"\s*(" + _NUM_RE + r")\s+(" + _NUM_RE + r")\s+(" + _NUM_RE + r")", t)
            if lead and len(nums) >= 3:
                a, b, c = (float(v) for v in lead.groups())
                if 0 < b < 5 and -5 <= a < c <= 180:
                    h.setdefault("triplet", (a, b, c))
            continue
        key = re.sub(r"[^a-z0-9θ]", "", m.group(1).lower())
        v1 = float(m.group(2))
        v2 = float(m.group(3)) if m.group(3) else None
        if any(w in key for w in ("time", "date", "speed", "counter", "temp", "kv", "ma", "volt", "curr")) \
                and not key.endswith(("start", "stop", "step")):
            continue
        if "anglerange" in key and v2 is not None:
            h.setdefault("start", v1)
            h.setdefault("stop", v2)
        elif "start" in key or "begin" in key or key in ("first", "min2theta", "2thetamin", "xmin"):
            h.setdefault("start", v1)
        elif "stop" in key or key.endswith("end") or "finish" in key or key in ("last", "max2theta", "2thetamax", "xmax"):
            h.setdefault("stop", v1)
        elif "step" in key and "steps" not in key:
            h.setdefault("step", v1)
        elif key in ("count", "counts", "points", "npts", "npoints", "datapoints", "nrofpoints", "numberofpoints"):
            h.setdefault("count", int(v1))
    return h


def _is_angle_axis(v):
    if len(v) < 10 or not np.all(np.isfinite(v)):
        return False
    d = np.diff(v)
    inc = np.mean(d > 0) >= 0.98 or np.mean(d < 0) >= 0.98
    med = float(np.median(np.abs(d)))
    return inc and -10 <= float(np.min(v)) and float(np.max(v)) <= 180 and 1e-5 < med < 2.0


def parse_text_xy(raw: bytes, mode="Auto", xcol=1, ycol=2, start=None, step=None):
    """Universal reader for .xy/.txt/.csv/.asc/.dat/.udf/.uxd files.

    * skips metadata / header lines automatically,
    * finds the main numeric block and identifies the 2θ and intensity columns,
    * understands intensity-only blocks (e.g. Rigaku ASC: 4 counts per line) using START/STEP from the header,
    * mode = "Columns" (1-based xcol, ycol) or "Intensity only" (start, step) overrides the automatic choice.
    """
    text = raw.decode("utf-8", errors="ignore").replace("\r\n", "\n").replace("\r", "\n")
    lines = text.split("\n")
    toks = [_numeric_tokens(ln) for ln in lines]
    blocks, cur = [], []
    for i, t in enumerate(toks):
        if t is not None:
            cur.append(i)
        elif cur:
            blocks.append(cur)
            cur = []
    if cur:
        blocks.append(cur)
    if not blocks:
        raise ValueError("No numeric data found in the file.")
    blk = max(blocks, key=lambda b: sum(len(toks[i]) for i in b))
    rows = [toks[i] for i in blk]
    hdr = _header_scan([lines[i] for i in range(len(lines)) if toks[i] is None or i < blk[0]])
    lens = pd.Series([len(r) for r in rows])
    ncol = int(lens.mode().iloc[0])
    meta = {"format": "Text"}

    def stream(st0, stp, why):
        vals = np.array([v for r in rows for v in r], float)
        # a leading count / start-step-stop line inside the block is not intensity
        if len(rows[0]) != ncol and len(rows) > 2:
            vals = np.array([v for r in rows[1:] for v in r], float)
        x_ = st0 + stp * np.arange(len(vals))
        meta["format"] = f"Text — intensity-only block ({why})"
        return x_, vals

    if mode == "Intensity only":
        if start is None or step is None or step <= 0:
            raise ValueError("Give the 2θ start and step for an intensity-only file.")
        x, y = stream(float(start), float(step), "start/step given by user")
    elif mode == "Columns":
        M = np.array([r[:ncol] for r in rows if len(r) >= ncol], float)
        if max(xcol, ycol) > M.shape[1]:
            raise ValueError(f"The data block has only {M.shape[1]} column(s).")
        x, y = M[:, xcol - 1], M[:, ycol - 1]
        meta["format"] = f"Text — columns {xcol} (2θ) and {ycol} (I), chosen by user"
    else:
        x = y = None
        if ncol >= 2:
            M = np.array([r[:ncol] for r in rows if len(r) >= ncol], float)
            for c in range(min(ncol - 1, 3)):
                col = M[:, c]
                if c == 0 and ncol >= 3 and np.allclose(np.diff(col), 1.0) and _is_angle_axis(M[:, 1]):
                    continue  # first column is a running index
                if _is_angle_axis(col):
                    x, y = col, M[:, c + 1]
                    meta["format"] = f"Text — {ncol} columns (col {c + 1} = 2θ, col {c + 2} = intensity)"
                    break
        if x is None:
            st0, stp, sp = hdr.get("start"), hdr.get("step"), hdr.get("stop")
            if (st0 is None or stp is None) and "triplet" in hdr:
                st0, stp, sp = hdr["triplet"]
            nvals = sum(len(r) for r in rows)
            if st0 is not None and stp is None and sp is not None and nvals > 1:
                stp = (sp - st0) / (nvals - 1)
            if st0 is None or not stp or stp <= 0:
                raise ValueError("No 2θ column found and no START/STEP information in the header. Open "
                                 "'File reading options' and give the columns or the 2θ start and step.")
            x, y = stream(float(st0), float(stp), "2θ from header START/STEP")
    x, y = _finalize_xy(x, y)
    if len(x) < 10:
        raise ValueError("Fewer than 10 data points were read.")
    if x.min() < -10 or x.max() > 180:
        raise ValueError(f"The column read as 2θ spans {x.min():.4g}–{x.max():.4g}, which is not an angle range. "
                         "Use 'File reading options' to pick the correct columns.")
    meta["2θ range read"] = f"{x.min():.3f}–{x.max():.3f}°, {len(x)} points"
    return x, y, meta


def parse_xrdml(raw: bytes):
    root = ET.fromstring(raw)

    def local(tag):
        return tag.split("}")[-1]

    meta = {"format": "PANalytical XRDML"}
    for el in root.iter():
        t = local(el.tag)
        if t == "kAlpha1" and "Kα1 (Å)" not in meta:
            meta["Kα1 (Å)"] = float(el.text)
        elif t == "kAlpha2" and "Kα2 (Å)" not in meta:
            meta["Kα2 (Å)"] = float(el.text)
        elif t == "ratioKAlpha2KAlpha1":
            meta["Kα2/Kα1"] = float(el.text)
        elif t == "anodeMaterial":
            meta["Anode"] = el.text
        elif t == "startTimeStamp" and "Measured" not in meta:
            meta["Measured"] = el.text
    dp = next((el for el in root.iter() if local(el.tag) == "dataPoints"), None)
    if dp is None:
        raise ValueError("No <dataPoints> block found in XRDML file.")
    y = None
    x = None
    count_time = None
    for el in dp:
        t = local(el.tag)
        if t in ("intensities", "counts"):
            y = np.array(el.text.split(), dtype=float)
        elif t == "commonCountingTime":
            count_time = float(el.text)
    for el in dp:
        if local(el.tag) == "positions" and el.attrib.get("axis", "") == "2Theta":
            lp = next((c for c in el if local(c.tag) == "listPositions"), None)
            if lp is not None:
                x = np.array(lp.text.split(), dtype=float)
            else:
                start = float(next(c for c in el if local(c.tag) == "startPosition").text)
                end = float(next(c for c in el if local(c.tag) == "endPosition").text)
                x = ("range", start, end)
    if y is None or x is None:
        raise ValueError("XRDML file lacks 2Theta positions or intensities.")
    if isinstance(x, tuple):
        x = np.linspace(x[1], x[2], len(y))
    if count_time:
        meta["Counting time (s)"] = count_time
    x, y = _finalize_xy(x, y)
    return x, y, meta


def parse_rigaku_raw(raw: bytes):
    """Rigaku binary RAW ('FI' header, e.g. Ultima IV / RINT): float32 intensities at file end."""
    if not raw[:2] == b"FI":
        raise ValueError("Unsupported binary .raw file (only Rigaku 'FI' binary RAW is supported; "
                         "for Bruker .raw please export to .xy/.txt first).")
    L = len(raw)
    k_found = None
    for k in range(0, min(L - 4, 60000)):
        n = struct.unpack_from("<I", raw, k)[0]
        if n > 10 and L - (k + 4) == 4 * n:
            k_found = k
            break
    if k_found is None:
        raise ValueError("Could not locate the intensity block in the Rigaku RAW file.")
    n = struct.unpack_from("<I", raw, k_found)[0]
    y = np.frombuffer(raw[k_found + 4:], dtype="<f4").astype(float)
    start = step = None
    for off in range(k_found - 12, 0, -1):
        s0, e0, st0 = struct.unpack_from("<fff", raw, off)
        if 0 < st0 < 2 and -5 <= s0 < e0 <= 180 and abs((e0 - s0) / st0 + 1 - n) < 1.5:
            start, step = round(s0, 6), round(st0, 7)
            break
    if start is None:
        raise ValueError("Could not find scan start/step in the Rigaku RAW header.")
    x = start + step * np.arange(n)
    meta = {"format": "Rigaku RAW (binary)"}
    txt = re.findall(rb"[ -~]{4,}", raw[:k_found])
    if txt:
        meta["Header text"] = ", ".join(t.decode(errors="ignore") for t in txt[:6])
    x, y = _finalize_xy(np.round(x, 6), y)
    return x, y, meta


def parse_ras(raw: bytes):
    text = raw.decode("utf-8", errors="ignore")
    xs, ys = [], []
    inside = False
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("*RAS_INT_START"):
            inside = True
            continue
        if s.startswith("*RAS_INT_END"):
            inside = False
            continue
        if inside and s and not s.startswith("*"):
            p = s.split()
            try:
                xv, yv = float(p[0]), float(p[1])
                if len(p) > 2:
                    yv *= float(p[2])
                xs.append(xv)
                ys.append(yv)
            except (ValueError, IndexError):
                pass
    if len(xs) < 10:
        raise ValueError("No *RAS_INT data block found.")
    x, y = _finalize_xy(xs, ys)
    return x, y, {"format": "Rigaku RAS"}


@st.cache_data(show_spinner=False)
def load_pattern(name: str, raw: bytes, override=None):
    """override = (mode, xcol, ycol, start, step) for text files."""
    ext = name.lower().rsplit(".", 1)[-1] if "." in name else ""
    if override and override[0] != "Auto" and ext not in ("xrdml",) and raw[:2] != b"FI":
        return parse_text_xy(raw, *override)
    if ext == "xrdml":
        return parse_xrdml(raw)
    if raw[:2] == b"FI":
        return parse_rigaku_raw(raw)
    if ext == "ras" or b"*RAS_INT_START" in raw[:200000]:
        return parse_ras(raw)
    return parse_text_xy(raw)


def make_demo_pattern():
    """Synthetic CeO2-like (Fm-3m, a = 5.411 Å) pattern with Kα1/Kα2 doublet and noise."""
    rng = np.random.default_rng(7)
    x = np.arange(20.0, 90.0001, 0.02)
    a = 5.411
    peaks = [((1, 1, 1), 100), ((2, 0, 0), 29), ((2, 2, 0), 51), ((3, 1, 1), 42),
             ((2, 2, 2), 8), ((4, 0, 0), 7), ((3, 3, 1), 15), ((4, 2, 0), 10), ((4, 2, 2), 13)]
    y = 900 * np.exp(-x / 25) + 60
    for lam, scale in ((1.540598, 1.0), (1.544426, 0.5)):
        for (h, k, l), I in peaks:
            d = a / math.sqrt(h * h + k * k + l * l)
            s = lam / (2 * d)
            if s >= 1:
                continue
            c = 2 * math.degrees(math.asin(s))
            w = 0.18 + 0.002 * c
            u = (x - c) / w
            y += scale * I * 30 * (0.5 / (1 + 4 * u * u) + 0.5 * np.exp(-4 * math.log(2) * u * u))
    y = rng.poisson(np.clip(y, 0, None)).astype(float)
    return x, y, {"format": "Synthetic demo (CeO₂-like, Fm-3m, a = 5.411 Å)"}


# =============================================================================
# 2. PROCESSING
# =============================================================================
def strip_kalpha2(x, y, lam1, lam2, ratio=0.5):
    """Rachinger Kα2 stripping on an (approximately) uniform grid."""
    y1 = y.astype(float).copy()
    if lam1 is None or lam2 is None or lam2 <= lam1:
        return y1
    step = np.median(np.diff(x))
    x0 = x[0]
    for i in range(len(x)):
        th1 = math.radians(x[i] / 2.0)
        s2 = math.sin(th1) * lam2 / lam1
        if s2 >= 1:
            continue
        shift = 2.0 * (math.degrees(math.asin(s2)) - x[i] / 2.0)
        xs = x[i] - shift
        if xs < x0:
            continue
        j = (xs - x0) / step
        j0 = int(math.floor(j))
        f = j - j0
        if j0 + 1 < i:
            val = y1[j0] * (1 - f) + y1[j0 + 1] * f
        elif j0 < i:
            val = y1[j0] * (1 - f) + y[i] * f
        else:
            continue
        y1[i] = y[i] - ratio * val
    return y1


def snip_baseline(y, half_window_pts):
    v = np.log(np.log(np.sqrt(np.clip(y, 0, None) + 1.0) + 1.0) + 1.0)
    n = len(v)
    m = int(max(1, min(half_window_pts, (n - 1) // 2)))
    for p in range(1, m + 1):
        mid = 0.5 * (v[: n - 2 * p] + v[2 * p:])
        v[p: n - p] = np.minimum(v[p: n - p], mid)
    return (np.exp(np.exp(v) - 1.0) - 1.0) ** 2 - 1.0


def als_baseline(y, lam=1e6, p=0.01, niter=12):
    L = len(y)
    D = sparse.diags([1.0, -2.0, 1.0], [0, -1, -2], shape=(L, L - 2))
    DD = lam * D.dot(D.transpose())
    w = np.ones(L)
    z = y
    for _ in range(niter):
        W = sparse.spdiags(w, 0, L, L)
        z = spsolve((W + DD).tocsc(), w * y)
        w = p * (y > z) + (1 - p) * (y < z)
    return np.asarray(z)


def modpoly_baseline(x, y, degree=4, niter=200):
    xs = (x - x.mean()) / (x.std() + 1e-12)
    yy = y.astype(float).copy()
    base = yy
    for _ in range(niter):
        c = np.polyfit(xs, yy, degree)
        base = np.polyval(c, xs)
        new = np.minimum(yy, base)
        if np.allclose(new, yy, rtol=1e-6, atol=1e-9):
            break
        yy = new
    return base


@st.cache_data(show_spinner=False)
def process_pattern(x, y, opt: dict):
    m = (x >= opt["xmin"]) & (x <= opt["xmax"])
    x, y = x[m], y[m]
    if len(x) < 20:
        raise ValueError("Too few points in the selected 2θ range.")
    dx = np.diff(x)
    step = float(np.median(dx))
    if np.std(dx) / step > 0.05:  # non-uniform grid → resample
        xn = np.arange(x[0], x[-1] + step / 2, step)
        y = np.interp(xn, x, y)
        x = xn
    out = {"x": x, "y_raw": y.astype(float), "step": step}
    y1 = strip_kalpha2(x, y, opt["lam1"], opt["lam2"], opt["k2ratio"]) if opt["kalpha2"] else y.astype(float)
    out["y_k1"] = y1
    if opt["smooth"]:
        w = int(opt["sg_window"]) | 1
        w = max(w, opt["sg_order"] + 2 + ((opt["sg_order"] + 2) % 2 == 0))
        w = min(w, (len(x) // 2) * 2 - 1)
        ys = savgol_filter(y1, w, int(opt["sg_order"]))
    else:
        ys = y1.copy()
    out["y_smooth"] = ys
    method = opt["bg_method"]
    if method.startswith("SNIP"):
        bg = snip_baseline(ys, opt["snip_width"] / step)
    elif method.startswith("Asymmetric"):
        bg = als_baseline(ys, 10 ** opt["als_lam"], opt["als_p"])
    elif method.startswith("Polynomial"):
        bg = modpoly_baseline(x, ys, int(opt["poly_deg"]))
    elif method.startswith("Constant"):
        bg = np.full_like(ys, np.percentile(ys, opt["const_pct"]))
    else:
        bg = np.zeros_like(ys)
    out["bg"] = bg
    out["y_corr"] = ys - bg            # smoothed, background-subtracted
    out["y_corr_unsmoothed"] = y1 - bg  # for fitting
    return out


# =============================================================================
# 3. PEAK DETECTION & PROFILE FITTING
# =============================================================================
LN2 = math.log(2.0)


def _gauss(x, x0, w):
    return np.exp(-4.0 * LN2 * ((x - x0) / w) ** 2)


def _lorentz(x, x0, w):
    return 1.0 / (1.0 + 4.0 * ((x - x0) / w) ** 2)


def profile_value(x, x0, H, w, eta, kind):
    if kind == "Gaussian":
        return H * _gauss(x, x0, w)
    if kind == "Lorentzian":
        return H * _lorentz(x, x0, w)
    return H * (eta * _lorentz(x, x0, w) + (1.0 - eta) * _gauss(x, x0, w))


def profile_area(H, w, eta, kind):
    ag = H * w * math.sqrt(math.pi / (4.0 * LN2))
    al = H * w * math.pi / 2.0
    if kind == "Gaussian":
        return ag
    if kind == "Lorentzian":
        return al
    return eta * al + (1.0 - eta) * ag


def _parse_float_list(s):
    vals = []
    for p in re.split(r"[,;\s]+", s or ""):
        try:
            vals.append(float(p))
        except ValueError:
            pass
    return vals


def detect_peaks_n(x, yc, n_expected=0, height_pct=10.0, prom_pct=4.0, min_sep=0.15, min_width_pts=3):
    """find_peaks on the background-subtracted curve.

    n_expected > 0 → the n most prominent peaks are kept (thresholds relaxed);
    n_expected = 0 → peaks above the height/prominence thresholds are kept.
    Returns a DataFrame with 2θ, intensity, prominence and an FWHM estimate.
    """
    step = float(np.median(np.diff(x)))
    ymax = float(np.max(yc)) if np.max(yc) > 0 else 1.0
    dist = max(1, int(round(min_sep / step)))
    if n_expected and n_expected > 0:
        idx, pr = find_peaks(yc, height=0.01 * ymax, prominence=0.005 * ymax, distance=dist,
                             width=max(1, min_width_pts))
        if len(idx):
            keep = np.argsort(pr["prominences"])[::-1][:int(n_expected)]
            idx = np.sort(idx[keep])
    else:
        idx, _ = find_peaks(yc, height=height_pct / 100.0 * ymax, prominence=prom_pct / 100.0 * ymax,
                            distance=dist, width=max(1, min_width_pts))
    if len(idx) == 0:
        return pd.DataFrame(columns=["2θ (°)", "Intensity", "Prominence", "FWHM est. (°)"])
    prom = peak_prominences(yc, idx)[0]
    wid = peak_widths(yc, idx, rel_height=0.5)[0] * step
    pos = np.array([refine_position(x, yc, x[i], 2 * step) for i in idx])
    return pd.DataFrame({"2θ (°)": pos, "Intensity": yc[idx], "Prominence": prom,
                         "FWHM est. (°)": np.maximum(wid, 2 * step)})


def refine_position(x, y, guess, window):
    """Local maximum within ±window of guess, refined by a 3-point parabola."""
    m = np.where((x >= guess - window) & (x <= guess + window))[0]
    if len(m) == 0:
        return float(guess)
    j = m[np.argmax(y[m])]
    if 0 < j < len(x) - 1:
        y0, y1, y2 = y[j - 1], y[j], y[j + 1]
        den = y0 - 2 * y1 + y2
        if den < 0:
            off = 0.5 * (y0 - y2) / den
            if abs(off) <= 1:
                return float(x[j] + off * (x[j + 1] - x[j - 1]) / 2)
    return float(x[j])


def track_peak(x, y, ref_pos, window, min_prom_frac=0.03):
    """Find the peak corresponding to ref_pos within ±window. Returns (position, intensity) or (nan, nan)."""
    m = np.where((x >= ref_pos - window) & (x <= ref_pos + window))[0]
    if len(m) < 3:
        return np.nan, np.nan
    seg = y[m]
    idx, pr = find_peaks(seg, prominence=min_prom_frac * max(float(np.max(y)), 1e-12))
    if len(idx) == 0:
        j = int(np.argmax(seg))
        if j in (0, len(seg) - 1):  # rising edge only — no real maximum inside the window
            return np.nan, np.nan
        cand = [j]
    else:
        cand = list(idx)
    # nearest maximum to the reference position, weighted by its height
    score = [abs(x[m[c]] - ref_pos) / window - 0.3 * seg[c] / max(seg.max(), 1e-12) for c in cand]
    j = cand[int(np.argmin(score))]
    pos = refine_position(x, y, x[m[j]], 2 * float(np.median(np.diff(x))))
    return pos, float(seg[j])


@st.cache_data(show_spinner=False)
def fit_peaks(x, y, centers, heights, widths, kind, win_factor, bg_mode, max_shift=None):
    """Fit all peaks. Overlapping windows are grouped and fitted simultaneously."""
    step = float(np.median(np.diff(x)))
    n = len(centers)
    envelope = np.zeros_like(x)
    local_bg = np.full_like(x, np.nan)
    components = []

    if n == 0:
        return pd.DataFrame(), envelope, local_bg, components
    half = np.maximum(win_factor * widths, 0.15)
    lo, hi = centers - half, centers + half
    groups, cur = [], [0]
    for i in range(1, n):
        if lo[i] <= max(hi[j] for j in cur):
            cur.append(i)
        else:
            groups.append(cur)
            cur = [i]
    groups.append(cur)
    npp = 4 if kind == "Pseudo-Voigt" else 3
    nbg = {"None": 0, "Constant": 1, "Linear": 2}[bg_mode]
    comp_curves = [None] * n
    results = [None] * n
    for g in groups:
        glo, ghi = min(lo[i] for i in g), max(hi[i] for i in g)
        msk = (x >= glo) & (x <= ghi)
        xx, yy = x[msk], y[msk]
        xc = 0.5 * (glo + ghi)
        p0, lb, ub = [], [], []
        for i in g:
            dc = max(widths[i], 3 * step) if not max_shift else max(float(max_shift), step)
            hgt = max(float(heights[i]), 1e-9)
            p0 += [centers[i], hgt, max(widths[i], 1.5 * step)]
            lb += [centers[i] - dc, 0.0, 0.5 * step]
            ub += [centers[i] + dc, max(hgt * 5, 1e-6), max(4 * widths[i], 0.5, 6 * step)]
            if npp == 4:
                p0.append(0.5)
                lb.append(0.0)
                ub.append(1.0)
        if nbg >= 1:
            b0 = float(np.percentile(yy, 5)) if len(yy) else 0.0
            p0.append(b0)
            span = float(np.ptp(yy)) + 1.0
            lb.append(b0 - 2 * span)
            ub.append(b0 + 2 * span)
        if nbg == 2:
            p0.append(0.0)
            lb.append(-np.inf)
            ub.append(np.inf)
        p0 = np.clip(p0, np.array(lb) + 1e-12, np.array(ub) - 1e-12)

        def model(xv, *p, _g=g):
            out = np.zeros_like(xv, dtype=float)
            for k in range(len(_g)):
                q = p[k * npp:(k + 1) * npp]
                eta = q[3] if npp == 4 else 0.0
                out += profile_value(xv, q[0], q[1], q[2], eta, kind)
            o = len(_g) * npp
            if nbg >= 1:
                out += p[o]
            if nbg == 2:
                out += p[o + 1] * (xv - xc)
            return out

        ok = True
        try:
            if len(xx) <= len(p0):
                raise RuntimeError("too few points")
            popt, pcov = curve_fit(model, xx, yy, p0=p0, bounds=(lb, ub), maxfev=20000)
            perr = np.sqrt(np.clip(np.diag(pcov), 0, None)) if np.all(np.isfinite(pcov)) else np.full(len(popt), np.nan)
        except Exception:
            ok = False
            popt = np.array(p0, dtype=float)
            perr = np.full(len(popt), np.nan)
        yfit = model(xx, *popt)
        ss_res = float(np.sum((yy - yfit) ** 2))
        ss_tot = float(np.sum((yy - yy.mean()) ** 2)) or 1.0
        r2 = 1 - ss_res / ss_tot
        o = len(g) * npp
        bgv = np.zeros_like(xx)
        if nbg >= 1:
            bgv = bgv + popt[o]
        if nbg == 2:
            bgv = bgv + popt[o + 1] * (xx - xc)
        local_bg[msk] = bgv
        for k, i in enumerate(g):
            q = popt[k * npp:(k + 1) * npp]
            e = perr[k * npp:(k + 1) * npp]
            eta = float(q[3]) if npp == 4 else (1.0 if kind == "Lorentzian" else 0.0)
            comp = profile_value(x, q[0], q[1], q[2], eta if npp == 4 else 0.0, kind)
            comp_curves[i] = comp
            envelope += comp
            area = profile_area(q[1], q[2], eta, kind)
            results[i] = {
                "2θ (°)": float(q[0]), "σ 2θ (°)": float(e[0]),
                "Height": float(q[1]), "FWHM (°)": float(q[2]), "σ FWHM (°)": float(e[2]),
                "η (Lorentz fraction)": eta, "Area": float(area),
                "Integral breadth (°)": float(area / q[1]) if q[1] > 0 else np.nan,
                "Group": groups.index(g) + 1, "Group R²": r2, "Fit OK": ok,
            }
    df = pd.DataFrame(results)
    df.insert(0, "Peak", np.arange(1, len(df) + 1))
    return df, envelope, local_bg, comp_curves


# =============================================================================
# 4. CRYSTALLOGRAPHY: CIF, METRIC, REFLECTIONS, INDEXING, LATTICE REFINEMENT
# =============================================================================
def _cif_num(v):
    if v is None:
        return None
    v = str(v).strip()
    if v in ("?", "."):
        return None
    v = re.sub(r"\(.*?\)", "", v)
    try:
        return float(v)
    except ValueError:
        return None


def parse_cif_text(text: str):
    """Minimal CIF reader: returns {tag: value} and list of loops [{tags:[], rows:[[...]]}]."""
    tokens = []
    lines = text.splitlines()
    i = 0
    tok_re = re.compile(r"'(?:[^']|'(?=\S))*'|\"(?:[^\"]|\"(?=\S))*\"|\S+")
    while i < len(lines):
        ln = lines[i]
        if ln.startswith(";"):
            buf = [ln[1:]]
            i += 1
            while i < len(lines) and not lines[i].startswith(";"):
                buf.append(lines[i])
                i += 1
            tokens.append("\n".join(buf).strip())
            i += 1
            continue
        for t in tok_re.findall(ln):
            if t.startswith("#"):
                break
            if (t[0] == t[-1]) and t[0] in "'\"" and len(t) >= 2:
                t = t[1:-1]
            tokens.append(t)
        i += 1
    blocks = []
    cur = None
    j = 0
    while j < len(tokens):
        t = tokens[j]
        tl = t.lower()
        if tl.startswith("data_"):
            cur = {"name": t[5:], "items": {}, "loops": []}
            blocks.append(cur)
            j += 1
            continue
        if cur is None:
            cur = {"name": "", "items": {}, "loops": []}
            blocks.append(cur)
        if tl == "loop_":
            j += 1
            tags = []
            while j < len(tokens) and tokens[j].startswith("_"):
                tags.append(tokens[j].lower())
                j += 1
            vals = []
            while j < len(tokens) and not tokens[j].startswith("_") and tokens[j].lower() != "loop_" \
                    and not tokens[j].lower().startswith("data_"):
                vals.append(tokens[j])
                j += 1
            if tags:
                rows = [vals[k:k + len(tags)] for k in range(0, len(vals) - len(tags) + 1, len(tags))]
                cur["loops"].append({"tags": tags, "rows": rows})
            continue
        if t.startswith("_"):
            val = tokens[j + 1] if j + 1 < len(tokens) else None
            cur["items"][tl] = val
            j += 2
            continue
        j += 1
    for b in blocks:
        if "_cell_length_a" in b["items"]:
            return b
    if blocks:
        return blocks[0]
    raise ValueError("Empty CIF.")


def parse_symop(s):
    s = s.strip().strip("'\"").lower().replace(" ", "")
    comps = s.split(",")
    if len(comps) != 3:
        raise ValueError(f"Bad symmetry operator: {s}")
    R = np.zeros((3, 3))
    t = np.zeros(3)
    for r, comp in enumerate(comps):
        if comp[0] not in "+-":
            comp = "+" + comp
        for sign, body in re.findall(r"([+-])([^+-]+)", comp):
            sg = -1.0 if sign == "-" else 1.0
            m = re.match(r"^(\d*\.?\d*(?:/\d+)?)\*?([xyz])$", body)
            if m:
                coef = m.group(1)
                c = 1.0
                if coef:
                    c = (float(coef.split("/")[0]) / float(coef.split("/")[1])) if "/" in coef else float(coef)
                R[r, "xyz".index(m.group(2))] += sg * c
                continue
            m2 = re.match(r"^([xyz])\*?(\d*\.?\d*(?:/\d+)?)$", body)
            if m2 and m2.group(2):
                coef = m2.group(2)
                c = (float(coef.split("/")[0]) / float(coef.split("/")[1])) if "/" in coef else float(coef)
                R[r, "xyz".index(m2.group(1))] += sg * c
                continue
            if "/" in body:
                a, b = body.split("/")
                t[r] += sg * float(a) / float(b)
            else:
                t[r] += sg * float(body)
    return R, t


def _element_from(s):
    m = re.match(r"([A-Z][a-z]?)", s.strip())
    if not m:
        m = re.match(r"([a-zA-Z]{1,2})", s.strip())
        if not m:
            return None
        sym = m.group(1).capitalize()
    else:
        sym = m.group(1)
    if sym in Z_OF:
        return sym
    if sym[0] in Z_OF:
        return sym[0]
    return None


@st.cache_data(show_spinner=False)
def read_cif(raw: bytes):
    blk = parse_cif_text(raw.decode("utf-8", errors="ignore"))
    it = blk["items"]
    cell = [_cif_num(it.get(k)) for k in ("_cell_length_a", "_cell_length_b", "_cell_length_c",
                                         "_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma")]
    if any(v is None for v in cell[:3]):
        raise ValueError("CIF lacks _cell_length_a/b/c.")
    cell = [c if c is not None else 90.0 for c in cell]
    info = {"cell": cell, "name": blk.get("name", "")}
    for key, tags in {"formula": ["_chemical_formula_sum", "_chemical_formula_structural"],
                      "sg": ["_space_group_name_h-m_alt", "_symmetry_space_group_name_h-m"],
                      "sg_number": ["_space_group_it_number", "_symmetry_int_tables_number"],
                      "Z": ["_cell_formula_units_z"], "M": ["_chemical_formula_weight"]}.items():
        for tg in tags:
            if it.get(tg) not in (None, "?", "."):
                info[key] = it.get(tg)
                break
    ops = []
    atoms = []
    for lp in blk["loops"]:
        tags = lp["tags"]
        for tg in ("_symmetry_equiv_pos_as_xyz", "_space_group_symop_operation_xyz",
                   "_space_group_symop.operation_xyz"):
            if tg in tags:
                ci = tags.index(tg)
                for row in lp["rows"]:
                    try:
                        ops.append(parse_symop(row[ci]))
                    except Exception:
                        pass
        if "_atom_site_fract_x" in tags:
            ix, iy, iz = (tags.index(f"_atom_site_fract_{c}") for c in "xyz")
            it_ = tags.index("_atom_site_type_symbol") if "_atom_site_type_symbol" in tags else None
            il = tags.index("_atom_site_label") if "_atom_site_label" in tags else None
            io = tags.index("_atom_site_occupancy") if "_atom_site_occupancy" in tags else None
            for row in lp["rows"]:
                el = None
                if it_ is not None:
                    el = _element_from(row[it_])
                if el is None and il is not None:
                    el = _element_from(row[il])
                xyz = [_cif_num(row[ix]), _cif_num(row[iy]), _cif_num(row[iz])]
                if el is None or any(v is None for v in xyz):
                    continue
                occ = _cif_num(row[io]) if io is not None else 1.0
                atoms.append((el, np.array(xyz, float), occ if occ is not None else 1.0))
    if not ops:
        ops = [(np.eye(3), np.zeros(3))]
        info["warning"] = ("No symmetry operators found in the CIF — the structure is treated as P1, "
                           "so systematic absences cannot be applied.")
    info["n_ops"] = len(ops)
    info["atoms"] = atoms
    info["ops"] = ops
    return info


def metric_tensor(cell):
    a, b, c, al, be, ga = cell
    ca, cb, cg = (math.cos(math.radians(v)) for v in (al, be, ga))
    return np.array([[a * a, a * b * cg, a * c * cb],
                     [a * b * cg, b * b, b * c * ca],
                     [a * c * cb, b * c * ca, c * c]])


def cell_from_metric(G):
    a, b, c = (math.sqrt(G[i, i]) for i in range(3))
    al = math.degrees(math.acos(np.clip(G[1, 2] / (b * c), -1, 1)))
    be = math.degrees(math.acos(np.clip(G[0, 2] / (a * c), -1, 1)))
    ga = math.degrees(math.acos(np.clip(G[0, 1] / (a * b), -1, 1)))
    V = math.sqrt(max(np.linalg.det(G), 0))
    return np.array([a, b, c, al, be, ga, V])


def suggest_system(cell, sg_number=None):
    a, b, c, al, be, ga = cell
    e = lambda u, v, tol=1e-3: abs(u - v) <= tol * max(abs(u), abs(v), 1)  # noqa: E731
    r90 = lambda v: abs(v - 90) < 0.01  # noqa: E731
    try:
        n = int(float(sg_number)) if sg_number is not None else None
    except ValueError:
        n = None
    if e(a, b) and e(b, c) and r90(al) and r90(be) and r90(ga):
        return "Cubic"
    if e(a, b) and e(b, c) and e(al, be, 1e-4) and e(be, ga, 1e-4):
        return "Trigonal (rhombohedral axes)"
    if e(a, b) and r90(al) and r90(be) and abs(ga - 120) < 0.01:
        if n is not None and 143 <= n <= 167:
            return "Trigonal (hexagonal axes)"
        return "Hexagonal"
    if e(a, b) and r90(al) and r90(be) and r90(ga):
        return "Tetragonal"
    if r90(al) and r90(be) and r90(ga):
        return "Orthorhombic"
    if r90(al) and r90(ga):
        return "Monoclinic (b-unique, β ≠ 90°)"
    if r90(al) and r90(be):
        return "Monoclinic (c-unique, γ ≠ 90°)"
    return "Triclinic"


def _hkl_grid(cell, wl, tth_min, tth_max, max_hkl=60):
    G = metric_tensor(cell)
    Gs = np.linalg.inv(G)
    sin_max = math.sin(math.radians(min(tth_max, 179.0) / 2))
    dmin = wl / (2 * sin_max)
    lims = [min(int(cell[i] / dmin) + 1, max_hkl) for i in range(3)]
    h = np.arange(-lims[0], lims[0] + 1)
    k = np.arange(-lims[1], lims[1] + 1)
    l = np.arange(-lims[2], lims[2] + 1)  # noqa: E741
    H = np.array(np.meshgrid(h, k, l, indexing="ij")).reshape(3, -1).T
    H = H[np.any(H != 0, axis=1)]
    Q = np.einsum("ij,jk,ik->i", H, Gs, H)
    keep = (Q > 0) & (Q <= 1.0 / dmin ** 2 + 1e-12)
    H, Q = H[keep], Q[keep]
    d = 1.0 / np.sqrt(Q)
    tth = 2 * np.degrees(np.arcsin(np.clip(wl / (2 * d), -1, 1)))
    keep = tth >= tth_min
    return H[keep], d[keep], tth[keep]


def _centering_ok(H, cen):
    h, k, l = H[:, 0], H[:, 1], H[:, 2]  # noqa: E741
    if cen == "I":
        return (h + k + l) % 2 == 0
    if cen == "F":
        return ((h % 2 == k % 2) & (k % 2 == l % 2))
    if cen == "C":
        return (h + k) % 2 == 0
    if cen == "A":
        return (k + l) % 2 == 0
    if cen == "B":
        return (h + l) % 2 == 0
    if cen == "R (obverse, hex axes)":
        return (-h + k + l) % 3 == 0
    return np.ones(len(H), bool)


def _family_rep(members):
    return max(members, key=lambda t: (sum(v >= 0 for v in t), t))


def hkl_text(hkl):
    return "(" + ("".join(str(v) for v in hkl) if max(abs(v) for v in hkl) < 10
                  else " ".join(str(v) for v in hkl)) + ")"


def _group_families(H, d, tth, F2=None):
    fam = {}
    F2n = F2 / F2.max() if F2 is not None and F2.max() > 0 else None
    for i in range(len(H)):
        key = (round(float(d[i]), 5),) + ((round(float(F2n[i]), 4),) if F2n is not None else ())
        fam.setdefault(key, []).append(i)
    out = []
    for key, idx in fam.items():
        members = [tuple(int(v) for v in H[j]) for j in idx]
        out.append({"hkl": _family_rep(members), "d": float(d[idx[0]]), "tth": float(tth[idx[0]]),
                    "mult": len(idx), "F2": float(F2[idx[0]]) if F2 is not None else 1.0})
    return out


def _merge_coincident(refs, tol=0.01):
    refs = sorted(refs, key=lambda r: r["tth"])
    merged = []
    for r in refs:
        if merged and abs(r["tth"] - merged[-1]["tth"]) < tol:
            m = merged[-1]
            if r["I"] > m["I_main"]:
                m["hkl"], m["I_main"] = r["hkl"], r["I"]
            m["I"] += r["I"]
            m["label"] += "/" + hkl_text(r["hkl"])
            m["mult"] += r["mult"]
        else:
            merged.append({**r, "I_main": r["I"], "label": hkl_text(r["hkl"])})
    return merged


def _fscatt(Z, s2):
    """Empirical atomic scattering-factor approximation f(Z, s), s = sinθ/λ."""
    b = 11.8 * Z ** (-0.42)
    return Z * np.exp(-b * s2)


@st.cache_data(show_spinner=False)
def reference_from_cif(raw: bytes, wl, tth_min, tth_max, min_rel):
    info = read_cif(raw)
    cell = info["cell"]
    H, d, tth = _hkl_grid(cell, wl, tth_min, tth_max)
    pos, Zs, occ = [], [], []
    for el, xyz, oc in info["atoms"]:
        seen = []
        for R, t in info["ops"]:
            p = (R @ xyz + t) % 1.0
            p = np.where(np.abs(p - 1.0) < 1e-4, 0.0, p)
            if not any(np.all(np.abs(((p - q) + 0.5) % 1.0 - 0.5) < 1e-3) for q in seen):
                seen.append(p)
        for p in seen:
            pos.append(p)
            Zs.append(Z_OF[el])
            occ.append(oc)
    if pos:
        pos = np.array(pos)
        Zs = np.array(Zs, float)
        occ = np.array(occ, float)
        s2 = (1.0 / (2 * d)) ** 2
        F2 = np.zeros(len(H))
        chunk = max(1, int(2e6 // max(len(pos), 1)))
        for c0 in range(0, len(H), chunk):
            Hc = H[c0:c0 + chunk]
            ph = 2 * np.pi * Hc @ pos.T
            f = _fscatt(Zs[None, :], s2[c0:c0 + chunk, None]) * occ[None, :]
            F = np.sum(f * np.exp(1j * ph), axis=1)
            F2[c0:c0 + chunk] = np.abs(F) ** 2
        keep = F2 > 1e-6 * F2.max()
        H, d, tth, F2 = H[keep], d[keep], tth[keep], F2[keep]
        info["intensity_model"] = "structure factors (approximate f) × multiplicity × Lorentz-polarisation"
    else:
        F2 = np.ones(len(H))
        info["intensity_model"] = "no atoms in CIF — positions only"
    fams = _group_families(H, d, tth, F2)
    for f in fams:
        th = math.radians(f["tth"] / 2)
        lp = (1 + math.cos(2 * th) ** 2) / (math.sin(th) ** 2 * math.cos(th))
        f["I"] = f["mult"] * f["F2"] * lp
    if fams:
        mx = max(f["I"] for f in fams)
        for f in fams:
            f["I"] = 100 * f["I"] / mx
    refs = [f for f in fams if f["I"] >= min_rel]
    refs = _merge_coincident(refs)
    mx = max((r["I"] for r in refs), default=1)
    for r in refs:
        r["I"] = 100 * r["I"] / mx
    return info, refs


def reference_from_trial(cell, centering, wl, tth_min, tth_max):
    H, d, tth = _hkl_grid(cell, wl, tth_min, tth_max)
    H, d, tth = H[_centering_ok(H, centering)], d[_centering_ok(H, centering)], tth[_centering_ok(H, centering)]
    fams = _group_families(H, d, tth, None)
    for f in fams:
        f["I"] = 100.0
    return _merge_coincident(fams)


def match_to_reference(obs_tth, refs, tol):
    pairs = []
    for i, o in enumerate(obs_tth):
        for j, r in enumerate(refs):
            dlt = abs(o - r["tth"])
            if dlt <= tol:
                pairs.append((dlt - 1e-4 * r["I"] / 100.0, i, j))
    pairs.sort()
    used_o, used_r, out = set(), set(), {}
    for _, i, j in pairs:
        if i in used_o or j in used_r:
            continue
        used_o.add(i)
        used_r.add(j)
        out[i] = j
    return out


def _cubic_allowed(lattice, nmax=120):
    reps = {}
    for h in range(0, 12):
        for k in range(0, h + 1):
            for l in range(0, k + 1):  # noqa: E741
                N = h * h + k * k + l * l
                if N == 0 or N > nmax:
                    continue
                if lattice == "I" and (h + k + l) % 2:
                    continue
                if lattice in ("F", "Diamond") and not (h % 2 == k % 2 == l % 2):
                    continue
                if lattice == "Diamond" and (h % 2 == 0) and (h + k + l) % 4 != 0:
                    continue
                reps.setdefault(N, (h, k, l))
    return dict(sorted(reps.items()))


def cubic_autoindex(tth, wl, tol):
    """sin²θ-ratio indexing for cubic lattices (P, I, F, diamond)."""
    if len(tth) < 2:
        return None
    s2 = np.sin(np.radians(np.asarray(tth) / 2)) ** 2
    best = None
    for pref, lat in enumerate(["Diamond", "F", "I", "P"]):
        allowed = _cubic_allowed(lat)
        Ns = np.array(list(allowed.keys()))
        for N1 in Ns[:8]:
            a = wl * math.sqrt(N1) / (2 * math.sqrt(s2[0]))
            tth_N = 2 * np.degrees(np.arcsin(np.clip(wl * np.sqrt(Ns) / (2 * a), -1, 1)))
            valid = wl * np.sqrt(Ns) / (2 * a) < 1
            assign = []
            for t in tth:
                dd = np.where(valid, np.abs(tth_N - t), np.inf)
                j = int(np.argmin(dd))
                assign.append((Ns[j], dd[j]) if dd[j] <= tol else (None, np.inf))
            matched = sum(1 for n_, _ in assign if n_ is not None)
            used = {n_ for n_, _ in assign if n_ is not None}
            missing = sum(1 for k, N in enumerate(Ns) if valid[k] and tth_N[k] < max(tth) and N not in used)
            fom = matched - 0.3 * missing
            rms = math.sqrt(np.mean([e ** 2 for n_, e in assign if n_ is not None])) if matched else 9
            key = (fom, -rms, -pref)
            if best is None or key > best[0]:
                best = (key, lat, a, [(allowed[n_] if n_ is not None else None) for n_, _ in assign])
    return {"lattice": best[1], "a": best[2], "hkl": best[3]}


# ---- space-group handling (systematic absences) ----------------------------------------------------
# gemmi (MPL-2.0) supplies the 230 space groups with all their settings and the complete reflection
# conditions. Without it only the lattice-centring conditions are applied.
try:
    import gemmi  # noqa: E402
    HAVE_GEMMI = True
except Exception:  # noqa: BLE001
    gemmi = None
    HAVE_GEMMI = False

SYS_AUTO = "Not sure — suggest automatically"
AUTO_INDEX_SYSTEMS = ("Cubic", "Tetragonal", "Hexagonal", "Trigonal (hexagonal axes)", "Orthorhombic")
_CENTRINGS = {"Cubic": ("P", "I", "F"), "Tetragonal": ("P", "I"), "Hexagonal": ("P",),
              "Trigonal (hexagonal axes)": ("R (obverse, hex axes)", "P"), "Orthorhombic": ("P", "C", "I", "F")}
_NPAR = {"Cubic": 1, "Tetragonal": 2, "Hexagonal": 2, "Trigonal (hexagonal axes)": 2, "Orthorhombic": 3}
_SYM_RANK = {"Cubic": 0, "Hexagonal": 1, "Trigonal (hexagonal axes)": 2, "Tetragonal": 3, "Orthorhombic": 4}


def _gemmi_sg(sg):
    """gemmi SpaceGroup from a Hermann–Mauguin symbol (any setting) or an IT number; None if unknown."""
    if not HAVE_GEMMI:
        return None
    s_ = (sg or "").strip()
    if not s_:
        return None
    try:
        if re.fullmatch(r"\d{1,3}", s_):
            return gemmi.find_spacegroup_by_number(int(s_))
        return gemmi.find_spacegroup_by_name(s_)
    except Exception:  # noqa: BLE001
        return None


def sg_info(sg):
    """Crystal system, lattice centring and canonical symbol of a space group (gemmi when available)."""
    g = _gemmi_sg(sg)
    if g is None:
        sysn = system_from_sg(sg)
        return {"valid": bool(sysn), "system": sysn, "centring": centring_from_sg(sg), "hm": (sg or "").strip(),
                "number": None, "full_rules": False}
    cs = g.crystal_system_str()
    cen = g.centring_type()
    if cs == "cubic":
        sysn = "Cubic"
    elif cs == "tetragonal":
        sysn = "Tetragonal"
    elif cs == "orthorhombic":
        sysn = "Orthorhombic"
    elif cs == "hexagonal":
        sysn = "Hexagonal"
    elif cs == "trigonal":
        sysn = "Trigonal (rhombohedral axes)" if g.ext == "R" else "Trigonal (hexagonal axes)"
    elif cs == "monoclinic":
        parts = g.hm.split()
        sysn = "Monoclinic (c-unique, γ ≠ 90°)" if len(parts) == 4 and parts[1] == "1" and parts[2] == "1" \
            else "Monoclinic (b-unique, β ≠ 90°)"
    else:
        sysn = "Triclinic"
    cen_s = "R (obverse, hex axes)" if cen == "R" and sysn.startswith("Trigonal (hex") else \
        ("P" if cen == "R" else cen)
    return {"valid": True, "system": sysn, "centring": cen_s, "hm": g.hm, "number": g.number, "full_rules": True}


_ABS_CACHE = {}


def allowed_mask(H, cen="P", sg=None):
    """Reflections allowed by the lattice centring and (with gemmi) by every space-group reflection condition."""
    H = np.asarray(H, int)
    m = _centering_ok(H, cen) if cen else np.ones(len(H), bool)
    g = _gemmi_sg(sg) if sg else None
    if g is None or not len(H):
        return m
    key = g.xhm()
    cache = _ABS_CACHE.setdefault(key, {})
    ops = g.operations()
    out = m.copy()
    for i in np.nonzero(m)[0]:
        t = (int(H[i, 0]), int(H[i, 1]), int(H[i, 2]))
        a = cache.get(t)
        if a is None:
            a = cache[t] = bool(ops.is_systematically_absent(list(t)))
        out[i] = not a
    return out


def _q_obs(tth, wl):
    """Q = 1/d² (Å⁻²) from 2θ (degrees)."""
    return (2 * np.sin(np.radians(np.asarray(tth, float) / 2)) / wl) ** 2


_ROW_CACHE = {}


def _index_rows(system, hmax, cen="P", sg=None):
    """One representative allowed (hkl) per distinct row of the design matrix (equivalent reflections share Q)."""
    key = (system, hmax, cen, (sg or "").strip())
    if key in _ROW_CACHE:
        return _ROW_CACHE[key]
    r = np.arange(-hmax, hmax + 1)
    H = np.array(np.meshgrid(r, r, r, indexing="ij")).reshape(3, -1).T
    H = H[np.any(H != 0, axis=1)]
    H = H[allowed_mask(H, cen, sg)]
    # preferred representative: most non-negative indices, then the largest index tuple
    pref = np.lexsort((-H[:, 2], -H[:, 1], -H[:, 0], -(H >= 0).sum(axis=1)))
    H = H[pref]
    X = design_rows(system, H)
    _, first = np.unique(np.round(X, 6), axis=0, return_index=True)
    first = np.sort(first)
    _ROW_CACHE[key] = (H[first], X[first])
    return _ROW_CACHE[key]


def _score_candidates(Pc, X, Qo, wl, tol):
    """Vectorised evaluation of candidate parameter vectors.

    Pc: (m, npar) linear reciprocal-metric parameters; X: (r, npar) design rows; Qo: observed Q.
    Returns n_indexed, de Wolff-type figure of merit M and the RMS Δ2θ of the indexed lines.
    """
    Qc = Pc @ X.T                                    # (m, r)
    s = wl * np.sqrt(np.clip(Qc, 1e-12, None)) / 2
    tthc = np.where(s < 1, 2 * np.degrees(np.arcsin(np.clip(s, 0, 1))), np.inf)
    tth_o = 2 * np.degrees(np.arcsin(np.clip(wl * np.sqrt(Qo) / 2, 0, 1)))
    n_idx = np.zeros(len(Pc), int)
    sq = np.zeros(len(Pc))
    dq = np.zeros(len(Pc))
    for k, t in enumerate(tth_o):
        dd = np.abs(tthc - t)
        j = np.argmin(dd, axis=1)
        e = dd[np.arange(len(Pc)), j]
        ok = e <= tol
        n_idx += ok
        sq += np.where(ok, e ** 2, 0.0)
        dq += np.where(ok, np.abs(Qc[np.arange(len(Pc)), j] - Qo[k]), 0.0)
    qmax = float(np.max(Qo)) * (1 + 1e-6)
    n_calc = np.sum((Qc > 0) & (Qc <= qmax), axis=1)  # distinct possible lines up to the last observed one
    # floor ≈ the ΔQ of a 0.003° error at the last line, so that a trial that fits only one or two lines
    # exactly cannot obtain an unbounded figure of merit
    mean_dq = np.maximum(dq / np.maximum(n_idx, 1), 1e-4 * qmax)
    M = qmax / (2 * mean_dq * np.maximum(n_calc, 1))
    rms = np.sqrt(sq / np.maximum(n_idx, 1))
    return n_idx, M, rms


def _candidate_params(system, Qo, X_small, npar, wl):
    """Trial parameter vectors from low-angle lines assigned to low-index rows (vectorised Cramer/solve)."""
    low = Qo[:min(len(Qo), 6 if npar < 3 else 5)]
    cands = []
    if npar == 1:
        cands = (low[:, None] / X_small[:, 0][None, :]).reshape(-1, 1)
    else:
        import itertools
        rows = X_small
        for lines in itertools.combinations(range(len(low)), npar):
            idx = np.array(list(itertools.product(range(len(rows)), repeat=npar)))
            if npar == 3:
                idx = idx[(idx[:, 0] != idx[:, 1]) & (idx[:, 1] != idx[:, 2]) & (idx[:, 0] != idx[:, 2])]
            else:
                idx = idx[idx[:, 0] != idx[:, 1]]
            A = rows[idx]                                # (m, npar, npar)
            b = np.broadcast_to(low[list(lines)], (len(idx), npar))
            det = np.linalg.det(A)
            good = np.abs(det) > 1e-9
            if not good.any():
                continue
            sol = np.linalg.solve(A[good], b[good][..., None])[..., 0]
            cands.append(sol)
        cands = np.vstack(cands) if cands else np.empty((0, npar))
    cands = cands[np.all(cands > 0, axis=1)]
    # physically sensible cell edges (2–30 Å) and, for orthorhombic, the setting a ≤ b ≤ c
    edge = 1 / np.sqrt(cands)
    keep = np.all((edge >= 2.0) & (edge <= 30.0), axis=1)
    if npar == 3:
        keep &= (cands[:, 0] >= cands[:, 1]) & (cands[:, 1] >= cands[:, 2])
    cands = cands[keep]
    if len(cands):
        _, u = np.unique(np.round(np.log(cands), 3), axis=0, return_index=True)
        cands = cands[u]
    return cands


def cif_symmetry(ci):
    """(crystal system, Hermann–Mauguin symbol) of a parsed CIF — taken from its space group when valid."""
    inf = sg_info(ci.get("sg") or "") if ci.get("sg") else {"valid": False}
    if inf["valid"]:
        return inf["system"], inf["hm"]
    return suggest_system(ci["cell"], ci.get("sg_number")), (ci.get("sg") or "")


def autoindex_from_system(system, tth, wl, tol=0.15, centring=None, sg=None):
    """Index observed peaks knowing only the crystal system (and optionally the space group).

    Trial cells are generated from the low-angle lines, every trial is scored against all lines with a
    de Wolff-type figure of merit M = Q_max / (2 ⟨|ΔQ|⟩ N_calc), and the best cell is refined by Cohen's
    least-squares method. No starting cell is needed, so the result does not depend on any user guess.
    With a space group only the reflections it allows are generated (complete conditions with gemmi).
    Returns None when the system is not supported or no cell indexes at least half of the lines.
    """
    if system not in AUTO_INDEX_SYSTEMS:
        return None
    tth = np.asarray(tth, float)
    order = np.argsort(tth)
    t_sorted = tth[order]
    Qo_all = _q_obs(t_sorted, wl)
    Qo = Qo_all[:20]                                        # M20 convention
    npar = _NPAR[system]
    if len(Qo) < npar + 2:  # at least one more line than unknowns, plus one to test the solution
        return None
    if sg:
        inf = sg_info(sg)
        centring = inf["centring"] if inf["valid"] else centring
    cens = (centring,) if centring else _CENTRINGS[system]
    best = None
    for cen in cens:
        Hs, Xs = _index_rows(system, 2 if npar == 3 else 3, cen, sg)
        if npar >= 2:  # low-index rows only for the trial generation
            Xs_ = Xs[np.sum(Xs, axis=1) <= (13 if npar == 2 else 8)]
        else:
            Xs_ = Xs[Xs[:, 0] <= 60]
        if not len(Xs_):
            continue
        Hg, Xg = _index_rows(system, 6 if npar == 3 else 8, cen, sg)
        cands = _candidate_params(system, Qo, Xs_, npar, wl)
        if not len(cands):
            continue
        # quick screen on the first 8 lines, then full scoring of the best 300
        n8, M8, _ = _score_candidates(cands, Xg, Qo[:8], wl, tol)
        top = np.lexsort((-M8, -n8))[:300]
        n_, M_, rms_ = _score_candidates(cands[top], Xg, Qo, wl, tol)
        frac = n_ / len(Qo)
        score = np.where(frac >= 0.5, M_ * frac ** 6, 0.0)  # unindexed lines are penalised strongly
        k = int(np.argmax(score))
        cand = {"p": cands[top][k], "cen": cen, "score": float(score[k]), "n": int(n_[k])}
        if best is None or cand["score"] > best["score"]:
            best = cand
    if best is None or best["n"] < max(npar + 1, 0.5 * len(Qo)):
        return None
    Hg, Xg = _index_rows(system, 10 if npar < 3 else 8, best["cen"], sg)
    p = best["p"]
    for _ in range(3):  # assign → Cohen refinement → re-assign with the refined cell
        Qc = Xg @ p
        s = wl * np.sqrt(np.clip(Qc, 1e-12, None)) / 2
        tthc = np.where(s < 1, 2 * np.degrees(np.arcsin(np.clip(s, 0, 1))), np.inf)
        assign = []
        for t in t_sorted:
            j = int(np.argmin(np.abs(tthc - t)))
            assign.append(j if abs(tthc[j] - t) <= tol else None)
        ok = [i for i, j in enumerate(assign) if j is not None]
        if len(ok) < npar + 1:
            return None
        p = np.linalg.lstsq(Xg[[assign[i] for i in ok]], Qo_all[ok], rcond=None)[0]
        if np.any(p <= 0):
            return None
    H_ok = Hg[[assign[i] for i in ok]]
    try:
        lat = refine_lattice(system, H_ok, t_sorted[ok], wl, drift=False)
    except Exception:  # noqa: BLE001
        return None
    # never return a doubled 'supercell': halve edges while the smaller cell indexes as many lines
    red_cell, red = reduce_supercell(system, lat["cell"][:6], tth, wl, tol, best["cen"], sg, n_ref=len(ok))
    if red is not None and np.any(np.asarray(red_cell[:3]) < np.asarray(lat["cell"][:3]) * 0.75):
        ok_r = [i for i, h in enumerate(red["hkl"]) if h is not None]
        try:
            lat_r = refine_lattice(system, np.array([red["hkl"][i] for i in ok_r]), tth[ok_r], wl, drift=False)
        except Exception:  # noqa: BLE001
            lat_r = None
        if lat_r is not None:
            return {"system": system, "centring": best["cen"].split(" ")[0], "cell": lat_r["cell"],
                    "err": lat_r["err"], "hkl": red["hkl"], "n_indexed": len(ok_r), "n": len(tth),
                    "rms": float(lat_r["rms"]), "M": float(red["M"]), "score": float(red["score"]),
                    "N_sequence": [], "lat": lat_r, "sg": (sg or "").strip(), "reduced": True}
    n_i, M, rms = _score_candidates(p[None, :], Xg, Qo, wl, tol)
    hkl_sorted = [tuple(int(v) for v in Hg[j]) if j is not None else None for j in assign]
    hkl = [None] * len(tth)
    for pos_sorted, i_orig in enumerate(order):
        hkl[i_orig] = hkl_sorted[pos_sorted]
    seq = [int(round(float(Xg[j][0]))) if (j is not None and system == "Cubic") else None for j in assign]
    return {"system": system, "centring": best["cen"].split(" ")[0], "cell": lat["cell"], "err": lat["err"],
            "hkl": hkl, "n_indexed": len(ok), "n": len(tth), "rms": float(lat["rms"]), "M": float(M[0]),
            "score": float(M[0]) * (len(ok) / len(tth)) ** 6, "N_sequence": [v for v in seq if v is not None],
            "lat": lat, "sg": (sg or "").strip()}


def suggest_crystal_system(tth, wl, tol=0.15, centring=None, sg=None):
    """Rank the crystal systems by how well they index the observed peaks (d-spacing / sin²θ analysis).

    Every supported system is auto-indexed; solutions are ranked by the figure of merit weighted by the
    fraction of indexed lines. When a higher-symmetry solution indexes the same number of lines with at
    least 70 % of the best score it is preferred (a cubic cell is also a valid tetragonal/orthorhombic cell).
    """
    sols = []
    for system in AUTO_INDEX_SYSTEMS:
        try:
            r = autoindex_from_system(system, tth, wl, tol, centring, sg if sg and sg_info(sg)["system"] == system
                                      else None)
        except Exception:  # noqa: BLE001
            r = None
        if r is not None:
            sols.append(r)
    if not sols:
        return []
    sols.sort(key=lambda r: -r["score"])
    best = sols[0]
    for r in sorted(sols, key=lambda r: _SYM_RANK[r["system"]]):
        if r["n_indexed"] >= best["n_indexed"] and r["score"] >= 0.7 * best["score"]:
            if _SYM_RANK[r["system"]] < _SYM_RANK[best["system"]]:
                sols.remove(r)
                sols.insert(0, r)
            break
    return sols


def index_quality(hkl, n_lines, rms=None, tol=0.15):
    """'good' / 'fair' / 'poor' from the fraction of indexed lines and the RMS misfit."""
    frac = sum(h is not None for h in hkl) / max(n_lines, 1)
    if frac >= 0.9 and (rms is None or rms <= 0.35 * tol):
        return "good", frac
    if frac >= 0.75 and (rms is None or rms <= 0.6 * tol):
        return "fair", frac
    return "poor", frac


# ---- indexing from a starting cell, made independent of the starting values ----------------------
def reflections_for_cell(cell, wl, tth_min, tth_max, cen="P", sg=None):
    """Distinct allowed reflections (one representative hkl per d) of a cell between tth_min and tth_max."""
    H, d, tth = _hkl_grid(cell, wl, max(tth_min, 0.5), tth_max)
    if not len(H):
        return np.empty((0, 3), int), np.array([]), np.array([])
    m = allowed_mask(H, cen, sg)
    H, d, tth = H[m], d[m], tth[m]
    pref = np.lexsort((-H[:, 2], -H[:, 1], -H[:, 0], -(H >= 0).sum(axis=1)))
    H, d, tth = H[pref], d[pref], tth[pref]
    _, first = np.unique(np.round(d, 5), return_index=True)
    first = first[np.argsort(tth[first])]
    return H[first], d[first], tth[first]


def _assign_to_reflections(tth_obs, tth_ref, tol):
    """Nearest allowed reflection for every observed line (None when farther than tol)."""
    out = []
    for t in tth_obs:
        if not len(tth_ref):
            out.append(None)
            continue
        j = int(np.argmin(np.abs(tth_ref - t)))
        out.append(j if abs(tth_ref[j] - t) <= tol else None)
    return out


def evaluate_cell(system, cell, tth, wl, tol, cen="P", sg=None, refine=True, max_iter=12):
    """Assign hkl from a cell, refine (Cohen) and re-assign until the assignment no longer changes.

    Returns dict(cell, hkl, n_indexed, rms, M, score, iterations, converged, lat) or None.
    """
    tth = np.asarray(tth, float)
    lo, hi = float(np.min(tth)) - 3 * tol - 1, float(np.max(tth)) + 3 * tol + 1
    npar = len(system_param_names(system)) if system in SYSTEMS else 6
    cur = np.array(cell[:6], float)
    prev, lat, it = None, None, 0
    for it in range(1, max_iter + 1):
        try:
            H, d, tr = reflections_for_cell(cur, wl, lo, hi, cen, sg)
        except Exception:  # noqa: BLE001
            return None
        asg = _assign_to_reflections(tth, tr, tol)
        ok = [i for i, j in enumerate(asg) if j is not None]
        if len(ok) < max(npar, 1):
            return None
        key = tuple(asg)
        if not refine or key == prev:
            break
        prev = key
        try:
            lat = refine_lattice(system, H[[asg[i] for i in ok]], tth[ok], wl, drift=False)
        except Exception:  # noqa: BLE001
            return None
        cur = np.array(lat["cell"][:6], float)
    Hsel = [tuple(int(v) for v in H[j]) if j is not None else None for j in asg]
    Qo = _q_obs(tth, wl)
    Qc_all = _q_obs(tr, wl)
    dq = [abs(Qo[i] - Qc_all[asg[i]]) for i in ok]
    qmax = float(np.max(Qo)) * (1 + 1e-6)
    n_calc = int(np.sum(Qc_all <= qmax))
    M = qmax / (2 * max(float(np.mean(dq)), 1e-4 * qmax) * max(n_calc, 1))
    rms = float(np.sqrt(np.mean([(tth[i] - tr[asg[i]]) ** 2 for i in ok])))
    frac = len(ok) / len(tth)
    return {"cell": cur if refine else np.array(cell[:6], float), "hkl": Hsel, "n_indexed": len(ok), "n": len(tth),
            "rms": rms, "M": M, "score": M * frac ** 6, "iterations": it, "converged": key == prev or not refine,
            "lat": lat}


def _edges_to_p(system, edges):
    """Linear reciprocal-metric parameters (design_rows convention) from the independent cell edges."""
    e = np.asarray(edges, float)
    if system == "Cubic":
        return 1 / e[:, :1] ** 2
    if system == "Tetragonal":
        return np.c_[1 / e[:, 0] ** 2, 1 / e[:, 1] ** 2]
    if system in ("Hexagonal", "Trigonal (hexagonal axes)"):
        return np.c_[4 / (3 * e[:, 0] ** 2), 1 / e[:, 1] ** 2]
    return np.c_[1 / e[:, 0] ** 2, 1 / e[:, 1] ** 2, 1 / e[:, 2] ** 2]


def _grid_search_cell(system, cell0, tth, wl, tol, cen, sg, spread, step=0.005, top=1):
    """Exhaustive search on an ABSOLUTE logarithmic grid of cell edges (step 0.5 %) inside ±spread of cell0.

    Because the grid nodes are fixed numbers (exp(k·ln 1.005)), every starting cell whose search region
    contains the best node finds exactly the same node — the outcome no longer depends on the guess itself.
    """
    c0 = np.asarray(cell0, float)
    idx = {"Cubic": [0], "Tetragonal": [0, 2], "Hexagonal": [0, 2], "Trigonal (hexagonal axes)": [0, 2],
           "Orthorhombic": [0, 1, 2]}[system]
    dl = math.log1p(step)
    axes = []
    for i in idx:
        k0 = math.ceil(math.log(c0[i] * (1 - spread)) / dl)
        k1 = math.floor(math.log(c0[i] * (1 + spread)) / dl)
        axes.append(np.exp(np.arange(k0, k1 + 1) * dl))
    E = np.array(np.meshgrid(*axes, indexing="ij")).reshape(len(axes), -1).T
    Qo = _q_obs(np.sort(tth), wl)
    dmin = 1 / math.sqrt(float(Qo.max()))
    hmax = int(min(16, math.ceil(float(E.max()) / dmin) + 1))
    _, X = _index_rows(system, hmax, cen, sg)
    Pc = _edges_to_p(system, E)
    n_all, M_all = np.zeros(len(Pc), int), np.zeros(len(Pc))
    for k0 in range(0, len(Pc), 4000):  # chunks keep the (candidates × reflections) matrix small
        n_, M_, _ = _score_candidates(Pc[k0:k0 + 4000], X, Qo, wl, tol)
        n_all[k0:k0 + 4000], M_all[k0:k0 + 4000] = n_, M_
    # volume penalty: larger cells (more calculated lines) must earn their place
    vol = np.prod(E, axis=1) if E.shape[1] == 3 else (E[:, 0] ** 2 * (E[:, 1] if E.shape[1] == 2 else E[:, 0]))
    V0 = np.prod(c0[:3])
    Mv = M_all * np.where(vol > V0, (V0 / vol) ** 2, 1.0)
    order = np.lexsort((-Mv, -n_all))

    def to_cell(e):
        cell = c0.copy()
        if system == "Cubic":
            cell[:3] = e[0]
        elif len(idx) == 2:
            cell[0] = cell[1] = e[0]
            cell[2] = e[1]
        else:
            cell[:3] = e
        return cell
    if top <= 1:
        j = order[0]
        return to_cell(E[j]), int(n_all[j]), float(M_all[j])
    return [(to_cell(E[j]), int(n_all[j]), float(M_all[j])) for j in order[:top]]


def reduce_supercell(system, cell, tth, wl, tol, cen="P", sg=None, n_ref=None):
    """Return the smallest cell that indexes as many lines as the given one (removes doubled 'supercells').

    A cell with an edge doubled (e.g. a = 16.8 Å instead of 8.4 Å) indexes every line of the true cell and
    often a few more by accident. Each independent edge (and all of them together) is halved; the smaller
    cell is accepted whenever it indexes at least as many lines. Repeated until nothing changes.
    """
    if system not in _NPAR:
        return np.array(cell[:6], float), None
    idx = {"Cubic": [[0, 1, 2]], "Tetragonal": [[0, 1], [2], [0, 1, 2]],
           "Hexagonal": [[0, 1], [2], [0, 1, 2]], "Trigonal (hexagonal axes)": [[0, 1], [2], [0, 1, 2]],
           "Orthorhombic": [[0], [1], [2], [0, 1], [0, 2], [1, 2], [0, 1, 2]]}[system]
    cur = np.array(cell[:6], float)
    best = evaluate_cell(system, cur, tth, wl, tol, cen, sg, refine=True)
    if best is None:
        return cur, None
    n0 = n_ref if n_ref is not None else best["n_indexed"]
    for _ in range(4):
        improved = False
        for grp in idx:
            sub = np.array(best["cell"][:6], float)
            sub[grp] /= 2.0
            if np.any(sub[:3] < 2.0):
                continue
            r = evaluate_cell(system, sub, tth, wl, tol, cen, sg, refine=True)
            if r is None:
                continue
            n_ref_ = max(n0, best["n_indexed"])
            lost = n_ref_ - r["n_indexed"]
            if lost <= 0 or (lost <= max(1, int(0.15 * len(tth))) and r["M"] > 1.5 * best["M"]):
                best, improved = r, True
                break
        if not improved:
            break
    return np.array(best["cell"][:6], float), best


def index_from_trial(system, cell0, tth, wl, tol, cen="P", sg=None, spread=0.10, steps=41, reduce=True):
    """Guess-independent indexing from an approximate cell (trial cell, library entry or database cell).

    1. Global search: every cell on an absolute 0.5 % grid inside ±spread of the starting cell is scored
       against all observed lines (vectorised; de Wolff-type figure of merit, unindexed lines penalised).
    2. The best node is refined to self-consistency (assign hkl → Cohen least squares → re-assign).
    3. The search is repeated around the refined cell until the cell no longer changes (fixed point).
    The final cell is therefore the same for every starting cell inside the capture range (±spread).
    For monoclinic, triclinic and rhombohedral axes an isotropic + anisotropic multi-start is used instead.
    For the auto-indexable systems the guess-free solution of autoindex_from_system() competes as well.
    """
    tth = np.asarray(tth, float)
    sols = []
    V0 = float(cell_from_metric(metric_tensor(cell0[:6]))[6])
    lo_edge = np.array(cell0[:3], float) * (1 - spread)
    hi_edge = np.array(cell0[:3], float) * (1 + spread)
    if system in _NPAR:
        # 1. coarse 1 % grid over the whole ±10 % window (absolute grid nodes); keep the 40 best nodes
        cands = _grid_search_cell(system, np.array(cell0[:6], float), tth, wl, tol, cen, sg, spread,
                                  step=0.01, top=40)
        finals = []
        # the starting cell itself, refined directly (assign → Cohen → re-assign), is always a candidate
        cands = [(np.array(cell0[:6], float), None, None)] + list(cands)
        for i_c, (start, _, _) in enumerate(cands):
            # 2. local 0.5 % grid around every candidate, then assign → Cohen refinement to self-consistency
            loc = start if i_c == 0 else _grid_search_cell(system, start, tth, wl, tol, cen, sg, 0.01, step=0.005)[0]
            r = evaluate_cell(system, loc, tth, wl, tol, cen, sg, refine=True)
            if r is None or np.any(np.asarray(r["cell"][:3]) < lo_edge * 0.99) or \
                    np.any(np.asarray(r["cell"][:3]) > hi_edge * 1.01):
                continue           # left the ±10 % window → not accepted
            V = float(cell_from_metric(metric_tensor(r["cell"][:6]))[6])
            r["score_v"] = r["M"] * (min(1.0, V0 / V) ** 2)
            finals.append(r)
        if finals:
            # most lines indexed, then volume-penalised figure of merit, then the smaller cell
            finals.sort(key=lambda r: (-r["n_indexed"], -round(r["score_v"], 3), float(np.prod(r["cell"][:3]))))
            # one extra indexed line (often a weak or impurity peak) does not justify a distorted cell: every
            # solution within max(1, 10 %) lines of the best count competes on the volume-penalised figure of
            # merit; near-ties (FoM within 10 %) keep the solution closest to the starting structure
            # the figure of merit is weighted by a Gaussian prior on the deviation from the starting cell
            # (σ = 5 % rms over the edges): doping / strain shift a cell by a few per cent, so a cell distorted
            # in opposite directions that indexes the lines only marginally better is not preferred
            n_max = finals[0]["n_indexed"]
            pool = [q for q in finals if q["n_indexed"] >= n_max - max(1, int(round(0.1 * len(tth))))]
            c0e = np.array(cell0[:3], float)

            def _dev(q):
                return float(np.sqrt(np.mean((np.asarray(q["cell"][:3]) / c0e - 1) ** 2)))

            for q in pool:
                q["score_p"] = q["score_v"] * float(np.exp(-(_dev(q) / 0.05) ** 2))
            best_s = max(q["score_p"] for q in pool)
            ties = [q for q in pool if q["score_p"] >= 0.9 * best_s]
            r = min(ties, key=_dev)
            r["route"] = "trial cell (global grid search, ±10 %)"
            sols.append(r)
    else:
        best = None
        grid = [(s_, s_, s_) for s_ in np.linspace(1 - spread, 1 + spread, steps)]
        g1 = np.linspace(1 - spread / 2, 1 + spread / 2, 7)
        if system != "Trigonal (rhombohedral axes)":
            grid += [(sa, sb, sc) for sa in g1 for sb in g1 for sc in g1]
        for sc_ in grid:
            c0 = np.array(cell0[:6], float)
            c0[:3] *= np.array(sc_)
            r = evaluate_cell(system, c0, tth, wl, tol, cen, sg, refine=False)
            if r is not None and (best is None or (r["n_indexed"], r["score"]) > (best[2], best[0])):
                best = (r["score"], c0, r["n_indexed"])
        if best is not None:
            r = evaluate_cell(system, best[1], tth, wl, tol, cen, sg, refine=True)
            if r is not None:
                r["route"] = "trial cell (multi-start)"
                sols.append(r)
    rejected = []
    if system in AUTO_INDEX_SYSTEMS:
        g = autoindex_from_system(system, tth, wl, tol, None if sg else (cen if cen != "P" else None), sg)
        if g is not None:
            r = evaluate_cell(system, g["cell"], tth, wl, tol, cen if not sg else sg_info(sg)["centring"], sg)
            if r is not None:
                r["route"] = "guess-free auto-index"
                # severe volume penalty: a solution far from the trial volume (e.g. a doubled 'supercell',
                # V × 8 for a doubled cubic edge) is never accepted when a trial cell was given
                ratio = float(r["cell"][6] if len(r["cell"]) > 6 else cell_from_metric(metric_tensor(r["cell"]))[6]) / V0
                if 0.75 <= ratio <= 1.33 and np.all(np.asarray(r["cell"][:3]) >= lo_edge * 0.97) \
                        and np.all(np.asarray(r["cell"][:3]) <= hi_edge * 1.03):
                    sols.append(r)
                else:
                    r["route"] += f" — rejected (volume {ratio:.2f} × trial)"
                    rejected.append(r)
    if not sols:
        return None
    # the structure implied by the starting cell is kept unless an equally plausible solution indexes more lines
    sols.sort(key=lambda r: (-r["n_indexed"], 0 if r["route"].startswith("trial") else 1, -r["score"]))
    out = sols[0]
    # explicit supercell reduction — only when the starting cell may itself be a multiple cell (reduce=True).
    # A starting cell that agrees with a reference structure (library entry, CIF/COD) is NOT halved: when only
    # reflections with even l (or h, k) happen to be observed, a halved cell indexes them equally well, although
    # it is not the structure (e.g. hematite, c = 13.75 Å → 6.87 Å).
    cell_red, red = reduce_supercell(system, out["cell"], tth, wl, tol, cen, sg) if reduce else (None, None)
    if red is not None and red["cell"][0] < out["cell"][0] * 0.75 or (red is not None and np.any(
            np.asarray(red["cell"][:3]) < np.asarray(out["cell"][:3]) * 0.75)):
        red["route"] = out["route"] + " → reduced to the smallest cell"
        out = red
    out["alternatives"] = sols[1:] + rejected
    return out


def check_symmetry_fit(tth, wl, system, sg="", tol=0.15, trial=None):
    """Do the observed d-spacings obey the reflection rules of the given crystal system / space group?"""
    tth = np.asarray(tth, float)
    inf = sg_info(sg) if sg else None
    cen = inf["centring"] if inf and inf["valid"] else None
    res = None
    if system in AUTO_INDEX_SYSTEMS:
        res = autoindex_from_system(system, tth, wl, tol, cen, sg if inf and inf["valid"] else None)
    if res is None and trial is not None:
        res = index_from_trial(system, trial, tth, wl, tol, cen or "P", sg if inf and inf["valid"] else None)
    if res is None:
        return {"quality": "poor", "frac": 0.0, "res": None}
    q, frac = index_quality(res["hkl"], len(tth), res["rms"], tol)
    if res["M"] < 5:
        q = "poor"          # the reflections of this cell are too dense to be a meaningful test
    elif res["M"] < 10 and q == "good":
        q = "fair"          # indexes the lines, but the solution is not unique (low figure of merit)
    return {"quality": q, "frac": frac, "res": res}


# ---- internal library of common structure types (positions only; cells are reference values) --------
# Matching scales every cell isotropically (±6 %) to allow for doping / solid solutions and then refines it.
STRUCTURE_LIBRARY = [
    {"name": "Spinel (e.g. Fe₃O₄, ferrites)", "system": "Cubic", "sg": "Fd-3m", "cell": [8.396] * 3 + [90] * 3},
    {"name": "Rock salt (e.g. NiO, MgO)", "system": "Cubic", "sg": "Fm-3m", "cell": [4.177] * 3 + [90] * 3},
    {"name": "Fluorite (e.g. CeO₂)", "system": "Cubic", "sg": "Fm-3m", "cell": [5.411] * 3 + [90] * 3},
    {"name": "Cubic perovskite (e.g. SrTiO₃)", "system": "Cubic", "sg": "Pm-3m", "cell": [3.905] * 3 + [90] * 3},
    {"name": "Bixbyite (e.g. In₂O₃)", "system": "Cubic", "sg": "Ia-3", "cell": [10.117] * 3 + [90] * 3},
    {"name": "Garnet (e.g. Y₃Fe₅O₁₂)", "system": "Cubic", "sg": "Ia-3d", "cell": [12.376] * 3 + [90] * 3},
    {"name": "Tetragonal perovskite (e.g. BaTiO₃)", "system": "Tetragonal", "sg": "P4mm",
     "cell": [3.994, 3.994, 4.038, 90, 90, 90]},
    {"name": "Rutile (e.g. TiO₂)", "system": "Tetragonal", "sg": "P42/mnm", "cell": [4.594, 4.594, 2.959, 90, 90, 90]},
    {"name": "Rutile (e.g. SnO₂)", "system": "Tetragonal", "sg": "P42/mnm", "cell": [4.738, 4.738, 3.187, 90, 90, 90]},
    {"name": "Anatase (TiO₂)", "system": "Tetragonal", "sg": "I41/amd", "cell": [3.785, 3.785, 9.514, 90, 90, 90]},
    {"name": "Wurtzite (e.g. ZnO)", "system": "Hexagonal", "sg": "P63mc", "cell": [3.250, 3.250, 5.207, 90, 90, 120]},
    {"name": "M-type hexaferrite (e.g. BaFe₁₂O₁₉)", "system": "Hexagonal", "sg": "P63/mmc",
     "cell": [5.892, 5.892, 23.183, 90, 90, 120]},
    {"name": "Corundum (e.g. α-Al₂O₃)", "system": "Trigonal (hexagonal axes)", "sg": "R-3c",
     "cell": [4.759, 4.759, 12.991, 90, 90, 120]},
    {"name": "Hematite (α-Fe₂O₃)", "system": "Trigonal (hexagonal axes)", "sg": "R-3c",
     "cell": [5.036, 5.036, 13.749, 90, 90, 120]},
    {"name": "BiFeO₃ (rhombohedral perovskite)", "system": "Trigonal (hexagonal axes)", "sg": "R3c",
     "cell": [5.579, 5.579, 13.869, 90, 90, 120]},
    {"name": "Cervantite (α-Sb₂O₄)", "system": "Orthorhombic", "sg": "P b n 21",
     "cell": [5.436, 4.810, 11.76, 90, 90, 90]},
]


def match_library(tth, wl, tol=0.15, library=None, spread=0.06, steps=49):
    """Rank library structure types by how well their allowed reflections index the observed peaks."""
    tth = np.asarray(tth, float)
    out = []
    for e in (library or STRUCTURE_LIBRARY):
        sg = e["sg"] if HAVE_GEMMI else None
        cen = sg_info(e["sg"])["centring"]
        best = None
        for s in np.linspace(1 - spread, 1 + spread, steps):
            c0 = np.array(e["cell"], float)
            c0[:3] *= s
            r = evaluate_cell(e["system"], c0, tth, wl, tol, cen, sg, refine=False)
            if r is not None and (best is None or (r["n_indexed"], r["score"]) > (best[0]["n_indexed"], best[0]["score"])):
                best = (r, c0)
        if best is None:
            continue
        r = evaluate_cell(e["system"], best[1], tth, wl, tol, cen, sg, refine=True)
        if r is None:
            continue
        ref = np.array(e["cell"][:3], float)
        r.update({"name": e["name"], "system": e["system"], "sg": e["sg"],
                  "scale_%": float(100 * (np.mean(r["cell"][:3] / ref) - 1))})
        out.append(r)
    out.sort(key=lambda r: (-(r["n_indexed"] / r["n"] >= 0.75), -r["score"]))
    return out


# ---- Crystallography Open Database (COD) search -----------------------------------------------------
COD_URL = "https://www.crystallography.net/cod"


def _rec_get(rec, *keys):
    low = {str(k).lower(): v for k, v in rec.items()}
    for k in keys:
        v = low.get(k.lower())
        if v not in (None, ""):
            return v
    return None


def cod_search(elements, tth, wl, tol=0.2, max_entries=None, timeout=25):
    """Query COD for structures containing exactly the given elements and rank them against the peaks.

    Uses the COD REST interface (result?el1=…&strictmin=n&strictmax=n&format=json). Each entry's cell and
    space group are used to generate its allowed reflections (isotropic ±3 % scale search, then refinement).
    Needs internet access and the 'requests' package. Returns (ranked list, message).
    """
    try:
        import requests
    except ImportError:
        return [], "The 'requests' package is not installed (pip install requests)."
    els = [e.strip().capitalize() for e in re.split(r"[,\s]+", elements or "") if e.strip()]
    els = [e for e in els if e in Z_OF]
    if not els:
        return [], "Enter the chemical elements present in the sample, e.g. 'Sb, O'."
    params = {f"el{i + 1}": e for i, e in enumerate(els[:8])}
    params.update({"strictmin": len(els), "strictmax": len(els), "format": "json"})
    try:
        r = requests.get(f"{COD_URL}/result", params=params, timeout=timeout,
                         headers={"User-Agent": f"{APP_NAME}/{APP_VERSION} (scientific software)"})
        r.raise_for_status()
        data = r.json()
    except Exception as exc:  # noqa: BLE001
        return [], f"COD could not be reached ({exc}). Check the internet connection or upload a CIF instead."
    if isinstance(data, dict):
        data = data.get("data") or data.get("results") or list(data.values())
    recs = [d for d in (data or []) if isinstance(d, dict)]
    if not recs:
        return [], f"COD returned no entries containing exactly {', '.join(els)}."
    tth = np.asarray(tth, float)
    out = []
    for rec in (recs if max_entries is None else recs[:max_entries]):
        try:
            cid = str(_rec_get(rec, "file", "codid", "cod_id", "id"))
            cell = [float(_rec_get(rec, k)) for k in ("a", "b", "c", "alpha", "beta", "gamma")]
            sg = str(_rec_get(rec, "sg", "space_group", "sgHM") or "").strip()
        except (TypeError, ValueError):
            cid_ = _rec_get(rec, "file", "codid", "cod_id", "id")
            if cid_ is not None:   # entry without a usable cell: still listed and downloadable
                out.append({"cod_id": str(cid_), "formula": str(_rec_get(rec, "formula", "calcformula") or "").strip("- "),
                            "mineral": "", "sg": str(_rec_get(rec, "sg", "space_group", "sgHM") or "").strip(),
                            "system": None, "cell_cod": None, "n_indexed": 0, "n": len(tth), "M": 0.0, "score": 0.0,
                            "cell": None, "hkl": [None] * len(tth), "rms": np.nan})
            continue
        inf = sg_info(sg)
        system = inf["system"] if inf["valid"] else suggest_system(cell)
        info_ = {"cod_id": cid, "formula": str(_rec_get(rec, "formula", "calcformula") or "").strip("- "),
                 "mineral": str(_rec_get(rec, "mineral", "commonname", "chemname") or ""), "sg": sg,
                 "system": system, "cell_cod": cell}
        unscored = {**info_, "n_indexed": 0, "n": len(tth), "M": 0.0, "score": 0.0, "cell": np.array(cell, float),
                    "hkl": [None] * len(tth), "rms": np.nan}
        if system == "Trigonal (rhombohedral axes)":
            out.append(unscored)      # listed (and downloadable) but not ranked against the peaks
            continue
        cen = inf["centring"]
        best = None
        for s in np.linspace(0.97, 1.03, 25):
            c0 = np.array(cell, float)
            c0[:3] *= s
            try:
                ev = evaluate_cell(system, c0, tth, wl, tol, cen, sg if inf["valid"] else None, refine=False)
            except Exception:  # noqa: BLE001
                ev = None
            if ev is not None and (best is None or (ev["n_indexed"], ev["score"]) > (best[0]["n_indexed"], best[0]["score"])):
                best = (ev, c0)
        if best is None:
            out.append(unscored)
            continue
        ev = evaluate_cell(system, best[1], tth, wl, tol, cen, sg if inf["valid"] else None, refine=True) or best[0]
        ev.update(info_)
        out.append(ev)
    out.sort(key=lambda r: (-(r["n_indexed"] / r["n"] >= 0.75), -r["score"]))
    n_sc = sum(1 for r in out if r["n_indexed"] > 0)
    msg = (f"{len(recs)} COD entries with exactly {', '.join(els)} — all listed below; {n_sc} index at least one of the "
           "selected peaks and are ranked first.")
    return out, msg


def cod_download_cif(cod_id, timeout=25):
    import requests
    r = requests.get(f"{COD_URL}/{cod_id}.cif", timeout=timeout,
                     headers={"User-Agent": f"{APP_NAME}/{APP_VERSION} (scientific software)"})
    r.raise_for_status()
    return r.content


# ---- lattice-parameter refinement ------------------------------------------
def design_rows(system, H):
    h, k, l = H[:, 0].astype(float), H[:, 1].astype(float), H[:, 2].astype(float)  # noqa: E741
    if system == "Cubic":
        return np.c_[h * h + k * k + l * l]
    if system == "Tetragonal":
        return np.c_[h * h + k * k, l * l]
    if system == "Orthorhombic":
        return np.c_[h * h, k * k, l * l]
    if system in ("Hexagonal", "Trigonal (hexagonal axes)"):
        return np.c_[h * h + h * k + k * k, l * l]
    if system == "Trigonal (rhombohedral axes)":
        return np.c_[h * h + k * k + l * l, 2 * (h * k + k * l + h * l)]
    if system.startswith("Monoclinic (b"):
        return np.c_[h * h, k * k, l * l, 2 * h * l]
    if system.startswith("Monoclinic (c"):
        return np.c_[h * h, k * k, l * l, 2 * h * k]
    return np.c_[h * h, k * k, l * l, 2 * k * l, 2 * h * l, 2 * h * k]


def gstar_from_params(system, p):
    A = B = C = D = E = F = 0.0
    if system == "Cubic":
        A = B = C = p[0]
    elif system == "Tetragonal":
        A = B = p[0]
        C = p[1]
    elif system == "Orthorhombic":
        A, B, C = p
    elif system in ("Hexagonal", "Trigonal (hexagonal axes)"):
        A = B = p[0]
        C = p[1]
        F = p[0] / 2.0
    elif system == "Trigonal (rhombohedral axes)":
        A = B = C = p[0]
        D = E = F = p[1]
    elif system.startswith("Monoclinic (b"):
        A, B, C, E = p
    elif system.startswith("Monoclinic (c"):
        A, B, C, F = p
    else:
        A, B, C, D, E, F = p
    return np.array([[A, F, E], [F, B, D], [E, D, C]])


def direct_from_params(system, p):
    Gs = gstar_from_params(system, p)
    if np.any(np.linalg.eigvalsh(Gs) <= 0):
        raise ValueError("Non-physical reciprocal metric (check hkl assignments).")
    return cell_from_metric(np.linalg.inv(Gs))


def refine_lattice(system, H, tth_obs, wl, refine_zero=False, drift="auto"):
    """Lattice parameters by Cohen's least-squares method — a linear problem with a unique global minimum.

    For indexed reflections, sin²θ is linear in the reciprocal-metric parameters p (design_rows):
        sin²θ_i = (λ²/4) Σ_j X_ij p_j  +  D·δ_i,      δ_i = 10 sin²2θ_i            (Cohen 1935; Cullity)
    where the drift term D·δ absorbs the systematic errors of a diffractometer (specimen displacement,
    absorption: Δd/d ∝ cos²θ). The normal equations are solved directly, so no starting values are used and
    the result is identical for every initial guess. The drift term is used when there are at least three
    more reflections than lattice parameters (drift='auto'); drift=True/False forces it on/off.
    refine_zero=True instead fits a constant 2θ zero error: the linear solution is then polished by
    non-linear least squares in 2θ, started from that unique linear solution (deterministic).
    Returns cell (a, b, c, α, β, γ, V), standard uncertainties, residuals and the method used.
    """
    H = np.asarray(H, int)
    tth_obs = np.asarray(tth_obs, float)
    X = design_rows(system, H)
    npar = X.shape[1]
    n = len(tth_obs)
    need = npar + (1 if refine_zero else 0)
    if n < need:
        raise ValueError(f"{system} needs at least {need} indexed peaks (have {n}).")
    th = np.radians(tth_obs / 2)
    s2 = np.sin(th) ** 2
    use_drift = (not refine_zero) and (drift is True or (drift == "auto" and n >= npar + 3))
    A0 = (wl ** 2 / 4) * X
    A = np.c_[A0, 10 * np.sin(2 * th) ** 2] if use_drift else A0
    sol, *_ = np.linalg.lstsq(A, s2, rcond=None)
    if use_drift and drift == "auto":
        # keep the drift term only if it is statistically significant (|D| > 3σ); otherwise the extrapolation
        # merely amplifies random errors of the low-angle lines
        r_ = s2 - A @ sol
        dof_ = n - A.shape[1]
        try:
            sD = math.sqrt(float(np.sum(r_ ** 2) / dof_) * np.linalg.inv(A.T @ A)[-1, -1])
        except (np.linalg.LinAlgError, ValueError, ZeroDivisionError):
            sD = np.inf
        if not (np.isfinite(sD) and abs(sol[-1]) > 3 * sD):
            use_drift = False
            A = A0
            sol, *_ = np.linalg.lstsq(A, s2, rcond=None)
    p = sol[:npar]
    D = float(sol[npar]) if use_drift else 0.0
    dof = n - A.shape[1]
    r_lin = s2 - A @ sol
    if dof > 0:
        s2v = float(np.sum(r_lin ** 2) / dof)
        try:
            cov = np.linalg.inv(A.T @ A) * s2v
        except np.linalg.LinAlgError:
            cov = np.full((A.shape[1], A.shape[1]), np.nan)
    else:
        cov = np.full((A.shape[1], A.shape[1]), np.nan)
    z, zerr = 0.0, np.nan
    method = "Cohen least squares (drift term)" if use_drift else "Linear least squares (sin²θ)"

    def tth_calc(pp, zz=0.0):
        s = wl * np.sqrt(np.clip(X @ pp, 1e-12, None)) / 2
        return 2 * np.degrees(np.arcsin(np.clip(s, -1, 1))) + zz

    if refine_zero:
        def resid(v):
            return tth_obs - tth_calc(v[:npar], v[npar])
        v0 = np.r_[p, 0.0]
        res = least_squares(resid, v0, x_scale="jac", method="lm" if n > len(v0) else "trf")
        v = res.x
        p, z = v[:npar], float(v[npar])
        dof = n - len(v)
        if dof > 0:
            s2v = float(np.sum(resid(v) ** 2) / dof)
            try:
                cov_v = np.linalg.inv(res.jac.T @ res.jac) * s2v
            except np.linalg.LinAlgError:
                cov_v = np.full((len(v), len(v)), np.nan)
        else:
            cov_v = np.full((len(v), len(v)), np.nan)
        cov = cov_v
        zerr = float(math.sqrt(cov_v[npar, npar])) if np.isfinite(cov_v[npar, npar]) else np.nan
        method = "Least squares in 2θ with zero shift (started from the linear solution)"
    out = direct_from_params(system, p)
    # standard uncertainties of the direct cell through a numerical Jacobian
    Jf = np.zeros((7, npar))
    for j in range(npar):
        hstep = 1e-6 * max(abs(p[j]), 1e-6)
        pp, pm = p.copy(), p.copy()
        pp[j] += hstep
        pm[j] -= hstep
        try:
            Jf[:, j] = (direct_from_params(system, pp) - direct_from_params(system, pm)) / (2 * hstep)
        except ValueError:
            Jf[:, j] = np.nan
    cov_p = cov[:npar, :npar]
    err = np.sqrt(np.clip(np.diag(Jf @ cov_p @ Jf.T), 0, None)) if np.all(np.isfinite(cov_p)) else np.full(7, np.nan)
    if use_drift:  # model positions include the fitted drift
        s_model = np.clip(A @ np.r_[p, D], 0, 1)
        calc = 2 * np.degrees(np.arcsin(np.sqrt(s_model)))
    else:
        calc = tth_calc(p, z)
    r = tth_obs - calc
    return {"cell": out, "err": err, "zero": z, "zero_err": zerr, "tth_calc": calc,
            "resid": r, "rms": float(np.sqrt(np.mean(r ** 2))), "n": n, "npar": A.shape[1] + (1 if refine_zero else 0),
            "d_calc": wl / (2 * np.sin(np.radians(tth_calc(p) / 2))), "method": method, "drift": D}


def system_param_names(system):
    if system == "Cubic":
        return ["a"]
    if system == "Tetragonal":
        return ["a", "c"]
    if system == "Orthorhombic":
        return ["a", "b", "c"]
    if system in ("Hexagonal", "Trigonal (hexagonal axes)"):
        return ["a", "c"]
    if system == "Trigonal (rhombohedral axes)":
        return ["a", "α"]
    if system.startswith("Monoclinic (b"):
        return ["a", "b", "c", "β"]
    if system.startswith("Monoclinic (c"):
        return ["a", "b", "c", "γ"]
    return ["a", "b", "c", "α", "β", "γ"]


# =============================================================================
# 5. SIZE / STRAIN
# =============================================================================
def corrected_breadth(b_obs, b_inst, mode):
    b_obs = np.asarray(b_obs, float)
    if b_inst <= 0 or mode.startswith("None"):
        return b_obs.copy()
    with np.errstate(invalid="ignore"):
        if mode.startswith("Gaussian"):
            out = np.sqrt(b_obs ** 2 - b_inst ** 2)
        elif mode.startswith("Lorentzian"):
            out = b_obs - b_inst
        else:  # geometric mean (Voigt approximation)
            out = np.sqrt((b_obs - b_inst) * np.sqrt(b_obs ** 2 - b_inst ** 2))
    out[~(b_obs > b_inst)] = np.nan
    return out


def williamson_hall(tth, beta_deg, K, wl, min_peaks=3):
    """β cos θ = Kλ/D + 4ε sin θ. Returns dict with ok=False and a message when it cannot be done."""
    th = np.radians(np.asarray(tth, float) / 2)
    br = np.radians(np.asarray(beta_deg, float))
    with np.errstate(all="ignore"):
        xw, yw = 4 * np.sin(th), br * np.cos(th)
    ok = np.isfinite(xw) & np.isfinite(yw) & (br > 0)
    xw, yw = xw[ok], yw[ok]
    n = len(xw)
    if n < min_peaks:
        return {"ok": False, "msg": f"Williamson–Hall needs at least {min_peaks} usable peaks (found {n})."}
    if np.ptp(xw) < 1e-6:
        return {"ok": False, "msg": "Williamson–Hall: all peaks are at the same angle."}
    try:
        m, c = np.polyfit(xw, yw, 1)
    except (ValueError, np.linalg.LinAlgError) as exc:
        return {"ok": False, "msg": f"Williamson–Hall fit failed: {exc}"}
    yfit = m * xw + c
    ss_tot = float(np.sum((yw - yw.mean()) ** 2)) or 1.0
    r2 = 1 - float(np.sum((yw - yfit) ** 2)) / ss_tot
    se_m = se_c = np.nan
    if n > 2:
        s2 = float(np.sum((yw - yfit) ** 2)) / (n - 2)
        sxx = float(np.sum((xw - xw.mean()) ** 2))
        se_m = math.sqrt(s2 / sxx)
        se_c = math.sqrt(s2 * (1 / n + xw.mean() ** 2 / sxx))
    D = K * wl / c / 10.0 if c > 0 else np.nan
    msg = "" if c > 0 else "Negative intercept — size cannot be determined (strain-dominated or noisy data)."
    return {"ok": True, "msg": msg, "x": xw, "y": yw, "slope": m, "intercept": c, "R2": r2,
            "D_nm": D, "strain": m, "se_strain": se_m,
            "se_D_nm": (D * se_c / c) if c > 0 and np.isfinite(se_c) else np.nan, "n": n}


# ---------------------------------------------------------------- formula → molar mass
ATOMIC_WEIGHTS = dict(zip(ELEMENTS, [
    1.008, 4.0026, 6.94, 9.0122, 10.81, 12.011, 14.007, 15.999, 18.998, 20.180, 22.990, 24.305, 26.982,
    28.085, 30.974, 32.06, 35.45, 39.948, 39.098, 40.078, 44.956, 47.867, 50.942, 51.996, 54.938, 55.845,
    58.933, 58.693, 63.546, 65.38, 69.723, 72.630, 74.922, 78.971, 79.904, 83.798, 85.468, 87.62, 88.906,
    91.224, 92.906, 95.95, 98.0, 101.07, 102.91, 106.42, 107.87, 112.41, 114.82, 118.71, 121.76, 127.60,
    126.90, 131.29, 132.91, 137.33, 138.91, 140.12, 140.91, 144.24, 145.0, 150.36, 151.96, 157.25, 158.93,
    162.50, 164.93, 167.26, 168.93, 173.05, 174.97, 178.49, 180.95, 183.84, 186.21, 190.23, 192.22, 195.08,
    196.97, 200.59, 204.38, 207.2, 208.98, 209.0, 210.0, 222.0, 223.0, 226.0, 227.0, 232.04, 231.04, 238.03,
    237.0, 244.0, 243.0, 247.0, 247.0, 251.0]))


def molar_mass_from_formula(formula):
    """Molar mass (g/mol) of formulas such as BiFeO3, Bi0.9La0.1FeO3, Ni(0.5)Zn0.5Fe2O4, CuSO4·5H2O."""
    f = (formula or "").strip().replace(" ", "")
    if not f:
        return None
    f = f.replace("[", "(").replace("]", ")").replace("{", "(").replace("}", ")")
    f = re.sub(r"\((\d+(?:\.\d+)?|\.\d+)\)", r"\1", f)  # Ni(0.5) → Ni0.5
    total = 0.0
    for part in re.split(r"[·•*]", f):
        mult = 1.0
        mm = re.match(r"^(\d+(?:\.\d+)?)(.*)$", part)
        if mm:
            mult, part = float(mm.group(1)), mm.group(2)
        tokens = re.findall(r"[A-Z][a-z]?|\(|\)|\d+(?:\.\d+)?|\.\d+", part)
        if "".join(tokens) != part:
            raise ValueError(f"Cannot read formula '{formula}'.")
        stack = [{}]
        i = 0
        while i < len(tokens):
            t = tokens[i]
            if t == "(":
                stack.append({})
            elif t == ")":
                grp = stack.pop()
                n = 1.0
                if i + 1 < len(tokens) and re.fullmatch(r"\d+(?:\.\d+)?|\.\d+", tokens[i + 1]):
                    n = float(tokens[i + 1])
                    i += 1
                for el, c in grp.items():
                    stack[-1][el] = stack[-1].get(el, 0) + c * n
            elif re.fullmatch(r"[A-Z][a-z]?", t):
                if t not in ATOMIC_WEIGHTS:
                    raise ValueError(f"Unknown element '{t}' in '{formula}'.")
                n = 1.0
                if i + 1 < len(tokens) and re.fullmatch(r"\d+(?:\.\d+)?|\.\d+", tokens[i + 1]):
                    n = float(tokens[i + 1])
                    i += 1
                stack[-1][t] = stack[-1].get(t, 0) + n
            else:
                raise ValueError(f"Cannot read formula '{formula}'.")
            i += 1
        if len(stack) != 1:
            raise ValueError(f"Unbalanced brackets in '{formula}'.")
        total += mult * sum(ATOMIC_WEIGHTS[e] * c for e, c in stack[0].items())
    return total


# ---------------------------------------------------------------- space group helpers
# ---- doping series: formulas containing x ---------------------------------------------------------
_X_ELEM = r"[A-Z](?:[a-wyz])?"          # element symbol (no element has 'x' as its second letter)
_X_COUNT = r"(?:\([0-9.x+\-*/ ]*\)|[0-9.x+\-*/]*)"


def _eval_count(expr, x):
    """Evaluate a stoichiometric count such as '2-x', '0.5x', '(1-2x)', '12-2*x' safely (numbers, x, + − × ÷)."""
    import ast as _ast
    e = expr.strip().strip("()").replace(" ", "")
    if not e:
        return 1.0
    e = re.sub(r"(\d|\.)(x)", r"\1*\2", e)       # 2x → 2*x, 0.5x → 0.5*x
    e = re.sub(r"(x)(\d)", r"\1*\2", e)          # x2 → x*2 (rare)
    tree = _ast.parse(e, mode="eval")

    def ev(n):
        if isinstance(n, _ast.Expression):
            return ev(n.body)
        if isinstance(n, _ast.Constant) and isinstance(n.value, (int, float)):
            return float(n.value)
        if isinstance(n, _ast.Name) and n.id == "x":
            return float(x)
        if isinstance(n, _ast.UnaryOp) and isinstance(n.op, (_ast.USub, _ast.UAdd)):
            v = ev(n.operand)
            return -v if isinstance(n.op, _ast.USub) else v
        if isinstance(n, _ast.BinOp) and isinstance(n.op, (_ast.Add, _ast.Sub, _ast.Mult, _ast.Div)):
            a_, b_ = ev(n.left), ev(n.right)
            return {_ast.Add: a_ + b_, _ast.Sub: a_ - b_, _ast.Mult: a_ * b_,
                    _ast.Div: a_ / b_ if b_ else float("nan")}[type(n.op)]
        raise ValueError(f"invalid count '{expr}'")
    return ev(tree)


def formula_has_x(formula):
    return bool(re.search(rf"{_X_ELEM}{_X_COUNT}", formula or "")) and "x" in (formula or "")


def substitute_x(formula, x):
    """Concrete formula for one sample: 'CexFe2-xO4', x = 0.1 → 'Ce0.1Fe1.9O4'.

    Counts may be x, 1-x, 2-x, 0.5x, 12-2x, (1-x) … written right after the element symbol. Elements whose
    count becomes 0 are dropped; a negative count raises ValueError.
    """
    f = (formula or "").replace(" ", "").replace("_", "").replace("{", "(").replace("}", ")")
    if not f:
        raise ValueError("empty formula")

    def rep(m_):
        el, cnt = m_.group(1), m_.group(2)
        if "x" not in cnt:
            return el + cnt
        v = _eval_count(cnt, x)
        if not np.isfinite(v):
            raise ValueError(f"count of {el} is undefined for x = {x:g}")
        if v < -1e-9:
            raise ValueError(f"count of {el} becomes negative ({v:g}) for x = {x:g}")
        if abs(v) < 1e-9:
            return ""
        return el + (f"{v:.6g}" if abs(v - 1) > 1e-9 else "")
    out = re.sub(rf"({_X_ELEM})({_X_COUNT})", rep, f)
    if "x" in out:
        raise ValueError("x could not be substituted everywhere — write counts right after the element, "
                         "e.g. CexFe2-xO4 or Bi1-xLaxFeO3")
    return out


def parse_x_list(text):
    """'0.0, 0.1, 0.2' → [0.0, 0.1, 0.2] (commas, semicolons or spaces)."""
    vals = [v for v in re.split(r"[,;\s]+", (text or "").strip()) if v]
    out = []
    for v in vals:
        try:
            out.append(float(v))
        except ValueError:
            raise ValueError(f"'{v}' is not a number") from None
    return out


def series_formulas(base, xs):
    """[(x, concrete formula, molar mass)] for every x value of a doping series."""
    rows = []
    for x in xs:
        fx = substitute_x(base, x)
        rows.append((x, fx, molar_mass_from_formula(fx)))
    return rows


def system_from_sg(sg):
    """Crystal system from an IT number (1–230) or a Hermann–Mauguin symbol (best effort)."""
    s_ = (sg or "").strip()
    if not s_:
        return None
    if re.fullmatch(r"\d{1,3}", s_):
        n = int(s_)
        for lo, hi, name in ((1, 2, "Triclinic"), (3, 15, "Monoclinic (b-unique, β ≠ 90°)"),
                             (16, 74, "Orthorhombic"), (75, 142, "Tetragonal"),
                             (143, 167, "Trigonal (hexagonal axes)"), (168, 194, "Hexagonal"), (195, 230, "Cubic")):
            if lo <= n <= hi:
                return name
        return None
    t = s_.replace(" ", "").replace("_", "")
    body = t[1:] if t[:1].upper() in "PIFCABR" else t
    if re.match(r"^[mnabcd]-?3", body) or re.match(r"^21?3", body) \
            or body in ("432", "4132", "4232", "4332", "-43m", "-43d", "-43n"):
        return "Cubic"
    if body.startswith(("6", "-6")):
        return "Hexagonal"
    if body.startswith(("3", "-3")) or t[:1].upper() == "R":
        return "Trigonal (hexagonal axes)"
    if body.startswith(("4", "-4")):
        return "Tetragonal"
    if body in ("1", "-1"):
        return "Triclinic"
    syms = re.findall(r"-?\d+(?:/[mnabcde])?|[mnabcde]", body)
    if len(syms) == 1:
        return "Monoclinic (b-unique, β ≠ 90°)"
    if len(syms) >= 3:
        return "Orthorhombic"
    return None


def centring_from_sg(sg):
    t = (sg or "").strip()
    if t[:1].upper() in "PIFCAB":
        return t[:1].upper()
    if t[:1].upper() == "R":
        return "R (obverse, hex axes)"
    return "P"


# =============================================================================
# 6. PLOTTING (publication style)
# =============================================================================
def rc_params(style):
    serif = ["Times New Roman", "Times", "Liberation Serif", "Nimbus Roman", "DejaVu Serif"]
    sans = ["Arial", "Helvetica", "Liberation Sans", "Nimbus Sans", "DejaVu Sans"]
    fam = style["font"]
    rc = {
        "font.family": "serif" if fam in ("Times New Roman", "Cambria") else "sans-serif",
        "font.serif": ([fam] if fam not in serif else []) + serif,
        "font.sans-serif": ([fam] if fam not in sans else []) + sans,
        "font.size": style["fs"],
        "axes.labelsize": style["fs_label"],
        "xtick.labelsize": style["fs"],
        "ytick.labelsize": style["fs"],
        "legend.fontsize": style["fs"] - 1,
        "axes.linewidth": style["axis_lw"],
        "axes.edgecolor": "black",
        "axes.labelcolor": "black",
        "axes.grid": False,
        "axes.facecolor": "white",
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "xtick.color": "black",
        "ytick.color": "black",
        "xtick.direction": style["tick_dir"],
        "ytick.direction": style["tick_dir"],
        "xtick.top": style["mirror"],
        "ytick.right": style["mirror"],
        "xtick.major.size": style["tick_len"],
        "ytick.major.size": style["tick_len"],
        "xtick.minor.size": style["tick_len"] * 0.55,
        "ytick.minor.size": style["tick_len"] * 0.55,
        "xtick.major.width": style["axis_lw"],
        "ytick.major.width": style["axis_lw"],
        "xtick.minor.width": style["axis_lw"] * 0.8,
        "ytick.minor.width": style["axis_lw"] * 0.8,
        "mathtext.fontset": "stix" if fam in ("Times New Roman", "Cambria") else "dejavusans",
        "legend.frameon": False,
        "axes.unicode_minus": True,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
    }
    return rc


def style_axes(ax, style, minor_x=True, minor_y=True):
    for sp in ax.spines.values():
        sp.set_color("black")
        sp.set_linewidth(style["axis_lw"])
    if style["minor"]:
        if minor_x:
            ax.xaxis.set_minor_locator(AutoMinorLocator())
        if minor_y:
            ax.yaxis.set_minor_locator(AutoMinorLocator())
    ax.tick_params(which="both", direction=style["tick_dir"], top=style["mirror"], right=style["mirror"])
    if style["bold_labels"]:
        ax.xaxis.label.set_fontweight("bold")
        ax.yaxis.label.set_fontweight("bold")


def hkl_label_math(hkl, brackets=True):
    big = max(abs(v) for v in hkl) >= 10
    parts = []
    for v in hkl:
        parts.append(r"\bar{%d}" % abs(v) if v < 0 else str(v))
    sep = r"\,\," if big else ""
    body = sep.join(parts)
    if any(v < 0 for v in hkl):
        s = r"$\mathregular{%s%s%s}$" % ("(" if brackets else "", body, ")" if brackets else "")
    else:
        body_txt = (" " if big else "").join(str(v) for v in hkl)
        s = f"({body_txt})" if brackets else body_txt
    return s


PHASE_COLORS = ["#000000", "#C0392B", "#1F4E9C", "#1E7B34", "#7D3C98"]
IMPURITY = "Impurity"


def peak_label(spec_hkl, brackets=True):
    """(text, colour) for a peak label: an (h, k, l) tuple, or dict(hkl=…, label=…, color=…) for multi-phase
    patterns ('*' marks an impurity peak)."""
    if isinstance(spec_hkl, dict):
        if spec_hkl.get("label"):
            return spec_hkl["label"], spec_hkl.get("color")
        return hkl_label_math(spec_hkl["hkl"], brackets), spec_hkl.get("color")
    return hkl_label_math(spec_hkl, brackets), None


def _label_chars(spec_hkl, brackets=True):
    if isinstance(spec_hkl, dict):
        if spec_hkl.get("label"):
            return len(spec_hkl["label"])
        spec_hkl = spec_hkl["hkl"]
    return len("".join(str(abs(v)) for v in spec_hkl)) + (2 if brackets else 0) + \
        (1 if max(abs(v) for v in spec_hkl) >= 10 else 0)


def new_figure(style, nrows=1, height_ratios=None, sharex=True):
    rc = rc_params(style)
    with plt.rc_context(rc):
        if nrows == 1:
            fig, ax = plt.subplots(figsize=(style["w"], style["h"]))
            axes = [ax]
        else:
            fig, axes = plt.subplots(nrows, 1, figsize=(style["w"], style["h"]), sharex=sharex,
                                     gridspec_kw={"height_ratios": height_ratios, "hspace": 0.0})
            axes = list(axes)
    fig._xrd_rc = rc
    return fig, axes


def _place_boxes(specs, placed):
    """Greedy upward placement of text boxes (points). specs: list of dicts with x0,x1,y0,h."""
    out = []
    for sp in specs:
        shift = 0.0
        for _ in range(60):
            box = (sp["x0"], sp["x1"], sp["y0"] + shift, sp["y0"] + shift + sp["h"])
            hit = next((b_ for b_ in placed if box[0] < b_[1] and box[1] > b_[0]
                        and box[2] < b_[3] and box[3] > b_[2]), None)
            if hit is None:
                break
            shift = hit[3] - sp["y0"] + 1.0
        placed.append(box)
        out.append((shift, box))
    return out


def place_legend(ax, style, default_loc="best", **kw):
    """Legend at the default location, or at a user position style["legend_pos"] = (x, y) in 0…1.

    (0, 0) puts the legend in the lower-left corner of the plot, (1, 1) in the upper-right corner; intermediate
    values move it continuously while it always stays inside the axes (final placement in finalize_legends).
    """
    if style.get("legend_hide"):
        h_, l_ = ax.get_legend_handles_labels()
        ax._xrd_hidden_legend = list(kw.get("labels") or [h.get_label() for h in kw.get("handles", [])] or l_)
        return None
    if style.get("legend_fs"):
        kw["fontsize"] = style["legend_fs"]
    if style.get("legend_frame"):
        kw.update({"frameon": True, "edgecolor": "black", "fancybox": False})
    pos = style.get("legend_pos")
    if pos is None:
        leg = ax.legend(loc=default_loc, **kw)
    else:
        leg = ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.0), bbox_transform=ax.transAxes,
                        borderaxespad=0.0, **kw)
        leg._xrd_xy = (float(np.clip(pos[0], 0, 1)), float(np.clip(pos[1], 0, 1)))
    leg._xrd_orig = [t.get_text() for t in leg.get_texts()]
    ren = style.get("legend_rename") or {}
    for t in leg.get_texts():
        new_ = ren.get(t.get_text())
        if new_:
            t.set_text(new_)
    return leg


def legend_entries(fig):
    """Original legend labels of a figure (before renaming), for the legend editor."""
    out = []
    for a in fig.axes:
        leg = a.get_legend()
        names = getattr(leg, "_xrd_orig", None) if leg is not None else getattr(a, "_xrd_hidden_legend", None)
        for n_ in names or []:
            if n_ and n_ not in out:
                out.append(n_)
    return out


def finalize_legends(fig):
    """Place user-positioned legends now that the final axes size is known."""
    legs = [(a, a.get_legend()) for a in fig.axes if a.get_legend() is not None and hasattr(a.get_legend(), "_xrd_xy")]
    if not legs:
        return
    fig.canvas.draw()
    for a, leg in legs:
        x, y = leg._xrd_xy
        bb = leg.get_window_extent().transformed(a.transAxes.inverted())
        w, h = min(bb.width, 1.0), min(bb.height, 1.0)
        pad = 0.01
        leg.set_bbox_to_anchor((pad + x * (1 - w - 2 * pad), pad + y * (1 - h - 2 * pad)), transform=a.transAxes)


def build_main_figure(traces, style, ps, ref=None):
    """traces: list of dict(label, x, y, color, offset, bg, env, markers, peaks:[(tth, hkl)])."""
    show_ref = ref is not None and ps["ref_mode"] == "Separate panel below"
    rc = rc_params(style)
    with plt.rc_context(rc):
        if show_ref:
            fig, axs = new_figure(style, 2, [ps["ref_ratio_main"], 1])
            ax, axr = axs
        else:
            fig, axs = new_figure(style)
            ax, axr = axs[0], None
        xmin, xmax = ps["xlim"]
        ymax_all, ymin_all = -np.inf, np.inf
        hkl_specs, side_specs = [], []
        for tr in traces:
            m = (tr["x"] >= xmin) & (tr["x"] <= xmax)
            xx, yy, off = tr["x"][m], tr["y"][m], tr["offset"]
            if not len(xx):
                continue
            curves = tr.get("curves") or [{"y": tr["y"], "color": tr["color"], "lw": ps["lw"], "ls": "-",
                                           "name": None}]
            for k_, cv in enumerate(curves):
                lab = tr["label"] if not cv.get("name") else f'{tr["label"]} – {cv["name"]}'
                ax.plot(xx, cv["y"][m] + off, color=cv["color"], lw=cv["lw"], ls=cv["ls"], label=lab,
                        zorder=3 + 0.01 * k_, solid_joinstyle="round", dash_capstyle="round")
            if tr.get("env") is not None:
                ax.plot(xx, tr["env"][m] + off, color=ps["fit_color"], lw=max(ps["lw"] * 0.9, 0.5),
                        zorder=4, alpha=0.9)
            if tr.get("markers") is not None and len(tr["markers"]):
                mk = tr["markers"]
                mk = mk[(mk[:, 0] >= xmin) & (mk[:, 0] <= xmax)]
                ax.plot(mk[:, 0], mk[:, 1] + off + ps["label_pad"] * 0.4, ls="none", marker="v",
                        ms=ps["marker_size"], color=ps["marker_color"], zorder=5)
            ymax_all = max(ymax_all, float(np.max(yy + off)))
            ymin_all = min(ymin_all, float(np.min(yy + off)))
            for (t, hkl) in (tr.get("peaks") or []):
                if xmin <= t <= xmax:
                    hkl_specs.append((t, xx, yy + off, hkl))
            if ps["side_labels"]:
                sp = ps.get("side_pos", "Auto")
                if sp == "Auto":
                    edge = 0.18 * (xmax - xmin)
                    pk_t = [p_[0] for p_ in (tr.get("peaks") or [])]
                    ymx = float(np.max(np.abs(yy))) or 1.0
                    n_r = sum(p_ > xmax - edge for p_ in pk_t) + 3 * float(np.max(yy[xx > xmax - edge], initial=0)) / ymx
                    n_l = sum(p_ < xmin + edge for p_ in pk_t) + 3 * float(np.max(yy[xx < xmin + edge], initial=0)) / ymx
                    right_side = n_r <= n_l
                else:
                    right_side = sp == "Right"
                nseg = max(5, len(yy) // 12)
                seg = yy[-nseg:] if right_side else yy[:nseg]
                side_specs.append({"text": tr["label"], "right": right_side,
                                   "y": float(np.max(seg)) + off + ps["label_pad"] * 0.8,
                                   "color": tr["color"] if ps["label_color_match"] else "black"})
        if not np.isfinite(ymax_all):
            ymax_all, ymin_all = 1.0, 0.0
        span = (ymax_all - min(ymin_all, 0)) or 1.0
        lo = ymin_all - 0.03 * span if ps["ymin_auto"] else ps["ymin"]
        hi = ymax_all + 0.06 * span

        # axes cosmetics (before layout so that tight_layout knows the real axes size)
        ax.set_xlim(xmin, xmax)
        ax.set_ylim(lo, hi)
        ax.set_ylabel(ps["ylabel"])
        if ps["hide_y"]:
            ax.set_yticklabels([])
            ax.tick_params(axis="y", which="both", left=ps["keep_y_ticks"],
                           right=ps["keep_y_ticks"] and style["mirror"])
        style_axes(ax, style, minor_y=not ps["hide_y"])
        if axr is not None:
            for r in ref["refs"]:
                if xmin <= r["tth"] <= xmax:
                    axr.vlines(r["tth"], 0, r["I"], color=ps["ref_color"], lw=ps["ref_lw"])
            axr.set_ylim(0, 118)
            axr.set_yticks([])
            axr.set_xlim(xmin, xmax)
            axr.text(0.995, 0.95, ref["name"], transform=axr.transAxes, ha="right", va="top",
                     fontsize=style["fs"] - 2)
            style_axes(axr, style, minor_y=False)
            axr.tick_params(axis="y", which="both", left=False, right=False)
            axr.set_xlabel(ps["xlabel"])
            ax.tick_params(axis="x", which="both", labelbottom=False)
            axr.tick_params(axis="x", which="both", top=False)
        else:
            ax.set_xlabel(ps["xlabel"])
        if style["bold_labels"]:
            for a in (ax, axr):
                if a is not None:
                    a.xaxis.label.set_fontweight("bold")
                    a.yaxis.label.set_fontweight("bold")
        if ps["legend"] and not ps["side_labels"] and traces:
            place_legend(ax, style, ps["legend_loc"], handlelength=1.6)
        fig.tight_layout()

        # ---- collision-aware label layout (iterated because the y-scale depends on the labels)
        pad = ps["label_pad"]
        fs_h = ps["hkl_fs"]
        line_pt = fs_h * 1.15
        def _ytop(spec, half_deg):
            t_, xx_, yy_, _ = spec
            w_ = np.abs(xx_ - t_) <= max(half_deg, 0.06)
            return float(np.max(yy_[w_])) if np.any(w_) else float(np.interp(t_, xx_, yy_))

        hkl_sorted = sorted(hkl_specs, key=lambda s_: (_ytop(s_, 0.1), s_[0]))
        res_h, res_s = [], []
        for _ in range(4):
            pos = ax.get_position()
            ax_w_pt, ax_h_pt = pos.width * style["w"] * 72, pos.height * style["h"] * 72
            ppd = ax_w_pt / (xmax - xmin)
            ppy = ax_h_pt / (hi - lo)
            specs = []
            tops = []
            for spec in hkl_sorted:
                t, hkl = spec[0], spec[3]
                nchar = _label_chars(hkl, ps["hkl_brackets"])
                length_pt = nchar * fs_h * 0.56
                w_pt = line_pt if ps["hkl_rot"] == 90 else length_pt
                h_pt = length_pt if ps["hkl_rot"] == 90 else line_pt
                xc = (t - xmin) * ppd
                ytop = _ytop(spec, (w_pt / 2 + 1.0) / ppd)
                tops.append(ytop)
                specs.append({"x0": xc - w_pt / 2 - 1.0, "x1": xc + w_pt / 2 + 1.0,
                              "y0": (ytop + pad - lo) * ppy, "h": h_pt})
            placed = []
            res_h = _place_boxes(specs, placed)
            sspecs = []
            for sd in side_specs:
                w_pt = len(sd["text"]) * style["fs"] * 0.52
                x1 = ax_w_pt - 0.01 * ax_w_pt if sd["right"] else 0.01 * ax_w_pt + w_pt
                sspecs.append({"x0": x1 - w_pt, "x1": x1, "y0": (sd["y"] - lo) * ppy, "h": style["fs"] * 1.25})
            res_s = _place_boxes(sspecs, placed)
            top_pt = max([b_[3] for _, b_ in res_h + res_s], default=0.0)
            need = lo + top_pt / ppy + 0.02 * span
            new_hi = max(ymax_all + 0.06 * span, need)
            if abs(new_hi - hi) < 1e-3 * span:
                hi = new_hi
                break
            hi = new_hi
        anns = []
        for spec, ytop, (shift, _) in zip(hkl_sorted, tops, res_h):
            t, hkl = spec[0], spec[3]
            txt_, col_ = peak_label(hkl, ps["hkl_brackets"])
            is_star = txt_ == "*"
            anns.append(ax.annotate(txt_, xy=(t, ytop + pad), xytext=(0, shift), textcoords="offset points",
                                    ha="center", va="bottom", rotation=0 if is_star else ps["hkl_rot"],
                                    fontsize=fs_h * (1.4 if is_star else 1.0), fontweight="bold" if is_star else None,
                                    color=col_ or ps["hkl_color"], zorder=6, annotation_clip=False))
        for sd, (shift, _) in zip(side_specs, res_s):
            xa = xmax - 0.01 * (xmax - xmin) if sd["right"] else xmin + 0.01 * (xmax - xmin)
            anns.append(ax.annotate(sd["text"], xy=(xa, sd["y"]), xytext=(0, shift), textcoords="offset points",
                                    ha="right" if sd["right"] else "left", va="bottom", color=sd["color"],
                                    fontsize=style["fs"], zorder=7, annotation_clip=False))
        if hkl_specs:  # head-room of at least 20 % above the tallest peak whenever (hkl) labels are drawn
            hi = max(hi, ymax_all + HKL_HEADROOM * span)
        ax.set_ylim(lo, hi)
        fig.tight_layout()
        hi = fit_annotations_inside(fig, ax, anns, lo, hi)
        if ps.get("phase_key"):  # colour key of the phases: one row below the plot (kept by bbox_inches="tight")
            hnd = [Line2D([0], [0], ls="none", marker="$*$" if txt_.startswith("*") else "s", ms=fs_h * 0.8,
                          color=col_) for txt_, col_ in ps["phase_key"]]
            fig.legend(hnd, [txt_.lstrip("* ") if txt_.startswith("*") else txt_ for txt_, _ in ps["phase_key"]],
                       loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=min(3, len(hnd)), frameon=False,
                       fontsize=max(fs_h - 1, 6), handletextpad=0.4, columnspacing=1.6)
    return fig


HKL_HEADROOM = 0.20


def fit_annotations_inside(fig, ax, anns, lo, hi, margin_frac=0.015, max_iter=6):
    """Raise the upper y-limit until every annotation lies inside the axes (measured with the real renderer).

    Labels are anchored in data coordinates but have a fixed size in points, so the limit is iterated:
    each pass converts the measured overflow (pixels) into data units at the current scale.
    """
    if not anns:
        return hi
    for _ in range(max_iter):
        fig.canvas.draw()
        r = fig.canvas.get_renderer()
        bb = ax.get_window_extent(r)
        top_px = max(a.get_window_extent(r).y1 for a in anns)
        over = top_px - (bb.y1 - margin_frac * bb.height)
        if over <= 0.5:
            break
        hi = hi + over / (bb.height / (hi - lo)) * 1.12
        ax.set_ylim(lo, hi)
        fig.tight_layout()
    return hi


def build_fit_figure(x, y, env, comps, bg_local, peaks_df, style, title=""):
    rc = rc_params(style)
    with plt.rc_context(rc):
        fig, axs = new_figure(style, 2, [4, 1])
        ax, axr = axs
        ax.plot(x, y, ls="none", marker="o", ms=2.2, mfc="none", mec="black", mew=0.6, label="Observed")
        base = np.where(np.isfinite(bg_local), bg_local, 0.0)
        for c in comps:
            if c is not None:
                mk = c > 1e-3 * max(c.max(), 1e-12)
                ax.fill_between(x[mk], base[mk], (c + base)[mk], color="#1F4E9C", alpha=0.18, lw=0)
        total = env + base
        ax.plot(x, total, color="#C0392B", lw=1.3, label="Fit")
        resid = y - total
        axr.plot(x, resid, color="#555555", lw=0.8)
        axr.axhline(0, color="black", lw=0.6)
        ax.set_ylabel("Intensity (a.u.)")
        axr.set_ylabel("Δ")
        axr.set_xlabel("2θ (degrees)")
        place_legend(ax, style, "upper right")
        if title:
            ax.set_title(title, fontsize=style["fs"])
        style_axes(ax, style)
        style_axes(axr, style, minor_y=False)
        ax.tick_params(axis="x", which="both", labelbottom=False)
        fig.tight_layout()
    return fig


MARKERS = ["o", "s", "^", "D", "v", "p", "h", "<", ">", "*"]


def build_wh_figure(items, style, show_text=True):
    """Williamson–Hall plot; items = list of dict(label, wh, color, marker)."""
    rc = rc_params(style)
    with plt.rc_context(rc):
        fig, axs = new_figure(style)
        ax = axs[0]
        xmax = max(float(np.max(it["wh"]["x"])) for it in items) * 1.08
        for it in items:
            wh = it["wh"]
            ax.plot(wh["x"], wh["y"] * 1e3, ls="none", marker=it["marker"], ms=7, mfc="white",
                    mec=it["color"], mew=1.4, label=it["label"], zorder=3)
            xx = np.linspace(0, xmax, 50)
            ax.plot(xx, (wh["slope"] * xx + wh["intercept"]) * 1e3, color=it["color"], lw=1.3, zorder=2)
        ax.set_xlabel("4 sin θ")
        ax.set_ylabel(r"β cos θ (×10$^{-3}$ rad)")
        if len(items) == 1 and show_text:
            wh = items[0]["wh"]
            D = f"{wh['D_nm']:.1f} nm" if np.isfinite(wh["D_nm"]) else "n/a"
            ax.text(0.04, 0.95, f"D = {D}\nε = {wh['strain']:.2e}\nR² = {wh['R2']:.3f}",
                    transform=ax.transAxes, va="top", ha="left")
        elif len(items) > 1:
            place_legend(ax, style, "best", ncol=1 if len(items) < 6 else 2)
        ax.set_xlim(0, xmax)
        style_axes(ax, style)
        fig.tight_layout()
    return fig


def build_nr_figure(items, style):
    """Nelson–Riley plot; items = list of dict(label, x, a, fit, color, marker)."""
    rc = rc_params(style)
    with plt.rc_context(rc):
        fig, axs = new_figure(style)
        ax = axs[0]
        xmax = max(float(np.max(it["x"])) for it in items) * 1.05
        for it in items:
            ax.plot(it["x"], it["a"], ls="none", marker=it["marker"], ms=7, mfc="white", mec=it["color"],
                    mew=1.4, label=f'{it["label"]}: a$_0$ = {it["fit"][1]:.5f} Å')
            xx = np.linspace(0, xmax, 50)
            ax.plot(xx, it["fit"][0] * xx + it["fit"][1], color=it["color"], lw=1.3)
        ax.set_xlabel(r"½(cos²θ/sin θ + cos²θ/θ)")
        ax.set_ylabel("a (Å)")
        place_legend(ax, style, "best")
        ax.set_xlim(0, xmax)
        style_axes(ax, style)
        fig.tight_layout()
    return fig


_SUP = dict(zip("⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺", "0123456789-+"))
_SUB = dict(zip("₀₁₂₃₄₅₆₇₈₉", "0123456789"))


def mt(label):
    """Convert unicode super/subscripts (e.g. ×10⁻³, m⁻², a₀) to matplotlib math text so every font can draw them."""
    if not label:
        return label
    label = re.sub(r"[⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺]{2,}|[⁰⁴⁵⁶⁷⁸⁹⁻⁺]",
                   lambda m: "$^{" + "".join(_SUP[c] for c in m.group(0)) + "}$", label)
    return re.sub(r"[₀₁₂₃₄₅₆₇₈₉]+", lambda m: "$_{" + "".join(_SUB[c] for c in m.group(0)) + "}$", label)


TREND_LINES = ["Straight Line", "Smooth (Cubic Spline)", "Smooth (B-Spline)", "Scatter (No lines)"]


def trend_curve(x, y, line="Straight Line", bs_s=0.3, bs_k=3, n=400):
    """Curve drawn through the points of a trend graph (None for 'Scatter (No lines)').

    Straight Line        : points joined in order of x.
    Smooth (Cubic Spline): interpolating cubic spline through every point, scipy.interpolate.make_interp_spline
                           (degree lowered automatically for 2–3 points).
    Smooth (B-Spline)    : smoothing B-spline, scipy.interpolate.splrep → BSpline, degree bs_k (1–5, limited by the
                           number of points), smoothing factor s = bs_s · m · var(y)  (m = number of points;
                           bs_s = 0 → the curve passes through every point, larger → smoother).
    Points with the same x are averaged first (a spline needs strictly increasing x).
    """
    if line == TREND_LINES[3]:
        return None
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 2:
        return None
    ux = np.unique(x)
    uy = np.array([float(np.mean(y[x == v])) for v in ux])
    if line == TREND_LINES[0] or len(ux) < 3:
        return ux, uy
    xd = np.linspace(ux[0], ux[-1], n)
    try:
        if line == TREND_LINES[1]:
            spl = make_interp_spline(ux, uy, k=min(3, len(ux) - 1))
            return xd, spl(xd)
        if line == TREND_LINES[2]:
            k = int(max(1, min(int(bs_k), 5, len(ux) - 1)))
            s = float(max(bs_s, 0.0)) * len(ux) * float(np.var(uy))
            t, c, kk = splrep(ux, uy, k=k, s=s)
            return xd, BSpline(t, c, kk, extrapolate=False)(xd)
    except Exception:  # noqa: BLE001 — degenerate data → straight segments
        pass
    return ux, uy


def build_trend_figure(xv, xlabels, xlabel, left, style, right=None, ylabel_left="", ylabel_right="",
                       connect=True, line=None, bs_s=0.3, bs_k=3):
    """Parameter-vs-series plot. left/right = lists of dict(y, yerr, label, color, marker).

    line = one of TREND_LINES (default: Straight Line, or Scatter when connect=False)."""
    if line not in TREND_LINES:
        line = TREND_LINES[0] if connect else TREND_LINES[3]
    rc = rc_params(style)
    categorical = xv is None
    xs = np.arange(len(xlabels)) if categorical else np.asarray(xv, float)
    with plt.rc_context(rc):
        fig, axs = new_figure(style)
        ax = axs[0]
        ax2 = ax.twinx() if right else None
        handles = []
        for group, axis, hollow in ((left, ax, False), (right or [], ax2, True)):
            for sr in group:
                y = np.asarray(sr["y"], float)
                ok = np.isfinite(y) & np.isfinite(xs)
                if not ok.any():
                    continue
                err = None if sr.get("yerr") is None else np.asarray(sr["yerr"], float)[ok]
                if err is not None and not np.isfinite(err).any():
                    err = None
                axis.errorbar(xs[ok], y[ok], yerr=err, ls="none", marker=sr["marker"], ms=7,
                              mfc="white" if hollow else sr["color"], mec=sr["color"], mew=1.4, color=sr["color"],
                              capsize=3, elinewidth=1.0, zorder=3)
                cv = trend_curve(xs[ok], y[ok], line, bs_s, bs_k)
                if cv is not None:
                    axis.plot(cv[0], cv[1], ls="-", lw=1.3, color=sr["color"], zorder=2)
                handles.append(Line2D([], [], ls="-" if cv is not None else "none", lw=1.3, color=sr["color"],
                                      marker=sr["marker"], ms=7, mfc="white" if hollow else sr["color"],
                                      mec=sr["color"], mew=1.4, label=mt(sr["label"])))
        ax.set_xlabel(mt(xlabel))
        ax.set_ylabel(mt(ylabel_left or (left[0]["label"] if left else "")))
        style_axes(ax, style, minor_x=not categorical)
        if ax2 is not None:
            ax2.set_ylabel(mt(ylabel_right or right[0]["label"]))
            for sp in ax2.spines.values():
                sp.set_linewidth(style["axis_lw"])
            ax2.tick_params(which="both", direction=style["tick_dir"], right=True, left=False)
            if style["minor"]:
                ax2.yaxis.set_minor_locator(AutoMinorLocator())
            ax.tick_params(which="both", right=False)
            if len(left) == 1:
                ax.yaxis.label.set_color(left[0]["color"])
            if len(right) == 1:
                ax2.yaxis.label.set_color(right[0]["color"])
        if len(handles) > 1:
            place_legend(ax, style, "best", handles=handles)
        if categorical:
            ax.set_xticks(xs)
            rot = 30 if max(len(t) for t in xlabels) > 6 else 0
            ax.set_xticklabels(xlabels, rotation=rot, ha="right" if rot else "center")
            ax.tick_params(axis="x", which="minor", bottom=False, top=False)
            ax.set_xlim(-0.5, len(xs) - 0.5)
        elif np.isfinite(xs).any():
            pad = 0.06 * (np.nanmax(xs) - np.nanmin(xs) or 1.0)
            ax.set_xlim(np.nanmin(xs) - pad, np.nanmax(xs) + pad)
        fig.tight_layout()
    return fig


def build_peak_overlay(items, center, half, style, offset_frac=0.0, normalize=True, connect=True,
                       ylabel="Normalised intensity (a.u.)"):
    """Zoom on one reflection for every sample to visualise the peak shift.

    items = list of dict(label, x, y, color, pos)."""
    rc = rc_params(style)
    with plt.rc_context(rc):
        fig, axs = new_figure(style)
        ax = axs[0]
        lo, hi = center - half, center + half
        pts = []
        for k, it in enumerate(items):
            m = (it["x"] >= lo) & (it["x"] <= hi)
            if not m.any():
                continue
            yy = it["y"][m].astype(float)
            if normalize:
                yy = yy / (np.max(yy) if np.max(yy) > 0 else 1.0)
            off = k * offset_frac * (1.0 if normalize else float(np.max(it["y"][m])))
            ax.plot(it["x"][m], yy + off, color=it["color"], lw=1.4, label=it["label"])
            if np.isfinite(it.get("pos", np.nan)):
                ytop = float(np.interp(it["pos"], it["x"][m], yy)) + off
                ax.plot([it["pos"], it["pos"]], [off, ytop], color=it["color"], lw=0.9, ls="--")
                pts.append((it["pos"], ytop))
        if connect and len(pts) > 1:
            p = np.array(pts)
            ax.plot(p[:, 0], p[:, 1], color="black", lw=0.9, ls=":", marker="o", ms=3.5, zorder=5)
        ax.set_xlim(lo, hi)
        ax.set_xlabel("2θ (degrees)")
        ax.set_ylabel(ylabel)
        place_legend(ax, style, "upper right", fontsize=style["fs"] - 2)
        style_axes(ax, style)
        fig.tight_layout()
    return fig


def fig_to_bytes(fig, fmt="PNG", dpi=300):
    rc = getattr(fig, "_xrd_rc", {})
    meta_png = {"Author": DEVELOPER, "Software": f"{APP_NAME} {VERSION_LABEL}"}
    with plt.rc_context(rc):
        finalize_legends(fig)
        buf = io.BytesIO()
        if fmt in ("PDF", "SVG"):
            fig.savefig(buf, format=fmt.lower(), bbox_inches="tight",
                        metadata={"Creator": f"{APP_NAME} — {ATTRIBUTION}"})
            return buf.getvalue()
        fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight", metadata=meta_png)
    if fmt == "PNG":
        return buf.getvalue()
    im = Image.open(io.BytesIO(buf.getvalue())).convert("RGB")
    out = io.BytesIO()
    if fmt == "TIFF":
        im.save(out, format="TIFF", dpi=(dpi, dpi), compression="tiff_lzw")
    else:
        im.save(out, format="JPEG", dpi=(dpi, dpi), quality=95, subsampling=0)
    return out.getvalue()


MIME = {"PNG": "image/png", "TIFF": "image/tiff", "JPEG": "image/jpeg", "PDF": "application/pdf",
        "SVG": "image/svg+xml"}
EXT = {"PNG": "png", "TIFF": "tif", "JPEG": "jpg", "PDF": "pdf", "SVG": "svg"}


# =============================================================================
# 7. EXPORT HELPERS
# =============================================================================
def excel_bytes(sheets, title_lines):
    from openpyxl.styles import Font, PatternFill, Border, Side, Alignment
    from openpyxl.utils import get_column_letter
    buf = io.BytesIO()
    with pd.ExcelWriter(buf, engine="openpyxl") as xw:
        for name, df in sheets:
            start = len(title_lines) + 1 if name == sheets[0][0] else 0
            df.to_excel(xw, sheet_name=name[:31], index=False, startrow=start)
        wb = xw.book
        thin = Side(style="thin", color="999999")
        hdr_fill = PatternFill("solid", fgColor="E7ECF3")
        for si, (name, df) in enumerate(sheets):
            ws = wb[name[:31]]
            hr = (len(title_lines) + 2) if si == 0 else 1
            if si == 0:
                for k, line in enumerate(title_lines):
                    c = ws.cell(row=k + 1, column=1, value=line)
                    c.font = Font(bold=(k == 0), size=14 if k == 0 else 10, italic=(k > 0))
            for col in range(1, df.shape[1] + 1):
                c = ws.cell(row=hr, column=col)
                c.font = Font(bold=True)
                c.fill = hdr_fill
                c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
                c.border = Border(top=thin, bottom=thin, left=thin, right=thin)
                width = max([len(str(df.columns[col - 1]))] +
                            [len(f"{v:.6g}" if isinstance(v, float) else str(v)) for v in df.iloc[:200, col - 1]])
                ws.column_dimensions[get_column_letter(col)].width = min(max(10, width + 2), 48)
                for r in range(hr + 1, hr + 1 + min(len(df), 400)):
                    cell = ws.cell(row=r, column=col)
                    cell.border = Border(bottom=Side(style="hair", color="DDDDDD"))
                    if isinstance(cell.value, float):
                        cell.number_format = "0.0000" if abs(cell.value) < 1e5 else "0.00E+00"
            ws.freeze_panes = ws.cell(row=hr + 1, column=1)
    return buf.getvalue()


def rietveld_bytes(x, y, sigma, fmt, title, wl):
    n = len(x)
    stamp = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    lines = []
    if fmt.startswith("FullProf XYDATA"):
        lines += ["XYDATA",
                  f"! {title}",
                  f"! Exported {stamp} by {APP_NAME} {VERSION_LABEL} - {ATTRIBUTION}",
                  f"! Wavelength = {wl:.6f} A ; points = {n}",
                  "! INSTRM = 10 (X, Y, Sigma free format)",
                  "!   2Theta(deg)      Intensity        Sigma"]
        lines += [f"{a:12.5f} {b:15.4f} {c:12.4f}" for a, b, c in zip(x, y, sigma)]
    elif fmt.startswith("FullProf free"):
        step = (x[-1] - x[0]) / (n - 1)
        lines.append(f"{x[0]:10.5f} {step:10.6f} {x[-1]:10.5f}   {title} | {ATTRIBUTION}")
        for k in range(0, n, 10):
            lines.append("".join(f"{v:12.3f}" for v in y[k:k + 10]))
    elif fmt.startswith("GSAS"):
        step = (x[-1] - x[0]) / (n - 1)
        nrec = math.ceil(n / 5)
        big = max(np.max(np.abs(y)), np.max(sigma)) >= 99999.0
        fmt8 = "{:8.0f}" if big else "{:8.2f}"
        lines.append(f"{title} | {ATTRIBUTION}"[:80].ljust(80))
        lines.append(f"BANK 1 {n} {nrec} CONS {x[0] * 100:.4f} {step * 100:.5f} 0 0 ESD".ljust(80))
        for k in range(0, n, 5):
            rec = "".join(fmt8.format(a) + fmt8.format(b) for a, b in zip(y[k:k + 5], sigma[k:k + 5]))
            lines.append(rec.ljust(80))
    else:  # XYE
        lines += [f"# {title}", f"# {APP_NAME} {VERSION_LABEL} - {ATTRIBUTION}",
                  f"# Wavelength = {wl:.6f} A", "# 2Theta(deg)  Intensity  Sigma"]
        lines += [f"{a:.5f} {b:.4f} {c:.4f}" for a, b, c in zip(x, y, sigma)]
    return ("\r\n".join(lines) + "\r\n").encode("ascii", errors="replace")


def bgr_bytes(x, bg, npts=None):
    """Two-column background file (2θ, background intensity) for Rietveld programs."""
    if npts and npts < len(x):
        xs = np.linspace(x[0], x[-1], int(npts))
        ys = np.interp(xs, x, bg)
    else:
        xs, ys = x, bg
    return ("\r\n".join(f"{a:12.5f} {b:15.4f}" for a, b in zip(xs, ys)) + "\r\n").encode("ascii")


def zip_bytes(files):
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for name, data in files.items():
            z.writestr(name, data)
    return buf.getvalue()


# ---- CIF export ---------------------------------------------------------------------------------------
_CS_NAME = {"Cubic": "cubic", "Tetragonal": "tetragonal", "Orthorhombic": "orthorhombic", "Hexagonal": "hexagonal",
            "Trigonal (hexagonal axes)": "trigonal", "Trigonal (rhombohedral axes)": "trigonal",
            "Monoclinic (b-unique, β ≠ 90°)": "monoclinic", "Monoclinic (c-unique, γ ≠ 90°)": "monoclinic",
            "Triclinic": "triclinic"}


def fmt_su(v, e, nd=5):
    """Value with standard uncertainty in CIF/IUCr notation, e.g. 5.47503(118) → '5.4750(12)'."""
    if e is None or not np.isfinite(e) or e <= 0:
        return f"{v:.{nd}f}"
    exp = math.floor(math.log10(e))
    digits = -exp + (1 if e / 10 ** exp < 2 else 0)  # two significant digits for su 10–19, otherwise one
    digits = max(digits, 0)
    su = int(round(e * 10 ** digits))
    return f"{v:.{digits}f}({su})"


def cif_quote(s):
    s = str(s).replace("\n", " ").strip()
    if not s:
        return "?"
    if "'" not in s:
        return f"'{s}'"
    return f'"{s}"' if '"' not in s else ";\n" + s + "\n;"


def formula_sum(formula):
    """'Ni0.5Zn0.5Fe2O4' → 'Ni0.5 Zn0.5 Fe2 O4' (CIF _chemical_formula_sum style); '' if it cannot be parsed."""
    f = (formula or "").replace(" ", "")
    if not f or "(" in f or "[" in f or "·" in f:
        return ""
    toks = re.findall(r"([A-Z][a-z]?)(\d*\.?\d*)", f)
    if "".join(e + n for e, n in toks) != f or any(e not in Z_OF for e, _ in toks):
        return ""
    return " ".join(e + n for e, n in toks)


def build_cif_text(block, cell, err, system, sg, wl, reflections, formula="", M=None, Z=None,
                   author="", method="", note="", radiation_label=""):
    """CIF 1.1 text with the refined cell, symmetry and the indexed powder reflections (no atom sites).

    reflections: list of dict(h, k, l, d, tth_obs, I) — the indexed peaks used for the refinement.
    """
    blk = re.sub(r"[^A-Za-z0-9_.-]+", "_", block or "XRD_AutoAnalyzer") or "XRD_AutoAnalyzer"
    inf = sg_info(sg) if (sg or "").strip() else {"valid": False}
    L = [f"# CIF written by {APP_NAME} {VERSION_LABEL} — {ATTRIBUTION}",
         "# Cell refined from powder X-ray diffraction peak positions; no atomic coordinates are included.",
         f"data_{blk}",
         f"_audit_creation_date              {datetime.date.today().isoformat()}",
         f"_audit_creation_method            {cif_quote(f'{APP_NAME} {VERSION_LABEL}')}"]
    if author:
        L.append(f"_audit_contact_author_name        {cif_quote(author)}")
    L += ["_publ_section_comment", ";",
          f"Unit-cell parameters refined by {method or 'least squares'} from {len(reflections)} indexed",
          "powder X-ray diffraction reflections. Atomic positions were not determined." + (f" {note}" if note else ""),
          ";"]
    fs = formula_sum(formula)
    if fs:
        L.append(f"_chemical_formula_sum             {cif_quote(fs)}")
    if M:
        L.append(f"_chemical_formula_weight          {M:.3f}")
    L.append(f"_space_group_crystal_system       {_CS_NAME.get(system, '?')}")
    if inf.get("valid"):
        L.append(f"_space_group_name_H-M_alt         {cif_quote(inf['hm'])}")
        if inf.get("number"):
            L.append(f"_space_group_IT_number            {inf['number']}")
        g = _gemmi_sg(sg)
        if g is not None:
            L += ["loop_", "_space_group_symop_operation_xyz"]
            L += [f"  {cif_quote(op.triplet())}" for op in g.operations()]
    names = ["_cell_length_a", "_cell_length_b", "_cell_length_c", "_cell_angle_alpha", "_cell_angle_beta",
             "_cell_angle_gamma", "_cell_volume"]
    for i, nm in enumerate(names):
        nd = 3 if i == 6 else (5 if i < 3 else 4)
        L.append(f"{nm:<34}{fmt_su(float(cell[i]), float(err[i]) if err is not None else None, nd)}")
    if Z:
        L.append(f"_cell_formula_units_Z             {Z:g}")
    if M and Z:
        rho = Z * M / (N_AVOGADRO * float(cell[6]) * 1e-24)
        L.append(f"_exptl_crystal_density_diffrn     {rho:.4f}")
    L += [f"_diffrn_radiation_wavelength      {wl:.6f}",
          f"_diffrn_radiation_type            {cif_quote(radiation_label or 'X-ray')}",
          "_pd_proc_info_datetime            " + datetime.datetime.now().strftime("%Y-%m-%dT%H:%M"),
          "", "loop_", "_pd_peak_id", "_pd_peak_2theta_centroid", "_pd_peak_d_spacing", "_pd_peak_intensity"]
    for k, r in enumerate(reflections, 1):
        inten = r.get("I")
        L.append(f"  {k:<4d} {r['tth_obs']:10.4f} {r['d']:10.5f} "
                 f"{(f'{inten:.1f}' if inten is not None and np.isfinite(inten) else '?'):>10}")
    L += ["", "loop_", "_refln_index_h", "_refln_index_k", "_refln_index_l", "_refln_d_spacing", "_pd_refln_peak_id"]
    for k, r in enumerate(reflections, 1):
        L.append(f"  {int(r['h']):3d} {int(r['k']):3d} {int(r['l']):3d} {r['d']:10.5f} {k:4d}")
    return cif_ascii("\n".join(L) + "\n")


_ASCII_MAP = {"²": "^2", "³": "^3", "θ": "theta", "α": "alpha", "β": "beta", "γ": "gamma", "λ": "lambda",
              "—": "-", "–": "-", "·": ".", "Å": "A", "°": " deg", "≥": ">=", "≤": "<=", "±": "+/-", "’": "'"}


def cif_ascii(text):
    """CIF 1.1 files must be ASCII: transliterate common symbols, replace anything else by '?'."""
    for k_, v_ in _ASCII_MAP.items():
        text = text.replace(k_, v_)
    return text.encode("ascii", "replace").decode("ascii")


def update_cif_cell(cif_text, cell, err, note=""):
    """Replace the cell parameters of an existing CIF (atom sites and symmetry are kept)."""
    names = ["_cell_length_a", "_cell_length_b", "_cell_length_c", "_cell_angle_alpha", "_cell_angle_beta",
             "_cell_angle_gamma", "_cell_volume"]
    out = cif_text
    for i, nm in enumerate(names):
        val = fmt_su(float(cell[i]), float(err[i]) if err is not None else None, 3 if i == 6 else 5)
        pat = re.compile(rf"(?m)^(\s*{re.escape(nm)}\s+)(\S+)")
        if pat.search(out):
            out = pat.sub(lambda m_, v=val: m_.group(1) + v, out, count=1)
        else:  # tag missing — add it after the data_ line
            out = re.sub(r"(?m)^(data_\S*\s*)$", lambda m_, t=f"{nm} {val}": m_.group(1) + "\n" + t, out, count=1)
    head = (f"# Cell parameters replaced by values refined with {APP_NAME} {VERSION_LABEL} "
            f"({datetime.date.today().isoformat()}). {note}\n")
    return cif_ascii(head) + out


def series_number(name):
    """Last number in a file name (used only as an editable default series value)."""
    nums = re.findall(r"\d+(?:\.\d+)?", name.rsplit(".", 1)[0])
    try:
        return float(nums[-1]) if nums else None
    except ValueError:
        return None


def fmt_pm(v, e, nd=4):
    if v is None or not np.isfinite(v):
        return "—"
    if e is None or not np.isfinite(e) or e == 0:
        return f"{v:.{nd}f}"
    return f"{v:.{nd}f} ± {e:.{nd}f}"


def safe_name(s):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", s).strip("_") or "sample"


# =============================================================================
# 8. STREAMLIT USER INTERFACE — 4-STAGE WORKFLOW
# =============================================================================
import copy  # noqa: E402
import warnings  # noqa: E402

import altair as alt  # noqa: E402

warnings.filterwarnings("ignore", category=RuntimeWarning)
warnings.filterwarnings("ignore", message=".*Polyfit may be poorly conditioned.*")
try:
    alt.data_transformers.disable_max_rows()
except Exception:  # noqa: BLE001
    pass

# ------------------------------------------------------------------ cached computational kernels
# Heavy numerical routines are memoised with st.cache_data: identical inputs return the stored result, so
# changing a colour, a font or a legend never repeats background removal, peak search, profile fitting,
# indexing or lattice refinement. (The headless test loader uses the plain, uncached functions.)
_kernel_cache = st.cache_data(show_spinner=False, max_entries=1024)
process_pattern = _kernel_cache(process_pattern)
detect_peaks_n = _kernel_cache(detect_peaks_n)
fit_peaks = _kernel_cache(fit_peaks)
refine_lattice = _kernel_cache(refine_lattice)
williamson_hall = _kernel_cache(williamson_hall)
cubic_autoindex = _kernel_cache(cubic_autoindex)
autoindex_from_system = _kernel_cache(autoindex_from_system)
suggest_crystal_system = _kernel_cache(suggest_crystal_system)
index_from_trial = _kernel_cache(index_from_trial)
check_symmetry_fit = _kernel_cache(check_symmetry_fit)
match_library = _kernel_cache(match_library)
reference_from_cif = _kernel_cache(reference_from_cif)
cod_search = st.cache_data(show_spinner=False, ttl=3600, max_entries=32)(cod_search)

# ------------------------------------------------------------------ tooltips for every numeric input and selector
TIP = {
    "Solution to use": "Crystal-system solution from the d-spacing analysis that will be used as the symmetry and "
                       "starting cell for the (hkl) assignment.",
    "x-axis": "Quantity on the horizontal axis of the trend plots: the series variable (e.g. composition, "
              "temperature) or simply the sample order.",
    "Major peak": "Reflection whose position, shift and shape are compared across the series.",
    "Format": "File format of the exported figure(s): TIFF/PNG for journals, JPEG for slides, PDF/SVG as vector "
              "graphics.",
    "Resolution (DPI)": "Dots per inch of raster exports. Journals usually ask for at least 300 dpi (600 dpi for "
                        "line art).",
    "DPI": "Dots per inch of every figure in the package. Journals usually ask for at least 300 dpi.",
    "X-ray source": "Anode / wavelength used to convert 2θ into d-spacings. Cu Kα1 = 1.5406 Å is the most common "
                    "laboratory source; choose Custom for any other wavelength.",
    "2θ starting angle (°)": "Lower end of the 2θ range used for background, peak search and fitting. Data below "
                             "it are ignored.",
    "2θ ending angle (°)": "Upper end of the 2θ range used for background, peak search and fitting. Data above it "
                           "are ignored.",
    "Sample": "Sample whose data, peaks or results are shown here.",
    "Reference sample": "Sample whose validated peak list (positions and hkl) is used as the reference for the "
                        "whole series.",
    "Window ± (° 2θ)": "Half-width of the search window: a reference reflection is matched only within ± this "
                       "angle in each sample.",
    "Search window ± (° 2θ)": "Half-width of the search window: a reference reflection is looked for only within ± "
                              "this angle in each sample.",
    "Font size (pt)": "Font size of the legend entries in points.",
    "Figure": "Type of publication figure to design and export.",
    "File": "File to re-read with the manual reading options below.",
    "2θ column": "Column number (1 = first) that contains the 2θ angles.",
    "Intensity column": "Column number (1 = first) that contains the intensities (counts).",
    "2θ start (intensity-only)": "2θ of the first point, for files that contain intensities only.",
    "2θ step (intensity-only)": "Angular step between points, for files that contain intensities only.",
    "Tolerance ±° 2θ": "Largest allowed difference between an observed peak and a calculated reflection for the "
                       "two to be matched. Use ~0.1° for sharp, accurate data and 0.2–0.3° for broad peaks.",
    "Tolerance ±°": "Largest allowed difference between an observed peak and a calculated reflection for the two "
                    "to be matched (° 2θ).",
    "a (Å)": "Cell edge a in ångström (approximate starting value; it is refined from the peak positions).",
    "b (Å)": "Cell edge b in ångström (approximate starting value; it is refined from the peak positions).",
    "c (Å)": "Cell edge c in ångström (approximate starting value; it is refined from the peak positions).",
    "α (°)": "Cell angle α (between b and c) in degrees.",
    "β (°)": "Cell angle β (between a and c) in degrees.",
    "γ (°)": "Cell angle γ (between a and b) in degrees.",
    "Structure to use": "Structure type from the library whose space group and (scaled, refined) cell will be used "
                        "for the (hkl) assignment.",
    "(hkl) source": "Where the Miller indices come from: the reference CIF, a global search from a trial cell, "
                    "auto-indexing from the crystal system alone, or the indices you typed by hand.",
    "Crystal system": "Symmetry of the lattice. It fixes which lattice parameters are refined (e.g. only a for "
                      "cubic; a and c for tetragonal/hexagonal).",
    "Local background under peaks": "Background model fitted together with each group of peaks (on top of the "
                                    "global background already removed).",
    "Scherrer constant K": "Shape factor of the Scherrer equation D = Kλ/(β cos θ). 0.9 is common for FWHM of "
                           "spherical crystallites; 0.94 for cubic, 1.0 for integral breadth.",
    "Instrumental broadening (° 2θ)": "Peak width of a strain-free, large-grain standard (e.g. LaB₆, Si) measured "
                                      "on the same instrument. It is removed from the observed widths before "
                                      "size/strain analysis; 0 = no correction.",
    "Broadening correction": "How the instrumental width is removed: quadratic (Gaussian peaks), linear "
                             "(Lorentzian peaks) or their geometric mean (Voigt peaks).",
    "Per-peak values for": "Sample whose per-reflection size, strain and lattice values are listed.",
    "Intensity": "Intensities written to the Rietveld data file: the measured counts (Kα2-stripped if chosen) or "
                 "the smoothed curve.",
    "Background points (.bgr)": "Write the background at every data point or as a reduced set of 60 points for "
                                "interpolation in FullProf/GSAS-II.",
    "Kα2/Kα1 ratio": "Intensity ratio of the Kα2 to Kα1 lines used for the Rachinger stripping (0.5 for Cu).",
    "Background model": "Algorithm used to estimate the smooth background: SNIP (recommended), asymmetric least "
                        "squares, iterative polynomial, a constant level, or none.",
    "Entry to use": "COD entry whose CIF will be downloaded and used as the reference structure.",
    "Font": "Font family of all text in the figures (Times New Roman or Arial are usual for journals).",
    "Tick-label size (pt)": "Size of the numbers on the axes in points.",
    "Axis-label size (pt)": "Size of the axis titles in points.",
    "Width (inch)": "Width of the exported figure in inches (single column ≈ 3.5 in, double column ≈ 7 in).",
    "Height (inch)": "Height of the exported figure in inches.",
    "Axis line width": "Thickness of the axes frame and ticks in points.",
    "Tick length": "Length of the major ticks in points (minor ticks are half as long).",
    "Sample colours": "Colour scheme used to distinguish samples in multi-sample figures.",
    "Normalisation": "Scale each pattern before plotting: none, maximum = 1 or maximum = 100.",
    "Sample label": "How samples are named in the figure: a legend, text placed beside each pattern, or nothing.",
    "Peak": "Reflection used for the peak-shift or overlay plot.",
    "Right axis": "Optional second quantity plotted against the right-hand y-axis.",
}


st.set_page_config(page_title=f"{APP_NAME} – {VERSION_LABEL}", page_icon="📈", layout="wide", initial_sidebar_state="expanded",
                   menu_items={"About": f"{APP_NAME} {VERSION_LABEL}\n\nDeveloper: {DEVELOPER}\n\n"
                                        f"Affiliation: {AFFILIATION}\n\nContact: {CONTACT}"})

STAGES = ["① Data & Setup", "② Peaks & Symmetry", "③ Analysis & Fitting", "④ Series & Trends", "⑤ Output & Export"]
CALC_DEFS = [  # key, label, default
    ("sch", "Crystallite size — Scherrer", True),
    ("strain", "Micro-strain ε = β/(4 tan θ)", True),
    ("disl", "Dislocation density δ = 1/D²", True),
    ("wh", "Williamson–Hall (needs ≥ 3 peaks)", True),
    ("lat", "Lattice parameters & volume (needs hkl)", True),
    ("rho", "X-ray density ρₓ (needs molar mass)", True),
    ("nr", "Nelson–Riley extrapolation (cubic)", True),
    ("tc", "Texture coefficient TC(hkl) (needs CIF)", False),
    ("cry", "Crystallinity index (approx.)", False),
]
DEFAULTS = {
    "stage": STAGES[0],
    "files": [], "upload_sig": None, "cif_sig": None, "cif": None, "parse_override": {},
    "setup": {"radiation": list(RADIATION.keys())[0], "wl_custom": 1.5406, "wl2_custom": 1.544426,
              "tth_start": None, "tth_end": None, "series_label": "", "space_group": "", "sort": True},
    "setup_saved": False,
    "pre": {"kalpha2": False, "k2ratio": 0.5, "smooth": True, "sg_window": 11, "sg_order": 3,
            "bg_method": "SNIP (recommended)", "snip_width": 3.0, "als_lam": 6.0, "als_p": 0.01,
            "poly_deg": 4, "const_pct": 5, "n_expected": 0, "height_pct": 10.0, "prom_pct": 4.0,
            "min_sep": 0.15, "min_width_pts": 3},
    "proc": {}, "proc_sig": None, "peaks": {}, "peaks_ver": 0,
    "sym": {"system": None, "space_group": "", "source": None, "tol": 0.30, "trial": None},
    "fit": {"profile": "Pseudo-Voigt", "win_factor": 2.5, "fwhm0": 0.0, "bg_local": "Constant",
            "fit_smoothed": False, "max_shift": 0.10, "K": 0.9, "breadth": "FWHM", "b_inst": 0.0,
            "b_corr": "Gaussian (β² = β²obs − β²inst)", "refine_zero": False, "cohen": False,
            "calcs": {k: v for k, _, v in CALC_DEFS}},
    "results": {}, "results_ver": None, "results_stamp": None,
    "track": None, "exports": None,
    # publication defaults of the final design stage (Version JIT1.0.0)
    "style": {"font": "Times New Roman", "fs": 18, "fs_label": 22, "bold_labels": True, "w": 7.0, "h": 5.2,
              "axis_lw": 3.0, "tick_dir": "out", "tick_len": 6.0, "minor": True, "mirror": False,
              "scheme": "Distinct"},
    "figcache": {}, "uploader_nonce": 0, "size_view": "Both", "sch_stat": "Median", "custom_colors": {},
    "fig_opts": {},
}
ss = st.session_state
for _k, _v in DEFAULTS.items():
    if _k not in ss:
        ss[_k] = copy.deepcopy(_v)


# ------------------------------------------------------------------ small helpers
def goto(i):
    ss["stage"] = STAGES[i]


def reset_all():
    nonce = ss.get("uploader_nonce", 0) + 1
    for k in list(ss.keys()):
        del ss[k]
    for k, v in DEFAULTS.items():
        ss[k] = copy.deepcopy(v)
    ss["uploader_nonce"] = nonce


def wavelengths():
    rk = ss.setup["radiation"]
    if RADIATION.get(rk) is None:
        return ss.setup["wl_custom"], ss.setup["wl_custom"], ss.setup["wl2_custom"]
    return RADIATION[rk]


def active_files():
    fl = [f for f in ss.files if f.get("include", True) and f.get("x") is not None]
    if ss.setup.get("sort") and fl and all(f.get("series") is not None for f in fl):
        fl = sorted(fl, key=lambda f: f["series"])
    return fl


def invalidate(level):
    """level 'proc' → processing, peaks and results; 'results' → results and tracking only."""
    if level == "proc":
        ss.proc, ss.proc_sig, ss.peaks = {}, None, {}
        ss.peaks_ver += 1
    ss.results, ss.results_ver, ss.results_stamp = {}, None, None
    ss.track, ss.exports = None, None
    ss.figcache = {}


def scheme_colors(labels):
    sch = ss.style.get("scheme", "Distinct")
    n_ = max(len(labels) - 1, 1)
    out = {}
    for i, lab in enumerate(labels):
        if sch == "All black":
            out[lab] = "#000000"
        elif sch.startswith("Gradient"):
            out[lab] = matplotlib.colors.to_hex(plt.get_cmap("Blues")(0.95 - 0.6 * i / n_))
        elif sch == "Viridis":
            out[lab] = matplotlib.colors.to_hex(plt.get_cmap("viridis")(0.9 * i / n_))
        else:
            out[lab] = DEFAULT_COLORS[i % len(DEFAULT_COLORS)]
    return out


def clamp(v, lo, hi):
    return float(min(max(v, lo), hi))


def cif_data(wl, lo, hi):
    if not ss.cif:
        return None, None, None
    try:
        info, refs = reference_from_cif(ss.cif[1], wl, max(lo - 2, 1.0), min(hi + 2, 175.0), 0.5)
        disp = info.get("formula") or ss.cif[0].rsplit(".", 1)[0]
        if info.get("sg"):
            disp = f"{disp} ({info['sg']})"
        info["display"] = disp
        return info, refs, None
    except Exception as exc:  # noqa: BLE001
        return None, None, f"CIF could not be read: {exc}"


def proc_options():
    lam_used, lam1, lam2 = wavelengths()
    p = ss.pre
    return {"xmin": ss.setup["tth_start"], "xmax": ss.setup["tth_end"], "kalpha2": p["kalpha2"], "lam1": lam1,
            "lam2": lam2, "k2ratio": p["k2ratio"], "smooth": p["smooth"], "sg_window": p["sg_window"],
            "sg_order": p["sg_order"], "bg_method": p["bg_method"], "snip_width": p["snip_width"],
            "als_lam": p["als_lam"], "als_p": p["als_p"], "poly_deg": p["poly_deg"], "const_pct": p["const_pct"]}


def get_proc(f):
    """Processed (smoothed / background-subtracted) data for a file, recomputed only when settings change."""
    opt = proc_options()
    sig = repr(sorted(opt.items()))
    if ss.proc_sig != sig:
        ss.proc, ss.proc_sig = {}, sig
    if f["uid"] not in ss.proc:
        ss.proc[f["uid"]] = process_pattern(f["x"], f["y"], opt)
    return ss.proc[f["uid"]]


def peak_table(pos, proc, wl, hkl=None, use=None, note=None, refI=None, phase=None):
    pos = np.asarray(pos, float)
    n = len(pos)
    inten = np.interp(pos, proc["x"], proc["y_corr"]) if n else np.array([])
    with np.errstate(all="ignore"):
        d = wl / (2 * np.sin(np.radians(pos / 2))) if n else np.array([])
    df = pd.DataFrame({"Use": [True] * n if use is None else list(use), "2θ (°)": np.round(pos, 4),
                       "Intensity": np.round(inten, 1), "d (Å)": np.round(d, 5)})
    for j, c in enumerate("hkl"):
        df[c] = pd.array([None if hkl is None or hkl[i] is None else hkl[i][j] for i in range(n)], dtype="Int64")
    df["Phase"] = [""] * n if phase is None else ["" if p_ is None else str(p_) for p_ in phase]
    df["Ref I (%)"] = np.nan if refI is None else np.asarray(refI, float)
    df["Note"] = [""] * n if note is None else list(note)
    return df


def clean_peak_table(ed, proc, wl, snap):
    ed = ed.copy()
    ed = ed[pd.to_numeric(ed["2θ (°)"], errors="coerce").notna()]
    ed["2θ (°)"] = ed["2θ (°)"].astype(float)
    ed = ed[(ed["2θ (°)"] > proc["x"][0]) & (ed["2θ (°)"] < proc["x"][-1])]
    if snap and len(ed):
        ed["2θ (°)"] = [refine_position(proc["x"], proc["y_smooth"] - proc["bg"], t, 0.15) for t in ed["2θ (°)"]]
    ed = ed.sort_values("2θ (°)")
    keep, last = [], -1e9
    for i, t in zip(ed.index, ed["2θ (°)"]):
        if t - last > 0.02:
            keep.append(i)
            last = t
    ed = ed.loc[keep]
    hkl = [None if pd.isna(r["h"]) or pd.isna(r["k"]) or pd.isna(r["l"]) else (int(r["h"]), int(r["k"]), int(r["l"]))
           for _, r in ed.iterrows()]
    use = [bool(u) if pd.notna(u) else True for u in ed["Use"]]
    note = ["" if pd.isna(v) else str(v) for v in ed.get("Note", [""] * len(ed))]
    refI = ed["Ref I (%)"].to_numpy(float) if "Ref I (%)" in ed else None
    phase = ["" if pd.isna(v) else str(v) for v in ed["Phase"]] if "Phase" in ed else None
    return peak_table(ed["2θ (°)"].to_numpy(float), proc, wl, hkl, use, note, refI, phase)


def show_altair(chart):
    try:
        st.altair_chart(chart, width="stretch", theme=None)
    except TypeError:
        st.altair_chart(chart, use_container_width=True, theme=None)


def alt_config(ch, height=360):
    return (ch.properties(height=height, background="white")
            .configure_axis(grid=False, domainColor="#000", tickColor="#000", labelColor="#000",
                            titleColor="#000", labelFontSize=12, titleFontSize=13, titleFontWeight="normal")
            .configure_view(stroke="#000", strokeWidth=1)
            .configure_legend(labelColor="#000", titleColor="#000", labelFontSize=12))


def load_one(name, raw, uid):
    ov = ss.parse_override.get(name)
    try:
        x, y, meta = load_pattern(name, raw, ov)
        return {"uid": uid, "name": name, "raw": raw, "x": x, "y": y, "meta": meta, "err": None}
    except Exception as exc:  # noqa: BLE001
        return {"uid": uid, "name": name, "raw": raw, "x": None, "y": None, "meta": {}, "err": str(exc)}


def apply_sample_defaults(f, old=None):
    old = old or {}
    stem = f["name"].rsplit(".", 1)[0]
    f.setdefault("include", old.get("include", True))
    f.setdefault("label", old.get("label", stem))
    f.setdefault("series", old.get("series", series_number(f["name"])))
    f.setdefault("formula", old.get("formula", ""))
    f.setdefault("M", old.get("M"))
    f.setdefault("Z", old.get("Z"))
    resolve_mass(f)


def resolve_mass(f):
    """Molar mass used: user value > formula > CIF formula weight."""
    f["M_used"], f["M_source"] = None, "—"
    # priority: a formula is given → its molar mass; otherwise the manually entered value; otherwise the CIF
    if f.get("formula"):
        try:
            f["M_used"], f["M_source"] = molar_mass_from_formula(f["formula"]), "from formula"
            return
        except ValueError as exc:
            f["M_source"] = f"formula not recognised ({exc})"
    if f.get("M") and f["M"] > 0:
        f["M_used"], f["M_source"] = float(f["M"]), "entered manually"
        return
    if ss.cif:
        try:
            m_ = _cif_num(read_cif(ss.cif[1]).get("M"))
            if m_:
                f["M_used"], f["M_source"] = m_, "from CIF"
        except Exception:  # noqa: BLE001
            pass


def z_used(f):
    if f.get("Z") and f["Z"] > 0:
        return float(f["Z"])
    if ss.cif:
        try:
            z_ = _cif_num(read_cif(ss.cif[1]).get("Z"))
            if z_:
                return z_
        except Exception:  # noqa: BLE001
            pass
    return 1.0


# ------------------------------------------------------------------ previews (fixed standard style, no controls)
PREVIEW_STYLE = {"font": "Times New Roman", "fs": 11, "fs_label": 12, "bold_labels": False, "w": 6.4, "h": 4.0,
                 "axis_lw": 1.0, "tick_dir": "in", "tick_len": 4.0, "minor": True, "mirror": True,
                 "scheme": "Distinct"}
SCH_COLS = ["D Scherrer mean (nm)", "D Scherrer SD (nm)", "D Scherrer median (nm)", "D Scherrer IQR/2 (nm)",
            "ε mean (Stokes–Wilson)", "δ from mean D (×10¹⁵ m⁻²)"]
WH_COLS = ["D W–H (nm)", "σ D W–H (nm)", "ε W–H", "σ ε W–H", "R² W–H"]
SIZE_VIEWS = ["Scherrer", "Williamson–Hall", "Both"]


def preview(key, sig, builder, caption=None, dpi=100):
    """Standard, non-editable preview image (cached; no design options, no downloads)."""
    full = hashlib.md5(repr((sig, imp_sig())).encode()).hexdigest()
    c = ss.figcache.get("pv_" + key)
    if not c or c["sig"] != full:
        try:
            fig = builder(PREVIEW_STYLE)
        except Exception as exc:  # noqa: BLE001
            st.info(f"Preview not available: {exc}")
            return
        c = {"sig": full, "png": fig_to_bytes(fig, "PNG", dpi)}
        plt.close(fig)
        ss.figcache["pv_" + key] = c
    st.image(c["png"], caption=caption)


def size_view_widget(key):
    """Choose which crystallite-size method is shown in tables and graphs (shared across stages)."""
    c1, c2 = st.columns([2, 1])
    v = c1.radio("Crystallite size shown", SIZE_VIEWS, index=SIZE_VIEWS.index(ss.size_view), horizontal=True,
                 key=f"{key}_view", help="Applies to the summary tables and to every size graph.")
    stt = c2.radio("Scherrer value", ["Median", "Mean"], index=["Median", "Mean"].index(ss.sch_stat), horizontal=True,
                   key=f"{key}_stat", disabled=v == "Williamson–Hall")
    ss.size_view, ss.sch_stat = v, stt
    return v


def filter_size(df, view):
    drop = (WH_COLS if view == "Scherrer" else []) + (SCH_COLS if view == "Williamson–Hall" else [])
    return df[[c for c in df.columns if c not in drop]]


def fmt_df(df, nd="{:.5g}"):
    df = relabel_imp(df)
    return df.style.format({c: nd for c in df.columns if df[c].dtype.kind == "f"}, na_rep="—")


def sample_colors(labels):
    cols = scheme_colors(labels)
    if ss.style.get("scheme") == "Custom":
        cols.update({k: v for k, v in ss.get("custom_colors", {}).items() if k in cols})
    return cols


def series_axis(samples, mode=None):
    slab = ss.setup["series_label"] or "Series value"
    have = len(samples) > 1 and all(f.get("series") is not None for f in samples)
    if mode is None:
        mode = slab if have else "Sample order"
    if mode != "Sample order" and have:
        return np.array([f["series"] for f in samples], float), slab
    return None, "Sample"


# ------------------------------------------------------------------ interactive data chart (Stage 1–3 previews)
_X = alt.X("tth:Q", title="2θ (degrees)", scale=alt.Scale(zero=False))


def peak_chart(P, tbl, view, height=360):
    """XRD curve(s) with peak markers. Lines and markers use separate colour scales (fixes the missing-curve bug)."""
    dec = max(1, len(P["x"]) // 4000)
    xs = P["x"][::dec]
    if view.startswith("Background"):
        cur = pd.DataFrame({"tth": xs, "I": P["y_corr"][::dec], "Curve": "Background-subtracted"})
        dom, rng_, dash = ["Background-subtracted"], ["#000000"], [[1, 0]]
        ycol = P["y_corr"]
    else:
        cur = pd.concat([pd.DataFrame({"tth": xs, "I": P["y_raw"][::dec], "Curve": "Raw data"}),
                         pd.DataFrame({"tth": xs, "I": P["y_smooth"][::dec], "Curve": "Smoothed"}),
                         pd.DataFrame({"tth": xs, "I": P["bg"][::dec], "Curve": "Background"})])
        dom, rng_, dash = ["Raw data", "Smoothed", "Background"], ["#9AA5B1", "#000000", "#C0392B"], [[1, 0], [1, 0], [5, 3]]
        ycol = P["y_smooth"]
    y_lo, y_hi = float(cur["I"].min()), float(cur["I"].max())
    span_ = (y_hi - min(y_lo, 0.0)) or 1.0
    head = HKL_HEADROOM + (0.08 if tbl is not None and len(tbl) else 0.0)  # room for markers + (hkl) text
    yscale = alt.Scale(domain=[min(y_lo, 0.0) - 0.02 * span_, y_hi + head * span_], nice=False, zero=False)
    line = alt.Chart(cur).mark_line(strokeWidth=1.1).encode(
        x=_X, y=alt.Y("I:Q", title="Intensity (counts)", scale=yscale),
        color=alt.Color("Curve:N", scale=alt.Scale(domain=dom, range=rng_), legend=alt.Legend(orient="top-right", title=None)),
        strokeDash=alt.StrokeDash("Curve:N", scale=alt.Scale(domain=dom, range=dash), legend=None),
        tooltip=[alt.Tooltip("Curve:N"), alt.Tooltip("tth:Q", title="2θ", format=".3f"), alt.Tooltip("I:Q", format=".0f")])
    layers = [line]
    if tbl is not None and len(tbl):
        pk = tbl.copy()
        pk["tth"] = pk["2θ (°)"]
        pk["I"] = np.interp(pk["tth"], P["x"], ycol)
        phc = pk["Phase"].fillna("").astype(str) if "Phase" in pk else pd.Series([""] * len(pk), index=pk.index)
        pk["ph"] = [imp_label() if p_ == IMPURITY else (p_ if p_ else "Not assigned") for p_ in phc]
        pk["lab"] = ["*" if p_ == IMPURITY else (
            hkl_text((int(r.h), int(r.k), int(r.l))) if pd.notna(r.h) and pd.notna(r.k) and pd.notna(r.l)
            else str(i + 1)) for i, (r, p_) in enumerate(zip(pk.itertuples(), phc))]
        used = pk[pk["Use"].astype(bool)]
        unused = pk[~pk["Use"].astype(bool)]
        tip = [alt.Tooltip("lab:N", title="Peak"), alt.Tooltip("ph:N", title="Phase"),
               alt.Tooltip("tth:Q", title="2θ", format=".3f"), alt.Tooltip("I:Q", format=".0f")]
        names = [ph["name"] for ph in ss.get("phases", [])]
        dom = ["Not assigned"] + names + ([imp_label()] if imp_label() not in names else [])
        rng = ["#1F4E9C"] + [PHASE_COLORS[i % len(PHASE_COLORS)] for i in range(len(names))] + \
            (["#7F8C8D"] if imp_label() not in names else [])
        cscale = alt.Scale(domain=dom, range=rng)
        show_leg = len(set(used["ph"])) > 1
        if len(used):
            layers.append(alt.Chart(used).mark_point(shape="triangle-down", size=70, filled=True, yOffset=-8).encode(
                x="tth:Q", y=alt.Y("I:Q", scale=yscale), tooltip=tip,
                color=alt.Color("ph:N", scale=cscale, legend=alt.Legend(title=None, orient="top-left") if show_leg
                                else None)))
            layers.append(alt.Chart(used).mark_text(dy=-22, fontSize=11, fontWeight="bold").encode(
                x="tth:Q", y=alt.Y("I:Q", scale=yscale), text="lab:N",
                color=alt.Color("ph:N", scale=cscale, legend=None)))
        if len(unused):
            layers.append(alt.Chart(unused).mark_point(shape="triangle-down", size=60, filled=True, color="#AAAAAA",
                                                       yOffset=-8).encode(x="tth:Q", y=alt.Y("I:Q", scale=yscale), tooltip=tip))
    ch = alt.layer(*layers).resolve_scale(color="independent", strokeDash="independent")
    show_altair(alt_config(ch.interactive(bind_y=False), height))


def series_overview_chart(samples, height=420):
    """All samples stacked (normalised, background-subtracted) with their used peaks marked."""
    frames, marks = [], []
    for k, f in enumerate(samples):
        P = get_proc(f)
        dec = max(1, len(P["x"]) // 3000)
        mx = float(np.max(P["y_corr"])) or 1.0
        frames.append(pd.DataFrame({"tth": P["x"][::dec], "I": P["y_corr"][::dec] / mx + 1.1 * k, "Sample": f["label"]}))
        t = ss.peaks.get(f["uid"])
        if t is not None and len(t):
            t = t[t["Use"].astype(bool)]
            marks.append(pd.DataFrame({"tth": t["2θ (°)"], "I": np.interp(t["2θ (°)"], P["x"], P["y_corr"]) / mx + 1.1 * k,
                                       "Sample": f["label"]}))
    order = [f["label"] for f in samples]
    top_ = 1.1 * (len(samples) - 1) + 1.0 + HKL_HEADROOM
    line = alt.Chart(pd.concat(frames)).mark_line(strokeWidth=1).encode(
        x=_X, y=alt.Y("I:Q", title="Normalised intensity + offset", axis=alt.Axis(labels=False, ticks=False),
                      scale=alt.Scale(domain=[-0.05, top_], nice=False)),
        color=alt.Color("Sample:N", sort=order, legend=alt.Legend(orient="right", title=None)),
        tooltip=[alt.Tooltip("Sample:N"), alt.Tooltip("tth:Q", title="2θ", format=".3f")])
    layers = [line]
    if marks:
        layers.append(alt.Chart(pd.concat(marks)).mark_point(shape="triangle-down", size=45, filled=True,
                                                             color="#000000", yOffset=-6).encode(
            x="tth:Q", y=alt.Y("I:Q", scale=alt.Scale(domain=[-0.05, top_], nice=False)), tooltip=[alt.Tooltip("Sample:N"), alt.Tooltip("tth:Q", title="2θ", format=".3f")]))
    show_altair(alt_config(alt.layer(*layers).resolve_scale(color="independent").interactive(bind_y=False), height))


# ------------------------------------------------------------------ figure builders (used by previews AND Stage 5)
def build_wh_grid(items, style, ncols=2):
    """Panel of individual Williamson–Hall plots, one per sample."""
    n = len(items)
    ncols = max(1, min(ncols, n))
    nrows = math.ceil(n / ncols)
    rc = rc_params(style)
    with plt.rc_context(rc):
        fig, axs = plt.subplots(nrows, ncols, figsize=(style["w"], style["h"] * 0.62 * nrows), squeeze=False)
        for k, it in enumerate(items):
            ax = axs[k // ncols][k % ncols]
            wh = it["wh"]
            xmax = float(np.max(wh["x"])) * 1.08
            ax.plot(wh["x"], wh["y"] * 1e3, ls="none", marker="o", ms=5, mfc="white", mec=it["color"], mew=1.2)
            xx = np.linspace(0, xmax, 30)
            ax.plot(xx, (wh["slope"] * xx + wh["intercept"]) * 1e3, color=it["color"], lw=1.1)
            D = f"{wh['D_nm']:.1f} nm" if np.isfinite(wh["D_nm"]) else "n/a"
            ax.set_title(it["label"], fontsize=style["fs"])
            ax.text(0.04, 0.95, f"D = {D}\nε = {wh['strain']:.2e}", transform=ax.transAxes, va="top",
                    fontsize=style["fs"] - 2)
            ax.set_xlim(0, xmax)
            if k % ncols == 0:
                ax.set_ylabel(r"β cos θ (×10$^{-3}$)")
            if k // ncols == nrows - 1:
                ax.set_xlabel("4 sin θ")
            style_axes(ax, style)
        for k in range(n, nrows * ncols):
            axs[k // ncols][k % ncols].set_visible(False)
        fig.tight_layout()
    fig._xrd_rc = rc
    return fig


def fig_pattern(samples, style, o, colors, cif_pack=None):
    """Single or stacked XRD figure. o = options dict."""
    want = [k for k, on in (("y_raw", o["raw"]), ("y_smooth", o["sm"]), ("y_corr", o["bs"]), ("bg", o["bg"])) if on]
    if not want:
        raise ValueError("no curve selected")
    names = {"y_raw": None, "y_smooth": "smoothed", "y_corr": "background-subtracted", "bg": "background"}
    styles_ = {"y_raw": "-", "y_smooth": "--", "y_corr": "-", "bg": "-."}
    scales, maxes = [], []
    for f in samples:
        P = get_proc(f)
        m = (P["x"] >= o["xr"][0]) & (P["x"] <= o["xr"][1])
        mx = max(float(np.max(P[k][m])) for k in want) if m.any() else 1.0
        mx = mx if mx > 0 else 1.0
        s_ = {"None": 1.0, "Max = 1": 1.0 / mx, "Max = 100": 100.0 / mx}[o["norm"]]
        scales.append(s_)
        maxes.append(mx * s_)
    gmax = max(maxes)
    traces = []
    for pos, (f, s_) in enumerate(zip(samples, scales)):
        P = get_proc(f)
        curves = [{"y": P[k] * s_, "color": colors[f["label"]] if (k == want[0] or len(samples) > 1) else
                   {"y_smooth": "#C0392B", "y_corr": "#1E7B34", "bg": "#7F8C8D", "y_raw": colors[f["label"]]}[k],
                   "lw": o["lw"] * (0.8 if k == "bg" else 1.0), "ls": styles_[k] if len(want) > 1 else "-",
                   "name": None if len(want) == 1 else (names[k] or "raw")} for k in want]
        tr = {"label": f["label"], "x": P["x"], "y": np.max(np.vstack([c["y"] for c in curves]), axis=0),
              "curves": curves, "color": colors[f["label"]], "offset": pos * o.get("off", 0.0) * gmax}
        if o["hkl"] and (o.get("hkl_all", True) or pos == len(samples) - 1):
            fd = ss.results[f["uid"]]["fit_df"]
            tr["peaks"] = phase_peak_labels(fd)
        traces.append(tr)
    PS = {"xlim": o["xr"], "lw": o["lw"], "bg_color": "#7F8C8D", "fit_color": "#1F4E9C", "marker_color": "#1F4E9C",
          "marker_size": 5, "label_pad": 0.02 * gmax, "hkl_fs": o.get("hfs", DEFAULT_HKL_FS), "hkl_rot": o.get("rot", 90),
          "hkl_color": "#000000", "hkl_brackets": True, "legend": o["lmode"] == "Legend", "legend_loc": "upper right",
          "side_labels": o["lmode"] == "Text beside pattern", "label_color_match": True, "side_pos": "Auto",
          "xlabel": "2θ (degrees)", "ylabel": "Intensity (a.u.)", "hide_y": o["hide_y"], "keep_y_ticks": False,
          "ymin_auto": True, "ymin": 0.0, "ref_mode": "Separate panel below" if o.get("ref") and cif_pack else "None",
          "ref_ratio_main": 4.0, "ref_color": "#C0392B", "ref_lw": 1.2,
          "phase_key": phase_key() if o["hkl"] else None}
    return build_main_figure(traces, style, PS, cif_pack)


def phase_names():
    return [ph["name"] for ph in ss.get("phases", [])]


IMP_CHOICES = ["Impurity", "Phase 2", "Unknown", "Skip the impurity"]


def imp_label():
    """Display label of the unindexed peaks (chosen in Stage 2, editable globally in Stage 5)."""
    return (str(ss.get("imp_label") or "").strip()) or IMPURITY


def imp_show():
    """Draw the '*' markers of the unindexed peaks in the figures (Stage 5 toggle)."""
    return bool(ss.get("imp_show", True))


def imp_sig():
    return (imp_label(), imp_show())


def relabel_imp(df):
    """Copy of a table with the internal impurity tag replaced by the current display label
    (Phase values and column names such as 'Impurity peaks')."""
    if df is None or not isinstance(df, pd.DataFrame):
        return df
    lab = imp_label()
    out = df.copy()
    if "Phase" in out.columns:
        m = out["Phase"].astype(str) == IMPURITY
        if m.any():
            out["Phase"] = out["Phase"].astype(object).where(~m, lab)
    if lab != IMPURITY:
        out.columns = [c.replace(IMPURITY, lab) if isinstance(c, str) else c for c in out.columns]
    return out


def phase_key():
    """Colour key drawn in the figure when more than one phase (or impurities) is present."""
    used = set()
    for r in ss.results.values():
        fd = r.get("fit_df")
        if fd is not None and "Phase" in fd:
            used |= set(fd["Phase"].fillna("").astype(str))
    names = phase_names()
    show_imp = IMPURITY in used and imp_show()
    if len([n_ for n_ in names if n_ in used]) <= 1 and not show_imp:
        return None
    key = [(f"{ph['name']}: {ph.get('label') or ph.get('system') or ''}", PHASE_COLORS[i % len(PHASE_COLORS)])
           for i, ph in enumerate(ss.get("phases", [])) if ph["name"] in used]
    if show_imp:
        key.append((f"* {imp_label()}", "#7F8C8D"))
    return key


def phase_peak_labels(fd):
    """Peak labels for figures: phase-coloured (hkl), '*' for impurity peaks."""
    names = phase_names()
    out = []
    for _, r_ in fd.iterrows():
        ph = str(r_.get("Phase", "") or "")
        t = float(r_["2θ (°)"])
        if ph == IMPURITY:
            if imp_show():
                out.append((t, {"label": "*", "color": "#7F8C8D"}))
        elif pd.notna(r_["h"]) and pd.notna(r_["k"]) and pd.notna(r_["l"]):
            hkl = (int(r_["h"]), int(r_["k"]), int(r_["l"]))
            if ph in names and len(names) > 1:
                out.append((t, {"hkl": hkl, "color": PHASE_COLORS[names.index(ph) % len(PHASE_COLORS)]}))
            else:
                out.append((t, hkl))
    return out


def fig_fit(f, zx, style):
    r = ss.results[f["uid"]]
    P = get_proc(f)
    mz = (P["x"] >= zx[0]) & (P["x"] <= zx[1])
    return build_fit_figure(P["x"][mz], r["ydat"][mz], r["env"][mz],
                            [c[mz] if c is not None else None for c in r["comps"]], r["fit_bg"][mz], r["fit_df"],
                            style, title=f["label"])


def wh_items(samples, colors):
    return [{"label": f["label"], "wh": ss.results[f["uid"]]["wh"], "color": colors[f["label"]],
             "marker": MARKERS[i % len(MARKERS)]} for i, f in enumerate(samples)
            if ss.results[f["uid"]].get("wh") is not None]


def size_series(summ, view, stat, ebar=True):
    out = []
    if view in ("Scherrer", "Both"):
        c = "D Scherrer median (nm)" if stat == "Median" else "D Scherrer mean (nm)"
        e = "D Scherrer IQR/2 (nm)" if stat == "Median" else "D Scherrer SD (nm)"
        if c in summ:
            out.append({"y": summ[c].to_numpy(float), "yerr": summ[e].to_numpy(float) if ebar and e in summ else None,
                        "label": f"Scherrer ({stat.lower()})", "color": "#000000", "marker": "o"})
    if view in ("Williamson–Hall", "Both") and "D W–H (nm)" in summ:
        out.append({"y": summ["D W–H (nm)"].to_numpy(float),
                    "yerr": summ["σ D W–H (nm)"].to_numpy(float) if ebar and "σ D W–H (nm)" in summ else None,
                    "label": "Williamson–Hall", "color": "#1F4E9C", "marker": "s"})
    return out


def strain_series(summ, view):
    out = []
    if view in ("Williamson–Hall", "Both") and "ε W–H" in summ:
        out.append({"y": summ["ε W–H"].to_numpy(float) * 1e3,
                    "yerr": summ["σ ε W–H"].to_numpy(float) * 1e3 if "σ ε W–H" in summ else None,
                    "label": "ε (W–H) ×10$^{3}$", "color": "#1F4E9C", "marker": "s"})
    if view in ("Scherrer", "Both") and "ε mean (Stokes–Wilson)" in summ:
        out.append({"y": summ["ε mean (Stokes–Wilson)"].to_numpy(float) * 1e3, "yerr": None,
                    "label": "ε (β/4tanθ) ×10$^{3}$", "color": "#000000", "marker": "o"})
    return out


def lattice_series(summ, cols_):
    mk = ["o", "s", "^", "D", "v"]
    cl = ["#000000", "#1F4E9C", "#1E7B34", "#7D3C98", "#D35400"]
    return [{"y": summ[c].to_numpy(float), "yerr": summ[f"σ {c}"].to_numpy(float) if f"σ {c}" in summ else None,
             "label": c, "color": cl[i % 5], "marker": mk[i % 5]} for i, c in enumerate(cols_)]


def ensure_tracking(samples):
    if len(samples) > 1 and (ss.track is None or ss.track.get("stamp") != ss.results_stamp):
        ss.track = {"df": run_tracking(samples, samples[0]["uid"], 0.5, False), "stamp": ss.results_stamp,
                    "ref": samples[0]["label"], "win": 0.5}
    return ss.track


def major_peak_options():
    tdf = ss.track["df"]
    ref_tab = tdf[tdf["Sample"] == ss.track["ref"]]
    opts = [f"{int(r['Ref peak'])}: {r['(hkl)'] or '—'} @ {r['2θ ref (°)']:.3f}°" for _, r in ref_tab.iterrows()]
    strongest = int(ref_tab["Height"].fillna(0).to_numpy().argmax()) if len(ref_tab) else 0
    return opts, strongest


def peak_rows(tdf, jpk, labels):
    return tdf[tdf["Ref peak"] == jpk].set_index("Sample").reindex(labels)


# ------------------------------------------------------------------ CSS + header (Version JIT1.0.0 visual design)
APP_CSS = """
<style>
@import url('https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700;800&family=JetBrains+Mono:wght@500&display=swap');
:root {
  --xrd-ink: #12203A; --xrd-ink-2: #3B4A63; --xrd-muted: #6B7A90; --xrd-bg: #EEF2F8; --xrd-card: #FFFFFF;
  --xrd-line: rgba(18, 32, 58, .10); --xrd-accent: #2563EB; --xrd-accent-2: #0EA5A4; --xrd-warm: #F59E0B;
  --xrd-shadow: 0 1px 2px rgba(18,32,58,.06), 0 6px 18px rgba(18,32,58,.08);
  --xrd-shadow-hi: 0 2px 4px rgba(18,32,58,.08), 0 14px 32px rgba(18,32,58,.12);
  --xrd-radius: 16px;
}
html, body, [data-testid="stAppViewContainer"], [data-testid="stSidebar"], .stMarkdown, button, input, textarea {
  font-family: 'Inter', 'Segoe UI', system-ui, -apple-system, sans-serif;
}
[data-testid="stAppViewContainer"] {
  background:
    radial-gradient(1200px 520px at 100% -10%, rgba(37,99,235,.08), transparent 60%),
    radial-gradient(900px 480px at -10% 10%, rgba(14,165,164,.07), transparent 55%),
    var(--xrd-bg);
}
[data-testid="stHeader"] { background: transparent; }
.block-container { padding-top: 3.2rem; padding-bottom: 3rem; max-width: 1520px; }
h1, h2, h3, h4, h5 { color: var(--xrd-ink); letter-spacing: -.01em; }
[data-testid="stMarkdownContainer"] h3 { font-weight: 800; }

/* ---------- hero header ---------- */
.xrd-hero { position: relative; overflow: hidden; border-radius: 22px; padding: 26px 30px 22px; margin: 0 0 18px;
  color: #fff; box-shadow: var(--xrd-shadow-hi);
  background: linear-gradient(120deg, #0B1B3A 0%, #12306B 38%, #1D4ED8 70%, #0EA5A4 100%); }
.xrd-hero::after { content: ""; position: absolute; inset: 0; pointer-events: none;
  background: radial-gradient(600px 220px at 85% 0%, rgba(255,255,255,.18), transparent 70%); }
.xrd-hero-row { position: relative; z-index: 1; display: flex; align-items: center; gap: 22px; flex-wrap: wrap; }
.xrd-hero-icon { flex: 0 0 auto; width: 64px; height: 64px; border-radius: 16px; display: grid; place-items: center;
  background: rgba(255,255,255,.12); border: 1px solid rgba(255,255,255,.25); backdrop-filter: blur(4px); }
.xrd-hero p.xrd-hero-title { font-size: 2.1rem !important; font-weight: 800; letter-spacing: -.02em; line-height: 1.15;
  margin: 0 !important; color: #fff; }
.xrd-hero-title .ver { font-weight: 600; opacity: .92; }
.xrd-hero .xrd-hero-sub { margin-top: 6px; font-size: 1rem; opacity: .88; }
.xrd-hero-meta { margin-left: auto; text-align: right; font-size: .86rem; opacity: .92; line-height: 1.5; }
.xrd-chip { display: inline-block; padding: 3px 12px; border-radius: 999px; font-weight: 700; font-size: .80rem;
  letter-spacing: .02em; background: rgba(255,255,255,.16); border: 1px solid rgba(255,255,255,.35); color: #fff; }
.xrd-hero-flow { position: relative; z-index: 1; margin-top: 14px; display: flex; gap: 8px; flex-wrap: wrap; }
.xrd-hero-flow span { font-size: .78rem; padding: 4px 10px; border-radius: 999px; background: rgba(255,255,255,.10);
  border: 1px solid rgba(255,255,255,.22); }
.xrd-badge { display: inline-block; padding: 2px 10px; border-radius: 999px; font-weight: 700; font-size: .78rem;
  color: #fff; background: linear-gradient(90deg, var(--xrd-accent), var(--xrd-accent-2)); }
.xrd-pill { display: inline-block; padding: 2px 10px; border-radius: 999px; font-weight: 700; font-size: .74rem;
  color: #fff; letter-spacing: .04em; vertical-align: middle; }
.xrd-attrib { font-size: .80rem; color: var(--xrd-muted); margin: .2rem 0 .8rem; line-height: 1.5; }
.xrd-statusline { font-size: .86rem; color: var(--xrd-ink-2); background: var(--xrd-card); border: 1px solid var(--xrd-line);
  border-radius: 12px; padding: 9px 14px; margin-top: 1.75rem; box-shadow: var(--xrd-shadow); }
.xrd-footer { margin-top: 2.4rem; padding: 14px 0 4px; border-top: 1px solid var(--xrd-line); font-size: .80rem;
  color: var(--xrd-muted); text-align: center; }

/* ---------- elevated cards ---------- */
[data-testid="stForm"], [data-testid="stExpander"] details, [class*="st-key-card_"],
[data-testid="stDataFrame"], [data-testid="stVegaLiteChart"], [data-testid="stArrowVegaLiteChart"],
[data-testid="stImage"], [data-testid="stMetric"] {
  background: var(--xrd-card); border: 1px solid var(--xrd-line) !important; border-radius: var(--xrd-radius) !important;
  box-shadow: var(--xrd-shadow); }
[data-testid="stForm"], [class*="st-key-card_"] { padding: 18px 20px !important; }
[data-testid="stForm"]:hover, [class*="st-key-card_"]:hover { box-shadow: var(--xrd-shadow-hi); transition: box-shadow .2s; }
[data-testid="stExpander"] details { overflow: hidden; }
[data-testid="stExpander"] details summary { padding: 12px 16px; }
[data-testid="stExpander"] details summary p { font-weight: 650; color: var(--xrd-ink); }
[data-testid="stImage"] { padding: 10px; }
[data-testid="stImage"] img { border-radius: 10px; }
[data-testid="stVegaLiteChart"], [data-testid="stArrowVegaLiteChart"] { padding: 10px 6px 4px; }
[data-testid="stDataFrame"] { padding: 4px; overflow: hidden; }
[data-testid="stMetric"] { padding: 12px 16px; }
[data-testid="stMetricValue"] { font-size: 1.2rem; font-weight: 700; color: var(--xrd-ink); }
[data-testid="stAlert"] { border-radius: 14px; box-shadow: var(--xrd-shadow); }

/* ---------- navigation: stage pills and sub-step pills ---------- */
.st-key-stage_nav div[role="radiogroup"], .st-key-substep_nav div[role="radiogroup"] {
  gap: 8px; flex-wrap: wrap; background: var(--xrd-card); border: 1px solid var(--xrd-line); border-radius: 999px;
  padding: 6px; box-shadow: var(--xrd-shadow); width: fit-content; }
.st-key-stage_nav div[role="radiogroup"] label, .st-key-substep_nav div[role="radiogroup"] label {
  margin: 0 !important; padding: 7px 16px; border-radius: 999px; cursor: pointer; transition: all .15s; }
.st-key-stage_nav label[data-testid="stRadioOption"] > div > div:first-child:not([data-testid]),
.st-key-substep_nav label[data-testid="stRadioOption"] > div > div:first-child:not([data-testid]) { display: none; }
.st-key-stage_nav div[role="radiogroup"] label:hover, .st-key-substep_nav div[role="radiogroup"] label:hover {
  background: rgba(37,99,235,.08); }
.st-key-stage_nav div[role="radiogroup"] label:has(input:checked),
.st-key-substep_nav div[role="radiogroup"] label:has(input:checked) {
  background: linear-gradient(90deg, var(--xrd-accent), var(--xrd-accent-2)); box-shadow: 0 4px 12px rgba(37,99,235,.30); }
.st-key-stage_nav div[role="radiogroup"] label:has(input:checked) p,
.st-key-substep_nav div[role="radiogroup"] label:has(input:checked) p { color: #fff !important; font-weight: 700; }
.st-key-stage_nav p, .st-key-substep_nav p { font-weight: 600; font-size: .92rem; color: var(--xrd-ink-2); }
.st-key-substep_nav div[role="radiogroup"] { border-radius: 14px; }

/* ---------- progressive accordion ---------- */
.acc-active { font-size: 1.25rem; font-weight: 800; color: var(--xrd-ink); margin: 0 0 10px; letter-spacing: -.01em; }
.acc-done { display: block; color: var(--xrd-ink-2); }
.acc-done b { color: #0F7B4F; font-size: 1.0rem; }
.acc-tick { display: inline-grid; place-items: center; width: 22px; height: 22px; border-radius: 999px; margin-right: 8px;
  background: #0F7B4F; color: #fff; font-size: .78rem; font-weight: 800; }
.acc-sum { font-size: .86rem; color: var(--xrd-muted); margin: 4px 0 0 30px; }
.acc-locked { margin: 8px 0; padding: 12px 18px; border-radius: 14px; border: 1px dashed rgba(18,32,58,.18);
  color: #94A3B8; font-weight: 650; background: rgba(255,255,255,.55); }
.acc-locked span { font-weight: 500; font-size: .85rem; }
[class*="st-key-card_accd_"] { padding: 10px 16px !important; background: #F7FBF9 !important; }
[class*="st-key-card_acca_"] { border: 1.5px solid rgba(37,99,235,.35) !important; }
[class*="st-key-card_acca_"] [class*="st-key-card_acca_"] { border-color: rgba(14,165,164,.45) !important; }

/* ---------- wizard breadcrumbs (display only) ---------- */
.xrd-bc { display: flex; flex-wrap: wrap; align-items: center; gap: 6px; margin: 2px 0 14px; padding: 8px 10px;
  background: var(--xrd-card); border: 1px solid var(--xrd-line); border-radius: 999px; box-shadow: var(--xrd-shadow);
  width: fit-content; user-select: none; }
.xrd-bc.small { border-radius: 14px; margin-top: 4px; }
.xrd-bc .bc-item { display: inline-flex; align-items: center; gap: 6px; padding: 6px 12px; border-radius: 999px;
  font-size: .88rem; white-space: nowrap; font-weight: 600; color: #94A3B8; cursor: default; }
.xrd-bc .bc-ico { font-size: .80rem; }
.xrd-bc .bc-item.done { color: #0F7B4F; background: rgba(16,185,129,.10); }
.xrd-bc .bc-item.cur { color: #fff; background: linear-gradient(90deg, var(--xrd-accent), var(--xrd-accent-2));
  box-shadow: 0 4px 12px rgba(37,99,235,.30); }
.xrd-bc .bc-sep { color: #CBD5E1; font-weight: 700; }
.xrd-lockhint { font-size: .86rem; color: #9A3412; background: #FFF7ED; border: 1px solid #FED7AA; border-radius: 12px;
  padding: 8px 12px; margin-top: 2px; }

/* ---------- buttons, tabs, inputs ---------- */
.stButton button, .stDownloadButton button, [data-testid="stFormSubmitButton"] button {
  border-radius: 12px; font-weight: 650; border: 1px solid var(--xrd-line); transition: transform .08s, box-shadow .15s; }
.stButton button:hover, .stDownloadButton button:hover, [data-testid="stFormSubmitButton"] button:hover {
  transform: translateY(-1px); box-shadow: var(--xrd-shadow); }
button[kind="primary"], button[kind="primaryFormSubmit"], [data-testid="stBaseButton-primary"],
[data-testid="stBaseButton-primaryFormSubmit"] {
  background: linear-gradient(90deg, var(--xrd-accent), var(--xrd-accent-2)) !important; color: #fff !important;
  border: none !important; box-shadow: 0 4px 14px rgba(37,99,235,.28); }
[data-baseweb="tab-list"] { gap: 6px; background: var(--xrd-card); padding: 6px; border-radius: 14px;
  border: 1px solid var(--xrd-line); box-shadow: var(--xrd-shadow); width: fit-content; }
[data-baseweb="tab"] { border-radius: 10px; padding: 6px 14px !important; }
[data-baseweb="tab"][aria-selected="true"] { background: rgba(37,99,235,.10); }
[data-baseweb="tab-highlight"], [data-baseweb="tab-border"] { display: none; }
[data-baseweb="input"], [data-baseweb="select"] > div, [data-baseweb="textarea"] { border-radius: 10px !important; }

/* ---------- sidebar ---------- */
[data-testid="stSidebar"] { background: linear-gradient(180deg, #FFFFFF 0%, #F3F6FB 100%);
  border-right: 1px solid var(--xrd-line); }
[data-testid="stSidebar"] h3 { font-weight: 800; }
[data-testid="stFileUploaderDropzone"] { border-radius: 14px; }
[data-testid="stDialog"] [role="dialog"] { border-radius: 20px; }
button:disabled, button[disabled] { opacity: .42 !important; filter: grayscale(.85); cursor: not-allowed !important;
  box-shadow: none !important; transform: none !important; }

/* ---------- action buttons (JIT1.0.0 final): the next action is always the most prominent element ---------- */
.stButton button, [data-testid="stFormSubmitButton"] button, .stDownloadButton button {
  min-height: 2.65rem; padding: .45rem 1.1rem; font-size: .95rem; letter-spacing: .01em; }
button[kind="primary"], button[kind="primaryFormSubmit"], [data-testid="stBaseButton-primary"],
[data-testid="stBaseButton-primaryFormSubmit"] {
  min-height: 3rem !important; font-size: 1.02rem !important; font-weight: 750 !important; letter-spacing: .015em;
  border-radius: 14px !important; box-shadow: 0 6px 18px rgba(37,99,235,.35), inset 0 -2px 0 rgba(0,0,0,.12) !important; }
button[kind="primary"]:hover, button[kind="primaryFormSubmit"]:hover, [data-testid="stBaseButton-primary"]:hover,
[data-testid="stBaseButton-primaryFormSubmit"]:hover { filter: brightness(1.08); transform: translateY(-2px);
  box-shadow: 0 10px 24px rgba(37,99,235,.42) !important; }
@keyframes xrd-pulse { 0% { box-shadow: 0 0 0 0 rgba(37,99,235,.45), 0 6px 18px rgba(37,99,235,.35); }
  70% { box-shadow: 0 0 0 12px rgba(37,99,235,0), 0 6px 18px rgba(37,99,235,.35); }
  100% { box-shadow: 0 0 0 0 rgba(37,99,235,0), 0 6px 18px rgba(37,99,235,.35); } }
[class*="st-key-card_acca_"] .stButton button[kind="primary"]:not(:disabled),
[class*="st-key-card_acca_"] [data-testid="stBaseButton-primary"]:not(:disabled) { animation: xrd-pulse 2.4s infinite; }
/* Edit / Jump back: clearly a secondary, outlined action on every collapsed step */
[class*="st-key-accedit_"] button { background: #FFFFFF !important; color: var(--xrd-accent) !important;
  border: 1.6px solid var(--xrd-accent) !important; font-weight: 700 !important; border-radius: 999px !important; }
[class*="st-key-accedit_"] button:hover { background: rgba(37,99,235,.08) !important; }
/* destructive actions (remove a phase) */
[class*="st-key-s22_rm_"] button, [class*="st-key-s23_rm_"] button { background: #FFFFFF !important;
  color: #B42318 !important; border: 1.5px solid #F04438 !important; font-weight: 650 !important; }
/* downloads */
.stDownloadButton button { border: 1.5px solid var(--xrd-accent-2) !important; color: #0B6E6D !important;
  font-weight: 700 !important; }
.stDownloadButton button[kind="primary"], .stDownloadButton [data-testid="stBaseButton-primary"] { color: #fff !important; }
/* symmetry taken over from a CIF / structure type */
.xrd-locked-sym { font-size: .92rem; color: #0F3D2E; background: #ECFDF3; border: 1px solid #ABEFC6; border-radius: 12px;
  padding: 8px 12px; margin: 6px 0 10px; }
.xrd-locked-sym span { color: #4B6B5C; font-size: .82rem; }
/* progress tracker (non-clickable) */
.xrd-bc { position: sticky; top: 3.1rem; z-index: 50; }
</style>
"""

def _hero_background_svg(width=1400, height=240):
    """Background art for the header: a scientific grid with a simulated powder diffractogram and Bragg ticks."""
    xs = np.linspace(0, width, 700)
    peaks = [(0.12, 0.30, 7), (0.19, 0.55, 6), (0.27, 0.95, 5), (0.33, 0.42, 6), (0.41, 0.25, 7),
             (0.47, 0.62, 6), (0.55, 0.30, 7), (0.61, 0.80, 6), (0.70, 0.36, 8), (0.78, 0.48, 7),
             (0.86, 0.22, 9), (0.93, 0.34, 9)]
    base = height * (0.86 - 0.10 * np.exp(-xs / (0.35 * width)))
    y = base.copy()
    for c, h, w in peaks:
        y -= h * height * 0.62 / (1 + ((xs - c * width) / w) ** 2)
    rng = np.random.default_rng(7)
    y += rng.normal(0, 1.1, len(xs))
    pts = " ".join(f"{x_:.1f},{y_:.1f}" for x_, y_ in zip(xs, y))
    grid = "".join(f'<line x1="{gx}" y1="0" x2="{gx}" y2="{height}" stroke="white" stroke-opacity="'
                   f'{0.16 if gx % 100 == 0 else 0.07}" stroke-width="1"/>' for gx in range(0, width + 1, 20))
    grid += "".join(f'<line x1="0" y1="{gy}" x2="{width}" y2="{gy}" stroke="white" stroke-opacity="'
                    f'{0.16 if gy % 100 == 0 else 0.07}" stroke-width="1"/>' for gy in range(0, height + 1, 20))
    ticks = "".join(f'<line x1="{c * width:.1f}" y1="{height - 16}" x2="{c * width:.1f}" y2="{height - 4}" '
                    f'stroke="#FDE68A" stroke-opacity=".75" stroke-width="2"/>' for c, _, _ in peaks)
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" '
           f'preserveAspectRatio="none">{grid}'
           f'<defs><linearGradient id="f" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="white" '
           f'stop-opacity=".30"/><stop offset="1" stop-color="white" stop-opacity="0"/></linearGradient></defs>'
           f'<polygon points="0,{height} {pts} {width},{height}" fill="url(#f)"/>'
           f'<polyline points="{pts}" fill="none" stroke="#BAE6FD" stroke-opacity=".60" stroke-width="2.2" '
           f'stroke-linejoin="round"/>{ticks}</svg>')
    import base64
    return "data:image/svg+xml;base64," + base64.b64encode(svg.encode()).decode()


HERO_CSS = f"""<style>
.xrd-hero {{ background-image:
    url("{_hero_background_svg()}"),
    linear-gradient(115deg, #08142D 0%, #12306B 38%, #1D4ED8 70%, #0E9F9E 100%);
  background-size: 100% 100%, cover; background-repeat: no-repeat; min-height: 175px; }}
.xrd-hero::after {{ background: linear-gradient(90deg, rgba(8,20,45,.55) 0%, rgba(8,20,45,.15) 55%, transparent 100%); }}
.xrd-hero p.xrd-hero-title {{ font-size: 2.6rem !important; font-weight: 800 !important; color: #FFFFFF !important;
  letter-spacing: -.015em; text-shadow: 0 2px 6px rgba(0,0,0,.45), 0 0 22px rgba(56,189,248,.35); }}
</style>"""

st.markdown(APP_CSS, unsafe_allow_html=True)
st.markdown(HERO_CSS, unsafe_allow_html=True)
st.markdown(
    f"""<div class="xrd-hero"><div class="xrd-hero-row">
      <div><p class="xrd-hero-title">{APP_NAME}</p>
        <div class="xrd-hero-sub">Automated X-ray diffraction analysis · from raw pattern to lattice, size, strain
        and Rietveld-ready files</div></div>
      <div class="xrd-hero-meta"><span class="xrd-chip">{VERSION_LABEL}</span><br>{ATTRIBUTION}</div>
    </div>
    </div>""", unsafe_allow_html=True)

# ------------------------------------------------------------------ user log (optional, local)
USER_LOG = Path(__file__).resolve().parent / "user_log.csv"


def analyzed_by():
    u = ss.get("user") or {}
    name, inst = (u.get("name") or "").strip(), (u.get("institution") or "").strip()
    if not name and not inst:
        return ""
    return name + (f" ({inst})" if inst and name else inst)


def append_user_log(name, inst):
    """Append one line (timestamp, user, institution, version, files) to user_log.csv next to the app."""
    import csv
    new = not USER_LOG.exists()
    with USER_LOG.open("a", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        if new:
            w.writerow(["timestamp", "user_name", "institution", "app_version", "files"])
        w.writerow([datetime.datetime.now().isoformat(timespec="seconds"), name, inst, VERSION_LABEL,
                    "; ".join(f["name"] for f in ss.files)])


def user_panel():
    with st.expander("👤 User (optional)", expanded=False):
        u = ss.get("user") or {}
        with st.form("user_form"):
            un = st.text_input("User name", u.get("name", ""), placeholder="e.g. A. B. Patil",
                               help="Printed as 'Analyzed by' in the Excel reports and the exported CIF.")
            inst = st.text_input("Institution", u.get("institution", ""),
                                 help="Printed next to the user name in the reports.")
            keep = st.checkbox("Add to the local log file (user_log.csv)", True,
                               help="Appends date/time, name, institution, version and file names to user_log.csv "
                                    "in the folder of app_xrd.py. Nothing is sent anywhere.")
            if st.form_submit_button("Save"):
                ss.user = {"name": un.strip(), "institution": inst.strip()}
                if keep and (un.strip() or inst.strip()):
                    try:
                        append_user_log(un.strip(), inst.strip())
                        ss["user_msg"] = ("ok", f"Logged in {USER_LOG.name}.")
                    except OSError as exc:
                        ss["user_msg"] = ("warn", f"The log file could not be written ({exc}).")
        if analyzed_by():
            st.caption(f"Reports will state: **Analyzed by {analyzed_by()}**")
        m_ = ss.pop("user_msg", None)
        if m_:
            (st.caption if m_[0] == "ok" else st.warning)(m_[1])


# ------------------------------------------------------------------ SIDEBAR (always rendered → uploads persist)
with st.sidebar:
    st.markdown(f"### {APP_NAME}")
    st.markdown(f'<div class="xrd-attrib"><span class="xrd-badge">{VERSION_LABEL}</span><br>{ATTRIBUTION}</div>',
                unsafe_allow_html=True)
    st.markdown("#### Data files")
    ups = st.file_uploader(
        "XRD pattern(s) — one file or a whole series", accept_multiple_files=True,
        key=f"uploads_{ss.uploader_nonce}",
        type=["xy", "txt", "csv", "dat", "xye", "asc", "xrdml", "raw", "ras", "udf", "uxd", "prn"],
        help="Text files (.xy .txt .csv .asc .dat .udf …) with any header are read automatically; "
             "PANalytical .xrdml, Rigaku .ras / binary .raw are also supported.")
    cif_up = st.file_uploader("Reference structure (.cif, optional)", type=["cif"], key=f"cif_{ss.uploader_nonce}")
    status_slot = st.container()

    with st.expander("About", expanded=False):
        st.markdown(
            f"**{APP_NAME}**  \n"
            f"**{VERSION_LABEL}** · {ATTRIBUTION}\n\n"
            f"**Developer:** {DEVELOPER}  \n"
            f"**Affiliation:** {AFFILIATION}  \n"
            f"**Contact:** {CONTACT}\n\n"
            "Open-source materials-informatics module of *MatSci-AutoAnalyzer*.  \n"
            "Units: 2θ in degrees, d and lattice parameters in Å, size in nm.")
    user_panel()

# ------------------------------------------------------------------ sync uploads & CIF
sig_up = tuple((u.name, u.size) for u in (ups or []))
if ups and sig_up != ss.upload_sig:
    old = {f["name"]: f for f in ss.files}
    new = []
    for i, u in enumerate(ups):
        f = load_one(u.name, u.getvalue(), f"{i}:{u.name}")
        apply_sample_defaults(f, old.get(u.name))
        new.append(f)
    ss.files, ss.upload_sig, ss.setup_saved = new, sig_up, False
    good = [f for f in new if f["x"] is not None]
    if good:
        lo = clamp(math.floor(min(float(f["x"].min()) for f in good)), 0.0, 179.0)
        hi = clamp(math.ceil(max(float(f["x"].max()) for f in good)), lo + 1.0, 180.0)
        ss.setup["tth_start"], ss.setup["tth_end"] = lo, hi
        k1 = next((f["meta"].get("Kα1 (Å)") for f in good if f["meta"].get("Kα1 (Å)")), None)
        if k1:
            ss.setup["radiation"] = next((k for k, v in RADIATION.items() if v and abs(v[0] - k1) < 2e-4),
                                         ss.setup["radiation"])
    invalidate("proc")
elif not ups and ss.upload_sig not in (None, ("demo",)):
    ss.files, ss.upload_sig = [], None
    invalidate("proc")

cif_sig = (cif_up.name, cif_up.size) if cif_up is not None else None
if cif_sig != ss.cif_sig:
    ss.cif_sig = cif_sig
    ss.cif = (cif_up.name, cif_up.getvalue()) if cif_up is not None else None
    for f in ss.files:
        resolve_mass(f)
    if ss.cif:
        try:
            ci = read_cif(ss.cif[1])
            sys_c, sg_c = cif_symmetry(ci)
            ss.sym["system"] = sys_c
            if sg_c:
                ss.sym["space_group"] = sg_c
            ss.sym["trial"] = [float(v) for v in ci["cell"][:6]]
        except Exception:  # noqa: BLE001
            pass
    invalidate("results")

# ------------------------------------------------------------------ stage status + navigator
act_all = active_files()
n_with_peaks = sum(1 for f in act_all if f["uid"] in ss.peaks and len(ss.peaks[f["uid"]]))
res_ok = bool(ss.results) and ss.results_ver == ss.peaks_ver
with status_slot:
    st.markdown("#### Progress")
    st.markdown(
        f"{'✅' if ss.files and ss.setup_saved else ('🟡' if ss.files else '⚪')} ① Data & setup — {len(act_all)} sample(s)  \n"
        f"{'✅' if act_all and n_with_peaks == len(act_all) else ('🟡' if n_with_peaks else '⚪')} ② Peaks — "
        f"{n_with_peaks}/{len(act_all)} validated  \n"
        f"{'✅' if res_ok else ('🟡' if ss.results else '⚪')} ③ Analysis{' (out of date)' if ss.results and not res_ok else ''}  \n"
        f"{'✅' if ss.track is not None else '⚪'} ④ Series & trends  \n"
        f"{'🟢' if res_ok else '⚪'} ⑤ Output & export{' — ready' if res_ok else ''}")



def nav(prev_i=None, next_i=None, next_label=None, next_ok=True, hint=""):
    """The ONLY way to move between the main stages: ← Back and Proceed → (Proceed is locked until the stage is
    complete; the reason is shown next to it)."""
    if next_i is None:
        return
    st.markdown("---")
    c1, c2, c3 = st.columns([0.2, 2.6, 1.5])
    if next_i is not None:
        c3.button(next_label or f"✔ Confirm & continue → {STAGES[next_i]}", on_click=goto, args=(next_i,),
                  type="primary", key=f"nav_next_{next_i}", disabled=not next_ok)
        if not next_ok and hint:
            c2.markdown("<div class='xrd-lockhint'>🔒 " + re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", hint) + "</div>",
                        unsafe_allow_html=True)


# =============================================================================
# STAGE 1 — DATA UPLOAD & SETUP
# =============================================================================
def stage1():
    top1, top2 = st.columns([5, 1])
    top1.caption("Upload one pattern or a whole series in the sidebar, then complete the table and press "
                 "**Save setup**. Nothing is recalculated until you press a button.")
    top2.button("↺ Reset / defaults", on_click=reset_all, help="Clear all files, inputs and results.")
    if not ss.files:
        st.info("No data yet — upload XRD files in the sidebar (a whole concentration series can be selected at once).")
        if st.button("Load a synthetic demo pattern (CeO₂-like)"):
            x, y, meta = make_demo_pattern()
            f = {"uid": "demo", "name": "Demo_CeO2.xy", "raw": b"", "x": x, "y": y, "meta": meta, "err": None}
            apply_sample_defaults(f)
            f["series"] = None
            ss.files, ss.upload_sig = [f], ("demo",)
            ss.setup["tth_start"], ss.setup["tth_end"] = 20.0, 90.0
            invalidate("proc")
            st.rerun()
        return

    bad = [f for f in ss.files if f["err"]]
    for f in bad:
        st.error(f"**{f['name']}** could not be read: {f['err']}")
    with st.expander("File reading options — only if a file is read incorrectly", expanded=bool(bad)):
        with st.form("parse_form"):
            c1, c2, c3 = st.columns([2, 1.6, 1])
            fname = c1.selectbox("File", [f["name"] for f in ss.files], help=TIP['File'])
            mode = c2.radio("Reading mode", ["Auto", "Columns", "Intensity only"], horizontal=True)
            c4, c5, c6, c7 = st.columns(4)
            xcol = c4.number_input("2θ column", 1, 20, 1, help=TIP['2θ column'])
            ycol = c5.number_input("Intensity column", 1, 20, 2, help=TIP['Intensity column'])
            start = c6.number_input("2θ start (intensity-only)", 0.0, 180.0, 10.0, 0.01, help=TIP['2θ start (intensity-only)'])
            stepv = c7.number_input("2θ step (intensity-only)", 0.0001, 2.0, 0.02, 0.001, format="%.4f", help=TIP['2θ step (intensity-only)'])
            if st.form_submit_button("Re-read file"):
                ss.parse_override[fname] = (mode, int(xcol), int(ycol), float(start), float(stepv))
                for i, f in enumerate(ss.files):
                    if f["name"] == fname and f["raw"]:
                        nf = load_one(f["name"], f["raw"], f["uid"])
                        apply_sample_defaults(nf, f)
                        ss.files[i] = nf
                invalidate("proc")
                st.rerun()
        st.caption("Auto mode skips header/metadata lines, finds the 2θ column (monotonic, 0–180°) and the intensity "
                   "column, and for intensity-only files (e.g. Rigaku .asc) builds 2θ from START/STEP in the header.")

    good = [f for f in ss.files if f["x"] is not None]
    if not good:
        return
    dmin = clamp(math.floor(min(float(f["x"].min()) for f in good)), 0.0, 179.0)
    dmax = clamp(math.ceil(max(float(f["x"].max()) for f in good)), dmin + 1.0, 180.0)

    cif_txt = ""
    if ss.cif:
        try:
            ci = read_cif(ss.cif[1])
            cif_txt = (f"Reference CIF **{ss.cif[0]}**: {ci.get('formula', '')} · {ci.get('sg', '')} · "
                       f"M = {ci.get('M', '—')} · Z = {ci.get('Z', '—')}")
        except Exception as exc:  # noqa: BLE001
            cif_txt = f"CIF could not be read: {exc}"
    if cif_txt:
        st.caption(cif_txt)
    if ss.get("s1_msg"):
        st.success(ss.pop("s1_msg"))
    if not onboarding_done():
        c1, c2 = st.columns([3, 1])
        c1.warning("🔒 The analysis is locked until the **set-up window** is completed (symmetry, molar mass, "
                   "wavelength).")
        c2.button("Open the set-up window", type="primary", key="ob_open")

    # ---- symmetry and approximate cell (inputs follow the rules of the chosen crystal system at once)
    with card("sym_s1"):
        st.markdown("**Symmetry & approximate cell** — changing the crystal system resets the cell inputs to its "
                    "rules (e.g. hexagonal: b = a, α = β = 90°, γ = 120°)")
        c1, _ = st.columns([1.4, 2])
        with c1:
            sys_s1 = system_select("s1", "Crystal system")
        if sys_s1 in SYSTEMS:
            cell_editor("s1cell", sys_s1, caption="Approximate values are enough — the cell is refined from the peak "
                                                  "positions in Stage 2 (independent of these starting values).")

    # ---- doping / composition series: one formula with x for the whole series
    with st.expander("Doping / composition series — generate every sample's formula from x", expanded=False):
        st.caption("Write the base formula with x (e.g. CexFe2-xO4, Bi1-xLaxFeO3) and one x value per sample. Each "
                   "sample then gets its own formula and molar mass. Samples are taken in the order shown.")
        order = series_order(good)
        c1, c2 = st.columns([1.2, 1.4])
        base = c1.text_input("Base formula with x", next((f.get("base_formula") for f in good if f.get("base_formula")),
                                                         ""), key="s1_base", placeholder="e.g. CexFe2-xO4",
                             help="Counts follow the element symbol: x, 1-x, 2-x, 0.5x, 12-2x, (1-x) …")
        xs_def = ", ".join(f"{f['series']:g}" for f in order) if all(f.get("series") is not None for f in order) else ""
        xs_txt = c2.text_input(f"x values, comma-separated ({len(order)} needed)", xs_def, key="s1_xs",
                               help="One value per sample, in the order: " + ", ".join(f["name"] for f in order))
        if base.strip():
            try:
                xs = parse_x_list(xs_txt)
                if len(xs) != len(order):
                    raise ValueError(f"{len(xs)} x value(s) for {len(order)} samples")
                rows = series_formulas(base.strip(), xs)
                st.dataframe(pd.DataFrame({"Sample": [f["name"] for f in order], "x": xs,
                                           "Formula": [r_[1] for r_ in rows],
                                           "Molar mass (g/mol)": [round(r_[2], 3) for r_ in rows]}),
                             hide_index=True, use_container_width=True)
                if st.button("Apply these formulas to the samples", type="primary", key="s1_apply_x"):
                    apply_formula_series(good, base.strip(), xs)
                    ss["s1_ver"] = ss.get("s1_ver", 0) + 1
                    invalidate("results")
                    st.rerun()
            except ValueError as exc:
                st.warning(f"⚠️ {exc}")

    with st.form("setup_form"):
        st.markdown("**Samples** — edit labels, series values, formula and molar mass for each file. "
                    "Molar mass rule: **formula given → calculated automatically; no formula → the value you type**.")
        tab = pd.DataFrame({
            "Use": [f["include"] for f in good], "File": [f["name"] for f in good],
            "Sample label": [f["label"] for f in good],
            "Series value": [f["series"] for f in good],
            "Formula": [f.get("formula", "") for f in good],
            "Molar mass (g/mol)": [f.get("M") for f in good],
            "Z": [f.get("Z") for f in good]})
        tab["Series value"] = pd.to_numeric(tab["Series value"], errors="coerce")
        tab["Molar mass (g/mol)"] = pd.to_numeric(tab["Molar mass (g/mol)"], errors="coerce")
        tab["Z"] = pd.to_numeric(tab["Z"], errors="coerce")
        key = "setup_ed_" + hashlib.md5(repr((ss.upload_sig, ss.get("s1_ver", 0), ss.get("onboard_sig"))).encode()).hexdigest()[:8]
        ed = st.data_editor(tab, hide_index=True, disabled=["File"], key=key, column_config={
            "Use": st.column_config.CheckboxColumn("Use", width="small"),
            "Series value": st.column_config.NumberColumn("Series value", format="%.4g",
                                                          help="e.g. concentration x — pre-filled from file names"),
            "Formula": st.column_config.TextColumn("Formula (optional)", help="e.g. Bi0.95Zn0.05FeO3"),
            "Molar mass (g/mol)": st.column_config.NumberColumn(
                "Molar mass (g/mol)", format="%.3f", min_value=0.0,
                help="Type the molar mass of THIS sample. Used only when no formula is given — a formula always "
                     "takes priority (its molar mass is calculated automatically)."),
            "Z": st.column_config.NumberColumn("Z", format="%g", help="Formula units per cell (blank = CIF or 1)")})
        st.markdown("**Measurement & series**")
        c1, c2, c3, c4 = st.columns(4)
        rk = list(RADIATION.keys())
        rad = c1.selectbox("X-ray source", rk, index=rk.index(ss.setup["radiation"]), help=TIP['X-ray source'])
        wlc = c2.number_input("Custom λ (Å)", 0.1, 5.0, float(ss.setup["wl_custom"]), 0.0001, format="%.6f",
                              help="Used only when X-ray source = Custom")
        t0 = c3.number_input("2θ starting angle (°)", 0.0, 180.0,
                             clamp(ss.setup["tth_start"] if ss.setup["tth_start"] is not None else dmin, 0.0, 180.0), 0.5, help=TIP['2θ starting angle (°)'])
        t1 = c4.number_input("2θ ending angle (°)", 0.0, 180.0,
                             clamp(ss.setup["tth_end"] if ss.setup["tth_end"] is not None else dmax, 0.0, 180.0), 0.5, help=TIP['2θ ending angle (°)'])
        c5, c6, c7 = st.columns([1.3, 1.3, 1])
        slab = c5.text_input("Series variable", ss.setup["series_label"], placeholder="e.g. x (Zn), Annealing T (°C)")
        sg_in = c6.text_input("Space group (optional)", ss.sym.get("space_group") or ss.setup["space_group"],
                              placeholder="e.g. R3c, Fm-3m or 161")
        sort = c7.checkbox("Sort by series value", ss.setup["sort"])
        submitted = st.form_submit_button("💾 Save setup", type="primary")
    if submitted:
        if t1 <= t0:
            st.error("2θ ending angle must be larger than the starting angle.")
        else:
            changed = (rad != ss.setup["radiation"] or abs(t0 - (ss.setup["tth_start"] or -1)) > 1e-9
                       or abs(t1 - (ss.setup["tth_end"] or -1)) > 1e-9
                       or (rad == "Custom" and abs(wlc - ss.setup["wl_custom"]) > 1e-9))
            ss.setup.update({"radiation": rad, "wl_custom": wlc, "tth_start": float(t0), "tth_end": float(t1),
                             "series_label": slab.strip(), "space_group": sg_in.strip(), "sort": sort})
            if sg_in.strip():
                ss.sym["space_group"] = sg_in.strip()
                sys_sg = system_from_sg(sg_in)
                if sys_sg:
                    ss.sym["system"] = sys_sg
            used = set()
            by_name = {f["name"]: f for f in good}
            for _, r in ed.iterrows():
                f = by_name[r["File"]]
                lab = str(r["Sample label"]).strip() if pd.notna(r["Sample label"]) else ""
                lab = lab or f["name"].rsplit(".", 1)[0]
                base, n = lab, 2
                while lab in used:
                    lab, n = f"{base} ({n})", n + 1
                used.add(lab)
                f["label"], f["include"] = lab, bool(r["Use"])
                f["series"] = float(r["Series value"]) if pd.notna(r["Series value"]) else None
                f["formula"] = str(r["Formula"]).strip() if pd.notna(r["Formula"]) else ""
                f["M"] = float(r["Molar mass (g/mol)"]) if pd.notna(r["Molar mass (g/mol)"]) else None
                f["Z"] = float(r["Z"]) if pd.notna(r["Z"]) else None
                resolve_mass(f)
            ss.setup_saved = True
            if changed:
                invalidate("proc")
            else:
                invalidate("results")
            st.success("Setup saved." + (" 2θ range / wavelength changed — peaks must be detected again in Stage 2."
                                          if changed else ""))

    act = active_files()
    mtab = pd.DataFrame([{"Sample": f["label"], "Series value": f["series"], "Formula": f.get("formula") or "—",
                          "Molar mass used (g/mol)": f.get("M_used"), "Source": f.get("M_source"),
                          "Z used": z_used(f), "Points": len(f["x"]),
                          "2θ range in file": f"{f['x'].min():.2f}–{f['x'].max():.2f}°",
                          "Read as": f["meta"].get("format", "")} for f in act])
    if len(mtab):
        st.dataframe(mtab.style.format({"Molar mass used (g/mol)": "{:.3f}", "Series value": "{:g}",
                                        "Z used": "{:g}"}, na_rep="—"), hide_index=True)
        if any(f.get("M_used") is None for f in act):
            st.info("ⓘ No molar mass for some samples → X-ray density will not be calculated for them. "
                    "Enter a molar mass or a formula (or upload a CIF) to enable it.")

    st.markdown("**Quick preview** (low resolution for speed)")
    stack = st.checkbox("Stack patterns", len(act) > 1, key="s1_stack")
    dec = max(1, sum(len(f["x"]) for f in act) // 8000)
    frames, off = [], 0.0
    for f in act:
        xs, ys = f["x"][::dec], f["y"][::dec]
        frames.append(pd.DataFrame({"tth": xs, "I": ys + off, "Sample": f["label"]}))
        if stack:
            off += 0.8 * float(np.max(f["y"]))
    if frames:
        data = pd.concat(frames, ignore_index=True)
        lo_, hi_ = ss.setup["tth_start"], ss.setup["tth_end"]
        line = alt.Chart(data).mark_line(strokeWidth=1).encode(
            x=alt.X("tth:Q", title="2θ (degrees)", scale=alt.Scale(zero=False)),
            y=alt.Y("I:Q", title="Intensity (counts)" + (" + offset" if stack else "")),
            color=alt.Color("Sample:N", sort=[f["label"] for f in act], legend=alt.Legend(orient="top-right")),
            tooltip=[alt.Tooltip("Sample:N"), alt.Tooltip("tth:Q", title="2θ", format=".3f"),
                     alt.Tooltip("I:Q", format=".0f")])
        rules = alt.Chart(pd.DataFrame({"tth": [lo_, hi_]})).mark_rule(color="#888", strokeDash=[4, 3]).encode(x="tth:Q")
        show_altair(alt_config((line + rules).interactive(bind_y=False), 340))
        st.caption(f"Standard preview ({len(data):,} points, every {dec}th shown). Dashed lines = analysis range "
                   f"{lo_:g}–{hi_:g}°. Drag to pan, scroll to zoom.")
    nav(next_i=1, next_ok=bool(act) and ss.setup_saved and onboarding_done(), hint="Complete the set-up and press **Save setup** first.")


# ------------------------------------------------------------------ (hkl) assignment helpers (Stage 2 / Stage 3)
SRC_CIF = "Reference CIF"
SRC_TRIAL = "Trial cell — global search (independent of the starting values)"
SRC_AUTO = "Auto-index from crystal system (no CIF needed)"
SRC_KEEP = "Keep manual (hkl) — refine only"



def used_positions(f):
    t = ss.peaks.get(f["uid"])
    if t is None or not len(t):
        return np.array([])
    return t.loc[t["Use"].astype(bool), "2θ (°)"].to_numpy(float)


def n_hkl(f):
    """(number of used peaks with hkl, number of used peaks)."""
    t = ss.peaks.get(f["uid"])
    if t is None or not len(t):
        return 0, 0
    u = t[t["Use"].astype(bool)]
    return int((u["h"].notna() & u["k"].notna() & u["l"].notna()).sum()), len(u)


def sg_valid(sg):
    return sg if (sg or "").strip() and sg_info(sg)["valid"] else None


def assign_hkl(targets, src, system, sg, tol, rr, lam, centring=None, trial=None):
    """Assign (hkl) to the used peaks of every target sample.

    src = SRC_CIF (rr = reference reflections of the CIF), SRC_TRIAL (guess-independent global search from the
    trial cell) or SRC_AUTO (indexing from the crystal system alone). Returns (per-sample count strings,
    samples whose indexing quality is poor, {uid: details}).
    """
    counts, poor, details = [], [], {}
    sgv = sg_valid(sg)
    cen = centring or (sg_info(sg)["centring"] if sgv else None)
    for f in targets:
        t = ss.peaks.get(f["uid"])
        if t is None or not len(t):
            continue
        t = t.copy()
        pos = t["2θ (°)"].to_numpy(float)
        use = t["Use"].astype(bool).to_numpy()
        hk = [None] * len(t)
        rI = np.full(len(t), np.nan)
        rms, det = None, {}
        if src == SRC_CIF and rr:
            # correct for a common shift of the whole pattern (e.g. lattice change along a series)
            rpos_ = np.array([r_["tth"] for r_ in rr])
            dn = np.array([rpos_[np.argmin(np.abs(rpos_ - p_))] - p_ for p_ in pos])
            dn = dn[np.abs(dn) <= tol]
            sh = float(np.median(dn)) if len(dn) >= 3 else 0.0
            mt_ = match_to_reference(pos + sh, rr, tol)
            for i, j in mt_.items():
                if use[i]:
                    hk[i], rI[i] = rr[j]["hkl"], rr[j]["I"]
            if mt_:
                rms = float(np.sqrt(np.mean([(pos[i] + sh - rr[j]["tth"]) ** 2 for i, j in mt_.items()])))
            det = {"route": f"CIF reflections (common shift {sh:+.3f}°)"}
        elif src in (SRC_AUTO, SRC_TRIAL) and use.sum():
            if src == SRC_TRIAL and trial is not None:
                res_ = index_from_trial(system, trial, pos[use], lam, tol, cen or "P", sgv)
            else:
                res_ = autoindex_from_system(system, pos[use], lam, tol, cen, sgv)
                if res_ is not None:
                    res_["route"] = "guess-free auto-index"
            if res_:
                it = iter(res_["hkl"])
                for i, u in enumerate(use):
                    if u:
                        hk[i] = next(it)
                rms = res_["rms"]
                det = {"route": res_.get("route", ""), "M": res_["M"], "iterations": res_.get("iterations"),
                       "alternatives": len(res_.get("alternatives", []))}
        for j, c in enumerate("hkl"):
            t[c] = pd.array([None if h_ is None else h_[j] for h_ in hk], dtype="Int64")
        t["Ref I (%)"] = rI
        ss.peaks[f["uid"]] = t
        n_u = int(use.sum())
        n_i = sum(h_ is not None for h_, u in zip(hk, use) if u)
        counts.append(f"{f['label']}: {n_i}/{n_u}")
        q, _ = index_quality([h_ for h_, u in zip(hk, use) if u], n_u, rms, tol)
        det.update({"quality": q, "indexed": f"{n_i}/{n_u}", "rms": rms})
        details[f["uid"]] = det
        if q == "poor":
            poor.append(f)
    return counts, poor, details


def lattice_row(f, system, lam, tth=None, H=None):
    """Lattice parameters by Cohen's least squares (+ Nelson–Riley for cubic) from indexed peak positions."""
    row = {"Sample": f["label"], "Crystal system": system}
    if tth is None:
        t = ss.peaks.get(f["uid"])
        if t is None:
            return None
        u = t[t["Use"].astype(bool) & t["h"].notna() & t["k"].notna() & t["l"].notna()]
        tth = u["2θ (°)"].to_numpy(float)
        H = u[["h", "k", "l"]].astype(int).to_numpy()
    row["Indexed peaks"] = len(tth)
    try:
        lat = refine_lattice(system, H, tth, lam, drift=ss.fit.get("cohen", False))
    except Exception as exc:  # noqa: BLE001
        row["Note"] = str(exc)
        return row
    for nm in system_param_names(system):
        k_ = {"a": 0, "b": 1, "c": 2, "α": 3, "β": 4, "γ": 5}[nm]
        unit = "Å" if k_ < 3 else "°"
        row[f"{nm} ({unit})"] = round(float(lat["cell"][k_]), 5)
        row[f"σ {nm} ({unit})"] = float(f"{lat['err'][k_]:.2g}") if np.isfinite(lat["err"][k_]) else np.nan
    row["V (Å³)"] = round(float(lat["cell"][6]), 3)
    row["RMS Δ2θ (°)"] = round(float(lat["rms"]), 4)
    row["Method"] = lat["method"]
    if system == "Cubic" and len(tth) >= 3:
        th_ = np.radians(np.asarray(tth) / 2)
        a_i = lam / (2 * np.sin(th_)) * np.sqrt(np.sum(np.asarray(H) ** 2, axis=1))
        nrx = 0.5 * (np.cos(th_) ** 2 / np.sin(th_) + np.cos(th_) ** 2 / th_)
        try:
            row["a₀ Nelson–Riley (Å)"] = round(float(np.polyfit(nrx, a_i, 1)[1]), 5)
        except (ValueError, np.linalg.LinAlgError):
            pass
    return row


def update_lattice_preview(targets, system, lam):
    lp = ss.setdefault("lat_preview", {})
    for f in targets:
        r = lattice_row(f, system, lam)
        if r is not None and r.get("Indexed peaks"):
            lp[f["uid"]] = r
        else:
            lp.pop(f["uid"], None)


def card(key):
    """Bordered container styled as an elevated card (see CSS: .st-key-card…)."""
    return st.container(border=True, key=f"card_{key}")


def quality_badge(q):
    col = {"good": "#0F7B4F", "fair": "#B7791F", "poor": "#C53030"}.get(q, "#4A5568")
    return f'<span class="xrd-pill" style="background:{col}">{q.upper()}</span>'


def sample_elements():
    els = []
    for f in active_files():
        for e in re.findall(r"[A-Z][a-z]?", f.get("formula") or ""):
            if e in Z_OF and e not in els:
                els.append(e)
    return ", ".join(els)


# ------------------------------------------------------------------ Stage 2 state: phases and the step pipeline
PH_SOURCES = ["Library (common structure types)", "CIF file", "COD — Crystallography Open Database (online)",
              "Auto (from the d-spacings)"]


def new_phase(k):
    src0 = PH_SOURCES[1] if k == 0 and ss.get("cif") else PH_SOURCES[0]
    return {"name": f"Phase {k + 1}", "source": src0, "label": "", "system": None, "sg": "",
            "trial": [5.0, 5.0, 5.0, 90.0, 90.0, 90.0], "cif": None, "tol": float(ss.sym.get("tol", 0.3) or 0.3),
            "indexed": False}


def s2_state():
    st_ = ss.setdefault("s2", {"step": "detect", "k": 0})
    if not ss.get("phases"):
        ss["phases"] = [new_phase(0)]
    return st_


def phase_tables(act):
    """Make sure every peak table has a Phase column."""
    for f in act:
        t = ss.peaks.get(f["uid"])
        if t is not None and "Phase" not in t:
            t = t.copy()
            t.insert(t.columns.get_loc("l") + 1, "Phase", "")
            ss.peaks[f["uid"]] = t


def clear_phase_assignments(act, from_k):
    """Remove (hkl) and phase labels of phase from_k and of all later phases (and the impurity tags)."""
    names = {ph["name"] for ph in ss.phases[from_k:]} | {IMPURITY}
    for f in act:
        t = ss.peaks.get(f["uid"])
        if t is None or "Phase" not in t:
            continue
        t = t.copy()
        m = t["Phase"].astype(str).isin(names)
        for c in "hkl":
            t.loc[m, c] = pd.NA
        t.loc[m, "Ref I (%)"] = np.nan
        t.loc[m, "Phase"] = ""
        t.loc[m & t["Note"].astype(str).str.startswith(("impurity", "unindexed")), "Note"] = ""
        ss.peaks[f["uid"]] = t
    ss.peaks_ver += 1
    invalidate("results")


def unassigned_mask(t):
    ph = t["Phase"].fillna("").astype(str) if "Phase" in t else pd.Series([""] * len(t), index=t.index)
    return t["Use"].astype(bool) & (ph == "")


def phase_reflections(ph, lam):
    """Reference reflections of a CIF/COD phase (positions + intensities)."""
    if not ph.get("cif"):
        return None
    lo, hi = ss.setup["tth_start"], ss.setup["tth_end"]
    try:
        _, refs = reference_from_cif(ph["cif"][1], lam, max(lo - 2, 1.0), min(hi + 2, 175.0), 0.5)
        return refs
    except Exception:  # noqa: BLE001
        return None


def index_phase(k, act, lam, tol):
    """Assign (hkl) of phase k to the still-unassigned selected peaks of every sample and refine its cell."""
    ph = ss.phases[k]
    sgv = sg_valid(ph.get("sg"))
    cen = sg_info(ph["sg"])["centring"] if sgv else "P"
    out = {}
    refs = phase_reflections(ph, lam) if ph["source"] in (PH_SOURCES[1], PH_SOURCES[2]) else None
    for f in act:
        t = ss.peaks.get(f["uid"])
        if t is None or not len(t):
            continue
        t = t.copy()
        cand = unassigned_mask(t).to_numpy()
        idx = np.nonzero(cand)[0]
        pos = t["2θ (°)"].to_numpy(float)[idx]
        hk, rI, route, rms = [None] * len(idx), [np.nan] * len(idx), "", None
        try:
            if refs:
                rpos_ = np.array([r_["tth"] for r_ in refs])
                dn = np.array([rpos_[np.argmin(np.abs(rpos_ - p_))] - p_ for p_ in pos])
                dn = dn[np.abs(dn) <= tol]
                sh = float(np.median(dn)) if len(dn) >= 3 else 0.0
                for i, j in match_to_reference(pos + sh, refs, tol).items():
                    hk[i], rI[i] = refs[j]["hkl"], refs[j]["I"]
                route = f"CIF reflections (common shift {sh:+.3f}°)"
            elif ph["source"] == PH_SOURCES[3] and ph.get("system") in AUTO_INDEX_SYSTEMS:
                r = autoindex_from_system(ph["system"], pos, lam, tol, cen if sgv else None, sgv)
                if r:
                    hk, rms, route = list(r["hkl"]), r["rms"], "guess-free auto-index"
            elif ph.get("system"):
                ref_ = next((x_ for x_ in STRUCTURE_LIBRARY if x_["name"] == ph.get("label")), None)
                red_ = True
                if ref_ is not None:  # reference cell known → reduce only if the trial is a multiple of it
                    v_t = float(cell_from_metric(metric_tensor(np.array(ph["trial"][:6], float)))[6])
                    v_r = float(cell_from_metric(metric_tensor(np.array(ref_["cell"][:6], float)))[6])
                    red_ = v_t / v_r > 1.5
                r = index_from_trial(ph["system"], ph["trial"], pos, lam, tol, cen, sgv, reduce=red_)
                if r:
                    hk, rms, route = list(r["hkl"]), r["rms"], r.get("route", "trial cell")
        except Exception as exc:  # noqa: BLE001
            route = f"failed: {exc}"
        for jj, i in enumerate(idx):
            if hk[jj] is not None:
                t.iat[i, t.columns.get_loc("h")], t.iat[i, t.columns.get_loc("k")], t.iat[i, t.columns.get_loc("l")] = \
                    hk[jj]
                t.iat[i, t.columns.get_loc("Phase")] = ph["name"]
                t.iat[i, t.columns.get_loc("Ref I (%)")] = rI[jj]
        for c in "hkl":
            t[c] = pd.array(pd.to_numeric(t[c], errors="coerce").round(), dtype="Int64")
        ss.peaks[f["uid"]] = t
        n_i = sum(h_ is not None for h_ in hk)
        out[f["uid"]] = {"route": route, "indexed": n_i, "candidates": len(idx), "rms": rms}
    ss.peaks_ver += 1
    invalidate("results")
    return out


def phase_lattice(k, f, lam):
    """Cohen refinement of phase k from its indexed peaks in one sample (None when not possible)."""
    ph = ss.phases[k]
    t = ss.peaks.get(f["uid"])
    if t is None or "Phase" not in t or not ph.get("system"):
        return None
    u = t[t["Use"].astype(bool) & (t["Phase"] == ph["name"]) & t["h"].notna() & t["k"].notna() & t["l"].notna()]
    if not len(u):
        return None
    try:
        return refine_lattice(ph["system"], u[["h", "k", "l"]].astype(int).to_numpy(), u["2θ (°)"].to_numpy(float),
                              lam, drift=ss.fit.get("cohen", False))
    except Exception:  # noqa: BLE001
        return None


def sync_primary_phase():
    """Phase 1 is the primary phase used by the rest of the program (ss.sym, reference CIF)."""
    if not ss.get("phases"):
        return
    p1 = ss.phases[0]
    ss.sym.update({"system": p1.get("system") or ss.sym.get("system"), "space_group": p1.get("sg", ""),
                   "trial": list(p1.get("trial") or current_trial())})
    if p1.get("cif"):
        ss.cif = p1["cif"]


def phase_summary_text(k, act, lam):
    ph = ss.phases[k]
    bits = [f"<b>{ph.get('label') or ph.get('system') or '—'}</b>"]
    if ph.get("sg"):
        bits.append(ph["sg"])
    bits.append(ph["source"].split(" (")[0].split(" —")[0])
    return " · ".join(bits)


# ------------------------------------------------------------------ Stage 2 → 3 confirmation (parameters + calculate)
def stage3_signature():
    act = active_files()
    return repr((ss.peaks_ver, sorted((k, str(v)) for k, v in ss.sym.items()), [f.get("M_used") for f in act],
                 [f.get("Z") for f in act], ss.cif[0] if ss.cif else None,
                 [(ph["name"], ph.get("system"), ph.get("sg")) for ph in ss.get("phases", [])]))


def run_analysis(act, lam):
    """Fit and calculate every sample (used by the confirmation dialog and by Stage 3)."""
    system = ss.sym.get("system") or "Cubic"
    phases = [{"name": ph["name"], "system": ph.get("system") or system, "label": ph.get("label", "")}
              for ph in ss.get("phases", [])] or None
    res = {}
    bar = st.progress(0.0, text="Fitting…")
    for i, f in enumerate(act):
        try:
            res[f["uid"]] = analyse_sample(f, ss.peaks[f["uid"]], get_proc(f), ss.fit, lam, system, phases)
        except Exception as exc:  # noqa: BLE001
            res[f["uid"]] = {"error": f"Analysis failed: {exc}", "warnings": [], "row": {}}
        bar.progress((i + 1) / len(act), text=f"Analysed {f['label']}")
    bar.empty()
    ss.results, ss.results_ver = res, ss.peaks_ver
    ss.results_stamp = datetime.datetime.now().isoformat()
    ss.track, ss.exports = None, None
    ss.figcache = {}


@st.dialog("Confirm the parameters", width="large")
def confirm_dialog():
    act = [f for f in active_files() if f["uid"] in ss.peaks and len(ss.peaks[f["uid"]])]
    lam, _, _ = wavelengths()
    rows = []
    for f in act:
        t = ss.peaks[f["uid"]]
        u = t[t["Use"].astype(bool)]
        phc = u["Phase"].fillna("").astype(str) if "Phase" in u else pd.Series([""] * len(u))
        by_ph = ", ".join(f"{n_}: {int((phc == n_).sum())}" for n_ in phase_names() if (phc == n_).any())
        rows.append({"Sample": f["label"], "Peaks used": len(u), "By phase": by_ph or "—",
                     f"{imp_label()} peaks (*)": int((phc == IMPURITY).sum()),
                     "Molar mass (g/mol)": f"{f['M_used']:.3f}" if f.get("M_used") else "not set",
                     "Formula": f.get("formula") or "—"})
    st.markdown("**Samples and peaks**")
    st.dataframe(pd.DataFrame(rows), hide_index=True, use_container_width=True)
    if ss.get("imp_choice") == IMP_CHOICES[3] and ss.get("skipped_peaks"):
        st.caption(f"{sum(len(v) for v in ss.skipped_peaks.values())} unindexed peak(s) were skipped and are "
                   "excluded from every calculation, table and graph.")
    st.markdown("**Phases**")
    st.dataframe(pd.DataFrame([{"Phase": ph["name"], "Structure": ph.get("label") or "—",
                                "Crystal system": ph.get("system") or "—", "Space group": ph.get("sg") or "—",
                                "Defined from": ph["source"].split(" (")[0].split(" —")[0]}
                               for ph in ss.get("phases", [])]), hide_index=True, use_container_width=True)
    c1, c2, c3 = st.columns(3)
    rk = ss.setup["radiation"]
    c1.markdown(f"<div class='xrd-statusline'>Wavelength λ = <b>{lam:.5f} Å</b><br>{rk}</div>",
                unsafe_allow_html=True)
    profs = ["Pseudo-Voigt", "Gaussian", "Lorentzian"]
    prof = c2.selectbox("Profile function", profs, index=profs.index(ss.fit["profile"]), key="cf_prof",
                        help="Peak shape fitted to every selected peak: pseudo-Voigt (recommended), Gaussian or "
                             "Lorentzian.")
    c3.markdown(f"<div class='xrd-statusline'>Scherrer K = <b>{ss.fit['K']}</b> · instrumental broadening = "
                f"<b>{ss.fit['b_inst']:g}°</b><br>(change in Stage 3)</div>", unsafe_allow_html=True)
    if any(not f.get("M_used") for f in act):
        st.warning("Some samples have no molar mass → their X-ray density will not be calculated.")
    if ss.fit.get("b_inst", 0) <= 0:
        st.info("No instrumental broadening is set: crystallite sizes will be under-estimated. You can enter it in "
                "Stage 3 and recalculate.")
    b1, b2 = st.columns(2)
    if b1.button("← Back to Stage 2", use_container_width=True, key="cf_back"):
        st.rerun()
    if b2.button("✔ Confirm & Calculate", type="primary", use_container_width=True, key="cf_go"):
        ss.fit["profile"] = prof
        with st.spinner("Fitting the peaks and calculating…"):
            run_analysis(act, lam)
        ss["ack_sig"] = stage3_signature()
        ss["stage"] = STAGES[2]
        st.rerun()


transition_dialog = confirm_dialog


# =============================================================================
# STAGE 2 — 2.1 PEAKS · 2.2 PHASE STRUCTURE · 2.3 INDEXING (repeated per phase) · IMPURITIES
# =============================================================================
def acc_done(key, title, summary, on_edit, args=(), edit_label="✎ Edit / Jump back"):
    with st.container(border=True, key=f"card_accd_{key}"):
        c1, c2 = st.columns([5, 1.2])
        c1.markdown(f"<div class='acc-done'><span class='acc-tick'>✓</span><b>{title}</b>"
                    f"<div class='acc-sum'>{summary}</div></div>", unsafe_allow_html=True)
        c2.button(edit_label, key=f"accedit_{key}", on_click=on_edit, args=args)


def acc_active(key, title):
    c = st.container(border=True, key=f"card_acca_{key}")
    c.markdown(f"<div class='acc-active'>● {title}</div>", unsafe_allow_html=True)
    return c


def restore_unindexed():
    """Undo the end-of-Stage-2 decision on the unindexed peaks: skipped peaks are put back into the peak tables
    and the label tag is removed, so that they can be indexed or labelled again."""
    sk = ss.get("skipped_peaks") or {}
    changed = False
    for uid, rows in list(sk.items()):
        if uid in ss.peaks and rows is not None and len(rows):
            t = pd.concat([ss.peaks[uid], rows])
            ss.peaks[uid] = t[~t.index.duplicated(keep="first")].sort_values("2θ (°)")
            changed = True
    ss.skipped_peaks = {}
    for uid, t in list(ss.peaks.items()):
        if "Phase" in t and (t["Phase"] == IMPURITY).any():
            t = t.copy()
            m = t["Phase"] == IMPURITY
            t.loc[m, "Phase"] = ""
            t.loc[m & t["Note"].astype(str).str.startswith(("impurity", "unindexed")), "Note"] = ""
            ss.peaks[uid] = t
            changed = True
    if changed:
        ss.peaks_ver += 1
        invalidate("results")


def _goto_s2(step, k=0):
    if step != "done":
        restore_unindexed()
    ss.s2 = {"step": step, "k": k}


def _edit_phase(step, k):
    _goto_s2(step, k)


def stage2():
    act = active_files()
    if not act:
        st.warning("Upload data and complete Stage 1 first.")
        return
    lam, _, _ = wavelengths()
    labels = [f["label"] for f in act]
    S = s2_state()
    phase_tables(act)
    step, k = S["step"], S["k"]
    c1, c2 = st.columns([1.2, 3])
    sel = c1.selectbox("Sample", labels, key="s2_sel", help=TIP['Sample']) if len(labels) > 1 else labels[0]
    f_sel = next(f for f in act if f["label"] == sel)
    tsel = ss.peaks.get(f_sel["uid"])
    if tsel is not None and len(tsel):
        u = tsel[tsel["Use"].astype(bool)]
        phc = u["Phase"].fillna("").astype(str) if "Phase" in u else pd.Series([""] * len(u))
        c2.markdown(f'<div class="xrd-statusline">{f_sel["label"]}: <b>{len(u)}</b> peaks selected · '
                    + " · ".join(f"{n_}: <b>{int((phc == n_).sum())}</b>" for n_ in phase_names())
                    + f' · not assigned: <b>{int((phc == "").sum())}</b> · {imp_label().lower() if imp_label() == IMPURITY else imp_label()} (*): '
                    f'<b>{int((phc == IMPURITY).sum())}</b></div>', unsafe_allow_html=True)

    # ---- 2.1 detect & track peaks
    if step == "detect":
        with acc_active("s21", "2.1 · Detect & track peaks"):
            s21_peaks(act, f_sel, lam, labels)
            saved = ss.get("peaks_saved", {})
            n_ok = sum(bool(saved.get(f["uid"])) for f in act)
            ok = n_ok == len(act)
            cA, cB = st.columns([2.4, 1.3])
            if not ok:
                cA.markdown(f"<div class='xrd-lockhint'>🔒 Press <b>Save peak selection</b> for every sample "
                            f"({n_ok} of {len(act)} saved).</div>", unsafe_allow_html=True)
            if cB.button("✔ Confirm peak table →", type="primary", disabled=not ok, key="s21_go"):
                had = any(ph.get("indexed") for ph in ss.phases)
                clear_phase_assignments(act, 0)
                for ph in ss.phases:
                    ph["indexed"] = False
                ss.phases = ss.phases[:1]
                if had:
                    ss["s2_msg"] = "The peak table changed — Phase 1 must be indexed again."
                _goto_s2("structure", 0)
                st.rerun()
        return
    saved_n = sum(len(ss.peaks[f["uid"]][ss.peaks[f["uid"]]["Use"].astype(bool)]) for f in act if f["uid"] in ss.peaks)
    acc_done("s21", "2.1 · Detect & track peaks", f"{saved_n} peaks selected in {len(act)} sample(s)",
             _goto_s2, ("detect", 0), "✎ Edit peaks")
    if ss.get("s2_msg"):
        st.info(ss.pop("s2_msg"))

    # ---- per phase: 2.2 structure → 2.3 indexing
    for kk, ph in enumerate(ss.phases):
        if kk > k and step in ("structure", "index"):
            break
        is_struct = step == "structure" and kk == k
        is_index = step == "index" and kk == k
        if is_struct:
            with acc_active(f"s22_{kk}", f"2.2 · {ph['name']} — define the structure"):
                s22_structure(kk, act, f_sel, lam)
            return
        acc_done(f"s22_{kk}", f"2.2 · {ph['name']} — structure", phase_summary_text(kk, act, lam),
                 _edit_phase, ("structure", kk))
        if is_index:
            with acc_active(f"s23_{kk}", f"2.3 · {ph['name']} — indexing (hkl) and refinement"):
                s23_index(kk, act, f_sel, lam)
            return
        lt = phase_lattice(kk, f_sel, lam)
        t = ss.peaks[f_sel["uid"]]
        n_ph = int((t["Phase"] == ph["name"]).sum())
        cell_txt = ""
        if lt is not None:
            cell_txt = " · " + ", ".join(
                f"{nm} = {fmt_su(lt['cell'][i_], lt['err'][i_], 4)}" for nm, i_ in
                [(n_, {"a": 0, "b": 1, "c": 2, "α": 3, "β": 4, "γ": 5}[n_]) for n_ in system_param_names(ph["system"])])
        acc_done(f"s23_{kk}", f"2.3 · {ph['name']} — indexing", f"{f_sel['label']}: {n_ph} peaks indexed{cell_txt}",
                 _edit_phase, ("index", kk))

    # ---- remaining peaks: add a phase or finish (impurities)
    if step == "decide":
        with acc_active("s2dec", "Remaining peaks — add a secondary phase or finish"):
            s2_decide(act, lam)
        return
    n_imp = sum(int((ss.peaks[f["uid"]]["Phase"] == IMPURITY).sum()) for f in act)
    n_skip = sum(len(v) for v in (ss.get("skipped_peaks") or {}).values())
    acc_done("s2dec", "Remaining (unindexed) peaks",
             f"{n_skip} unindexed peak(s) skipped — excluded from all later stages" if n_skip else
             f"{n_imp} peak(s) labelled “{imp_label()}” (*)" if n_imp else
             "every selected peak belongs to a phase", _goto_s2, ("decide", len(ss.phases) - 1))

    # ---- Stage 2 complete → confirmation dialog
    with acc_active("s2fin", "Stage 2 complete — confirm the parameters"):
        rows = []
        for f in act:
            for kk, ph in enumerate(ss.phases):
                lt = phase_lattice(kk, f, lam)
                r_ = {"Sample": f["label"], "Phase": ph["name"], "Structure": ph.get("label") or "—",
                      "System": ph.get("system") or "—", "Space group": ph.get("sg") or "—"}
                if lt is not None:
                    for nm in system_param_names(ph["system"]):
                        i_ = {"a": 0, "b": 1, "c": 2, "α": 3, "β": 4, "γ": 5}[nm]
                        r_[f"{nm}"] = fmt_su(lt["cell"][i_], lt["err"][i_], 4)
                    r_["V (Å³)"] = fmt_su(lt["cell"][6], lt["err"][6], 2)
                rows.append(r_)
        st.dataframe(pd.DataFrame(rows), hide_index=True, use_container_width=True)
        missing = [f["label"] for f in act if n_hkl(f)[0] == 0]
        cA, cB = st.columns([2.4, 1.4])
        if missing:
            cA.markdown("<div class='xrd-lockhint'>🔒 No (hkl) for <b>" + ", ".join(missing) + "</b> — edit the "
                        "indexing of Phase 1.</div>", unsafe_allow_html=True)
        if cB.button("Proceed: review & calculate →", type="primary", key="s2_to_s3", disabled=bool(missing)):
            confirm_dialog()


def s22_structure(k, act, f_sel, lam):
    ph = ss.phases[k]
    t = ss.peaks[f_sel["uid"]]
    pos = t.loc[unassigned_mask(t), "2θ (°)"].to_numpy(float)
    st.caption(f"{len(pos)} selected peak(s) of {f_sel['label']} are not yet assigned to a phase — "
               + ("they are all candidates for the main phase." if k == 0 else
                  "this secondary phase will be looked for among them."))
    tgt = f"p{k}"
    src = st.selectbox("How do you want to define the structure?", PH_SOURCES,
                       index=PH_SOURCES.index(ph["source"]) if ph["source"] in PH_SOURCES else 0, key=f"s22_src_{k}",
                       help="Library: common structure types (spinel, rutile, perovskite …). CIF: a structure file "
                            "you have. COD: search the free Crystallography Open Database. Auto: determine the cell "
                            "from the d-spacings only.")
    if src != ph["source"]:
        ph["source"] = src
        ph["cif"] = None if src not in (PH_SOURCES[1], PH_SOURCES[2]) else ph.get("cif")
    tol = float(ph.get("tol", 0.3))
    ready = False
    if src == PH_SOURCES[0]:  # library
        c1, c2 = st.columns([1, 2])
        if c1.button("Rank the library against these peaks", key=f"lib_rank_{k}"):
            with st.spinner("Matching the structure library…"):
                ss[f"librank_res_{k}"] = match_library(pos, lam, tol) if len(pos) else []
            if ss[f"librank_res_{k}"]:  # pre-select the best-ranked structure type
                best_ = ss[f"librank_res_{k}"][0]
                ss[f"lib_pick_{k}"] = best_["name"]
                e_ = next(x for x in STRUCTURE_LIBRARY if x["name"] == best_["name"])
                ph.update({"label": best_["name"], "system": e_["system"], "sg": e_["sg"],
                           "trial": [float(v) for v in best_["cell"][:6]]})
        ranked = ss.get(f"librank_res_{k}")
        names = [e["name"] for e in STRUCTURE_LIBRARY]
        if ranked:
            names = [r["name"] for r in ranked] + [n_ for n_ in names if n_ not in {r["name"] for r in ranked}]
            c2.dataframe(pd.DataFrame([{"Structure type": r["name"], "Space group": r["sg"],
                                        "Indexed": f"{r['n_indexed']}/{r['n']}", "M": round(r["M"], 1),
                                        "Scale (%)": round(r["scale_%"], 2)} for r in ranked[:6]]),
                         hide_index=True, use_container_width=True)
        cur = ph.get("label") if ph.get("label") in names else names[0]
        pick = st.selectbox("Structure type", names, index=names.index(cur), key=f"lib_pick_{k}",
                            help="Structure type whose space group and reference cell start the indexing.")
        if pick != ph.get("label") or not ph.get("system"):
            e = next(x for x in STRUCTURE_LIBRARY if x["name"] == pick)
            ph.update({"label": pick, "system": e["system"], "sg": e["sg"], "trial": list(e["cell"])})
            r_ = next((r for r in (ranked or []) if r["name"] == pick), None)
            if r_ is not None:
                ph["trial"] = [float(v) for v in r_["cell"][:6]]
        ready = True
    elif src == PH_SOURCES[1]:  # CIF
        if k == 0 and ss.cif and not ph.get("cif"):
            ph["cif"] = ss.cif
        up = st.file_uploader(f"CIF for {ph['name']}", type=["cif"], key=f"cif_up_{k}",
                              help="Crystallographic Information File of the expected structure.")
        if up is not None:
            ph["cif"] = (up.name, up.getvalue())
        if ph.get("cif"):
            try:
                ci = read_cif(ph["cif"][1])
                inf = sg_info(ci.get("sg") or "")
                ph.update({"label": (ci.get("formula") or ph["cif"][0]).strip(),
                           "system": inf["system"] if inf["valid"] else suggest_system(ci["cell"], ci.get("sg_number")),
                           "sg": inf["hm"] if inf["valid"] else (ci.get("sg") or ""),
                           "trial": [float(v) for v in ci["cell"][:6]]})
                st.success(f"{ph['cif'][0]}: {ph['label']} · {ph['sg']} · a = {ci['cell'][0]:.4f} Å")
                ready = True
            except Exception as exc:  # noqa: BLE001
                st.error(f"The CIF could not be read: {exc}")
    elif src == PH_SOURCES[2]:  # COD
        c1, c2 = st.columns([2, 1])
        els = c1.text_input("Elements of this phase", ss.get(f"cod_els_{k}") or sample_elements(), key=f"cod_in_{k}",
                            placeholder="e.g. Sb, O", help="COD returns structures containing exactly these elements.")
        if c2.button("Search COD", key=f"cod_go_{k}"):
            with st.spinner("Querying the Crystallography Open Database…"):
                ss[f"cod_res_{k}"] = cod_search(els, pos, lam, max(tol, 0.15))
        cr = ss.get(f"cod_res_{k}")
        if cr:
            res, msg = cr
            (st.info if res else st.warning)(msg)
            if res:
                st.dataframe(pd.DataFrame([{"COD ID": r["cod_id"], "Formula": r["formula"], "Space group": r["sg"],
                                            "Indexed": f"{r['n_indexed']}/{r['n']}", "M": round(r["M"], 1)}
                                           for r in res]), hide_index=True, use_container_width=True,
                             height=min(420, 38 + 35 * len(res)))
                st.caption(f"{len(res)} COD entries returned for the requested elements (ranked against the peaks).")
                opts = [f"{r['cod_id']} — {r['formula']} {r['sg']} ({r['n_indexed']}/{r['n']} indexed)" for r in res]
                pick = st.selectbox("COD entry", opts, key=f"cod_pick_{k}",
                                    help="Entry whose CIF will be downloaded and used for this phase.")
                if st.button("Download this CIF", key=f"cod_dl_{k}"):
                    r = res[opts.index(pick)]
                    try:
                        raw = cod_download_cif(r["cod_id"])
                        ph["cif"] = (f"COD_{r['cod_id']}.cif", raw)
                    except Exception as exc:  # noqa: BLE001
                        st.error(f"Download failed: {exc}")
        if ph.get("cif"):
            try:
                ci = read_cif(ph["cif"][1])
                inf = sg_info(ci.get("sg") or "")
                ph.update({"label": (ci.get("formula") or ph["cif"][0]).strip(),
                           "system": inf["system"] if inf["valid"] else suggest_system(ci["cell"], ci.get("sg_number")),
                           "sg": inf["hm"] if inf["valid"] else (ci.get("sg") or ""),
                           "trial": [float(v) for v in ci["cell"][:6]]})
                st.success(f"{ph['cif'][0]}: {ph['label']} · {ph['sg']}")
                ready = True
            except Exception as exc:  # noqa: BLE001
                st.error(f"The CIF could not be read: {exc}")
    else:  # auto
        c1, c2 = st.columns([1.4, 1])
        with c1:
            sys_ = system_select(f"s22a{k}", "Crystal system", target=tgt, cell_prefix=f"s22c{k}")
        sg = c2.text_input("Space group (optional)", ph.get("sg", ""), key=f"s22sg_{k}", placeholder="e.g. Fd-3m",
                           help="Its reflection conditions restrict the allowed (hkl).")
        ph["sg"] = sg_info(sg)["hm"] if sg.strip() and sg_info(sg)["valid"] else ""
        if sys_ == SYS_AUTO:
            if st.button("🔎 Suggest the crystal system from the d-spacings", key=f"sug_{k}"):
                with st.spinner("Indexing the peaks in every supported crystal system…"):
                    ss[f"sugres_{k}"] = suggest_crystal_system(pos, lam, tol)
            sols = ss.get(f"sugres_{k}") or []
            if sols:
                st.dataframe(pd.DataFrame([{"Crystal system": r["system"], "Lattice": r["centring"],
                                            "a (Å)": round(r["cell"][0], 4), "c (Å)": round(r["cell"][2], 4),
                                            "Indexed": f"{r['n_indexed']}/{r['n']}", "M": round(r["M"], 1)}
                                           for r in sols[:6]]), hide_index=True, use_container_width=True)
                if st.button(f"Use: {sols[0]['system']}", key=f"sug_use_{k}"):
                    ph.update({"system": sols[0]["system"], "trial": [float(v) for v in sols[0]["cell"][:6]]})
                    st.rerun()
        else:
            ph["label"] = ph.get("label") if ph.get("label") and not ph["label"] in [e["name"] for e in STRUCTURE_LIBRARY] \
                else f"{sys_} (auto)"
            ready = sys_ in AUTO_INDEX_SYSTEMS or bool(ph.get("trial"))
            if sys_ not in AUTO_INDEX_SYSTEMS:
                st.caption("For this crystal system the cell cannot be found from the d-spacings alone — give an "
                           "approximate cell below; it is then indexed with the trial-cell global search.")
    if ph.get("system") in SYSTEMS and src != PH_SOURCES[3]:
        from_file = src in (PH_SOURCES[1], PH_SOURCES[2])
        origin = "CIF file" if from_file else "structure type"
        st.markdown(f"<div class='xrd-locked-sym'>🔒 <b>Symmetry from the {origin}:</b> {ph['system']} · space group "
                    f"<b>{ph.get('sg') or '—'}</b> <span>(applied automatically — no confirmation needed)</span></div>",
                    unsafe_allow_html=True)
        if from_file:
            st.markdown("**Reference cell** (from the CIF — the refined cell is obtained from the indexed peaks)")
            cell_editor(f"s22c{k}", ph["system"], target=tgt, disabled=True)
        else:
            st.markdown("**Starting cell** — the indexing searches ±10 % around it (independent of the exact "
                        "starting values, never a doubled cell)")
            cell_editor(f"s22c{k}", ph["system"], target=tgt)
    elif ph.get("system") in SYSTEMS:
        cell_editor(f"s22c{k}", ph["system"], target=tgt,
                    caption="Optional starting cell (used only for monoclinic, triclinic or rhombohedral axes).")
    ph["tol"] = st.number_input("Matching tolerance ± (° 2θ)", 0.02, 1.5, float(ph.get("tol", 0.3)), 0.01,
                                key=f"s22tol_{k}", help=TIP["Tolerance ±° 2θ"])
    cA, cB = st.columns([2.4, 1.3])
    if not ready:
        cA.markdown("<div class='xrd-lockhint'>🔒 Complete the structure definition first.</div>",
                    unsafe_allow_html=True)
    if k > 0:
        cA.button(f"✖ Remove {ph['name']}", key=f"s22_rm_{k}", on_click=remove_phase, args=(k,),
                  help="Do not add this phase after all; go back to the decision on the remaining peaks.")
    if cB.button(f"✔ Confirm {ph['name']} structure →", type="primary", disabled=not ready, key=f"s22_go_{k}"):
        clear_phase_assignments(act, k)
        ss.phases = ss.phases[:k + 1]
        ph["indexed"] = False
        if k == 0:
            sync_primary_phase()
        _goto_s2("index", k)
        st.rerun()


def s23_index(k, act, f_sel, lam):
    ph = ss.phases[k]
    method = ("CIF reflections" if ph["source"] in (PH_SOURCES[1], PH_SOURCES[2]) else
              "guess-free auto-indexing" if ph["source"] == PH_SOURCES[3] and ph.get("system") in AUTO_INDEX_SYSTEMS
              else "global search within ±10 % of the starting cell")
    st.caption(f"{ph['name']}: {ph.get('label') or ph.get('system')} · {ph.get('sg') or 'no space group'} · method: "
               f"**{method}** · only peaks that are not yet assigned to a phase are considered.")
    c1, c2 = st.columns([1, 2])
    if c1.button(f"⚙ Index {ph['name']} in all samples", type="primary", key=f"s23_go_{k}"):
        clear_phase_assignments(act, k)
        with st.spinner(f"Assigning (hkl) of {ph['name']} and refining its cell…"):
            ss[f"s23_res_{k}"] = index_phase(k, act, lam, float(ph.get("tol", 0.3)))
        ph["indexed"] = True
        if k == 0:
            sync_primary_phase()
            update_lattice_preview(act, ph["system"], lam)
        st.rerun()
    res = ss.get(f"s23_res_{k}")
    if res:
        rows = []
        for f in act:
            r_ = res.get(f["uid"], {})
            lt = phase_lattice(k, f, lam)
            row = {"Sample": f["label"], "Indexed": f"{r_.get('indexed', 0)}/{r_.get('candidates', 0)}",
                   "Route": r_.get("route", "")}
            if lt is not None:
                for nm in system_param_names(ph["system"]):
                    i_ = {"a": 0, "b": 1, "c": 2, "α": 3, "β": 4, "γ": 5}[nm]
                    row[nm] = fmt_su(lt["cell"][i_], lt["err"][i_], 4)
                row["V (Å³)"] = fmt_su(lt["cell"][6], lt["err"][6], 2)
                row["RMS Δ2θ (°)"] = round(lt["rms"], 4)
            rows.append(row)
        c2.dataframe(pd.DataFrame(rows), hide_index=True, use_container_width=True)
    # manual corrections for the selected sample (this phase + unassigned peaks)
    t = ss.peaks[f_sel["uid"]]
    view = t[t["Use"].astype(bool)][["2θ (°)", "d (Å)", "Intensity", "h", "k", "l", "Phase"]].copy()
    st.markdown(f"**(hkl) of {f_sel['label']}** — correct an index or move a peak to/from {ph['name']} by hand.")
    ed = st.data_editor(view, hide_index=True, key=f"s23_ed_{k}_{f_sel['uid']}_{ss.peaks_ver}",
                        disabled=["2θ (°)", "d (Å)", "Intensity"], use_container_width=True,
                        column_config={"h": st.column_config.NumberColumn("h", step=1, format="%d"),
                                       "k": st.column_config.NumberColumn("k", step=1, format="%d"),
                                       "l": st.column_config.NumberColumn("l", step=1, format="%d"),
                                       "Phase": st.column_config.SelectboxColumn(
                                           "Phase", options=[""] + phase_names()[:k + 1],
                                           help="Phase this peak belongs to (blank = not assigned yet).")})
    cA, cB, cC = st.columns([1.2, 1.2, 1.3])
    if cA.button("💾 Save manual changes", key=f"s23_save_{k}"):
        t2 = t.copy()
        for c in ("h", "k", "l", "Phase"):
            t2.loc[ed.index, c] = ed[c].values
        for c in "hkl":
            t2[c] = pd.array(pd.to_numeric(t2[c], errors="coerce").round(), dtype="Int64")
        t2["Phase"] = t2["Phase"].fillna("").astype(str)
        ss.peaks[f_sel["uid"]] = t2
        ss.peaks_ver += 1
        invalidate("results")
        st.rerun()
    counts = {f["label"]: int((ss.peaks[f["uid"]]["Phase"] == ph["name"]).sum()) for f in act}
    # the main phase must be indexed in every sample; a secondary phase only where it occurs
    ok = all(v > 0 for v in counts.values()) if k == 0 else any(v > 0 for v in counts.values())
    absent = [lab for lab, v in counts.items() if v == 0]
    if not ok:
        cB.markdown("<div class='xrd-lockhint'>🔒 Index the phase first" + (" — Phase 1 needs indexed peaks in every "
                    "sample." if k == 0 else " — it must be found in at least one sample.") + "</div>",
                    unsafe_allow_html=True)
    elif k > 0 and absent:
        st.caption(f"{ph['name']} was not found in: {', '.join(absent)} — that is fine for a secondary phase.")
    if k > 0:
        cA.button(f"✖ Remove {ph['name']}", key=f"s23_rm_{k}", on_click=remove_phase, args=(k,),
                  help="Delete this phase (and any later one); its peaks become unassigned again.")
    if cC.button(f"✔ Confirm {ph['name']} indexing →", type="primary", disabled=not ok, key=f"s23_ok_{k}"):
        if k == 0:
            sync_primary_phase()
            update_lattice_preview(act, ph["system"], lam)
        if not any(bool(unassigned_mask(ss.peaks[f["uid"]]).any()) for f in act):
            finish_stage2(act, None)      # every peak indexed → no secondary-phase / labelling questions
            ss.s2_msg = "Every selected peak is indexed — no unindexed peaks remain."
        else:
            _goto_s2("decide", k)
        st.rerun()


def s2_decide(act, lam):
    rows, n_left = [], 0
    for f in act:
        t = ss.peaks[f["uid"]]
        m = unassigned_mask(t)
        n_left += int(m.sum())
        rows.append({"Sample": f["label"], "Unassigned peaks": int(m.sum()),
                     "2θ (°)": ", ".join(f"{v:.2f}" for v in t.loc[m, "2θ (°)"])})
    if n_left:
        st.markdown(f"**{n_left} selected peak(s) are not explained by the phase(s) defined so far.**")
        st.dataframe(pd.DataFrame(rows), hide_index=True, use_container_width=True)
        st.markdown("**Add a Secondary Phase?**")
        c1, c2 = st.columns(2)
        if c1.button("➕ Yes — add a secondary phase", key="dec_add", use_container_width=True):
            ss.dec_no = False
            ss.phases.append(new_phase(len(ss.phases)))
            _goto_s2("structure", len(ss.phases) - 1)
            st.rerun()
        if c2.button("✖ No — label the remaining peaks", key="dec_no_btn", use_container_width=True,
                     type="secondary" if ss.get("dec_no") else "primary"):
            ss.dec_no = True
            st.rerun()
        if ss.get("dec_no"):
            with st.container(border=True, key="card_declabel"):
                prev = ss.get("imp_choice") if ss.get("imp_choice") in IMP_CHOICES else IMP_CHOICES[0]
                ch = st.radio("How would you like to label the remaining unindexed peaks?", IMP_CHOICES,
                              index=IMP_CHOICES.index(prev), horizontal=True, key="dec_choice",
                              help="Impurity / Phase 2 / Unknown: the peaks stay in the analysis, are marked '*' on "
                                   "the graphs and carry this label in every table (editable later in Stage 5). "
                                   "Skip the impurity: the peaks are removed from every later stage, table, "
                                   "calculation and graph.")
                if ch == IMP_CHOICES[3]:
                    st.warning(f"{n_left} peak(s) will be dropped and ignored in Stages 3–5 (fitting, size, strain, "
                               "lattice, tables, graphs and exports). Jump back here to restore them.")
                elif ch == "Phase 2" and "Phase 2" in phase_names():
                    st.caption(f"'Phase 2' is already a defined phase → the peaks are labelled "
                               f"'{resolve_imp_label(ch)}'.")
                else:
                    st.caption(f"The peaks are marked '*' on the graphs and labelled '{resolve_imp_label(ch)}'.")
                if st.button("✔ Apply & finish Stage 2", type="primary", key="dec_fin"):
                    finish_stage2(act, ch)
                    st.rerun()
    else:
        st.success("Every selected peak is assigned to a phase.")
        if st.button("✔ Finish", type="primary", key="dec_fin0"):
            finish_stage2(act, None)
            st.rerun()


def remove_phase(k):
    """Delete phase k and every later phase; their peaks become unassigned and the decision step re-opens."""
    if k <= 0 or k >= len(ss.get("phases", [])):
        return
    clear_phase_assignments(active_files(), k)
    ss.phases = ss.phases[:k]
    ss.dec_no = False
    _goto_s2("decide", k - 1)


def resolve_imp_label(choice):
    if choice == "Phase 2" and "Phase 2" in phase_names():
        return f"Phase {len(ss.phases) + 1}"
    return choice if choice in IMP_CHOICES[:3] else IMPURITY


def finish_stage2(act, choice="Impurity"):
    """Decide the fate of the selected peaks no phase explains.

    choice = 'Impurity' / 'Phase 2' / 'Unknown' → tagged (internal Phase tag IMPURITY), '*' on the graphs and the
             chosen display label in every table;
             'Skip the impurity' → removed from the peak tables (kept aside in ss.skipped_peaks so that a jump back
             can restore them), hence ignored by every later stage, table, calculation and graph;
             None → nothing left to label."""
    ss.skipped_peaks = {}
    for f in act:
        t = ss.peaks[f["uid"]].copy()
        m = unassigned_mask(t)
        if choice == IMP_CHOICES[3]:
            if m.any():
                ss.skipped_peaks[f["uid"]] = t[m].copy()
            t = t[~m]
        elif choice is not None:
            t.loc[m, "Phase"] = IMPURITY
            t.loc[m, "Note"] = "unindexed (*)"
            for c in "hkl":
                t.loc[m, c] = pd.NA
        ss.peaks[f["uid"]] = t
    ss.imp_choice = choice
    if choice in IMP_CHOICES[:3]:
        ss.imp_label = resolve_imp_label(choice)
        ss.pop("w_imp_label", None)   # the Stage 5 text box shows the new label
    ss.dec_no = False
    ss.peaks_ver += 1
    sync_primary_phase()
    invalidate("results")
    _goto_s2("done", len(ss.phases) - 1)


def s21_peaks(act, f_sel, lam, labels):
    st.caption("Automatic peak search, then tick the peaks to analyse and save the selection of every sample.")
    left, right = st.columns([1, 2.5], gap="large")
    # ONE fixed placeholder for the plot + table: it is cleared before every new search and refilled, so a
    # repeated search can never leave the previous plot on screen or stack a new one below it
    with right:
        result_slot = st.empty()
    with left:
        p = ss.pre
        with st.form("detect_form"):
            st.markdown("**Detection**")
            n_exp = st.number_input("Expected number of peaks (0 = use thresholds)", 0, 200, int(p["n_expected"]),
                                    help="If given, the N most prominent peaks are kept.")
            h_pct = st.slider("Min. peak height (% of max)", 0.5, 50.0, float(p["height_pct"]), 0.5)
            pr_pct = st.slider("Min. prominence (% of max)", 0.5, 50.0, float(p["prom_pct"]), 0.5)
            msep = st.slider("Min. separation (° 2θ)", 0.02, 2.0, float(p["min_sep"]), 0.01)
            mwid = st.slider("Min. width (points)", 1, 15, int(p["min_width_pts"]))
            target = st.radio("Detect in", ["All samples", "Selected sample only"], horizontal=True)
            with st.expander("Background & smoothing", expanded=False):
                k2 = st.checkbox("Strip Kα2 (Rachinger)", p["kalpha2"])
                k2r = st.number_input("Kα2/Kα1 ratio", 0.0, 1.0, float(p["k2ratio"]), 0.01, help=TIP['Kα2/Kα1 ratio'])
                sm = st.checkbox("Savitzky–Golay smoothing", p["smooth"])
                sgw = st.slider("Smoothing window (points)", 5, 51, int(p["sg_window"]), 2)
                sgo = st.slider("Polynomial order", 1, 5, int(p["sg_order"]))
                bgm_opts = ["SNIP (recommended)", "Asymmetric least squares (ALS)", "Polynomial (iterative)",
                            "Constant (percentile)", "None"]
                bgm = st.selectbox("Background model", bgm_opts, index=bgm_opts.index(p["bg_method"]), help=TIP['Background model'])
                snw = st.slider("SNIP window (° 2θ)", 0.5, 10.0, float(p["snip_width"]), 0.1)
                alsl = st.slider("ALS log₁₀(λ)", 2.0, 10.0, float(p["als_lam"]), 0.5)
                alsp = st.slider("ALS asymmetry p", 0.001, 0.1, float(p["als_p"]), 0.001, format="%.3f")
                pdeg = st.slider("Polynomial degree", 1, 10, int(p["poly_deg"]))
                cpct = st.slider("Constant level (percentile)", 1, 50, int(p["const_pct"]))
            b1, b2 = st.columns(2)
            prev_bg = b1.form_submit_button("👁 Preview background")
            go = b2.form_submit_button("🔍 Detect peaks", type="primary")
        st.caption("**Preview background** shows raw data, smoothing and background before any peak is detected. "
                   "Detecting again replaces the peak list of the target sample(s).")

    if go or prev_bg:
        ss.pre = {"kalpha2": k2, "k2ratio": k2r, "smooth": sm, "sg_window": sgw, "sg_order": sgo, "bg_method": bgm,
                  "snip_width": snw, "als_lam": alsl, "als_p": alsp, "poly_deg": pdeg, "const_pct": cpct,
                  "n_expected": int(n_exp), "height_pct": h_pct, "prom_pct": pr_pct, "min_sep": msep,
                  "min_width_pts": mwid}
        targets = act if target == "All samples" else [f_sel]
        msgs = []
        result_slot.empty()  # remove the previous output at once
        with result_slot.container(), st.spinner("Processing and detecting peaks…"):
            for f in act:
                try:
                    get_proc(f)
                except Exception as exc:  # noqa: BLE001
                    msgs.append(f"{f['label']}: processing failed — {exc}")
            for f in (targets if go else []):
                if f["uid"] not in ss.proc:
                    continue
                P = ss.proc[f["uid"]]
                det = detect_peaks_n(P["x"], P["y_corr"], int(n_exp), h_pct, pr_pct, msep, mwid)
                ss.peaks[f["uid"]] = peak_table(det["2θ (°)"].to_numpy(float), P, lam)
                ss.setdefault("peaks_saved", {})[f["uid"]] = False  # must be reviewed and saved again
                if n_exp and len(det) < n_exp:
                    msgs.append(f"{f['label']}: only {len(det)} of the {n_exp} expected peaks were found — "
                                "add the missing ones in the table.")
        if go:
            ss.peaks_ver += 1
            ss.pop("lat_preview", None)
            invalidate("results")
        ss["s2a_msgs"] = msgs

    with result_slot.container():
        for m_ in ss.pop("s2a_msgs", []):
            st.warning(m_)
        with card("plot2a"):
            if f_sel["uid"] not in ss.peaks and f_sel["uid"] not in ss.proc:
                st.info("Press **Preview background** to check smoothing and background, then **Detect peaks**. "
                        "You can afterwards delete false peaks or add missing 2θ values.")
            elif f_sel["uid"] not in ss.peaks:
                st.markdown("**Preview — raw data, smoothed curve and background** (no peaks detected yet)")
                peak_chart(get_proc(f_sel), None, "Raw + background", 360)
            else:
                P = get_proc(f_sel)
                tbl = ss.peaks[f_sel["uid"]]
                view = st.radio("Curve", ["Background-subtracted", "Raw + background"], horizontal=True,
                                key="s2_view")
                peak_chart(P, tbl, view, 360)
                n_use = int(tbl["Use"].sum()) if len(tbl) else 0
                st.caption(f"{len(tbl)} peaks found, {n_use} selected for analysis · labels show (hkl) when "
                           "assigned, otherwise the peak number · drag/scroll to zoom.")
        if f_sel["uid"] in ss.peaks:
            P = get_proc(f_sel)
            tbl = ss.peaks[f_sel["uid"]]
            with st.form(f"peaks_form_{f_sel['uid']}"):
                st.markdown("**Select the peaks to analyse** — tick *Use* for every peak to keep, untick false or "
                            "doubtful ones (impurities, noise); add a missing peak by typing its 2θ in the empty last "
                            "row. (hkl) are assigned in Step 2.3.")
                ed = st.data_editor(
                    tbl, num_rows="dynamic", hide_index=True, key=f"pk_{f_sel['uid']}_{ss.peaks_ver}",
                    disabled=["Intensity", "d (Å)", "Ref I (%)", "Phase"],
                    column_config={
                        "Use": st.column_config.CheckboxColumn("Use", width="small"),
                        "2θ (°)": st.column_config.NumberColumn("2θ (°)", format="%.4f", min_value=0.0, max_value=180.0),
                        "h": st.column_config.NumberColumn("h", step=1, format="%d", width="small"),
                        "k": st.column_config.NumberColumn("k", step=1, format="%d", width="small"),
                        "l": st.column_config.NumberColumn("l", step=1, format="%d", width="small"),
                        "Intensity": st.column_config.NumberColumn("Intensity", format="%.0f"),
                        "Ref I (%)": st.column_config.NumberColumn("Ref I (%)", format="%.1f"),
                    })
                cA, cB = st.columns([2, 1])
                snap = cA.checkbox("Snap 2θ to the nearest local maximum (±0.15°)", True)
                if cB.form_submit_button("💾 Save peak selection", type="primary"):
                    ss.peaks[f_sel["uid"]] = clean_peak_table(ed, P, lam, snap)
                    ss.setdefault("peaks_saved", {})[f_sel["uid"]] = True
                    ss.peaks_ver += 1
                    invalidate("results")
                    st.rerun()

    # ---------------- series: one reference peak list for all samples
    if len(act) > 1:
        with card("series2a"):
            st.markdown("**Series peak list (reference tracking)**")
            with st.form("prop_form"):
                c1, c2, c3 = st.columns([1.5, 1, 1.2])
                ref_lab = c1.selectbox("Reference sample", labels, index=0, help=TIP['Reference sample'])
                win = c2.number_input("Search window ± (° 2θ)", 0.05, 2.0, 0.5, 0.05, help=TIP['Search window ± (° 2θ)'])
                seq = c3.radio("Search centre", ["Reference position", "Previous sample"], horizontal=False,
                               help="'Previous sample' follows a gradual shift along the series.")
                go_prop = st.form_submit_button("Apply the reference peak list to all other samples")
            st.caption("Uses the selected peaks of the reference sample and looks for the same reflection in every "
                       "other sample within the window, so each sample gets the same set of reflections and (hkl).")
        if go_prop:
            fr = next(f for f in act if f["label"] == ref_lab)
            rt = ss.peaks.get(fr["uid"])
            if rt is None or not len(rt):
                st.error("The reference sample has no selected peaks yet.")
            else:
                rt = rt[rt["Use"].astype(bool)].reset_index(drop=True)
                order = [fr] + [f for f in act if f is not fr]
                rpos = rt["2θ (°)"].to_numpy(float)
                prev = rpos.copy()
                for f in order[1:]:
                    P = get_proc(f)
                    pos, use, note = [], [], []
                    cen = prev if seq.startswith("Previous") else rpos
                    cand = detect_peaks_n(P["x"], P["y_corr"], 0, 0.5, 0.5, 0.05, 1)["2θ (°)"].to_numpy(float)
                    mt, target = match_series(rpos, cand, win, cen, snap=0.08)
                    for j, (_, r) in enumerate(rt.iterrows()):
                        if j in mt:
                            p_, how = float(cand[mt[j]]), "maximum"
                        else:
                            p_, how = float(target[j]), "shoulder/shifted"
                        inside = P["x"][0] < p_ < P["x"][-1]
                        pos.append(p_ if inside else r["2θ (°)"])
                        use.append(bool(inside))
                        note.append(f"tracked {how} (Δ = {p_ - r['2θ (°)']:+.3f}°)" if inside else "outside range")
                    hk = [None if pd.isna(r["h"]) else (int(r["h"]), int(r["k"]), int(r["l"])) for _, r in rt.iterrows()]
                    ss.peaks[f["uid"]] = peak_table(pos, P, lam, hk, use, note, rt["Ref I (%)"].to_numpy(float))
                    if seq.startswith("Previous"):
                        prev = np.where(use, pos, prev)
                ss.peaks_ver += 1
                for f in act:
                    ss.setdefault("peaks_saved", {})[f["uid"]] = True
                invalidate("results")
                st.success(f"Reference list ({len(rt)} peaks) applied to {len(order) - 1} sample(s).")
                st.rerun()

    withp = [f for f in act if f["uid"] in ss.peaks and len(ss.peaks[f["uid"]])]
    if len(withp) > 1:
        with st.expander("Preview — series overview (all samples with their selected peaks)", expanded=True):
            series_overview_chart(withp, 140 + 70 * len(withp))
            st.caption("Normalised background-subtracted patterns, stacked. Check that the same reflections are marked "
                       "in every sample before continuing.")
    missing = [f["label"] for f in act if f["uid"] not in ss.peaks]
    if missing:
        st.info("Samples without a peak list yet: " + ", ".join(missing))




# =============================================================================
# STAGE 3 — ANALYSIS & FITTING
# =============================================================================
def analyse_sample(f, tbl, P, fp, lam, system, phases=None):
    out = {"warnings": [], "error": None, "fit_df": None, "size_df": None, "wh": None, "lat": None, "nr": None,
           "row": {}}
    use = tbl[tbl["Use"].astype(bool) & tbl["2θ (°)"].notna()].sort_values("2θ (°)").reset_index(drop=True)
    if not len(use):
        out["error"] = "No peaks selected in Stage 2."
        return out
    x = P["x"]
    ydat = P["y_corr"] if fp["fit_smoothed"] else P["y_corr_unsmoothed"]
    centers = use["2θ (°)"].to_numpy(float)
    step = float(np.median(np.diff(x)))
    heights = np.array([max(float(np.max(ydat[(x >= c - 0.05) & (x <= c + 0.05)], initial=0)), 1.0) for c in centers])
    if fp["fwhm0"] > 0:
        widths = np.full(len(centers), fp["fwhm0"])
    else:
        idx = np.clip(np.searchsorted(x, centers), 1, len(x) - 2)
        # snap each index to the local maximum (peak_widths returns 0 at a non-maximum point,
        # which would collapse the fitting window and leave the local background undetermined)
        ysn, hw = P["y_corr"], max(3, int(round(0.06 / step)))
        idx = np.array([max(1, min(len(x) - 2, i - hw + int(np.argmax(ysn[max(0, i - hw):i + hw + 1]))
                                   if i - hw >= 0 else int(np.argmax(ysn[:i + hw + 1]))))
                        for i in idx])
        try:
            widths = np.maximum(peak_widths(np.clip(P["y_corr"], 0, None), idx, rel_height=0.5)[0] * step, 2 * step)
        except Exception:  # noqa: BLE001
            widths = np.full(len(centers), 0.2)
        widths = np.where(np.isfinite(widths) & (widths < 3.0), widths, 0.2)
    df, env, fbg, comps = fit_peaks(x, ydat, centers, heights, widths, fp["profile"], fp["win_factor"], fp["bg_local"],
                                    fp.get("max_shift", 0.10))
    df["h"], df["k"], df["l"] = use["h"].to_numpy(), use["k"].to_numpy(), use["l"].to_numpy()
    df["Phase"] = use["Phase"].fillna("").astype(str).to_numpy() if "Phase" in use else ""
    df["Ref I (%)"] = use["Ref I (%)"].to_numpy(float)
    # phases: the primary phase (Phase 1) gives size/strain averages, W–H and the main lattice; every other
    # phase gets its own lattice refinement; impurity peaks are fitted (for deconvolution) but never averaged
    phases = phases or [{"name": "Phase 1", "system": system}]
    p1 = phases[0]["name"]
    phc = df["Phase"].astype(str)
    single = len(phases) == 1
    in_p1 = ((phc == p1) | ((phc == "") & single)).to_numpy() if "Phase" in df else np.ones(len(df), bool)
    with np.errstate(all="ignore"):
        df.insert(3, "d (Å)", lam / (2 * np.sin(np.radians(df["2θ (°)"] / 2))))
    out.update(fit_df=df, env=env, fit_bg=fbg, comps=comps, ydat=ydat)
    ms_ = fp.get("max_shift", 0.10)
    drift = [f"{c:.2f}°" for c, t in zip(centers, df["2θ (°)"]) if abs(t - c) >= 0.95 * ms_]
    if drift:
        out["warnings"].append("Fitted centre reached the allowed shift limit for peak(s) at " + ", ".join(drift) +
                               " — probably an unresolved doublet or shoulder: add the second peak in Stage 2.")
    nbad = int((~df["Fit OK"]).sum())
    if nbad:
        out["warnings"].append(f"{nbad} peak fit(s) did not converge — starting values were kept.")
    calcs = fp["calcs"]
    tth = df["2θ (°)"].to_numpy(float)
    b_obs = (df["FWHM (°)"] if fp["breadth"] == "FWHM" else df["Integral breadth (°)"]).to_numpy(float)
    beta = corrected_breadth(b_obs, fp["b_inst"], fp["b_corr"])
    if fp["b_inst"] > 0 and np.isnan(beta).any():
        out["warnings"].append(f"{int(np.isnan(beta).sum())} peak(s) narrower than the instrumental broadening "
                               "were skipped.")
    th = np.radians(tth / 2)
    br = np.radians(beta)
    with np.errstate(all="ignore"):
        D = np.where(br > 0, fp["K"] * lam / (br * np.cos(th)) / 10.0, np.nan)
    sdf = pd.DataFrame({"Peak": df["Peak"], "2θ (°)": tth,
                        "(hkl)": [hkl_text((int(a), int(b), int(c))) if pd.notna(a) and pd.notna(b) and pd.notna(c)
                                  else "" for a, b, c in zip(df["h"], df["k"], df["l"])],
                        "Phase": [p_ if p_ else (p1 if single else "") for p_ in phc],
                        "d (Å)": df["d (Å)"], f"β obs, {fp['breadth']} (°)": b_obs, "β corrected (°)": beta,
                        "β (rad)": br})
    with np.errstate(all="ignore"):
        if calcs["sch"]:
            sdf["D Scherrer (nm)"] = D
        if calcs["strain"]:
            sdf["ε (micro-strain)"] = br / (4 * np.tan(th))
        if calcs["disl"]:
            sdf["δ (×10¹⁵ m⁻²)"] = 1e3 / D ** 2
        if calcs["tc"]:
            rI = df["Ref I (%)"].to_numpy(float)
            ratio = np.where(np.isfinite(rI) & (rI > 0), df["Height"].to_numpy(float) / rI, np.nan)
            if np.isfinite(ratio).sum() >= 2:
                sdf["TC(hkl)"] = ratio / np.nanmean(ratio)
            else:
                out["warnings"].append("Texture coefficient needs ≥ 2 peaks indexed from a CIF (Ref I).")
    out["size_df"] = sdf
    if calcs["wh"]:
        try:
            wh = williamson_hall(tth[in_p1], beta[in_p1], fp["K"], lam, min_peaks=3)  # primary phase only
        except Exception as exc:  # noqa: BLE001
            wh = {"ok": False, "msg": f"Williamson–Hall could not be evaluated ({exc})."}
        if wh["ok"]:
            out["wh"] = wh
            if wh["msg"]:
                out["warnings"].append(wh["msg"])
        else:
            out["warnings"].append("Insufficient peaks for calculation — " + wh["msg"])
    lat = None
    out["lat_phases"] = {}
    if calcs["lat"]:
        hk = df[["h", "k", "l"]]
        has_hkl = hk.notna().all(axis=1) & ~((hk.fillna(0) == 0).all(axis=1))
        if has_hkl.sum() == 0:
            out["warnings"].append("Lattice parameters: no peaks have (hkl) — assign them in Stage 2.")
        for k_ph, ph in enumerate(phases):
            sel = has_hkl & ((phc == ph["name"]) | ((phc == "") & single))
            if sel.sum() == 0:
                continue
            sys_ph = ph.get("system") or system
            H = hk[sel].astype(int).to_numpy()
            try:
                lt = refine_lattice(sys_ph, H, tth[sel.to_numpy()], lam, fp["refine_zero"], fp.get("cohen", False))
                lt["H"], lt["tth_obs"], lt["rows"] = H, tth[sel.to_numpy()], df["Peak"][sel].to_numpy()
                lt["system"], lt["phase"] = sys_ph, ph["name"]
                out["lat_phases"][ph["name"]] = lt
                if k_ph == 0:
                    lat = lt
                    out["lat"] = lt
            except ValueError as exc:
                out["warnings"].append(f"Insufficient peaks for calculation — {ph['name']} lattice parameters: {exc}")
            except Exception as exc:  # noqa: BLE001
                out["warnings"].append(f"Insufficient peaks for calculation — the {ph['name']} lattice refinement "
                                       f"failed ({exc}).")
    if calcs["nr"] and lat is not None:
        if system == "Cubic" and lat["n"] >= 3:
            th_ = np.radians(lat["tth_obs"] / 2)
            a_i = lam / (2 * np.sin(th_)) * np.sqrt(np.sum(lat["H"] ** 2, axis=1))
            nrx = 0.5 * (np.cos(th_) ** 2 / np.sin(th_) + np.cos(th_) ** 2 / th_)
            try:
                fit = np.polyfit(nrx, a_i, 1)
                out["nr"] = {"x": nrx, "a": a_i, "fit": fit}
            except (ValueError, np.linalg.LinAlgError):
                out["warnings"].append("Nelson–Riley fit failed.")
        else:
            out["warnings"].append("Nelson–Riley needs a cubic system and ≥ 3 indexed peaks.")
    # ---- summary row
    row = {"Sample": f["label"], "File": f["name"]}
    row[ss.setup["series_label"] or "Series value"] = f.get("series")
    row.update({"Formula": f.get("formula") or "", "M (g/mol)": f.get("M_used"), "Z": z_used(f),
                "Crystal system": system, "Space group": ss.sym.get("space_group", ""),
                "Peaks used": len(df)})
    if lat is not None:
        for nm in system_param_names(system):
            k_ = {"a": 0, "b": 1, "c": 2, "α": 3, "β": 4, "γ": 5}[nm]
            unit = "Å" if k_ < 3 else "°"
            row[f"{nm} ({unit})"] = lat["cell"][k_]
            row[f"σ {nm} ({unit})"] = lat["err"][k_]
        if system in ("Tetragonal", "Hexagonal", "Trigonal (hexagonal axes)"):
            row["c/a"] = lat["cell"][2] / lat["cell"][0]
        row["V (Å³)"] = lat["cell"][6]
        row["σ V (Å³)"] = lat["err"][6]
        row["Zero shift (°)"] = lat["zero"]
        row["RMS Δ2θ (°)"] = lat["rms"]
        row["Reflections in refinement"] = lat["n"]
        row["Lattice method"] = lat.get("method", "")
        if calcs["rho"]:
            if f.get("M_used"):
                row["ρx (g/cm³)"] = z_used(f) * f["M_used"] / (N_AVOGADRO * lat["cell"][6] * 1e-24)
            else:
                out["warnings"].append("X-ray density skipped — no molar mass for this sample (Stage 1).")
    if out["nr"] is not None:
        row["a₀ Nelson–Riley (Å)"] = float(out["nr"]["fit"][1])
    for k_ph, ph in enumerate(phases[1:], start=1):
        lt = out["lat_phases"].get(ph["name"])
        if lt is not None:
            for nm in system_param_names(lt["system"]):
                k_ = {"a": 0, "b": 1, "c": 2, "α": 3, "β": 4, "γ": 5}[nm]
                row[f"{ph['name']}: {nm} ({'Å' if k_ < 3 else '°'})"] = lt["cell"][k_]
            row[f"{ph['name']}: V (Å³)"] = lt["cell"][6]
    if len(phases) > 1:
        row["Phases"] = ", ".join(f"{ph['name']} ({ph.get('label') or ph.get('system', '')})" for ph in phases)
    row["Impurity peaks"] = int((phc == IMPURITY).sum())
    if "D Scherrer (nm)" in sdf:
        v = sdf["D Scherrer (nm)"].to_numpy(float)[in_p1]
        v = v[np.isfinite(v)]
        if len(v):
            row["D Scherrer mean (nm)"] = float(np.mean(v))
            row["D Scherrer SD (nm)"] = float(np.std(v, ddof=1)) if len(v) > 1 else np.nan
            row["D Scherrer median (nm)"] = float(np.median(v))
            q1_, q3_ = np.percentile(v, [25, 75])
            row["D Scherrer IQR/2 (nm)"] = float((q3_ - q1_) / 2)
            if calcs["disl"]:
                row["δ from mean D (×10¹⁵ m⁻²)"] = 1e3 / float(np.mean(v)) ** 2
    if "ε (micro-strain)" in sdf:
        v = sdf["ε (micro-strain)"].to_numpy(float)[in_p1]
        v = v[np.isfinite(v)]
        if len(v):
            row["ε mean (Stokes–Wilson)"] = float(np.mean(v))
    if out["wh"] is not None:
        row["D W–H (nm)"] = out["wh"]["D_nm"]
        row["σ D W–H (nm)"] = out["wh"]["se_D_nm"]
        row["ε W–H"] = out["wh"]["strain"]
        row["σ ε W–H"] = out["wh"]["se_strain"]
        row["R² W–H"] = out["wh"]["R2"]
    if calcs["cry"]:
        tr_ = getattr(np, "trapezoid", None) or np.trapz
        tot = tr_(np.clip(P["y_smooth"], 0, None), P["x"])
        net = tr_(np.clip(P["y_corr"], 0, None), P["x"])
        row["Crystallinity index (%)"] = 100 * net / tot if tot > 0 else np.nan
    out["row"] = row
    return out


def summary_frame():
    rows = [ss.results[f["uid"]]["row"] for f in active_files()
            if f["uid"] in ss.results and ss.results[f["uid"]].get("row")]
    return pd.DataFrame(rows)


def stage3():
    act = [f for f in active_files() if f["uid"] in ss.peaks and len(ss.peaks[f["uid"]])]
    if not act:
        st.warning("Validate the peaks of at least one sample in Stage 2 first.")
        nav(prev_i=1)
        return
    if ss.get("ack_sig") != stage3_signature():
        st.info("**Review the Stage 2 summary first.** A pop-up lists which critical parameters are set and what a "
                "missing one changes; press **Acknowledge & Proceed** to open Stage 3.")
        missing = [f["label"] for f in act if n_hkl(f)[0] == 0]
        if missing:
            st.warning("No (hkl) assigned for: " + ", ".join(missing) + " — lattice parameters need them "
                       "(Stage 2 → Step 2D).")
        c1, c2 = st.columns([1, 3])
        if c1.button("Review summary", type="primary", key="s3_review"):
            transition_dialog()
        elif not ss.get("s3_dialog_shown") == stage3_signature():
            ss["s3_dialog_shown"] = stage3_signature()
            transition_dialog()
        nav(prev_i=1)
        return
    lam, _, _ = wavelengths()
    system = ss.sym.get("system") or "Cubic"
    labels = [f["label"] for f in act]
    if ss.results and ss.results_ver != ss.peaks_ver:
        st.warning("The peak lists or settings changed after the last calculation — press **Calculate** again.")

    if ss.get("s3_msg"):
        st.info(ss.pop("s3_msg"))
    with st.expander("Preview — validated peaks that will be fitted", expanded=not ss.results):
        psel = st.selectbox("Sample", labels, key="s3_pre_sel", help=TIP['Sample']) if len(labels) > 1 else labels[0]
        fp_ = next(f for f in act if f["label"] == psel)
        tb = ss.peaks[fp_["uid"]]
        peak_chart(get_proc(fp_), tb[tb["Use"].astype(bool)], "Background-subtracted", 280)
        st.caption(f"{int(tb['Use'].sum())} peaks will be fitted · crystal system **{system}** · "
                   f"{int(tb['h'].notna().sum())} peaks have (hkl) for the lattice refinement.")

    fp = ss.fit
    with st.form("fit_form"):
        c1, c2, c3 = st.columns(3)
        with c1:
            st.markdown("**Profile fitting**")
            profs = ["Pseudo-Voigt", "Gaussian", "Lorentzian"]
            prof = st.radio("Profile function", profs, index=profs.index(fp["profile"]), horizontal=True)
            winf = st.slider("Fit window (× FWHM each side)", 1.0, 6.0, float(fp["win_factor"]), 0.25)
            fw0 = st.slider("Initial FWHM guess (°; 0 = estimate)", 0.0, 2.0, float(fp["fwhm0"]), 0.01)
            bgl_opts = ["Constant", "Linear", "None"]
            bgl = st.selectbox("Local background under peaks", bgl_opts, index=bgl_opts.index(fp["bg_local"]), help=TIP['Local background under peaks'])
            fsm = st.checkbox("Fit the smoothed curve", fp["fit_smoothed"])
            mshift = st.slider("Max. centre shift from the Stage-2 position (°)", 0.02, 0.5,
                               float(fp.get("max_shift", 0.10)), 0.01,
                               help="Keeps each fitted peak on the reflection you validated (important for doublets).")
        with c2:
            st.markdown("**Size & strain**")
            K = st.select_slider("Scherrer constant K", [0.89, 0.9, 0.94, 1.0], value=fp["K"], help=TIP['Scherrer constant K'])
            bopts = ["FWHM", "Integral breadth"]
            brd = st.radio("Breadth used", bopts, index=bopts.index(fp["breadth"]), horizontal=True)
            binst = st.number_input("Instrumental broadening (° 2θ)", 0.0, 1.0, float(fp["b_inst"]), 0.005, format="%.4f", help=TIP['Instrumental broadening (° 2θ)'])
            corr_opts = ["Gaussian (β² = β²obs − β²inst)", "Lorentzian (β = βobs − βinst)",
                         "Geometric mean (Voigt approx.)", "None"]
            bcor = st.selectbox("Broadening correction", corr_opts, index=corr_opts.index(fp["b_corr"]), help=TIP['Broadening correction'])
            rz = st.checkbox("Refine 2θ zero-shift in lattice fit", fp["refine_zero"])
            coh_opts = {"Plain linear least squares": False, "Cohen — drift term if significant": "auto",
                        "Cohen — drift term always": True}
            coh_inv = {v: k for k, v in coh_opts.items()}
            coh = st.selectbox("Lattice refinement", list(coh_opts), index=list(coh_opts).index(
                coh_inv.get(fp.get("cohen", False), list(coh_opts)[0])),
                help="Cohen's method solves the linear normal equations directly — unique global minimum, no "
                     "starting values. The drift term D·10·sin²2θ absorbs diffractometer errors (specimen "
                     "displacement, absorption). Ignored when the zero shift is refined.")
            st.caption(f"Crystal system: **{system}** (Stage 2) · λ = {lam:.6f} Å")
        with c3:
            st.markdown("**Calculations**")
            calcs = {k: st.checkbox(lab, fp["calcs"].get(k, dv)) for k, lab, dv in CALC_DEFS}
        go = st.form_submit_button("▶ Calculate", type="primary")
    if go:
        ss.fit = {"profile": prof, "win_factor": winf, "fwhm0": fw0, "bg_local": bgl, "fit_smoothed": fsm,
                  "max_shift": mshift, "K": K, "breadth": brd, "b_inst": binst, "b_corr": bcor, "refine_zero": rz,
                  "cohen": coh_opts[coh], "calcs": calcs}
        if calcs["lat"]:
            # lattice parameters without a CIF: index from the crystal system when Stage 2 assigned no (hkl)
            need = [f for f in act if not ss.peaks[f["uid"]].loc[ss.peaks[f["uid"]]["Use"].astype(bool), "h"].notna().any()]
            if need:
                tol_ = float(ss.sym.get("tol", 0.3))
                sg_ = ss.sym.get("space_group", "")
                if not ss.sym.get("system"):
                    sug = suggest_crystal_system(used_positions(need[0]), lam, tol_,
                                                 centring_from_sg(sg_) if sg_ else None)
                    if sug:
                        ss.sym["system"] = system = sug[0]["system"]
                if system in AUTO_INDEX_SYSTEMS:
                    counts, _, _ = assign_hkl(need, SRC_AUTO, system, sg_, tol_, None, lam)
                    ss.peaks_ver += 1
                    update_lattice_preview(need, system, lam)
                    ss["s3_msg"] = (f"No (hkl) had been assigned in Stage 2 — peaks were auto-indexed as **{system}** "
                                    "for the lattice refinement: " + "; ".join(counts) + ".")
        run_analysis(act, lam)
        ss["ack_sig"] = stage3_signature()
        if ss.get("s3_msg"):
            st.info(ss.pop("s3_msg"))
    if not ss.results:
        st.info("Set the fitting parameters and press **Calculate**. Only the peaks validated in Stage 2 are used.")
        nav(prev_i=1, next_i=3 if len(act) > 1 else 4, next_ok=False, hint="Press **▶ Calculate** first.")
        return

    done = [f for f in act if f["uid"] in ss.results and ss.results[f["uid"]].get("fit_df") is not None]
    st.markdown("#### Results — all samples")
    view = size_view_widget("s3")
    summ = summary_frame()
    if len(summ):
        st.dataframe(fmt_df(filter_size(summ, view)), hide_index=True)
    for f in act:
        if ss.results.get(f["uid"], {}).get("error"):
            st.error(f"{f['label']}: {ss.results[f['uid']]['error']}")
    if not done:
        nav(prev_i=1)
        return
    colors = scheme_colors([f["label"] for f in done])
    stamp = ss.results_stamp
    t1, t2, t3, t4 = st.tabs(["Peak fits", "Crystallite size & strain", "Williamson–Hall plots", "Lattice parameters"])
    with t1:
        sel = st.selectbox("Sample", [f["label"] for f in done], key="s3_sel", help=TIP['Sample']) if len(done) > 1 else done[0]["label"]
        f = next(f_ for f_ in done if f_["label"] == sel)
        r = ss.results[f["uid"]]
        for w in r["warnings"]:
            st.warning(w)
        df = r["fit_df"]
        st.dataframe(fmt_df(df, "{:.4f}"), hide_index=True)
        P = get_proc(f)
        zx = st.slider("Zoom (° 2θ)", float(P["x"][0]), float(P["x"][-1]), (float(P["x"][0]), float(P["x"][-1])), 0.1,
                       key=f"z3_{f['uid']}")
        preview(f"fit_{f['uid']}", (stamp, f["uid"], zx), lambda s_: fig_fit(f, zx, s_),
                caption="Observed (○), fitted profiles (shaded), total fit (red) and residual")
    with t2:
        st.latex(r"D=\frac{K\lambda}{\beta\cos\theta}\quad \varepsilon=\frac{\beta}{4\tan\theta}\quad "
                 r"\delta=\frac{1}{D^{2}}\quad \beta\cos\theta=\frac{K\lambda}{D}+4\varepsilon\sin\theta")
        if len(done) > 1:
            xv, xl = series_axis(done)
            ss_ = size_series(summ, view, ss.sch_stat)
            if ss_:
                preview("size3", (stamp, view, ss.sch_stat, xl, tuple(sorted(trend_line_kwargs().items()))),
                        lambda s_: build_trend_figure(xv, [f_["label"] for f_ in done], xl, ss_, s_,
                                                      ylabel_left="Crystallite size (nm)", **trend_line_kwargs()),
                    caption=f"Crystallite size — {view}")
        sel2 = st.selectbox("Per-peak values for", [f["label"] for f in done], key="s3_sz", help=TIP['Per-peak values for']) if len(done) > 1 \
            else done[0]["label"]
        sdf = ss.results[next(f_ for f_ in done if f_["label"] == sel2)["uid"]]["size_df"]
        if view == "Williamson–Hall":
            sdf = sdf[[c for c in sdf.columns if c not in ("D Scherrer (nm)", "δ (×10¹⁵ m⁻²)")]]
        st.dataframe(fmt_df(sdf), hide_index=True)
    with t3:
        items = wh_items(done, colors)
        failed = [f["label"] for f in done if ss.results[f["uid"]].get("wh") is None]
        if failed:
            st.info("No Williamson–Hall result for: " + ", ".join(failed) + " (fewer than 3 usable peaks or W–H "
                    "switched off).")
        if items:
            if len(items) > 1:
                st.markdown("**Combined W–H plot — whole series**")
                preview("wh_comb", (stamp, tuple(colors.values())), lambda s_: build_wh_figure(items, s_))
            st.markdown("**Individual W–H plots**")
            cols = st.columns(2)
            for i, it in enumerate(items):
                with cols[i % 2]:
                    preview(f"wh_{it['label']}", (stamp, it["label"]), lambda s_, it=it: build_wh_figure(
                        [{**it, "color": "#000000", "marker": "o"}], s_), caption=it["label"])
            st.dataframe(fmt_df(pd.DataFrame([{"Sample": it["label"], "D W–H (nm)": it["wh"]["D_nm"],
                                               "σ D (nm)": it["wh"]["se_D_nm"], "ε W–H": it["wh"]["strain"],
                                               "σ ε": it["wh"]["se_strain"], "R²": it["wh"]["R2"],
                                               "Peaks": it["wh"]["n"]} for it in items])), hide_index=True)
    with t4:
        sel3 = st.selectbox("Sample", [f["label"] for f in done], key="s3_lat", help=TIP['Sample']) if len(done) > 1 else done[0]["label"]
        f = next(f_ for f_ in done if f_["label"] == sel3)
        r = ss.results[f["uid"]]
        lat = r.get("lat")
        if lat is None:
            st.info("No lattice refinement for this sample — assign (hkl) in Stage 2 (see messages in *Peak fits*).")
        else:
            names = system_param_names(system)
            cols = st.columns(len(names) + 2)
            lab_ = {"a": (0, "a (Å)"), "b": (1, "b (Å)"), "c": (2, "c (Å)"), "α": (3, "α (°)"), "β": (4, "β (°)"),
                    "γ": (5, "γ (°)")}
            for col, nm in zip(cols, names):
                k_, lb = lab_[nm]
                col.metric(lb, fmt_pm(lat["cell"][k_], lat["err"][k_], 5 if k_ < 3 else 3))
            cols[len(names)].metric("V (Å³)", fmt_pm(lat["cell"][6], lat["err"][6], 3))
            cols[-1].metric("RMS Δ2θ (°)", f"{lat['rms']:.4f}")
            st.latex(LATTICE_FORMULAS[system][0])
            st.dataframe(pd.DataFrame({"Peak": lat["rows"], "(hkl)": [hkl_text(tuple(h_)) for h_ in lat["H"]],
                                       "2θ obs (°)": np.round(lat["tth_obs"], 4),
                                       "2θ calc (°)": np.round(lat["tth_calc"], 4),
                                       "Δ2θ (°)": np.round(lat["resid"], 4),
                                       "d calc (Å)": np.round(lat["d_calc"], 5)}), hide_index=True)
            if r.get("nr") is not None:
                st.markdown(f"**Nelson–Riley a₀ = {r['nr']['fit'][1]:.5f} Å**")
                preview(f"nr_{f['uid']}", (stamp, f["uid"]), lambda s_: build_nr_figure(
                    [{"label": f["label"], "x": r["nr"]["x"], "a": r["nr"]["a"], "fit": r["nr"]["fit"],
                      "color": "#000000", "marker": "s"}], s_))
    st.caption("These are standard previews. Design and download all figures and tables in **⑤ Output & Export**.")
    nav(prev_i=1, next_i=3 if len(act) > 1 else 4, next_ok=ss.results_ver == ss.peaks_ver, hint="Settings changed — press **▶ Calculate** again.")


# =============================================================================
# STAGE 4 — SERIES COMPARISON & TRENDS (previews only)
# =============================================================================
def series_shift_model(ref_pos, cand_pos, window):
    """Shift of a whole pattern relative to the reference: Δ2θ = a + b·tanθ (zero offset + lattice change).

    Estimated from unambiguous one-to-one matches of clear maxima; falls back to a constant median shift."""
    ref_pos = np.asarray(ref_pos, float)
    cand_pos = np.asarray(cand_pos, float)
    if not len(ref_pos) or not len(cand_pos):
        return lambda t: np.zeros_like(np.asarray(t, float))
    near = np.array([cand_pos[np.argmin(np.abs(cand_pos - r))] - r for r in ref_pos])
    ok = np.abs(near) <= window
    if ok.sum() == 0:
        return lambda t: np.zeros_like(np.asarray(t, float))
    med = float(np.median(near[ok]))
    # keep matches consistent with the median shift (rejects partner peaks of doublets)
    ok &= np.abs(near - med) <= max(0.5 * window, 0.05)
    tn = np.tan(np.radians(ref_pos[ok] / 2))
    if ok.sum() >= 3 and np.ptp(tn) > 0.05:
        b_, a_ = np.polyfit(tn, near[ok], 1)
        return lambda t: a_ + b_ * np.tan(np.radians(np.asarray(t, float) / 2))
    return lambda t: np.full_like(np.asarray(t, float), med)


def match_series(ref_pos, cand_pos, window, centre_pos=None, snap=None):
    """One-to-one matching of reference peaks to candidate peaks after removing the series shift.

    Returns ({ref_index: cand_index}, predicted positions)."""
    ref_pos = np.asarray(ref_pos, float)
    cand_pos = np.asarray(cand_pos, float)
    centre = ref_pos if centre_pos is None else np.where(np.isfinite(centre_pos), centre_pos, ref_pos)
    if not len(ref_pos):
        return {}, centre
    model = series_shift_model(centre, cand_pos, window)
    target = centre + model(centre)
    if not len(cand_pos):
        return {}, target
    tol = snap if snap else window
    pairs = sorted((abs(cp - t), i, j) for i, t in enumerate(target) for j, cp in enumerate(cand_pos)
                   if abs(cp - t) <= tol)
    used_r, used_c, out = set(), set(), {}
    for _, i, j in pairs:
        if i not in used_r and j not in used_c:
            out[i] = j
            used_r.add(i)
            used_c.add(j)
    return out, target


def run_tracking(samples, ref_uid, window, sequential):
    ref = ss.results[ref_uid]["fit_df"].sort_values("2θ (°)").reset_index(drop=True)
    rpos = ref["2θ (°)"].to_numpy(float)
    rows = []
    prev = rpos.copy()
    for f in samples:
        fd = ss.results[f["uid"]].get("fit_df")
        P = get_proc(f)
        centre = prev if sequential else rpos
        mt, target = match_series(rpos, fd["2θ (°)"].to_numpy(float) if fd is not None else [], window, centre,
                                  snap=max(window / 2.5, 0.05))
        for j, rp in ref.iterrows():
            hkl = "" if pd.isna(rp["h"]) else hkl_text((int(rp["h"]), int(rp["k"]), int(rp["l"])))
            rec = {"Ref peak": j + 1, "(hkl)": hkl, "2θ ref (°)": rp["2θ (°)"], "Sample": f["label"],
                   "Series value": f.get("series"), "2θ (°)": np.nan, "σ 2θ (°)": np.nan, "FWHM (°)": np.nan,
                   "Height": np.nan, "Source": "not found"}
            if j in mt:
                k = mt[j]
                rec.update({"2θ (°)": float(fd["2θ (°)"].iloc[k]), "σ 2θ (°)": float(fd["σ 2θ (°)"].iloc[k]),
                            "FWHM (°)": float(fd["FWHM (°)"].iloc[k]), "Height": float(fd["Height"].iloc[k]),
                            "Source": "fitted peak"})
            else:
                p_, h_ = track_peak(P["x"], P["y_corr"], target[j], max(window / 2.5, 0.05))
                if np.isfinite(p_):
                    rec.update({"2θ (°)": p_, "Height": h_, "Source": "data maximum"})
            rec["Δ2θ vs ref (°)"] = rec["2θ (°)"] - rp["2θ (°)"]
            rows.append(rec)
            if sequential and np.isfinite(rec["2θ (°)"]):
                prev[j] = rec["2θ (°)"]
    return pd.DataFrame(rows)


def trend_line_kwargs(o=None):
    """Line type + B-spline settings for build_trend_figure (per-figure options o, else the shared setting)."""
    o = o or {}
    return {"line": o.get("line", ss.get("trend_line", TREND_LINES[0])),
            "bs_s": float(o.get("bs_s", ss.get("trend_bs_s", 0.3))),
            "bs_k": int(o.get("bs_k", ss.get("trend_bs_k", 3)))}


def trend_line_controls(key):
    """Shared 'Line Type' selector of the series trend graphs (Stage 4; also the default in Stage 5)."""
    c1, c2, c3 = st.columns([1.6, 1.4, 1])
    cur = ss.get("trend_line", TREND_LINES[0])
    ss.trend_line = c1.selectbox("Line Type", TREND_LINES, index=TREND_LINES.index(cur), key=f"{key}_line",
                                 help="How the points of every trend graph are joined: straight segments, an "
                                      "interpolating cubic spline (make_interp_spline), a smoothing B-spline "
                                      "(splrep → BSpline) or markers only.")
    bs = ss.trend_line == TREND_LINES[2]
    ss.trend_bs_s = c2.select_slider("B-spline smoothing s (× m·var y)", [0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0,
                                                                          1.5, 2.0],
                                     value=ss.get("trend_bs_s", 0.3), key=f"{key}_bss", disabled=not bs,
                                     help="Smoothing factor of splrep: s = value × (number of points) × variance of "
                                          "y. 0 = the curve passes through every point; larger = smoother.")
    ss.trend_bs_k = c3.selectbox("B-spline degree k", [1, 2, 3, 4, 5], index=[1, 2, 3, 4, 5].index(
        int(ss.get("trend_bs_k", 3))), key=f"{key}_bsk", disabled=not bs,
        help="Degree of the B-spline (3 = cubic; lowered automatically to points − 1). A spline needs more points than "
             "k + 1 to smooth: for 4–5 samples choose k = 1 or 2.")


def stage4():
    samples = [f for f in active_files() if f["uid"] in ss.results and ss.results[f["uid"]].get("fit_df") is not None]
    if not samples:
        st.warning("Run **Calculate** in Stage 3 first.")
        nav(prev_i=2)
        return
    if ss.results_ver != ss.peaks_ver:
        st.warning("Results are out of date — press **Calculate** in Stage 3 again.")
    if len(samples) < 2:
        st.info("Series trends need two or more analysed samples. With a single sample, continue to "
                "**⑤ Output & Export**.")
        nav(prev_i=2, next_i=4)
        return
    labels = [f["label"] for f in samples]
    colors = scheme_colors(labels)
    summ = summary_frame()
    stamp = ss.results_stamp

    st.markdown("#### Peak tracking")
    with st.form("track_form"):
        c1, c2, c3 = st.columns([1.5, 1, 1.5])
        ref_lab = c1.selectbox("Reference sample", labels, index=0, help=TIP['Reference sample'])
        win = c2.number_input("Window ± (° 2θ)", 0.05, 2.0, 0.5, 0.05, help=TIP['Window ± (° 2θ)'])
        mode = c3.radio("Search centre", ["Reference position (fixed)", "Previous sample (sequential)"])
        go = st.form_submit_button("Track peaks", type="primary")
    if go:
        fr = next(f for f in samples if f["label"] == ref_lab)
        ss.track = {"df": run_tracking(samples, fr["uid"], win, mode.startswith("Previous")), "stamp": stamp,
                    "ref": ref_lab, "win": win}
    ensure_tracking(samples)
    tdf = ss.track["df"]
    st.caption(f"Reference: **{ss.track['ref']}** · each reflection is searched within ±{ss.track['win']:g}° after "
               "removing the common pattern shift (Δ2θ = a + b·tanθ), so close doublets are not swapped.")
    wide = tdf.pivot_table(index=["Ref peak", "(hkl)", "2θ ref (°)"], columns="Sample", values="2θ (°)",
                           aggfunc="first").reindex(columns=labels).reset_index()
    st.dataframe(fmt_df(wide, "{:.4f}"), hide_index=True)

    c1, c2, c3 = st.columns([1, 1.4, 1.6])
    slab = ss.setup["series_label"] or "Series value"
    have_series = all(f.get("series") is not None for f in samples)
    xmode = c1.selectbox("x-axis", ([slab] if have_series else []) + ["Sample order"], key=f"s4_x_{have_series}", help=TIP['x-axis'])
    xv, xl = series_axis(samples, xmode)
    opts, strongest = major_peak_options()
    major = c2.selectbox("Major peak", opts, index=strongest, key="s4_major", help=TIP['Major peak'])
    jpk = int(major.split(":")[0])
    with c3:
        view = size_view_widget("s4")
    mp = peak_rows(tdf, jpk, labels)

    trend_line_controls("s4")
    TL = trend_line_kwargs()
    tsig = tuple(sorted(TL.items()))
    tA, tB, tC, tD = st.tabs(["Peak shift", "Lattice parameters", "Crystallite size", "Micro-strain"])
    with tA:
        c1, c2 = st.columns(2)
        with c1:
            preview("shift", (stamp, ss.track["win"], ss.track["ref"], jpk, xl, tsig), lambda s_: build_trend_figure(
                xv, labels, xl, [{"y": mp["2θ (°)"].to_numpy(float), "yerr": mp["σ 2θ (°)"].to_numpy(float),
                                  "label": "2θ (°)", "color": "#000000", "marker": "o"}], s_,
                ylabel_left="2θ (degrees)", **TL), caption=f"Position of peak {major.split(':', 1)[1].strip()}")
        with c2:
            yv = mp["2θ (°)"].to_numpy(float)
            centre = float(np.nanmean(yv)) if np.isfinite(yv).any() else float(mp["2θ ref (°)"].iloc[0])
            items = [{"label": f["label"], "x": get_proc(f)["x"], "y": get_proc(f)["y_corr"], "color": colors[f["label"]],
                      "pos": float(mp.loc[f["label"], "2θ (°)"])} for f in samples]
            preview("overlay", (stamp, ss.track["win"], ss.track["ref"], jpk), lambda s_: build_peak_overlay(
                items, centre, 1.5, s_), caption="Zoom on the peak (normalised; dashed = tracked position)")
        st.dataframe(mp[["2θ (°)", "σ 2θ (°)", "Δ2θ vs ref (°)", "FWHM (°)", "Source"]]
                     .style.format({"2θ (°)": "{:.4f}", "σ 2θ (°)": "{:.4f}", "Δ2θ vs ref (°)": "{:+.4f}",
                                    "FWHM (°)": "{:.4f}"}, na_rep="—"))
    with tB:
        latcols = [c for c in ["a (Å)", "b (Å)", "c (Å)", "α (°)", "β (°)", "γ (°)", "c/a", "V (Å³)",
                               "a₀ Nelson–Riley (Å)", "ρx (g/cm³)"] if c in summ]
        if not latcols:
            st.info("No lattice parameters — assign (hkl) in Stage 2 and tick *Lattice parameters* in Stage 3.")
        else:
            cols = st.columns(2)
            for i, c in enumerate([c for c in latcols if c in ("a (Å)", "b (Å)", "c (Å)", "V (Å³)", "c/a",
                                                                 "ρx (g/cm³)")]):
                with cols[i % 2]:
                    preview(f"lat_{c}", (stamp, c, xl, tsig), lambda s_, c=c: build_trend_figure(
                        xv, labels, xl, lattice_series(summ, [c]), s_, **TL), caption=c)
            st.dataframe(fmt_df(summ[["Sample"] + [c for c in summ.columns if c in latcols or
                                                   (c.startswith("σ ") and c[2:] in latcols)]]), hide_index=True)
    with tC:
        ser = size_series(summ, view, ss.sch_stat)
        if not ser:
            st.info("No crystallite sizes for the chosen method — tick Scherrer / Williamson–Hall in Stage 3.")
        else:
            preview("size4", (stamp, view, ss.sch_stat, xl, tsig), lambda s_: build_trend_figure(
                xv, labels, xl, ser, s_, ylabel_left="Crystallite size (nm)", **TL), caption=f"Crystallite size — {view}")
            st.dataframe(fmt_df(filter_size(summ[["Sample"] + [c for c in SCH_COLS + WH_COLS if c in summ]], view)),
                         hide_index=True)
            if "D W–H (nm)" in summ and summ["D W–H (nm)"].isna().any() and view != "Scherrer":
                st.caption("Missing W–H values: fewer than 3 usable peaks or a negative intercept for that sample.")
    with tD:
        ser = strain_series(summ, view)
        if not ser:
            st.info("No strain values for the chosen method.")
        else:
            preview("strain4", (stamp, view, xl, tsig), lambda s_: build_trend_figure(
                xv, labels, xl, ser, s_, ylabel_left="Micro-strain ε (×10$^{-3}$)", **TL), caption="Micro-strain")
    st.caption("Standard previews. Design and download these trends in **⑤ Output & Export → A · Publication graphs**.")
    nav(prev_i=2, next_i=4)


# =============================================================================
# STAGE 5 — OUTPUT & EXPORT (all design + all downloads live here)
# =============================================================================
FIG_TYPES = ["Single XRD pattern", "Stacked series XRD patterns", "Peak fit", "Williamson–Hall — combined series",
             "Williamson–Hall — individual sample", "Williamson–Hall — panel of all samples", "Trend — peak shift",
             "Trend — peak overlay (zoom)", "Trend — lattice parameters", "Trend — crystallite size",
             "Trend — micro-strain", "Trend — custom parameters", "Nelson–Riley plot"]


def design_figure(key, sig, builder, basename):
    """Publication preview at the chosen design + high-resolution export."""
    full = hashlib.md5(repr((sig, sorted(ss.style.items()), sorted(ss.get("custom_colors", {}).items()),
                             imp_sig())).encode()).hexdigest()
    c = ss.figcache.get("dz_" + key)
    if not c or c["sig"] != full:
        try:
            fig = builder(ss.style)
        except Exception as exc:  # noqa: BLE001
            st.warning(f"This figure cannot be drawn: {exc}")
            return
        c = {"sig": full, "png": fig_to_bytes(fig, "PNG", 110), "export": None, "legend": legend_entries(fig)}
        plt.close(fig)
        ss.figcache["dz_" + key] = c
    ss.figcache["legent_" + key] = c.get("legend", [])
    st.image(c["png"])
    c1, c2, c3, c4 = st.columns([1, 1.4, 1, 1.4])
    fmt = c1.selectbox("Format", ["TIFF", "PNG", "JPEG", "PDF", "SVG"], key="dz_fmt", help=TIP['Format'])
    dpi = c2.select_slider("Resolution (DPI)", [300, 400, 500, 600], value=600, key="dz_dpi",
                           disabled=fmt in ("PDF", "SVG"), help=TIP['Resolution (DPI)'])
    c3.write("")
    if c3.button("Prepare file", key=f"dz_prep_{key}", type="primary"):
        with st.spinner("Rendering high-resolution figure…"):
            fig = builder(ss.style)
            c["export"] = (fmt, dpi, fig_to_bytes(fig, fmt, dpi))
            plt.close(fig)
    ex = c.get("export")
    c4.write("")
    if ex and ex[0] == fmt and (ex[1] == dpi or fmt in ("PDF", "SVG")):
        c4.download_button(f"⬇ Download {fmt}", ex[2], file_name=f"{basename}.{EXT[fmt]}", mime=MIME[fmt],
                           key=f"dz_dl_{key}")


# ------------------------------------------------------------------ wizard breadcrumbs (not clickable)
def breadcrumb(items, current, done, small=False):
    """HTML breadcrumb: ✓ done · ● current · 🔒 not yet reachable. Navigation is only by the Back/Proceed buttons."""
    parts = []
    for i, lab in enumerate(items):
        if i == current:
            cls, icon = "cur", "●"
        elif done[i]:
            cls, icon = "done", "✓"
        else:
            cls, icon = "todo", "🔒"
        parts.append(f'<span class="bc-item {cls}"><span class="bc-ico">{icon}</span>{lab}</span>')
    sep = '<span class="bc-sep">›</span>'
    st.markdown(f'<div class="xrd-bc{" small" if small else ""}">{sep.join(parts)}</div>', unsafe_allow_html=True)


def stage_done_flags():
    act = active_files()
    s1 = bool(ss.files) and onboarding_done() and ss.setup_saved
    s2 = bool(act) and all(n_hkl(f)[0] > 0 for f in act) and ss.get("ack_sig") == stage3_signature()
    s3 = bool(ss.results) and ss.results_ver == ss.peaks_ver
    s4 = ss.track is not None or len(act) <= 1
    return [s1, s2, s3, s4, False]


# ------------------------------------------------------------------ symmetry-aware trial-cell editor
CELL_KEYS = ["a", "b", "c", "al", "be", "ga"]
CELL_LABELS = ["a (Å)", "b (Å)", "c (Å)", "α (°)", "β (°)", "γ (°)"]


def cell_free(system):
    """Independent cell parameters of a crystal system (the others follow from the symmetry)."""
    return {"Cubic": {"a"}, "Tetragonal": {"a", "c"}, "Orthorhombic": {"a", "b", "c"},
            "Hexagonal": {"a", "c"}, "Trigonal (hexagonal axes)": {"a", "c"},
            "Trigonal (rhombohedral axes)": {"a", "al"},
            "Monoclinic (b-unique, β ≠ 90°)": {"a", "b", "c", "be"},
            "Monoclinic (c-unique, γ ≠ 90°)": {"a", "b", "c", "ga"}}.get(system, set(CELL_KEYS))


def constrain_cell(system, cell):
    """Apply the symmetry rules of a crystal system to a cell [a, b, c, α, β, γ]."""
    a, b, c, al, be, ga = [float(v) for v in cell[:6]]
    if system == "Cubic":
        return [a, a, a, 90.0, 90.0, 90.0]
    if system == "Tetragonal":
        return [a, a, c, 90.0, 90.0, 90.0]
    if system == "Orthorhombic":
        return [a, b, c, 90.0, 90.0, 90.0]
    if system in ("Hexagonal", "Trigonal (hexagonal axes)"):
        return [a, a, c, 90.0, 90.0, 120.0]
    if system == "Trigonal (rhombohedral axes)":
        al = al if 30 < al < 120 and abs(al - 90) > 1e-6 else 60.0
        return [a, a, a, al, al, al]
    if system and system.startswith("Monoclinic (b"):
        be = be if abs(be - 90) > 1e-6 and abs(be - 120) > 1e-6 else 95.0
        return [a, b, c, 90.0, be, 90.0]
    if system and system.startswith("Monoclinic (c"):
        ga = ga if abs(ga - 90) > 1e-6 and abs(ga - 120) > 1e-6 else 95.0
        return [a, b, c, 90.0, 90.0, ga]
    return [a, b, c, al, be, ga]


def _store(target="sym"):
    """Where a symmetry/cell editor writes: ss.sym (primary phase) or one entry of ss.phases ('p0', 'p1', …)."""
    if target == "sym":
        return ss.sym
    return ss.phases[int(target[1:])]


def current_trial(target="sym"):
    return list(_store(target).get("trial") or [5.0, 5.0, 5.0, 90.0, 90.0, 90.0])


def _sync_cell_keys(prefix, cell):
    for k_, v_ in zip(CELL_KEYS, cell):
        ss[f"{prefix}_{k_}"] = float(v_)


def _on_system_change(prefix, sys_key, target="sym", cell_prefix=None):
    system = ss[sys_key]
    real = system if system in SYSTEMS else None
    st_ = _store(target)
    st_["system"] = real
    cell = constrain_cell(real, current_trial(target)) if real else current_trial(target)
    st_["trial"] = cell
    _sync_cell_keys(cell_prefix or prefix, cell)
    invalidate("results")


def _on_cell_change(prefix, system, target="sym"):
    raw = [ss.get(f"{prefix}_{k_}", v_) for k_, v_ in zip(CELL_KEYS, current_trial(target))]
    cell = constrain_cell(system, raw) if system in SYSTEMS else raw
    _store(target)["trial"] = cell
    _sync_cell_keys(prefix, cell)


def system_select(prefix, label="Crystal system", options=None, required_placeholder=False, target="sym",
                  cell_prefix=None):
    """Crystal-system selector; changing it immediately resets the trial-cell defaults and lock states."""
    opts = options or ([SYS_AUTO] + SYSTEMS)
    if required_placeholder:
        opts = ["— select —"] + [o for o in opts if o != "— select —"]
    key = f"{prefix}_sys"
    cur = _store(target).get("system")
    want = cur if cur in opts else (ss.get(key) if ss.get(key) in opts else opts[0])
    if cur is None and ss.get(key) == SYS_AUTO and SYS_AUTO in opts:
        want = SYS_AUTO
    ss[key] = want
    return st.selectbox(label, opts, key=key, on_change=_on_system_change,
                        args=(prefix, key, target, cell_prefix or f"{prefix}cell"), help=TIP["Crystal system"])


def cell_editor(prefix, system, caption=None, target="sym", disabled=False):
    """Trial-cell inputs: independent parameters editable, symmetry-fixed ones shown locked."""
    cell = constrain_cell(system, current_trial(target)) if system in SYSTEMS else current_trial(target)
    _store(target)["trial"] = cell
    _sync_cell_keys(prefix, cell)
    free = cell_free(system) if system in SYSTEMS else set(CELL_KEYS)
    cols = st.columns(6)
    rel = {"b": "= a", "c": "= a", "al": "= 90°", "be": "= 90°", "ga": "= 90°"}
    if system in ("Hexagonal", "Trigonal (hexagonal axes)"):
        rel["ga"] = "= 120°"
    if system == "Trigonal (rhombohedral axes)":
        rel.update({"be": "= α", "ga": "= α"})
    for i, (k_, lab) in enumerate(zip(CELL_KEYS, CELL_LABELS)):
        locked = k_ not in free
        lo, hi = (0.5, 100.0) if i < 3 else (30.0, 150.0)
        cols[i].number_input(lab + (f" {rel.get(k_, '')}" if locked else ""), lo, hi, step=0.001 if i < 3 else 0.01,
                             format="%.4f" if i < 3 else "%.2f", key=f"{prefix}_{k_}", disabled=locked or disabled,
                             on_change=_on_cell_change, args=(prefix, system, target),
                             help=("Fixed by the symmetry of the crystal system." if locked else TIP[lab]))
    if caption:
        st.caption(caption)
    return current_trial(target)


# ------------------------------------------------------------------ formula / doping-series helpers (UI)
def series_order(files):
    """Samples in series order: by the value pre-filled from the file names when all are present, else by name."""
    if files and all(f.get("series") is not None for f in files) and len({f["series"] for f in files}) == len(files):
        return sorted(files, key=lambda f: f["series"])
    return sorted(files, key=lambda f: f["name"])


def apply_formula_series(files, base, xs, set_series=True):
    """Give every sample its own formula (x substituted) and the resulting molar mass."""
    for f, x in zip(series_order(files), xs):
        f["formula"] = substitute_x(base, x)
        f["dop_x"] = float(x)
        f["base_formula"] = base
        f["M"] = None
        if set_series:
            f["series"] = float(x)
        resolve_mass(f)
    if set_series:
        ss.setup["series_label"] = ss.setup.get("series_label") or "x"


# ------------------------------------------------------------------ mandatory onboarding after an upload
def onboarding_done():
    return bool(ss.files) and ss.get("onboard_sig") == ss.upload_sig


def _onboard_apply(payload):
    good = [f for f in ss.files if f["x"] is not None]
    mode = payload["mode"]
    if mode == "same":
        for f in good:
            f["formula"] = payload["formula"]
            f["M"] = payload["M"]
            f.pop("dop_x", None)
            resolve_mass(f)
    elif mode == "series":
        apply_formula_series(good, payload["base"], payload["xs"])
    else:  # different samples, no formula → manual molar mass per sample
        for f in good:
            f["formula"] = ""
            f["M"] = payload["masses"].get(f["name"])
            resolve_mass(f)
    for f in good:
        f["Z"] = payload["Z"] or f.get("Z")
    system = payload["system"]
    inf = sg_info(payload["sg"]) if payload["sg"] else None
    ss.sym.update({"system": None if system == SYS_AUTO else system,
                   "space_group": inf["hm"] if inf and inf["valid"] else ""})
    if ss.sym["system"]:
        ss.sym["trial"] = constrain_cell(ss.sym["system"], current_trial())
    ss.setup["radiation"] = payload["rad"]
    if RADIATION.get(payload["rad"]) is None:
        ss.setup["wl_custom"], ss.setup["wl2_custom"] = float(payload["wl"]), float(payload["wl"])
    ss.setup_saved = True
    ss["onboard_sig"] = ss.upload_sig
    ss["stage"] = STAGES[0]
    ss["s1_msg"] = ("Setup complete — check the sample table below (each sample has its own molar mass), then press "
                    "**Proceed** at the bottom.")
    invalidate("proc")


@st.dialog("Set up the analysis", width="large")
def onboarding_dialog():
    good = [f for f in ss.files if f["x"] is not None]
    n = len(good)
    st.markdown(f"**{n} pattern(s) loaded:** " + ", ".join(f["name"] for f in good[:6]) + (" …" if n > 6 else ""))
    st.caption("Required before the analysis can start. Everything can be changed later in Stage 1.")

    # ---- 1. symmetry (+ dynamic trial cell)
    st.markdown("**1 · Expected symmetry**")
    cif_sym = None
    if ss.get("cif"):
        try:
            cif_sym = cif_symmetry(read_cif(ss.cif[1]))
        except Exception:  # noqa: BLE001
            cif_sym = None
    if cif_sym and cif_sym[0] in SYSTEMS:
        # a reference CIF was uploaded → its crystal system and space group are applied and locked
        system, sg = cif_sym[0], cif_sym[1] or ""
        sg_bad = False
        st.markdown(f"<div class='xrd-locked-sym'>🔒 <b>From the CIF ({ss.cif[0]}):</b> {system} · space group "
                    f"<b>{sg or '—'}</b> <span>(applied automatically; remove the CIF in the sidebar to choose "
                    f"another symmetry)</span></div>", unsafe_allow_html=True)
    else:
        c1, c2 = st.columns([1.4, 1])
        with c1:
            system = system_select("onb", "Expected symmetry (crystal system) *", required_placeholder=True)
        sg = c2.text_input("Space group (optional)", ss.sym.get("space_group", ""), key="ob_sg",
                           placeholder="e.g. Fd-3m or 227", help="Restricts the allowed reflections (lattice centring, "
                                                             "glide planes, screw axes).")
        sg_bad = bool(sg.strip()) and not sg_info(sg)["valid"]
        if sg_bad:
            c2.caption("⚠️ Unknown space-group symbol.")
    if system in SYSTEMS and not cif_sym:
        with st.expander("Approximate cell (optional) — inputs follow the symmetry rules", expanded=False):
            cell_editor("onbcell", system)

    # ---- 2. composition and molar mass
    st.markdown("**2 · Composition and molar mass**")
    same_opts = ["Yes — every sample has the same formula", "No — a doping / composition series (formula with x)"]
    if n > 1:
        same = st.radio("Are all samples the exact same formula?", same_opts, key="ob_same", horizontal=True,
                        help="Choose 'No' for a series such as CexFe2-xO4 with x = 0, 0.1, 0.2 …")
    else:
        same = same_opts[0]
    payload = {"system": system, "sg": sg.strip(), "rad": None, "wl": None, "Z": None}
    mass_ok = False
    if same == same_opts[0]:
        c3, c4 = st.columns([1.4, 1])
        f0 = next((f.get("formula") for f in good if f.get("formula")), "")
        formula = c3.text_input("Chemical formula", f0, key="ob_formula", placeholder="e.g. Sb2O4, NiFe2O4",
                                help="If given, the molar mass is calculated from it (standard atomic weights). "
                                     "Leave blank to type the molar mass yourself.")
        try:
            m_formula = molar_mass_from_formula(formula) if formula.strip() else None
        except ValueError:
            m_formula = None
            c3.caption("⚠️ Formula not recognised — check the element symbols.")
        if m_formula:
            c4.markdown(f"<div class='xrd-statusline'>M = <b>{m_formula:.3f} g/mol</b> (from formula)</div>",
                        unsafe_allow_html=True)
            payload.update({"mode": "same", "formula": formula.strip(), "M": None})
            mass_ok = True
        else:
            m0 = next((f.get("M") for f in good if f.get("M")), None)
            M = c4.number_input("Molar mass (g/mol) *", 0.0, 100000.0, float(m0 or 0.0), 0.01, format="%.3f",
                                key="ob_M", help="Mass of one formula unit; used for the X-ray density "
                                                 "ρₓ = Z·M/(N_A·V).")
            payload.update({"mode": "same", "formula": "", "M": M if M > 0 else None})
            mass_ok = M > 0
    else:
        c3, c4 = st.columns([1.2, 1.4])
        base = c3.text_input("Base formula with x", ss.get("ob_base_saved", ""), key="ob_base",
                             placeholder="e.g. CexFe2-xO4, Bi1-xLaxFeO3",
                             help="Write each count right after its element symbol, using x for the doping "
                                  "level: x, 1-x, 2-x, 0.5x, 12-2x, (1-x) … Leave blank if you do not want to "
                                  "use a formula — you can then type the molar mass of every sample.")
        default_x = ", ".join(f"{f['series']:g}" for f in series_order(good)) if all(
            f.get("series") is not None for f in good) else ""
        xs_txt = c4.text_input(f"x values, comma-separated ({n} needed)", default_x, key="ob_xs",
                               placeholder="e.g. 0.0, 0.1, 0.2", help="One x value per sample, in the order of the "
                                                                    "table below.")
        order = series_order(good)
        if base.strip():
            try:
                xs = parse_x_list(xs_txt)
                if len(xs) != n:
                    raise ValueError(f"{len(xs)} x value(s) for {n} samples")
                if not formula_has_x(base):
                    raise ValueError("the base formula contains no x")
                rows = series_formulas(base.strip(), xs)
                st.dataframe(pd.DataFrame({"Sample": [f["name"] for f in order], "x": [r_[0] for r_ in rows],
                                           "Formula": [r_[1] for r_ in rows],
                                           "Molar mass (g/mol)": [round(r_[2], 3) for r_ in rows]}),
                             hide_index=True, use_container_width=True)
                payload.update({"mode": "series", "base": base.strip(), "xs": xs})
                mass_ok = True
            except ValueError as exc:
                st.warning(f"⚠️ {exc}")
        else:
            st.caption("No formula: type the molar mass of each sample (the Stage 1 table keeps them editable).")
            mtab = pd.DataFrame({"Sample": [f["name"] for f in order],
                                 "Molar mass (g/mol)": [f.get("M") for f in order]})
            mtab["Molar mass (g/mol)"] = pd.to_numeric(mtab["Molar mass (g/mol)"], errors="coerce")
            ed = st.data_editor(mtab, hide_index=True, disabled=["Sample"], key="ob_mtab", use_container_width=True,
                                column_config={"Molar mass (g/mol)": st.column_config.NumberColumn(
                                    "Molar mass (g/mol)", min_value=0.0, format="%.3f",
                                    help="Mass of one formula unit of this sample.")})
            masses = {nm: float(v) for nm, v in zip(ed["Sample"], ed["Molar mass (g/mol)"]) if pd.notna(v) and v > 0}
            payload.update({"mode": "manual", "masses": masses})
            mass_ok = len(masses) == n
    Z = st.number_input("Z — formula units per unit cell (0 = not known yet)", 0, 512,
                        int(next((f.get("Z") for f in good if f.get("Z")), 0) or 0), 1, key="ob_Z",
                        help="Needed for the X-ray density; e.g. 8 for spinel AB₂O₄, 4 for α-Sb₂O₄.")
    payload["Z"] = int(Z) or None

    # ---- 3. wavelength
    st.markdown("**3 · Wavelength**")
    c6, c7 = st.columns([1.4, 1])
    rk = list(RADIATION.keys())
    rad = c6.selectbox("X-ray source *", rk, index=rk.index(ss.setup["radiation"]) if ss.setup["radiation"] in rk else 0,
                       key="ob_rad", help=TIP["X-ray source"])
    if RADIATION.get(rad) is None:
        wl = c7.number_input("Wavelength λ (Å) *", 0.1, 5.0, 1.5406, 0.0001, format="%.5f", key="ob_wl",
                             help="Wavelength of the radiation used in Å.")
    else:
        wl = RADIATION[rad][0]
        c7.markdown(f"<div class='xrd-statusline'>λ = <b>{wl:.5f} Å</b> (Kα1)</div>", unsafe_allow_html=True)
    meta_wl = next((f["meta"].get("Kα1 (Å)") for f in good if f["meta"].get("Kα1 (Å)")), None)
    if meta_wl and abs(meta_wl - wl) > 2e-4:
        st.warning(f"The data file states λ = {meta_wl} Å, but {wl:.5f} Å is selected.")
    payload.update({"rad": rad, "wl": wl})

    checks = [("Symmetry", system not in ("— select —", None)), ("Molar mass", mass_ok), ("Wavelength", wl > 0),
              ("Space group valid", not sg_bad)]
    st.markdown(" &nbsp; ".join(f"{'✅' if ok else '⬜'} {nm}" for nm, ok in checks), unsafe_allow_html=True)
    ready = all(ok for _, ok in checks)
    if not ready:
        st.caption("Complete the fields marked * (and fix any ⚠️) to unlock **Proceed**.")
    if st.button("Proceed →", type="primary", disabled=not ready, use_container_width=True, key="ob_go",
                 on_click=_onboard_apply, args=(payload,)):
        st.rerun()


STAGE_FUNCS = None  # filled at dispatch time (stage functions are defined further below)


def stage_summary(i):
    """One-line summary of a confirmed stage (shown when the stage is collapsed)."""
    act = active_files()
    lam, _, _ = wavelengths()
    try:
        if i == 0:
            ms = [f"{f['M_used']:.2f}" for f in act if f.get("M_used")]
            return (f"{len(act)} sample(s) · λ = {lam:.5f} Å · 2θ {ss.setup['tth_start']:g}–{ss.setup['tth_end']:g}° · "
                    f"M = {', '.join(ms[:4]) + (' …' if len(ms) > 4 else '') if ms else 'not set'} g/mol")
        if i == 1:
            parts = []
            for ph in ss.get("phases", []):
                parts.append(f"{ph['name']}: {ph.get('label') or ph.get('system') or '—'}"
                             + (f" ({ph['sg']})" if ph.get("sg") else ""))
            n_imp = sum(int((ss.peaks[f["uid"]].get("Phase", pd.Series(dtype=str)) == IMPURITY).sum())
                        for f in act if f["uid"] in ss.peaks)
            n_skip = sum(len(v) for v in (ss.get("skipped_peaks") or {}).values())
            return " · ".join(parts) + (f" · {n_imp} “{imp_label()}” peak(s) (*)" if n_imp else "") + \
                (f" · {n_skip} unindexed peak(s) skipped" if n_skip else "")
        if i == 2:
            summ = summary_frame()
            bits = [f"profile {ss.fit['profile']}"]
            if len(summ) and "a (Å)" in summ:
                bits.append("a = " + ", ".join(f"{v:.4f}" for v in summ["a (Å)"].dropna()[:3]) + " Å")
            if len(summ) and "D Scherrer median (nm)" in summ:
                bits.append("D(Scherrer) = " + ", ".join(f"{v:.1f}" for v in summ["D Scherrer median (nm)"].dropna()[:3])
                            + " nm")
            return " · ".join(bits)
        if i == 3:
            return "single sample — not needed" if len(act) < 2 else (
                "peaks tracked across the series" if ss.track is not None else "trends reviewed")
    except Exception:  # noqa: BLE001
        pass
    return ""


def run_current_stage():
    """Progressive vertical workflow: confirmed stages collapse into a summary with an Edit / Jump back button,
    the active stage is open, later stages are locked. Moving forward is only possible with Confirm."""
    funcs = [stage1, stage2, stage3, stage4, stage5]
    if ss.files and not onboarding_done():
        ss["stage"] = STAGES[0]
    cur = STAGES.index(ss.stage)
    flags = stage_done_flags()
    # live, non-clickable progress tracker: ✓ done · ● current · 🔒 locked (navigation only via Confirm / Edit)
    breadcrumb(STAGES, cur, [flags[i] or i < cur for i in range(len(STAGES))])
    for i, title in enumerate(STAGES):
        if i < cur:
            if i == 3 and len(active_files()) < 2:
                continue
            acc_done(f"main{i}", title, stage_summary(i), goto, (i,))
        elif i == cur:
            with acc_active(f"main{i}", title):
                funcs[i]()
        else:
            again = flags[i] if i < 4 else False
            st.markdown(f"<div class='acc-locked'>🔒 {title}"
                        + (" <span>— completed earlier; confirm the stages above to return</span>" if again else "")
                        + "</div>", unsafe_allow_html=True)
    if ss.files and not onboarding_done():
        onboarding_dialog()


# ------------------------------------------------------------------ CIF export (Stage 5, tab D)
def lattice_for_cif(f, source, lam):
    """(lat dict, reflection list) from Stage 3 results or from the Stage-2 peak positions."""
    system = ss.sym.get("system") or "Cubic"
    if source.startswith("Stage 3"):
        r = ss.results.get(f["uid"], {})
        lat, fd = r.get("lat"), r.get("fit_df")
        if lat is None or fd is None:
            return None, [], system
        hmap = {int(p_): float(h_) for p_, h_ in zip(fd["Peak"], fd["Height"])}
        refl = [{"h": h[0], "k": h[1], "l": h[2], "tth_obs": float(t), "d": lam / (2 * math.sin(math.radians(t / 2))),
                 "I": hmap.get(int(p_))} for h, t, p_ in zip(lat["H"], lat["tth_obs"], lat["rows"])]
        return lat, refl, system
    t = ss.peaks.get(f["uid"])
    if t is None:
        return None, [], system
    u = t[t["Use"].astype(bool) & t["h"].notna() & t["k"].notna() & t["l"].notna()]
    if not len(u):
        return None, [], system
    H = u[["h", "k", "l"]].astype(int).to_numpy()
    try:
        lat = refine_lattice(system, H, u["2θ (°)"].to_numpy(float), lam, drift=ss.fit.get("cohen", False))
    except Exception:  # noqa: BLE001
        return None, [], system
    refl = [{"h": h[0], "k": h[1], "l": h[2], "tth_obs": float(tt), "d": float(d_), "I": float(i_)}
            for h, tt, d_, i_ in zip(H, u["2θ (°)"], u["d (Å)"], u["Intensity"])]
    return lat, refl, system


def cif_export_tab(samples, lam):
    st.markdown("Write a **CIF** with the refined lattice parameters of one sample — for VESTA, Mercury, Rietveld "
                "programs or a database deposition.")
    labels = [f["label"] for f in samples]
    c1, c2 = st.columns([1.2, 2])
    lab = c1.selectbox("Sample", labels, key="cif_sample", help=TIP["Sample"])
    f = next(x for x in samples if x["label"] == lab)
    srcs = ["Stage 3 — fitted peak centres (recommended)", "Stage 2 — selected peak tops"]
    src = c2.radio("Lattice parameters from", srcs, horizontal=True, key="cif_src",
                   help="Stage 3 uses the profile-fitted peak centres (more precise); Stage 2 the peak tops "
                        "selected in Step 2A.")
    lat, refl, system = lattice_for_cif(f, src, lam)
    if lat is None:
        st.warning("Insufficient peaks for calculation — no refined lattice is available for this sample. Assign "
                   "(hkl) in Stage 2, Step 2D (and press Calculate in Stage 3 for the fitted values).")
        return
    tmpl_opts = ["Basic CIF — cell, symmetry and indexed reflections"]
    if ss.cif:
        tmpl_opts.append(f"Reference CIF ({ss.cif[0]}) with the refined cell — keeps the atom positions")
    c1, c2 = st.columns([2, 1])
    tmpl = c1.selectbox("Template", tmpl_opts, key="cif_tmpl",
                        help="The basic template contains no atoms. The reference template copies your reference "
                             "CIF and only replaces its cell parameters, so it can be opened as a full structure.")
    block = c2.text_input("Data block name", safe_name(lab), key="cif_block",
                          help="Name after 'data_' in the CIF (letters, digits, _ . -).")
    rk = ss.setup["radiation"]
    rad_lbl = rk.split(" (")[0].replace("Kα", "K\\a~") + ("~" if "Kα" in rk else "")
    if tmpl.startswith("Basic"):
        txt = build_cif_text(block, lat["cell"], lat["err"], system, ss.sym.get("space_group", ""), lam, refl,
                             formula=f.get("formula", ""), M=f.get("M_used"), Z=z_used(f) if (f.get("Z") or ss.cif) else None,
                             author=analyzed_by(), method=lat.get("method", ""), radiation_label=rad_lbl)
    else:
        raw = ss.cif[1].decode("utf-8", errors="replace")
        txt = update_cif_cell(raw, lat["cell"], lat["err"], f"Sample: {lab}. " + (f"Analyzed by {analyzed_by()}."
                                                                                if analyzed_by() else ""))
    m1, m2, m3, m4 = st.columns(4)
    names = system_param_names(system)
    m1.metric("Crystal system", system.split(" (")[0])
    m2.metric("a (Å)", fmt_su(lat["cell"][0], lat["err"][0]))
    if "c" in names:
        m3.metric("c (Å)", fmt_su(lat["cell"][2], lat["err"][2]))
    m4.metric("V (Å³)", fmt_su(lat["cell"][6], lat["err"][6], 3))
    with st.expander("Preview of the CIF", expanded=False):
        st.code(txt, language=None)
    st.download_button("⬇ Download .cif", txt.encode("utf-8"), file_name=f"{safe_name(block)}.cif",
                       mime="chemical/x-cif", type="primary")
    if tmpl.startswith("Basic"):
        st.caption("The basic CIF holds the cell, space group, symmetry operators and the indexed reflections, but no "
                   "atomic coordinates (they are not determined from peak positions).")


LEG_MODES = ["Automatic (best place)", "Custom position (X, Y)"]


def legend_key(k, i, entry):
    """Widget key of a legend rename box — bound to the entry text, so switching to another sample (other entries)
    shows that sample's default labels instead of the text typed for the previous one."""
    return f"legren{k}_{i}_{hashlib.md5(str(entry).encode()).hexdigest()[:10]}"


def legend_style(ftype):
    """Style additions from the legend editor (read from the widget state of the previous run)."""
    k = f"_{ftype}"
    out = {}
    if not ss.get("legshow" + k, True):
        out["legend_hide"] = True
    if ss.get("legm" + k, LEG_MODES[0]) == LEG_MODES[1]:
        out["legend_pos"] = (float(ss.get("legx" + k, 1.0)), float(ss.get("legy" + k, 1.0)))
    if ss.get("legfs" + k):
        out["legend_fs"] = int(ss.get("legfs" + k))
    if ss.get("legframe" + k):
        out["legend_frame"] = True
    ren = {}
    for i, e in enumerate(ss.figcache.get("legent_" + ftype, [])):
        v = (ss.get(legend_key(k, i, e)) or "").strip()
        if v and v != e:
            ren[e] = v
    if ren:
        out["legend_rename"] = ren
    return out


def legend_editor(ftype, o):
    """'Edit legend' panel: show/hide, rename entries, position (X, Y sliders), font size, frame."""
    k = f"_{ftype}"
    ents = ss.figcache.get("legent_" + ftype, [])
    with st.expander("✏️ Edit legend", expanded=bool(ents)):
        if not ents:
            if ftype in ("Single XRD pattern", "Stacked series XRD patterns") and o.get("lmode") != "Legend":
                st.caption("This figure has no legend — set *Sample label = Legend* in the figure options.")
            else:
                st.caption("This figure type has no legend.")
            return
        c1, c2, c3 = st.columns([1, 1.2, 1])
        c1.checkbox("Show legend", True, key="legshow" + k)
        c2.radio("Placement", LEG_MODES, key="legm" + k)
        c3.checkbox("Frame around legend", False, key="legframe" + k)
        custom = ss.get("legm" + k, LEG_MODES[0]) == LEG_MODES[1]
        c1, c2, c3 = st.columns([1.2, 1.2, 1])
        c1.slider("Legend X Position", 0.0, 1.0, 1.0, 0.01, key="legx" + k, disabled=not custom,
                  help="0 = against the left axis, 1 = against the right axis.")
        c2.slider("Legend Y Position", 0.0, 1.0, 1.0, 0.01, key="legy" + k, disabled=not custom,
                  help="0 = against the bottom axis, 1 = against the top of the plot.")
        c3.number_input("Font size (pt)", 6, 36, int(ss.style["fs"]) - 1, key="legfs" + k, help=TIP['Font size (pt)'])
        st.markdown("**Rename entries**")
        cols = st.columns(min(3, len(ents)))
        for i, e in enumerate(ents):
            cols[i % len(cols)].text_input(f"“{e}”", e, key=legend_key(k, i, e))
        st.caption("Changes are applied to the preview immediately and to every exported file.")


def unindexed_controls(samples):
    """Global design controls of the unindexed (impurity) peaks — figures, legends and Excel/CSV tables."""
    n_imp = sum(int((ss.results[f["uid"]]["fit_df"].get("Phase", pd.Series(dtype=str)) == IMPURITY).sum())
                for f in samples)
    with st.container(border=True, key="card_unidx"):
        st.markdown(f"**Unindexed peaks (*)** — {n_imp} peak(s) in the analysed samples. These settings apply to "
                    "every figure, legend and exported table.")
        c1, c2, c3 = st.columns([1.2, 1.6, 2])
        ss.imp_show = c1.toggle("Show unindexed peak markers (*)", value=imp_show(), key="w_imp_show",
                                disabled=not n_imp,
                                help="Draw a '*' above every unindexed peak and list it in the phase key.")
        lab = c2.text_input("Label of the unindexed peaks", value=imp_label(), key="w_imp_label", max_chars=40,
                            disabled=not n_imp,
                            help="Name used in the graph key, the legends and the Phase column / column titles of "
                                 "the Excel and CSV tables (e.g. Impurity, Unknown, Phase 2, Fe₂O₃).")
        ss.imp_label = lab.strip() or IMPURITY
        if ss.get("imp_choice") == IMP_CHOICES[3]:
            c3.caption("Unindexed peaks were skipped in Stage 2 and are excluded from every result.")
        elif not n_imp:
            c3.caption("No unindexed peaks — every selected peak belongs to a phase.")


def figure_builder(ftype, o, samples, summ, colors, cif_pack):
    """(builder, basename, legend style) of one publication figure for the options o — used by the Stage 5 preview
    and by the figure package, so the package always reproduces exactly what is shown on screen."""
    labels = [f["label"] for f in samples]
    builder, basename = None, "XRD_figure"
    bysample = {f["label"]: f for f in samples}
    if ftype == "Single XRD pattern":
        fsel = [bysample[o["sample"]]]
        builder = lambda s_: fig_pattern(fsel, s_, o, colors, cif_pack)  # noqa: E731
        basename = f"XRD_{safe_name(o['sample'])}"
    elif ftype == "Stacked series XRD patterns":
        builder = lambda s_: fig_pattern(samples, s_, o, colors, cif_pack)  # noqa: E731
        basename = "XRD_series_stacked"
    elif ftype == "Peak fit":
        builder = lambda s_: fig_fit(bysample[o["sample"]], o["zx"], s_)  # noqa: E731
        basename = f"Peak_fit_{safe_name(o['sample'])}"
    elif ftype == "Williamson–Hall — combined series":
        it = wh_items(samples, colors)
        builder = (lambda s_: build_wh_figure(it, s_)) if it else None
        basename = "WH_series_combined"
    elif ftype == "Williamson–Hall — individual sample":
        it = [i_ for i_ in wh_items(samples, colors) if i_["label"] == o["sample"]]
        builder = (lambda s_: build_wh_figure([{**it[0], "color": "#000000", "marker": "o"}], s_)) if it else None
        basename = f"WH_{safe_name(o['sample'])}"
    elif ftype == "Williamson–Hall — panel of all samples":
        it = wh_items(samples, colors)
        builder = (lambda s_: build_wh_grid(it, s_, o.get("ncols", 2))) if it else None
        basename = "WH_series_panel"
    elif ftype == "Nelson–Riley plot":
        r_ = ss.results[bysample[o["sample"]]["uid"]]
        builder = (lambda s_: build_nr_figure([{"label": o["sample"], "x": r_["nr"]["x"], "a": r_["nr"]["a"],
                                                "fit": r_["nr"]["fit"], "color": "#000000", "marker": "s"}], s_)) \
            if r_.get("nr") is not None else None
        basename = f"Nelson_Riley_{safe_name(o['sample'])}"
    elif ftype.startswith("Trend"):
        xv, _xl = series_axis(samples, o.get("x"))
        xlab = o.get("xlab") or _xl
        ylab = o.get("ylab", "")
        TL5 = trend_line_kwargs(o)
        if ftype in ("Trend — peak shift", "Trend — peak overlay (zoom)"):
            jpk = int(o["peak"].split(":")[0])
            mp = peak_rows(ss.track["df"], jpk, labels)
            if ftype == "Trend — peak shift":
                sr = [{"y": mp["2θ (°)"].to_numpy(float), "yerr": mp["σ 2θ (°)"].to_numpy(float), "label": "2θ (°)",
                       "color": "#000000", "marker": "o"}]
                builder = lambda s_: build_trend_figure(xv, labels, xlab, sr, s_, ylabel_left=ylab or "2θ (degrees)",  # noqa: E731
                                                        **TL5)
                basename = f"Peak_shift_{jpk}"
            else:
                yv = mp["2θ (°)"].to_numpy(float)
                ctr = float(np.nanmean(yv)) if np.isfinite(yv).any() else float(mp["2θ ref (°)"].iloc[0])
                its = [{"label": f["label"], "x": get_proc(f)["x"], "y": get_proc(f)["y_corr"],
                        "color": colors[f["label"]], "pos": float(mp.loc[f["label"], "2θ (°)"])} for f in samples]
                builder = lambda s_: build_peak_overlay(its, ctr, o["half"], s_, o["off"],  # noqa: E731
                                                        ylabel=ylab or "Normalised intensity (a.u.)")
                basename = f"Peak_overlay_{jpk}"
        elif ftype == "Trend — crystallite size":
            sr = size_series(summ, o["view"], o["stat"], o["ebar"])
            builder = (lambda s_: build_trend_figure(xv, labels, xlab, sr, s_, ylabel_left=ylab or "Crystallite size (nm)",
                                                     **TL5)) if sr else None
            basename = "Crystallite_size_trend"
        elif ftype == "Trend — micro-strain":
            sr = strain_series(summ, o["view"])
            builder = (lambda s_: build_trend_figure(xv, labels, xlab, sr, s_, ylabel_left=ylab or "Micro-strain ε (×10$^{-3}$)",
                                                     **TL5)) if sr else None
            basename = "Microstrain_trend"
        else:
            L = lattice_series(summ, o.get("left", []))
            R = None if o.get("right", "None") == "None" else [{**lattice_series(summ, [o["right"]])[0],
                                                                "color": "#C0392B", "marker": "s"}]
            if L or R:
                builder = lambda s_: build_trend_figure(xv, labels, xlab, L or R, s_, R if L else None,  # noqa: E731
                                                        ylabel_left=ylab, **TL5)
            basename = "Lattice_trend" if ftype.endswith("lattice parameters") else "Parameter_trend"
    leg_style = legend_style(ftype)
    if builder is not None and leg_style:
        _base_builder = builder
        builder = lambda s_: _base_builder({**s_, **leg_style})  # noqa: E731
    return builder, basename, leg_style


def sample_select(ftype, labels, o):
    """Keyed 'Sample' selector of a Stage 5 figure form: the choice survives every rerun and drives the legend editor."""
    key = f"fo_sample_{hashlib.md5(ftype.encode()).hexdigest()[:8]}"
    if ss.get(key) not in labels:
        ss[key] = o.get("sample") if o.get("sample") in labels else labels[0]
    return st.selectbox("Sample", labels, key=key, help=TIP['Sample'])


def figure_defaults(ftype, samples, summ, has_refs):
    """Default options of a figure type (identical to the defaults of the Stage 5 option forms)."""
    labels = [f["label"] for f in samples]
    single = ftype.startswith("Single")
    tr = (float(ss.setup["tth_start"]), float(ss.setup["tth_end"]))
    if ftype in ("Single XRD pattern", "Stacked series XRD patterns"):
        return {"sample": labels[0], "raw": True, "sm": False, "bs": False, "bg": False,
                "norm": "None" if single else "Max = 1", "off": 0.6, "hkl_all": len(samples) <= 3, "lw": DEFAULT_LW,
                "hkl": True, "rot": 90, "hfs": DEFAULT_HKL_FS, "lmode": "Legend" if single else "Text beside pattern",
                "ref": bool(has_refs), "hide_y": not single, "xr": tr}
    if ftype in ("Peak fit", "Williamson–Hall — individual sample", "Nelson–Riley plot"):
        d = {"sample": labels[0]}
        if ftype == "Peak fit":
            P0 = get_proc(samples[0])
            d["zx"] = (float(P0["x"][0]), float(P0["x"][-1]))
        return d
    if ftype == "Williamson–Hall — panel of all samples":
        return {"ncols": 2}
    if ftype.startswith("Trend"):
        slab = ss.setup["series_label"] or "Series value"
        have_series = all(f.get("series") is not None for f in samples)
        d = {"x": slab if have_series else "Sample order", "xlab": slab if have_series else "Sample",
             "line": ss.get("trend_line", TREND_LINES[0]), "bs_s": ss.get("trend_bs_s", 0.3),
             "bs_k": int(ss.get("trend_bs_k", 3)), "half": 1.5, "off": 0.0, "view": ss.size_view,
             "stat": ss.sch_stat, "ebar": True, "ylab": ""}
        if ss.track is not None:
            popts, strongest = major_peak_options()
            d["peak"] = popts[strongest]
        if ftype == "Trend — lattice parameters":
            lc = [c for c in ["a (Å)", "b (Å)", "c (Å)", "c/a", "V (Å³)", "a₀ Nelson–Riley (Å)", "ρx (g/cm³)"] if c in summ]
            d["left"] = lc[:1]
            d["right"] = "c (Å)" if "c (Å)" in lc else ("V (Å³)" if "V (Å³)" in lc else "None")
        if ftype == "Trend — custom parameters":
            numcols = [c for c in summ.columns if summ[c].dtype.kind in "fi" and not c.startswith("σ ")
                       and c not in ("Z", "Peaks used", "Reflections in refinement", "M (g/mol)",
                                     ss.setup["series_label"] or "Series value")]
            d["left"], d["right"] = numcols[:1], "None"
        return d
    return {}


def figure_package_sig():
    """Signature of everything that changes the figures (results, design, per-figure options, legends)."""
    leg = {t: legend_style(t) for t in FIG_TYPES}
    return hashlib.md5(repr((ss.results_stamp, imp_sig(), sorted(ss.style.items()),
                             sorted(ss.get("custom_colors", {}).items()),
                             repr(sorted((k, sorted(v.items())) for k, v in ss.get("fig_opts", {}).items())),
                             repr(sorted((k, sorted(v.items())) for k, v in leg.items())),
                             ss.get("trend_line"), ss.get("trend_bs_s"), ss.get("trend_bs_k"),
                             ss.track["stamp"] if ss.track else None)).encode()).hexdigest()


def stage5():
    samples = [f for f in active_files() if f["uid"] in ss.results and ss.results[f["uid"]].get("fit_df") is not None]
    if not samples:
        st.warning("Run **Calculate** in Stage 3 first — everything exported here comes from those results.")
        nav(prev_i=3)
        return
    if ss.results_ver != ss.peaks_ver:
        st.warning("Results are out of date — press **Calculate** in Stage 3 again before exporting.")
    labels = [f["label"] for f in samples]
    summ = summary_frame()
    lam, _, _ = wavelengths()
    ensure_tracking(samples)
    unindexed_controls(samples)
    tabA, tabB, tabC, tabD = st.tabs(["A · Publication graphs", "B · Calculated parameters & Excel",
                                      "C · Rietveld files", "D · CIF file"])
    with tabD:
        cif_export_tab(samples, lam)

    # ------------------------------------------------------------------ A. graphs
    with tabA:
        with st.expander("Design settings — apply to every figure", expanded=False):
            with st.form("design_form"):
                S = ss.style
                c1, c2, c3, c4 = st.columns(4)
                fonts = ["Times New Roman", "Arial", "Cambria", "Calibri", "Helvetica"]
                d_font = c1.selectbox("Font", fonts, index=fonts.index(S["font"]), help=TIP['Font'])
                d_fs = c1.number_input("Tick-label size (pt)", 6, 32, int(S["fs"]), help=TIP['Tick-label size (pt)'])
                d_fsl = c1.number_input("Axis-label size (pt)", 6, 36, int(S["fs_label"]), help=TIP['Axis-label size (pt)'])
                d_w = c2.number_input("Width (inch)", 2.5, 16.0, float(S["w"]), 0.1, help=TIP['Width (inch)'])
                d_h = c2.number_input("Height (inch)", 2.0, 14.0, float(S["h"]), 0.1, help=TIP['Height (inch)'])
                d_bold = c2.checkbox("Bold axis labels", S["bold_labels"])
                d_alw = c3.number_input("Axis line width", 0.5, 6.0, float(S["axis_lw"]), 0.1, help=TIP['Axis line width'])
                d_tlen = c3.number_input("Tick length", 2.0, 10.0, float(S["tick_len"]), 0.5, help=TIP['Tick length'])
                dirs = ["in", "out", "inout"]
                d_tick = c3.radio("Ticks", dirs, index=dirs.index(S["tick_dir"]), horizontal=True)
                d_minor = c4.checkbox("Minor ticks", S["minor"])
                d_mirror = c4.checkbox("Ticks on all four sides", S["mirror"])
                schemes = ["Distinct", "All black", "Gradient (blue)", "Viridis", "Custom"]
                d_scheme = c4.selectbox("Sample colours", schemes, index=schemes.index(S["scheme"]), help=TIP['Sample colours'])
                st.caption("Custom colours (used when *Sample colours = Custom*)")
                base = scheme_colors(labels)
                pc = st.columns(min(len(labels), 6))
                cust = {lab: pc[i % len(pc)].color_picker(lab, ss.get("custom_colors", {}).get(lab, base[lab]),
                                                          key=f"cc_{i}") for i, lab in enumerate(labels)}
                if st.form_submit_button("Apply design", type="primary"):
                    ss.style = {"font": d_font, "fs": d_fs, "fs_label": d_fsl, "bold_labels": d_bold, "w": d_w,
                                "h": d_h, "axis_lw": d_alw, "tick_dir": d_tick, "tick_len": d_tlen, "minor": d_minor,
                                "mirror": d_mirror, "scheme": d_scheme}
                    ss.custom_colors = cust
        colors = sample_colors(labels)
        ftype = st.selectbox("Figure", FIG_TYPES if len(samples) > 1 else
                             [t for t in FIG_TYPES if not t.startswith(("Stacked", "Trend", "Williamson–Hall — combined",
                                                                         "Williamson–Hall — panel"))], key="s5_type", help=TIP['Figure'])
        info, refs, _ = cif_data(lam, ss.setup["tth_start"], ss.setup["tth_end"])
        cif_pack = {"refs": refs, "name": info["display"]} if refs else None
        left, right = st.columns([1, 2.4], gap="large")
        fo = ss.setdefault("fig_opts", {})
        o = dict(fo.get(ftype, {}))
        builder, basename = None, "XRD_figure"
        with left:
            with st.form(f"opts_{ftype}"):
                if ftype in ("Single XRD pattern", "Stacked series XRD patterns"):
                    single = ftype.startswith("Single")
                    if single:
                        o["sample"] = sample_select(ftype, labels, o)
                    st.markdown("Curves")
                    o["raw"] = st.checkbox("Experimental (raw)", o.get("raw", True))
                    o["sm"] = st.checkbox("Smoothed", o.get("sm", False))
                    o["bs"] = st.checkbox("Background-subtracted", o.get("bs", False))
                    o["bg"] = st.checkbox("Background", o.get("bg", False))
                    norms = ["None", "Max = 1", "Max = 100"]
                    o["norm"] = st.selectbox("Normalisation", norms, index=norms.index(o.get("norm", "None" if single else "Max = 1")), help=TIP['Normalisation'])
                    if not single:
                        o["off"] = st.slider("Y-offset between patterns (× max)", 0.0, 2.0, float(o.get("off", 0.6)), 0.05)
                        o["hkl_all"] = st.checkbox("(hkl) on every pattern", o.get("hkl_all", len(samples) <= 3))
                    o["lw"] = st.slider("Line thickness", 0.3, 5.0, float(o.get("lw", DEFAULT_LW)), 0.1)
                    o["hkl"] = st.checkbox("(hkl) labels above peaks", o.get("hkl", True))
                    o["rot"] = 90 if st.radio("Label orientation", ["Vertical", "Horizontal"],
                                              index=0 if o.get("rot", 90) == 90 else 1, horizontal=True) == "Vertical" else 0
                    o["hfs"] = st.slider("(hkl) font size", 6, 24, int(o.get("hfs", DEFAULT_HKL_FS)))
                    lmodes = ["Text beside pattern", "Legend", "None"]
                    o["lmode"] = st.selectbox("Sample label", lmodes, index=lmodes.index(o.get("lmode", "Legend" if single else lmodes[0])), help=TIP['Sample label'])
                    o["ref"] = st.checkbox("CIF reference panel", o.get("ref", bool(refs)), disabled=not refs)
                    o["hide_y"] = st.checkbox("Hide y-axis values (a.u.)", o.get("hide_y", not single))
                    o["xr"] = st.slider("2θ range", float(ss.setup["tth_start"]), float(ss.setup["tth_end"]),
                                        tuple(o.get("xr", (float(ss.setup["tth_start"]), float(ss.setup["tth_end"])))), 0.5)
                elif ftype == "Peak fit" or ftype == "Williamson–Hall — individual sample" or ftype == "Nelson–Riley plot":
                    o["sample"] = sample_select(ftype, labels, o)
                    if ftype == "Peak fit":
                        P0 = get_proc(next(f for f in samples if f["label"] == o["sample"]))
                        o["zx"] = st.slider("2θ range", float(P0["x"][0]), float(P0["x"][-1]),
                                            tuple(o.get("zx", (float(P0["x"][0]), float(P0["x"][-1])))), 0.1)
                elif ftype == "Williamson–Hall — panel of all samples":
                    o["ncols"] = st.slider("Panels per row", 1, 4, int(o.get("ncols", 2)))
                elif ftype.startswith("Trend"):
                    slab = ss.setup["series_label"] or "Series value"
                    have_series = all(f.get("series") is not None for f in samples)
                    xopts = ([slab] if have_series else []) + ["Sample order"]
                    o["x"] = st.selectbox("x-axis", xopts, index=xopts.index(o["x"]) if o.get("x") in xopts else 0, help=TIP['x-axis'])
                    o["xlab"] = st.text_input("x-axis label", o.get("xlab", slab if have_series else "Sample"))
                    o["line"] = st.selectbox("Line Type", TREND_LINES, index=TREND_LINES.index(
                        o.get("line", ss.get("trend_line", TREND_LINES[0]))), help="How the points are joined: "
                        "straight segments, interpolating cubic spline (make_interp_spline), smoothing B-spline "
                        "(splrep → BSpline) or markers only.")
                    o["bs_s"] = st.select_slider("B-spline smoothing s (× m·var y)", [0.0, 0.05, 0.1, 0.2, 0.3, 0.5,
                                                                                       0.75, 1.0, 1.5, 2.0],
                                                 value=o.get("bs_s", ss.get("trend_bs_s", 0.3)),
                                                 help="Used for 'Smooth (B-Spline)': s = value × m × var(y); "
                                                      "0 = through every point.")
                    o["bs_k"] = st.selectbox("B-spline degree k", [1, 2, 3, 4, 5], index=[1, 2, 3, 4, 5].index(
                        int(o.get("bs_k", ss.get("trend_bs_k", 3)))), help="Used for 'Smooth (B-Spline)' (3 = cubic). A spline needs more points than k + 1 "
                                                "to smooth: for 4–5 samples choose k = 1 or 2.")
                    if ftype in ("Trend — peak shift", "Trend — peak overlay (zoom)"):
                        popts, strongest = major_peak_options()
                        o["peak"] = st.selectbox("Peak", popts, index=popts.index(o["peak"]) if o.get("peak") in popts else strongest, help=TIP['Peak'])
                        if ftype.endswith("(zoom)"):
                            o["half"] = st.slider("Half-width (°)", 0.3, 4.0, float(o.get("half", 1.5)), 0.1)
                            o["off"] = st.slider("Offset between samples", 0.0, 1.5, float(o.get("off", 0.0)), 0.05)
                    if ftype in ("Trend — crystallite size", "Trend — micro-strain"):
                        o["view"] = st.radio("Method", SIZE_VIEWS, index=SIZE_VIEWS.index(o.get("view", ss.size_view)))
                        o["stat"] = st.radio("Scherrer value", ["Median", "Mean"], horizontal=True,
                                             index=["Median", "Mean"].index(o.get("stat", ss.sch_stat)))
                        o["ebar"] = st.checkbox("Error bars", o.get("ebar", True))
                    numcols = [c for c in summ.columns if summ[c].dtype.kind in "fi" and not c.startswith("σ ")
                               and c not in ("Z", "Peaks used", "Reflections in refinement", "M (g/mol)",
                                             ss.setup["series_label"] or "Series value")]
                    if ftype == "Trend — lattice parameters":
                        lc = [c for c in ["a (Å)", "b (Å)", "c (Å)", "c/a", "V (Å³)", "a₀ Nelson–Riley (Å)", "ρx (g/cm³)"] if c in summ]
                        o["left"] = st.multiselect("Left axis", lc, default=[c for c in o.get("left", lc[:1]) if c in lc])
                        ropts = ["None"] + lc
                        r0 = o.get("right", "c (Å)" if "c (Å)" in lc else ("V (Å³)" if "V (Å³)" in lc else "None"))
                        o["right"] = st.selectbox("Right axis", ropts, index=ropts.index(r0) if r0 in ropts else 0, help=TIP['Right axis'])
                    if ftype == "Trend — custom parameters":
                        o["left"] = st.multiselect("Left axis", numcols, default=[c for c in o.get("left", numcols[:1]) if c in numcols])
                        ropts = ["None"] + numcols
                        o["right"] = st.selectbox("Right axis", ropts, index=ropts.index(o["right"]) if o.get("right") in ropts else 0, help=TIP['Right axis'])
                    o["ylab"] = st.text_input("y-axis label (blank = automatic)", o.get("ylab", ""))
                st.form_submit_button("Update figure", type="primary")
            fo[ftype] = o
        builder, basename, leg_style = figure_builder(ftype, o, samples, summ, colors, cif_pack)
        with right:
            if builder is None:
                st.info("Nothing to draw for this figure with the current results.")
            else:
                design_figure(ftype, (ss.results_stamp, repr(sorted(o.items())), tuple(colors.values()),
                                      ss.track["stamp"] if ss.track else None, repr(sorted(leg_style.items()))),
                              builder, basename)
                legend_editor(ftype, o)

        st.markdown("---")
        st.markdown("**Download all standard figures at once**")
        with st.form("allfigs_form"):
            c1, c2, c3 = st.columns([1, 1, 2])
            zf = c1.selectbox("Format", ["TIFF", "PNG", "JPEG"], help=TIP['Format'])
            zd = c2.select_slider("DPI", [300, 400, 500, 600], value=600, help=TIP['DPI'])
            c3.caption("Every figure type — single pattern, peak fit, W–H and Nelson–Riley plot of every sample, "
                       "stacked series, combined and panel W–H plots and all trends — rendered with the options, "
                       "legend settings and design currently active above.")
            go_all = st.form_submit_button("Build figure package (.zip)")
        if go_all:
            with st.spinner("Rendering all figures…"):
                ss.fig_zip = (figure_package_sig(), build_all_figures(samples, summ, colors, cif_pack, zf, zd))
        if ss.get("fig_zip") and ss.fig_zip[0] != figure_package_sig():
            st.info("Figure settings have changed since the package was built — press **Build figure package** again "
                    "to include the changes.")
        elif ss.get("fig_zip"):
            st.download_button("⬇ Figure package (.zip)", ss.fig_zip[1], file_name="XRD_figures.zip",
                               mime="application/zip", type="primary")

    # ------------------------------------------------------------------ B. parameters → Excel
    with tabB:
        st.markdown("Choose what goes into the Excel workbook.")
        with st.form("excel_form"):
            c1, c2, c3 = st.columns(3)
            with c1:
                st.markdown("**Per sample (Summary sheet)**")
                sel_s = {g: st.checkbox(g, dv, key=f"xs_{i}") for i, (g, dv) in enumerate(SUMMARY_GROUPS_DEFAULTS())}
            with c2:
                st.markdown("**Per peak (Peak data sheet)**")
                sel_p = {g: st.checkbox(g, dv, key=f"xp_{i}") for i, (g, dv) in enumerate(PEAK_GROUPS_DEFAULTS())}
            with c3:
                st.markdown("**Extra sheets**")
                sel_x = {g: st.checkbox(g, dv, key=f"xx_{i}") for i, (g, dv) in enumerate(
                    [("Peak tracking (series)", len(samples) > 1), ("Lattice obs – calc", True),
                     ("Processed data (raw, smoothed, background)", False), ("Analysis settings", True)])}
            go_x = st.form_submit_button("Prepare Excel file", type="primary")
        if go_x:
            with st.spinner("Building workbook…"):
                sheets = [(n_, relabel_imp(d_)) for n_, d_ in build_param_sheets(samples, summ, sel_s, sel_p, sel_x)]
                stamp_ = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
                ttl = ["XRD Analysis — calculated parameters",
                       f"{APP_NAME} {VERSION_LABEL} · {ATTRIBUTION} · {stamp_}"]
                if analyzed_by():
                    ttl.append(f"Analyzed by: {analyzed_by()}")
                ss.xlsx = ((ss.results_stamp, imp_sig()), excel_bytes(sheets, ttl),
                           sheets[0][1].to_csv(index=False).encode("utf-8-sig"), [n for n, _ in sheets])
        if ss.get("xlsx") and ss.xlsx[0] != (ss.results_stamp, imp_sig()):
            st.info("The results or the unindexed-peak label changed — press **Prepare Excel file** again.")
        if ss.get("xlsx") and ss.xlsx[0] == (ss.results_stamp, imp_sig()):
            st.success("Sheets: " + ", ".join(ss.xlsx[3]))
            c1, c2 = st.columns(2)
            c1.download_button("⬇ Calculated parameters (.xlsx)", ss.xlsx[1], file_name="XRD_parameters.xlsx",
                               mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet", type="primary")
            c2.download_button("⬇ Summary sheet (.csv)", ss.xlsx[2], file_name="XRD_summary.csv", mime="text/csv")

    # ------------------------------------------------------------------ C. Rietveld
    with tabC:
        with st.form("riet_form"):
            c1, c2, c3 = st.columns(3)
            soft = c1.radio("Format files for", ["FullProf", "GSAS-II"], horizontal=True)
            ext_fp = c2.radio("FullProf extension", [".dat", ".xy"], horizontal=True)
            ext_g2 = c3.radio("GSAS-II extension", [".xye", ".csv"], horizontal=True)
            c4, c5, c6 = st.columns(3)
            inten = c4.selectbox("Intensity", ["Measured (Kα2-stripped if enabled)", "Smoothed"], help=TIP['Intensity'])
            bgr_mode = c5.selectbox("Background points (.bgr)", ["All data points", "Reduced set (60 points)"], help=TIP['Background points (.bgr)'])
            xyhdr = c6.checkbox("Add FullProf 'XYDATA' header (optional)", False,
                                help="Default: plain two columns, no header, as requested.")
            go_r = st.form_submit_button("Prepare Rietveld files", type="primary")
        if go_r:
            ext = ext_fp if soft == "FullProf" else ext_g2
            files = {}
            for f in samples:
                d_, b_ = rietveld_pair(f, soft, ext, inten, None if bgr_mode.startswith("All") else 60, xyhdr)
                files[f"{safe_name(f['label'])}{ext}"] = d_
                files[f"{safe_name(f['label'])}.bgr"] = b_
            ss.riet = (ss.results_stamp, soft, ext, files)
        if ss.get("riet") and ss.riet[0] == ss.results_stamp:
            _, soft_, ext_, files = ss.riet
            st.download_button(f"⬇ All {soft_} files (.zip) — {len(samples)} × {ext_} + {len(samples)} × .bgr",
                               zip_bytes(files), file_name=f"XRD_{soft_.replace('-', '')}_files.zip",
                               mime="application/zip", type="primary")
            first = list(files)[:2]
            c1, c2 = st.columns(2)
            for col, name in zip((c1, c2), first):
                col.markdown(f"**{name}** — first lines")
                col.code("\n".join(files[name].decode().splitlines()[:6]), language="text")
            with st.expander("Download individual files", expanded=False):
                for name, data in files.items():
                    st.download_button(f"⬇ {name}", data, file_name=name, mime="text/plain", key=f"rf_{name}")
        st.caption("**FullProf:** two space-separated columns (2θ, intensity), no header — use `Ins = 10` in the PCR "
                   "file. **GSAS-II:** one `# title` line then 2θ, intensity, σ = √I (space-separated .xye or "
                   "comma-separated .csv; GSAS-II skips `#` lines). **.bgr:** 2θ and background intensity with the same "
                   "delimiter/header style. GSAS-II also needs an instrument-parameter file (.instprm).")
    nav(prev_i=3 if len(samples) > 1 else 2)


# ------------------------------------------------------------------ Stage 5 helpers
def SUMMARY_GROUPS_DEFAULTS():
    v = ss.size_view
    return [("Sample information (series value, formula, M, Z, symmetry)", True),
            ("Lattice parameters a, b, c, angles (± σ)", True), ("Unit-cell volume (± σ) and c/a", True),
            ("X-ray density ρx", True), ("Scherrer crystallite size (mean, median, spread)", v != "Williamson–Hall"),
            ("Williamson–Hall size & strain (± σ, R²)", v != "Scherrer"),
            ("Micro-strain (β/4tanθ, mean)", True), ("Dislocation density", True), ("Nelson–Riley a₀", True),
            ("Refinement quality (zero shift, RMS Δ2θ)", False), ("Crystallinity index", True)]


def PEAK_GROUPS_DEFAULTS():
    v = ss.size_view
    return [("2θ (± σ)", True), ("d-spacing", True), ("(hkl)", True), ("Peak height & area", True),
            ("FWHM (± σ)", True), ("Integral breadth & η", False), ("Scherrer size per peak", v != "Williamson–Hall"),
            ("Micro-strain per peak", True), ("Dislocation density per peak", False), ("Texture coefficient", False)]


def build_param_sheets(samples, summ, sel_s, sel_p, sel_x):
    slab = ss.setup["series_label"] or "Series value"
    gmap = {
        "Sample information (series value, formula, M, Z, symmetry)": ["File", slab, "Formula", "M (g/mol)", "Z",
                                                                       "Crystal system", "Space group", "Peaks used",
                                                                       "Phases", "Impurity peaks"],
        "Lattice parameters a, b, c, angles (± σ)": [c for c in summ.columns if re.match(r"^(σ )?[abcαβγ] \(", c)],
        "Unit-cell volume (± σ) and c/a": ["V (Å³)", "σ V (Å³)", "c/a"],
        "X-ray density ρx": ["ρx (g/cm³)"],
        "Scherrer crystallite size (mean, median, spread)": ["D Scherrer mean (nm)", "D Scherrer SD (nm)",
                                                             "D Scherrer median (nm)", "D Scherrer IQR/2 (nm)"],
        "Williamson–Hall size & strain (± σ, R²)": WH_COLS,
        "Micro-strain (β/4tanθ, mean)": ["ε mean (Stokes–Wilson)"],
        "Dislocation density": ["δ from mean D (×10¹⁵ m⁻²)"],
        "Nelson–Riley a₀": ["a₀ Nelson–Riley (Å)"],
        "Refinement quality (zero shift, RMS Δ2θ)": ["Zero shift (°)", "RMS Δ2θ (°)", "Reflections in refinement"],
        "Crystallinity index": ["Crystallinity index (%)"]}
    cols = ["Sample"] + [c for g, on in sel_s.items() if on for c in gmap[g] if c in summ.columns]
    sheets = [("Summary", summ[list(dict.fromkeys(cols))])]
    pmap = {"2θ (± σ)": ["2θ (°)", "σ 2θ (°)"], "d-spacing": ["d (Å)"], "(hkl)": ["(hkl)", "h", "k", "l"],
            "Peak height & area": ["Height", "Area"], "FWHM (± σ)": ["FWHM (°)", "σ FWHM (°)"],
            "Integral breadth & η": ["Integral breadth (°)", "η (Lorentz fraction)"],
            "Scherrer size per peak": ["D Scherrer (nm)"], "Micro-strain per peak": ["ε (micro-strain)"],
            "Dislocation density per peak": ["δ (×10¹⁵ m⁻²)"], "Texture coefficient": ["TC(hkl)"]}
    rows = []
    for f in samples:
        r = ss.results[f["uid"]]
        fd = r["fit_df"].drop(columns=[c for c in ("Group", "Group R²", "Fit OK", "Ref I (%)") if c in r["fit_df"]])
        sd = r["size_df"][[c for c in r["size_df"].columns if c in ("Peak", "(hkl)", "D Scherrer (nm)",
                                                                    "ε (micro-strain)", "δ (×10¹⁵ m⁻²)", "TC(hkl)")]]
        m = fd.merge(sd, on="Peak", how="left")
        m.insert(0, "Sample", f["label"])
        if f.get("series") is not None:
            m.insert(1, slab, f["series"])
        rows.append(m)
    pk = pd.concat(rows, ignore_index=True)
    for c in ("h", "k", "l"):
        if c in pk:
            pk[c] = pk[c].astype("Int64")
    pcols = ["Sample"] + ([slab] if slab in pk else []) + ["Peak"] + (["Phase"] if "Phase" in pk else []) + \
        [c for g, on in sel_p.items() if on for c in pmap[g] if c in pk.columns]
    sheets.append(("Peak data", pk[list(dict.fromkeys(pcols))]))
    if sel_x.get("Peak tracking (series)") and ss.track is not None:
        tdf = ss.track["df"]
        sheets.append(("Peak tracking", tdf))
        sheets.append(("Tracked 2θ table", tdf.pivot_table(index=["Ref peak", "(hkl)", "2θ ref (°)"], columns="Sample",
                                                           values="2θ (°)", aggfunc="first").reset_index()))
    if sel_x.get("Lattice obs – calc"):
        lt = []
        for f in samples:
            L = ss.results[f["uid"]].get("lat")
            if L is not None:
                lt.append(pd.DataFrame({"Sample": f["label"], "Peak": L["rows"], "(hkl)": [hkl_text(tuple(h_)) for h_ in L["H"]],
                                        "2θ obs (°)": L["tth_obs"], "2θ calc (°)": L["tth_calc"], "Δ2θ (°)": L["resid"],
                                        "d calc (Å)": L["d_calc"]}))
        if lt:
            sheets.append(("Lattice obs-calc", pd.concat(lt, ignore_index=True)))
    if sel_x.get("Processed data (raw, smoothed, background)"):
        used = set()
        for f in samples:
            P = get_proc(f)
            nm = ("Data " + safe_name(f["label"]))[:31]
            while nm in used:
                nm = nm[:27] + f"_{len(used)}"
            used.add(nm)
            sheets.append((nm, pd.DataFrame({"2θ (°)": P["x"], "Raw": P["y_raw"], "Kα2-stripped": P["y_k1"],
                                             "Smoothed": P["y_smooth"], "Background": P["bg"],
                                             "Background-subtracted": P["y_corr"]})))
    if sel_x.get("Analysis settings"):
        lam, _, _ = wavelengths()
        sett = {"Software": f"{APP_NAME} {VERSION_LABEL}", "Analyzed by": analyzed_by() or "—",
                "Developer": DEVELOPER, "Affiliation": AFFILIATION,
                "Contact": CONTACT, "Wavelength (Å)": lam, "2θ range (°)": f"{ss.setup['tth_start']}–{ss.setup['tth_end']}",
                "Crystal system": ss.sym.get("system"), "Space group": ss.sym.get("space_group"),
                "Reference CIF": ss.cif[0] if ss.cif else "—", "Crystallite size shown": ss.size_view}
        sett.update({f"Pre-processing: {k}": v for k, v in ss.pre.items()})
        sett.update({f"Fitting: {k}": v for k, v in ss.fit.items() if k != "calcs"})
        sett.update({f"Calculation: {k}": v for k, v in ss.fit["calcs"].items()})
        sheets.append(("Settings", pd.DataFrame({"Setting": list(sett), "Value": [str(v) for v in sett.values()]})))
    return sheets


def rietveld_pair(f, soft, ext, inten, npts, xyhdr):
    """Data file + matching .bgr for FullProf (2 columns, no header) or GSAS-II (# title + 2θ, I, √I)."""
    P = get_proc(f)
    x = P["x"]
    y = np.clip(P["y_k1"] if inten.startswith("Measured") else P["y_smooth"], 0, None)
    if npts and npts < len(x):
        xb = np.linspace(x[0], x[-1], int(npts))
        bb = np.interp(xb, x, P["bg"])
    else:
        xb, bb = x, P["bg"]
    nl = "\r\n"
    if soft == "FullProf":
        # written with numpy.savetxt: two plain numeric columns, fixed format, single-space separated —
        # no tabs, no hidden characters, no header unless the optional XYDATA block is requested
        buf = io.BytesIO()
        if xyhdr:
            hdr = "\n".join(["XYDATA", f"! {cif_ascii(f['label'])}", f"! {cif_ascii(ATTRIBUTION)}",
                             "! 2theta  intensity", "!", "!"])
            np.savetxt(buf, np.c_[x, y], fmt="%10.5f %10.5f", header=hdr, comments="")
        else:
            np.savetxt(buf, np.c_[x, y], fmt="%10.5f %10.5f")
        data_b = buf.getvalue()
        buf = io.BytesIO()
        np.savetxt(buf, np.c_[xb, bb], fmt="%10.5f %10.5f")
        return data_b, buf.getvalue()
    else:
        d = " " if ext == ".xye" else ","
        title = f"# {f['label']} | {APP_NAME} | lambda = {wavelengths()[0]:.6f} A"
        err = np.where(y > 0, np.sqrt(y), 0.0)
        data = title + nl + nl.join(f"{a:.4f}{d}{b:.3f}{d}{e:.4f}" for a, b, e in zip(x, y, err)) + nl
        bgr = title + " | background" + nl + nl.join(f"{a:.4f}{d}{b:.3f}" for a, b in zip(xb, bb)) + nl
    return data.encode("ascii", errors="replace"), bgr.encode("ascii", errors="replace")


def build_all_figures(samples, summ, colors, cif_pack, fmt, dpi):
    """Figure package (.zip): every figure type with the options currently active in Stage 5 (per-figure options,
    design settings, legend editor, unindexed-peak settings and trend line type). Per-sample figure types are
    rendered for every sample with the same options; figure types never opened use their default options."""
    fo = ss.get("fig_opts", {})
    has_refs = bool(cif_pack)
    per_sample = ["Single XRD pattern", "Peak fit", "Williamson–Hall — individual sample", "Nelson–Riley plot"]
    series = ["Stacked series XRD patterns", "Williamson–Hall — combined series",
              "Williamson–Hall — panel of all samples", "Trend — peak shift", "Trend — peak overlay (zoom)",
              "Trend — lattice parameters", "Trend — crystallite size", "Trend — micro-strain"]
    if "Trend — custom parameters" in fo:
        series.append("Trend — custom parameters")
    jobs = []
    for ftype in per_sample:
        base = {**figure_defaults(ftype, samples, summ, has_refs), **fo.get(ftype, {})}
        for f in samples:
            o = {**base, "sample": f["label"]}
            if ftype == "Peak fit":
                P0 = get_proc(f)
                lo_, hi_ = float(P0["x"][0]), float(P0["x"][-1])
                zx = base.get("zx", (lo_, hi_))
                o["zx"] = (max(lo_, zx[0]), min(hi_, zx[1])) if zx[0] < hi_ and zx[1] > lo_ else (lo_, hi_)
            jobs.append((ftype, o))
    if len(samples) > 1:
        for ftype in series:
            if ftype.startswith("Trend — peak") and ss.track is None:
                continue
            jobs.append((ftype, {**figure_defaults(ftype, samples, summ, has_refs), **fo.get(ftype, {})}))
    out = {}
    for ftype, o in jobs:
        try:
            builder, basename, _ = figure_builder(ftype, o, samples, summ, colors, cif_pack)
            if builder is None:
                continue
            fig = builder(ss.style)
            name = f"{basename}.{EXT[fmt]}"
            i_ = 2
            while name in out:
                name = f"{basename}_{i_}.{EXT[fmt]}"
                i_ += 1
            out[name] = fig_to_bytes(fig, fmt, dpi)
            plt.close(fig)
        except Exception:  # noqa: BLE001
            continue
    return zip_bytes(out)


# ------------------------------------------------------------------ dispatch (only the active stage is rendered)
try:
    run_current_stage()
except Exception as _exc:  # noqa: BLE001 — never show a raw traceback to the user
    st.warning("Insufficient peaks for calculation — or another input problem stopped this step. Check the "
               "selected peaks, the (hkl) assignment and the settings, then try again.")
    with st.expander("Technical details (for bug reports)"):
        import traceback
        st.code("".join(traceback.format_exception(type(_exc), _exc, _exc.__traceback__))[-4000:])
st.markdown(f'<div class="xrd-footer">{APP_NAME} {VERSION_LABEL} · {ATTRIBUTION} · {AFFILIATION}</div>',
            unsafe_allow_html=True)
