# XRD AutoAnalyzer

**Automated X-ray diffraction analysis — from the raw instrument file to refined cells, line-broadening parameters, publication figures and Rietveld-ready files.**

Version **JIT1.0.0** · X-ray diffraction module of *MatSci-AutoAnalyzer*
Developed by **Dr. Jitendra Sambhaji Kounsalye**, Department of Physics, Late Rajkamalji Bharti Arts, Commerce and Smt. Sushilabai R. Bharti Science College, Arni, Dist. Yavatmal (MS), India

![Python](https://img.shields.io/badge/python-3.10%2B-blue)
![Streamlit](https://img.shields.io/badge/streamlit-1.42%2B-red)
![License: MIT](https://img.shields.io/badge/license-MIT-green)

---

## Overview

XRD AutoAnalyzer is an open-source Python application, running locally in a web browser, for the analysis of powder and thin-film X-ray diffraction (XRD) patterns. It is designed for single samples as well as for systematic sample series, such as doping, composition or annealing series.

The interface is a **progressive, auto-locking workflow**. Each stage opens only after the previous one has been confirmed, completed stages collapse into verifiable summaries that can be re-opened at any time, and any upstream change invalidates the dependent results. A mandatory confirmation window precedes every calculation. This enforces the scientific order of a diffraction analysis and prevents downstream errors, which also makes the program well suited to teaching.

| Stage | What happens |
|:---|:---|
| 1 · Data & Setup | Universal file reader, sample table (series value, formula, molar mass, Z), wavelength and 2θ range |
| 2 · Peaks, Phases & Indexing | Background removal, peak detection and validation, series tracking, phase identification and (hkl) assignment, handling of unindexed peaks |
| 3 · Analysis & Fitting | Profile fitting, Scherrer and Williamson–Hall analysis, Cohen lattice refinement, X-ray density |
| 4 · Series & Trends | Peak tracking across the series and trend graphs |
| 5 · Output & Export | Publication figures, Excel/CSV tables, FullProf/GSAS-II files, CIF files |

---

## Features

**Data input**
- Universal reader for text exports with arbitrary headers (.xy, .txt, .dat, .csv, .asc, .prn, .xye, .udf), Bruker DIFFRAC plus .uxd and RAW text exports, Rigaku .ras and binary .raw, and PANalytical .xrdml.
- Batch upload of complete sample series.
- Composition-series formula parser: one formula with x (e.g. `CexFe2-xO4`, `Bi1-xLaxFeO3`) plus a list of x values gives the formula and molar mass of every sample.

**Peaks and phases**
- SNIP, asymmetric least-squares or polynomial background; Savitzky–Golay smoothing; optional Kα2 stripping.
- Prominence-based peak search with an editable, user-validated peak table.
- Tracking of a reference peak list through a series with the shift model Δ(2θ) = a + b·tan θ.
- Sequential multi-phase identification from a built-in library of 16 structure types, a CIF file, the Crystallography Open Database (online) or guess-free auto-indexing from the d-spacings.
- Full space-group reflection conditions (via gemmi).
- Unindexed peaks can be labelled (Impurity, Phase 2, Unknown) and marked with * in all figures, or excluded from the whole analysis.

**Indexing and lattice refinement**
- Constrained global search within ±10 % of the trial cell, with a volume-penalized figure of merit and explicit supercell reduction, so the result does not depend on the starting values and never converges on a doubled cell.
- Cohen's least-squares refinement on the reciprocal metric tensor for all crystal systems, with a significance-tested drift term and propagated standard uncertainties.
- Nelson–Riley extrapolation for cubic cells.

**Line-broadening analysis**
- Constrained pseudo-Voigt, Gaussian or Lorentzian profile fitting of overlapping peak groups.
- Scherrer crystallite size (mean, median, spread), Williamson–Hall size and strain with R², micro-strain, dislocation density and instrumental-broadening correction.

**Output**
- Publication-grade figures (Times New Roman/Arial, black axes, no grid, white background) as TIFF, PNG, JPEG (300–600 dpi), PDF or SVG.
- Fully adjustable design, a legend editor, and phase-coloured (hkl) labels.
- Trend graphs with straight, cubic-spline or smoothing B-spline curves.
- Excel (.xlsx) and CSV export of user-selected parameters, including a sheet with all analysis settings for reproducibility.
- Rietveld-ready data files for **FullProf** (.dat/.xy, written directly from the data arrays) and **GSAS-II** (.xye/.csv).
- CIF files of the refined cells.

---

## Installation

**Requirements:** Python 3.10 or newer and a current web browser. The program runs entirely on your computer; an internet connection is needed only for the optional COD search.

```bash
# 1. Get the code
git clone https://github.com/GITHUB-USERNAME/REPOSITORY-NAME.git
cd REPOSITORY-NAME

# 2. (Recommended) create and activate a virtual environment
python -m venv .venv
# Windows:      .venv\Scripts\activate
# macOS/Linux:  source .venv/bin/activate

# 3. Install the dependencies
pip install -r requirements.txt
```

`gemmi` (complete space-group reflection conditions) and `requests` (COD search) are optional; all other functions work without them.

## Quick start

```bash
streamlit run app_xrd.py
```

The application opens in your browser at http://localhost:8501. Then:

1. Upload one pattern or a whole series in the sidebar. Optionally, upload a reference CIF.
2. Complete the set-up window: crystal system, formula or molar mass, and wavelength.
3. Follow the stages from top to bottom, confirming each one.
4. Download figures, tables, CIF and Rietveld files in Stage 5.

To try the program without your own data, press **"Load a synthetic demo pattern (CeO₂-like)"** in Stage 1.

A complete step-by-step manual is provided in [`docs/User_Guide.md`](docs/User_Guide.md).

---

## Verification tests

The numerical core can be tested without starting the interface:

```bash
python tests/test_verification.py      # or: python -m pytest tests -q
```

The tests use synthetic data with known answers. They check, among other things, the lattice refinement for all crystal systems, independence of the refined cell from the starting values, the reduction of deliberately doubled trial cells, and the Williamson–Hall and Scherrer calculations.

---

## Repository structure

```
app_xrd.py               Main Streamlit application (single self-contained script)
xrd_headless.py          Loads the numerical core without the interface (used by the tests)
tests/                   Numerical verification tests
docs/User_Guide.md       Detailed user guide
requirements.txt         Python dependencies
.streamlit/config.toml   Streamlit settings (light theme)
CITATION.cff             Citation metadata
LICENSE                  MIT licence
```

---

## Citation

If you use XRD AutoAnalyzer in your research, please cite the accompanying article and the software version you used:

> J.S. Kounsalye, XRD AutoAnalyzer: A Progressive-Workflow Python Application for Multi-Phase Indexing, Constrained Cohen Lattice Refinement, Line-Broadening Analysis and Rietveld-Ready Export of X-ray Diffraction Series, *Computer Physics Communications* (submitted, 2026).

Citation metadata are provided in [`CITATION.cff`](CITATION.cff); GitHub shows them under **"Cite this repository"**.

## License

Released under the MIT License — see [`LICENSE`](LICENSE).

## Contact

Dr. Jitendra Sambhaji Kounsalye · kjitendrasa@gmail.com

Bug reports and suggestions are welcome via the GitHub *Issues* page.
