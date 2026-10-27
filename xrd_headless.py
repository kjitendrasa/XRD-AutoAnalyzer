# -*- coding: utf-8 -*-
"""
xrd_headless.py — load the computational core of app_xrd.py without starting the
Streamlit user interface.

XRD AutoAnalyzer (Version JIT1.0.0) · Developed by Dr. Jitendra Sambhaji Kounsalye

app_xrd.py keeps all numerical routines (parsers, background, fitting, indexing,
lattice refinement, size/strain, figures, exporters) above the line
"8. STREAMLIT USER INTERFACE". This helper executes only that part, plus the few
UI-level functions named in UI_FUNCTIONS, so that the example run and the
verification tests use exactly the same code as the interactive application.
"""
import ast
import pathlib
import types

APP = pathlib.Path(__file__).resolve().parent / "app_xrd.py"
UI_MARKER = "8. STREAMLIT USER INTERFACE"
UI_FUNCTIONS = ("analyse_sample", "z_used", "peak_table")


def load_core(session=None):
    """Return a module-like namespace with the app's functions.

    session : object standing in for st.session_state (needs .setup, .sym, .cif);
              a minimal default is created when omitted.
    """
    src = APP.read_text(encoding="utf-8")
    cut = next(i for i, line in enumerate(src.splitlines(), 1) if UI_MARKER in line)
    tree = ast.parse(src)
    core = [n for n in tree.body if n.lineno < cut]
    ui = [n for n in tree.body if n.lineno >= cut and isinstance(n, ast.FunctionDef) and n.name in UI_FUNCTIONS]
    mod = types.ModuleType("xrd_core")
    mod.__file__ = str(APP)
    exec(compile(ast.Module(body=core, type_ignores=[]), str(APP), "exec"), mod.__dict__)
    if session is None:
        session = types.SimpleNamespace(setup={"series_label": ""}, sym={"space_group": ""}, cif=None)
    mod.ss = session
    exec(compile(ast.Module(body=ui, type_ignores=[]), str(APP), "exec"), mod.__dict__)
    return mod
