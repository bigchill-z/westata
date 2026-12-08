"""Shared helpers: compare westata vs live Stata on the USER's .dta data only.

Data root: D:/DeskBox/文件夹/计量经济学/python实现/data

For a given (dataset, Stata command, westata fit), capture the full Stata output
and the full-precision e(b)/e(V) and compare against westata's params/bse.
"""
from __future__ import annotations

import io
import sys
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, r"D:\Program Files\StataNow19\utilities")
sys.path.insert(0, str(REPO / "src"))
from pystata import config  # noqa: E402

config.init("mp", splash=False)
from pystata import stata  # noqa: E402

DATA = Path(r"D:\DeskBox\文件夹\计量经济学\python实现\data")
MISSING = 8.98846567431158e307


def load(name: str) -> pd.DataFrame:
    return pd.read_stata(DATA / name, convert_categoricals=False)


def use(name: str) -> str:
    p = (DATA / name).as_posix()
    return f'use "{p}", clear'


def run(cmd: str) -> str:
    buf = io.StringIO()
    with redirect_stdout(buf):
        stata.run("capture noisily " + cmd, echo=False)
    return buf.getvalue()


def evector(name: str) -> np.ndarray:
    raw = np.asarray(stata.sfi.Matrix.get(name), dtype=float)
    arr = raw.reshape(-1).copy()
    arr[arr >= MISSING * 0.5] = np.nan
    return arr


def enames(name: str) -> list[str]:
    try:
        return [str(x) for x in stata.sfi.Matrix.getColNames(name)]
    except Exception:
        return []


def escalar(name: str):
    try:
        v = float(stata.sfi.Scalar.getValue("e(" + name + ")"))
        return None if v >= MISSING * 0.5 else v
    except Exception:
        return None


def capture(cmd: str, with_ev: bool = True) -> dict:
    """Run a Stata command (including data-loading steps separated by ';;'), capture output+e()."""
    text_parts = []
    for part in cmd.split(";;"):
        part = part.strip()
        if part:
            text_parts.append(run(part))
    out = {"output": "\n".join(text_parts)}
    if with_ev:
        try:
            out["b"] = evector("e(b)")
            out["V"] = np.asarray(stata.sfi.Matrix.get("e(V)"), dtype=float)
            out["names"] = enames("e(b)")
            out["se"] = np.sqrt(np.diag(out["V"]))
        except Exception as e:
            out["error"] = str(e)
    return out


def rel(a, b) -> float:
    a = np.asarray(a, dtype=float).reshape(-1)
    b = np.asarray(b, dtype=float).reshape(-1)
    n = min(len(a), len(b))
    den = np.maximum(np.abs(b[:n]), 1e-12)
    return float(np.max(np.abs(a[:n] - b[:n]) / den))
