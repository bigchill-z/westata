"""Capture full-precision ``fcast compute`` references from a real Stata run.

The forecast standard error contains a parameter-uncertainty term computed by
Stata's compiled ``_varfstd``.  A finite-difference delta method over ``e(V)``
is not that term: it differentiates one path seeded at the forecast origin,
whereas Stata averages the path derivatives over the estimation-sample
regressor rows.  These captures preserve every input needed to check the
closed-form term independently of either implementation.

Regenerate with::

    .venv\\Scripts\\python.exe scripts\\capture_fcast_fixtures.py

The data are generated with fixed NumPy seeds, written to a temporary ``.dta``,
and read by Stata itself.  The committed JSON contains those input observations,
so replay tests do not need Stata or the external macro dataset.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import tempfile
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
STATA_EXE = Path(r"D:\Program Files\StataNow19\StataMP-64.exe")
FIXTURE = ROOT / "tests" / "conformance" / "stata_fixtures" / "fcast_var.json"


def _series(seed: int, nobs: int, variables: int) -> pd.DataFrame:
    """Stable bivariate VAR(1) data; a second series is an independent AR(1)."""

    rng = np.random.default_rng(seed)
    values = np.zeros((nobs, variables))
    for row in range(1, nobs):
        values[row, 0] = 0.6 * values[row - 1, 0] + rng.normal()
        if variables == 2:
            values[row, 1] = (
                0.3 * values[row - 1, 0] + 0.5 * values[row - 1, 1] + rng.normal()
            )
    return pd.DataFrame(values, columns=[f"y{index + 1}" for index in range(variables)])


def _specifications() -> list[dict[str, Any]]:
    """One case for each coefficient/layout branch used by the forecast code."""

    bivariate = _series(4401, 120, 2)
    return [
        {
            "id": "univariate|var1",
            "frame": _series(1121, 151, 1),
            "lags": 1,
            "stata_lags": "1",
            "steps": 5,
        },
        {
            "id": "univariate|var2",
            "frame": _series(2214, 180, 1),
            "lags": 2,
            "stata_lags": "1/2",
            "steps": 5,
        },
        {
            "id": "bivariate|var1",
            "frame": bivariate,
            "lags": 1,
            "stata_lags": "1",
            "steps": 4,
        },
        {
            "id": "bivariate|var2",
            "frame": bivariate,
            "lags": 2,
            "stata_lags": "1/2",
            "steps": 4,
        },
        {
            "id": "bivariate|lag2_only",
            "frame": bivariate,
            "lags": 1,
            "stata_lags": "2",
            "steps": 4,
        },
    ]


def _mata_dump(name: str, expression: str) -> list[str]:
    """Mata statements writing numeric fields only, not a Mata object header."""

    return [
        "mata:",
        "mata clear",
        "M = " + expression,
        f'f = fopen("{name}.txt", "w")',
        "for (i=1; i<=rows(M); i++) {",
        "    for (j=1; j<=cols(M); j++) {",
        '        if (j>1) fput(f, " ")',
        '        fput(f, sprintf("%24.17g", M[i,j]))',
        "    }",
        '    fput(f, char(10))',
        "}",
        "if (rows(M)==1) fput(f, char(10))",
        "fclose(f)",
        "end",
    ]


def _build_do(work: Path, spec: dict[str, Any]) -> tuple[str, dict[str, Any]]:
    frame: pd.DataFrame = spec["frame"]
    variables = list(frame.columns)
    nobs = len(frame)
    lags = int(spec["lags"])
    steps = int(spec["steps"])
    data_path = work / "input.dta"
    frame.assign(t=np.arange(1, nobs + 1)).to_stata(data_path, write_index=False)

    lines = [
        "clear all",
        "set more off",
        "set linesize 255",
        "log",
        f'use "{data_path.as_posix()}", clear',
        "tsset t",
        "quietly var " + " ".join(variables) + f", lags({spec['stata_lags']})",
        "capture noisily fcast compute f_, step(" + str(steps) + ")",
        'di "#FC_RC|" _rc',
        "gen byte fsample = e(sample)",
        'di "#FC_VER|" c(stata_version)',
    ]
    names: list[str] = []
    for variable in variables:
        for lag in range(1, lags + 1):
            names.append(f"L{lag}.{variable}")
        names.append("_cons")

    matrices: dict[str, str] = {
        "b": 'st_matrix("e(b)")',
        "V": 'st_matrix("e(V)")',
        "Sigma": 'st_matrix("e(Sigma)")',
        "G": 'st_matrix("e(G)")',
        # Only the ORIGINAL observations: fcast appended `steps` empty rows.
        "input": 'st_data(1::' + str(nobs) + ',("' + '","'.join(variables) + '"))',
        "sample": 'st_data(1::' + str(nobs) + ',("fsample"))',
        "point": 'st_data(' + str(nobs + 1) + '::' + str(nobs + steps) + ',("'
        + '","'.join(f"f_{v}" for v in variables) + '"))',
        "se": 'st_data(' + str(nobs + 1) + '::' + str(nobs + steps) + ',("'
        + '","'.join(f"f_{v}_se" for v in variables) + '"))',
    }
    for name, expression in matrices.items():
        lines.extend(_mata_dump(name, expression))

    scalar_names = ("N", "T", "k", "neqs", "mlag")
    for name in scalar_names:
        lines.append(f'di "#FC_SCALAR|{name}|" %21.17f e({name})')
    lines.append('di "#FC_SCALAR|nobs|" %21.17f e(N)')
    lines.extend(["log close", ""])
    metadata = {
        "id": spec["id"],
        "variables": variables,
        "lags": lags,
        "stata_lags": spec["stata_lags"],
        "stata_command": (
            "var " + " ".join(variables) + f", lags({spec['stata_lags']})"
        ),
        "steps": steps,
        "nobs": nobs,
        "maxlag": max(
            int(value)
            for value in spec["stata_lags"].replace("/", " ").replace(",", " ").split()
        ),
        "retained_lags": (
            [2] if "lag2_only" in spec["id"] else list(range(1, lags + 1))
        ),
        "names": names,
    }
    return "\n".join(lines) + "\n", metadata


def retained_count(entry: dict[str, Any]) -> int:
    """Blocks e(b) actually carries: sparse lags(2) keeps ONE slot, not two."""

    return len(entry["retained_lags"])


def _load_matrix(path: Path, rows: int, columns: int) -> np.ndarray:
    # Mata prints system-missing values as '.', which numpy's float parser
    # does not recognise.  Convert only whole missing tokens to NaN.  The
    # writer supplies a trailing newline even for one-row matrices; supplying
    # the known shape here avoids numpy guessing a column vector from that.
    tokens = path.read_text(encoding="ascii").split()
    tokens = ["nan" if token == "." else token for token in tokens]
    if len(tokens) != rows * columns:
        raise ValueError(f"{path.name}: expected {rows * columns} values, got {len(tokens)}")
    return np.asarray(tokens, dtype=float).reshape(rows, columns)


def run_stata(do_text: str, work: Path) -> str:
    """Run the do-file and return Stata's own log.

    ``-e`` already makes Stata write ``<do-file stem>.log``; the do-file must
    NOT also issue ``log using capture.log``.  Stata creates its automatic log
    at startup, so a second ``log using`` on the same file fails with r(608)
    ("cannot be modified or erased") -- measured on StataNow 19.5.
    """

    do_file = work / "capture.do"
    do_file.write_text(do_text, encoding="utf-8")
    completed = subprocess.run(
        [str(STATA_EXE), "-e", "-q", "do", str(do_file)],
        cwd=str(work),
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        timeout=300,
    )
    log = work / "capture.log"
    if not log.exists():
        raise RuntimeError(
            f"Stata produced no capture.log (exit code {completed.returncode})"
        )
    return log.read_text(encoding="utf-8", errors="ignore")


def capture() -> dict[str, Any]:
    payload: dict[str, Any] = {
        "_comment": (
            "Generated by scripts/capture_fcast_fixtures.py from real StataNow 19.5. "
            "Contains the exact input observations, e(b), e(V), e(Sigma), e(G), and "
            "full-precision fcast compute values. Do not edit by hand."
        ),
        "ado": "__varfcast_fcast.ado 1.6.7 (StataNow 19.5)",
        "dataset": "deterministic NumPy series; observations embedded in each case",
        "cases": {},
    }
    with tempfile.TemporaryDirectory(prefix="fcast_capture_") as temporary:
        root = Path(temporary)
        for spec in _specifications():
            work = root / spec["id"].replace("|", "_")
            work.mkdir()
            do_text, entry = _build_do(work, spec)
            log = run_stata(do_text, work)
            if "#FC_RC|0" not in log:
                raise RuntimeError(f"fcast failed for {spec['id']}:\n{log[-3000:]}")
            version = next(
                line.split("|", 1)[1].strip()
                for line in log.splitlines()
                if line.startswith("#FC_VER|")
            )
            payload["stata_version"] = version
            entry["scalars"] = {}
            for line in log.splitlines():
                if line.startswith("#FC_SCALAR|"):
                    _, name, value = line.split("|")
                    entry["scalars"][name] = float(value)
            variables_count = len(entry["variables"])
            lags = int(entry["lags"])
            parameters = variables_count * (retained_count(entry) * variables_count + 1)
            steps = int(entry["steps"])
            shapes = {
                "b": (1, parameters),
                "V": (parameters, parameters),
                "Sigma": (variables_count, variables_count),
                "G": (
                    int(entry["maxlag"]) * variables_count + 1,
                    int(entry["maxlag"]) * variables_count + 1,
                ),
                "input": (int(entry["nobs"]), variables_count),
                "sample": (int(entry["nobs"]), 1),
                "point": (steps, variables_count),
                "se": (steps, variables_count),
            }
            for name, shape in shapes.items():
                entry[name] = _load_matrix(work / f"{name}.txt", *shape).tolist()
            entry["b"] = np.asarray(entry["b"]).reshape(-1).tolist()
            payload["cases"][spec["id"]] = entry
    return payload


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=FIXTURE)
    args = parser.parse_args()
    if not STATA_EXE.exists():
        parser.error(f"Stata not found at {STATA_EXE}")
    payload = capture()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {args.out} ({len(payload['cases'])} cases, Stata {payload['stata_version']})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
