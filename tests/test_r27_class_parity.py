"""R2.7: an e-class function's class form must accept every parameter the function does.

The bundled checker only verifies that a class form EXISTS. This test verifies the class also
REPLACES the function -- the failure mode that let `TreatmentEffectsPsmatch` lose `generate`, `vce`
and `level`, and `TeffectsNnmatch`/`Hadri` lose `estimand`/`kernel`.

Allowed differences:
  * documented renames (`tmodel` -> `treatment_model`, `fweights` -> `fweight`, IVSVAR's
    `data` -> `frame`);
  * parameters consumed by `fit(...)` rather than `__init__` (reporting options such as `level`);
  * `**kwargs` catch-alls;
  * classes that are data containers, not substitutes -- `IrfSeries` holds one statistic's series
    while `irf_series()` extracts it from a result.
"""

from __future__ import annotations

import inspect

import pytest

import westata as ws

RENAMES = {"tmodel": "treatment_model", "fweights": "fweight"}
PER_CLASS_RENAMES = {"IVSVAR": {"data": "frame"}}

#: NOT substitutes for the function of the same name: different role, different constructor.
NOT_A_SUBSTITUTE = {
    "IrfSeries": "holds one statistic's series; irf_series() extracts it from a fitted result",
}

#: Names that are `**kwargs` catch-alls on the function side, not real arguments.
VAR_KEYWORD_NAMES = {"unsupported"}


def _pairs():
    for name in sorted(dir(ws)):
        obj = getattr(ws, name)
        if not inspect.isfunction(obj):
            continue
        module = getattr(obj, "__module__", "") or ""
        if ".estimators" not in module and ".postestimation" not in module:
            continue
        camel = "".join(part.capitalize() for part in name.split("_"))
        klass = getattr(ws, camel, None) or getattr(ws, name.upper(), None)
        if not isinstance(klass, type):
            continue
        if klass.__name__ in NOT_A_SUBSTITUTE:
            continue
        yield name, obj, klass


def _missing_parameters(function, klass) -> list[str]:
    signature = inspect.signature(function)
    class_params = set(inspect.signature(klass.__init__).parameters) - {"self", "cls"}
    try:
        fit_params = set(inspect.signature(klass.fit).parameters) - {"self"}
    except (AttributeError, TypeError, ValueError):
        fit_params = set()

    renames = {**RENAMES, **PER_CLASS_RENAMES.get(klass.__name__, {})}
    missing = []
    for pname, param in signature.parameters.items():
        if pname == "self" or param.kind is inspect.Parameter.VAR_KEYWORD:
            continue
        if pname in VAR_KEYWORD_NAMES:
            continue
        target = renames.get(pname, pname)
        if (
            target not in class_params
            and pname not in fit_params
            and target not in fit_params
        ):
            missing.append(pname)
    return sorted(missing)


def test_every_class_form_accepts_every_function_parameter() -> None:
    offenders = {}
    for name, function, klass in _pairs():
        missing = _missing_parameters(function, klass)
        if missing:
            offenders[klass.__name__] = missing
    assert not offenders, (
        "R2.7: these class forms cannot express parameters their function accepts: "
        f"{offenders}"
    )


@pytest.mark.parametrize(
    ("class_name", "function_name", "parameter"),
    [
        ("TreatmentEffectsPsmatch", "teffects_psmatch", "generate"),
        ("TreatmentEffectsPsmatch", "teffects_psmatch", "vce"),
        ("TreatmentEffectsPsmatch", "teffects_psmatch", "level"),
        ("TreatmentEffectsNnmatch", "teffects_nnmatch", "estimand"),
        ("Hadri", "hadri", "kernel"),
    ],
)
def test_the_previously_dropped_parameters_are_present(
    class_name: str, function_name: str, parameter: str
) -> None:
    """Named regressions: each of these was missing and silently made the class a subset."""
    klass = getattr(ws, class_name)
    signature = inspect.signature(klass.__init__)
    assert parameter in signature.parameters, f"{class_name} still cannot express {parameter}"
