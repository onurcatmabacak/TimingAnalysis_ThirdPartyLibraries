"""Guard against the historical two-sided sigma conversion outside statistics.

Wave 1 fixed the core likelihood-ratio sites; this test locks the remaining
per-tool periodogram/decomposition/PDS sites (and the pipeline coadd/multiscale
helpers) to the canonical one-sided convention
``pipeline.statistics.sigma_from_p(p) = norm.isf(p)``.

The static checks catch both the old ``norm.isf(p / 2)`` idiom and a locally
duplicated ``*_isf`` helper; the behavioural checks verify the actual numbers on
the pure-Python helpers.
"""
from __future__ import annotations

import ast
from pathlib import Path

import numpy as np
import pytest

from pipeline import statistics
from pipeline.coadd_qpo import _peak_stat
from pipeline.statistics import sigma_from_p

ROOT = Path(__file__).resolve().parents[1]

#: The 15 Wave-4 sites (14 files; astropy_lsp has three).
CONVERTED_FILES = (
    "Tools/astropy_lsp/run.py",
    "Tools/pyastronomy_glsp/run.py",
    "Tools/wwz_libwwz/run.py",
    "Tools/emd_hht/run.py",
    "Tools/vmd_qpo/run.py",
    "Tools/vmd4qpo/run.py",
    "Tools/pdm_phase/run.py",
    "Tools/wavelet_morlet/run.py",
    "Tools/phase_resolved/run.py",
    "Tools/spectral_fit/fit.py",
    "Tools/gp_celerite/run.py",
    "Tools/stingray_dynamical/run.py",
    "pipeline/coadd_qpo.py",
    "pipeline/multiscale_survey.py",
)


def _python_files():
    for pattern in ("Tools/**/*.py", "pipeline/**/*.py"):
        for path in sorted(ROOT.glob(pattern)):
            if "__pycache__" in path.parts:
                continue
            yield path


def _is_half_or_factor(arg: ast.AST) -> str | None:
    for node in ast.walk(arg):
        if isinstance(node, ast.BinOp):
            if isinstance(node.op, ast.Div) and isinstance(node.right, ast.Constant) \
                    and node.right.value == 2:
                return "division by 2"
            if isinstance(node.op, ast.Mult) and (
                    (isinstance(node.left, ast.Constant) and node.left.value in (0.5, 2))
                    or (isinstance(node.right, ast.Constant) and node.right.value in (0.5, 2))):
                return "factor 2/0.5"
    return None


def test_no_two_sided_norm_isf_calls_outside_statistics():
    offenders = []
    for path in _python_files():
        tree = ast.parse(path.read_text())
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) \
                    and node.func.attr == "isf" and node.args:
                why = _is_half_or_factor(node.args[0])
                if why:
                    offenders.append(f"{path.relative_to(ROOT)}:{node.lineno} ({why})")
            # A locally duplicated helper (the old vmd4qpo stats_norm_isf).
            if isinstance(node, ast.FunctionDef) and "isf" in node.name:
                offenders.append(f"{path.relative_to(ROOT)}:{node.lineno} ({node.name})")
    assert not offenders, f"two-sided/local sigma conversion remains: {offenders}"


@pytest.mark.parametrize("rel", CONVERTED_FILES)
def test_converted_file_uses_the_canonical_helper(rel):
    text = (ROOT / rel).read_text()
    assert "sigma_from_p" in text, f"{rel} does not import/use statistics.sigma_from_p"
    assert "norm.isf" not in text or "sigma=norm.isf(p)" in text, \
        f"{rel} still contains a raw norm.isf conversion"


def test_coadd_peak_stat_sigma_is_one_sided():
    freq = np.linspace(600.0, 700.0, 200)
    power = np.full(freq.size, 1.0)
    power[80] = 120.0
    stat = _peak_stat(freq, power, 600.0, 700.0)
    assert stat is not None
    expected = sigma_from_p(stat["p_trials"])
    assert stat["significance_sigma"] == pytest.approx(expected, rel=1e-12)
    # The old two-sided conversion would have been isf(p/2), larger by ~0.5 sigma.
    two_sided = float(statistics.stats.norm.isf(stat["p_trials"] / 2.0))
    assert stat["significance_sigma"] < two_sided


def test_stingray_dynamical_cell_sigma_is_one_sided():
    from Tools.stingray_dynamical.run import cell_sigma

    assert cell_sigma(0.0) == 0.0
    assert cell_sigma(-3.0) == 0.0
    assert cell_sigma(4.5) == pytest.approx(sigma_from_p(np.exp(-4.5)), rel=1e-12)
    # p = exp(-z), not 0.5*exp(-z) (the historical extra factor of two).
    assert cell_sigma(4.5) < float(statistics.stats.norm.isf(0.5 * np.exp(-4.5)))


def test_no_local_statistics_import_shadows_module():
    """A function-local `from pipeline import statistics` makes the module
    import local for the whole function and can leave it unbound (gp_celerite
    regression). Ensure the module is imported only at module level."""
    import ast
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    offenders = []
    for path in list((root / "Tools").glob("*/run.py")) + list((root / "pipeline").glob("*.py")):
        tree = ast.parse(path.read_text())
        has_top = any(isinstance(n, ast.ImportFrom) and n.module == "pipeline"
                      and any(a.name == "statistics" for a in n.names)
                      for n in tree.body)
        if not has_top:
            continue
        for node in ast.walk(tree):
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                for sub in ast.walk(node):
                    if (isinstance(sub, ast.ImportFrom) and sub.module == "pipeline"
                            and any(a.name == "statistics" for a in sub.names)):
                        offenders.append(f"{path}:{sub.lineno}")
                    if isinstance(sub, ast.Assign) and any(
                            isinstance(t, ast.Name) and t.id == "statistics" for t in sub.targets):
                        offenders.append(f"{path}:{sub.lineno}")
    assert offenders == [], f"local 'statistics' shadowing at {offenders}"



def test_sigma_from_p_is_non_negative_for_no_evidence():
    """Plain p-values above 0.5 must map to sigma 0, never a negative value
    (pdm_phase on a noise light curve returned -6.7 before this clamp)."""
    from pipeline import statistics, subsecond_scan, xronos_null_calibration

    for fn in (statistics.sigma_from_p, subsecond_scan.sigma_from_p,
               xronos_null_calibration.sigma_from_p):
        assert fn(0.5) == 0.0
        assert fn(0.75) == 0.0
        assert fn(0.99999999999) == 0.0
        assert fn(0.05) > 1.6
    assert statistics.sigma_from_p(0.0) == statistics.SIGMA_CAP
