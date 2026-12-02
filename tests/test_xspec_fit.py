"""Unit tests for the XSPEC/PyXspec adapter (no Docker and no PyXspec needed).

The scientific risk in this tool is the translation between the project config
and XSPEC's Python API: the energy filter, the model expression, the starting
values and the parameter/error payload.  Those pure helpers are tested here
with a small fake model, so the tests run on the host even though PyXspec only
exists inside the official HEASoft image.  The end-to-end fit on the real
RXTE PHA is evidence in the task report and in ``Tools/xspec_fit/README.md``.
"""
from __future__ import annotations

import json

import pytest

from Tools import common
from Tools.xspec_fit import run as xf


class FakePar:
    """Stand-in for a PyXspec Parameter."""

    def __init__(self, name, value=1.0, sigma=0.0, error=0.0, frozen=False, unit=""):
        self.name = name
        self.values = [value]
        self.sigma = sigma
        self.error = error
        self.frozen = frozen
        self.unit = unit


class FakeModel:
    """Stand-in for a PyXspec Model: 1-based parameter access."""

    def __init__(self, parameters):
        self._parameters = parameters
        self.nParameters = len(parameters)

    def __call__(self, index):
        return self._parameters[index - 1]


def _powerlaw():
    return FakeModel([FakePar("PhoIndex", 1.0), FakePar("norm", 1.0)])


# ------------------------------------------------------------------- filters
def test_parse_ignore_splits_the_xspec_string():
    assert xf.parse_ignore("**-3.0 20.0-**") == ["**-3.0", "20.0-**"]


def test_parse_ignore_accepts_commas_lists_and_none():
    assert xf.parse_ignore("**-3.0,20.0-**") == ["**-3.0", "20.0-**"]
    assert xf.parse_ignore(["**-3.0", "20.0-**"]) == ["**-3.0", "20.0-**"]
    assert xf.parse_ignore(None) == []
    assert xf.parse_ignore("") == []


def test_parse_ignore_drops_duplicates_and_keeps_order():
    assert xf.parse_ignore("a a b") == ["a", "b"]


def test_parse_ignore_rejects_other_types():
    with pytest.raises(TypeError):
        xf.parse_ignore(3.0)


# -------------------------------------------------------------------- config
def test_model_expression_defaults_and_trims():
    assert xf.model_expression({}) == "powerlaw"
    assert xf.model_expression({"model": "  tbabs*powerlaw  "}) == "tbabs*powerlaw"


@pytest.mark.parametrize("bad", ["", "   ", None, 5])
def test_model_expression_rejects_empty_values(bad):
    with pytest.raises(ValueError):
        xf.model_expression({"model": bad})


def test_statistic_name_defaults_and_lowercases():
    assert xf.statistic_name({}) == "cstat"
    assert xf.statistic_name({"stat": "Chi"}) == "chi"


def test_statistic_name_rejects_empty():
    with pytest.raises(ValueError):
        xf.statistic_name({"stat": " "})


# --------------------------------------------------------------------- paths
def test_resolve_path_is_repository_relative():
    assert xf.resolve_path("work/heasoft/b2.pha", "pha") == common.ROOT / "work/heasoft/b2.pha"


def test_resolve_path_keeps_absolute_paths(tmp_path):
    assert xf.resolve_path(str(tmp_path / "x.pha"), "pha") == tmp_path / "x.pha"


def test_resolve_path_requires_a_value():
    with pytest.raises(ValueError, match="needs `pha`"):
        xf.resolve_path(None, "pha")


def test_require_file_reports_missing_pha(tmp_path):
    missing = tmp_path / "nope.pha"
    with pytest.raises(FileNotFoundError, match="PHA spectrum not found"):
        xf.require_file(missing, "PHA spectrum")


def test_require_file_reports_a_directory(tmp_path):
    with pytest.raises(FileNotFoundError, match="not a file"):
        xf.require_file(tmp_path, "response (RMF/ARF)")


def test_default_config_is_valid_json_with_the_documented_keys():
    cfg = json.loads((common.ROOT / "configs/xspec_fit/default.json").read_text())
    for key in ("pha", "rsp", "model", "stat", "ignore"):
        assert key in cfg
    assert cfg["model"] == "powerlaw"
    assert cfg["stat"] == "cstat"
    assert xf.parse_ignore(cfg["ignore"]) == ["**-3.0", "20.0-**"]
    assert str(common.ROOT / cfg["pha"]).endswith("work/heasoft/b2.pha")
    assert str(common.ROOT / cfg["rsp"]).endswith("work/heasoft/stdprod.rsp")


# --------------------------------------------------------- parameter defaults
def test_apply_param_defaults_by_name():
    model = _powerlaw()
    applied = xf.apply_param_defaults(model, {"PhoIndex": 1.7, "norm": 2.0})
    assert model(1).values == [1.7]
    assert model(2).values == [2.0]
    assert [a["parameter"] for a in applied] == ["PhoIndex", "norm"]


def test_apply_param_defaults_by_index_and_component_name():
    model = _powerlaw()
    xf.apply_param_defaults(model, {"1": 1.4})
    assert model(1).values == [1.4]
    xf.apply_param_defaults(model, {"powerlaw.norm": 3.0})
    assert model(2).values == [3.0]


def test_apply_param_defaults_rejects_unknown_parameter():
    with pytest.raises(ValueError, match="unknown parameter"):
        xf.apply_param_defaults(_powerlaw(), {"nH": 0.1})


def test_apply_param_defaults_rejects_out_of_range_index():
    with pytest.raises(ValueError, match="outside 1..2"):
        xf.apply_param_defaults(_powerlaw(), {"3": 1.0})


def test_apply_param_defaults_rejects_non_mapping():
    with pytest.raises(ValueError, match="must be an object"):
        xf.apply_param_defaults(_powerlaw(), [1.0, 2.0])


def test_apply_param_defaults_is_optional():
    assert xf.apply_param_defaults(_powerlaw(), None) == []
    assert xf.apply_param_defaults(_powerlaw(), {}) == []


# ------------------------------------------------------------- output payload
def test_parameter_payload_keeps_values_errors_and_units():
    model = FakeModel([
        FakePar("nH", 0.05, sigma=0.01, unit="10^22"),
        FakePar("PhoIndex", 1.6, sigma=0.02),
        FakePar("norm", 2.0, sigma=0.0, frozen=True),
    ])
    rows = xf.parameter_payload(model)
    assert [r["name"] for r in rows] == ["nH", "PhoIndex", "norm"]
    assert rows[0]["value"] == 0.05 and rows[0]["sigma"] == 0.01
    assert rows[0]["unit"] == "10^22"
    # sigma == 0 falls back to the error estimate; absent both stays None.
    assert rows[1]["sigma"] == 0.02
    assert rows[2]["sigma"] is None
    assert rows[2]["frozen"] is True
    assert [r["index"] for r in rows] == [1, 2, 3]


def test_parameter_payload_uses_error_when_sigma_is_missing():
    model = FakeModel([FakePar("norm", 1.0, sigma=0.0, error=0.25)])
    assert xf.parameter_payload(model)[0]["sigma"] == 0.25


def test_xspec_version_reads_the_official_image_tuple():
    class FakeXset:
        version = ("2.2.0", "13.0.1")

    class FakeXspec:
        Xset = FakeXset

    assert xf.xspec_version(FakeXspec) == {"pyxspec": "2.2.0", "xspec": "13.0.1"}


def test_xspec_version_is_none_when_unavailable():
    class FakeXspec:
        pass

    assert xf.xspec_version(FakeXspec) is None


def test_noticed_bins_counts_true_flags():
    class FakeSpec:
        noticed = [True, True, False, True]

    assert xf.noticed_bins(FakeSpec()) == 3
    assert xf.noticed_bins(object()) is None


def test_relative_to_root_keeps_files_inside_the_repository():
    path = common.ROOT / "work/heasoft/b2.pha"
    assert xf._relative_to_root(path) == "work/heasoft/b2.pha"


def test_run_fails_clearly_without_pyxspec(tmp_path):
    # run_main() is the container guard; the adapter itself must at least fail
    # clearly when PyXspec is absent from the host interpreter.
    if _has_xspec():
        pytest.skip("PyXspec is installed on this interpreter")
    with pytest.raises(RuntimeError, match="PyXspec is not importable"):
        xf.run(None, {}, {"_out": str(tmp_path)}, [])


def _has_xspec():
    try:
        import xspec  # noqa: F401
        return True
    except Exception:
        return False
