"""Unit tests for the XSPEC/PyXspec adapter (no Docker and no PyXspec needed).

The scientific risk in this tool is the translation between the project config
and XSPEC's Python API: the energy filter, the model expression, the starting
values, the choice of fit statistic and the parameter/error payload.  Those
pure helpers are tested here with a small fake model, so the tests run on the
host even though PyXspec only exists inside the official HEASoft image.  The
end-to-end fits on the real RXTE PHA are evidence in the task report and in
``Tools/xspec_fit/README.md``.
"""
from __future__ import annotations

import json

import pytest

from Tools import common
from Tools.xspec_fit import run as xf
from Tools.xspec_fit import model_comparison as mc


class FakePar:
    """Stand-in for a PyXspec Parameter."""

    def __init__(self, name, value=1.0, sigma=0.0, error=0.0, frozen=False, unit=""):
        self.name = name
        self.values = [value]
        self.sigma = sigma
        self.error = error
        self.frozen = frozen
        self.unit = unit


class FakeComponent:
    """Stand-in for a PyXspec Component: its parameters in model order."""

    def __init__(self, parameter_names):
        self.parameterNames = list(parameter_names)


class FakeModel:
    """Stand-in for a PyXspec Model: 1-based parameter access."""

    def __init__(self, parameters, components=None):
        self._parameters = parameters
        self.nParameters = len(parameters)
        # ``components`` mirrors PyXspec's ``componentNames`` plus one
        # attribute per component exposing ``parameterNames``.
        self.componentNames = [name for name, _ in (components or [])]
        for name, names in (components or []):
            setattr(self, name, FakeComponent(names))

    def __call__(self, index):
        return self._parameters[index - 1]


def _powerlaw():
    return FakeModel([FakePar("PhoIndex", 1.0), FakePar("norm", 1.0)])


def _write_pha(path, counts, poisserr, stat_err=True):
    """Write a minimal OGIP PHA so the metadata reader is exercised for real."""
    import numpy as np
    from astropy.io import fits

    columns = [
        fits.Column(name="CHANNEL", format="1I",
                    array=np.arange(len(counts), dtype=np.int16)),
        fits.Column(name="COUNTS", format="1D", array=np.asarray(counts, float)),
    ]
    if stat_err:
        columns.append(fits.Column(name="STAT_ERR", format="1D",
                                   array=np.sqrt(np.abs(np.asarray(counts, float)))))
    header = fits.Header()
    header["EXTNAME"] = "SPECTRUM"
    header["POISSERR"] = poisserr
    header["EXPOSURE"] = 100.0
    header["DETCHANS"] = len(counts)
    table = fits.BinTableHDU.from_columns(columns, header=header, name="SPECTRUM")
    fits.HDUList([fits.PrimaryHDU(), table]).writeto(path)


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


# ------------------------------------------------- statistic auto-selection
def test_auto_selects_chi_for_a_non_poisson_spectrum():
    """POISSERR=False (background-subtracted data) must never use cstat."""
    meta = {"poisserr": False, "counts_integer": False, "has_stat_err": True}
    decision = xf.statistic_decision({}, meta)
    assert decision["stat"] == "chi"
    assert decision["auto"] is True
    assert "POISSERR=False" in decision["reason"]
    assert "cstat" in decision["warning"]
    assert "invalid" in decision["warning"]


def test_auto_selects_chi_for_fractional_counts_even_without_poisserr():
    decision = xf.statistic_decision({}, {"poisserr": None, "counts_integer": False})
    assert decision["stat"] == "chi"
    assert "not integer" in decision["reason"]


def test_auto_selects_cstat_for_poisson_counts():
    decision = xf.statistic_decision({}, {"poisserr": True, "counts_integer": True})
    assert decision["stat"] == "cstat"
    assert decision["auto"] is True
    assert decision["warning"] is None


def test_explicit_stat_is_never_overridden():
    decision = xf.statistic_decision({"stat": "CSTAT"}, {"poisserr": False})
    assert decision["stat"] == "cstat"
    assert decision["auto"] is False
    assert decision["warning"] is None


def test_metadata_reader_detects_a_fractional_non_poisson_pha(tmp_path):
    path = tmp_path / "net.pha"
    _write_pha(path, [10.5, 3.25, -1.5], poisserr=False)
    meta = xf.spectrum_metadata(path)
    assert meta["poisserr"] is False
    assert meta["counts_integer"] is False
    assert meta["has_stat_err"] is True
    assert meta["n_channels"] == 3
    assert meta["exposure"] == 100.0
    assert meta["error"] is None


def test_metadata_reader_detects_integer_poisson_counts(tmp_path):
    path = tmp_path / "src.pha"
    _write_pha(path, [10, 3, 1], poisserr=True)
    meta = xf.spectrum_metadata(path)
    assert meta["poisserr"] is True
    assert meta["counts_integer"] is True


def test_metadata_reader_reports_a_missing_file(tmp_path):
    meta = xf.spectrum_metadata(tmp_path / "nope.pha")
    assert meta["poisserr"] is None
    assert meta["error"]


# --------------------------------------------------- chi-square probability
def test_chi2_survival_function_matches_the_05_critical_values():
    assert xf.chi2_sf(3.8414588, 1) == pytest.approx(0.05, abs=1e-6)
    assert xf.chi2_sf(11.0705, 5) == pytest.approx(0.05, abs=1e-5)
    assert xf.chi2_sf(0.0, 5) == 1.0
    assert xf.chi2_sf(1e6, 5) == pytest.approx(0.0, abs=1e-12)


def test_chi2_survival_function_rejects_a_bad_dof():
    with pytest.raises(ValueError):
        xf.chi2_sf(1.0, 0)


def test_null_hypothesis_uses_the_chi_square_tail_for_chi():
    class FakeFit:
        @property
        def nullhyp(self):
            raise AssertionError("chi must not use the XSPEC nullhyp")

    class FakeXspec:
        Fit = FakeFit()

    value, source = xf.null_hypothesis("chi", 3.8414588, 1, FakeXspec)
    assert value == pytest.approx(0.05, abs=1e-6)
    assert "chi-square" in source


def test_null_hypothesis_uses_xspec_nullhyp_for_cstat():
    class FakeFit:
        nullhyp = 0.42

    class FakeXspec:
        Fit = FakeFit()

    value, source = xf.null_hypothesis("cstat", 10.0, 5, FakeXspec)
    assert value == 0.42
    assert source == "XSPEC Fit.nullhyp"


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


def test_default_config_points_at_the_net_source_spectrum():
    cfg = json.loads((common.ROOT / "configs/xspec_fit/default.json").read_text())
    for key in ("pha", "rsp", "model", "ignore"):
        assert key in cfg
    assert cfg["model"] == "powerlaw"
    assert "stat" not in cfg, "the default must let the tool choose the statistic"
    assert xf.parse_ignore(cfg["ignore"]) == ["**-3.0", "20.0-**"]
    assert str(common.ROOT / cfg["pha"]).endswith("work/heasoft/3c120_net.pha")
    assert str(common.ROOT / cfg["rsp"]).endswith("work/heasoft/stdprod.rsp")


def test_science_config_is_valid_and_uses_chi():
    cfg = json.loads((common.ROOT / "configs/xspec_fit/science_3c120.json").read_text())
    assert cfg["stat"] == "chi"
    assert cfg["pha"].endswith("3c120_net.pha")
    assert xf.parse_ignore(cfg["ignore"]) == ["**-3.0", "20.0-**"]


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


def test_component_qualified_names_disambiguate_duplicate_parameters():
    model = FakeModel(
        [FakePar("nH"), FakePar("PhoIndex"), FakePar("norm"),
         FakePar("rel_refl"), FakePar("norm"), FakePar("norm")],
        components=[("TBabs", ["nH"]),
                    ("powerlaw", ["PhoIndex", "norm"]),
                    ("pexrav", ["rel_refl", "norm"]),
                    ("gaussian", ["norm"])])
    xf.apply_param_defaults(model, {
        "pexrav.norm": 7.0, "gaussian.norm": 8.0, "pexrav.rel_refl": 0.5})
    assert model(4).values == [0.5]
    assert model(5).values == [7.0]      # pexrav.norm, not powerlaw.norm
    assert model(6).values == [8.0]      # gaussian.norm
    assert model(3).values == [1.0]      # bare "norm" still means the first one
    xf.apply_param_defaults(model, {"norm": 3.0})
    assert model(3).values == [3.0]


def test_component_qualified_freeze_disambiguates_duplicate_parameters():
    model = FakeModel(
        [FakePar("rel_refl"), FakePar("Redshift"), FakePar("norm"),
         FakePar("norm")],
        components=[("pexrav", ["rel_refl", "Redshift", "norm"]),
                    ("gaussian", ["norm"])])
    xf.apply_freezes(model, {"pexrav.Redshift": True, "gaussian.norm": True})
    assert model(2).frozen is True
    assert model(4).frozen is True
    assert model(1).frozen is False and model(3).frozen is False


def test_component_qualified_name_falls_back_to_known_parameter():
    model = _powerlaw()
    xf.apply_param_defaults(model, {"nosuchcomponent.norm": 2.5})
    assert model(2).values == [2.5]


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


def test_apply_freezes_by_name_and_index():
    model = FakeModel([FakePar("LineE", 6.4), FakePar("Sigma", 0.1), FakePar("norm", 1.0)])
    applied = xf.apply_freezes(model, {"LineE": True, "2": True})
    assert model(1).frozen is True
    assert model(2).frozen is True
    assert model(3).frozen is False
    assert len(applied) == 2


def test_apply_freezes_rejects_unknown_parameter():
    with pytest.raises(ValueError, match="unknown parameter"):
        xf.apply_freezes(_powerlaw(), {"nH": True})


def test_apply_freezes_is_optional():
    assert xf.apply_freezes(_powerlaw(), None) == []
    assert xf.apply_freezes(_powerlaw(), {}) == []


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
    # sigma == 0 stays None; absent both stays None.
    assert rows[1]["sigma"] == 0.02
    assert rows[2]["sigma"] is None
    assert rows[2]["frozen"] is True
    assert [r["index"] for r in rows] == [1, 2, 3]
    assert rows[0]["ci90"] is None


def test_parameter_payload_keeps_the_90_percent_interval():
    model = FakeModel([FakePar("PhoIndex", 1.7, sigma=0.02,
                               error=(1.65, 1.75, "FFFFFFFFF"))])
    row = xf.parameter_payload(model)[0]
    assert row["ci90"] == {"low": 1.65, "high": 1.75, "status": "FFFFFFFFF"}


def test_parameter_payload_ignores_an_empty_error_tuple():
    model = FakeModel([FakePar("norm", 1.0, sigma=0.0, error=(0.0, 0.0, "FFFFFFFFF"))])
    assert xf.parameter_payload(model)[0]["ci90"] is None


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


# --------------------------------------------------------- model comparison
def test_f_survival_matches_the_95_percent_critical_value():
    assert mc.f_survival(4.9646, 1, 10) == pytest.approx(0.05, abs=1e-3)
    assert mc.f_survival(4.1030, 2, 10) == pytest.approx(0.05, abs=1e-3)
    assert mc.f_survival(0.0, 1, 10) == 1.0


def test_f_survival_is_monotonic_in_the_statistic():
    assert mc.f_survival(1.0, 1, 20) > mc.f_survival(5.0, 1, 20)


def test_information_criteria_penalise_extra_parameters():
    criteria = mc.info_criteria(50.0, 2, 50)
    assert criteria["aic"] == pytest.approx(54.0)
    assert criteria["bic"] == pytest.approx(50.0 + 2 * 3.912023)
    assert criteria["n_free"] == 2 and criteria["n_points"] == 50


def test_load_fit_counts_free_parameters(tmp_path):
    payload = {
        "statistic": 20.0, "dof": 8, "n_points": 10, "statistic_per_dof": 2.5,
        "parameters": [
            {"name": "a", "value": 1.0, "frozen": False},
            {"name": "b", "value": 2.0, "frozen": True},
        ],
    }
    (tmp_path / "xspec_fit.json").write_text(json.dumps(payload))
    fit = mc.load_fit(tmp_path)
    assert fit["n_free"] == 1
    assert fit["aic"] == pytest.approx(22.0)
    assert fit["bic"] == pytest.approx(20.0 + 2.302585, abs=1e-4)

def test_free_parameter_indices_skips_frozen_parameters():
    model = FakeModel([FakePar("nH"), FakePar("PhoIndex", frozen=True),
                       FakePar("norm")])
    assert xf.free_parameter_indices(model) == [1, 3]



def test_chi2_survival_function_matches_the_05_critical_value():
    assert mc.chi2_sf(3.8414588, 1) == pytest.approx(0.05, abs=1e-6)
    assert mc.chi2_sf(11.0705, 5) == pytest.approx(0.05, abs=1e-5)
    assert mc.chi2_sf(0.0, 5) == 1.0
    with pytest.raises(ValueError):
        mc.chi2_sf(1.0, 0)


def test_f_test_uses_the_reduced_chi2_of_the_new_fit():
    base = {"label": "M1", "dof": 49, "n_points": 52, "stat": "chi",
            "statistic": 91.02206880750572,
            "statistic_per_dof": 91.02206880750572 / 49,
            "parameters": []}
    new = {"label": "M2", "dof": 48, "n_points": 52, "stat": "chi",
           "statistic": 67.68690534029541,
           "statistic_per_dof": 67.68690534029541 / 48,
           "parameters": []}
    out = mc.compare([base, new], base="M1")
    m2 = [f for f in out if f["label"] == "M2"][0]
    f_expected = (91.02206880750572 - 67.68690534029541) / (
        67.68690534029541 / 48)
    assert m2["f_statistic"] == pytest.approx(f_expected, rel=1e-9)
    # proper F(1, 48) tail; the old delta-chi2/ddof formula gave ~1.4e-5
    assert m2["f_test_p"] == pytest.approx(1.757e-4, rel=2e-2)
    assert m2["chi2_test_p"] == pytest.approx(0.03201, rel=1e-2)
    assert out[0]["f_test_p"] is None
    assert out[0]["f_test_note"]


def test_compare_can_disable_the_f_test_for_non_nested_models():
    base = {"label": "M2", "dof": 48, "n_points": 52, "stat": "chi",
            "statistic": 67.69, "statistic_per_dof": 1.41,
            "parameters": []}
    other = {"label": "CUTOFFPL", "dof": 47, "n_points": 52, "stat": "chi",
             "statistic": 38.86, "statistic_per_dof": 0.83,
             "parameters": []}
    out = mc.compare([base, other], base="M2", f_test=False)
    cut = [f for f in out if f["label"] == "CUTOFFPL"][0]
    assert cut["f_statistic"] is None and cut["f_test_p"] is None
    assert "non-nested" in cut["f_test_note"]
    assert cut["chi2_test_p"] == pytest.approx(0.80, abs=0.02)


def _profile_fit(label, value, chi2, frozen=True):
    return {
        "label": label, "dof": 48, "statistic": chi2,
        "statistic_per_dof": chi2 / 48, "n_free": 4, "aic": chi2 + 8.0,
        "bic": chi2 + 4 * 3.9512437185814275, "n_points": 52, "stat": "chi",
        "parameters": [{"name": "rel_refl", "value": value, "frozen": frozen}],
    }


def test_profile_limit_finds_the_90_percent_upper_limit():
    rows = [(0.00, 57.9379), (0.02, 58.8927), (0.04, 59.8609),
            (0.05, 60.3499), (0.055, 60.5956), (0.06, 60.8420),
            (0.08, 61.8352), (0.10, 62.8401), (0.15, 65.3989),
            (0.20, 68.0179)]
    fits = [_profile_fit(f"rr{value:.3f}", value, chi2) for value, chi2 in rows]
    # a free fit at rel_refl ~ 0 must not enter the fixed-parameter profile
    fits.append(_profile_fit("free", 7.0e-9, 60.667, frozen=False))
    prof = mc.profile_limit(fits, "rel_refl", delta_chi2=2.706)
    assert prof["best"]["label"] == "rr0.000"
    assert prof["best"]["statistic"] == pytest.approx(57.9379)
    assert prof["best"]["aic"] == pytest.approx(65.9379)
    assert prof["best"]["bic"] == pytest.approx(73.7429, abs=1e-3)
    assert prof["bracket"] == [0.055, 0.06]
    # delta chi2 = 2.706 falls between 0.055 (2.6577) and 0.06 (2.9041)
    assert prof["upper_limit_90"] == pytest.approx(0.05598, abs=2e-4)


def test_profile_limit_returns_none_without_two_fixed_points():
    assert mc.profile_limit([_profile_fit("rr0", 0.0, 10.0)], "rel_refl") is None


def test_unabsorbed_flux_rejects_models_without_a_powerlaw_component():
    cutoff = FakeModel(
        [FakePar("nH", 0.1), FakePar("PhoIndex", 1.3),
         FakePar("HighECut", 18.0), FakePar("norm", 0.008),
         FakePar("LineE", 6.4), FakePar("Sigma", 0.1),
         FakePar("norm", 5e-5)],
        components=[("tbabs", ["nH"]),
                    ("cutoffpl", ["PhoIndex", "HighECut", "norm"]),
                    ("gaussian", ["LineE", "Sigma", "norm"])])
    assert xf.unabsorbed_powerlaw_flux(cutoff, "3.0 10.0") is None
    pexrav = FakeModel(
        [FakePar("nH", 1.6), FakePar("PhoIndex", 1.7),
         FakePar("foldE", 100.0), FakePar("rel_refl", 0.0),
         FakePar("norm", 0.013), FakePar("LineE", 6.4),
         FakePar("Sigma", 0.1), FakePar("norm", 5e-5)],
        components=[("tbabs", ["nH"]),
                    ("pexrav", ["PhoIndex", "foldE", "rel_refl", "norm"]),
                    ("gaussian", ["LineE", "Sigma", "norm"])])
    assert xf.unabsorbed_powerlaw_flux(pexrav, "3.0 10.0") is None


def test_unabsorbed_flux_uses_the_powerlaw_component_norm():
    model = FakeModel(
        [FakePar("nH", 1.0), FakePar("PhoIndex", 1.8), FakePar("norm", 0.015)],
        components=[("tbabs", ["nH"]),
                    ("powerlaw", ["PhoIndex", "norm"])])
    out = xf.unabsorbed_powerlaw_flux(model, "3.0 10.0")
    expected = 1.602e-9 * 0.015 * (
        10.0 ** (2.0 - 1.8) - 3.0 ** (2.0 - 1.8)) / (2.0 - 1.8)
    assert out["erg_cm2_s"] == pytest.approx(expected)
    assert out["gamma"] == pytest.approx(1.8)
