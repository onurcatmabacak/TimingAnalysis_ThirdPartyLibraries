"""Unit tests for the doc/registry/product enforcement in check_docs.py.

A throw-away repository fixture is generated from the live registry, so the
tests exercise the real check logic without copying the whole checkout.  Each
test breaks exactly one invariant and asserts that check_docs reports it.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from pipeline import check_docs
from pipeline.tool_registry import DETECTORS, TOOLS

HEAVY = {"xronos_pds", "xspec_fit"}


def _tool_matrix_text() -> str:
    lines = [
        "# Tool matrix", "",
        "The build produces `qpo/base`, 24 light tool images and 2 heavy tool "
        "images — 26 tool images in total.", "",
        "## 1. Runnable Docker images", "",
        "| tool | family | bands | sampling | significance | parallel | licence | upstream |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for tool in TOOLS:
        lines.append(f"| `{tool.name}` | {tool.family} | X-ray | regular | LRT | none | MIT | upstream |")
    lines += [
        "", "## 2. Documented literature recipes", "",
        "| tool | family | bands | why it matters | install | licence |",
        "|---|---|---|---|---|---|",
        "| `eztao` | GP | optical | DRW | pip | MIT |",
    ]
    return "\n".join(lines) + "\n"


def _caveat_text(missing: str | None = None) -> str:
    lines = [
        "# Caveat matrix", "",
        "| tool | status | main caveat | severity |",
        "|---|---|---|---|",
    ]
    for tool in TOOLS:
        if tool.name == missing:
            continue
        status = "external (image built)" if tool.status == "external" else "container"
        lines.append(f"| `{tool.name}` | {status} | caveat | medium |")
    return "\n".join(lines) + "\n"


def _make_repo(tmp_path: Path) -> Path:
    root = tmp_path / "repo"
    root.mkdir()
    names = [t.name for t in TOOLS]
    n_det, n_tools = len(DETECTORS), len(TOOLS)
    n_light = len([n for n in names if n not in HEAVY])
    build = (
        "#!/usr/bin/env bash\n"
        f"TOOLS=( {' '.join(names)} )\n"
        "HEASOFT_TOOLS=( xronos_pds xspec_fit )\n"
    )
    (root / "pipeline/runners").mkdir(parents=True)
    (root / "pipeline/runners/build_images.sh").write_text(build)
    for tool in TOOLS:
        d = root / "Tools" / tool.name
        d.mkdir(parents=True)
        (d / "Dockerfile").write_text("FROM qpo/base\n")
        if tool.status != "external":
            (d / "README.md").write_text(f"# {tool.name}\n")
        cfg = root / tool.config
        cfg.parent.mkdir(parents=True, exist_ok=True)
        cfg.write_text("{}\n")
        if tool.runner.startswith("pipeline/"):
            runner = root / tool.runner
            runner.parent.mkdir(parents=True, exist_ok=True)
            runner.write_text("#!/usr/bin/env bash\n")
    (root / "docs").mkdir()
    (root / "docs/guide.md").write_text("# Guide\n")
    (root / "docs/TOOL_MATRIX.md").write_text(_tool_matrix_text())
    (root / "docs/CAVEAT_MATRIX.md").write_text(_caveat_text())
    (root / "docs/GETTING_STARTED.md").write_text(
        f"make images  # qpo/base + {n_light} light tool images\n")
    (root / "docs/CI.md").write_text(
        f"it builds `qpo/base` plus the {n_light} **light** tool images "
        f"({n_light + 1} `qpo/*` images in total).\n")
    (root / "docs/ROADMAP.md").write_text("Run over the 29-source catalogue.\n")
    (root / "inputs").mkdir()
    (root / "inputs/catalog.json").write_text(json.dumps({"sources": [{}] * 29}))
    index = "\n".join(f"- [`{p.name}`]({p.relative_to(root).as_posix()})"
                      for p in sorted((root / "docs").glob("*.md")))
    (root / "README.md").write_text(
        "# Repo\n\n"
        f"- **A containerised tool matrix.** {n_det} detectors run in Docker images.\n"
        f"# build the light container images (qpo/base + {n_light} tool images)\n"
        f"- **docker** — builds `qpo/base` plus the {n_light} **light** tool images.\n"
        f"| [`DATASETS.md`](docs/guide.md) | archives, 29-source catalogue |\n\n"
        "## Documentation\n\n" + index + "\n")
    return root


@pytest.fixture()
def repo(tmp_path: Path) -> Path:
    return _make_repo(tmp_path)


def test_complete_fixture_passes(repo: Path):
    assert check_docs.collect_errors(repo) == []


def test_missing_dockerfile_is_reported(repo: Path):
    (repo / "Tools/pds_lorentz/Dockerfile").unlink()
    errors = check_docs.check_registry(repo)
    assert any("pds_lorentz: missing Dockerfile" in e for e in errors)


def test_readme_count_mismatch_is_reported(repo: Path):
    readme = repo / "README.md"
    readme.write_text(readme.read_text().replace("17 detectors", "16 detectors"))
    assert any("README.md: docs say" in e for e in check_docs.check_counts(repo))


def test_tool_matrix_missing_row_is_reported(repo: Path):
    matrix = repo / "docs/TOOL_MATRIX.md"
    lines = [ln for ln in matrix.read_text().splitlines() if "`pds_lorentz`" not in ln]
    matrix.write_text("\n".join(lines) + "\n")
    errors = check_docs.check_counts(repo)
    assert any("no tool row for registry tool pds_lorentz" in e for e in errors)


def test_caveat_matrix_missing_row_is_reported(repo: Path):
    (repo / "docs/CAVEAT_MATRIX.md").write_text(_caveat_text(missing="xspec_fit"))
    errors = check_docs.check_caveat_matrix(repo)
    assert any("no row for registry tool xspec_fit" in e for e in errors)


def test_docs_index_missing_link_is_reported(repo: Path):
    (repo / "docs/orphan.md").write_text("# Orphan\n")
    errors = check_docs.check_docs_index(repo)
    assert any("docs/orphan.md is not linked" in e for e in errors)


def test_broken_internal_link_is_reported_but_generated_paths_are_allowed(repo: Path):
    (repo / "docs/guide.md").write_text(
        "# Guide\n\nSee [missing](missing_doc.md) and [logs](../work/run/log.txt).\n")
    errors = check_docs.check_markdown_links(repo)
    assert any("broken internal link 'missing_doc.md'" in e for e in errors)
    assert not any("work/run/log.txt" in e for e in errors)


def test_doc_index_allows_generated_links(repo: Path):
    (repo / "README.md").write_text(
        (repo / "README.md").read_text() + "\nSee [bundle](dist/x.tar.zst).\n")
    assert not any("dist/x.tar.zst" in e for e in check_docs.check_markdown_links(repo))


def _digests(names):
    return {f"qpo/{n}:latest": {"id": "sha256:" + "0" * 64, "repo_digests": [],
                                "created": "2026-12-14T00:00:00Z", "size": 1}
            for n in names}


def test_digest_set_exact_and_schema(repo: Path):
    names = [t.name for t in TOOLS]
    light = [n for n in names if n not in HEAVY]
    path = repo / "docs/image_digests.json"
    path.write_text(json.dumps(_digests(["base"] + light)))
    assert check_docs.check_digests(repo) == []
    # Heavy images are optional (CI does not build them) but allowed.
    path.write_text(json.dumps(_digests(["base"] + light + ["xronos_pds", "xspec_fit"])))
    assert check_docs.check_digests(repo) == []
    # Stale keys are rejected.
    payload = _digests(["base"] + light)
    payload["qpo/heasoft:latest"] = payload["qpo/pylcsim:latest"]
    path.write_text(json.dumps(payload))
    assert any("stale/unknown image key qpo/heasoft:latest" in e
               for e in check_docs.check_digests(repo))
    # Missing required light image is rejected.
    payload = _digests(["base"] + light)
    payload.pop("qpo/pds_lorentz:latest")
    path.write_text(json.dumps(payload))
    assert any("missing required image qpo/pds_lorentz:latest" in e
               for e in check_docs.check_digests(repo))
    # A bare digest string (the old push_images schema) is rejected.
    payload = _digests(["base"] + light)
    payload["qpo/pds_lorentz:latest"] = "sha256:abc"
    path.write_text(json.dumps(payload))
    assert any("not an object" in e for e in check_docs.check_digests(repo))


def test_banned_stale_strings_and_historical_context(repo: Path):
    bad = repo / "docs/bad.md"
    bad.write_text(
        "The xspec_powspec adapter is gone.\n"
        "XSPEC remains external as a spectral fitter.\n"
        "The custom qpo/heasoft layer (removed) is history.\n"
        "A qpo/heasoft image is still current.\n"
        "The residual is a hard excess.\n"
        "The residual is a deficit, not a hard excess.\n"
        "The step is in progress.\n"
        "72 tool results were validated.\n"
        "The 30-source catalogue is used.\n"
        "16 detectors were tested.\n"
        "MaLTPyNT is not shipped as images.\n"
        "A two-sided claim uses boundary-corrected likelihood ratio + Delta BIC.\n"
    )
    errors = check_docs.check_banned_strings(repo)
    joined = "\n".join(errors)
    # Flagged: xspec_powspec, XSPEC remains external, current non-historical
    # qpo/heasoft, bare hard excess, in progress, 72 tool results, 30-source,
    # 16 detectors, not shipped as images, stale likelihood-ratio string.
    for needle in ("xspec_powspec", "XSPEC remains external",
                   "qpo/heasoft image is still current", "a hard excess",
                   "in progress", "72 tool results", "30-source", "16 detectors",
                   "not shipped as images", "boundary-corrected likelihood ratio +"):
        assert needle in joined, f"expected ban for {needle!r}"
    # Not flagged: historical qpo/heasoft and corrected "not a hard excess".
    assert "removed) is history" not in joined
    assert "deficit, not a hard excess" not in joined


# --------------------------------------------------------------- products
def _product_fixture(tmp_path: Path) -> Path:
    root = tmp_path / "repo"
    (root / "docs").mkdir(parents=True)
    (root / "outputs/archival_survey/4U1636").mkdir(parents=True)
    (root / "outputs/xronos_survey").mkdir(parents=True)
    (root / "outputs/xronos_survey_null").mkdir(parents=True)
    (root / "outputs/xronos_band_vet").mkdir(parents=True)
    (root / "outputs/track_analysis").mkdir(parents=True)

    (root / "outputs/archival_survey/qpo_frequency_catalog_summary.json").write_text(json.dumps({
        "_totals": {"n_lines": 28, "n_obs": 27, "n_confirmed": 7, "n_provisional": 21,
                    "n_demoted": 4, "n_withdrawn": 1, "n_rejected": 3}}))
    (root / "outputs/xronos_survey/comparison.json").write_text(json.dumps({
        "totals": {"n_recovered_known": 16, "n_new_candidate": 47,
                   "n_missing_vs_catalogue": 12, "n_catalogue_lines": 28,
                   "n_catalogue_obsids": 27, "n_recovered_confirmed": 3,
                   "n_recovered_provisional": 13},
        "missing_vs_catalogue": [{"source": "4U1608", "obsid": f"O{i}"} for i in range(12)]}))
    (root / "outputs/xronos_survey_null/survey_null.json").write_text(json.dumps({
        "fap": {"pooled": {"n_false_positives": 4, "n_units": 2270,
                            "fap_per_unit": 4 / 2270, "wilson95_high": 0.00452,
                            "n_target_units": 2278,
                            "expected_fp_in_target_units_point": 4.0,
                            "expected_fp_in_target_units": 10.3}},
        "trials": {"n_ind": 7_520_000}}))
    (root / "outputs/xronos_band_vet/summary.json").write_text(json.dumps({
        "n_rows": 6, "n_keep": 0, "n_demote": 6}))
    (root / "outputs/track_analysis/track.json").write_text(json.dumps({
        "xronos_extended": {"tracks": [{"source": "4U1636", "fit": {
            "slope": 0.05061, "slope_error": 0.01489, "t": 3.3998,
            "p_permutation": 0.0018, "sigma_permutation": 3.121, "n_epochs": 31}}]}}))
    (root / "outputs/archival_survey/4U1636/broad_transient_40028-01-09-00.json").write_text(
        json.dumps({
            "verdict": "withdrawn",
            "look_elsewhere": {"p_scan": {"episodes": 0.6458},
                               "n_eff": {"adopted": 28.68},
                               "p_trial": {"episodes": 0.03553}},
            "energy_splits": {"high": {"look_elsewhere": {
                "p_scan": {"episodes": 0.13474}}}}}))

    (root / "docs/ARCHIVAL_SURVEY.md").write_text(
        "The rebuilt catalogue has **28 accepted lines in 27 observations**: 7 confirmed "
        "4U 1608-52 `survey` lines.  "
        "- **Accepted catalogue (rebuilt 2026-12-14):** **28 lines in 27 observations** — "
        "7 confirmed 4U 1608-52 `survey` lines, 21 provisional lines (20 "
        "`coadded_provisional` + 1 `broadline_provisional`), 4 veto-demoted, 1 "
        "U38-withdrawn and 3 rejected.  "
        "**16 recovered-known catalogue lines** (3 confirmed `survey` lines and 13 "
        "`coadded_provisional`/`broadline_provisional` lines) and **47 new candidates**. "
        "**Twelve** catalogue lines in 12 observations have no 2% 16 s survey match.  "
        "4/2,270 units, FAP 0.176% (95% upper 0.452%), expected 4.0 per 2,278 units "
        "(95% upper 10.3); 7,520,000 trials; 46 -> 41 -> 38 and 47 -> 42 -> 38; "
        "0/6 keep.\n")
    (root / "docs/UNRESOLVED_ITEMS.md").write_text(
        "The accepted catalogue is **28 lines in 27 observations**.  "
        "recovers **16 of the 28** rebuilt-catalogue line entries and lists **47 new "
        "candidates**.  Twelve catalogue lines have no 2 % 16 s survey match, all in 12 "
        "observations.  4/2,270 units; 0.176%; 0.452%; 2,278; 4.0; 10.3; 7.52e6; "
        "46 -> 41 -> 38; 47 -> 42 -> 38; 0/6 keep; "
        "0.0506 ± 0.0149 Hz/(c/s), t = 3.40, p = 0.0018; 31 epochs; "
        "p_scan = 0.646 and p_scan = 0.135.\n")
    (root / "docs/ROADMAP.md").write_text(
        "(28 lines in 27 observations; 7 confirmed lines in 6 epochs, all 4U 1608-52; "
        "21 provisional). 3.1σ trend at 31 epochs, 0.0506 ± 0.0149 Hz/(c/s), "
        "permutation p = 0.0018.\n")
    (root / "docs/HEASOFT_INSTALL.md").write_text(
        "it recovers **16 of the 28** rebuilt-catalogue lines and leaves **47** new "
        "candidates.\n")
    (root / "docs/XRONOS_SURVEY_STATISTICS.md").write_text(
        "4/2,270 units, FAP 0.176% (95% upper 0.452%), expected 4.0 per 2,278 units "
        "(95% upper 10.3); 7,520,000 trials; 46 -> 41 -> 38 and 47 -> 42 -> 38.\n")
    (root / "docs/VETTING.md").write_text(
        "**6 rows tested: 0 keep, 6 demote (0/6 keep).**\n")
    (root / "docs/U38_BROAD_TRANSIENT.md").write_text(
        "**WITHDRAWN** — p_scan = 0.6458, hard band p_scan = 0.1347, N_eff = 28.7, "
        "p_trial = 0.0355.\n")
    return root


def test_product_checks_pass_and_catch_mismatches(tmp_path: Path):
    root = _product_fixture(tmp_path)
    assert check_docs.check_products(root) == []

    arch = root / "docs/ARCHIVAL_SURVEY.md"
    arch.write_text(arch.read_text().replace("**16 recovered-known", "**15 recovered-known"))
    assert any("recovered-known" in e for e in check_docs.check_products(root))

    root2 = _product_fixture(tmp_path / "second")
    u38 = root2 / "outputs/archival_survey/4U1636/broad_transient_40028-01-09-00.json"
    payload = json.loads(u38.read_text())
    payload["look_elsewhere"]["p_scan"]["episodes"] = 0.2
    u38.write_text(json.dumps(payload))
    assert any("U38" in e for e in check_docs.check_products(root2))

    root3 = _product_fixture(tmp_path / "third")
    cmp_path = root3 / "outputs/xronos_survey/comparison.json"
    payload = json.loads(cmp_path.read_text())
    payload["totals"]["n_new_candidate"] = 40
    cmp_path.write_text(json.dumps(payload))
    assert any("new candidates" in e for e in check_docs.check_products(root3))
