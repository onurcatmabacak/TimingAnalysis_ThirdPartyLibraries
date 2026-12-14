"""Wave-4 engineering guards: scripts, provenance and script/doc consistency."""
from __future__ import annotations

import hashlib
import importlib
import inspect
import json
import subprocess
from pathlib import Path

import pytest

from pipeline import fetch_rxte, io_layout, research_query, tool_registry

ROOT = Path(__file__).resolve().parents[1]


def _read(rel: str) -> str:
    return (ROOT / rel).read_text()


# ------------------------------------------------------------ build_official
def test_build_official_disk_guard_is_25_gb_and_keeps_preflight():
    text = _read("Tools/heasoft/build_official.sh")
    assert "need_kb=$((25 * 1024 * 1024))" in text
    assert ">= 25 GB" in text and "< 25 GB" in text
    assert "15 * 1024 * 1024" not in text
    assert "--preflight" in text
    assert "build cache" in text.lower()


# ------------------------------------------------------------- image digests
def test_push_images_uses_the_record_image_digests_schema():
    push = _read("pipeline/runners/push_images.sh")
    record = _read("pipeline/runners/record_image_digests.sh")
    for key in ('"id"', '"repo_digests"', '"created"', '"size"'):
        assert key in push, f"push_images.sh missing {key}"
        assert key in record, f"record_image_digests.sh missing {key}"
    # The old push script stored a bare digest string under the registry target.
    assert "data[target] = matching[0]" not in push
    assert "data[image] = {" in push


def test_image_digests_has_no_stale_keys_when_present():
    path = ROOT / "docs/image_digests.json"
    if not path.exists():
        pytest.skip("docs/image_digests.json is generated/ignored")
    keys = set(json.loads(path.read_text()))
    assert "qpo/heasoft:latest" not in keys
    assert "qpo/maltpynt_probe:latest" not in keys
    assert "qpo/xronos_pds:latest" in keys


# ---------------------------------------------------------------- fetch_rxte
def test_select_event_file_picks_the_largest_explicitly(monkeypatch):
    monkeypatch.setattr(fetch_rxte, "_event_urls",
                        lambda base: [base + "pca/a.evt.gz", base + "pca/b.evt.gz",
                                      base + "pca/c.evt.gz"])
    sizes = {"a.evt.gz": 100, "b.evt.gz": 900, "c.evt.gz": 300}
    monkeypatch.setattr(fetch_rxte, "_head_size",
                        lambda url: sizes[url.rsplit("/", 1)[-1]])
    assert fetch_rxte._select_event_file("http://x/obs/") == ("http://x/obs/pca/b.evt.gz", 900)
    assert fetch_rxte._event_url("http://x/obs/") == "http://x/obs/pca/b.evt.gz"
    # No Content-Length -> deterministic first URL and unknown size, not "largest".
    monkeypatch.setattr(fetch_rxte, "_head_size", lambda url: None)
    assert fetch_rxte._select_event_file("http://x/obs/") == ("http://x/obs/pca/a.evt.gz", None)


def test_fetch_rxte_records_sha256_provenance(monkeypatch, tmp_path):
    monkeypatch.setattr(io_layout, "INPUT_ROOT", tmp_path)
    monkeypatch.setattr(fetch_rxte, "_links",
                        lambda name, obsid=None: [("OBS1", 1000.0, "http://x/OBS1/", 1.0, 2.0)])
    monkeypatch.setattr(fetch_rxte, "_select_event_file",
                        lambda base: (base + "pca/x.evt.gz", 10))
    monkeypatch.setattr(fetch_rxte, "_head_size", lambda url: 10)

    payload = b"fake-event-file"

    def fake_run(cmd, **kwargs):
        if cmd[:2] == ["curl", "-sfL"] and "-o" in cmd:
            Path(cmd[cmd.index("-o") + 1]).write_bytes(payload)
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(fetch_rxte.subprocess, "run", fake_run)
    out = fetch_rxte.fetch("Test Source", "TEST_RXTE_X-ray", max_mb=1.0)
    expected = hashlib.sha256(payload).hexdigest()
    assert out["sha256"] == expected
    manifest = json.loads((tmp_path / "TEST_RXTE_X-ray/source.json").read_text())
    assert manifest["provenance"] == "provenance.json"
    prov = json.loads((tmp_path / "TEST_RXTE_X-ray/provenance.json").read_text())
    assert prov["sha256"] == expected
    assert prov["size_bytes"] == len(payload)
    assert prov["obsid"] == "OBS1"


# ------------------------------------------------------------ research_query
def test_research_query_does_not_hardcode_a_home_directory(monkeypatch, tmp_path):
    assert "/home/onur" not in inspect.getsource(research_query)
    monkeypatch.delenv("PHYSICS_INTERN_HOME", raising=False)
    monkeypatch.setenv("HOME", str(tmp_path))
    reloaded = importlib.reload(research_query)
    assert reloaded.DEFAULT_HOME == tmp_path / "Documents" / "physics-intern"
    monkeypatch.setenv("PHYSICS_INTERN_HOME", str(tmp_path / "custom"))
    reloaded = importlib.reload(research_query)
    assert reloaded.DEFAULT_HOME == tmp_path / "custom"
    monkeypatch.delenv("PHYSICS_INTERN_HOME", raising=False)
    monkeypatch.undo()
    importlib.reload(research_query)


# ------------------------------------------------------------- registry docs
def test_registry_docstring_describes_docker_only_execution():
    doc = tool_registry.__doc__
    assert "All analysis tools execute in Docker" in doc
    assert "runs in ``qpo/<name>:latest``" in doc
    assert "runnable in the project venv" not in doc


def test_registry_xronos_wording_is_canonical():
    tool = tool_registry.BY_NAME["xronos_pds"]
    assert "one-sided" in tool.significance
    assert "XSPEC remains external" not in tool.caveat
    assert "qpo/xspec_fit" in tool.caveat
    assert "MaLTPyNT" in tool_registry.BY_NAME["maltpynt_pds"].description


def test_docker_architecture_lists_both_heasoft_children():
    text = _read("docs/DOCKER_ARCHITECTURE.md")
    assert "qpo/xspec_fit" in text
    assert "qpo/xronos_pds" in text
    assert "only child of the official image" not in text
