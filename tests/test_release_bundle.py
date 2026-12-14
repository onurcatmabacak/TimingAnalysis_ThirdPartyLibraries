"""Release-bundle determinism, dirty-flag and generated-file exclusion tests.

Builds two consecutive bundles in a throw-away git repository using the real
``pipeline/runners/make_release_bundle.sh`` script.  Checks:

* two builds at the same commit produce the same archive sha256;
* a clean tree gives ``qpo-analysis-<shortsha>`` (no ``-dirty``), while a
  modified tracked file gives ``...-dirty`` and ``MANIFEST.git.dirty == true``;
* git-ignored ``docs/image_digests.json`` and ``configs/*/_fixed_auto.json``
  neither enter the archive nor the ``config_sha256`` map (they are declared
  via ``image_digests`` / ``config_sha256_scope`` instead);
* old ``qpo-analysis-*`` archives are pruned before the new one is written.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "pipeline/runners/make_release_bundle.sh"


def _git(repo: Path, *args: str) -> str:
    env = {**os.environ, "GIT_AUTHOR_NAME": "test", "GIT_AUTHOR_EMAIL": "test@example.com",
           "GIT_COMMITTER_NAME": "test", "GIT_COMMITTER_EMAIL": "test@example.com"}
    out = subprocess.run(["git", *args], cwd=repo, env=env, check=True,
                         capture_output=True, text=True)
    return out.stdout.strip()


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _build(repo: Path) -> Path:
    env = {**os.environ, "PYTHON": sys.executable}
    res = subprocess.run(["bash", str(repo / "pipeline/runners/make_release_bundle.sh")],
                         cwd=repo, env=env, capture_output=True, text=True)
    assert res.returncode == 0, f"release bundle failed:\n{res.stdout}\n{res.stderr}"
    archives = sorted((repo / "dist").glob("qpo-analysis-*.tar.*"))
    archives = [p for p in archives if p.suffix in (".zst", ".gz")]
    assert len(archives) == 1, f"expected exactly one archive, got {archives}"
    return archives[0]


def _extract(archive: Path, dest: Path) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    if archive.suffix == ".zst":
        subprocess.run(f"zstd -dc {archive} | tar -xf - -C {dest}", shell=True, check=True)
    else:
        subprocess.run(["tar", "-xzf", str(archive), "-C", str(dest)], check=True)


@pytest.fixture()
def bundle_repo(tmp_path: Path) -> Path:
    repo = tmp_path / "repo"
    (repo / "pipeline/runners").mkdir(parents=True)
    shutil.copy2(SCRIPT, repo / "pipeline/runners/make_release_bundle.sh")
    (repo / "docs").mkdir()
    (repo / "configs").mkdir()
    (repo / "schemas").mkdir()
    (repo / "outputs/tool/KEY").mkdir(parents=True)
    (repo / ".gitignore").write_text(
        "dist/\ndocs/image_digests.json\nconfigs/*/_fixed_auto.json\n")
    (repo / "docs/guide.md").write_text("# Guide\n")
    (repo / "configs/a.json").write_text('{"a": 1}\n')
    (repo / "configs/b.json").write_text('{"b": 2}\n')
    (repo / "schemas/s.json").write_text('{"schema": "x"}\n')
    (repo / "outputs/tool/KEY/qpo_summary.json").write_text('{"status": "ok"}\n')
    (repo / "outputs/tool/KEY/notes.md").write_text("# notes\n")
    (repo / "outputs/tool/KEY/plot.png").write_bytes(b"png-binary")
    # Generated, git-ignored files that must not enter the bundle or hashes.
    (repo / "docs/image_digests.json").write_text(
        json.dumps({"qpo/base:latest": {"id": "sha256:" + "0" * 64,
                                        "repo_digests": [], "created": "x", "size": 1}},
                   indent=2, sort_keys=True) + "\n")
    (repo / "configs/gp_celerite").mkdir()
    (repo / "configs/gp_celerite/_fixed_auto.json").write_text('{"generated": true}\n')
    _git(repo, "init", "-q")
    _git(repo, "config", "user.email", "test@example.com")
    _git(repo, "config", "user.name", "test")
    _git(repo, "add", ".")
    _git(repo, "commit", "-q", "-m", "fixture")
    return repo


def test_bundle_is_deterministic_and_excludes_generated_files(bundle_repo: Path):
    repo = bundle_repo
    short = _git(repo, "rev-parse", "--short", "HEAD")
    dist = repo / "dist"
    dist.mkdir()
    (dist / "qpo-analysis-old-archive.tar.zst").write_bytes(b"old")
    (dist / "qpo-analysis-old-archive.tar.zst.sha256").write_text("old\n")

    first = _build(repo)
    assert first.name == f"qpo-analysis-{short}.tar.zst" or first.name == f"qpo-analysis-{short}.tar.gz"
    assert "-dirty" not in first.name
    # Old archive and its sidecar were pruned before writing the new one.
    assert not (dist / "qpo-analysis-old-archive.tar.zst").exists()
    assert not (dist / "qpo-analysis-old-archive.tar.zst.sha256").exists()
    sha_first = _sha256(first)

    second = _build(repo)
    assert _sha256(second) == sha_first, "two builds at the same commit differ"
    assert len([p for p in dist.iterdir() if p.name.startswith("qpo-analysis-")]) == 2  # archive + .sha256

    extract_dir = repo.parent / "extracted"
    _extract(first, extract_dir)
    bundle_root = extract_dir / first.name.split(".tar")[0]
    manifest = json.loads((bundle_root / "MANIFEST.json").read_text())
    assert manifest["git"]["dirty"] is False
    assert manifest["git"]["commit"] == _git(repo, "rev-parse", "HEAD")
    assert manifest["config_sha256"] == {
        "configs/a.json": _sha256(repo / "configs/a.json"),
        "configs/b.json": _sha256(repo / "configs/b.json"),
    }
    assert "generated" in manifest["config_sha256_scope"]
    # Git-ignored docs/image_digests.json is declared, not bundled.
    assert not (bundle_root / "docs/image_digests.json").exists()
    assert manifest["image_digests"] == json.loads((repo / "docs/image_digests.json").read_text())
    assert manifest["image_digests_sha256"] == _sha256(repo / "docs/image_digests.json")
    assert not (bundle_root / "configs/gp_celerite/_fixed_auto.json").exists()
    # Binary products stay out of the text-only bundle.
    assert not list(bundle_root.rglob("*.png"))
    # The sidecar matches the archive.
    sidecar = first.with_name(first.name + ".sha256")
    assert sidecar.exists() and _sha256(first) in sidecar.read_text()


def test_dirty_tree_is_reported_and_renamed(bundle_repo: Path):
    repo = bundle_repo
    clean = _build(repo)
    assert "-dirty" not in clean.name
    (repo / "configs/a.json").write_text('{"a": 999}\n')
    dirty = _build(repo)
    assert dirty.name.endswith("-dirty.tar.zst") or dirty.name.endswith("-dirty.tar.gz")
    assert _git(repo, "status", "--porcelain", "--", "configs/a.json").strip() == "M configs/a.json"
    extract_dir = repo.parent / "dirty-extract"
    _extract(dirty, extract_dir)
    bundle_root = extract_dir / dirty.name.split(".tar")[0]
    manifest = json.loads((bundle_root / "MANIFEST.json").read_text())
    assert manifest["git"]["dirty"] is True
    # The old clean archive is pruned: dist holds only the current dirty bundle.
    archives = [p for p in (repo / "dist").glob("qpo-analysis-*.tar.*")
                if p.suffix in (".zst", ".gz")]
    assert len(archives) == 1 and archives[0] == dirty
