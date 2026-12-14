"""Fail if the registry, Dockerfiles, configs, runners and docs drift apart.

Beyond the original wiring checks (Dockerfile/README/config/runner/build script
must exist for every non-external tool) this enforces:

* registry <-> ``build_images.sh`` <-> ``TOOL_MATRIX.md`` rows <-> README/CI
  counts (26 tools, 17 detectors, 24 light + 2 heavy images);
* one ``CAVEAT_MATRIX.md`` row per registry tool;
* every documentation file is reachable from the README docs index;
* every internal Markdown link resolves (targets under git-ignored generated
  trees such as ``work/``, ``outputs/`` and ``dist/`` are allowed to be absent);
* when ``docs/image_digests.json`` exists, its key set is exactly
  qpo/base + the tool images (heavy images optional; no stale keys), and each
  entry uses the ``id``/``repo_digests``/``created``/``size`` schema;
* banned stale strings (for example ``xspec_powspec``, ``XSPEC remains
  external``, non-historical ``qpo/heasoft``, "72 tool results"), with narrow
  historical/corrected-context allow-lists;
* when ``outputs/`` exists, the headline catalogue / comparison / null /
  vetting / track / U38 numbers quoted in the docs match the products.

Everything under ``outputs/`` and ``work/`` is generated and absent from a
clean CI checkout, so the product-consistency checks are conditional on the
products existing.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import io_layout
from pipeline.tool_registry import DETECTORS, TOOLS

ROOT = io_layout.ROOT
ALLOWED_LITERATURE_TOOLS = {"eztao", "redfit", "pylag"}
GENERATED_PREFIXES = ("work/", "outputs/", "dist/", "docs/image_digests.json")


def _read(path: Path) -> str | None:
    try:
        return path.read_text()
    except OSError:
        return None


def _flat(text: str) -> str:
    """Collapse whitespace so prose checks survive line wrapping."""
    return " ".join(text.split())


def _tracked_paths(root: Path) -> list[str]:
    """Tracked files (relative posix paths); falls back to a filesystem walk."""
    try:
        out = subprocess.run(["git", "ls-files", "-z"], cwd=root,
                             capture_output=True, check=True).stdout
        paths = [p for p in out.decode().split("\0") if p]
        if paths:
            return sorted(paths)
    except Exception:  # noqa: BLE001 - not a git checkout (tests use tmp trees)
        pass
    skip = {".git", "work", "outputs", "dist", ".venv", "__pycache__"}
    return sorted(str(p.relative_to(root)).replace("\\", "/")
                  for p in root.rglob("*")
                  if p.is_file() and not skip.intersection(p.relative_to(root).parts))


def _parse_bash_array(text: str, name: str) -> list[str]:
    match = re.search(rf"^{re.escape(name)}=\((.*?)\)", text, re.S | re.M)
    if not match:
        return []
    return match.group(1).split()


def _image_layout(root: Path) -> tuple[list[str], set[str], list[str], list[str]]:
    """Return (tool_names, heavy_set, light_names, errors) from build_images.sh."""
    errors: list[str] = []
    build = _read(root / "pipeline/runners/build_images.sh")
    if build is None:
        return [], set(), [], ["missing pipeline/runners/build_images.sh"]
    names = _parse_bash_array(build, "TOOLS")
    heavy = set(_parse_bash_array(build, "HEASOFT_TOOLS"))
    registry = [t.name for t in TOOLS]
    if not names:
        errors.append("build_images.sh: TOOLS array not found")
    if set(names) != set(registry):
        errors.append("build_images.sh: TOOLS != registry "
                      f"(only in build: {sorted(set(names) - set(registry))}; "
                      f"only in registry: {sorted(set(registry) - set(names))})")
    unknown_heavy = heavy - set(names)
    if unknown_heavy:
        errors.append(f"build_images.sh: HEASOFT_TOOLS not in TOOLS: {sorted(unknown_heavy)}")
    light = [n for n in names if n not in heavy]
    return names, heavy, light, errors


def _markdown_tables(text: str) -> list[dict]:
    tables: list[list[list[str]]] = []
    cur: list[list[str]] = []
    for raw in text.splitlines():
        line = raw.strip()
        if line.startswith("|") and line.endswith("|"):
            cells = [c.strip() for c in line.strip("|").split("|")]
            cur.append(cells)
        else:
            if cur:
                tables.append(cur)
                cur = []
    if cur:
        tables.append(cur)
    out = []
    for table in tables:
        if len(table) >= 2 and all(set(c) <= set("-: ") for c in table[1]):
            out.append({"header": table[0], "rows": table[2:]})
    return out


def _table_tool_rows(text: str, header_start: list[str]) -> dict[str, list[str]]:
    rows: dict[str, list[str]] = {}
    for table in _markdown_tables(text):
        header = [h.lower() for h in table["header"]]
        if len(header) >= len(header_start) and header[:len(header_start)] == header_start:
            for cells in table["rows"]:
                match = re.search(r"`([a-z0-9_]+)`", cells[0]) if cells else None
                if match:
                    rows[match.group(1)] = cells
    return rows


# ------------------------------------------------------------- registry/wiring
def check_registry(root: Path = ROOT) -> list[str]:
    errors: list[str] = []
    matrix = _read(root / "docs/TOOL_MATRIX.md") or ""
    _names, _heavy, _light, layout_errors = _image_layout(root)
    errors.extend(layout_errors)
    for tool in TOOLS:
        tool_dir = root / "Tools" / tool.name
        if not (tool_dir / "Dockerfile").exists():
            errors.append(f"{tool.name}: missing Dockerfile")
        if not (tool_dir / "README.md").exists() and tool.status != "external":
            errors.append(f"{tool.name}: missing README")
        if not (root / tool.config).exists():
            errors.append(f"{tool.name}: missing config {tool.config}")
        if tool.runner.startswith("pipeline/") and not (root / tool.runner).exists():
            errors.append(f"{tool.name}: missing runner {tool.runner}")
    return errors


# -------------------------------------------------------------------- counts
def _expect_count(errors: list[str], label: str, text: str, pattern: str,
                  expected: int, flags: int = 0) -> None:
    matches = re.findall(pattern, text, flags)
    if not matches:
        errors.append(f"{label}: expected count statement not found ({pattern})")
        return
    values = {int(m) if isinstance(m, str) else int(m[0]) for m in matches}
    if values != {expected}:
        errors.append(f"{label}: docs say {sorted(values)}, expected {expected} ({pattern})")


def check_counts(root: Path = ROOT) -> list[str]:
    errors: list[str] = []
    names, heavy, light, layout_errors = _image_layout(root)
    errors.extend(layout_errors)
    n_tools, n_det, n_light, n_heavy = len(TOOLS), len(DETECTORS), len(light), len(heavy)
    registry_names = {t.name for t in TOOLS}

    readme = _flat(_read(root / "README.md") or "")
    _expect_count(errors, "README.md", readme, r"(\d+)\s+detectors?\b", n_det, re.I)
    _expect_count(errors, "README.md", readme, r"qpo/base \+ (\d+) tool images", n_light)
    _expect_count(errors, "README.md", readme, r"(\d+) \*\*light\*\* tool images", n_light)

    getting = _flat(_read(root / "docs/GETTING_STARTED.md") or "")
    _expect_count(errors, "docs/GETTING_STARTED.md", getting,
                  r"qpo/base \+ (\d+) light tool images", n_light)

    ci = _flat(_read(root / "docs/CI.md") or "")
    _expect_count(errors, "docs/CI.md", ci, r"(\d+) \*\*light\*\* tool images", n_light)
    _expect_count(errors, "docs/CI.md", ci, r"\((\d+) `qpo/\*` images in total\)", n_light + 1)

    matrix = _read(root / "docs/TOOL_MATRIX.md") or ""
    flat_matrix = _flat(matrix)
    _expect_count(errors, "docs/TOOL_MATRIX.md", flat_matrix,
                  r"(\d+) light tool images", n_light)
    _expect_count(errors, "docs/TOOL_MATRIX.md", flat_matrix,
                  r"(\d+) tool images in total", n_tools)

    rows = _table_tool_rows(matrix, ["tool", "family"])
    for name in sorted(registry_names - set(rows)):
        errors.append(f"docs/TOOL_MATRIX.md: no tool row for registry tool {name}")
    for name in sorted(set(rows) - registry_names - ALLOWED_LITERATURE_TOOLS):
        errors.append(f"docs/TOOL_MATRIX.md: unexpected tool row {name}")
    # Section 1 (Runnable Docker images) must list every registry tool.
    runnable = _table_tool_rows(matrix, ["tool", "family", "bands", "sampling"])
    for name in sorted(registry_names - set(runnable)):
        errors.append(f"docs/TOOL_MATRIX.md: {name} is not in the runnable-image table")
    for name in sorted(ALLOWED_LITERATURE_TOOLS & set(runnable)):
        errors.append(f"docs/TOOL_MATRIX.md: literature-only {name} is in the runnable-image table")

    catalog_path = root / "inputs/catalog.json"
    if catalog_path.exists():
        try:
            n_sources = len(json.loads(catalog_path.read_text())["sources"])
        except Exception:  # noqa: BLE001
            n_sources = None
        if n_sources is not None:
            for doc in ("README.md", "docs/ROADMAP.md"):
                flat = _flat(_read(root / doc) or "")
                for value in re.findall(r"(\d+)-source catalogue", flat):
                    if int(value) != n_sources:
                        errors.append(f"{doc}: {value}-source catalogue, "
                                      f"inputs/catalog.json has {n_sources} sources")
    return errors


# ------------------------------------------------------------- tool/caveat docs
def check_caveat_matrix(root: Path = ROOT) -> list[str]:
    errors: list[str] = []
    text = _read(root / "docs/CAVEAT_MATRIX.md")
    if text is None:
        return ["docs/CAVEAT_MATRIX.md: missing"]
    rows = _table_tool_rows(text, ["tool", "status", "main caveat", "severity"])
    registry = {t.name: t for t in TOOLS}
    for name in sorted(set(registry) - set(rows)):
        errors.append(f"docs/CAVEAT_MATRIX.md: no row for registry tool {name}")
    for name in sorted(set(rows) - set(registry)):
        errors.append(f"docs/CAVEAT_MATRIX.md: row for unknown tool {name}")
    for name, cells in rows.items():
        tool = registry.get(name)
        if tool is None or len(cells) < 3:
            continue
        status = cells[1].strip().lower()
        expected = "external" if tool.status == "external" else "container"
        if not status.startswith(expected):
            errors.append(f"docs/CAVEAT_MATRIX.md: {name} status {cells[1]!r} "
                          f"does not match registry status {tool.status!r}")
    return errors


def _markdown_links(text: str) -> list[str]:
    text = re.sub(r"```.*?```", "", text, flags=re.S)
    text = re.sub(r"`[^`]*`", "", text)
    out = []
    for match in re.finditer(r"!?\[[^\]]*\]\(([^)]+)\)", text):
        target = match.group(1).strip()
        if target.startswith("<") and ">" in target:
            target = target[1:target.index(">")]
        else:
            target = target.split(" ")[0]
        out.append(target)
    return out


def check_docs_index(root: Path = ROOT) -> list[str]:
    errors: list[str] = []
    readme = _read(root / "README.md")
    if readme is None:
        return ["README.md: missing"]
    linked: set[Path] = set()
    for target in _markdown_links(readme):
        if target.startswith(("http://", "https://", "mailto:", "#")):
            continue
        path = target.split("#")[0]
        if not path or path.startswith("/"):
            continue
        linked.add((root / path).resolve())
    for rel in _tracked_paths(root):
        if not rel.endswith(".md") or not rel.startswith("docs/"):
            continue
        if (root / rel).resolve() not in linked:
            errors.append(f"docs index: {rel} is not linked from README.md")
    return errors


def _target_allowed_absent(rel: str) -> bool:
    if rel.startswith(GENERATED_PREFIXES):
        return True
    if rel.startswith("inputs/") and "/raw/" in rel:
        return True
    if re.fullmatch(r"configs/[^/]+/_fixed_auto\.json", rel):
        return True
    return False


def check_markdown_links(root: Path = ROOT) -> list[str]:
    errors: list[str] = []
    resolved_root = root.resolve()
    for rel in _tracked_paths(root):
        if not rel.endswith(".md"):
            continue
        path = root / rel
        text = _read(path)
        if text is None:
            continue
        for target in _markdown_links(text):
            if target.startswith(("http://", "https://", "mailto:", "ftp://", "#", "data:")):
                continue
            clean = target.split("#")[0].strip()
            if not clean or clean.startswith("/"):
                continue
            candidate = (path.parent / clean).resolve()
            try:
                target_rel = candidate.relative_to(resolved_root).as_posix()
            except ValueError:
                target_rel = str(candidate)
            if candidate.exists():
                continue
            if _target_allowed_absent(target_rel):
                continue
            errors.append(f"{rel}: broken internal link {target!r} -> {target_rel}")
    return errors


# -------------------------------------------------------------------- digests
def check_digests(root: Path = ROOT) -> list[str]:
    errors: list[str] = []
    digests_path = root / "docs/image_digests.json"
    if not digests_path.exists():
        return errors
    try:
        digests = json.loads(digests_path.read_text())
    except Exception as exc:  # noqa: BLE001
        return [f"docs/image_digests.json: invalid JSON ({exc})"]
    if not isinstance(digests, dict):
        return ["docs/image_digests.json: top level must be an object"]
    names, heavy, _light, layout_errors = _image_layout(root)
    errors.extend(layout_errors)
    allowed = {"qpo/base:latest"} | {f"qpo/{n}:latest" for n in names}
    required = {"qpo/base:latest"} | {f"qpo/{n}:latest" for n in names if n not in heavy}
    for key in sorted(set(digests) - allowed):
        errors.append(f"docs/image_digests.json: stale/unknown image key {key}")
    for key in sorted(required - set(digests)):
        errors.append(f"docs/image_digests.json: missing required image {key}")
    for key, value in sorted(digests.items()):
        if not isinstance(value, dict):
            errors.append(f"docs/image_digests.json: {key} is not an object (digest string schema?)")
            continue
        missing = {"id", "repo_digests", "created", "size"} - set(value)
        if missing:
            errors.append(f"docs/image_digests.json: {key} missing fields {sorted(missing)}")
        if not isinstance(value.get("repo_digests"), list):
            errors.append(f"docs/image_digests.json: {key}.repo_digests must be a list")
    return errors


# ------------------------------------------------------------- banned wording
def _has_history_marker(line: str) -> bool:
    low = line.lower()
    return any(marker in low for marker in (
        "removed", "historical", "history", "earlier", "superseded", "former",
        "custom", "replaced", "deleted", "was added", "old ",
    ))


def _hard_excess_corrected(line: str) -> bool:
    low = line.lower()
    return any(marker in low for marker in (
        "deficit", "not a hard excess", "rather than a hard excess",
        "not hard excess", "earlier description",
    ))


BANNED_RULES: tuple[dict, ...] = (
    {"name": "xspec_powspec", "pattern": re.compile(r"xspec_powspec", re.I)},
    {"name": "qpo/heasoft outside history", "pattern": re.compile(r"qpo/heasoft", re.I),
     "allow": _has_history_marker},
    {"name": "qpo/maltpynt_probe", "pattern": re.compile(r"qpo/maltpynt_probe", re.I)},
    {"name": "6.18 GB outside history", "pattern": re.compile(r"6\.18\s*GB", re.I),
     "allow": _has_history_marker},
    {"name": "XSPEC remains external",
     "pattern": re.compile(r"XSPEC (?:itself )?remains external", re.I)},
    {"name": "XSPEC remains external (sentence variant)",
     "pattern": re.compile(r"remains external as a spectral fitter", re.I)},
    {"name": "hard excess outside corrected context",
     "pattern": re.compile(r"hard excess", re.I), "allow": _hard_excess_corrected},
    {"name": "256 s seed pending", "pattern": re.compile(r"256\s*s\s*seed\s*pending", re.I)},
    {"name": "in progress", "pattern": re.compile(r"\bin progress\b", re.I)},
    {"name": "72 tool results", "pattern": re.compile(r"\b72\s+tool results\b", re.I)},
    {"name": "30 sources", "pattern": re.compile(r"\b30[- ]sources?\b", re.I)},
    {"name": "16 detectors", "pattern": re.compile(r"\b16[- ]detectors?\b", re.I)},
    {"name": "not shipped as images", "pattern": re.compile(r"not shipped as images", re.I)},
    {"name": "no full spectral-timing layer",
     "pattern": re.compile(r"no full spectral-timing layer", re.I)},
    {"name": "no real simultaneous multi-band",
     "pattern": re.compile(r"no real simultaneous multi-band", re.I)},
    {"name": "only child of the official image",
     "pattern": re.compile(r"only child of the official image", re.I)},
    {"name": "stale two-sided significance string",
     "pattern": re.compile(r"boundary-corrected likelihood ratio \+", re.I)},
    {"name": "stale XSPEC powspec wording",
     "pattern": re.compile(r"XSPEC's ``powspec``|XSPEC's `powspec`", re.I)},
)


def _scan_files(root: Path) -> list[str]:
    # tests deliberately contain the stale phrases they guard against, and this
    # module defines the rule patterns themselves.
    return [rel for rel in _tracked_paths(root)
            if not rel.startswith("tests/") and rel != "pipeline/check_docs.py"
            and (rel.endswith((".md", ".py", ".yml", ".yaml", ".sh"))
                 or rel in ("Makefile",))]


def check_banned_strings(root: Path = ROOT) -> list[str]:
    errors: list[str] = []
    for rel in _scan_files(root):
        text = _read(root / rel)
        if text is None:
            continue
        for lineno, line in enumerate(text.splitlines(), 1):
            for rule in BANNED_RULES:
                if not rule["pattern"].search(line):
                    continue
                allow = rule.get("allow")
                if allow is not None and allow(line):
                    continue
                errors.append(f"{rel}:{lineno}: banned stale text "
                              f"({rule['name']}): {line.strip()[:140]}")
    return errors


# --------------------------------------------------------- product consistency
def _int_groups(expected: tuple[int, ...]) -> tuple[int, ...]:
    return expected


def _check_pattern(errors: list[str], label: str, text: str, pattern: str,
                   expected: tuple[int, ...], flags: int = 0) -> None:
    match = re.search(pattern, text, flags)
    if not match:
        errors.append(f"product check: {label}: expected statement not found "
                      f"(/{pattern}/)")
        return
    got = tuple(int(g) for g in match.groups() if g is not None)
    if got != expected:
        errors.append(f"product check: {label}: docs say {got}, products say {expected}")


_WORD_NUMBERS = {
    "zero": 0, "one": 1, "two": 2, "three": 3, "four": 4, "five": 5, "six": 6,
    "seven": 7, "eight": 8, "nine": 9, "ten": 10, "eleven": 11, "twelve": 12,
    "thirteen": 13, "fourteen": 14, "fifteen": 15, "sixteen": 16,
    "seventeen": 17, "eighteen": 18, "nineteen": 19, "twenty": 20,
}


def _word_number(token: str) -> int | None:
    return _WORD_NUMBERS.get(token.strip().lower())


def _check_catalogue(errors: list[str], root: Path) -> None:
    path = root / "outputs/archival_survey/qpo_frequency_catalog_summary.json"
    if not path.exists():
        return
    try:
        totals = json.loads(path.read_text())["_totals"]
    except Exception as exc:  # noqa: BLE001
        errors.append(f"product check: cannot read {path}: {exc}")
        return
    n = {k: int(totals[k]) for k in ("n_lines", "n_obs", "n_confirmed", "n_provisional",
                                     "n_demoted", "n_withdrawn", "n_rejected")}
    if n["n_lines"] != n["n_confirmed"] + n["n_provisional"]:
        errors.append("product check: catalogue n_lines != n_confirmed + n_provisional")
    arch = _flat(_read(root / "docs/ARCHIVAL_SURVEY.md") or "")
    _check_pattern(errors, "ARCHIVAL_SURVEY.md catalogue count", arch,
                   r"\*\*(\d+) accepted lines in (\d+) observations\*\*: (\d+) confirmed",
                   (n["n_lines"], n["n_obs"], n["n_confirmed"]))
    _check_pattern(errors, "ARCHIVAL_SURVEY.md catalogue breakdown", arch,
                   r"\*\*(\d+) lines in (\d+) observations\*\* — (\d+) confirmed .*? "
                   r"(\d+) provisional lines \([^)]*\), (\d+) veto-demoted, "
                   r"(\d+) U38-withdrawn and (\d+) rejected",
                   (n["n_lines"], n["n_obs"], n["n_confirmed"], n["n_provisional"],
                    n["n_demoted"], n["n_withdrawn"], n["n_rejected"]))
    unres = _flat(_read(root / "docs/UNRESOLVED_ITEMS.md") or "")
    _check_pattern(errors, "UNRESOLVED_ITEMS.md catalogue count", unres,
                   r"accepted catalogue is \*\*(\d+) lines in (\d+) observations\*\*",
                   (n["n_lines"], n["n_obs"]))
    roadmap = _flat(_read(root / "docs/ROADMAP.md") or "")
    _check_pattern(errors, "ROADMAP.md catalogue count", roadmap,
                   r"\((\d+) lines in (\d+) observations; (\d+) confirmed lines in "
                   r"\d+ epochs, all 4U 1608-52; (\d+) provisional\)",
                   (n["n_lines"], n["n_obs"], n["n_confirmed"], n["n_provisional"]))


def _check_comparison(errors: list[str], root: Path) -> None:
    path = root / "outputs/xronos_survey/comparison.json"
    if not path.exists():
        return
    try:
        comp = json.loads(path.read_text())
        totals = comp["totals"]
    except Exception as exc:  # noqa: BLE001
        errors.append(f"product check: cannot read {path}: {exc}")
        return
    rec = int(totals["n_recovered_known"])
    new = int(totals["n_new_candidate"])
    miss = int(totals["n_missing_vs_catalogue"])
    lines = int(totals["n_catalogue_lines"])
    rec_conf = int(totals["n_recovered_confirmed"])
    rec_prov = int(totals["n_recovered_provisional"])
    n_miss_obs = len({(m.get("source"), m.get("obsid"))
                      for m in comp.get("missing_vs_catalogue", [])})

    heasoft = _flat(_read(root / "docs/HEASOFT_INSTALL.md") or "")
    _check_pattern(errors, "HEASOFT_INSTALL.md recovered/known", heasoft,
                   r"recovers \*\*(\d+) of the (\d+)\*\* rebuilt-catalogue lines",
                   (rec, lines))
    _check_pattern(errors, "HEASOFT_INSTALL.md new candidates", heasoft,
                   r"leaves \*\*(\d+)\*\* new candidates", (new,))

    arch = _flat(_read(root / "docs/ARCHIVAL_SURVEY.md") or "")
    _check_pattern(errors, "ARCHIVAL_SURVEY.md recovered-known", arch,
                   r"\*\*(\d+) recovered-known catalogue lines\*\*", (rec,))
    _check_pattern(errors, "ARCHIVAL_SURVEY.md new candidates", arch,
                   r"\*\*(\d+) new candidates\*\*", (new,))
    _check_pattern(errors, "ARCHIVAL_SURVEY.md recovered split", arch,
                   r"(\d+) confirmed `survey` lines and (\d+) "
                   r"`coadded_provisional`/`broadline_provisional` lines",
                   (rec_conf, rec_prov))
    match = re.search(r"\*\*([A-Za-z]+)\*\* catalogue lines in (\d+) observations "
                      r"have no 2% 16 s survey match", arch)
    if not match:
        errors.append("product check: ARCHIVAL_SURVEY.md missing unmatched-catalogue sentence")
    else:
        word = _word_number(match.group(1))
        if word != miss or int(match.group(2)) != n_miss_obs:
            errors.append(f"product check: ARCHIVAL_SURVEY.md unmatched catalogue says "
                          f"{match.group(1)} lines in {match.group(2)} observations, "
                          f"product says {miss} in {n_miss_obs}")

    unres = _flat(_read(root / "docs/UNRESOLVED_ITEMS.md") or "")
    _check_pattern(errors, "UNRESOLVED_ITEMS.md recovered/known", unres,
                   r"recovers \*\*(\d+) of the (\d+)\*\* rebuilt-catalogue line entries",
                   (rec, lines))
    _check_pattern(errors, "UNRESOLVED_ITEMS.md new candidates", unres,
                   r"lists \*\*(\d+) new candidates\*\*", (new,))
    match = re.search(r"([A-Za-z]+) catalogue lines have no 2 % 16 s survey match, "
                      r"all in (\d+) observations", unres)
    if not match:
        errors.append("product check: UNRESOLVED_ITEMS.md missing unmatched-catalogue sentence")
    else:
        word = _word_number(match.group(1))
        if word != miss or int(match.group(2)) != n_miss_obs:
            errors.append(f"product check: UNRESOLVED_ITEMS.md unmatched catalogue says "
                          f"{match.group(1)} lines in {match.group(2)} observations, "
                          f"product says {miss} in {n_miss_obs}")


def _check_null(errors: list[str], root: Path) -> None:
    path = root / "outputs/xronos_survey_null/survey_null.json"
    if not path.exists():
        return
    try:
        data = json.loads(path.read_text())
        pooled = data["fap"]["pooled"]
        n_ind = int(data["trials"]["n_ind"])
    except Exception as exc:  # noqa: BLE001
        errors.append(f"product check: cannot read {path}: {exc}")
        return
    n_fp = int(pooled["n_false_positives"])
    n_units = int(pooled["n_units"])
    fap = float(pooled["fap_per_unit"])
    upper = float(pooled["wilson95_high"])
    target = int(pooled["n_target_units"])
    point = float(pooled["expected_fp_in_target_units_point"])
    fp_upper = float(pooled["expected_fp_in_target_units"])
    tokens = [
        f"{n_fp}/{n_units:,}",
        f"{fap * 100:.3f}%",
        f"{upper * 100:.3f}%",
        f"{target:,}",
        f"{point:.1f}",
        f"{fp_upper:.1f}",
    ]
    for doc in ("docs/ARCHIVAL_SURVEY.md", "docs/XRONOS_SURVEY_STATISTICS.md"):
        flat = _flat(_read(root / doc) or "")
        for token in tokens:
            if token not in flat:
                errors.append(f"product check: {doc} does not quote null token {token!r}")
    for doc in ("docs/ARCHIVAL_SURVEY.md", "docs/XRONOS_SURVEY_STATISTICS.md",
                "docs/UNRESOLVED_ITEMS.md"):
        flat = _flat(_read(root / doc) or "")
        token = f"{n_ind / 1e6:.2f}e6" if doc.endswith("UNRESOLVED_ITEMS.md") else f"{n_ind:,}"
        if token not in flat:
            errors.append(f"product check: {doc} does not quote survey trials {token!r}")
    for doc in ("docs/XRONOS_SURVEY_STATISTICS.md", "docs/UNRESOLVED_ITEMS.md"):
        flat = _flat(_read(root / doc) or "")
        for funnel in ("46 -> 41 -> 38", "47 -> 42 -> 38"):
            if funnel not in flat:
                errors.append(f"product check: {doc} does not quote funnel {funnel!r}")


def _check_vetting(errors: list[str], root: Path) -> None:
    path = root / "outputs/xronos_band_vet/summary.json"
    if not path.exists():
        return
    try:
        summary = json.loads(path.read_text())
        n_rows = int(summary["n_rows"])
        n_keep = int(summary["n_keep"])
        n_demote = int(summary["n_demote"])
    except Exception as exc:  # noqa: BLE001
        errors.append(f"product check: cannot read {path}: {exc}")
        return
    if n_keep + n_demote != n_rows:
        errors.append("product check: vetting n_keep + n_demote != n_rows")
    for doc in ("docs/VETTING.md", "docs/ARCHIVAL_SURVEY.md", "docs/UNRESOLVED_ITEMS.md"):
        flat = _flat(_read(root / doc) or "")
        if f"{n_keep}/{n_rows} keep" not in flat:
            errors.append(f"product check: {doc} does not quote vetting {n_keep}/{n_rows} keep")
    vetting = _flat(_read(root / "docs/VETTING.md") or "")
    token = f"{n_rows} rows tested: {n_keep} keep, {n_demote} demote ({n_keep}/{n_rows} keep)"
    if token not in vetting:
        errors.append(f"product check: docs/VETTING.md does not quote {token!r}")


def _check_track(errors: list[str], root: Path) -> None:
    path = root / "outputs/track_analysis/track.json"
    if not path.exists():
        return
    try:
        data = json.loads(path.read_text())
        tracks = data["xronos_extended"]["tracks"]
        row = next(t for t in tracks if t.get("source") == "4U1636")
        fit = row["fit"]
    except Exception as exc:  # noqa: BLE001
        errors.append(f"product check: cannot read {path}: {exc}")
        return
    slope = float(fit["slope"])
    slope_err = float(fit["slope_error"])
    t_stat = float(fit["t"])
    p_perm = float(fit["p_permutation"])
    sigma_perm = float(fit["sigma_permutation"])
    n_epochs = int(fit["n_epochs"])
    slope_token = f"{slope:.4f} ± {slope_err:.4f}"
    t_token = f"t = {t_stat:.2f}"
    p_token = f"p = {p_perm:.4f}"
    epochs_token = f"{n_epochs} epochs"
    sigma_token = f"{sigma_perm:.1f}σ"
    unres = _flat(_read(root / "docs/UNRESOLVED_ITEMS.md") or "")
    for token in (slope_token, t_token, p_token, epochs_token):
        if token not in unres:
            errors.append(f"product check: UNRESOLVED_ITEMS.md does not quote track token {token!r}")
    roadmap = _flat(_read(root / "docs/ROADMAP.md") or "")
    for token in (slope_token, p_token, epochs_token, sigma_token):
        if token not in roadmap:
            errors.append(f"product check: ROADMAP.md does not quote track token {token!r}")


def _check_u38(errors: list[str], root: Path) -> None:
    path = root / "outputs/archival_survey/4U1636/broad_transient_40028-01-09-00.json"
    if not path.exists():
        return
    try:
        data = json.loads(path.read_text())
        le = data["look_elsewhere"]
        p_scan_all = float(le["p_scan"]["episodes"])
        n_eff = float(le["n_eff"]["adopted"])
        p_trial_all = float(le["p_trial"]["episodes"])
        p_scan_high = float(data["energy_splits"]["high"]["look_elsewhere"]["p_scan"]["episodes"])
        verdict = str(data["verdict"]).lower()
    except Exception as exc:  # noqa: BLE001
        errors.append(f"product check: cannot read {path}: {exc}")
        return
    doc = _flat(_read(root / "docs/U38_BROAD_TRANSIENT.md") or "")
    for token in (f"{p_scan_all:.4f}", f"{p_scan_high:.4f}", f"{n_eff:.1f}",
                  f"{p_trial_all:.4f}"):
        if token not in doc:
            errors.append(f"product check: docs/U38_BROAD_TRANSIENT.md does not quote {token!r}")
    if verdict.upper() not in doc.upper():
        errors.append(f"product check: docs/U38_BROAD_TRANSIENT.md does not state verdict {verdict!r}")
    unres = _flat(_read(root / "docs/UNRESOLVED_ITEMS.md") or "")
    for token in (f"p_scan = {p_scan_all:.3f}", f"p_scan = {p_scan_high:.3f}"):
        if token not in unres:
            errors.append(f"product check: UNRESOLVED_ITEMS.md does not quote U38 {token!r}")


def check_products(root: Path = ROOT) -> list[str]:
    errors: list[str] = []
    _check_catalogue(errors, root)
    _check_comparison(errors, root)
    _check_null(errors, root)
    _check_vetting(errors, root)
    _check_track(errors, root)
    _check_u38(errors, root)
    return errors


# ----------------------------------------------------------------------- main
def collect_errors(root: Path = ROOT) -> list[str]:
    errors: list[str] = []
    errors += check_registry(root)
    errors += check_counts(root)
    errors += check_caveat_matrix(root)
    errors += check_docs_index(root)
    errors += check_markdown_links(root)
    errors += check_digests(root)
    errors += check_banned_strings(root)
    errors += check_products(root)
    return errors


def main(root: Path = ROOT) -> int:
    errors = collect_errors(root)
    if errors:
        print("registry/docs drift:")
        for error in errors:
            print("  -", error)
        return 1
    print(f"registry/docs consistent ({len(TOOLS)} tools, {len(DETECTORS)} detectors)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
