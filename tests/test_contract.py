from pipeline import io_layout
from pipeline.tool_registry import DETECTORS, TOOLS


def test_every_runnable_tool_has_contract_files():
    build = (io_layout.ROOT / "pipeline/runners/build_images.sh").read_text()
    for t in TOOLS:
        if t.status == "external":
            continue
        d = io_layout.ROOT / "Tools" / t.name
        assert (d / "Dockerfile").exists(), t.name
        assert (d / "README.md").exists(), t.name
        assert (io_layout.ROOT / t.config).exists(), t.name
        assert t.name in build, t.name
        if t.runner.startswith("pipeline/"):
            assert (io_layout.ROOT / t.runner).exists(), t.name


def test_tool_counts_and_detector_families():
    assert len(TOOLS) == 24
    assert len(DETECTORS) == 16
    families = {t.family for t in DETECTORS}
    assert not ({"phase", "multiband", "spectral_timing", "spectral_fit", "mass", "simulation"} & families)
