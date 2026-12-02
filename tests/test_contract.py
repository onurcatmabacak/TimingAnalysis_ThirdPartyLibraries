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


def test_every_registry_tool_has_a_docker_image():
    # "Everything in a container": no registry entry, external or not, may
    # exist without a Tools/<name>/Dockerfile.
    missing = [
        t.name
        for t in TOOLS
        if not (io_layout.ROOT / "Tools" / t.name / "Dockerfile").exists()
    ]
    assert not missing, f"registry tools without Tools/<name>/Dockerfile: {missing}"


def test_tool_counts_and_detector_families():
    assert len(TOOLS) == 26
    assert len(DETECTORS) == 17
    families = {t.family for t in DETECTORS}
    assert not ({"phase", "multiband", "spectral_timing", "spectral_fit", "mass", "archival_timing", "simulation"} & families)


def test_every_tool_runner_delegates_to_the_shared_harness():
    # One generic docker entry point; only the NuSTAR event adapter has a
    # documented special staging path.
    runners = sorted((io_layout.ROOT / "pipeline/runners").glob("run_*_docker.sh"))
    assert runners
    for path in runners:
        if path.name in ("run_tool_docker.sh", "run_maltpynt_event_docker.sh"):
            continue
        assert "run_tool_docker.sh" in path.read_text(), path.name
