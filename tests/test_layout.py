from pathlib import Path

from pipeline import io_layout


def test_slug_keeps_science_name():
    assert io_layout.slug("MAXI J1820+070") == "MAXI_J1820p070"
    assert io_layout.slug("RE J1034+396") == "RE_J1034p396"


def test_source_key_includes_band():
    assert io_layout.source_key("MAXI J1820+070", "X-ray") == "MAXI_J1820p070_X-ray"
    assert io_layout.source_key("OJ 287", "optical") == "OJ_287_optical"


def test_output_dir_is_tool_first():
    p = io_layout.output_dir("SYNTH_QPO_X-ray", "pds_lorentz")
    assert p.parts[-2:] == ("pds_lorentz", "SYNTH_QPO_X-ray")
    assert p.parent.parent.name == "outputs"
