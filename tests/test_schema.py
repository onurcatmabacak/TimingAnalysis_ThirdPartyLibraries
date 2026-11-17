import json

import jsonschema

from pipeline import io_layout


def test_schema_file_is_valid_json():
    schema = json.loads((io_layout.SCHEMA_ROOT / "qpo_summary.schema.json").read_text())
    jsonschema.Draft202012Validator.check_schema(schema)


def test_existing_envelopes_validate():
    schema = json.loads((io_layout.SCHEMA_ROOT / "qpo_summary.schema.json").read_text())
    paths = sorted(io_layout.OUTPUT_ROOT.glob("*/*/qpo_summary.json"))
    if not paths:
        return  # a clean clone has no generated outputs
    for p in paths:
        jsonschema.validate(json.loads(p.read_text()), schema)
