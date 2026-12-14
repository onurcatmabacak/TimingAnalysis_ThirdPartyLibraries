import json

import jsonschema

from pipeline import io_layout
from pipeline.validate_outputs import iter_envelopes


def test_schema_file_is_valid_json():
    schema = json.loads((io_layout.SCHEMA_ROOT / "qpo_summary.schema.json").read_text())
    jsonschema.Draft202012Validator.check_schema(schema)


def test_existing_envelopes_validate():
    schema = json.loads((io_layout.SCHEMA_ROOT / "qpo_summary.schema.json").read_text())
    # Nested survey/null/vetting/XSPEC envelopes are included; comparison,
    # scores and report aggregate trees are excluded by iter_envelopes.
    paths = list(iter_envelopes(io_layout.OUTPUT_ROOT))
    if not paths:
        return  # a clean clone has no generated outputs
    for p in paths:
        jsonschema.validate(json.loads(p.read_text()), schema)
