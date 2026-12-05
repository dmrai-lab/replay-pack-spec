"""Real pack headers against the metadata schema. Run: python -m unittest discover -s examples.

A published pack must pass its own spec, and only a header a writer actually produced shows that the writer
and the schema agree. Each fixture under headers/ is the `rpk` JSON of a real pack's safetensors
`__metadata__` (SPEC §12; the read of reference_replayer.load_rpk), with two changes that this schema
cannot see: every list longer than 1000 items (per-object geometry under `substrate`, `start_pools`
and `compression.channels`, which the schema leaves unconstrained) is cut to its first 8 items, and the
producer's internal identifiers (`id`, `citation`, `provenance.stack`, the build commit) read "redacted".
"""
import copy
import json
from pathlib import Path
import unittest

import jsonschema

HERE = Path(__file__).parent
SCHEMA = json.loads((HERE.parent / "schema" / "rpk_metadata.schema.json").read_text(encoding="utf-8"))
HEADERS = sorted((HERE / "headers").glob("*.json"))


class RealHeaders(unittest.TestCase):
    def setUp(self):
        self.validator = jsonschema.Draft202012Validator(SCHEMA)

    def test_fixtures_present(self):
        self.assertGreaterEqual(len(HEADERS), 2, HEADERS)

    def test_real_headers_validate(self):
        for path in HEADERS:
            with self.subTest(header=path.name):
                meta = json.loads(path.read_text(encoding="utf-8"))
                errors = [f"{list(e.absolute_path)}: {e.message}" for e in self.validator.iter_errors(meta)]
                self.assertEqual(errors, [])

    def test_unknown_boundary_refused_at_its_path(self):
        for path in HEADERS:
            with self.subTest(header=path.name):
                meta = copy.deepcopy(json.loads(path.read_text(encoding="utf-8")))
                meta["walk_params"]["boundary"] = "bogus"
                errors = list(self.validator.iter_errors(meta))
                self.assertEqual([(list(e.absolute_path), e.validator) for e in errors],
                                 [(["walk_params", "boundary"], "enum")])


if __name__ == "__main__":
    unittest.main()
