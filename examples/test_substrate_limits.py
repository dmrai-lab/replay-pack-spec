"""The ``limits`` block of the substrate specification (SUBSTRATE.md 3.9): the schema accepts it, refuses what the
text refuses at the level of types, and the text names exactly the keys the schema lists."""
import copy
import json
import re
import unittest
from pathlib import Path

import jsonschema

ROOT = Path(__file__).resolve().parents[1]
SCHEMA = json.loads((ROOT / "schema" / "substrate.schema.json").read_text())
SPEC = json.loads((ROOT / "examples" / "substrates" / "isolated_cylinder.sub.json").read_text())
TEXT = (ROOT / "SUBSTRATE.md").read_text()


def with_limits(limits):
    d = copy.deepcopy(SPEC)
    d["limits"] = limits
    return d


def valid(d):
    return not list(jsonschema.Draft202012Validator(SCHEMA).iter_errors(d))


class LimitsBlock(unittest.TestCase):
    def test_a_spec_without_the_block_is_unchanged(self):
        self.assertTrue(valid(SPEC))

    def test_the_block_is_accepted(self):
        for lim in ({"max_field_T": 7.0}, {"max_surface_relaxivity_m_per_s": 5e-5},
                    {"max_surface_relaxivity_m_per_s": {"membrane": 5e-5}},
                    {"max_field_T": 3, "max_surface_relaxivity_m_per_s": 1e-5}):
            self.assertTrue(valid(with_limits(lim)), lim)

    def test_the_block_is_refused_where_the_text_refuses_it_by_type(self):
        for lim in ({}, {"unknown": 1.0}, {"max_field_T": 0}, {"max_field_T": -1.0}, {"max_field_T": None},
                    {"max_field_T": "7"}, {"max_surface_relaxivity_m_per_s": 0},
                    {"max_surface_relaxivity_m_per_s": {}}, {"max_surface_relaxivity_m_per_s": {"membrane": 0}},
                    {"max_surface_relaxivity_m_per_s": None}, None):
            self.assertFalse(valid(with_limits(lim)), lim)

    def test_the_text_names_the_schema_keys_and_no_others(self):
        keys = set(SCHEMA["properties"]["limits"]["properties"])
        section = TEXT.split("### 3.9 `limits`")[1].split("### 3.10")[0]
        table = set(re.findall(r"^\| `([a-z_A-Z0-9]+)` \|", section, flags=re.M)) - {"key"}
        self.assertEqual(table, keys)

    def test_the_text_says_no_block_is_no_statement(self):
        self.assertIn("makes no statement about limits", TEXT)
        self.assertIn("up to dmipy-replay `0.3.5`", TEXT)
        self.assertIn("### 3.10 `provenance`", TEXT)


if __name__ == "__main__":
    unittest.main()
