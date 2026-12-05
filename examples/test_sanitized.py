"""Conformance checks for the fixed synthetic object."""

import copy
import json
import re
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import jsonschema
import numpy as np
from referencing import Registry, Resource

from check_sanitized import (
    CERTIFICATE_VALIDATOR, PARTITION_VALIDATOR, ROOT,
    check, digest, load_sidecar, read_rows,
)


class SanitizedExample(unittest.TestCase):
    def object_validator(self):
        schema = json.loads((ROOT.parents[1] / "schema/rpk_metadata.schema.json").read_bytes())
        registry = Registry().with_resource(schema["$id"], Resource.from_contents(schema))
        return jsonschema.Draft202012Validator(
            {"$ref": f'{schema["$id"]}#/$defs/object_meta'}, registry=registry,
        )

    def test_object_header_validates(self):
        manifest = json.loads((ROOT / "manifest.json").read_bytes())
        self.object_validator().validate(manifest["meta"])

    def test_columnar_c5_metadata_validates_without_a_single_file_block(self):
        meta = json.loads((ROOT / "manifest.json").read_bytes())["meta"]
        meta["replay_envelope"]["permeability_weights"] = True
        self.object_validator().validate(meta)

    def test_object_with_terms_is_refused(self):
        meta = json.loads((ROOT / "manifest.json").read_bytes())["meta"]
        meta["fidelity"]["terms"] = {"truncation": 0.0, "quadrature": {"positions": 0.0}}
        with self.assertRaisesRegex(jsonschema.ValidationError, "should not be valid"):
            self.object_validator().validate(meta)

    def test_spec_names_each_fixture_file_and_field(self):
        accessed = set()

        class TracedDict(dict):
            def __getitem__(self, key):
                accessed.add(key)
                return super().__getitem__(key)

            def get(self, key, default=None):
                accessed.add(key)
                return super().get(key, default)

        loads = json.loads
        def traced_load(raw, **kwargs):
            pairs_hook = kwargs.pop("object_pairs_hook", dict)
            return loads(raw, object_pairs_hook=lambda pairs: TracedDict(pairs_hook(pairs)), **kwargs)

        with patch("check_sanitized.json.loads", side_effect=traced_load):
            check()
        # The checker compares these records as complete dicts, so CPython may
        # compare their contents without calling their __getitem__ method.
        def keys_of(value):
            if isinstance(value, dict):
                for key, child in value.items():
                    yield key
                    yield from keys_of(child)
            elif isinstance(value, list):
                for child in value:
                    yield from keys_of(child)

        expected = loads((ROOT / "expected.json").read_bytes())
        partition = loads((ROOT / "partition.json").read_bytes())
        accessed.update(keys_of(expected))
        accessed.update(keys_of(partition["grid"]))
        with np.load(ROOT / "voxel-bound.npz", allow_pickle=False) as archive:
            accessed.update(key.rsplit("/", 1)[-1] for key in archive.files)
        files = {path.relative_to(ROOT).as_posix() for path in ROOT.rglob("*") if path.is_file()}

        spec = (ROOT.parents[1] / "RPK.md").read_text()
        descriptor_text = spec.split("### 11.3 ", 1)[1].split("## 13. ", 1)[0]

        def missing(description):
            # A key may also be documented as part of a dotted path or a
            # structured field list, but file names must match exactly.
            literals = set(re.findall(r"`([^`\n]+)`", description))
            words = {word for literal in literals for word in re.findall(r"[A-Za-z_][A-Za-z_0-9]*", literal)}
            return (files - literals) | (accessed - words)

        self.assertEqual(missing(descriptor_text), set())
        planted = descriptor_text.replace("object_manifest_sha256", "object_digest")
        planted = planted.replace("columns/pos_z_b0.safetensors", "columns/pos_z_bands.safetensors")
        self.assertEqual(missing(planted), {"object_manifest_sha256", "columns/pos_z_b0.safetensors"})

    def test_nonzero_start_and_gradient_vector(self):
        spec = (ROOT.parents[1] / "RPK.md").read_text()
        registry = (ROOT.parents[1] / "CODEC_REGISTRY.md").read_text()
        self.assertIn("(`n_rows, 2`, start position then displacement)", spec)
        self.assertIn("`pos_<axis>_ends` `(N_w, 2)` float32 (start position, displacement)", registry)
        vector = json.loads(re.search(r'^\{"pos_x_ends".+\}$', spec, re.MULTILINE).group())
        start, displacement = vector["pos_x_ends"]
        self.assertEqual(vector["pos_x_b0"], [0.0])
        average_position = start + displacement / 2
        phase_over_gamma = average_position * vector["duration_s"] * vector["gradient_T_per_m"]
        self.assertEqual(phase_over_gamma, vector["phase_over_gamma"])

    def test_one_rung_seed_rule(self):
        schema = json.loads((ROOT.parents[1] / "schema/rpk_metadata.schema.json").read_bytes())
        design = schema["$defs"]["permeability_weights"]["properties"]["reference"]["properties"]["designs"]["items"]
        validator = jsonschema.Draft202012Validator(design)
        one_rung = dict(walkers=[0, 2], kind="walker", rungs_shape=[1, 1],
                        rungs_sha256="0" * 64, fractions=[1.0])
        validator.validate(one_rung)
        with self.assertRaises(jsonschema.ValidationError):
            validator.validate(dict(one_rung, seed=7))
        two_rungs = dict(one_rung, rungs_shape=[2, 1], fractions=[0.5, 0.5])
        with self.assertRaises(jsonschema.ValidationError):
            validator.validate(two_rungs)
        validator.validate(dict(two_rungs, seed=7))

    def test_sidecar_schemas(self):
        for validator, name in ((CERTIFICATE_VALIDATOR, "certificate"), (PARTITION_VALIDATOR, "partition")):
            with self.subTest(name=name):
                jsonschema.Draft202012Validator.check_schema(validator.schema)
                raw = (ROOT / f"{name}.json").read_bytes()
                doc = load_sidecar(raw, validator)
                with self.assertRaises(jsonschema.ValidationError):
                    validator.validate(dict(doc, extra=True))
                with self.assertRaisesRegex(ValueError, "duplicate JSON key"):
                    load_sidecar(b'{"key": 0, "key": 1}', validator)
                with self.assertRaisesRegex(ValueError, "numbers must be finite"):
                    load_sidecar(b'{"key": 1e309}', validator)
                with self.assertRaisesRegex(ValueError, "numbers must be finite"):
                    load_sidecar(b'{"key": 1' + 309 * b"0" + b"}", validator)

    def test_voxel_bound_certificate_schema(self):
        doc = json.loads((ROOT / "certificate.json").read_bytes())
        CERTIFICATE_VALIDATOR.validate(doc)
        CERTIFICATE_VALIDATOR.validate(dict(doc, holds=False))
        shard = {"file": "voxel-sums/s000000.npz", "bytes": 1, "sha256": "0" * 64}
        optional = dict(doc, shard_sums="included", members=[*doc["members"], shard])
        CERTIFICATE_VALIDATOR.validate(optional)
        for changed in (
            dict(doc, rule="unknown"),
            dict(doc, placements=[0, 0]),
            dict(doc, members=doc["members"][:1]),
            dict(doc, members=list(reversed(doc["members"]))),
            dict(doc, members=optional["members"]),
            dict(doc, shard_sums="included"),
            dict(optional, members=[*doc["members"], dict(shard, bytes=5_000_000_001)]),
            dict(doc, exact_sums=["sum_signal"]),
            dict(doc, battery_reads=["read-0"]),
        ):
            with self.subTest(changed=changed), self.assertRaises(jsonschema.ValidationError):
                CERTIFICATE_VALIDATOR.validate(changed)

    def test_checker_enforces_both_sidecar_schemas(self):
        for name in ("certificate", "partition"):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as work:
                root = shutil.copytree(ROOT, Path(work) / "object")
                path = root / f"{name}.json"
                doc = json.loads(path.read_bytes())
                doc["unexpected"] = True
                path.write_text(json.dumps(doc))
                with self.assertRaisesRegex(jsonschema.ValidationError, "unexpected"):
                    check(root)

    def test_checker_requires_success(self):
        with tempfile.TemporaryDirectory() as work:
            root = shutil.copytree(ROOT, Path(work) / "object")
            path = root / "certificate.json"
            doc = json.loads(path.read_bytes())
            doc["holds"] = False
            path.write_text(json.dumps(doc))
            with self.assertRaisesRegex(ValueError, "failed verdict"):
                check(root)

    def test_fixed_object_reproduces_expected_bits(self):
        check()

    def test_one_element_descriptor_offset_changes_the_value_read(self):
        columns = json.loads((ROOT / "manifest.json").read_bytes())["columns"]
        before = columns["pos_x_b0"]
        changed = copy.deepcopy(columns)
        after = changed["pos_x_b0"]
        after["parts"][0]["data_offset"] += np.dtype(after["dtype"]).itemsize
        self.assertEqual(read_rows(ROOT, before, 0, 2)[0, 0], 0.125)
        self.assertEqual(read_rows(ROOT, after, 0, 2)[0, 0], -0.25)
        with self.assertRaisesRegex(ValueError, "position_coefficients_first_two_rows"):
            check(columns=changed)

    def test_aggregate_recomputation_rejects_planted_arrays(self):
        for key, value, reason in (
            ("full/se", [[[0.125]]], "state does not recompute from bound and se"),
            ("full/bound", [[[0.21875]]], "bound does not recompute bit for bit"),
            ("full/V", [[1.0]], "worst_sd: figure does not recompute bit for bit"),
            ("n_v", [4], "n_v disagrees with populated index rows"),
            ("full/walker_weights", [[[1.0]]], "unexpected NPZ members"),
        ):
            with self.subTest(key=key), tempfile.TemporaryDirectory() as work:
                root = shutil.copytree(ROOT, Path(work) / "object")
                member = root / "voxel-bound.npz"
                with np.load(member, allow_pickle=False) as archive:
                    arrays = dict(archive)
                arrays[key] = np.asarray(value, dtype="<i8" if key == "n_v" else "<f8")
                np.savez(member, **arrays)
                # Rebind the altered bytes so the arithmetic or inventory check
                # encounters the plant after the digest check has passed.
                path = root / "certificate.json"
                doc = json.loads(path.read_bytes())
                raw = member.read_bytes()
                doc["members"][1].update(bytes=len(raw), sha256=digest(raw))
                path.write_text(json.dumps(doc))
                with self.assertRaisesRegex(ValueError, reason):
                    check(root)

    def test_walker_budget_fails_with_matching_worst_sd(self):
        with tempfile.TemporaryDirectory() as work:
            root = shutil.copytree(ROOT, Path(work) / "object")
            path = root / "certificate.json"
            doc = json.loads(path.read_bytes())
            doc["figures"]["sd_limit"] = 0.59
            path.write_text(json.dumps(doc))
            with self.assertRaisesRegex(ValueError, "walker-budget hold failed"):
                check(root)

    def test_checker_refuses_a_missing_member(self):
        for name in ("certificate.json", "partition.json", "voxel-bound.npz"):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as work:
                root = shutil.copytree(ROOT, Path(work) / "object")
                (root / name).unlink()
                with self.assertRaises(FileNotFoundError):
                    check(root)

    def test_checker_refuses_wrong_manifest_binding_or_figure(self):
        for key, value, reason in (
            ("object_manifest_sha256", "0" * 64, "same object"),
            ("err_max", 0.125, "err_max disagrees with the object"),
        ):
            with self.subTest(key=key), tempfile.TemporaryDirectory() as work:
                root = shutil.copytree(ROOT, Path(work) / "object")
                path = root / "certificate.json"
                doc = json.loads(path.read_bytes())
                record = doc if key == "object_manifest_sha256" else doc["figures"]
                record[key] = value
                path.write_text(json.dumps(doc))
                with self.assertRaisesRegex(ValueError, reason):
                    check(root)


if __name__ == "__main__":
    unittest.main()
