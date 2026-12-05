"""Validate and read the fixed synthetic object."""

import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np
from jsonschema import Draft202012Validator
from referencing import Registry, Resource


ROOT = Path(__file__).with_name("sanitized")


SCHEMA_ROOT = ROOT.parents[1] / "schema"
METADATA_SCHEMA = json.loads((SCHEMA_ROOT / "rpk_metadata.schema.json").read_bytes())
SCHEMA_REGISTRY = Registry().with_resource(METADATA_SCHEMA["$id"], Resource.from_contents(METADATA_SCHEMA))
CERTIFICATE_VALIDATOR = Draft202012Validator(
    json.loads((SCHEMA_ROOT / "certificate.schema.json").read_bytes()), registry=SCHEMA_REGISTRY,
)
PARTITION_VALIDATOR = Draft202012Validator(
    json.loads((SCHEMA_ROOT / "partition.schema.json").read_bytes()), registry=SCHEMA_REGISTRY,
)


def unique_json_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key {key!r}")
        result[key] = value
    return result


def finite_json_float(text):
    number = float(text)
    if not math.isfinite(number):
        raise ValueError("certificate and partition numbers must be finite")
    return number


def finite_json_int(text):
    finite_json_float(text)
    return int(text)


def load_sidecar(raw, validator):
    doc = json.loads(raw.decode("utf-8"), object_pairs_hook=unique_json_object,
                     parse_int=finite_json_int, parse_float=finite_json_float, parse_constant=finite_json_float)
    validator.validate(doc)
    return doc


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def read_rows(root, column, start, end):
    dtype = np.dtype(column["dtype"]).newbyteorder("<")
    tail = tuple(column["shape"][1:])
    row_bytes = math.prod(tail) * dtype.itemsize
    pieces = []
    for part in column["parts"]:
        first, stop = part["rows"]
        lo, hi = max(start, first), min(end, stop)
        if lo < hi:
            with (root / part["file"]).open("rb") as stream:
                stream.seek(part["data_offset"] + (lo - first) * row_bytes)
                raw = stream.read((hi - lo) * row_bytes)
            pieces.append(np.frombuffer(raw, dtype).reshape((hi - lo, *tail)))
    return np.concatenate(pieces, axis=0)


def array_record(values):
    array = np.ascontiguousarray(values, dtype=values.dtype.newbyteorder("<"))
    if array.dtype.kind == "f":
        entries = [float(value).hex() for value in array.flat]
        values = np.asarray(entries, dtype=str).reshape(array.shape).tolist()
    else:
        values = array.tolist()
    return {"values": values, "sha256": digest(array.tobytes())}


AGGREGATE_DTYPES = {
    "R": "<f8", "se": "<f8", "bound": "<f8", "floor1": "<f8", "khat": "<f8",
    "ratio_bias": "<f8", "truncation": "<f8", "Q1": "<f8", "Q2": "<f8",
    "coin": "<f8", "state": "|i1", "V": "<f8",
}
VOXEL_ARRAYS = {"floor1", "khat", "ratio_bias", "coin", "V"}


def same_figure(actual, stated):
    return float(actual) == float(stated)


def check_voxel_bound(root, manifest_raw):
    manifest = json.loads(manifest_raw)
    certificate = load_sidecar((root / "certificate.json").read_bytes(), CERTIFICATE_VALIDATOR)
    index = json.loads((root / "index.json").read_bytes())
    partition_raw = (root / "partition.json").read_bytes()
    partition = load_sidecar(partition_raw, PARTITION_VALIDATOR)
    fidelity = manifest["meta"]["fidelity"]
    figures = certificate["figures"]
    if manifest["format"] != "shard_set/1" or index["format"] != "shard_set/1":
        raise ValueError("unexpected object or index format")
    object_hash = digest(manifest_raw)
    if (certificate["object_manifest_sha256"] != object_hash
            or partition["object_manifest_sha256"] != object_hash):
        raise ValueError("the partition and certificate must name the same object")
    if (figures["n_shards"] != len(manifest["shards"])
            or figures["n_walkers"] != manifest["meta"]["walk_params"]["n_walkers"]
            or figures["n_walkers"] != index["n_rows"]):
        raise ValueError("the certificate's counts disagree with the object")
    for key in ("err_max", "floor_max"):
        if not same_figure(figures[key], fidelity[key]):
            raise ValueError(f"{key} disagrees with the object")
    if (figures["per_voxel"]["grid"] != fidelity["per_voxel"]["grid"]
            or partition["grid"] != index["grid"] or partition["grid"] != figures["per_voxel"]["grid"]
            or partition["n_voxels"] != len(index["rows"])):
        raise ValueError("the partition grids disagree")
    if "target_floor" in fidelity:
        truncation = figures.get("err_truncation")
        if (truncation is None or truncation > figures["err_max"]
                or not same_figure(truncation, figures["terms"]["truncation"])):
            raise ValueError("invalid capped-object truncation figure")
    if not certificate["holds"]:
        raise ValueError("the certificate reports a failed verdict")

    # This fixture demonstrates aggregate-only publication.
    members = certificate["members"]
    if certificate["shard_sums"] == "included" or (root / "voxel-sums").exists():
        raise ValueError("unexpected shard sums in the aggregate-only fixture")
    aggregate = (root / "voxel-bound.npz").read_bytes()
    for entry, raw in zip(members, (partition_raw, aggregate), strict=True):
        if len(raw) != entry["bytes"] or digest(raw) != entry["sha256"]:
            raise ValueError(f"{entry['file']}: member bytes disagree with the certificate")

    groups = certificate["read_groups"]
    duration = manifest["meta"]["walk_params"]["T_max"]
    if groups["full"]["duration_s"] != duration or (
        "prefix" in groups and groups["prefix"]["duration_s"] >= duration
    ):
        raise ValueError("read group durations disagree with the object")
    if groups.keys() != figures["voxel"].keys():
        raise ValueError("the figures must cover the declared read groups")
    voxel_counts = [row["end"] - row["start"] for row in index["rows"] if row["start"] < row["end"]]
    placements = certificate["placements"]
    shape = (len(placements), len(voxel_counts))
    keys = {f"{group}/{key}" for group in groups for key in AGGREGATE_DTYPES}
    keys.add("n_v")
    results = {}
    with np.load(io.BytesIO(aggregate), allow_pickle=False) as archive:
        if set(archive.files) != keys or len(archive.files) != len(keys):
            raise ValueError("unexpected NPZ members")
        n_v = member_array(archive, "n_v", "<i8", (len(voxel_counts),))
        if not np.array_equal(n_v, voxel_counts):
            raise ValueError("n_v disagrees with populated index rows")
        walker_counts = n_v.astype(np.float64)
        for group, description in groups.items():
            read_shape = (*shape, len(description["read_labels"]))
            arrays = {key: member_array(
                archive, f"{group}/{key}", dtype, shape if key in VOXEL_ARRAYS else read_shape,
            ) for key, dtype in AGGREGATE_DTYPES.items()}
            bound, state = recompute(arrays)
            sd_v = check_walker_budget(arrays["V"], walker_counts, placements, figures, group)
            check_group_figures(arrays, figures, group, state, fidelity)
            results[group] = {
                "bound": array_record(bound), "state": array_record(state), "sd_v": array_record(sd_v),
            }
    return results


def member_array(archive, key, dtype, shape):
    array = archive[key]
    if array.shape != shape or array.dtype.str != dtype or not array.flags.c_contiguous:
        raise ValueError(f"invalid NPZ array {key}")
    kind = key.rsplit("/", 1)[-1]
    if kind == "khat":
        valid = ~np.isinf(array)
    elif kind == "R":
        valid = np.isfinite(array)
    elif kind == "floor1":
        valid = np.isfinite(array) & (array > 0)
    else:
        valid = np.isfinite(array) & (array >= 0)
    if not valid.all():
        raise ValueError(f"invalid NPZ array {key}")
    return array


def recompute(arrays):
    rounding = arrays["Q1"] + arrays["Q2"]
    bound = (((0.0 + arrays["ratio_bias"][..., None]) + arrays["truncation"]) + rounding) + arrays["coin"][..., None]
    if bound.astype("<f8", copy=False).tobytes() != arrays["bound"].tobytes():
        raise ValueError("bound does not recompute bit for bit")
    state = (bound > arrays["se"]).astype("i1")
    if state.tobytes() != arrays["state"].tobytes():
        raise ValueError("state does not recompute from bound and se")
    return bound, state


def check_walker_budget(variance, walker_counts, placements, figures, group):
    sd_v = np.sqrt(variance / walker_counts)
    placement, voxel = np.unravel_index(sd_v.argmax(), sd_v.shape)
    worst = figures["voxel"][group]["worst_sd"]
    if (float(sd_v[placement, voxel]).hex() != float(worst["sd_v"]).hex()
            or placements[placement] != worst["placement"] or voxel != worst["voxel"]):
        raise ValueError(f"{group}/worst_sd: figure does not recompute bit for bit")
    sd = float(figures["sd_limit"])
    if not np.all(walker_counts >= variance / (sd * sd)):
        raise ValueError(f"{group}: walker-budget hold failed")
    return sd_v


def check_group_figures(arrays, figures, group, state, fidelity):
    summary = figures["voxel"][group]
    fitted = arrays["khat"][np.isfinite(arrays["khat"])]
    maxima = {"worst_floor": arrays["floor1"].max(), "bound_max": arrays["bound"].max()}
    for key, actual in maxima.items():
        if not same_figure(actual, summary[key]):
            raise ValueError(f"{group}/{key}: figure disagrees with its array")
    if summary["khat_max"] != (float(fitted.max()) if fitted.size else None):
        raise ValueError(f"{group}/khat_max: figure disagrees with its array")
    if summary["above_se"] != np.count_nonzero(state):
        raise ValueError(f"{group}/above_se: figure disagrees with state")
    if summary["worst_floor"] > figures["sd_limit"] or summary["bound_max"] > figures["codec_cap"]:
        raise ValueError(f"{group}: voxel limits exceeded")
    if group == "full":
        floor = np.median(arrays["floor1"])
        for record in (figures, fidelity):
            if not same_figure(floor, record["per_voxel"]["floor_median"]):
                raise ValueError("voxel floor median differs from the certificate or object")


def read_example(root=ROOT, *, columns=None):
    manifest_raw = (root / "manifest.json").read_bytes()
    manifest = json.loads(manifest_raw)
    if columns is None:
        columns = manifest["columns"]
    coefficients = {}
    for axis in "xyz":
        ends = read_rows(root, columns[f"pos_{axis}_ends"], 0, 2)
        band = read_rows(root, columns[f"pos_{axis}_b0"], 0, 2)
        coefficients[axis] = array_record(np.concatenate((ends, band), axis=1))
    sources = read_rows(root, columns["row_source"], 0, 3)
    order = np.lexsort((sources[:, 1], sources[:, 0]))
    return {
        "position_coefficients_first_two_rows": coefficients,
        "row_source": array_record(sources),
        "row_source_in_source_order": array_record(sources[order]),
        "voxel_bound": check_voxel_bound(root, manifest_raw),
        "zero_gradient_signal": float(1).hex(),
    }


def check(root=ROOT, *, columns=None):
    actual = read_example(root, columns=columns)
    expected = json.loads((root / "expected.json").read_bytes())
    for name in expected:
        if actual[name] != expected[name]:
            raise ValueError(f"{name}: differs from expected.json")
    if actual.keys() != expected.keys():
        raise ValueError("expected.json does not enumerate every result")
    return actual


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
