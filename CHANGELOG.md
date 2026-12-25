# Release notes

## Substrate specification

- `SUBSTRATE.md` §3.4.1, §3.6 and `schema/substrate.schema.json`. A pool MAY live on the surface of a cylinder
  wall (`on_surface`): it holds no volume, states its own `D` and no `water_fraction`, and is seeded alone by the
  rule `uniform_by_area`, for which `seeding.weights` is absent. A spec without such a pool is unchanged.
  Released readers up to dmipy-replay 0.3.5 refuse a spec that has one.
- `SUBSTRATE.md` §3.9 and `schema/substrate.schema.json`. A substrate spec MAY carry a `limits` block
  (`max_field_T`, `max_surface_relaxivity_m_per_s`) beside `validity`. A spec without it makes no statement
  about limits. Released readers up to dmipy-replay 0.3.5 refuse a spec that carries the block. `provenance`
  is now §3.10.
- `SUBSTRATE.md` §3.9 and `schema/substrate.schema.json`. The `limits` block MAY state
  `wall_exchange_time_s`, the inclusive range in seconds for the exchange time of a wall. Give one
  pair for all permeable walls or one pair per permeable wall by name. A spec without the key makes
  no statement about this range. Released readers that do not recognise the key refuse the spec on load.

## Replay Pack release candidate

- §11.3, §12.1 and §13. Publish the computed `voxel_se_Vv/1` certificate,
  its aggregate voxel-bound arrays and the partition. The audit checks
  the bound bit for bit and verifies any qualifying optional shard sums.
  The replay/reference sum-fold certificate is future work.

Reader limitations and recommendations

- §7. Outside C5, the reader ignores a tier flagged `false` even if its
  channel is stored. Readers SHOULD report the disagreement.
- §9.5.1 and §14. The reader detects some retired metadata and tensor
  keys. Readers SHOULD report each retired key by name across the supported
  open routes.
- §11.3 and §12.1. A malformed certificate for a columnar object with a
  band cap can produce a generic parsing or type error. Readers SHOULD
  identify the invalid certificate or field by name.
- §7.1.7 and §12.1. A plain columnar open checks the presence of the C5
  sidecars. Readers SHOULD also validate their contents at open.
- §7.1.2 and §12.1. The published layout describes the manifest, index
  and weights descriptors. It still needs a complete machine-readable
  schema for those files. Readers SHOULD enforce complete compressed
  stream framing, including rejection of trailing bytes.

- §7.1.6. Weighted signal plans flag targets outside the rung hull on
  bands reached by the request. Replayers SHOULD refuse those targets.
  Coverage of extra bands in the last decoded segment and an advisory
  on low-level columnar weights and FINISH outputs remain open.
- §11. The reader enforces the gradient, bandwidth and active field limits
  on routes that evaluate them. Replayers SHOULD also enforce independent
  `b_max` and `ogse_periods` limits on every acquisition route.
- §11.2. Opted-in file and range replay plans, views and planned reads
  carry `uncertified pack`, as do admitted columnar plans and views.
  Replayers SHOULD extend the label to raw arrays, unplanned columnar
  results and low-level weights and FINISH outputs.
- §11.2. Producers SHOULD name an unavailable floor in `fidelity.absent`
  with key `per_voxel.floor_median` and a reason. The columnar opt-in
  requires a usable grid and refuses a missing unmarked floor. File and
  range opt-in may admit legacy headers without the marker or grid.
- §11.2. Columnar planning requires a caller floor if the certificate
  marks its floor absent. The weighted-voxel API SHOULD expose that
  caller floor as well.
- §11.3. Packs without a per-voxel certificate SHOULD publish the public
  certificate sidecar. Optional sidecar publication remains open.
- §7.1.5 and §12.1. Readers SHOULD authenticate source identities beyond
  the stored counts and source-pair permutation, including same-size
  path or trial permutations and source-shard digests. The publication
  check compares producer records for source-walker identity.
- §7.1.7. Readers SHOULD report the same validation outcome as the schema
  for every malformed header. The Python reader requires integer tokens
  for integer fields. JSON Schema also accepts integral decimals.

Optional bank re-sampling and range-read performance remain deferred.
