# The Substrate Specification (`.sub.json`)

*Companion to the Replay Pack Specification (`RPK.md`) and the Replay Phantom Specification (`RPH.md`).
Draft `0.2.2` for comment; nothing is numbered `1.0` before publication. The optional `limits` block (§3.9) is added to draft `0.2.2`; released readers up to dmipy-replay `0.3.5` refuse a spec that carries it. `0.2.2` adds the `label_volume` surface kind (a segmented 3-D image: the wall is the set of faces between voxels of different pools) and documents `validity.thinnest_shell`, which the producers have been writing since `0.1` and neither this document nor the schema declared. It lands together with the producer and the geometry. `0.2.1` adds the optional header key `nominal_field_T`. `0.2.0` adds the `sphere_union` surface kind (sphere-grown cells: CATERPillar), inline or as a table file. `0.1.1`: `susceptibility.chi_iso` / `chi_aniso` MAY be `null` -- the producer declares the field source and not its values.*

## 1. Scope and purpose

A **substrate spec** is a portable, declarative, code-free description of *the situation a random
walker is in*: the domain and what its faces do, the water pools and their bulk properties, the walls
between pools and what each wall does to a spin that hits it from either side, which pools are
populated at `t = 0`, which pools carry a magnetic susceptibility, and what the substrate was asked to
be versus what it turned out to be. It is the **only** input a conformant Monte-Carlo generator
accepts, and every Replay Pack (`.rpk`, §10 of `RPK.md`) embeds the spec of the substrate it walked.

It exists because a substrate that is a program (a class, a loader, a notebook) cannot be audited,
reproduced or exchanged, and because the same ambiguity re-appears at every stage: whether the space
outside a cylinder is a pool, whether a box face wraps or reflects, which pool the walkers start in,
which pool has a susceptibility, whether a packing achieved the fraction it was asked for. This
document makes each of those a field.

This specification defines the data model (§3), the meaning of each field for the walk (§4), the
request/realisation contract for generated substrates (§5), the relation to the pack (§6), producers
(§7) and conformance (§8). It does not standardise how a generator integrates the walk, nor any mesh
file format: surfaces are referenced as files in open formats (§3.4).

## 2. Terminology

- **Pool** — a region of space with one set of bulk properties, identified by a small integer id.
  Id `0` is always the free / extra-cellular pool. Ids are dense: `0 .. n_pools - 1`.
- **Wall** — a surface separating two pools (or a pool from *void*, §3.4). Walls carry the wall
  physics: permeability per crossing direction, surface relaxivity and MT reactivity per side.
- **Domain** — the box the substrate is defined in and the boundary condition on each of its six faces
  (three axes): `periodic` (the face wraps), `reflect` (the face is a specular wall), `open` (there is
  no face; walkers may leave the box and the substrate is undefined beyond it).
- **Void** — the complement of every pool. A walker never enters void: a wall whose outside is void
  is impermeable by definition.
- **Request / realisation** — for a generated substrate, what the generator was asked for and what it
  produced, recorded separately so a consumer can tell the two apart.

Units are SI throughout (metres, seconds, m²/s, m/s, tesla), as in `RPK.md` §4.1. Positions and
directions are in the **substrate frame**; an acquisition rotation is applied by the engine and never
changes the spec.

## 3. Data model

A spec is one JSON object (`schema/substrate.schema.json` is normative for types and presence).

### 3.1 Header

| key | type | meaning |
|---|---|---|
| `substrate_spec_version` | string | `"0.1"` |
| `id` | string | stable identifier; a pack's `provenance.substrate.id` equals it |
| `description` | string | free text |
| `nominal_field_T` | number or null | the B0 (tesla) the pools' nominal `T2` / `T1` were calibrated at, and so the field strength a **nominal replay** (the spec's values, nothing overridden) runs at; `null` when the producer did not calibrate for a field |

### 3.2 `domain`

| key | type | meaning |
|---|---|---|
| `box_min`, `box_max` | number[3] | the box (m); `box_min < box_max` on every axis |
| `boundary` | string[3] | per axis, one of `periodic`, `reflect`, `open` |

A packed cell is `["periodic", "periodic", "open"]`; an isolated analytic object is
`["open", "open", "open"]` with a box large enough to seed and to hold any field grid; a voxelised
mesh substrate declares whatever its box does. `reflect` faces are walls of the domain and take the
domain-wide `domain.surface_relaxivity` (default 0) on their inside.

### 3.3 `frame`

| key | type | meaning |
|---|---|---|
| `axis` | number[3] | unit vector: the substrate's principal axis in the substrate frame (fibre axis) |
| `in_plane` | number[3] or null | optional second axis fixing the in-plane orientation |

### 3.4 `pools`

An array; `pools[i].id == i` and `pools[0].name == "extra"` (or `"free"`). Each pool:

| key | type | meaning |
|---|---|---|
| `id` | integer | dense id |
| `name` | string | `extra`, `intra`, `myelin`, or another unique name |
| `D` | number or null | free diffusivity in the pool (m²/s); `0` for a stuck pool; `null` means the diffusivity the walk is driven with (an analytic geometry that carries none) |
| `T2`, `T1` | number or null | **nominal** relaxation times (s); replay knobs, never copied into a pack |
| `water_fraction` | number in [0, 1] | proton density relative to free water; the seeding weight. Absent on a pool on a surface (§3.4.1), which holds no volume |
| `on_surface` | object | OPTIONAL. The pool lives on a wall's surface instead of in a volume (§3.4.1) |
| `susceptibility` | object or null | `{chi_iso, chi_aniso, director}`; `director` is `"none"` (isotropic), `"radial"` (a sheath: the local outward normal of the nearest wall) or `"file"` (a per-voxel director grid, `file`). The values are **nominal**: the field basis is derived from the pool's occupancy and director alone, and `chi_iso` / `chi_aniso` are applied at replay, and are `null` when the producer declares the source but not its values (an analytic sheath) |

A pool with a `susceptibility` object is a **field source**; the set of field-source pools answers
"which pools generate susceptibility fields". A substrate with no field-source pool has no Field tier.

#### 3.4.1 A pool on a wall's surface

A pool MAY live on the surface of a wall: a layer of water with an area and no volume, such as the water
between two myelin lamellae. It declares

```json
{"id": 2, "name": "lamella", "D": 8e-10, "on_surface": {"wall": "membrane", "instance": "all"}}
```

- `wall` is the name of a wall of the spec. Its surface MUST be a `cylinder` whose axis lies along an axis
  of the domain's box.
- `instance` is the index of one instance of that surface, or `"all"` for every instance.
- The pool MUST state a positive `D`: there is no free water for `null` to fall back on.
- The pool MUST NOT state a `water_fraction`. A value of 0 would describe a volume without water; this pool
  has no volume. How much water an area holds is stated by the reader's phantom.
- No wall names the pool as its `inside_pool` or `outside_pool`: it is sealed. Its walkers never leave the
  surface, and walkers of other pools never enter it.
- The domain MUST NOT `reflect` along the axis. Across the axis, every instance the pool lives on lies inside
  the box; along a `periodic` direction only its centre must, since the instance wraps.

A walk seeds one pool on a surface, alone, by the rule `uniform_by_area` (§3.6). A spec MAY declare such a
pool and seed other pools; the pool is then described and not walked.

How finely a walk records the motion along the surface is a setting of the walk and is not part of the spec:
two specs of one tissue are the same spec.

### 3.5 `walls`

An array. Each wall:

| key | type | meaning |
|---|---|---|
| `name` | string | unique |
| `surface` | object | see below |
| `inside_pool` | integer | the pool on the surface's inside |
| `outside_pool` | integer or null | the pool outside, or `null` for void (then `permeability` MUST be zero) |
| `permeability` | `{in_to_out, out_to_in}` | κ (m/s) per crossing direction; `0` is impermeable. Unequal values are a pump, not passive exchange, and MUST be declared as such in `description` |
| `surface_relaxivity` | `{inside, outside}` | ρ₂ (m/s) seen from each side |
| `mt_reactivity` | `{inside, outside}` | κ_MT (m/s) per side, `0` off |
| `mt_dwell` | `{inside, outside}` or absent | the MT bound pool's mean dwell τ_b (s) per side: present exactly when a side has a non-zero `mt_reactivity`, positive on each such side and `0` on the others |

`surface.kind` is one of `sphere`, `cylinder`, `ellipsoid`, `plane`, `swept_polyline`, `sphere_union`, `mesh`,
`label_volume`, with:

- `sphere`: `center[3]`, `radius`; `cylinder`: `center[3]`, `axis[3]`, `radius` (infinite along `axis`
  unless `length` is given); `ellipsoid`: `center[3]`, `semiaxes[3]`, `rotation[3][3]` optional;
  `plane`: `point[3]`, `normal[3]` (inside = the half-space the normal points away from);
  `swept_polyline`: `centerline[n][3]`, `radius` (a sphere-swept polyline), or per instance as
  `instances.centerlines[n][m][3]` + `instances.radii[n]`, or the centerlines as a `file` with
  `format: tck` (an MRtrix track file; `scale` its coordinate unit in metres, `sha256`) and the radii
  inline as `instances.radii[n]`, or `format: strands` (an EPFL strand list carrying its own radii;
  `scale`, `sha256`) — a dataset of thousands of strands is cited, not copied, into every pack that
  embeds its spec; `sphere_union`: the outer
  boundary of a union of overlapping spheres (a sphere-grown cell: CATERPillar), inline as
  `instances.centers[n][3]` + `instances.radii[n]`, or as a table `file` with `format: caterpillar`,
  `scale`, `sha256`, `column` (`inner_radius` | `outer_radius`: which radius the surface is) and
  `cell_type` (`axon` | `glial_cell` | `blood_vessel`: which rows); `mesh`: `file`,
  `format` (`ply`, `obj`, `stl`), `scale` (file units → metres), `sha256`; `label_volume`: see §3.5.1.
- `instances` (optional): arrays of per-instance parameters (`centers`, `radii`, …) so a packing of
  `N` identical-role objects is **one** wall entry with `N` instances sharing pools and properties;
  instance `k` is the `k`-th object where a consumer needs object ids (`RPK.md` §8.5).

Two walls MAY share a pool on one side (a myelin sheath is `inner: intra|myelin` and
`outer: myelin|extra`). A pool MUST be bounded by walls or by `reflect`/`periodic` faces unless it is
pool `0` in an `open` domain.

#### 3.5.1 `label_volume` — a segmented 3-D image

A segmented image is the native form of many substrates (micro-CT rocks, segmented electron
microscopy, vessel and placenta masks). Its wall needs no isosurface: **every face shared by two
voxels of different labels is a piece of axis-aligned plane**, so the label grid IS the surface, and
it is the same surface whichever consumer reads it. The image is **cited, never embedded**, exactly as
a `swept_polyline` cites its track file.

| key | type | meaning |
|---|---|---|
| `file` | string | the segmented image, cited by the path the dataset distributes it at |
| `format` | string | the container: `nrrd` (a detached `.nhdr` + `.raw`, or a single `.nrrd`), `mhd` (MetaImage), `nifti`, `tiff` (a multi-page file or a directory of slices), `hdf5` |
| `sha256` | string | of `file`; a consumer MUST refuse an image that does not match it. A **detached** container is two files -- `LV60A.nhdr` names `LV60A.raw` and the voxels are in the second -- so this digest covers only the header, and a producer that wants the image itself covered records every file it read, each with its own digest, in `provenance.files` |
| `voxel_size` | number[3] | the voxel's extent along each index axis, **in metres**. REQUIRED: a container that states its own spacing MUST agree with it, and a consumer MUST refuse a disagreement rather than resolve it by precedence |
| `origin` | number[3] | the position, in metres, of the lower corner of voxel `(0, 0, 0)` **of the substrate**, which is the first voxel of the `crop` when there is one. A consumer MUST use it as it stands and MUST NOT add `crop * voxel_size` to it -- the crop's offset is already in it. Default the coordinate origin |
| `labels` | object | `{"<label value>": "<pool name>"}`; every label value present in the (cropped) image MUST appear, and every pool name MUST be a pool of the spec. A label the map does not name MUST be refused, never dropped |
| `crop` | integer[6] | `[i0, j0, k0, i1, j1, k1]`, half-open, in voxels of the cited image: the sub-volume that IS the substrate. Optional; absent means the whole image. Indices into the CITED image, so a consumer applies them to the file it read and then uses `origin` as given |

The array index order of the payload is the container's own; a reader MUST present the grid in the
`(i, j, k)` order of `voxel_size`, `origin` and `crop`. Voxel `(i, j, k)` of the substrate spans
`origin + (i, j, k) * voxel_size` to `origin + (i + 1, j + 1, k + 1) * voxel_size`, and
`domain.box_min` / `box_max` are `origin` and `origin + shape * voxel_size` of the cropped grid: the
three agree, and a consumer that finds they do not has read the crop twice.

One `label_volume` image MAY carry more than two pools, and then the spec declares **one wall per
pair of pools that share at least one face** — a pair that shares no face is not a wall. Every wall of
a `label_volume` substrate MUST cite the same `file`, `crop` and `labels`: they are faces of one grid.
`domain.box_min` / `box_max` are the cropped grid's own extent, and `domain.boundary` says what its
outer faces do; those faces are the crop's, not the substrate's, so they carry no
`surface_relaxivity` from any wall.

`validity.smallest_feature` is the smallest `voxel_size` component: one voxel is the smallest feature
a segmentation can express. `realisation` SHOULD record the cropped grid's `shape`, the walking pool's
`porosity` and its voxelised `surface_to_volume`, which is what makes a spec checkable against a
published table without reading the image. `examples/substrates/label_volume_rock.sub.json` is a
worked example (the Imperial 2007 LV60A sand pack, central 300^3 crop).

**The surface is the Manhattan surface of the segmentation.** For a convex pool the voxel-face area
is twice the sum of its three projected areas, so a voxelised sphere's is `6 π R²` — exactly `3/2` of
the sphere's own `4 π R²` — and a voxelised circle's perimeter is `8 R`, `4/π` of `2 π R`. Refining
the grid does **not** converge these onto a smooth surface. A surface relaxivity or an MT reactivity
on a `label_volume` wall therefore acts against the voxelised `S/V`, which is the quantity a random
walk on a segmentation computes and the quantity a published relaxivity fitted on one was fitted to:
such a `ρ` is tied to the image's resolution and is not transferable to another one. A consumer that
wants a smooth-surface rate needs a smoothed surface, which is a different substrate and a different
spec.

### 3.6 `seeding`

| key | type | meaning |
|---|---|---|
| `pools` | integer[] | the pools populated at `t = 0` |
| `rule` | string | `uniform_by_volume` (density ∝ volume × `water_fraction`), `explicit` (positions supplied by the driver) or `uniform_by_area` (density ∝ area, over the instances of the one pool on a surface it seeds, §3.4.1) |
| `weights` | string | `water_fraction` (spins carry the pool's water fraction) or `thin` (spins are dropped to the water fraction so weights are uniform). Absent for `uniform_by_area`: equal areas hold equal water and every spin counts alike |

### 3.7 `request` and `realisation` (generated substrates)

Both optional and free in form, but a producer that sets one SHOULD set both and SHOULD use these keys
when they apply: `generator {name, version}`, `seed`, `n_objects`, `packing_fraction`,
`diameter_law {family, shape, scale, d_min}`, `g_ratio`, `min_gap`, `cell_side`, `smallest_feature`.
`realisation` records what was **achieved**; a consumer MUST read the fraction, the cell and the
count from `realisation`, never from `request`.

### 3.8 `validity`

| key | type | meaning |
|---|---|---|
| `smallest_feature` | number | the smallest length the walk must resolve (smallest radius, thinnest sheath); the sub-step rules divide it |
| `min_gap` | number or null | narrowest passage between walls |
| `mesh_edge_feature_ratio` | number or null | median edge over `smallest_feature`, meshes only |
| `thinnest_shell` | number or null | a MEASURE (m) of the thinnest SHELL pool's thickness, a myelin sheath being the case that occurs: per shell, the **median** over its inner surface of the distance to its outer surface, and `thinnest_shell` is the smallest of a substrate's shells'. A median and not a minimum, because a meshed surface is bumpy at its own resolution and its minimum is a property of the mesh rather than of the shell -- a 0.11 µm sheath had spots of 0.003 µm where the two surfaces graze. It is what a field basis's node spacing is derived from, which is a different question from what the walk's step is derived from, so it is its own key rather than `smallest_feature` |
| `tiers` | string[] | subset of `gradient`, `relaxation`, `surface`, `field`, `exchange`: what a walk on this substrate CAN record |

### 3.9 `limits` (optional)

How far the physics the spec states is to be supported. The block sits beside `validity` and has three keys:

| key | type | meaning |
|---|---|---|
| `max_field_T` | number | the largest field strength (tesla) at which the substrate's susceptibility is to be read. It has a meaning only where a pool states a `susceptibility`; the largest susceptibility is read from the pools themselves |
| `max_surface_relaxivity_m_per_s` | number or object | the largest surface relaxivity (m/s) to be read on any wall: one number for the whole substrate, or one number per wall by the wall's `name`, `{"<wall name>": <m/s>}` |
| `wall_exchange_time_s` | pair or object | the shortest and longest exchange time of a wall (s) at which a pack of this substrate has to be readable. Give `[shortest, longest]` for all permeable walls, or one pair per permeable wall by its `name` |

**A spec without the block makes no statement about limits. That is not a statement that there are none:**
how far the physics is supported is then given separately, in the pack's envelope (`RPK.md`), as before. A
producer that knows how far its physics is supported SHOULD state the block.

Rules (each is refused by name, with the key in the message):

1. The block is an object and states at least one key; an unknown key is refused. A producer omits a key
   it does not state. Omitting `wall_exchange_time_s` makes no statement about the exchange-time range.
2. Every bound is a positive finite number (`0`, negative values, `inf`, `nan` and booleans are refused). A
   per-wall map is not empty and names only walls the spec has.
3. The spec's own field and relaxivity do not exceed their limits: `nominal_field_T`, where it is not `null`, is at most
   `max_field_T`; no side of any wall's `surface_relaxivity`, and not `domain.surface_relaxivity`, exceeds a
   single-number relaxivity limit.
4. A per-wall map names every wall that states a positive `surface_relaxivity` on either side, and no wall
   exceeds its own entry. It cannot cover the domain's `reflect` faces, so a spec whose
   `domain.surface_relaxivity` is positive takes a single number and not a map.
5. A limit is attached to the physics it limits: `max_field_T` needs a pool that states a `susceptibility`
   object, and a relaxivity limit needs a wall or a `reflect` face in `domain.boundary`.
6. The exchange-time pair has two entries, with the shortest at most the longest. It needs a permeable
   wall. The per-wall form names every permeable wall and names only permeable walls.
7. For each object inside a wall, its exchange time is `V / (S * kappa)`, where `V` is the volume,
   `S` the surface area and `kappa` the inside-to-outside permeability. For a cylinder of radius `r`
   this is `r / (2 * kappa)`, and for a sphere it is `r / (3 * kappa)`. The reader needs the ratio
   `V / S` from the spec itself. The pair, endpoints included, says which exchange times may be
   read. The walls of the spec MAY state a permeability outside it, or be closed for some objects:
   a pack may be walked at one permeability and read at another.

A wall's own `surface_relaxivity` may be `0`; a relaxivity is then supplied at the read (a replay knob,
§4.6) and is bounded by the limit.

**What a limit gives the pack's envelope.** The part of a replay envelope that follows from the spec is, for a
spec that states the block:

- `B0_list` is the one entry `max_field_T`; empty where the block states no field limit. A pack states one
  maximum field strength, and the field term is linear in `B0·χ`, so the largest field is the whole statement.
- `chi_max` is the largest `|chi_iso| + |chi_aniso|` over the pools that state a `susceptibility`, a `null`
  value counting as nothing. It is only given with `max_field_T`, and a field limit whose pools state no
  non-zero susceptibility is refused, because there is then no susceptibility scale to certify at.
- `rho2_max` is the relaxivity limit; for a per-wall map, the largest entry (the envelope states one number
  for the whole pack, and each wall's own entry is the finer statement in the spec).

A spec without the block gives none of the three, and its envelope is given separately. A replay beyond a pack
envelope stated this way is refused by name: a field term at `B0` above `B0_list` raises
`B0 = … T is beyond the … T this pack's field tier is certified at (replay_envelope.acquisition.B0_list)`; a
`B0·(|chi_iso| + |chi_aniso|)` above `B0_list` times `chi_max` raises `… is beyond the certified field scale …`;
and a relaxivity above the limit raises `rho2 / D = … is beyond this pack's contact envelope, rho2 / D <= …
(replay_envelope.tissue.rho2_over_D_max)`, the limit being divided by the walk's diffusivity there.

The limits are not part of the walk's identity: two specs that differ only in a limit describe the same
tissue, the same walkers at the same seeds, and differ only in what is recorded and certified. Under a size
scale (`scaled(s)` in the reference reader) the relaxivity limit is multiplied by `s` like every rate on a wall,
and `max_field_T` stays, because a field strength is not a length. The exchange-time pair stays under
the size scale because both `V / S` and `kappa` are multiplied by `s`. At fixed size, a view at `a` times
the diffusivity multiplies `kappa` by `a` and divides both entries of the pair by `a`.

**Versions.** Released readers up to dmipy-replay `0.3.5` refuse a spec that carries the block, with
`unknown keys ['limits']` on load. A producer that writes the block writes a spec those readers cannot open.
A reader that knows the block but not `wall_exchange_time_s` refuses that key on load.

### 3.10 `provenance`

`source` (dataset / generator), `files [{path, sha256}]`, `scale`, `transformations` (ordered list of
what was done to the source: dropped surfaces, box choice, unit scale, g-ratio measurement),
`created` (ISO date), `software {name, version}`.

## 4. Meaning for the walk (normative)

1. A walker's pool at `t = 0` is the pool it was seeded in (§3.6). Its pool changes only by a granted
   crossing at a wall with non-zero `permeability` in that direction. The engine MUST reject any step
   that would change the pool otherwise (`RPK.md` §8.5).
2. A wall hit applies, from the side hit, `surface_relaxivity` as a boundary local time increment and
   `mt_reactivity` as a binding probability; a crossing decision uses `permeability` for the direction
   of travel. A wall with `outside_pool: null` reflects always. A walker bound on a side stays bound for
   an exponential dwell of mean `mt_dwell` on that side (the release rate `1 / mt_dwell`), then walks on.
3. A `periodic` face wraps the position (the stored trajectory stays continuous); a `reflect` face is
   a specular wall of the domain; an `open` face does nothing.
4. The pool's `D` sets the step length of a walker in it; unequal `D` across a permeable wall is a
   diffusivity-discontinuity interface and MUST be refused unless the engine implements it.
5. The Field tier's basis is computed from the occupancy of every field-source pool and its director,
   on the domain box (periodic where the domain is): geometry only. `chi_iso`, `chi_aniso`, `B0` and
   its direction are replay knobs.
6. `T2`, `T1`, `water_fraction`-as-weight, `surface_relaxivity`, `permeability`, `mt_reactivity`, `mt_dwell` and
   `susceptibility` values are **nominal** in the spec. Of these only `permeability`, `mt_reactivity` and
   `mt_dwell` (when walked emergently), `water_fraction` and `D` shape the walk; the rest are replay knobs and
   MUST NOT appear in a pack as values (§6).

## 5. Request and realisation

A generator MUST check feasibility **before** it walks or packs: a packing fraction above what its
placement method can reach, a `min_gap` below the step floor, a `diameter_law` whose `d_min` yields a
`smallest_feature` that the engine's sub-step cap would refuse — each is a refusal that names the
limit, not a failure after the attempts run out. `realisation` MUST be filled from the produced
geometry, not copied from `request`.

## 6. Relation to the Replay Pack

A pack embeds the spec verbatim under `substrate` in its metadata, and `provenance.substrate.id`
equals `spec.id`. The pack's compartment channel uses the spec's pool ids; its object ids, where
present, are wall instance indices. A pack MUST NOT carry `T2`, `T1`, `ρ`, `χ`, `B0` or MT rate
*values*: it carries channels (positions, occupancy, boundary local time, bound fraction, field basis)
and the spec that says what they mean. A replayer takes the physical values from the caller, who MAY
take them from the spec's nominal fields — explicitly, never as a silent default.

## 7. Producers

Anything that constructs a substrate is a **producer** and emits a spec (plus surface files): an
analytic constructor, a random packer, a mesh pipeline (CACTUS, CATERPillar, Winther), a strand
phantom (DiSCo). A producer MUST NOT construct engine objects; the engine reads the spec. The
producer records `provenance.transformations` for every decision it took on the user's behalf
(dropping an open surface, choosing a box, measuring a g-ratio).

## 8. Conformance

A spec is conformant when it validates against `schema/substrate.schema.json` and satisfies the
invariants the schema cannot express: dense pool ids with `0` the free pool; every wall's pools exist;
`outside_pool: null` implies zero permeability; every seeded pool exists; `box_min < box_max`;
`smallest_feature > 0`; `tiers` consistent with the content (`surface` needs a wall, `field` a
field-source pool, `relaxation` more than one pool or a `T2`, `exchange` a non-zero `mt_reactivity`
or `permeability`); where a pool lives on a surface, the rules of §3.4.1; and, where the spec has a `limits` block, the rules of §3.9 (positive finite limits, the spec's
own values within them, each limit attached to the physics it limits). The reference validator is `dmipy_sim.spec.validate`.
