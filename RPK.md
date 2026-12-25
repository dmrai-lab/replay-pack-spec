# The Replay Pack Specification (`.rpk`)

**Version:** 0.4.4 (draft for comment)
**Status:** Draft, pre-publication — **everything stays below `1.0` until the format is published**, and the container line is `0.x` for the same reason. Under semantic versioning a `0.x` minor bump MAY break, which is the honest description of where this is: the previous `1.x` numbering promised that "field names and metadata keys are frozen", a promise `0.3` breaks by removing a channel. Stable enough to implement against, but pin a version and expect to re-encode. `0.4.0` is the second **breaking** revision and states the rule the format was built on: **a pack stores channels and no tissue value**. The `per_comp` block (per-pool `T2` / `T1`) and the bound pool's `T2_bound` / `T1_bound` are removed from the metadata -- they were replay knobs stored as pack properties -- and a pack RECOMMENDS embedding the **substrate specification** it was walked from (`substrate`, SUBSTRATE.md) so that its compartment ids have a definition and a replayer can read the nominal tissue values from the specification, explicitly, rather than from the pack. A pack carrying `per_comp` MUST be refused. `0.3.0` is the first **breaking** revision: the `bound_fraction` channel is removed and magnetization transfer's bound pool becomes a `bound` **occupancy column** of `compartment` (§5.2, §5.3, §6.5) — binding is an occupancy, so it needed no channel of its own, and C4 remains a tier because a tier is defined by replay capability, not storage. The equilibrium-start requirement moves with it, anchored to the column rather than to the tier flag (§8.8), since bound occupancy biases the scalar replay on its own. A pack carrying the retired channel MUST be refused, not reinterpreted. `0.2.3` separates **what a channel contains** from **how it is stored** where the two had blurred: it pins the previously-unstated component order and degrees of freedom of `susc_field_basis` (§5.3), adds interface rule 5 — a codec that narrows *reach* rather than accuracy declares it in `replay_envelope`, not `fidelity` (§9.4, §6.4.1) — and with it two OPTIONAL envelope keys, `acquisition.max_refocusing_pulses` and `acquisition.field_modes`. No new required fields. `0.4.4` states **one basis**: a pack is bands on the continuous sine basis of §9.5.3 and nothing else, with `walk_params.block`, `walk_params.qv` and `fidelity.terms` REQUIRED (§9.5.5); occupancy is exact in time, as a static label or an event list (§9.5.7); and **storage windows** -- a walk stored as consecutive windows of one duration, each encoded and certified on its own and sharing its boundary instant with the next -- with the window table `walk_params.windows = {n, T, walks}`, the per-window certificates `fidelity.windows` and the `s{i}/` tensor prefix (§4.3, §10). A pack on a save grid is refused by name and re-walked, never converted (§9.5.1). `0.4.2` is clarification-only (no new required fields): it states the two **similarity views** under which one walk is read as another situation -- in time, `(a D, a kappa)` on a grid divided by `a`, `a >= 1`; in space, every length times `s` at `s^2 D` and `s kappa`, served up to `b_max / s^2` -- with what each keeps, moves and refuses (§6.8), corrects §7 and §10 where they called the diffusivity and the permeability fixed without qualification, and adds the OPTIONAL provenance records `diffusivity_scaled` and `length_scaled` a view carries (§10). `0.4.1` is clarification-only (no new required fields): it states that **an acquisition ends at its echo** and that **a band-limited prefix is a re-encoding** with its own certificate and a `provenance.prefix` naming its parent (§3), and adds interface rule 6 -- **a temporal band is a frequency**, `K / (2 · T_max)`, RECOMMENDED as `compression.temporal_bandwidth_hz` (§9.4, §10). `0.2.2` is clarification-only (no new required fields): it states **time-additivity / resume** — a walk MAY be extended in time by resuming from its final state, the forward complement of the TE-prefix property (§3) — and RECOMMENDS **archiving the geometry of non-reproducible generated substrates** so that resume and walker-shards remain possible (§8.9). `0.2.1` added the OPTIONAL orientation frame `walk_params.substrate_frame` (§4.2, §10). `0.2.0` added two OPTIONAL *representations* (a per-walker Field basis, §6.4.1; a parametric two-pool MT model, §6.5.1) and stated the additive-shard property (§3). Packs written against `0.1.x`/`0.2.x` are **not** conformant to `0.3` and must be re-encoded — that is what a `0.x` minor bump is allowed to mean, and the retired keys are refused by name so a stale pack fails loudly rather than decoding to plausible wrong numbers.
**Container schema described:** `rpk_schema_version = "0.4"`
**License of this document:** CC-BY-4.0. **License of the reference code:** Apache-2.0.

The key words **MUST**, **MUST NOT**, **REQUIRED**, **SHALL**, **SHOULD**, **SHOULD NOT**, **MAY**, and **OPTIONAL** in this document are to be interpreted as described in RFC 2119.

---

## 1. Scope and purpose

A **Replay Pack** (`.rpk`) is a portable, self-describing, code-free file that stores the *state of a Monte-Carlo random walk through a diffusion-MRI substrate* in a form that lets a **replayer** reconstruct the measured signal for **many different acquisitions and physical settings** without re-running the walk.

This specification defines:

1. the **replay model** — the physical invariant that makes replay valid (§3);
2. the **data model** — the named channels a pack MAY contain, their units, shapes, and physical definitions (§5);
3. the **replay operations** — the exact, reference math each channel feeds, so that *any* conformant replayer reproduces *any* conformant pack (§6);
4. **capability tiers** — how a generator that models only some physics declares a partial but fully interoperable pack (§7);
5. the **generator invariants** a producer MUST satisfy (§8);
6. **representation and storage** — how `positions` and the other channels are stored (bands on one basis, and occupancy as events), orthogonal to a channel's meaning (§9);
7. the **metadata schema**, **declared envelope**, and **self-certification** (§10–11);
8. the **container format** and **conformance rules** (§12–13).

This specification does **not** standardize: how a generator *produces* trajectories (any Monte-Carlo, lattice, or SDE integrator is admissible), the substrate geometry format, or the fitting/analysis performed on replayed signals.

### 1.1 Why a standard

Producing a converged random walk through realistic microstructure is the expensive step in Monte-Carlo diffusion MRI; evaluating a pulse sequence against a *stored* walk is cheap. The economically and scientifically useful unit is therefore **"one walk, replayed many times."** A shared on-disk contract lets:

- different simulators emit interoperable packs (even partial ones — see tiers, §7);
- a single reference replayer serve packs from any producer;
- packs be deposited, cited, and pooled in a public **substrate bank**;
- lossy compression be introduced (or not) without changing the format or the replay semantics.

---

## 2. Terminology

- **Walker / spin.** One random-walk realization. Index `i ∈ [0, N_w)`.
- **Trajectory.** The position of a walker as a function of time on `[0, T_max]`: `r_i(t)`.
- **Running integral.** The function `I(t)` of a walker that a channel stores: the position `r(t)`, the cumulative boundary local time, the integral of the sampled field (§9.5.2).
- **Band.** One coefficient `β_k` of a running integral on the sine basis of §9.5.3. A pack stores `K` of them per axis or component, beside the start and displacement (§9.5.2).
- **Block.** The length `h` over which the producer summed a channel's increments while the walk ran, with the moment order `m` it kept within a block (§9.5.5).
- **Channel.** A named array in the pack (e.g. `positions`, `compartment`). Some are REQUIRED, most OPTIONAL.
- **Replay knob.** A physical parameter applied *at replay time* — gradient waveform `G(t)`, static field `B0`, substrate orientation, `T2`/`T1`, surface relaxivity `ρ`, susceptibility, and the bound-pool relaxation/off-resonance of magnetization transfer. Knobs are **not** stored per value; they parameterize the replay operation.
- **Replay operation.** A deterministic function mapping (channels, knobs) → signal (§6).
- **Capability tier.** A named group of channels that unlocks one class of replay (§7).
- **Declared envelope.** The region of knob space over which the producer certifies the pack's replay to a stated fidelity (§11).
- **Representation.** The *form* every channel of a running integral is stored in: bands on the one sine basis of §9.5. It sets replay cost and the exactness *domain* (§9.2), never a pack's meaning.
- **Codec.** A per-channel **storage** encoding of a channel (§9.4): the band tensors, the static label or event list of the occupancy, the field modes.
- **MC noise floor.** The irreducible variance of a finite-`N_w` ensemble estimate; the reference against which a pack's error is judged (§9.4).
- **Shard.** One pack among several that walk the *same* substrate/physics with *different* seeds; their walker ensembles combine into a larger effective ensemble (§3, additive property).
- **Trial record.** The per-walker record of the walk's membrane trials -- the crossings granted and the trial modes per object and time band -- with the reference permeabilities the walkers were walked at: the C5 channel `permeability_weights` (§7.1).
- **Weighted read.** A replay of the stored walk at a permeability other than the one a walker was walked at, each walker weighted by the likelihood ratio its trial record gives (§6.9).
- **Columnar object.** A pack as published for reading by byte range: its rows in columns, one file per column part, beside its metadata, its index and its trial record (§12.1).
- **Certificate member.** A file published beside a pack that states or re-derives its certificate: `certificate.json`, the folded arrays and the partition (§11.3).

---

## 3. The replay model (the invariant)

Replay rests on one physical fact.

> **Replay invariant.** For a fixed substrate geometry, a fixed (possibly per-compartment) free diffusivity `D`, and a fixed pseudo-random seed, the ensemble of walker trajectories `{r_i(t)}` and the boundary-contact record are **independent of** the gradient waveform `G(t)`, the static field `B0`, the substrate orientation, the relaxation times `T2`/`T1`, the surface relaxivity `ρ`, the susceptibility distribution, and the bound-pool relaxation/off-resonance of magnetization transfer.

All of those quantities enter the *signal* only through a phase or a (log-)weight accumulated **along** an already-determined trajectory. Therefore they are **replay knobs**: the trajectory is computed once and stored; the signal for any knob setting is a cheap functional of the stored channels (§6).

*Magnetization transfer is split.* The MT **binding kinetics** (binding rate and dwell time) are **not** knobs: a bound spin is frozen for its dwell, so they change the trajectory itself and are fixed at walk time — recorded through the C1 `bound` occupancy column (§5.2), exactly as membrane permeability (§7) is a walk-time property. Only the **bound-pool relaxation/off-resonance** (`T2_b`, `T1_b`, `Δω_b`) are replay knobs (§6.5). A pack MAY instead carry MT in a coarser but cheaper **parametric two-pool** representation (§6.5.1) whose pool size and exchange rate are derived from the substrate's surface-to-volume ratio — no per-walker binding channel, and no binding walk — with the RF saturation as the replay knob; the two representations are the emergent and mean-field forms of the same C4 tier.

Three consequences are used throughout:

- **(TE-prefix property.)** A walk stored to `T_max` contains every shorter echo time as a leading prefix: the walk on `[0, TE']`, `TE' ≤ T_max`, is a valid, converged walk to `TE'`. A replayer MAY read it directly from the bands (§9.5.4). Two consequences for a replayer and a producer. **An acquisition ends at its echo:** every replay operation of §6 -- the gradient phase, the relaxation and surface sums, the field gate -- is evaluated over the acquisition's own duration, and a walk stored beyond a shorter acquisition's echo contributes nothing to its signal integrals (a 10 ms spin echo on a 20 ms pack carries `exp(-10 ms / T2)`, never `exp(-20 ms / T2)`). A C5 read may use trials beyond the echo to complete its last segment; those trials affect likelihood and variance (§7.1.1). **A band-limited prefix is a re-encoding**, not a slice: a truncated representation (§9) stores `K` temporal modes over `T_max`, so its prefix to `TE'` is the decoded channels cut at `TE'` and re-projected onto `K'` modes, starting from `K' = ⌈K · TE' / T_max⌉` -- the same **bands per second** (§9.4 rule 6) -- and certified as any lossy pack is (rule 4), against the parent's decoded prefix. The certificate decides, not the ratio: the truncation error of a pinned residual has a floor in the band count that does not shrink with the duration, so a producer raises `K'` (up to the parent's `K`) until the certificate passes and records every band tried (reference measurement: a 100 ms walk at `K = 48` prefixes to 25 ms at `K' = 12` but needs `K' = 12`, not 6, at 12.5 ms). The child MUST name its parent in `provenance.prefix` (the parent's `id` and content digest, `T_max`, `K`, and the cut `TE'`, `K'`), and a child whose certificate fails MUST be refused rather than written.
- **(Separation of state and knobs.)** A pack stores only *walk state*. It never stores a signal, a b-value, or a waveform. Signals are always derived at replay time.
- **(Resolution limit.)** The band count `K` sets the temporal bandwidth of every replay: a pack reproduces any `G(t)` whose spectrum lies below `K / (2 · T_max)` hertz (§9.4 rule 6); structure above it was never stored and cannot be replayed. The certificate (§9.5.5) states what the bands beyond `K` and the block quadrature cost.
- **(Additivity — walkers.)** Because walkers are independent realizations, two packs that share the *same* substrate geometry, diffusivity, duration `T_max`, band count `K`, block `(h, m)` and channel set but use **different seeds** are **shards** of one larger ensemble: a replayer MAY pool them by concatenating their per-walker channels (or averaging their signals weighted by `N_w`), and the pooled MC noise floor falls as `1/√(Σ N_w)`. A bank therefore need not commit to a final `N_w` up front — it MAY publish a first shard and append more later to drive the floor down, with no re-walk and no change to any published shard. Shards MUST agree on the fixed-at-walk-time properties below; only the seed (and hence the walkers) differs.
- **(Additivity — time; resume.)** Because the walk is **Markov** — a walker's position is its full state — a walk to `T_max` MAY be **extended in time** to any `T_max' > T_max` by resuming each walker from its `T_max` position, continuing the process for the additional `T_max' − T_max`, and storing the continuation as further storage windows (§4.3). The `[0, T_max]` segment is preserved **exactly**; the extension is a valid (fresh-seed) continuation of the same process. This is the forward complement of the TE-prefix property: a bank MAY publish a **short** walk and lengthen it later — with no re-walk of the existing segment — to reach longer echo/diffusion times. Two conditions: (i) the extension MUST use the identical fixed-at-walk-time properties below (geometry, diffusivity, block `(h, m)`, per-compartment `D`, permeability, MT kinetics); and (ii) any per-walker walk-time state that persists across the seam — notably the MT bound/free occupancy (§6.5) — MUST be carried from the `T_max` state (a parametric-MT or no-MT pack has none, so it resumes freely; an emergent-MT pack MUST supply it or MUST NOT be resumed). A pack is therefore extendable along **both** axes — more walkers (shards) and more time (resume) — provided the substrate geometry is available to re-walk (§8.9).

The invariant defines the boundary of the format. The following are **fixed at walk time — not replay knobs**; changing any requires a new walk and a new pack:

- the **substrate geometry**;
- the **diffusivity** `D`;†
- the **random seed**;
- **membrane permeability / crossing** — a crossing is a per-event random draw that alters the trajectory (§7). A pack without a trial record serves the one permeability it was walked at (and the pairs of the similarity views, §6.8); a pack with one (C5, §7.1) serves, in addition, any permeability inside its declared range as a **weighted read** of the same walk (§6.9), never as a new trajectory;
- the **MT binding kinetics** (rate, dwell) — recorded in the C1 `bound` column (§6.5);
- the **block** `(h, m)` — how the walk was accumulated, which sets the quadrature term of the certificate (§9.5.5).

† `D` sets the trajectory, so it is recorded as a fixed pack property (§10). The sole exception is the trivial Brownian rescaling — a walk at `D` over `t` equals one at `D/α` over `αt` — which holds **only** in free diffusion, or when the geometry's lengths and the block length `h` are co-scaled consistently (§6.8). In restricted geometry the fixed wall scales break it, so `D` is **not** a general replay knob.

---

## 4. Conventions

### 4.1 Units — SI everywhere, no implicit scale factors

Two kinds of quantity carry units in this standard, both fixed to SI so that a pack from one generator reproduces **identically** under another implementation's replayer. A producer MUST convert from any internal units on write; a replayer MUST assume SI.

**(a) Quantities stored in the pack** — the format proper.

| Stored quantity | Symbol | Unit | Channel / field |
|---|---|---|---|
| position | `r` | **metre (m)** | `positions` (continuous lab frame, §4.2) |
| duration of the stored walk, block length | `T_max`, `h` | second (s) | `T_max`, `walk_params.block.h` |
| diffusivity | `D` | m²·s⁻¹ | `walk_params.diffusivity` (fixed pack property, not a knob) |
| boundary local time | `ℓ` | metre (m) | `boundary_local_time`, at `ρ/D = 1` (§6.3) |
| relaxation times | `T1`, `T2` | second (s) | *not stored* -- replay knobs applied over the `compartment` channel (§6.2) |
| bound occupancy, spin weight | `b_i`, `w_i` | dimensionless | `compartment` (`bound` column), `spin_weights` |

A custom `x_` channel (§5.2) MUST declare its own unit in metadata.

**(b) Replay-operation inputs (knobs)** — **not stored**; the caller supplies these to the normative replay operations (§6). Their units are fixed here *because the operations are normative*: without a fixed convention the same pack and the "same" acquisition would give different signals across implementations.

| Knob | Symbol | Unit | Used in |
|---|---|---|---|
| gradient waveform | `G(t)` | tesla·metre⁻¹ (T·m⁻¹) | §6.1 |
| gyromagnetic ratio | `γ` | rad·s⁻¹·T⁻¹ (¹H = 267.513 × 10⁶, i.e. 42.576 MHz·T⁻¹; the one value of this specification, `ACQUISITION.md` §4.1) | §6.1, §6.4 |
| static field | `B₀` | tesla (T) | §6.4 |
| **volume susceptibility** | `χ`, `Δχ` | **dimensionless, SI — NOT CGS (differ by 4π)** | §6.4 |
| orientation, azimuth | `θ`, `α` | radian (rad) | §6.4 |
| surface relaxivity | `ρ` | metre·s⁻¹ | §6.3 |
| *(derived)* off-resonance, phase | `Δω`, `φ` | rad·s⁻¹, rad | §6.1, §6.4 |

**The gradient waveform defines the replay.** Replay (§6.1) consumes `G(t)`. Walk channels store no b-value. Acquisition metadata can declare b-values in the envelope and in the certification battery (§9.4), in SI units of s·m⁻².

### 4.2 Frame and positions
- **Frame.** Positions are in a fixed **laboratory frame**. Substrate *orientation* is a replay knob applied by rotating the **waveform** (and field direction), never by rotating stored positions (which would invalidate periodic and field-map channels).
- **Continuous.** Stored positions MUST be the *unwrapped* lab-frame trajectory (§8.2). Periodicity, if any, is a property of the walk's box (§4.5), not of `positions`.
- **Substrate frame (intrinsic orientation).** Because orientation is applied by rotating the acquisition, a replayer needs to know how the substrate is oriented *within* the stored lab frame — otherwise "parallel" vs "perpendicular" B₀ (very different susceptibility dephasing) and each diffusion-gradient direction are undefined relative to the tissue. A pack SHOULD therefore declare `walk_params.substrate_frame` (§10): a **3×3 orthonormal, right-handed matrix `R`** whose columns are a canonical substrate basis expressed in stored coordinates, with **column 3 (`z`) the primary structural axis** (e.g. the fibre-bundle direction) and columns 1–2 a **fixed perpendicular basis**. A single axis is insufficient: it leaves a free rotation about itself, so the perpendicular plane — and hence any non-axisymmetric structure, multi-direction scheme, or b-tensor — would be gauge-dependent from run to run. The producer MUST pin `x`/`y` deterministically, aligning them to genuine in-plane structure where one exists. For a **single, axisymmetric** population, `x`/`y` are a fixed but arbitrary basis (e.g. Gram–Schmidt from a fixed reference). For a **multi-population (e.g. crossing)** substrate the producer MUST anchor the frame to a **primary** population, never to a principal-axis/PCA average over all positions — that average is the bundles' *bisector*, which is no real population's axis and rotates as the crossing angle opens, leaving a crossing-angle series with no shared reference. The RECOMMENDED convention: `z` = the primary population's mean axis (chosen by a deterministic rule declared in provenance — e.g. largest by volume, tie-broken by index, independent of packing RNG); `y` = the secondary population's mean axis projected perpendicular to `z` (so the crossing opens into `+y`); `x = y × z`. The primary population then sits at `z` in every pack of a crossing-angle series and the secondary rotates `z → +y` (one bundle held straight, the other rotating), so replays are directly comparable. Two populations fully pin the frame; further populations are merely described by their axes within it. A direction given in the **canonical frame** (`z` along the primary axis) maps to stored coordinates as `d_stored = R · d_canonical`; a replayer orients an acquisition onto the pack by this rotation. Every pack SHOULD carry `substrate_frame` for uniform behaviour, **including isotropic substrates**, for which `R` MAY be the identity but MUST still be fixed. A pack that omits it MUST be treated as `R = I` (positions already in the canonical frame); producers of oriented substrates are strongly encouraged not to rely on this default.

### 4.3 Time
The stored walk is a function of time on `[0, T_max]`, `T_max = walk_params.T_max` (s). There is no save grid: a channel is the function of §9.5.4, and the temporal resolution of a pack is its band `K / (2 · T_max)` (§9.4 rule 6). The integrator's step is a producer concern and is neither stored nor standardized; what is stored of how the walk was accumulated is the block `(h, m)` (§9.5.5).

**Storage windows.** A producer MAY store a walk as `n` consecutive **storage windows** of one duration `T`, consecutive windows sharing their boundary instant, so that `T_max = n T`. A storage window is a unit of storage, not of acquisition: each is encoded on its own (its own endpoints, its own bands) and certified on its own, and the walk is extended (§3, additivity in time), cut to a prefix of whole windows, or joined at a window boundary without re-encoding the others. A pack stored this way declares the window table `walk_params.windows = {n, T, walks}`, `walks` listing the walk runs that produced the windows as `{first, last, seed}` in window indices (a resumed walk adds a run with its own seed); window 0's tensors carry the channel names and window `i ≥ 1`'s the same names under the prefix `s{i}/`, beside the tensors every window shares (the weights, a static label), which appear once; `fidelity.windows` lists each window's certificate (§9.4) and the whole's `fidelity` is the bound over them. A replay of an acquisition spanning several windows is the sum of each window's contraction over the part of the acquisition it holds, the shared boundary instant carrying no weight of its own. Each run requires `first` and `last` and may state its `seed`. A pack without the table is one window, `n = 1`, `T = T_max`; the reference implementation writes the table on every pack.

### 4.4 Signal and sign convention
The canonical signal is complex, `S = ⟨w · e^{+iφ}⟩`, with phase `φ = γ ∫ G·r dt` (§6.1), a **positive** gyromagnetic sign (`γ > 0`), and the `e^{+iφ}` rotation sense. Magnitude DWI is insensitive to this choice, but it is fixed here so the **complex** signal and the susceptibility phase (§6.4) are reproducible across implementations. A real spin-echo value is `|S|` or `⟨w·cos φ⟩`. Averages `⟨·⟩` are weighted means over walkers (weights `w_i`, default `1`).

### 4.5 Boundary
`walk_params.boundary` (§10) declares the walk's box: `periodic`, `reflecting`, `finite` or `periodic_open`; the default is `periodic`. It bounds the envelope (a finite box restricts long-diffusion-time replays). Stored positions are unwrapped in every case (§8.2).

`periodic_open` is a cell periodic along two axes and open along the third: the box of an embedded substrate whose `domain.boundary` is `["periodic", "periodic", "open"]` (SUBSTRATE.md; a packed cell). A walker that leaves through a face of a periodic axis re-enters through the opposite face; along the open axis there is no face, and the substrate (its walls, pools, wall permeabilities and diffusivities) is invariant along that axis, so a walker moves along it without limit. Positions are stored unwrapped on the two periodic axes (§8.2) and are continuous along the open one.

---

## 5. Data model — channels

A pack is a set of named arrays (**channels**) plus a metadata object (§10). A channel is a function of time per walker, stored as the tensors the registry defines (§9); its **decoded** form, read at an instant `t` (§9.5.4), MUST match the type and units below. Element types are given as NumPy dtypes.

### 5.1 Required channel

| Channel | Shape | Dtype (decoded) | Units | Definition |
|---|---|---|---|---|
| `positions` | `(N_w, 3)` functions of `t` | float32 (float64 permitted) | metres | Continuous lab-frame position `r_i(t)` of walker `i`, `t ∈ [0, T_max]`; stored as bands (§9.5). |

`positions` is the **irreducible** channel. A pack with only `positions` (plus metadata) is valid and supports the Gradient tier (§7).

### 5.2 Optional channels

| Channel | Shape | Dtype | Units | Definition | Unlocks |
|---|---|---|---|---|---|
| `spin_weights` | `(N_w,)` | float32 | — | Per-walker statistical weight `w_i` (e.g. compartment volume weighting). Default `1`. | all tiers |
| `compartment` | `(N_w,)` piecewise-constant functions of `t`, per column | int8 / int16 | label | **Occupancy over the declared pools**, as one or more named columns. The `comp` column is the exclusive geometric axis: the compartment id of walker `i` at time `t`, id **0 the extra-cellular / free compartment by convention**, positive ids the pool ids of the embedded `substrate` specification. Further columns are occupancies on **independent** axes — `bound` for the MT macromolecular pool (§6.5), `0` free and `1` bound. A column is a static label or an event list (§9.5.7). | Relaxation (`comp`); Magnetization transfer (`bound`) |
| `boundary_local_time` | `(N_w,)` functions of `t` | float32 | m (see below) | Cumulative wall-contact measure `B_i(t)` of walker `i`, nondecreasing, with **`ρ/D = 1`** (dimension of length ÷ diffusivity is folded so that replay multiplies by the desired `ρ/D`); stored as bands (§9.5.2). See §6.3. | Surface |
| `susc_field_basis` | `(N_w, 12)` functions of `t` (13 components, `iso_P_zz` implied) | float32 | per unit susceptibility (dimensionless) | Per-walker off-resonance field basis `b(t)` **accumulated along the walk at the walker's own position** — the *general* Field representation (§6.4.1). The 13 components are `iso_local` (1), `iso_P` (6), and `aniso_G` (6): the isotropic-source and rank-2 anisotropic-source responses, projected onto the 6-vector `Q(H)` of the main-field direction at replay. The component order is fixed by §5.3; the 13 components carry 12 degrees of freedom (§5.3). Stored as `K` temporal modes of each component (§9.5.2). Per-walker ⇒ needs a walker-preserving codec (§9.4). | Field |

The Field tier has **one representation**, `susc_field_basis` — the field basis **accumulated along each trajectory** (§6.4.1), the analog of `boundary_local_time` for the field tier. It carries no invariance assumption and so serves **arbitrary 3-D morphology** (undulating/dispersed meshes) and **any** main-field direction via the full rank-2 `Q(H)` contraction; the cost is per-walker storage. Accompanied by `walk_params.delta_chi_a`, the field-grid metadata used to build it (`walk_params.field_grid`, §10) and the read interval `walk_params.field_read_interval` (§9.5.5). No replay reads a field grid (§6.4).

A fully general per-voxel susceptibility *tensor* field remains a §14 extension; the `susc_field_basis` set covers an isotropic source plus a single rank-2 anisotropic director (the myelin case).

A producer **MAY** define **additional** channels prefixed `x_` (e.g. `x_temperature`). Replayers **MUST** ignore unknown channels they do not implement (§14).

### 5.3 Channel invariants

- Every per-walker channel MUST share `N_w` with `positions` and the duration `T_max`.
- `compartment` MUST carry the exclusive `comp` column; its id `0` MUST denote the extra-cellular/free pool and the other ids are the pool ids of the embedded `substrate` specification (§10) when the pack carries one, and MUST otherwise be described in `provenance`. A `comp` column whose every walker keeps one label over the walk MUST be stored as one label per walker (the registry's `static` kind); any other column is an event list (§9.5.7). A reader takes the label at an instant `t` as that of the last event at or before `t`.
- At every instant the occupancy over all declared pools sums to 1. Columns are the **compact encoding of that joint simplex**, not independent quantities: with a bound occupancy `b` and geometric label `g`, the pool occupancies are `f_bound = b` and `f_g = (1 − b)·[comp = g]`. Replay weights the per-pool rates by them, `R(t) = Σ_c f_c(t) R_c` — which is what makes a geometric label (one-hot) and MT binding (an occupancy on an independent axis) the same object.
- The `bound` column MUST be `0` or `1`, and at `t = 0` it MUST be the equilibrium occupancy (the walk is pre-burned-in; §8.8).
- `boundary_local_time` MUST be non-negative and nondecreasing in `t`, and expressed in the `ρ/D = 1` normalization of §6.3.
- `susc_field_basis` MUST order its component axis (the **last** axis) after decoding as `iso_local`, then `iso_P` as `(xx, yy, zz, xy, xz, yz)`, then `aniso_G` in the same six-component order — so that slices `[..., 1:7]` and `[..., 7:13]` contract directly against `Q(H)` as written in §6.4.1. The decoded `aniso_G` block is zero for a substrate with no anisotropic source.
- `susc_field_basis` has **12 degrees of freedom** and stores up to 12 components: the dipole kernel is traceless (the trace of the field tensor is the Laplacian of `1/r`, zero away from the source and the local term at it), so `iso_P_xx + iso_P_yy + iso_P_zz = 3 · iso_local` exactly in the continuum, for every source geometry. `iso_P_zz` is therefore NOT stored: the stored component set is `iso_local`, `iso_P (xx, yy, xy, xz, yz)`, `aniso_G (6)`, in that order, and a reader forms `iso_P_zz = 3 · iso_local − iso_P_xx − iso_P_yy` before the `Q(H)` contraction of §6.4.1. A pack carrying an `iso_P_zz` component is refused by name. A producer whose numerics break the identity (independent rounding of a stored field grid, a k-space window applied to `iso_P` but not to `iso_local`) states the residual it measured under `trace_residual` as a diagnostic; the identity itself is exact by construction of the stored set. A substrate with no anisotropic source does not store the `aniso_G` block; a component that is zero for every walker is not stored and is named under `zero_components`; a reader returns the §5.3 order with every omitted component as zero.

---

## 6. Replay operations (normative reference semantics)

These define the meaning of the channels. A **conformant replayer** MUST reproduce these operations (to the decoded arrays' numerical precision). `γ` is the proton gyromagnetic ratio. Every contraction is an integral over time on `[0, T_e]`, `T_e ≤ T_max` the duration of the acquisition (§3), taken over the pieces of the waveform or of the occupancy in closed form; no grid of the pack enters.

The operations split by their dependence on position: the gradient phase (§6.1) and the relaxation/surface log-weights (§6.2–6.3) are **linear** in the stored positions, whereas the Bloch/MT evolution (§6.5) is **nonlinear** and the off-resonance phase (§6.4) is a per-walker contraction of the field the walk accumulated. This is informative only — the signal is identical either way — but it lets a replayer evaluate the position-linear operations directly in the bands' coefficient space without evaluating the trajectory (§9.1; exactness domain §9.2).

### 6.1 Gradient phase (Gradient tier — always available)

The stored walk is the function `r_i(t)` on `[0, T_max]` (§9.5.4). For a gradient waveform `G(t)` (T·m⁻¹),
sample-and-hold on **its own** grid, the accumulated phase of walker `i` is the exact integral

```
φ_i = γ ∫₀^{T_e} G(t) · r_i(t) dt ,
```

which on the bands is the closed form of §9.5.3, each piece of the waveform integrated against the
basis. A replayer MUST evaluate the integral over the waveform's own pieces and MUST NOT
resample `G` onto a grid of its own. A waveform MUST NOT extend beyond `T_max` (the path ends there).

The signal is the weighted ensemble mean

```
S(G) = Σ_i w_i · e^{i φ_i} / Σ_i w_i .
```

This yields any b-value, any b-tensor, OGSE/PGSE/arbitrary `G(t)` whose spectrum the retained bands carry (the band limit of §9.4 rule 6), and (by sweeping `q`) the ensemble average propagator. **No stored quantity depends on `G`** — this is the whole point.

### 6.2 Bulk relaxation `T2`/`T1` (Bulk-relaxation tier)

This tier replays the **intrinsic per-compartment** relaxation of each pool's water — distinct from surface relaxivity at walls, which is the separate Surface tier (§6.3).


With per-compartment transverse/longitudinal rates and the `compartment` channel `c_i(t)`, accumulate a log-weight

```
log W_i = − ∫₀^{T_e} [ χ(t) / T2[c_i(t)]  +  (1 − χ(t)) / T1[c_i(t)] ] dt
```

where `χ(t) ∈ {0,1}` encodes transverse vs longitudinal periods of the sequence (a spin-echo is transverse throughout its encoding). The integral is exact over the runs of the occupancy (§9.5.7) and the pieces of `χ`. For the relaxation-weighted signal, multiply the numerator contributions of §6.1 by `W_i` and retain the denominator `Σ_i w_i`. `T2[·]`, `T1[·]` are replay knobs supplied by the caller, whose default MAY be the nominal values of the embedded substrate specification (§8.5).

### 6.3 Surface relaxivity (Surface tier)

With the `boundary_local_time` channel `B_i(t)` (stored at `ρ/D = 1`) and a chosen surface relaxivity `ρ` and diffusivity `D`,

```
log W_i += − (ρ / D) · [ B_i(T_e) − B_i(0) ] .
```

Because the channel is stored normalized, one walk serves every `ρ`. This is a replay knob; `ρ = 0` recovers §6.2.

### 6.4 Static off-resonance / susceptibility (Field tier)

The Field tier stores the off-resonance field basis `b(t)` accumulated along each walker's trajectory by the walk, at the walker's own position (§6.4.1, §9.5.5). **No replay reads a field grid**, and the field is never sampled at the stored positions, which are band-limited (§9.5.4). A field grid MAY accompany a pack as provenance or for visualisation, as a companion artefact or an `x_` channel; it is not a field route, and a pack that carries `susc_field_0`, `susc_field_C` or `susc_field_S` as its field is refused (§9.5.1). A fully general rank-2 susceptibility-tensor field is a documented extension requiring a richer basis set (§14).

The off-resonance contributes to the signal only through the **acquisition's phase history**, which is a replay knob (§6.6). The replayer supplies a transverse-phase gate `s(t)` derived from the pulse sequence, and

```
φ^χ_i = ∫₀^{T_e} s(t) · Δω_i(t) dt ,      φ_i → φ_i + φ^χ_i
```

with `Δω_i(t)` of §6.4.1. The susceptibility phase adds to the gradient phase inside the *same* exponential, so the diffusion×susceptibility covariance (the cross-term) is preserved. Field strength, orientation, susceptibility scale, and sequence are all knobs; one walk serves any combination.

#### 6.4.1 Per-walker field basis (general representation)

The producer stores the field basis accumulated along each trajectory in `susc_field_basis` (§5.2). It carries no invariance assumption: an undulating, dispersed, or otherwise irregular 3-D substrate is served as a straight one. Its 13 components per walker and instant are the geometry-only responses `iso_local`, `iso_P[6]`, `aniso_G[6]`. At replay, for a main-field **unit direction** `H = (H_x,H_y,H_z)`, form the symmetric-tensor contraction 6-vector

```
Q(H) = (H_x², H_y², H_z², 2 H_x H_y, 2 H_x H_z, 2 H_y H_z)
```

and the off-resonance seen by walker `i` is

```
Δω_i(t) = γ · B0 · [ χ_iso · ( iso_local − Q·iso_P )  +  χ_aniso · ( Q·aniso_G ) ]_i(t)
```

which feeds the **same** transverse-phase gate and phase accumulation as §6.4 (`φ^χ_i = ∫ s(t)·Δω_i(t) dt`), preserving the cross-term identically. `Q(H)` carries the full main-field direction, so **any** B0 orientation is a replay knob. Because the basis is accumulated by the walk, it contracts without a field grid at replay; the cost is per-walker storage.

**The temporal storage of this channel costs reach, not accuracy.** The phase reaches the field only through the gate, `φ^χ_i = ∫ s(t)·Δω_i(t) dt`. The channel is stored as `K` temporal modes (§9.5.3, registry), so it is band-limited **in the gate**, not in the field: by Parseval `∫ s b dt = Σ_k ŝ_k c_k`, the retained modes reproduce `φ^χ` for any `s(t)` inside their band while reproducing `Δω_i(t)` itself poorly, because the field along a trajectory is broadband — the walker crosses μm-scale field structure every step. `K` is thus a **capability**: it bounds the refocusing-pulse density the pack can serve (reference implementation: `K ≥ 2·n_refocus`), and MUST be declared in `replay_envelope` (§9.4 rule 5, §11), never read as "the field is accurate to `K` modes".

### 6.5 Magnetization transfer (Magnetization-transfer tier)

With the C1 `bound` occupancy column `b_i(t)` (§5.2), replay blends per-step relaxation and off-resonance toward a bound-pool set `(T2_b, T1_b, Δω_b)` by occupancy, within a **vector-Bloch replay** — RF pulses act as rotations of the magnetization vector, which the scalar log-weight model cannot represent (it has no `M_z` reservoir). Saturation transfer is *emergent*. The bound-pool parameters are replay knobs. This same vector-Bloch path is the general route for *arbitrary RF* (§6.6). See the reference implementation for the Bloch–McConnell blend.

**MT stores nothing of its own.** The bound pool is a column of the C1 occupancy channel, because binding *is* an occupancy: a spin bound for a fraction of an interval has that fraction of it at the bound pool's relaxation, which is exactly the occupancy weighting C1 already defines. What makes magnetization transfer a distinct **capability** tier is the replay side — RF as vector-Bloch rotations (the scalar log-weight path cannot express it), the bound-pool knobs, the equilibrium start below, and the certification duty of §9.2 — not the storage. Two tiers sharing a storage form is normal here: C0 and C2 share a byte-identical bridge layout (§9.3) and remain separate tiers because their knobs differ. A useful consequence of storing binding as C1 rather than as a summary parameter: the intervals between the events of the `bound` column **are** the dwell times, so an emergent pack carries the realised exchange statistics, not just a mean rate.

**Equilibrium start.** A magnetization-transfer pack's `t=0` is the **bound-pool equilibrium**: the walk is generated pre-burned-in (§8.8), so replay begins from a fully-relaxed steady-state occupancy and never sees the fill-up transient. *(This applies to the emergent per-walker representation; the parametric representation of §6.5.1 carries no `t=0` occupancy transient.)*

#### 6.5.1 Parametric two-pool MT (mean-field representation)

The emergent representation above requires the `bound` occupancy column, which a producer obtains from a binding walk that resolves near-wall motion at a fine sub-step. On sub-micron restricting features that sub-step makes the binding walk intractable. A producer MAY therefore declare C4 in a **mean-field two-pool** form instead: rather than a per-walker channel, it stores a small **pool descriptor** in metadata `mt` (§10) — the bound-pool fraction `f_b`, forward exchange rate `k_f` and surface-to-volume ratio `S/V` — derived from the substrate's myelin **surface-to-volume ratio** `S/V` (with the binding reactivity `κ` and dwell `τ`): `k_f = κ·S/V`, `f_b = k_f·τ / (1 + k_f·τ)`. These are **fixed-at-walk-time geometry/tissue properties** (like `D`), not knobs.

At replay the observable free-pool signal follows the two-pool **Bloch–McConnell** equations under an RF saturation of nutation `w1` and offset `Δ` for duration `t_sat`; a replayer offering this representation MUST expose at least the **Z-spectrum** (free-pool `M_z` vs `Δ`) and the derived **MT ratio**. RF offset, power, and duration are the replay knobs, and so are the bound pool's `T2_bound` / `T1_bound`: the descriptor stores what the walk fixed (`f_bound`, `k_forward`, `S_over_V`) and no relaxation time. This form is validated to reproduce the emergent equilibrium `f_b` (the mean matches `κ·S/V·τ`), but it deliberately does **not** model the binding↔diffusion coupling the emergent walk captures — a bound spin's frozen path — so it is the correct choice for MT saturation / qMT observables and **not** for diffusion–MT coupling. The two are the mean-field and emergent forms of the **same C4 tier**; a pack declares exactly one.

### 6.6 The acquisition is a replay knob (no sequence is baked into the pack)

A pack stores **no** assumption about the pulse sequence. The full acquisition — the gradient waveform `G(t)` **and** the RF / `B1` pulses (their flip angle, phase, shape, and **timing**) — is supplied at replay. Moving the refocusing pulse when the diffusion time or `TE` changes, or switching GRE↔spin-echo↔CPMG↔stimulated-echo/PGSTE, is a replay-time choice against the one stored walk, never a re-walk. (Spatially *uniform* `B1` pulses need nothing stored; `B1` **inhomogeneity** is a scalar flip-angle knob per pack — becoming a per-voxel scalar only when packs are tiled into a mesoscopic grid — not a within-substrate field; §14.)

For the **scalar-phase tiers** (§6.1, §6.4) the sequence enters through a **transverse-phase gate** `s(t)` that the replayer derives from the sequence:

- `s ≡ +1` — gradient echo (GRE), no refocusing;
- `s` flips sign at each 180° refocusing pulse — spin echo, CPMG;
- `s = 0` while magnetization is stored along `z` — stimulated echo (STE/PGSTE);

so `s(t) ∈ {−1, 0, +1}` in the common cases. The **gradient phase (§6.1)** already encodes any bipolar/refocused *gradient* structure in the waveform's polarity and needs no gate; the gate applies to the **static off-resonance** term (§6.4), which a refocusing pulse inverts and a storage period freezes. (The transverse/longitudinal indicator `χ_k` of §6.2 is the same idea for relaxation.)

Arbitrary RF — non-180° flips, adiabatic pulses, MT saturation — cannot be reduced to a scalar sign and requires the **vector-Bloch replay** (§6.5). A conformant replayer MAY implement only the scalar-gate model; it MUST then **refuse** acquisitions that need full Bloch evolution rather than approximate them (§13).

### 6.7 Orientation dispersion (informative, non-normative — analytical overlay)

*This subsection is **informative**: it defines no new channel, tier, or metadata flag, and a pack is fully conformant without it.* It records a common, useful **derived** operation that a replayer MAY offer on top of the substrate-orientation knob (§4.2).

The orientation knob already evaluates one coherent bundle at any orientation by rotating the waveform. An orientation *distribution* is therefore the fibre-response ⊗ ODF superposition of that same bundle over orientations: for a single-fibre response `R` (the stored bundle) and an orientation distribution `p(Ω)`,

```
S_voxel(G) = ∫_{S²} p(Ω) · S(R_Ω⁻¹ · G) dΩ .
```

For an axially-symmetric fibre response this is the standard rotational-harmonic (Funk–Hecke) convolution: expand the response in zonal harmonics `R_l` and the ODF in real SH `f_lm`, then `S_lm = 2π·√(4π/(2l+1))·R_l·f_lm`. It is evaluated at replay from the **single stored bundle** — sample the acquisition at a set of polar angles, fit `R_l`, convolve — so it costs nothing extra to store.

**It is an analytical model, not simulated dispersion. The caveats are the point:**

- **No exchange.** It superposes **independent, non-exchanging** fibre populations: water never crosses between differently-oriented fascicles. Genuinely dispersed physics (crossing geometry, inter-fascicle exchange) changes the *trajectory* and requires a new walk in a dispersed substrate — it is not recoverable by replay.
- **Homogeneous copies.** Every fascicle is the *same* stored bundle rotated — one radius distribution, `D`, packing, and relaxation. Per-population heterogeneity is not represented.
- **Scope.** The zonal convolution covers the **diffusion signal** (§6.1) and separable per-compartment relaxation (§6.2–6.3). It does **not** cover off-resonance/susceptibility dispersion (§6.4 would additionally require rotating the field basis per orientation) or MT dispersion (§6.5, which compounds the no-exchange caveat); a replayer MUST refuse those rather than convolve them.
- **Convergence.** The SH order `lmax` must resolve both the response and the ODF; an under-resolved order biases the convolution.

Because it stores nothing and changes no replay semantics, it needs no envelope flag; a producer MAY note an intended dispersion in `provenance`. A replayer offering it **MUST** present the result as an analytical dispersion model, not Monte-Carlo ground truth.

### 6.8 Similarity views (normative)

A pack is walked at one diffusivity `D`, one set of wall rates (permeability, surface relaxivity, MT reactivity; m/s) and one size. Two similarities of diffusion let a replayer read the stored walk as a walk of another situation **without decoding and without a new certificate of its own**, because the dimensionless walk -- `sqrt(D Δt) / L`, `kappa L / D`, `rho L / D`, `D T / L^2`, with `L` the smallest feature -- is unchanged. A conformant replayer MAY offer either or both; one that does MUST move every quantity the similarity couples, MUST state the view's own values (its `walk_params.diffusivity`, its embedded `substrate`, its `replay_envelope`), and MUST record the view in `provenance` (§10). A view that moves one quantity alone is a different walk and MUST NOT be presented as the stored one.

- **In time (`a = D' / D`, `a >= 1`).** The bands read on a time axis divided by `a` (`T_max / a`, `h / a`, the band in hertz times `a`) are the walk at `a D`; every permeability and MT reactivity is `a` times the walked value, since the per-encounter probability `kappa sqrt(dt / D)` of the walk's step `dt` is what the path realised; the surface term's rate divides by the new `D` (§6.3). Every length stays. Only `a >= 1` is served: the walk's in-step error goes as `D dt^2` for the step `dt` its step law fixed, which in the view is `D dt^2 / a`, so a stretched time axis (`a < 1`) grows it past what the step law kept below the floor, and a replayer MUST refuse it rather than return it uncertified. The view is shorter, `T_max / a`.
- **In space (`s = L' / L`, both directions).** Every stored length times `s` -- the positions, the boundary local time (§6.3), the field basis's grid metadata `field_grid` (origin and voxel size, §6.4.1), the embedded substrate's lengths -- is the walk at `s^2 D` with every wall rate at `s` times the walked value; the block, the duration, the gates, the occupancy and the field values stay (a dipole field depends on shape, not size). The gradient phase of the view at `G` is the stored walk's at `s G` (§6.1), and the surface term at `rho` is the stored walk's at `rho / s`. The certificate was measured over the battery up to `replay_envelope.acquisition.b_max`, so the view's envelope is `b_max / s^2` (and `tissue.rho2_over_D_max / s`), which it MUST state and MUST hold its replays to (§11).
- **Composed.** A target `(L', D', T')` is reached from the walk `(L, D, T_max)` by the space view then the time view when `D' / L'^2 >= D / L^2` and `D' T' / L'^2 <= D T_max / L^2`; the prefix property (§3) serves a shorter acquisition.

### 6.9 Weighted read at another permeability (Trial-record tier, normative)

A pack that carries a trial record (C5, §7.1) serves a permeability other than the one each walker was walked at by a **weighted read** of the same stored walk: every operation of §6.1–§6.5 is evaluated on the stored channels exactly as a plain replay evaluates it, with the caller's other knobs, and each walker enters the ensemble mean with a likelihood weight `W_i` formed from its trial record. A pack without a trial record has no weighted read: a request for one is refused by name (`weights_column_absent`) and the pack serves the permeability it was walked at by its plain replay.

**The law the record presumes.** A permeability `κ` (m/s) is read in the record's units, `κ* = κ · ℓ / D`, with `ℓ` the record's unit of length (`length_m`, m) and `D` the pack's `walk_params.diffusivity`; a pack that records no diffusivity has no weighted read. The walk met the membranes of its objects in **trials**: at a trial of unit overshoot `u` (dimensionless, in units of `ℓ`, `0 ≤ u ≤ u_max`) a walker at permeability `κ*` crosses with probability `κ* u / (1 + κ* u)` and is reflected otherwise, and the walk's draws of step direction and length do not depend on `κ*`. A producer whose permeable rule is not of this form MUST NOT write a trial record. Under it, the probability of a stored path at a permeability table `κ*_c`, one value per **cell** `c = (object, band)` (§7.1.1), is, up to factors that do not depend on the permeability,

```
q_κ(path) = Π_c (κ*_c)^{N_c} · Π_{trials t in c} 1 / (1 + κ*_c u_t) ,
```

`N_c` the crossings the path was granted in cell `c`.

**The trial modes.** With `t = 2 u / u_max − 1` and `T_j` the Chebyshev polynomials of the first kind, a cell stores the crossings `N_c` and the first `M` trial modes `S_{c,j} = Σ_{trials in c} u · T_j(t)`, `j = 0 … M − 1` (`S_0` the sum of the overshoots). They do not depend on any permeability, and

```
log Π_{trials in c} (1 + κ* u) = Σ_{j ≥ 0} c_j(κ*) · S_{c,j} ,
c_0(κ*) = 2 ( sqrt(1 + κ* u_max) − 1 ) / u_max ,
c_j(κ*) = 2 (−1)^j ∫_0^{κ*} β(k)^j (1 + k u_max)^{−1/2} dk   (j ≥ 1),     β(k) = (k u_max / 2) / (1 + k u_max / 2 + sqrt(1 + k u_max)) ,
```

exactly, the series converging at the rate `β(κ*)^j < 1`. The coefficients are functions of the permeability alone.

**One cell, one reference.** The log ratio of the path's law at a target `κ*_t` to its law at a reference `κ*_r`, over cell `c`, is

```
log (q_t / q_r)_c = N_c · log(κ*_t / κ*_r) + Σ_{j < M} ( c_j(κ*_r) − c_j(κ*_t) ) · S_{c,j} ,
```

with `N_c · log(…) = 0` where `N_c = 0`. A crossing in a cell with zero permeability makes that component's likelihood zero. Refuse `weights_reference_path_impossible` if the complete reference mixture has zero likelihood for the path. A zero target likelihood gives zero weight for a path with positive reference likelihood. The modes beyond `M` move a cell's log ratio by at most `(S_{c,0} + step_0) · 2 |∫_{κ*_t}^{κ*_r} β(k)^M / ((1 − β(k)) sqrt(1 + k u_max)) dk|` (`step_0` the level's rounding step of `S_0`, §7.1.2): the **truncation bound**, summed over a walker's cells.

**The reference density.** Each walker was walked at a rung of its design's reference (§7.1.4). The weight's denominator is the density of the pack's whole reference, the same for every walker:

```
m(path)   = Σ_d s_d · m_d(path) ,
m_d(path) = Σ_k f_{d,k} · q_{R_d[k, ·]}(path)                       (kind "walker": one rung for every object),
m_d(path) = Π_o Σ_k f_{d,k} · q_{R_d[k, o]}(path's cells of object o)   (kind "walker_object": a rung per object),
```

with `R_d` the design's rung table (`K × n_objects`, in `κ*`), `f_d` its fractions and `s_d` its share of the pack's walkers; designs that state the same `kind`, the same rung table and the same fractions are one density at the sum of their shares. The weight of walker `i` is

```
W_i = q_t(path_i) / m(path_i) ,      E_m[ W F ] = E_t[ F ]  for every path functional F,   E_m[ W ] = 1 ,
```

formed in the log domain from the cells' log ratios. It is a function of the walker's own trial record and of the reference's densities and shares alone, never of the walker's index or of the rung it was walked at; a walker with no trial has `W_i = 1`.

**The estimate.** Let `F_i` be walker `i`'s contribution to the plain replay of §6 at the caller's other knobs (its spin weight and relaxation weight times its phase factor, scaled so that `mean_i F_i` is the plain replay's signal). The weighted read of a measurement is the control-variate estimate

```
Ŝ = mean_i( W_i F_i ) − β · ( mean_i W_i − 1 ),        β = Σ_i W_i F_i / Σ_i W_i ,
```

taken separately on the real and the imaginary part of the complex signal (§4.4); its standard error is that of `W_i (F_i − β)`, stratified by the walkers' start pools where the read is so stratified. A **per-voxel** weighted read is the same estimate over the walkers that started in the voxel (RPH.md §9.1), each voxel normalised by its own walkers; the cell's read is recovered from the voxels' complex reads as `Σ_v S_v Ŝ_v / T`, with `S_v = Σ_{i in v} W_i · mean_{i in v}(w_i)` and `T = Σ_i W_i · mean_i(w_i)`.

**What a read states.** A weighted read MUST state, beside its value, its standard error, its truncation bound and the bound of its rounding (the stored modes are stochastically rounded, §7.1.2: the log ratio's rounding error `e` per cell obeys `E[exp(τ e)] ≤ exp(τ² B)`, `B = Σ_j a_j² step_j² / 8`, `a_j = c_j(κ*_r) − c_j(κ*_t)`); a read whose truncation or rounding bound exceeds the caller's share of the standard error is served with that bound stated, never silently. It MUST be refused by name, rather than returned, where:

| refusal | condition |
|---|---|
| `weights_column_absent` | the pack carries no trial record |
| `weights_reference_path_impossible` | a walker was granted a crossing in a cell where every density of the reference has permeability 0 |
| `weights_reference_zero_for_ratio` | the variance predictor divides by a reference permeability of 0 |
| `weights_reference_impermeable` | every rung of the reference is 0 and a target in the decoded segments is positive |
| `weights_all_weights_zero` | every walker's weight is 0: no stored path has the target's law |
| `weights_level_too_coarse` | no level the pack carries resolves both the target and the reference (§7.1.1) |
| `weights_band_straddled` | the target changes inside a stored band |
| `weights_horizon_beyond_column` | the read lasts longer than the record's band edges cover |
| `weights_variance_exceeds_budget` | the predicted variance factor `V` of the read exceeds the caller's budget |
| `weights_budget_beyond_validated_range` | the caller's budget exceeds 10, the largest at which the predictor is validated |
| `weights_tail_too_heavy` | the generalized-Pareto shape `k̂` of the read's largest weights exceeds `min(1 − 1/log10 S, 0.7)` for its `S` weights |
| `weights_tail_sample_too_small` | the read holds fewer than 10 weights: it has no tail diagnostic |
| `weights_walker_off_grid` | a per-voxel read: a walker started in no voxel of the grid |
| `weights_voxel_without_walkers` | a per-voxel read: a voxel holds no walker |
| `weights_voxel_too_few_walkers` | a per-voxel read: a voxel, or a start pool of a voxel, holds one walker |
| `finish_target_changes_in_block` | a finish (below): a target changes in time over the bands read |
| `finish_targets_at_different_levels` | a finish (below): the targets asked for together are served by different levels |

A regular weighted read checks stored path integrity first. A granted
crossing impossible under every design gives `weights_reference_path_impossible`,
even when every rung is zero. When the stored paths are possible, a
positive target with an entirely zero reference gives
`weights_reference_impermeable`. This check completes after walker
batches have been processed and their workers joined. The variance
predictor, when evaluated, gives `weights_reference_zero_for_ratio` for a
zero denominator. It does not substitute a finite ratio. In the numerical
plan, an unsupported requested variance budget outranks predicted variance,
which in turn outranks `weights_all_weights_zero`.

A served read carries a flag where its mean weight differs from 1 by more than 4 of its own standard errors, where `k̂` exceeds 0.5, where the largest weights are equal (no tail is fitted), where `β` is fitted in sample, and where its truncation or rounding bound exceeds its share. The variance factor `V` is predicted from the read's own trial modes, not from the sample's second moment, which under-reads an unsampled tail; the predictor is the reference implementation's. Numerical refusals based on variance, truncation or rounding bounds can differ across implementations that use different estimators of those terms. A per-voxel read in which any voxel is refused is refused as a whole, naming every refused voxel. When several numerical refusal names apply to different voxels, use the lexicographically first name as the leading diagnostic.

**One pass for many targets.** Where a target is constant in time over the bands a read reaches, the sums of a walker's rows per (walker, object) -- the crossings, the modes and the rows' count -- are target-free, and the log weight of every target is `Q(target) − L`, `L = logsumexp_d (log s_d + G_d)` target-free: a reader MAY form them so (the **finish**), and its weights equal the row read's to floating-point rounding. It is refused (`finish_target_changes_in_block`) where a target changes in time over the bands read, and targets that different levels serve are not finished together (`finish_targets_at_different_levels`).

**Not served.** A time-switched (epoch) reference design (`weights_epoch_design_not_read`) and magnetisation transfer with a time-varying permeability (`weights_mt_time_varying_not_read` on a weighted signal request for a C4 pack if any row of the submitted band table differs from its first row). A weighted read MUST use the walked time and length scales. A replayer MUST report `weights_similarity_view_not_read` if a request combines a target permeability with a diffusivity or permeability for a similarity view (§6.8), or if the pack is already a time or length view, recorded by `provenance.diffusivity_scaled` or `provenance.length_scaled` (§10). The refusal applies to file, HTTP range, columnar object and per-voxel weighted reads. See §7.1.7 for its precedence.

---

## 7. Capability tiers

A producer that models only part of the physics still emits a **fully interoperable** pack; it simply declares fewer tiers. Tiers are **independent** — a pack MAY declare Field without Relaxation.

Tiers are named **`C0`–`C5`** (for *capability*) — deliberately not `T#`, which would collide with the relaxation times `T1`/`T2`. Metadata flags use **explicit, self-describing names** (§10).

| Tier | Required channels (beyond `positions`) | Replay unlocked | Metadata flag(s) |
|---|---|---|---|
| **C0 Gradient** | *(none)* | §6.1 — any `G(t)`, b-tensor, EAP | `gradient: true` (always) |
| **C1 Bulk relaxation** | `compartment` (the `comp` column) | §6.2 — any `T2`/`T1`, given per pool at replay | `bulk_relaxation: true` |
| **C2 Surface** | `boundary_local_time` | §6.3 — any surface relaxivity | `surface_relaxivity: true` |
| **C3 Field** | `susc_field_basis` (stored as `susc_path_dct` modes; + `delta_chi_a`, `field_grid`, `field_read_interval`) | §6.4 / §6.4.1 — any `B0`, susceptibility, orientation | `field: true` |
| **C4 Magnetization transfer** | C1 `bound` occupancy column (emergent) **or** parametric `mt{}` pool (§6.5.1) | §6.5 / §6.5.1 — magnetization transfer | `magnetization_transfer: true` |
| **C5 Trial record** | the trial record `permeability_weights` (§7.1: `wcol_*` streams, `wref_rungs_d*` tables, the header in `compression.channels.permeability_weights` for files or `weights.json` for objects) | §6.9 — a weighted read at any permeability inside the declared range (§7.1.6) | `permeability_weights: true` |

The declared tier set lives in `replay_envelope` (§10). A replayer asked for a knob outside the declared tiers MUST refuse with a clear "capability not present" error, **not** silently return an approximate result (§11, §13).

Outside C5, this reader ignores a tier flagged `false` even when its channel is stored. Readers SHOULD report the disagreement between the flag and the stored channel. C5 has its own declaration agreement rule (§7.1).

*On membrane permeability.* Permeability changes the **trajectory** (a crossing is a per-event random draw), so it is not a replay knob of the plain replay. **A pack without a trial record** is walked at one permeability, and the only other permeabilities the same walk serves are the pairs `(a D, a kappa)` of the time view and `(s^2 D, s kappa)` of the space view (§6.8), which keep the realised crossing probability per encounter; any other value requires a new walk. **A pack with a trial record** (C5) serves, in addition, any permeability inside its declared range (§7.1.6) as a weighted read of the same paths (§6.9): the trajectories are not changed, each walker's path is re-weighted by the likelihood of its recorded trials at the target. Its paths are a sample of the reference the trial record states, and its certificate covers the declared range only. The C5 flag `permeability_weights` is the envelope's only permeability flag; the fixed value a walk without a trial record used SHOULD be recorded under `provenance` and in the embedded substrate specification.

### 7.1 The trial record (C5)

The trial record is the per-walker record of the walk's membrane trials, stored as the channel `permeability_weights`. A single-file pack states it twice, and both MUST agree: the tier flag `replay_envelope.permeability_weights: true` and the channel block `compression.channels.permeability_weights`; a flag without the block, a block without the flag, a block that lacks a field, a method or codec other than the ones below, fields out of the order a chunk holds them in, a tensor of a level and segment the header names that is missing, or a `wcol_` or `wref_rungs_d` tensor the block does not name, is refused by name (`weights_column_inconsistent`). A pack whose flag is `false` or absent and that carries no such block and no such tensor has no trial record. The record is never one of the pack's walker-leading path arrays: its tensors are byte streams.

The **channel block** is `{method, codec, header, fields, bits, bytes}`: `method` `"weight_column"`, `codec` `"bitshuffle-zlib"` (the registry's codec, CODEC_REGISTRY.md, *Container option: `codec`*), `header` the stored header (§7.1.3), `fields` per level the ordered list of its fields (§7.1.2), `bits` per level and segment one lane per field (8, 16 or 32), and `bytes` per level and segment the length of its stream.

#### 7.1.1 Cells, bands, segments and levels

Time is cut into **bands** by `band_edges`, strictly increasing step indices (a step is `step_s` seconds), band `b` the steps `[band_edges[b], band_edges[b + 1])`; consecutive bands are grouped into **segments** of `bands_per_segment` bands, `n_segments = ⌈n_bands / bands_per_segment⌉`. A **cell** is an (object, band) pair; per walker, the record holds for every cell in which the walker had at least one trial its crossings granted `ng` and its `M = n_modes` trial modes (§6.9). The record stores each segment at up to four **levels**, each holding the sums of the cells over what it does not resolve:

| level | one row per | resolves | serves |
|---|---|---|---|
| `walker` | walker (objects and bands of the segment summed) | neither | a target uniform over objects and constant over each segment |
| `object` | (walker, object met) | objects | a target per object, constant over each segment |
| `band` | (walker, band with a trial) | bands | a target uniform over objects, any schedule over bands |
| `cell` | (walker, object met, band with a trial) | both | any target table |

The `walker` level is REQUIRED (it carries the trial counts); the others are OPTIONAL. An empty `levels` object is missing `levels.walker` (`weights_header_field_missing`). A non-object `levels` is invalid (`weights_header_field_invalid`). A read takes the first stored level in `walker`, `object`, `band`, `cell` order that resolves both its target and its reference (a design whose rungs differ between objects, or that draws a rung per object, needs an object-resolving level); a target that changes inside what a level's row sums is refused for that level (`weights_level_too_coarse`), and a read refuses where no level serves.

For a positive read duration `t` in seconds, the reference reader reaches
`ceil(t / step_s - 10^-9)` steps, using binary64 division and
subtraction. Refuse when this exceeds the final edge. Only bands whose
start precedes the requested step count are reached; if the first
edge is positive, no recorded band covers the steps before it. Decode
whole segments containing reached bands. The submitted target table
defines every band in those segments, including the remainder of the
last partial band and later bands before the segment ends. The stored
likelihood then uses the complete segment while the signal integrals
stop at the echo.

#### 7.1.2 Streams, chunks and rounding

**Rounding.** A level states per mode its rounding step `steps[j]` (`M` positive numbers) and `M − 1` predictor coefficients `rho`. Each mode is stored as the integer `q_j = ⌊S_j / step_j + ξ⌋`, `ξ` uniform on `[0, 1)` and independent of everything else (stochastic rounding: `E[q_j step_j | S] = S_j` exactly), and decoded as `S_j = q_j · step_j`. The field `q1` holds `q_0`; for `m ≥ 1` the field `q{m+1}` holds the residual `q_m − ⌊rho[m − 1] · q_0 · step_0 / step_m + 1/2⌋`. A producer whose integer does not fit its lane refuses the write (`weights_codec_lane_overflow`).

**Fields.** Per level, the fields in the order a chunk holds them:

| level | fields |
|---|---|
| `walker` | `ng`, `q1` … `qM` |
| `object` | `count`, `obj`, `ng`, `q1` … `qM` |
| `band` | `count`, `band`, `ng`, `q1` … `qM` |
| `cell` | `count`, `obj`, `mask`, `ng`, `q1` … `qM` |

`count` has one entry per walker: its rows (`object`, `band`) or its object groups (`cell`) in the segment. `obj` is the object index, `band` the band's index within its segment, `mask` a group's bands with a trial (bit `b`, least significant first, for band `b` of the segment). At the `walker` level each field has one entry per walker; at `object` and `band` one per row; at `cell`, `obj` and `mask` one per group and `ng`, `q…` one per set bit of the group's mask, groups in order, bits in increasing order. A walker with no trial in a segment has `count = 0` and no row.

**Tensors.** Per (level, segment `s`), the pack holds:

- `wcol_<level>_s<s:03d>` (uint8): the level's fields **chunk-major**. Walkers are cut into **walker chunks** of `chunk_walkers`, chunk `c` the walkers `[c · cw, min((c + 1) · cw, N_w))`; piece `(c, f)` -- field `f`'s entries of chunk `c` -- is one chunk of the registry's `bitshuffle-zlib` codec holding those entries as signed integers of the field's lane `bits[level][s][f]`. A piece with no entry (a segment the walk did not reach, a chunk with no row) has no byte.
- `wcol_<level>_s<s:03d>_chunks` (int64, `n_chunks · F + 1` entries, `F` the level's field count): the byte offset of piece `(c, f)` at entry `c · F + f`; the first entry is 0, the entries do not decrease, and the last is the stream's length, `bytes[level][s]`.
- for the `walker` level only, `wcol_walker_s<s:03d>_trials` (uint32, `(N_w,)`): each walker's count of trials in segment `s`. A read of the trial counts through a segment the pack does not carry is refused (`weights_trials_absent`), and so is a count tensor not of shape `(N_w,)` (`weights_trials_shape`).

The pack holds each distinct rung table of its designs once, as the float64 tensor `wref_rungs_d<i>` (little-endian, C order, shape `[K, n_objects]`), `i` the table's place among the designs' distinct `rungs_sha256` in the order of their first design. A design whose table the pack does not carry is refused (`weights_rung_table_missing`), and so is a tensor that is not float64, not of the stated shape, or whose SHA-256 is not the stated digest (`weights_rung_table_mismatch`). A stream whose piece holds bytes for a chunk without an entry, or states a lane other than 8, 16 or 32, is refused (`weights_codec_stream_mismatch`).

**C5 byte profile.** Each field piece is a separate zlib stream. For a piece with
`n > 0` entries and lane width `L` (8, 16 or 32), the decoded values are signed
integers in `[-2^(L-1), 2^(L-1)-1]`. Map signed `q` to unsigned `2*q` for
`q >= 0`, or `-2*q-1` otherwise. Pad the unsigned sequence with zeroes to a
multiple of 4096 entries. Within each 4096-entry block emit planes in order
from bit 0 to bit `L-1`. Each plane is 512 bytes, with entry `8*i+j` in
bit `j` of byte `i` (bit 0 least significant). Concatenate the planes in
block order before deflating. The reader inflates exactly
`L * 512 * ceil(n/4096)` bytes, reverses the transpose, drops the padding,
and maps unsigned `u` to `u//2` for even `u` or `-1-u//2` for odd `u`.
The lane applies to the field, including the 32 planes of a 32-bit lane.
`chunk_walkers` is a positive walker count and need not be a power of two.
The 4096-entry padding is internal to each field piece.

Piece cardinality follows the field table. For a walker chunk with walkers
and zero trials, `walker` still has one zero entry per walker in each field.
At a sparse level its `count` piece still has one zero per walker, and its
remaining fields have no entries. A zero-entry piece is represented by equal
adjacent offsets and occupies zero bytes. The field's declared lane is still
validated. Offsets and trial counts are unpadded vectors of little-endian
signed 64-bit and unsigned 32-bit integers, respectively.

For encoding and decoding the predictor, form `rho[m-1] * step[0]` and divide that result by
`step[m]` before multiplying by `q1`. Then add `0.5` and take the floor.
Each of these arithmetic operations rounds to binary64, separately. Add
the predictor back to the stored residual as an integer before multiplying
by the mode step.

#### 7.1.3 The stored header

The header is self-describing: a read needs it and nothing beside it. Every field is REQUIRED (but `rung_rule` below 64 bits), no other key is allowed, and no field is ever completed from a default; a header that lacks one is refused naming it (`weights_header_field_missing`), and one that holds a key the format does not have or a value that cannot be what it states is refused naming the first such field (`weights_header_field_invalid`).

| field | type | meaning |
|---|---|---|
| `n_walkers` | integer ≥ 1 | the record's walkers, the pack's `N_w` |
| `n_objects` | integer ≥ 1 | the objects whose membranes the walk met; an object index is `0 … n_objects − 1` |
| `band_edges` | strictly increasing nonnegative integers, at least 2 | the bands' edges in steps |
| `bands_per_segment` | integer ≥ 1 | bands per segment |
| `n_segments` | integer ≥ 1 | `⌈(len(band_edges) − 1) / bands_per_segment⌉` |
| `n_modes` | integer ≥ 1 | `M`, the trial modes per cell |
| `u_max` | number > 0 | the bound of the unit overshoot `u` |
| `length_m` | number > 0 | `ℓ`, the unit of `u` in metres (`κ* = κ ℓ / D`) |
| `step_s` | number > 0 | the seconds one step of `band_edges` is |
| `chunk_walkers` | integer ≥ 1 | the walkers of a walker chunk |
| `coin_bits` | integer, 32 … 64 | the producer's declaration of the bits of its trial draw (checked for form, not read) |
| `rung_rule` | string; REQUIRED when `coin_bits` is 64, OPTIONAL otherwise | the name of the rule by which the producer formed the numbers of the rung table `R` (not which rung a walker is given: §7.1.4). `"rung_float64_kappa_over_D_x_radius_x_factor/1"` at 64 bits, `"rung_float32_kappa_factor_x_length_over_D/1"` at 32; any other pair is refused (`weights_header_field_invalid`). A read takes the stored table and never forms it again |
| `p_rel_error` | number in `(0, 1)` | the producer's declared relative error of its trial probability (checked for form, not read) |
| `bounce_budget` | integer ≥ 1 | the producer's declared reflections per step (checked for form, not read) |
| `stochastic_rounding` | `{seed}`, `seed` an integer ≥ 0 | the seed of the rounding's `ξ` |
| `levels` | object over `walker`, `object`, `band`, `cell`; `walker` REQUIRED | per level `{steps, rho}`: `steps` `M` positive numbers, `rho` `M − 1` numbers (§7.1.2) |
| `sealed_objects` | distinct integers in `[0, n_objects)` | objects the walk held impermeable: every rung is 0 on them |
| `reference` | `{designs}`, a non-empty list | the reference the walkers were walked at (§7.1.4) |

A design is `{walkers, kind, rungs_shape, rungs_sha256, fractions}` with OPTIONAL `seed` and `rule`, and no other key:

| field | type | meaning |
|---|---|---|
| `walkers` | `[start, stop)`, integers | the walkers the design drew; the designs tile `[0, n_walkers)` in order |
| `kind` | `"walker"` or `"walker_object"` | one rung per walker, or one per (walker, object); `"walker"` when `K = 1` |
| `rungs_shape` | `[K, n_objects]`, `K ≥ 1` | the shape of the rung table `R` (in `κ*`, finite, non-negative, 0 on the sealed objects) |
| `rungs_sha256` | 64 lowercase hex digits | SHA-256 of the table's float64 little-endian bytes in C order; one digest is never stated with two shapes |
| `fractions` | `K` positive numbers summing to 1 (to `1e-9`) | the probability of each rung |
| `seed` | integer ≥ 0 | the seed of the rung rule; REQUIRED when `K > 1`, absent when `K = 1` |
| `rule` | object | REQUIRED for `"walker_object"`: exactly `{name: "object_nodes/1", index_first, thresholds}`; OPTIONAL and not read for `"walker"` |

The epoch recognition and refusal rule is in §7.1.7.

#### 7.1.4 The reference designs and the rung rule

A one-rung design always selects rung 0. For a multi-rung design, each walker was walked at a rung of its table: the whole walker at one rung (`"walker"`), or each (walker, object) at its own (`"walker_object"`). Which rung is a pure function of the header and of integers, nothing stored per walker: with `mix` the finaliser of SplitMix64 (`z ^= z >> 30; z *= 0xBF58476D1CE4E5B9; z ^= z >> 27; z *= 0x94D049BB133111EB; z ^= z >> 31`, all arithmetic mod `2^64`) and `G = 0x9E3779B97F4A7C15`,

```
z = mix(seed);   z = mix(z + G · (w + 1));   [ z = mix(z + G · (o + 1)) for a rung per object ];   u = (z >> 11) · 2^−53 ,
rung = the first k with u < Σ_{k' ≤ k} f_{k'}   (the last cumulative sum taken as above 1).
```

For `"walker"`, `w` is the walker's index in the record. For `"walker_object"`, `w` is `rule.index_first + (walker − walkers[0])`, with nonnegative integer `rule.index_first`, `o` the object, and `rule.thresholds` are `K − 1` strictly increasing integers `τ_j` in `(0, 2^53)`, and the design's `fractions` MUST be exactly the masses they realise, `f_j = (τ_j − τ_{j−1}) · 2^−53` (`τ_{−1} = 0`, `τ_{K−1} = 2^53`), bit for bit after parsing the fractions as binary64. A prefix keeps the original indices used to draw the walk and computes read mixture shares from the design counts inside the prefix. A weighted read does not need the rule: its weight is a function of the densities and shares alone (§6.9).

#### 7.1.5 The walker prefix

The first `n` walkers of a record are the bytes `[0, table[⌈n / cw⌉ · F])` of each stream, one range, read with the designs cut to them (a design starting at or after `n` dropped, the last kept one ending at `n`). A read on a prefix of fewer than `N_w` walkers is a fair sample of the walk only if the walkers are stored in random order, which the pack declares as `compression.precision_tiers.walkers_shuffled: true`; a prefix of a pack that does not declare it is refused (`weights_prefix_not_fair`). The producer MUST keep path and trial rows paired to the same walker in the same order. The reader MUST refuse a record of another walker count (`weights_column_inconsistent`). Readers SHOULD authenticate source walker identity even when the counts match.

#### 7.1.6 The declared range

A pack's **declared range** is not a field of its own: it is derived from the stored rung tables. Per object `o`, it is the closed interval

```
[ κ*_lo(o), κ*_hi(o) ] = [ min_{d, k} R_d[k, o],  max_{d, k} R_d[k, o] ]       (in κ*;  κ = κ* · D / ℓ in m/s),
```

the hull of every design's rungs at that object, both endpoints included; on a sealed object it is `{0}`. A target is inside the range when, for every object and every band the read reaches, its value lies in that object's interval. The pack's certificate (§11) covers the declared range. A replayer
SHOULD refuse a target outside the declared range. A served weighted
signal read MUST flag `weights_target_outside_declared_range` on its
estimate plans and label those estimates uncertified. This guard covers
the bands reached by the request. Replayers SHOULD extend the advisory
to bands in the last decoded segment beyond the requested duration and
to low-level weights and FINISH outputs.

#### 7.1.7 Refusals of the trial record

The reader applies this refusal order:

1. **Admission (fidelity)** of the pack (§11.2).
2. **Declared tiers.** Check C5 declaration agreement, then refuse similarity views (`weights_similarity_view_not_read`) before inspecting the stored trial header or checking magnetisation transfer with a time-varying target.
3. **Declared range** for the requested acquisition and trial horizon. A weighted signal within the time horizon but outside the rung hull follows §7.1.6.
4. **Shapes and limits** of the request and its descriptors, including required header fields, counts and codec lanes.
5. **Data integrity**, including table digests, decoded streams and the density of stored paths.

Opening a pack has no acquisition request. After fidelity admission,
plain file and range opens check C5 flag and channel block agreement,
including the presence or absence of C5 tensor names as a group. A true
flag requires an object block and at least one reserved C5 tensor. An
absent or false flag requires the block and every reserved C5 tensor to be
absent. An explicit `null` flag or block is malformed. Validation of the
stored C5 header, the exact tensor inventory, counts and payloads belongs
to the weighted route. A plain columnar open checks the flag and
`weights.json` presence and, for C5, requires `certificate.json` to exist.

On a weighted file or range read, validate the stored header needed to
interpret the trial horizon, then check the horizon before acquisition
planning (including explicit `K` and `modes`) and before fetching or
authenticating the rung tables. A bad rung digest is a data integrity
failure. File and range access to the weight column without a signal
request validates and authenticates its rungs without a horizon check.

On a columnar C5 open, check the C5 declaration, parse `weights.json`
and validate its format, method, codec and stored header before checking
certificate presence. Check index and block descriptors, including trial
count shape, before authenticating the rung payloads. Rungs are required
inputs to this open. The certificate body, path tensors, trial counts,
chunk tables and encoded walker streams are fetched only if needed.

In the stored header, first locate `reference.designs`. If the enclosing
objects or the design list cannot be read, report their missing or invalid
field. If the list can be read, scan its object entries in list order for
the case-sensitive substring `epoch` in `kind` or any design key.
For a malformed nonstring `kind`, inspect its text representation for
the marker. A recognized epoch takes precedence over other malformed header
fields and a missing certificate. For the remaining stored-header checks,
inspect the rung shapes and digest spellings in design order, then check
the general header and its nested records. Within a record report required
keys missing at that check before unexpected keys. An absent or incomplete
`walker_object` rule is an invalid `rule`. For simultaneous invalid values
within this structural stage, the specific field reported can vary by
implementation.

The reader MUST report these refusal names:

| refusal | condition |
|---|---|
| `weights_column_inconsistent` | the flag, the channel block and the tensors disagree, the block lacks a field or names another method or codec, a chunk table is not the table of its stream, or the record is not of the pack's walkers (§7.1, §7.1.2, §7.1.5) |
| `weights_similarity_view_not_read` | a weighted request also specifies a diffusivity or permeability for a similarity view, or the pack already carries a time or length view (§6.8, §6.9) |
| `weights_header_field_missing` | the header lacks a field, a level lacks `steps` or `rho`, a design lacks a field or `seed` where `K > 1`, or the `walker` level is absent (named) |
| `weights_header_field_invalid` | a header field holds a value it cannot hold, or the header holds a key the format does not have (the first such field, named) |
| `weights_epoch_design_not_read` | a design is a time-switched (epoch) reference |
| `weights_rung_table_missing` | a design states a rung table the pack does not carry |
| `weights_rung_table_mismatch` | a rung table tensor is not float64, not of the stated shape, or not of the stated SHA-256 |
| `weights_codec_stream_mismatch` | a piece holds bytes for a chunk without an entry, or a stream states a lane other than 8, 16 or 32 |
| `weights_codec_lane_overflow` | (producer) an integer does not fit the lane: the write is refused |
| `weights_trials_absent` | requested trial counts are absent, or the columnar walker-level segment lacks a trial-count descriptor |
| `weights_trials_shape` | a trial-count array or descriptor differs from the one-dimensional uint32 row shape |
| `weights_prefix_not_fair` | a read on a walker prefix of a pack that does not declare `walkers_shuffled: true` |

---

## 8. Generator invariants (what a producer MUST guarantee)

A pack is only replayable if the producer respected the model. A conformant producer:

### 8.1 Determinism
MUST record the `seed` and produce byte-reproducible trajectories from `(geometry, D, seed)` on a fixed implementation. The seed is metadata, not a knob.

### 8.2 Continuous positions
MUST store **unwrapped** lab-frame positions. If the walk used a periodic cell, the producer MUST unwrap before storing (undo per-step jumps `> L/2` on periodic axes; leave non-periodic axes untouched), so that the gradient phase in §6.1 is correct. Storing wrapped positions is a conformance failure: each wrap injects a spurious `q·L` phase.

### 8.3 TE-prefix consistency
MUST ensure that any leading prefix of the walk is itself a converged walk to that shorter time (§3). Producers MUST NOT reorder walkers between a channel and `positions`.

### 8.4 No sequence assumption
A producer MUST NOT bake any pulse-sequence choice into the pack. The acquisition (gradients and RF) is applied at replay (§6.6); the producer's obligation is only to store the trajectory (and any tier channels) over the full walk to `T_max`. In particular there is no "refocusing time" a producer must record — refocusing is a property of the replayed sequence, not of the walk. (A producer that chooses a capability-narrowing codec does declare a refocusing-pulse *density* it can serve — `replay_envelope.acquisition.max_refocusing_pulses`, §9.4 rule 5. That is a limit of the chosen **storage**, not a sequence assumption baked into the walk: the walk carries none.)

### 8.5 Compartment convention
MUST use id `0` for the extra-cellular/free pool. Every other id MUST be defined: by the pool of that id in the embedded `substrate` specification (§10, SUBSTRATE.md), or, for a pack without one, in `provenance`. A producer MUST NOT store a tissue value -- `T2`, `T1`, surface relaxivity, susceptibility, bound-pool relaxation -- as a pack property: those are replay knobs (§2), and the place for their nominal values is the substrate specification. A replayer's default MAY be the **nominal replay** -- the specification's declared values, its `nominal_field_T` as `B0` -- so that a published pack reproduces its paper by firing a pulse at it; every value stays a knob the caller overrides, and a pack without a specification replays the gradient alone.

### 8.6 Units and frame
MUST honor §4 exactly. A producer using non-SI internal units MUST convert on write.

### 8.7 Honest envelope
MUST declare a `replay_envelope` it can defend, and MUST attach a `fidelity` self-report whose battery exercises **every declared tier** (§9.4, §11). A producer MUST NOT declare a tier whose channel it did not actually populate.

### 8.8 Equilibrium start for magnetization-transfer packs
A pack carrying the C1 `bound` occupancy column MUST begin from the **bound-pool equilibrium**. A Monte-Carlo binding walk started from an arbitrary state (e.g. all spins free) shows a transient while the bound fraction relaxes to its steady state `f_b = k_f/(k_f + k_r)`; that transient does not represent a fully-relaxed sample and must not appear in a replay. The producer MUST therefore **equilibrate** the binding dynamics and **discard** that preamble, storing the walk from `t=0 =` the equilibrated state (the `bound` column accordingly starts at equilibrium). Replayers assume `t=0` is equilibrium (§6.5). The producer SHOULD verify the occupancy has reached steady state before saving.

The requirement attaches to the **column, not to the tier flag** — the column's presence is itself the assertion, and a consumer needs no C4 declaration to depend on it. The reason is that bound occupancy biases the *scalar* replay on its own: a spin bound for part of a save carries the bound pool's short `T2_b` for that fraction under the ordinary C1 occupancy weighting `R(t) = Σ_c f_c(t) R_c` (§5.3), with no RF and no `M_z` reservoir involved. A replayer using only bulk relaxation therefore reads the column too, so anchoring the guarantee to the magnetization-transfer tier would leave that consumer relying on a promise nobody had made. No other channel has an initial-condition requirement: the transient is a property of the binding kinetics, not of the walk.

### 8.9 Reproducibility of generated substrates
A substrate from a **stochastic generator that is not deterministically reproducible from its configuration** (e.g. a mesher seeded from wall-clock time or process id) cannot be recovered from the config alone. For such substrates the producer SHOULD **archive the exact geometry used for the walk** — as a hashed sidecar — and reference it in `provenance.substrate.ref` (§10). This is needed not only so the substrate is reproducible and inspectable, but because the additive operations of §3 — **resuming/extending the walk in time** and **adding walker shards** — both *re-walk the same geometry*; without an archived geometry they become impossible once the generator's working directory is gone. The geometry *format* is out of scope for the container (§1), but for interoperability the archive SHOULD use an **open, widely-readable geometry format** (e.g. PLY/OBJ/STL for meshes; NIfTI for label volumes) rather than a producer-specific binary, so any consumer — in any language — can read it. Compression is orthogonal: a plain `xz`/`gzip`/`zstd` wrapper keeps it a one-line decompress; a container SHOULD state which. A substrate that *is* bit-reproducible from its config (config + version + seed) MAY instead reference that recipe.

*Reference implementation.* dmipy-sim exposes this as `equilibrate_binding = 'auto' | 'burnin' | 'fast' | 'off'`: `'burnin'` (the `'auto'` default when MT is on) runs an **adaptive RF-off burn-in in ~dwell-sized chunks until the ensemble occupancy plateaus** (geometry-agnostic, with a convergence flag); `'fast'` seeds the equilibrium occupancy analytically from a known `S/V` when that is position-invariant; `'off'` keeps the all-free start. A producer MAY use any method that satisfies the equilibrium-start requirement above.

---

## 9. Representation and storage (orthogonal to meaning)

**A channel's *meaning* is its decoded function (§5); how it is stored is orthogonal to that meaning.** A pack stores every channel of a running integral as bands on the one basis of §9.5, the occupancy as exact events in time, and nothing as samples on a grid. Two storage choices remain, and neither changes what a pack *means* -- only its size and its replay *cost*:

- the **representation** of `positions` -- the bands (§9.1);
- a per-channel **storage codec** -- the encoding of a channel's tensors (§9.3, §9.4).

Both are declared in metadata `compression`, both MUST decode to the §5 contract, and the concrete methods with their exact stored-key layouts live in the separately versioned [`CODEC_REGISTRY.md`](CODEC_REGISTRY.md), so they evolve without touching this frozen core.

### 9.1 Representation of positions — bands

Positions are stored as the start and displacement and `K` bands of the bridge residual on a linear basis, `r = M·c + μ` (a shared basis `M`, per-walker coefficients `c`, §9.5). Because the gradient phase (§6.1) and the separable relaxation/surface log-weights (§6.2–6.3) are **linear** in position, replay is a projection onto `K` coefficients instead of an integral along the path, evaluated without ever reconstructing the trajectory (§6 preamble; mechanics in the registry). The nonlinear operation -- Bloch/MT (§6.5) -- evaluates the function at instants first (§9.5.4).

### 9.2 Exactness and its domain

A pack's exactness has a **domain**:

- the endpoints are exact at every `K` (§9.5.3);
- a pack is exact for any `G(t)` whose induced phase lies in the **span** of its `K` modes;
- there is no full-rank pack, since a diffusing path has bands at every `k`; outside its span the error is bounded and MUST be certified by `fidelity` (§9.4, §9.5.5).

So a pack trades exactness outside its span for size and replay speed, and declares that trade in `fidelity`.

### 9.3 Storage codecs

The channels other than `positions` each use a **storage form** matched to their structure, with the stored keys defined in the registry: the occupancy columns as a static label or an event list (§9.5.7); the contact `B(t)` as bands, as positions; the field as `K` temporal modes. These are pure storage: they decode to the §5 contract and do not change replay cost.

A storage codec MAY offer more than one **container** for the same coefficients -- for the bridge form, the float32 tensor per axis or an integer band container with a per-band scale (registry 0.6). A container is a choice of bytes, not of meaning: the decoded channel and every replay contraction are the same to the container's quantisation, the pack's fidelity certificate (§10) is computed through the container it is written in, and a reader that meets a container it does not implement MUST refuse the pack rather than read its tensors under another layout. A band range MAY name a `codec` for its bytes (`"bitshuffle-zlib"`, registry, *Container option: `codec`*): the decoded integers are the fixed-width container's, and an unimplemented codec is refused by name.

### 9.4 Interface rules

A conformant representation or codec MUST satisfy six rules:

1. **Declared.** The codec is named (with any parameters) in metadata `compression`, e.g. `{"method": "bridge_dst", "K": 256, "walker_preserving": true}`. A replayer that does not recognize the `method` MUST refuse (never guess). Recognized method names and their stored tensor keys are defined in the registry.
2. **Decodes to the contract.** Decoding MUST yield the channel of §5 (type/units, read at an instant). Channel *presence* for tiers (§7) and conformance (§13) is satisfied by the registry-defined stored keys of its codec.
3. **Bands are the baseline.** `bridge_dst` is the codec of `positions` and every replayer MUST support it. A channel has no raw form: a pack is bands (§9.5).
4. **Every pack is self-certified.** A pack is band-limited and accumulated in blocks, so it MUST include a `fidelity` object reporting the maximum replay error over a declared **acquisition battery**, measured against a reference replay of the same acquisition (a per-step accumulation of the same walk, or the forward engine's signal) and against the **split-half Monte-Carlo noise floor** (the ensemble split into two *random* halves -- random because walkers are typically seeded in compartment order). The convention: "lossless to the noise floor" means `err_max ≤ tol · floor_max` (reference `tol = 2`). The battery MUST exercise **every tier the pack declares** -- in particular the *nonlinear* Field (C3) and magnetization-transfer (C4) operations: a truncated linear representation's error on those is generally **larger than, and uncorrelated with,** its error on the gradient phase (§9.2), so a gradient-only battery does not certify them. The certificate's terms are `fidelity.terms` (§9.5.5).
5. **Capability-narrowing ⇒ declared in the envelope, not in `fidelity`.** Most of a pack's storage costs only accuracy, and rule 4 is the whole story. A truncated representation of a channel that replay consumes **non-linearly** can instead cost *reach* -- leaving some requests unservable at any accuracy -- and `fidelity` cannot express that: an `err_max` measured over a battery that never leaves the retained span reports a small number for a request the pack cannot serve at all. Such a codec MUST declare the resulting limit in `replay_envelope` (§11) as well as its `fidelity`. The registered case is the per-walker Field basis stored as `K` temporal modes, which bounds the servable gate bandwidth rather than the field accuracy (§6.4.1) and declares `replay_envelope.acquisition.max_refocusing_pulses`.
6. **A temporal band is a frequency.** A codec that stores a channel as `K` temporal modes over the walk's `T_max` resolves that channel up to `K / (2 · T_max)` hertz, and it is that frequency -- not the count `K`, whose meaning changes with every walk length -- that a scanner envelope is compared against and that a prefix (§3) preserves. A pack SHOULD record it as `compression.temporal_bandwidth_hz = K / (2 · T_max)` (§10) -- a reader derives the same number from `K` and `T_max` when it is absent -- and a bank SHOULD request a pack by bands per second. For windowed storage use that window's `T` and band count in the same formula. The reference envelope planner requests `max(2, ceil(2 f T - 10^-9))` bands for a requested frequency `f`; the two-band minimum is its planning rule and does not change the stored frequency. The frequency is the codec's **reach**: a gradient waveform whose spectrum lies below it is inside the retained span. It is not the accuracy for a given waveform -- that is the product of the waveform's out-of-band spectrum with the channel's residual (the walk's own spectrum falls only as `1/m` in mode index), and remains the business of the `fidelity` certificate (rule 4) and of a consumer's per-waveform check.

   **Inherited certification.** Packs that are blocks of one *fill* -- the same substrate, walk parameters, block `(h, m)`, codec and containers, differing only in the walkers they hold -- MAY inherit the battery measurement instead of repeating it: one or more **certifying** packs of the fill carry the measured `fidelity` (`certified: "measured"`); every other pack carries `certified: "inherited"` and `inherited_from {id, err_max, floor_max}` naming a certifying pack, reports that pack's `err_max` (whole and per family and per tier), and reads its **own** split-half `floor_max` -- and, when partitioned, its own per-voxel floors -- over the same battery in the coded domain (the phases from the stored coefficients, no path decoded). A pack whose codec parameters differ from the pack it cites is non-conformant; a pack that inherited a certificate cannot certify another; a bank MAY re-measure any pack.

   **Container quantisation of a merged pack.** A pack whose per-pack scale tables hold one slab per block (the shards of a merge each contribute theirs) decodes each walker's coefficients with its own block's steps. The field container's quantisation term (`err_quantisation_field`) is therefore a property of a block: a block's own term is computed from that block's steps alone, at the pack's stated `B0` and `chi`, and a read's charge is the maximum of the own terms over the blocks the read uses. The elementwise widest step over blocks is not a block's term and MUST NOT be charged, and a merge MUST NOT copy one shard's term. A merged pack states the largest own term over all its blocks, and its `err_max` is read with that term.

**Battery parameters.** A standalone pack MAY omit `fidelity.battery`. A shard that inherits its certification MUST include `fidelity.battery`, and every pack a merge combines MUST include it. When present, `fidelity.battery` MUST be an object stating the acquisition set on which `err_max` and `floor_max` were measured, never a string identifier. All seven keys below are REQUIRED inside that object; no missing parameter has an implicit default. Additional keys MAY state tier-specific measurements or extensions, consistent with the unknown-key rule (§14).

| key | type and units | meaning |
|---|---|---|
| `bvals` | nonempty array of nonnegative numbers, s/m² | PGSE/OGSE b-values |
| `dirs` | nonempty array of three-number vectors, dimensionless | gradient directions in stored coordinates; not necessarily normalized |
| `ogse_periods` | array of positive integer counts, dimensionless | OGSE periods; empty if not measured |
| `shortd_b` | nonnegative number, s/m² | short-delta b-value |
| `shortd_deltas_frac` | array of numbers in `(0, 1]`, dimensionless | short-delta pulse durations divided by the certified duration; empty if not measured |
| `delta_frac` | number in `(0, 1]`, dimensionless | PGSE pulse duration `delta` divided by the certified duration |
| `Delta_frac` | number in `(0, 1]`, dimensionless | PGSE pulse separation `Delta` divided by the certified duration |

The certified duration is the storage window's duration for a per-window certificate, otherwise `T_max`. Blocks of one fill MUST state the same battery, including when certification is inherited. A merge MUST refuse a shard with no battery and MUST compare all stated batteries for equality before re-reading the union's floor. Equality compares object members and values (independent of member order), including additional keys; array order matters, and no unit conversion, sorting or approximate numeric comparison is applied. A caller supplying an explicit measurement battery MAY instead re-measure the union under it and MUST state that battery in the resulting certificate.

The `fidelity` object is **codec-agnostic** — it reports the replay error whatever method produced it — so it lives in the **core** metadata (§10) and is read identically by any replayer or bank; only the codec *algorithms* live in the registry. How to read it: `err_max` is the worst-case replay error over the battery, `floor_max` the irreducible MC noise floor for the same ensemble, and `within_2x_floor: true` means the loss sits below `2×` that floor (scientifically negligible).

One structural rule belongs in the core because it constrains tiers, not any particular algorithm:

> **Walker-preserving requirement.** A codec that **resamples walkers** (a *distributional* codec — it stores a coefficient *distribution*, not per-walker coefficients) breaks per-walker channel alignment. Such a pack **MUST NOT** carry any per-walker channel (`compartment`, `boundary_local_time`, `spin_weights`, `susc_field_basis`) and **MUST** declare only the Gradient tier. Per-walker channels REQUIRE a walker-preserving codec.

A channel's storage never changes what a pack *means* — the decoded channel of §5 and the operations of §6 are fixed. For channels replay consumes **linearly** it is a pure *size/speed/quality choice*, and §9.2's span argument bounds the trade. For a channel consumed **non-linearly** — the Field basis (§6.4.1), Bloch/MT (§6.5) — a truncated representation may additionally narrow the *domain of validity*, which is a matter for `replay_envelope` (rule 5), never a silent property of the stored bytes. See [`CODEC_REGISTRY.md`](CODEC_REGISTRY.md) for the registered representation and storage codecs and their stored-key tables.

### 9.5 The one basis

A pack stores every running integral on one basis, the continuous sines of §9.5.3, accumulated by the walk while it runs (§9.5.5). A coefficient means something only against its basis, and there is exactly one.

#### 9.5.1 One basis, and the refusal

Every band-stored channel -- C0 positions, C2 contact and C3 field (§9.5.2) -- is on the sine basis of `[0, T]` (`T = T_max`, or the window duration of a window table, §4.3). No metadata field names the basis, because there is no other.

**Refusal.** A reader MUST refuse a pack that carries `n_t` or `dt_traj` (in `walk_params`, in its window table, or anywhere under `compression`), `compression.basis`, `walk_params.cell_size` (a field grid offered as a field route), the codec `identity`, or any tensor key of the registry's refused list, and MUST name the key it found and give this instruction: *"This pack carries `<key>`, which this revision does not read; re-walk the pack with a conformant producer. A pack is never converted."* A reader MUST NOT decode any tensor of such a pack: a pack on a save grid (`n_t` saves of spacing `dt_traj`, bands on the saves, or positions as raw samples) stores band tensors under the same keys and in the same widths as a pack of this revision, so a coefficient read against the wrong basis is a plausible number and not an error. The metadata schema rejects such a pack, and `examples/conformance_check.py` names the key and gives the instruction.

#### 9.5.2 Running integrals and the stored vector

A band-stored channel stores the coefficients of one **running integral** `I(t)` per axis or component. `I` is the position `r(t)` for C0, the cumulative boundary local time `B(t)` of §6.3 for C2, and `F(t) = ∫₀ᵗ b dt'` for C3, the running integral of the field `b` the walk accumulated at the walker's own position (§9.5.5). The **bridge residual** is

```
u(t) = I(t) − I(0) − (t/T)·[I(T) − I(0)],        u(0) = u(T) = 0,
```

and the stored vector per axis is `[I(0), I(T) − I(0), β_1, …, β_K]`: the start and displacement, then `K` bands of `u`. Add the two stored values to recover the final endpoint.

For a position on x with one zero band, this vector uses a nonzero start
and constant effective gradient. Integrate the linear bridge over the full
duration, using the gradient sign convention of §6.1.

```json
{"pos_x_ends": [3.0, 2.0], "pos_x_b0": [0.0], "duration_s": 2.0, "gradient_T_per_m": 1.0, "phase_over_gamma": 8.0}
```

#### 9.5.3 The sine basis on `[0, T]`

The basis is

```
s_k(t) = sqrt( 2 / T ) · sin( π k t / T ),     k = 1, 2, …     (orthonormal in L²(0, T)),
β_k = ∫₀ᵀ u(t) · s_k(t) dt ,     I(t) = I(0) + (t/T)·[I(T) − I(0)] + Σ_k β_k · s_k(t).
```

A band has the units of `I` times `sqrt(s)`. `K` is a band count only: there is no full rank, since a diffusing path has bands at every `k`, and what a truncation at `K` costs is the business of the certificate (§9.5.5).

*The bands are the projections of the increments.* Let `e_k(t) = sqrt(2/T)·cos(π k t / T)`. For `k ≥ 1`,

```
β_k = (T / (π k)) · ∫₀ᵀ e_k(t) dI(t) = ( sqrt(2 T) / (π k) ) · ∫₀ᵀ cos(π k t / T) dI(t) .
```

By parts, with the antiderivative `−(T/(π k))·e_k` of `s_k`: the boundary term `[u · (−T e_k/(π k))]₀ᵀ` vanishes because `u(0) = u(T) = 0`; what remains is `(T/(π k)) ∫ e_k du`, and `du = dI − ([I(T) − I(0)]/T) dt` with `∫₀ᵀ e_k dt = 0` for `k ≥ 1`, which drops the ramp. For a path that is not of bounded variation the integral against `dI` is defined by this identity (for a diffusing path it is the Wiener integral). The cosine projection of the increments at `k = 0` is the displacement `I(T) − I(0)`, which the second stored entry holds exactly. This identity is what a walk accumulates (§9.5.5).

*The endpoints are exact.* Every `s_k` vanishes at `0` and `T`, so the series returns `I(0)` and `I(T)` at every `K`, and a stored walk is continued from where it ended (§3, additivity in time) to the stored precision of the endpoints.

*One basis for every channel.* For C3 the stored modes are `c_k = ∫₀ᵀ e_k(t)·b(t) dt` (`e_0 = T^{−1/2}`, `k = 0 … K − 1`), that is `∫ e_k dF`, and by the identity above the sine bands of `F`: C0, C2 and C3 are one basis.

*Gradient phase.* §6.1 on a pack reads

```
φ = γ · [ r(0)·M0 + (r(T) − r(0))·M1 + Σ_{k=1}^{K} β_k · Ĝ_k ],     M0 = ∫G dt,   M1 = ∫ (t/T) G dt,   Ĝ_k = ∫ G(t) s_k(t) dt,
```

each integral over the waveform's own pieces in closed form and over the acquisition's own duration (§3, an acquisition ends at its echo), per gradient axis against the matching axis of `β`. Refocusing (`M0 = 0`) and velocity compensation (`M1 = 0`) remove the first two columns exactly.

#### 9.5.4 Evaluating a pack at an instant

A reader needing the channel at a time `t` -- to draw a path, to continue a walk, to cut a prefix inside a window (§3) -- evaluates the basis at `t`:

```
I(t) = I(0) + (t/T)·[I(T) − I(0)] + Σ_{k=1}^{K} β_k · sqrt(2/T) · sin(π k t / T),        0 ≤ t ≤ T.
```

`t` is a time in seconds. There is no index to round it to and no grid it must lie on; the value at `t = 0` and `t = T` is exact, and in between it is the reconstruction at `K` bands. An array on a grid of the reader's choosing is a sampling of this function made by the reader, not the stored channel. The C2 contact of an acquisition ending at `t_e` is `B(t_e) − B(0)` read the same way, and the field gate (§6.6) contracts against the modes `c_k` of §9.5.3 by Parseval, `∫ s(t)·b(t) dt = Σ_k ŝ_k c_k` with `ŝ_k = ∫ s e_k dt`. The band-limited prefix of §3 is the function cut at `TE'` and re-projected onto the basis of `[0, TE']`; its error is certified as any pack's is.

#### 9.5.5 `walk_params.block`, the quadratic variation, and the certificate

A pack is accumulated while the walk runs, not read off stored samples, so how it was accumulated is part of its error. `walk_params.block = {h, m, precision}` is REQUIRED:

| key | type | meaning |
|---|---|---|
| `h` | number, s | the block length: the producer summed each channel's increments within blocks of this length |
| `m` | integer `≥ 0` | the moment order: within a block it kept `∫ τ^j dI` for `j = 0 … m`, `τ` from the block centre |
| `precision` | `"float32"` or `"float64"` | the floating-point type in which block contributions were accumulated across blocks |

`(h, m)` is a constant of the pack, fixed at walk time like `D`, never a replay knob. `m = 0` is a legal value: the block's displacement alone, at the block's midpoint.

*The quadratic variation.* For a channel with running integral `I`, accumulated over the increments `dI` of the walk's own steps (for the field, of its reads), the **quadratic variation** is

```
QV(I) = Σ (dI)² ,
```

the sum of the squared increments over the walk, averaged over the walkers. The walk records it per channel in `walk_params.qv`, REQUIRED:

| key | channel, `I` | unit | meaning |
|---|---|---|---|
| `positions` | C0, `r(t)` | m² | `[QV_x, QV_y, QV_z]`, one per axis. Free diffusion has `2 D T`; a wall only lowers it |
| `local_time` | C2, `B(t)` | m² | `Σ dℓ²` over the contact increments, with `ρ/D = 1` (§6.3). A point process, not Brownian; present iff `boundary_local_time` is |
| `field` | C3, `F(t) = ∫ b dt` | s² | one `Σ (b dt_f)²` per component of `susc_field_basis`, in the order of `compression.channels.susc_field_basis.channels`, over the field reads (below); smooth and small. Present iff `susc_field_basis` is |
| `field_increments` | C3, the read series `b_i` | — (dimensionless²) | one `Σ (b_{i+1} − b_i)²` per component of `susc_field_basis`, same order, over the field reads; it sets `fidelity.terms.field_read` (below). Present iff `susc_field_basis` is |

*The relative figure.* The block quadrature perturbs band `k` of a channel by an error whose variance is at most

```
rel(m, ω_k h) · ( T / (π k)² ) · QV(I),      ω_k = π k / T,
rel(m, x) = x^{2(m+1)} / ( ((m+1)!)² · (2m+3) · 4^{m+1} ),
```

with `T / (π k)² · QV` the band's variance under the free bridge (§9.5.6, where `QV = 2 D T`), scaled by `rel`:

| `m` | `rel(m, ω h)` |
|---|---|
| 0 | `(ωh)² / 12` |
| 1 | `(ωh)⁴ / 320` |
| 2 | `(ωh)⁶ / 16128` |
| 3 | `(ωh)⁸ / 1327104` |

For the positions (C0) this bound holds for a walk that is a reversible diffusion in a bounded domain started at its equilibrium, with reflecting or symmetrically permeable walls, at `QV = 2 D T` with `D` its largest local diffusivity (free diffusion is covered by the exact statement below; a periodic medium is not covered by this statement); the walk's recorded `QV` (§9.5.5, `walk_params.qv`) estimates that figure. The errors of different bands are uncorrelated for free diffusion; for a restricted walk they need not be. For the contact (C2) and field (C3) channels the figure is the producer's, at the recorded `QV_c`: no bound is stated for them.

It is an **absolute** error, not a fraction of the band's own variance: a restricted walk's high bands are far smaller than the free value while the quadrature error is not, so the same error is a large fraction of a restricted band and below the table in absolute terms.

*The quadrature term, per channel.* A measurement's phase (or log-weight) is `Σ_c Σ_k g_{c,k} β_{c,k}` plus endpoint terms, which are exact, with `g_{c,k}` the weight of the replay (§6) on band `k` of channel `c`: for C0, `γ Ĝ_k` per axis (§9.5.3); for C2, `ρ/D` times the band's projection of the acquisition's contact window; for C3, `γ B0 χ` times the band's projection of the gate. Block quadrature adds to that measurement a term of variance at most

```
v_c = Σ_k g_{c,k}² · rel(m, ω_k h) · ( T / (π k)² ) · QV_c ,
```

(for the positions, under the conditions of the relative figure above). The term is correlated with the phase it is added to, so it does not bias the signal by `½ v_c` times `|S|`: with `φ` the phase and `δ` the term, the replayed signal differs from the signal by `|E[e^{iφ}(e^{−iδ} − 1)]| ≤ E|δ| ≤ sqrt(E δ²)`, so **for the positions the signal changes by at most `sqrt(v_c)`, with `v_c` evaluated at `QV = 2 D T`**, in units of the unrelaxed signal (at the walk's recorded `QV_c`, which estimates `2 D T` and can lie below it, the same expression is an estimate of that bound, not a bound). On a free walk (C0) the phases are Gaussian and the change is exact: the signal is multiplied by `exp(Δ)`, `Δ = ½ Σ_k g_{c,k}² · d(m, ω_k h) · (T / (π k)²) · 2 D T`, with `d(m, x) = 1 − (1/h) ∫_{−h/2}^{h/2} |Σ_{j≤m} (iωτ)^j / j!|² dτ` at `x = ωh` the fraction of a band's variance the block table loses (`0`, `−x²/12`, `−x⁴/320`, `x⁴/960 − x⁶/16128` for `m` = 0, 1, 2, 3). On a free walk `v_c / 2` is at most `½ · rel(m, π K h / T) · 2 b D`, with `b` the b-value (s·m⁻²) of the measurement and `D` the largest free diffusivity of the walk: it does not depend on the walker count or on the substrate, only on the band and on the `b` the pack can reach (`replay_envelope.acquisition.b_max`). The certificate carries `v_c / 2` per channel (below): half of the bound on the term's variance (`rel` is an upper bound on the block table's relative error, so `v_c` is not the variance itself), not the signal's change. The quadrature term does not include the rounding of the accumulation, which a producer with `precision = "float32"` MUST measure and carry in `err_max` as the term `rounding` (below).

*The field read.* The field channel is accumulated at the walk's own position, at the step, and is never read from the stored bands: the bands are a band-limited path, and a read of a micron-scale field along them is a quadrature at the band's resolution. `walk_params.field_read_interval = dt_f` (s) records the interval between the walk's reads of the field; it is REQUIRED iff `susc_field_basis` is present. Between reads the walker moves `sqrt(2 D dt_f)`, and the trapezoid of two consecutive reads, `(b_i + b_{i+1}) dt_f / 2`, misses the path's deviation from the chord. Over a walk that deviation adds to the field phase an independent term whose variance is set by the field the walker ACTUALLY crossed, the quadratic variation of the read series, which the walk records per component in `walk_params.qv.field_increments`:

```
QV_Δb  = Σ_i (b_{i+1} − b_i)²            ≈ 2 D ∫ |∇b(x(t))|² dt ,
v_read = (γ B0 χ)² · dt_f² / 12 · QV_Δb ,
```

with `QV_Δb` combined over the channel's components as the square of the summed roots, `(Σ_c √QV_Δb,c)²` (the components are functionals of one path and the replay contracts them with weights of modulus at most one in any orientation, so this bounds every orientation), `B0` (T) and `χ` (dimensionless, SI) the field strength and susceptibility scale of the replay and the `1/12` the trapezoid's constant for a field linear over one read (the chord's curvature across a sheath raises it; a producer that measures a larger constant on a pilot states it). The gate bounds `|s| ≤ 1`. `QV_Δb` is a measured property of the walk, like the positions' `QV`: it costs one register per component (the previous read, which the trapezoid keeps anyway) and is independent of any assumed maximum of the field. `dt_f` is chosen from a pilot's `QV_Δb` per pool, the coarsest interval holding the TERM `½ v_read` (the bias of the ensemble signal, `⟨cos δ⟩ ≈ 1 − v_read/2`, the quantity `fidelity.terms.field_read` carries and `err_max` covers) at or below the floor at the envelope's `B0` and `χ`, the same criterion as every other term; a reader MUST NOT compare `v_read` itself with the square of the floor, which is a factor `√(2/floor)` finer for no gain; it cannot usefully be finer than the walk's step (a read along the chord between steps carries the same deviation), and when the floor would ask for less the read is the step and the envelope states the `B0 · χ` product under which the term stays below the floor (§9.4 rule 5). A read need not divide the block: the walk reads every `n` steps and at every block end, the last interval of a block being shorter, so that the block's moments are exact at its ends; an interval of length `Δt_i ≠ dt_f` enters `QV_Δb` as `(Δb_i · Δt_i / dt_f)²`, so that `dt_f²/12 · QV_Δb` is the exact sum of every interval's own bridge variance `|∇b|² 2D Δt_i³ / 12` (equal to the plain sum where every interval is `dt_f`). A merge of shards with their own intervals states the coarsest and charges the term at it. *Not established:* reading `½ v_read` as the bias of the ensemble signal assumes that the read's error is independent of the rest of the phase. That is not established in general: it fails when the field is replayed together with a gradient (§6.4), and for a field that curves within a read interval even when it is replayed alone. Until a statement is derived, `fidelity.terms.field_read` is the figure defined above and is not a bound on the signal's change; the pack's statement about the signal is the replay error measured against the forward engine (the certificate, below).

*The certificate.* A pack has no raw walk to be decoded against, so its `fidelity` (§9.4 rule 4) reports its error terms separately in `fidelity.terms`, in the units of `err_max`, the largest over the battery; what each term states is in its row (the `quadrature` term is half of a bound on a variance, not the signal's change):

| key | meaning |
|---|---|
| `truncation` | the bands beyond `K`. Walk-free, from the free-bridge band variances of §9.5.6 weighted by the battery waveforms' projections; or measured on a pilot subset as `K` against `2K` bands accumulated in the same walk, which `truncation_from` (`"band_variance"` or `"pilot"`, OPTIONAL) records. REQUIRED |
| `quadrature` | an object with one number per channel, `½ v_c` at the recorded `QV_c`: for the positions, an estimate of half the bound on the variance of the quadrature's phase term (the bound itself is at `QV = 2 D T`, `D` the walk's largest diffusivity; the quadrature term above). It does not bound the signal's change: for the positions that is at most `sqrt(v_c)` with `v_c` evaluated at `QV = 2 D T`. `positions` always, `local_time` iff C2, `field` iff the field channel is present. Each is `½ Σ_k g_{c,k}² rel(m, ω_k h) (T/(π k)²) QV_c` with the `QV_c` of `walk_params.qv`. REQUIRED |
| `field_read` | `½ v_read` of the field read above, from `walk_params.qv.field_increments` at `walk_params.field_read_interval`. REQUIRED iff `walk_params.field_read_interval` is present |
| `rounding` | the rounding of the accumulation across blocks: with `r` the measured relative residual of the chain (the producer's `k = 0` mode against the exact displacement, the largest over the walkers), a phase error correlated with the phase, bounded by `r · sqrt(2 · b_max · D)` with `b_max` the battery's largest b-value and `D` the largest free diffusivity. REQUIRED iff `walk_params.block.precision` is `"float32"` |

`err_max` is at least the sum of the terms. Because the `quadrature` term is half of a variance bound and not the signal's change, that sum is not by itself a budget for the signal's error: the pack's statement about the signal is the replay error measured against the forward engine (below), and a reader that needs a bound on the positions' quadrature takes `sqrt(v_c)` at `QV = 2 D T`. Quantisation by a container is part of `err_max` as for any pack, and the split-half floors (`floor_max`, per voxel where partitioned) are read from the coefficients as ever. The terms are measured once against a per-step accumulation (h = the step) -- the slab for C0, a reflecting pore at the envelope's `ρ_max` for C2, a sheath for C3 -- and the signal against the forward engine within the floor; agreement of the bands alone is not the certificate.

#### 9.5.6 The free bridge's band variances

Free diffusion in one axis has displacement variance `2 D t`. Its bridge residual has covariance `2 D (min(s,t) − s t / T)`, whose eigenfunctions are the `s_k` and whose bands are uncorrelated, with variances

```
Var β_k = 2 D T² / (π k)² = ( T / (π k)² ) · QV ,        QV = 2 D T .
```

The phase variance a truncation at `K` leaves for a waveform is `γ² Σ_{k>K} Ĝ_k² Var β_k` per axis, with `Ĝ_k` as in §9.5.3. These are the free-walk values: the reference scale against which a restricted walk's measured band variance is read, and the scale of the quadrature term (§9.5.5). The temporal resolution of a pack is the band `K / (2 · T_max)` (§9.4 rule 6).

#### 9.5.7 Occupancy as an event list

The occupancy columns of C1 (§5.2) are piecewise constant in time and are stored exactly in time, never sampled. A column is stored in one of two forms, keyed in the registry:

- **static**: one label per walker (`comp_static`, `(N_w,)`), when no walker changes label over the walk. A producer MUST write this form when it applies and MUST NOT when any walker changes label.
- **events**: three tensors per column `<c>` (`comp` for the geometric axis, `bound` for the MT pool), `<c>_events_offsets` `(N_w + 1,)` int64, `<c>_events_t` `(N_ev,)` float64 and `<c>_events_label` `(N_ev,)` int8 (int16 where a pool id exceeds 127). Walker `i`'s events are the entries `offsets[i] … offsets[i+1] − 1`.

An event `(t_j, label_j)` says that the walker **enters** `label_j` at the time `t_j`, in **seconds from the walk's start**; the label is a pool id for `comp` and `0` (free) or `1` (bound) for `bound`. The first event of every walker is at `t = 0` and gives its initial label; the times of one walker strictly increase and lie in `[0, T_max]`; no event repeats the label before it. The walker holds `label_j` on `[t_j, t_{j+1})`, its last label to `T_max`. A crossing of a permeable wall, a binding and an unbinding are each one event, at the walk's own time, not at an instant of any grid of the pack. In a window table (§4.3) each window's list holds the events inside that window, with times still from the walk's start, and opens with an event at the window's start carrying the label held there.

A reader takes the label at an instant as that of the last event at or before it, and the integral of a rate over an interval as the sum of the rate of each label times its overlap with the interval -- exact. A producer that caps the events per walker MUST refuse the walk on overflow rather than drop an event.

---

## 10. Metadata schema

Metadata is a JSON object embedded in the container (§12) and validated by `schema/rpk_metadata.schema.json`. Required and optional keys:

```jsonc
{
  "rpk_schema_version": "0.4",          // REQUIRED, semver of the container schema
  "id": "example/wm-cylinders-3T",     // REQUIRED, stable pack identifier
  "walk_params": {                       // REQUIRED
    "n_walkers": 120000,
    "T_max": 0.1,                        // s, the duration of the stored walk (§4.3)
    "diffusivity": 0.6e-9,               // m^2/s, FIXED (not a knob)
    "seed": 0,
    "block": { "h": 2.0e-5, "m": 1,      // REQUIRED (§9.5.5): block length (s), moment order,
               "precision": "float64" }, //   accumulator type
    "qv": { "positions": [1.2e-10, 1.2e-10, 1.2e-10],   // REQUIRED (§9.5.5): the quadratic variation per
            "local_time": 3.0e-14,                      //   channel, m^2 (positions, local_time) and s^2 (field);
            "field": [4.0e-14, 1.0e-14],                //   local_time iff C2, field iff susc_field_basis
            "field_increments": [2.0e-9, 5.0e-10] },     //   Σ (Δb)² per component, iff susc_field_basis
    "field_read_interval": 2.0e-6,       // s; REQUIRED iff susc_field_basis (§9.5.5)
    "boundary": "periodic",              // OPTIONAL "periodic" | "reflecting" | "finite" |
                                         //   "periodic_open" (periodic in two axes, open and
                                         //   invariant along the third) | null;
                                         //   the walk's box (§4.5) + bounds the envelope
                                         //   (a finite box restricts long-diffusion-time replays);
                                         //   default "periodic"
    "substrate_frame": [[1,0,0],[0,1,0],[0,0,1]],  // OPTIONAL 3x3 orthonormal, right-handed frame
                                         //   R (§4.2): columns = canonical substrate basis in stored
                                         //   coords; column 3 (z) = primary axis (fibre), columns 1-2
                                         //   = a FIXED perpendicular basis (no free rotation about the
                                         //   fibre). A canonical direction maps to stored as R·d.
                                         //   Omit => identity (positions already canonical).
    "delta_chi_a": -0.1e-6,              // anisotropic susceptibility scale the Field basis
                                         //   are normalized to; present iff Field tier
    "field_grid": {                      // present iff `susc_field_basis` (§6.4.1); how it was built
      "origin": [0,0,0], "voxel_size": [2e-7,2e-7,2e-7],   // m
      "components": ["iso_local","iso_P","aniso_G"],        // order of the stored basis channels (12: iso_P_zz implied)
      "refocus": "gate" },               //   phase gate s(t_k) supplied at replay (§6.6)
    "windows": { "n": 1, "T": 0.1,       // OPTIONAL — the storage windows (§4.3): n windows of
      "walks": [ { "first": 0, "last": 0, "seed": 0 } ] }  //   T s each; the runs that walked them
  },
  "substrate": { ... },                  // RECOMMENDED — the substrate specification the walk was
                                         //   driven by (SUBSTRATE.md, one JSON document): defines the
                                         //   compartment ids (its pool ids), the walls, the seeding and
                                         //   the NOMINAL tissue values a replayer may choose to apply
  "compression": {                       // REQUIRED — codec descriptor (see CODEC_REGISTRY.md)
    "method": "bridge_dst", "K": 256, "walker_preserving": true,   // the bands of §9.5; no basis key
    "temporal_bandwidth_hz": 1280.0,      // RECOMMENDED — K / (2 T_max): the band as a frequency (§9.4 rule 6)
    "channels": { ... },                  // per-channel codec parameters (registry); "permeability_weights"
                                          //   {method, codec, header, fields, bits, bytes} iff C5 (§7.1)
    "precision_tiers": { "walkers_shuffled": true }   // OPTIONAL — the walkers are stored in random order (§7.1.5)
  },
  "replay_envelope": {                   // REQUIRED — declared capabilities + domain
    "gradient": true,                    // C0 — always true
    "bulk_relaxation": true,             // C1 — intrinsic per-compartment T1/T2
    "surface_relaxivity": false,         // C2 — any surface relaxivity
    "field": true,                       // C3 — any B0 / susceptibility off-resonance and orientation
    "magnetization_transfer": false,     // C4 — magnetization transfer (vector-Bloch)
    "permeability_weights": false,       // C5 — the trial record: a weighted read over the declared range (§6.9, §7.1)
    "diffusivity_fixed": true,           // D is a fixed pack property, not a knob
    "acquisition": { "b_max": 3.0e9, "ogse_periods": [], "B0_list": [3.0, 7.0],
                     "field_modes": 32,              // K temporal modes kept for susc_field_basis
                     "max_refocusing_pulses": 16 }   // ~K/2 — the gate bandwidth K buys (§9.4 r5)
  },
  "fidelity": {                          // REQUIRED (§9.4 rule 4); codec-agnostic
    "err_max": 0.0015,                   // worst replay error over `battery`, against the reference replay
    "floor_max": 0.0074,                 // irreducible MC noise floor (same ensemble)
    "terms": {                           // REQUIRED (§9.5.5): the certificate's terms, in err_max's units (quadrature: half of a variance bound, not the signal's change)
      "truncation": 4.0e-4, "truncation_from": "band_variance",
      "quadrature": { "positions": 2.0e-6, "local_time": 1.0e-6, "field": 3.0e-7 },   // one per channel
      "field_read": 5.0e-5 },            //   iff field_read_interval
    "within_2x_floor": true,             // err_max <= 2*floor_max -> loss is negligible
    "battery": {                        // OPTIONAL for standalone packs; REQUIRED for inheritance/merge (§9.4), SI
      "bvals": [0, 0.5e9, 1e9, 2e9, 3e9],
      "dirs": [[0,0,1], [1,0,0], [1,0,1]],
      "ogse_periods": [1,2,3,5], "shortd_b": 1e9,
      "shortd_deltas_frac": [0.2,0.1,0.05,0.025],
      "delta_frac": 0.2, "Delta_frac": 0.5 },
    "certified": "measured",             // "measured" here, or "inherited" from a certifying pack of the same fill
    "inherited_from": null,              //   then {id, err_max, floor_max} of that pack (§9.4 rule 4)
    "windows": null,                     // OPTIONAL — one certificate per storage window (§4.3); the
                                         //   whole's numbers are then the bound over them
    "per_voxel": {                       // the per-voxel certificate (§11.1); a replayer admits a pack
      "floor_median": 0.0055,            //   only with both keys (§11.2); REQUIRED on a published pack
      "grid": { "shape": [10, 10, 1], "voxel_size_m": [2.5e-5, 2.5e-5, 2.5e-4],
                "origin_m": [-1.1e-4, -1.1e-4, 0.0], "isocenter_m": [0, 0, 0],
                "frame": "RAS", "attach": "substrate" } } },   //   the partition grid (RPH.md §7, §9)
  "mt": {                                // REQUIRED iff C4 parametric two-pool (§6.5.1); else absent
    "model": "two_pool",                 //   fixed-at-walk-time pool descriptor (not knobs)
    "f_bound": 0.081, "k_forward": 88.3, //   dimensionless, s^-1  (from S/V, kappa, dwell)
    "S_over_V": 4.4e6 },                 //   m^-1, the geometry the pool was derived from
  "provenance": {                        // RECOMMENDED — how the walk was made
    "generator": "Walk engine", "generator_version": "...",
    "substrate": {                       // WHAT was walked (descriptive; geometry format is out of scope, §1)
      "representation": "analytical",    //   "analytical" | "mesh" | "voxel" | ...
      "description": "packed myelinated cylinders, gamma radii, f=0.55",
      "ref": null },                     //   optional URI / DOI / hash of the source substrate
    "permeability": 0.0,                 // the FIXED permeability the walk used (§7), if any
    "diffusivity_scaled": null,          // OPTIONAL: a time view (§6.8): {walked, replayed, a, T_max, permeability}
    "length_scaled": null,               // OPTIONAL: a space view (§6.8): {s, diffusivity, b_max: {walked, served}}
    "prefix": null },                    // REQUIRED on a re-encoded prefix (§3): the parent's id and content
                                         //   digest, its T_max and K, and this child's TE' and K'; null otherwise
  "license": "CC-BY-4.0",                // REQUIRED — the SOURCE substrate's license
  "pack_license": "CC-BY-NC-SA-4.0 OR LicenseRef-Commercial",   // OPTIONAL — the terms the PACK is distributed under
  "pack_license_url": "https://huggingface.co/datasets/<owner>/<name>/blob/main/LICENSING.md",   // OPTIONAL
  "citation": "Fick RHJ, dmrai-lab (2026) ..."   // REQUIRED
}
```

Rules: `pack_license` is the licence of the pack file itself, as an SPDX expression, and `pack_license_url` where its full text lives; absent, the pack is distributed under `license`, the source substrate's. `diffusivity` and `seed` are fixed pack properties, not knobs; a similarity view (§6.8) states the diffusivity it realises and records the walked one under `provenance`. `license` records the **source substrate's** license and MUST NOT relicense upstream geometry. Any tier flag set `true` in `replay_envelope` MUST have its channels present (§7) and its `walk_params` fields populated. C3 (`field`) is carried by the `susc_field_basis` channel (+ `walk_params.field_grid`, `field_read_interval`); C4 (`magnetization_transfer`) by the C1 `bound` occupancy column **or** the `mt` pool descriptor, either one satisfying the flag. C5 (`permeability_weights`) uses the channel block and tensors of §7.1 for a file and the descriptor and parts of §12.1 for a columnar object. The envelope flags are `gradient`, `bulk_relaxation`, `surface_relaxivity`, `field`, `magnetization_transfer`, `permeability_weights` and `diffusivity_fixed`, each under that name only. The substrate bank derives its catalog card from `provenance` and the optional Croissant sidecar (§12); the card's layout is the bank's concern, outside this format.

---

## 11. Declared envelope and self-certification

A pack is a **certificate**, not a black box. Two objects make its guarantees explicit:

- **`replay_envelope`** — the *domain of validity*: which tiers, and the acquisition/field range (`b_max`, OGSE periods, `B0_list`, `max_refocusing_pulses`, …) over which the producer stands behind the pack. Its limits have two sources — what the *walk* covers (diffusion time, box size) and what a capability-narrowing codec leaves servable (§9.4 rule 5) — and a replayer treats them identically. The replayer MUST refuse a request beyond an enforced gradient, bandwidth or active field limit and refuse an unsupported tier. The replayer SHOULD enforce the other declared acquisition limits, including `b_max` and `ogse_periods` independently on each route. The C5 rung hull follows §7.1.6.
- **`fidelity`** — the *certified* error of the pack's encoding against the noise floor (§9.4, §9.5.5).

The battery is the stated measurement set, not the domain of validity: `fidelity.battery` records its parameters (§9.4), while the guarantee remains `replay_envelope`. A standalone pack MAY omit `fidelity.battery`; a shard inheriting certification and every pack a merge combines MUST state it. A merge MUST refuse a shard without it. Inherited certificates and merges use the same battery equality rule of §9.4.

The substrate bank (a separate service) accepts a pack by validating it against this specification (§13) and MAY re-measure `fidelity` independently.

### 11.1 The per-voxel certificate

A pack read voxel by voxel -- a partition of one walk into the voxels its walkers started in (RPH.md §9) -- is certified per voxel. `fidelity.per_voxel` states it:

| key | type | meaning |
|---|---|---|
| `grid` | the grid of RPH.md §7: `shape`, `voxel_size_m`, `origin_m`, `isocenter_m`, `frame`, `attach` | the partition the per-voxel figures were measured on; a walker belongs to the voxel its stored start position falls in (RPH.md §9.1) |
| `floor_median` | number > 0, in the units of `err_max` | the median, over placements and populated voxels at the pack's full duration as in §11.3, of the voxel's floor `sqrt(Σ_{i in v} W_i²) / Σ_{i in v} W_i` -- its `1 / sqrt(ESS)`, `W_i` the read's weights (§6.9), `1` for a read at the walked permeability, where the floor is `1 / sqrt(n_v)` |

Both keys are REQUIRED when `per_voxel` is present. A producer MAY state further per-voxel figures under it (per-voxel walker counts, floors, variance factors); a reader ignores keys it does not know (§14). `floor_median` is what a per-voxel read is planned against: the tolerance of its band and mode count and the budget of its truncation (§9.4 rule 6). A pack offered for publication MUST state `fidelity.per_voxel`.

### 11.2 Admission

A replayer MUST refuse, by name (`columnar_fidelity_absent`) and before it serves any result, a pack -- a `.rpk` file, a pack read by byte range, or a columnar object (§12.1) -- whose metadata has no `fidelity`, a `fidelity` that is not an object, no `fidelity.per_voxel` object, or a `fidelity.per_voxel` without its `floor_median` or without its `grid` (a `null` value counts as absent). Both keys are checked; neither alone admits a pack.

A caller MAY opt in explicitly to reading such a pack. File and range
replay plans, views and planned signal reads, including weighted signal
reads, MUST carry the label `uncertified pack`, exactly that string. An
admitted columnar object's plans and views MUST carry the same label. The
columnar opt-in requires a usable grid. A producer SHOULD record a
missing floor as `{"key": "per_voxel.floor_median", "reason": …}` under
`fidelity.absent`. A columnar object with a missing floor and no such
marker is refused even with opt-in. Planning a columnar read with a
marked absent floor MUST require a positive caller floor
(`plan_needs_voxel_floor`), including `plan_for_envelope`. The caller
floor must be finite and greater than zero. A full columnar view of all bands can be read
with the marker alone. A publication marker uses one object per absent
key and gives a nonempty string reason. Legacy admission can recognize
the key without a reason. The opt-in controls serving and labelling;
publication still requires a valid per-voxel certificate under §11.1. The replayer SHOULD extend the advisory to raw
arrays, unplanned columnar results and low-level weights and FINISH
outputs, and SHOULD accept a caller floor on weighted-voxel replay when
the certificate's floor is absent.

| refusal | condition |
|---|---|
| `columnar_fidelity_absent` | the metadata states no `fidelity.per_voxel.floor_median` or no `fidelity.per_voxel.grid`, and the caller did not opt in |
| `plan_needs_voxel_floor` | a per-voxel read is planned on a pack whose floor is named absent, and the caller states no floor |

### 11.3 The voxel-bound certificate

A published per-voxel object MUST carry `certificate.json`,
`voxel-bound.npz` and `partition.json`. This release ships the aggregate
alone. A pack without a per-voxel certificate SHOULD publish its
certificate sidecar when available.

**Rule `voxel_se_Vv/1`.** Evaluate the scheduled placements of the
reference mixture separately for the prefix and full-duration weighted
reads. A placement is one realization of the reference design.
Within a read group, the weight `W_i` is the likelihood ratio of walker
`i` at that placement and read end. Each read is one scalar signal
component `F_i` evaluated from the stored bands and modes. Real and imaginary components of a complex echo occupy
separate read slots. For each populated start voxel set
`S0 = Σ W_i`, `S2 = Σ W_i²`, `A1 = Σ W_i F_i`,
`P2 = Σ W_i² F_i` and `P3 = Σ W_i² F_i²`, using its own walkers.
The fold uses these expressions:

```text
R      = A1 / S0
X      = (P3 - (2.0 * R) * P2) + (R * R) * S2
se     = sqrt(max(X, 0.0)) / S0
floor1 = sqrt(S2) / S0
```

`R` is the self-normalized weighted read, `se` its plug-in standard
error, and `floor1` the voxel's `1 / sqrt(ESS)`. `khat` is the fitted
Pareto shape of the voxel's likelihood-weight tail (§6.9). The weights,
floor and tail are shared across the reads of one group. The predictor
`V_v_pred` is the mean of the walkers' predicted weight second moments
from their trial modes. The published `V` and `n_v` give
`sd_v = sqrt(V / n_v)` by float division and square root, elementwise
over placements and voxels. Convert `n_v` to binary64 and broadcast it
over placements. The walker-budget hold is `n_v >= V / sd^2`,
equivalently `sd_v <= sd` in real arithmetic, with `sd` the certificate's
`figures.sd_limit`. To reproduce the hold, square `sd`, divide `V` by that
result and compare to the binary64 walker counts. In each group,
`worst_sd` records the maximum of `sd_v` with its placement and voxel.
Use the first maximum in C order for ties. Recompute `sd_v`, the
walker-budget hold and `worst_sd` bit for bit from the published arrays
and limit using binary64 round-to-nearest, ties to even.

The fold adds a ratio-bias bound, truncation bound, rounding bound and
coin bound. With `V = V_v_pred` and the scalar signal range width `L = 2`,
the ratio-bias term is
`((1.0 / n_v) * L) * ((sqrt(V * (V - 1.0)) + V) - 1.0)`.
The truncation term bounds the omitted trial likelihood modes at the
folded ratio. The rounding terms bound trial-count quantization, and
the coin term bounds the effect of taking up the reference mixture.
The final reduction is:

```text
rounding = Q1 + Q2
bound    = (((+0.0 + ratio_bias) + truncation) + rounding) + coin
state    = 0 if bound <= se else 1
```

Broadcast `ratio_bias` and `coin` over the read axis. Round every
operation separately to IEEE 754 binary64, nearest with ties to even.
Keep the parentheses, including the addition of positive zero, and
compare all 64 bits of each result, including the sign of zero.
The state uses the recorded tolerance of one standard error. An
underived coin term gives state 2 in a failed trial. The published
arrays of a held certificate have finite bounds and states 0 or 1.

**Verdict.** `holds: true` records complete coverage of the planned
shards, placements, populated voxels and reads, with no refusal from
the pack statement, cell-wide and voxel checks. For the voxel checks
each floor is at most `sd_limit`, each voxel has its predicted walker
budget, and each read has a derived finite bound at most `codec_cap`.
The corresponding cell checks cover the whole-cell floor, the fitted
whole-cell tail threshold `min(1 - 1/log10(N), 0.7)` for `N` walkers,
and the start-pool-corrected cell read and its bound. State 1 counts
`bound > se` for diagnosis. Individual voxel tail fits are also
diagnostic. Neither count is a refusal threshold for this certificate.
The verdict records checks performed on the certified population.
Checks on the final object's bytes, descriptors and partition are
publication checks under §12.1 and §13.

**Public JSON.** The certificate and partition use Draft 2020-12
[`certificate.schema.json`](schema/certificate.schema.json) and
[`partition.schema.json`](schema/partition.schema.json). Decode both as
UTF-8 JSON, reject duplicate keys and require finite binary64 figures.
Use public terminology in labels and omit private paths, identifiers
and source records. SHA-256 digests are lowercase hexadecimal.

| `certificate.json` key | type | meaning |
|---|---|---|
| `format` | string | `certificate/1`, also assumed when omitted |
| `rule` | string | `voxel_se_Vv/1` |
| `object_manifest_sha256` | string | SHA-256 of the entire published `manifest.json` |
| `holds` | boolean | true for the held verdict above; a false verdict is a failure report |
| `placements` | array of distinct integers | placement identifiers in array order |
| `read_groups` | object | `full` and, when measured, `prefix`; each supplies `duration_s` and the ordered, distinct public `read_labels` for the scalar read axis |
| `figures` | object | figures below |
| `members` | array | `partition.json`, `voxel-bound.npz`, then any optional shard members in manifest place order; each entry has `file`, integer `bytes` and `sha256` over the complete file bytes |
| `shard_sums` | string | `included`, `aggregate-only-size` if the set exceeds the size limit, or `aggregate-only-unverified` if the bit-identical re-fold has not been established |

`figures` carries `n_shards`, `n_walkers`, the object's `err_max`,
`floor_max` and `per_voxel` (`grid` and `floor_median`), its
numerical `terms` (§9.5.5), and `err_truncation` where the band cap
requires it. These counts and metadata figures MUST agree with the
published manifest, and `n_walkers` also agrees with the index.
For a capped object, `err_truncation` equals `terms.truncation` and is
in `[0, err_max]`. Each group under `figures.voxel` carries
`worst_floor`, `worst_sd` (an object with `sd_v`, `placement` from
`placements` and `voxel`, the zero-based slot on the populated voxel
axis), `bound_max`, `khat_max` (maximum fitted voxel shape or
`null`), `above_se` (count of state 1), and the corresponding
`cell_floor_max`, `cell_bound_max` and `cell_khat_max` (or `null`).
`sd_limit` and `codec_cap` under `figures` give the voxel acceptance
limits. The full group ends at `walk_params.T_max`. A prefix ends earlier.
The object fidelity figures and the weighted-read maxima
describe different measurements. Compare JSON numeric figures as
binary64 with signed zeros normalized, except for the bit-for-bit
comparison of `worst_sd.sd_v`. Compare grid objects recursively,
independently of key order and retaining array order.

The production certificate holds for 1,774 shards and 18,165,760
walkers, with 16 placements and 100 populated voxels. Its object
fidelity figures are `err_max = 0.0011179504194864744` and
`floor_max = 0.000234624`. The median of the full-group voxel floors
is `0.003333379626688944`. Both voxel limits are `0.01`. There are
40 scalar reads in the 60 ms prefix group and 24 in the 135 ms full group.

| voxel or cell figure | prefix | full |
|---|---:|---:|
| `worst_floor` | 0.0038990617622190046 | 0.007471455634479033 |
| `worst_sd.sd_v` | 0.004315039484492872 | 0.009247052618637947 |
| `bound_max` | 0.00006684492155588755 | 0.000344136316560712 |
| `khat_max` | 1.5567514622494723 | 1.1210329244759571 |
| `above_se` | 0 | 181 |
| `cell_floor_max` | 0.0002772447551119849 | 0.00034863280372064373 |
| `cell_bound_max` | 0.000010285622578314842 | 0.000019942010801286433 |
| `cell_khat_max` | 0.34778797453432075 | 0.4012854014029724 |

**Aggregate NPZ.** Let `P` be the number of placements, `Vox` the
number of populated voxel rows in `index.json` and `Q` the number of
scalar reads of the group. Axes are placement, voxel in populated
index row order, then scalar read, when present. In the table,
`<g>` stands for the read group, `prefix` or `full`. The archive contains
exactly the grouped NPY arrays for each declared group and one
unprefixed `n_v` shared across groups and placements. Store them in
C order and load with pickles disabled. For a held certificate all
entries are finite except the NaN sentinel for an unfitted tail.
Standard errors and bound contributions are nonnegative, and
`floor1` is positive. `V` is nonnegative, and each `n_v` entry equals
the walker count in the corresponding populated index row.

| key | dtype | shape | meaning |
|---|---|---|---|
| `<g>/R` | `<f8` | `(P,Vox,Q)` | weighted signal component |
| `<g>/se` | `<f8` | `(P,Vox,Q)` | standard error |
| `<g>/bound` | `<f8` | `(P,Vox,Q)` | total error bound |
| `<g>/floor1` | `<f8` | `(P,Vox)` | voxel effective sample size floor |
| `<g>/V` | `<f8` | `(P,Vox)` | predicted per-voxel read variance `V_v_pred`, shared across the read slots at each placement and voxel |
| `<g>/khat` | `<f8` | `(P,Vox)` | voxel Pareto tail shape; NaN for an unfitted tail |
| `<g>/ratio_bias` | `<f8` | `(P,Vox)` | ratio-bias contribution |
| `<g>/truncation` | `<f8` | `(P,Vox,Q)` | truncation contribution |
| `<g>/Q1`, `<g>/Q2` | `<f8` | `(P,Vox,Q)` | first and second rounding contributions |
| `<g>/coin` | `<f8` | `(P,Vox)` | coin contribution |
| `<g>/state` | `|i1` | `(P,Vox,Q)` | comparison of `bound` with `se` |
| `n_v` (unprefixed) | `<i8` | `(Vox,)` | walkers per populated voxel |

For production the read-dependent shapes are `(16,100,40)` and
`(16,100,24)`. The other grouped shapes are `(16,100)`.
`n_v` has shape `(100,)`.

**Optional per-shard set for a later release.** This release omits the
per-shard set. Reproducing the fold needs per-walker data, about 17.5 MB
per shard, or about 31 GB for the production pack. That is far over the
5 GB (5,000,000,000 bytes) size condition for the complete set.
For a later release the set qualifies when it reproduces the folded
arrays bit for bit and its combined file size is at most 5 GB.
Publish the qualifying set as
`voxel-sums/s<idx6>.npz`, one for every source shard. Here `idx6` is the zero-based manifest shard place padded
to six decimal digits. Otherwise publish the aggregate alone and give
the corresponding `shard_sums` status. This set concerns the
voxel-bound fold. The shard sum arrays are C-order `<f8` with the same
group prefixes and axes as the aggregate. `n_v` is shared across
groups and placements.

| key suffix | dtype | shape | meaning |
|---|---|---|---|
| `n_v` (no group prefix) | `<i8` | `(Vox,)` | walker counts |
| `S0`, `S2`, `SV` | `<f8` | `(P,Vox)` | weight sum, squared weight sum and sum of predicted weight second moments |
| `Sg`, `Sk`, `SeD`, `Seb` | `<f8` | `(P,Vox)` | rounding and truncation factors summed over the shard |
| `C0`, `C1`, `C2` | `<f8` | `(P,Vox)` | trial-count moments weighted by likelihood |
| `A1`, `P2`, `P3`, `K1`, `K2` | `<f8` | `(P,Vox,Q)` | weighted signal and rounding moments |

Fold ordinary sums by adding in shard place order, starting with the
first shard value. Use correctly rounded sums of the shard values for
the three coin moments. `T` and `Tq` exist only inside the fold. They
accumulate truncation and rounding deviations at the folded ratio from
positive zero in shard place order and are absent from the shard files.
At the folded ratio the remaining closed forms are:

```text
truncation = T / Seb
Q1 = Tq / S0
ex2 = (((K2 - (2.0 * R) * K1) + (R * R) * Sk) + (S0 * Q1) ** 2) / (S0 ** 2)
ey2 = (Sk + Sg ** 2) / (S0 ** 2)
Q2 = sqrt(max(ex2, 0.0) * ey2) / (SeD / S0)
```

A qualifying set also needs a public reproducible derivation of the
coin term and of `khat`. Ordinary sums leave the tail fit undetermined.
Any accompanying arrays inside the optional shard archives MUST be
aggregate data. The producer MUST specify their names, dtypes and
shapes and meet the same size and reproducibility conditions. Per-walker certificate arrays are prohibited.

**Publication audit.** Check the following:

1. Verify the SHA-256 of `manifest.json` against both JSON sidecars.
   Validate the sidecars, and match the partition and certificate grids
   to the index and metadata. The partition's `n_voxels` counts all
   index rows, including explicit empty rows.
2. Check the exact file and array inventories, sizes, digests, dtypes,
   shapes and axes. Reject duplicate, missing, undeclared or
   wrong-object files in the certificate set and per-walker
   certificate arrays. Check public field values for private paths
   and names.
3. Recompute the aggregate `bound` from the error-term arrays bit for
   bit, then recompute `state` from `bound` and `se`. Check the
   aggregate-backed figures against the corresponding maxima, floor
   median and state counts. Recompute `sd_v` and verify the value and
   location of `worst_sd` for every group. The floor median uses the full-duration
   `floor1` entries once per placement and populated voxel.
4. Require the recorded `holds` verdict and check its published
   evidence, including the recomputed walker-budget hold at every
   placement and voxel and the voxel floor and codec limits. The
   independently measured cell and pack statements remain recorded
   evidence of the producer's run.
5. Where the optional shard set ships, verify its completeness, size
   and bit-identical reproduction of the folded arrays.

#### Synthetic example

The example in `examples/sanitized/` uses the public schema with one
placement, one populated voxel, one full-duration scalar read and
three source shards. Its `terms` record contains `truncation`,
`truncation_from` and `quadrature.positions`. It supplies invented
inputs for the bound arithmetic, with `full/V` equal to 1.0625 and `n_v`
equal to 3 in its single voxel. Its zero-gradient plain
replay still gives a unit signal. Its folded certificate arrays are
synthetic test data.

#### Future certificate (non-normative)

A possible future certificate would publish re-fold inputs for a
measured replay/reference battery, including signal numerators and
normalizers, split halves and tail data. It would enumerate the
concrete scalar reads in `battery_reads`, with tier, acquisition,
target, duration and split seed, and report a row for each declared
tier. A seed would partition walkers into two deterministic random
halves across source shards. The re-fold would normalize the encoded,
reference and split-half signals separately, recover the measured
error and split-half floor, and compare them with the numerical terms.
`exact_sums` could identify the sums backed by expansions for
correctly rounded reductions. A tail member could retain top weights
and counts for an independent Pareto fit. That model and those member
layouts are future work outside this release's conformance contract.

## 12. Container format

- **Arrays:** a single **safetensors** file. Safetensors is REQUIRED because it (a) carries **no executable code** — a pack is safe to download and memory-map from untrusted sources — (b) is strongly typed, and (c) is zero-copy. A channel's tensor keys are those the registry defines for its method (`CODEC_REGISTRY.md`).
- **Metadata:** the JSON object of §10, serialized as a single string and stored in the safetensors `__metadata__` header under the key **`"rpk"`**. Producers MUST write it there and readers read it from there; a sibling `.json` copy is OPTIONAL for human inspection.
- **Dataset sidecar (OPTIONAL):** a Croissant (`schema.org/Dataset` + MLCommons) `.croissant.jsonld` carrying `license`, `citation`, `provenance`, and `replay_envelope` for dataset-catalog interoperability.
- **Extension:** `.rpk`. **Naming:** the file basename SHOULD equal the last path segment of `id`.

A pack MUST contain no code and MUST be openable without executing anything.

### 12.1 The columnar object as published

A pack of many shards is published as a **columnar object**: a directory (or a dataset prefix served by HTTP byte range) whose rows -- one per walker of every shard -- are stored column by column, so that a reader fetches the rows and bands an acquisition needs and nothing else. It holds the same channels, under the same registry keys, as the shards it was made from; the files below are its whole content, and none contains code.

| file | content |
|---|---|
| `manifest.json` | `format` `"shard_set/1"`; `meta`, the pack metadata of §10; `columns`, every column's byte layout; `shards`, the source shards |
| `index.json` | `format`, `n_rows`, the voxel `grid` (RPH.md §7), `rows` (one `{ijk, start, end}` per voxel, the voxels' row ranges back to back from row 0), `band_groups` and `path_groups` |
| `columns/` | the column parts: safetensors files, each holding a contiguous range of rows of one column |
| `weights.json`, `weights/` | the trial record of the object (C5), by voxel block (below) |
| `partition.json` | the partition the per-voxel certificate uses: `{format: "partition/1", object_manifest: "manifest.json", object_manifest_sha256, grid, n_voxels}` |
| `certificate.json` | the public voxel-bound certificate, including its verdict, figures and member inventory (§11.3) |
| `voxel-bound.npz` | aggregate folded arrays and bound terms (§11.3) |
| `voxel-sums/` | optional per-shard voxel-bound inputs (§11.3) |
| `members.json` | the published member list, written last: `{format: "members/1", object_manifest_sha256, files}`, `files` one `{path, bytes, sha256}` per file the object ships, sorted by path, and `members.json` itself by path only. An object is published as exactly this set: a file not listed (build logs, writer state) is not part of it, and a reader MAY verify any file it reads against its entry |

**Rows.** The rows are ordered by (voxel, sub-cell, shard place, index in shard); a voxel's rows are those of the walkers that started in it (RPH.md §9.1). The per-row column `row_source` (`(n_rows, 2)`, uint32) holds each row's source walker, (shard place, index in shard); over the object it is a permutation of the source shards' walkers. Partition grid addressing follows RPH.md §7 and §9.1. **Source order** -- by (shard place, index in shard), the order of the shards and of a certificate's per-shard reads -- is recovered by the stable sort of the rows' `row_source` pairs.

**`manifest.json`.** `columns` maps each column name to `{dtype, shape, per_row, parts}`, each part `{file, rows: [a, b), data_offset, nbytes}`: rows `[a, b)` of the column are `nbytes` bytes at `data_offset` of the part's file. A column is a stored tensor of the shards under its registry key; the position bands are split by band group, `pos_<axis>_b<g>` (with the container's depth as a suffix `u<bits>` for bit-packed rows) holding the bands of group `g` (`index.json` `band_groups`, the groups' cumulative band counts), and the field modes likewise by `path_groups`. Whole-byte integer lanes use the same group name without a depth suffix. `shards` lists the source shards in place order, `{place, id, file, seed, n_walkers, bytes, sha256, tensors}` (`tensors` the SHA-256 of each tensor of the shard). In `meta`, `walk_params.seed` is the list of the shards' seeds in place order and `walk_params.n_walkers` their sum. `meta.fidelity` carries `err_max`, `floor_max` and `per_voxel` (REQUIRED, §11.1); **`fidelity.terms` is absent from an object's metadata in this revision**: the object's terms are stated in `certificate.json` (§11.3), and a reader MUST NOT require them in the object's metadata. `meta` is validated by `schema/rpk_metadata.schema.json#/$defs/object_meta`.

**The object's identity** is the SHA-256 of its published `manifest.json`
bytes. `partition.json` and `certificate.json` cite it under
`object_manifest_sha256`. For an object with `fidelity.target_floor`, the
capped planner MUST obtain `figures.err_truncation` from the bound
`certificate.json` and ignore an `err_truncation` value in object
metadata. The available truncation budget is
`max(target_floor - (err_max - err_truncation), 0)`. A mismatched
manifest digest or invalid truncation figure is
`columnar_certificate_invalid`.

Columnar C5 metadata uses the flag with the descriptor file. The single-file channel block rule belongs to §7.1. An object declares C5 with both `replay_envelope.permeability_weights:
true` and `weights.json`. A true flag without the file, a present file
without a true flag, or a flag of the wrong type is
`weights_column_inconsistent`. A false or absent flag and absent file
declare no C5 support. C5 preflight uses `manifest.json`, `weights.json` and `index.json`
and follows the order in §7.1.7. A weighted open uses the
`columnar_weights_not_this_layout` override when the stored header's
walker count disagrees with the index. Rung
descriptor shape and dtype are checked as layout fields. A malformed
descriptor gives `columnar_weights_not_this_layout`, and a digest
mismatch on the rung payload gives `weights_rung_table_mismatch`. A
missing physical file named by an otherwise valid descriptor is
`columnar_file_missing`. A missing
walker trial descriptor is `weights_trials_absent`; a missing trial
tensor in a single-file pack is `weights_column_inconsistent`. Ordinary
columnar admission is a read check. Publication validation also checks
the partition, certificate, grids and the complete member inventory.

**`weights.json` and `weights/`.** The trial record of an object is stored by **voxel block**: a block is the record of §7.1.2 over one voxel's rows alone, its walker chunks counted from the voxel's first row, each field in the block's own lane. `weights.json` states:

| key | meaning |
|---|---|
| `format`, `layout`, `method`, `codec` | `"dmrai/columnar-weights/1"`, `"voxel_blocks"`, `"weight_column"`, `"bitshuffle-zlib"` |
| `header` | ONE stored header (§7.1.3) for the object: `n_walkers` its rows; one `rho` per level; `reference.designs` every shard's designs, each with `walkers` its range in source order (shard after shard) |
| `fields` | per level its fields (§7.1.2) |
| `n_rows`, `voxel_start` | the object's rows, and the voxels' row edges, equal to `index.json`'s |
| `row_source` | the name of the per-row source column |
| `shards` | `{place, file, n_walkers}` per source shard, in place order |
| `files` | per stored file `{file, dtype, shape, nbytes}` (and `sha256` for a rung table, `per_row` for the trial counts) |
| `blocks` | per level and segment `{bytes, chunks, bits}`: the blocks' byte offsets and chunk-table offsets (`n_voxels + 1` each) and their lanes (one list per voxel) |

Per (level, segment `s`), `weights/wcol_<level>_s<s:03d>.bin` holds every voxel's block back to back, `…_chunks.bin` (int64) the blocks' chunk tables back to back, each from 0, and for the `walker` level `wcol_walker_s<s:03d>_trials.bin` (uint32) one trial count per row; `weights/wref_rungs_d<i>.bin` holds the rung tables, each held to the designs' digest and to the SHA-256 `weights.json` states. A voxel's weights are read under the object's header as the reference: a walker's numbers are a function of its own rows and of the reference's densities and shares (§6.9), so they are the numbers the walker has in its shard wherever the shards state the same densities at the same shares.

#### Published descriptor byte layout

Both `manifest.json` and `index.json` use `"shard_set/1"`. Column and weight
file paths are slash-separated relative paths within the object root. Use no empty components, dot or parent components, backslashes, URI schemes, query or fragment. A file path identifies one member unambiguously. The manifest's `shards` entries
name the source files for provenance. A read of the columns does not require
copies of those source files under the object root. For a range source, resolve
all paths against one revision. Separate byte ranges of one object read use
the same revision. A snapshot with repeated JSON keys is invalid.

**Index.** `n_rows` equals `meta.walk_params.n_walkers`. The `grid`
object has `shape`, `voxel_size_m`, `origin_m`, `isocenter_m`, `frame`,
and `attach`. Its values agree with the grid in `partition.json` and
the per-voxel figures in both the manifest and the certificate. In the published
shard-set layout, `rows` is in lexicographic `ijk` order without repeated triples, and its spans
partition `[0, n_rows)`. The triples are zero-based coordinates within the
stated grid. Use the stored starting position in the grid frame and
apply the RPH.md §9.1 formula, which gives half-open voxels and assigns
an interior face to the voxel on its high-coordinate side. The
partition applies no extra periodic wrapping to the stored start.
When present, top-level `sub` gives the three positive numbers of
sub-cells along the voxel axes. To find the sub-cell, subtract the
voxel index from the start's continuous grid coordinates, multiply
componentwise by `sub` and take the floor of each component. Row-level `sub` lists the absolute row edges of these
sub-cells in lexicographic order, including both voxel endpoints. Repeated
edges encode empty sub-cells. Source pairs are sorted within a sub-cell.
Without sub-cells, sort the pairs within the voxel. An explicit row with
`start == end` identifies an empty voxel. A triple absent from the index
identifies an unknown voxel.

**Column parts.** `dtype` is the NumPy spelling of the stored scalar type
(for example `float32`, `uint32`, `<i8` or `|u1`). Multibyte data is
little-endian and arrays are contiguous in C order. The descriptor's `shape`
is the full tensor shape. For a walker-leading column, `per_row` is true,
`shape[0]` is `n_rows` and each `rows` value is a two-integer array
`[start, end]` with the end excluded. Parts in order cover the first axis
without gaps or overlap. Each part's byte count is
`(end - start) * product(shape[1:]) * itemsize`. Shared tensors and
variable-length event records have `per_row: false`, one part with
`rows: null`, and `product(shape) * itemsize` bytes. A part's
`data_offset` is absolute from byte zero of its file, including the 8-byte
safetensors header-length word and the JSON header. To read rows
`[lo, hi)` intersecting a part, add `(lo - start) * rowbytes` to
`data_offset` and take `(hi - lo) * rowbytes`. In an older unversioned
descriptor, a single part may appear directly on the column as
`file`, `data_offset` and `nbytes`; its rows are the whole first axis
for a walker column, or `null` for a shared tensor or event record. A published part's safetensors tensor
key equals its column name. Its declared scalar dtype, part shape
and relative payload span in the safetensors header agree with the
descriptor. Publication checks those agreements, including file
bounds. A range reader can use the published descriptor to fetch the
data directly.
Tensor digests in source shard descriptors cover the contiguous tensor
payload bytes, before adding
the safetensors header. The object manifest digest binds the descriptor and source-shard digest records. Column parts have no payload digests in this profile. A local object must be read from a stable snapshot for the duration of a read.

**Grouped channels.** `band_groups` and `path_groups` contain cumulative
exclusive endpoints. Group zero starts at zero and other groups start at
the preceding endpoint. Position groups cover `compression.K`, and field
groups, when present, cover the field channel's `K`. Each group covers the half-open interval of modes or bands between its start and cumulative endpoint. A prefix of either
channel rounds up to a complete group. Float positions use
`pos_<axis>_ends` (`n_rows, 2`, start position then displacement), and
`pos_<axis>_b<g>` (`n_rows, band_count`). Field groups with no range
container use `susc_path_m<g>` (`n_rows, n_channels, mode_count`) and keep
the source component order. Position and field range containers use the
registry's fixed-width integer layouts with group indices, including its
`u<bits>` suffix for bit-packed rows. Integer field groups are named
`susc_path_dct_b<g>` with that suffix for bit-packed rows, and decode
with `susc_path_scale` in source component and mode order. The stored descriptor gives the
scalar dtype and row shape, including for whole-byte lanes. Their scale
tables, `band_block` and local-time columns retain the registry's meaning.
The columnar position and field ranges do not use the optional deflated
band-range codec. C5 has its separate piece codec.

For waveform planning, supply `meta.columnar.band_variance` or
`meta.columnar.band_variance_max`. Both use (axis, band) order. The
first gives the variance across the object. The second gives the maximum
of the within-voxel variances over populated voxels. Field planning uses
`meta.columnar.path_mode_variance` in (component, mode) order. These
statistics are separate from the stored coefficient byte layout.

**Events.** Event records are concatenated in layout row order, preserving
event order within each row. Each record column has a `count` key giving
the name of the walker-leading `<channel>_events_count` column,
one uint32 count per walker. The record columns are
`<channel>_events_t` (float64 seconds from the walk start) and
`<channel>_events_label` (int8, or int16 for a pool id above 127);
the channel is `comp` or `bound` as in §9.5.7. Rebuilt offset
arrays use int64. For row edge `r`, the record offset is the
sum of counts of rows `[0, r)`. An index row may cache these offsets in
`events[channel]`, one offset per `sub` edge (or per `start` and `end`
when there is no `sub`). Publication validation checks each cached offset against the count sum. A reader may start at the last cached offset at or
before the requested edge and sum the remaining counts. Rebuild a selected
view's event offsets by a cumulative sum of its selected row counts starting
at zero.

**Weight files.** The keys in `weights.json.files` are the logical tensor
names without a filename extension. `blocks[level][segment]` holds
`bytes` and `chunks` vectors and a `bits` matrix. `bytes` counts bytes
in the level's stream and `chunks` counts int64 entries in its table file.
The vectors start at zero, are nondecreasing, and end at the stream's
`nbytes` and the table's `nbytes / 8`, respectively. The `bits` matrix
has one row per voxel, in index order, with one lane per field. For voxel
`v`, use the half-open interval between elements `v` and `v+1` of each
vector; multiply the table interval by eight for a byte range. Offsets
inside that table slice are relative to the start of the voxel's stream
slice. The trial-count range for rows `[a,b)` is `[4*a,4*b)`; the file
descriptor has `per_row: true`, `shape: [n_rows]` and dtype `<u4`.
Segment indices are zero-based. Streams have dtype `|u1` and shape
`[nbytes]`, tables `<i8` and shape `[nbytes / 8]`, and rungs `<f8`
and their design's declared matrix shape. These whole-file arrays are
not walker-leading. All blocks in a level use its recorded `steps`
and `rho`; a producer with heterogeneous source parameters must
produce a common encoded level and account for any new rounding in
its certificate, or decline to assemble the object. A block uses
its voxel's walker count for chunking and the object's full reference
design and shares for likelihood evaluation.

#### Sanitized object inventory

The example's JSON files are `manifest.json`, `index.json`,
`partition.json`, `certificate.json` and
`expected.json`. Its binary files are
`columns/pos_x_ends.safetensors`, `columns/pos_x_b0.safetensors`,
`columns/pos_y_ends.safetensors`, `columns/pos_y_b0.safetensors`,
`columns/pos_z_ends.safetensors`, `columns/pos_z_b0.safetensors`,
`columns/row_source.safetensors` and `voxel-bound.npz`.
The fixture's virtual column names are `pos_x_ends`, `pos_x_b0`,
`pos_y_ends`, `pos_y_b0`, `pos_z_ends`, `pos_z_b0`, and `row_source`.
The example hashes complete files, except array digests, which are over
the array's contiguous little-endian bytes.

`expected.json` is the example's test oracle. It contains
`position_coefficients_first_two_rows` with `x`, `y`, `z`, and it
contains `row_source` and `row_source_in_source_order`. Those array
records give `values` (nested arrays of hexadecimal binary64 strings
or JSON integers) and `sha256`. The `voxel_bound` record contains the array records for the
recomputed `bound`, `state` and `sd_v` in each read group.
`zero_gradient_signal` gives the unit magnitude in the same form.


A reader of a columnar object refuses by name:

| refusal | condition |
|---|---|
| `columnar_file_missing` | a required file or a declared part is absent, including `certificate.json` on C5 preflight |
| `weights_column_inconsistent` | the C5 flag and `weights.json` disagree |
| `columnar_weights_absent` | a weighted read of an object declaring no C5 support |
| `columnar_weights_not_this_layout` | `weights.json` is of another format, layout, method or codec, its voxel rows or row count are not `index.json`'s, a level's fields or blocks are not one per segment and voxel, a file states no `nbytes`, or its shards are not listed in place order |
| `columnar_weights_voxel_unknown` | a voxel the index does not hold |
| `columnar_weights_voxel_without_walkers` | a voxel with no row |
| `columnar_weights_not_read` | a level or segment a block was not read for |
| `columnar_weights_voxels_empty` | a source-order read of an empty selection of voxels |
| `columnar_weights_voxel_repeated` | a voxel named twice in one selection |
| `columnar_row_source_absent` | a source-order read of an object without the `row_source` column |
| `columnar_row_source_not_a_permutation` | rows whose (shard place, index) pairs repeat, name no walker of the stated shards, or, over every voxel, are not every walker of every shard exactly once |

---

## 13. Conformance

A file is a **conformant Replay Pack** iff:

1. it is a valid safetensors file with `__metadata__.rpk` containing a JSON string whose decoded object validates against `schema/rpk_metadata.schema.json`;
2. it contains the required `positions` channel as the tensors defined by the registry for the declared representation and container, including the float or integer form of `bridge_dst`;
3. every tier flagged `true` in `replay_envelope` has all its §7 channels present and its §10 fields populated;
4. all per-walker channels share `N_w` with `positions`, and every channel the duration `T_max`;
5. `walk_params.block`, `walk_params.qv` and `fidelity` with `fidelity.terms` (§9.5.5) are present;
6. `license` and `citation` are present;
7. it carries none of the forms §9.5.1 refuses.

A **conformant columnar object** (§12.1) carries the files of §12.1; its `manifest.json` `meta` validates against `schema/rpk_metadata.schema.json#/$defs/object_meta`, which requires `fidelity.per_voxel` and excludes `fidelity.terms`; and its certificate and partition validate against the §11.3 schemas and satisfy the voxel-bound publication audit.

A **conformant replayer**:

- implements §6.1 and at least refuses cleanly for tiers it does not implement;
- decodes every codec it claims to support to the §5 channel contract before applying §6;
- refuses a pack carrying a form of §9.5.1 by name, with the instruction to re-walk it;
- MUST surface an unsupported tier or an enforced acquisition limit as a capability or domain error, and SHOULD check the additional declared limits of §11;
- admits a pack only as §11.2 states: refuses one without `fidelity.per_voxel.floor_median` and `grid` by name (`columnar_fidelity_absent`) unless the caller opts in, and then labels the plans, views and reads specified in §11.2 `uncertified pack`;
- if it offers a weighted read (C5), forms the weight of §6.9, states the read's error and refuses by the names of §6.9 and §7.1.7; it SHOULD refuse a target outside the declared range (§7.1.6).

A **conformant producer** satisfies §8 and §9.4. The publication checks
below record evidence from the producer and the release artifacts.

| Publication check | producer MUST and required evidence |
|---|---|
| C5 walk law check | §6.9. Only emit a trial record for the crossing law of §7. Exercise a walker with the supported law and reject a walk using a different law. Compare producer-recorded walker identities with the path identities (§7.1.5). |
| C5 lane overflow check | §7.1.2 and §7.1.7. Exercise the top value in each supported integer lane and the first value that would overflow it. The writer refuses the latter as `weights_codec_lane_overflow`. |
| Inherited battery check | §9.4 and §11. Verify each inheriting shard carries an explicit seven-key battery matching its measured certifier. |
| Merge battery check | §9.4 and §11. Verify compatible batteries and reject a merge with a missing or mismatched battery before it emits a pack. |
| Per-voxel publication check | §11.1, §11.3 and §12.1. Verify both per-voxel keys and run the five voxel-bound audit checks in §11.3, including manifest binding, published figures and the bit-for-bit recomputations of the bound and walker-budget evidence. Apply the shard re-fold check when the optional set ships. |

Conformance is layered: a producer MAY implement only C0; a replayer MAY implement only C0; they still interoperate on C0.

---

## 14. Versioning and extensibility

- `rpk_schema_version` is semantic. **Minor** bumps add OPTIONAL channels/keys; a replayer MUST ignore unrecognized channels and keys in extensible metadata. Closed records, including the C5 header (§7.1.3) and certificate records (§11.3), reject unknown keys. **Major** bumps may change required semantics.
- New channels intended for later standardization SHOULD be introduced under the `x_` prefix first.
- New tiers extend the table in §7 without altering existing tiers.
- **Recognized extensions** (permitted by the invariant, not yet standardized):
  - **Transmit-field (`B1+`) inhomogeneity.** Within a single substrate `B1` is uniform — it varies on the RF-wavelength (cm) scale, far larger than a μm–mm pack — so it is **not** a stored map but a **scalar flip-angle knob** `α → κ_B1·α` on the vector-Bloch path (§6.5), the transmit-side analog of the `B0` *field-strength* scalar (not of the susceptibility map). Uniform pulses are already replay knobs (§6.6); the knob adds only the inhomogeneity scale. When packs are tiled into a **mesoscopic voxel grid** (a brain-sized volume), `B1` inhomogeneity becomes a **per-voxel scalar map** — one `κ_B1` per voxel position, applied uniformly inside each voxel's substrate — which is a property of the *assembly*, not of a single pack.
  - a fully general per-voxel rank-2 **susceptibility-tensor** field (§5.2, §6.4). The `0.2.0` `susc_field_basis` (§6.4.1) already covers an isotropic source plus a single rank-2 anisotropic director (the myelin case) for arbitrary morphology; the open extension is a spatially-varying full tensor;
  - membrane **permeability/crossing** outside a trial record's declared range, or on a pack without one (§7, §7.1.6).

---

## 15. Security considerations

A pack carries data only. Safetensors executes no code on load, and the metadata and Croissant sidecar are inert JSON. Replayers MUST NOT `eval`/`exec` any pack content. Field-basis and band arrays are bounded numeric data; a replayer SHOULD sanity-check shapes against `walk_params` before allocating.

---

## 16. References

- RFC 2119 — Key words for requirement levels.
- safetensors — https://github.com/huggingface/safetensors
- Croissant (MLCommons) — http://mlcommons.org/croissant/
- This document is the citable, versioned reference for the format; its Zenodo DOI ([10.5281/zenodo.21692505](https://doi.org/10.5281/zenodo.21692505)) establishes priority on the format and infrastructure.

---

## Appendix A. Minimal conformant pack (Tier C0)

Arrays: `pos_x`, `pos_y`, `pos_z`, each `(N_w, K + 2)` float32.
Metadata: `rpk_schema_version`, `id`, `walk_params{n_walkers,T_max,diffusivity,seed,block,qv}`, `compression{method:"bridge_dst",K,walker_preserving:true}`, `replay_envelope{gradient:true, ...all others false...}`, `fidelity{err_max,floor_max,terms{truncation,quadrature{positions}}}` (with OPTIONAL `battery` for a standalone pack), `license`, `citation`.
Replay: §6.1 only. This is the floor of interoperability — a walk and nothing else — and every richer pack is this plus declared channels. See `examples/`.
