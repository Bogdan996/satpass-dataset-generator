# Single-Satellite Pipeline Architecture

The pipeline processes each satellite from the TLE file independently. Workers run in parallel
over TLE shards.

## Processing Stages for One Satellite

```
TLE pair
    │
    ▼
1. Satrec.twoline2rv(L1, L2)  — TLE parsing (sgp4)
    │
    ▼
2. orbit_filter.is_leo(sat)   — LEO filter (optional, based on Kepler elements)
    │
    ▼
3. passes.find_observation_arcs(...) — search for rise/culminate/set within ±window_days
                                (rise_set by default; port of skyfield, C-accelerated brackets/extrema)
    │
    ▼
4. build_rows.build_all_pass_rows(...) — assemble n_obs points per pass:
      a) sgp4_array — states (r, v) at anchor epochs
      b) compute_obs (C) — Az/El, sidereal_seconds, sin/cos
      c) finite differences — 1st and 2nd order derivatives
      d) sgp4_array — forward targets (+1h … +10min)
      e) observed-arc geometry (ECEF→ECI LOS)
      f) optional: observation_noise (noise on anchors)
      g) optional: track_compression (Huber fit of raw 10 Hz stream)
    │
    ▼
5. Write rows to parquet chunk (max_chunk_rows rows per file)
    │
    ▼
6. Atomic worker state checkpoint (resume support)
```

## Modules and Their Roles

| Module | Responsibility |
|--------|----------------|
| `generate_dataset.py` | Orchestrator: TLE scanning, sharding, multiprocessing Pool, chunk writing, resume, SIGINT |
| `build_rows.py` | Assemble 91 columns per pass: noise, derivatives, fit-track, forward targets, observed-arc |
| `passes.py` | Visible-pass search (rise/set), continuous-visibility support (GEO) |
| `geometry.py` | WGS84 station → ECEF, satellite elevation function over station |
| `orbit_filter.py` | LEO filter by a/e/perigee/apogee from TLE |
| `state.py` | Atomic JSON worker checkpoints (temp + os.replace) |
| `ckernels_loader.py` | ctypes wrapper over `ckernels.dll` |
| `c/*.c` | C cores: GMST, Az/El, search, fit, RNG, sampler, J2 propagator |

## Native (C) Kernels (via ctypes)

| Function | Description |
|----------|-------------|
| `gmst1982` | Greenwich Mean Sidereal Time angle |
| `azel_teme` | Satellite azimuth/elevation (TEME) over station (ECEF) |
| `compute_obs` | Combined call: GMST + Az/El + sidereal + sin/cos in one ctypes call |
| `alt_only` | Elevation only (for pass search) |
| `find_brackets` / `find_threshold_crossings` / `identify_maxima` | Bracket and extrema search (port of skyfield searchlib) |
| `generate_batch_v2` | Batch pass generation (C generator) |
| `propagate_j2` | J2 propagator (RK4) |

## Two Schemas — Do Not Confuse Them

* **TLE pipeline (this tool's CLI):** 91-column parquet schema from `build_rows.py`.
* **Synthetic C batch generator** (`ckernels_loader.generate()` → `generate_batch_v2`):
  a separate 90-column row layout (`GEN_N_COLS` in `generator.h`, first two entries
  unused) used only by that experimental API. The CLI never calls it; do not mix
  the two layouts when consuming data.

## Performance

The bottleneck is `sgp4_array` (native C++, ~26% of time). Optimisations:
* `compute_obs` — GMST + Az/El + sidereal in a single ctypes call.
* sgp4 batching: 2 calls per satellite instead of 2×n_passes.
* Manual finite differences instead of `np.gradient` (~8× faster for n=60).

## Checkpoint Format

File `_state_{worker_id}.json`:
```json
{
  "next_tle_index": 1234,
  "chunk_seq": 5,
  "done": false,
  "stats": { "processed": 1234, "passes": 567, "rows": 34020, ... }
}
```

## Determinism

All random quantities (noise, track-fit) are deterministic via `SeedSequence`
derived from `(seed, tle_index, pass_index)`. With identical inputs and seed,
the output is bit-for-bit identical.

## Units — Read Before Consuming the Dataset

Derivative units depend on the mode, and the schema mixes them:

* **Clean mode** (`observation_noise.enabled: false`): derivatives are computed on
  the anchor grid in **deg/min** (and deg/min² for second derivatives).
* **Noisy mode** (`observation_noise.enabled: true`): derivatives come from local
  finite differences on the raw stream in **deg/s** (and deg/s²).

Consumers must normalize per dataset (the training pipeline this generator was
extracted from does min-max scaling) and must not mix clean and noisy chunks
without converting units. The `sin_*`/`cos_*` encodings of rates are legacy
feature encodings, not physical angles.
