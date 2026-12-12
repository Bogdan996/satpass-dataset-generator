# Configuration Reference (YAML)

Full description of all sections in `configs/generator_config.yaml`.

## `station` — observation station coordinates

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `lat_deg` | float | 55.7558 | Station geodetic latitude (degrees) |
| `lon_deg` | float | 37.6173 | Station geodetic longitude (degrees) |
| `alt_km` | float | 0.156 | Station altitude above WGS84 ellipsoid (km) |

## `threshold_deg` — visibility threshold

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `threshold_deg` | float | 5.0 | Minimum elevation (°) to consider satellite visible |

## `n_obs_per_pass` — anchors per pass

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `n_obs_per_pass` | int | 60 | Number of uniformly distributed observation points per pass |

## `window_days` — pass search window

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `window_days` | float | 2.0 | Full window range around TLE epoch (±1 day by default) |

## `window_center_offset_days` — window center offset

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `window_center_offset_days` | float | 0.0 | Window center offset relative to TLE epoch (days) |

## `leo_filter` — orbit class filter

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | bool | true | Enable filter |
| `min_mean_motion` | float | 11.25 | Minimum mean motion (revolutions/day) |
| `max_ecc` | float | 0.30 | Maximum eccentricity |
| `min_perigee_km` | float | 160.0 | Minimum perigee (km) |
| `max_apogee_km` | float | 2000.0 | Maximum apogee (km) |

Disable (`enabled: false`) if you need all orbit classes (LEO/MEO/GEO/HEO).

## `observation_noise` — noise on anchor angles

Added to Az/El **before** computing derivatives and track compression.

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | bool | false | Enable noise |
| `az_sigma_deg` | float | 0.5 | Azimuth σ (deg) |
| `el_sigma_deg` | float | 0.5 | Elevation σ (deg) |
| `derivative_dt_sec` | float | 0.1 | Step for finite-difference derivatives (s) |
| `distribution` | str | "gaussian" | Only `gaussian` supported |
| `seed` | int | 42 | Noise seed; deterministic per `(tle_index, pass_index)` |

## `observation_noise.passive` — passive noise (60×5 s window pilot W-IN/W-OUT)

Realistic radio-electronic noise for the W-IN/W-OUT window pilot.

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | bool | false | Enable passive noise |
| `el_dependent` | bool | true | White noise grows toward horizon ~ 1/sin(el) |
| `el_dep_k` | float | 0.5 | Elevation-dependence coefficient |
| `el_floor_deg` | float | 5.0 | Minimum elevation for scaling |
| `bias_sigma_deg` | float | 0.2 | Per-pass constant bias (deg) |
| `ou_sigma_deg` | float | 0.2 | OU process σ (deg) |
| `ou_tau_s` | float | 5.0 | OU correlation time (s) |
| `rfi_rate` | float | 0.015 | RFI impulse outlier fraction |
| `rfi_scale_deg` | float | 5.0 | RFI amplitude (deg) |
| `gap_mean_per_pass` | float | 1.0 | Average number of gaps per pass |
| `gap_min_s`, `gap_max_s` | float | 0.5 / 3.0 | Gap duration (s) |

## `track_compression` — track compression (direction A)

Robust Huber fit of raw 10 Hz stream into smoothed ECI LOS.

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | bool | false | Enable track compression |
| `sample_dt` | float | 0.1 | Raw stream sampling (s) |
| `window_sec` | float | 5.0 | Main fit window width (s) |
| `window_sec_list` | list | [] | Additional windows (e.g. [10.0, 20.0]) |
| `poly_order` | int | 2 | Polynomial degree (2 = quadratic) |
| `huber_iters` | int | 3 | Huber IRLS iterations |
| `huber_c` | float | 1.345 | Huber parameter |
| `min_window_samples` | int | 8 | Minimum samples in window |

Works only when `observation_noise.enabled: true`.

## `window_pilot` — 60×5 s window pilot (W-IN/W-OUT)

For training denoising filter network.

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | bool | false | Enable window pilot |
| `mode` | str | "passive" | `passive` \| `white` \| `clean` |
| `passes_per_file` | int | 200 | Windows per .npz file |

## `observation_arc` — observation arc selection (optional)

Controls how visible passes are turned into observation arcs. Omitting the block
is equivalent to `mode: rise_set`.

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `mode` | str | "rise_set" | `rise_set` (normal passes) \| `auto` (passes, else continuous visibility) \| `continuous` |
| `max_arc_duration_seconds` | float | 0 (no cap) | Cap for long visibility intervals, split into arcs |
| `min_arc_duration_seconds` | float | 0 | Drop arcs shorter than this |
| `arcs_per_long_visibility` | int | 1 | Arcs sampled from one long visibility interval |
| `scan_step_seconds` | float | 300 | Coarse scan step for continuous visibility |
| `continuous_visibility_enabled` | bool | true | Allow `auto` fallback to continuous visibility (GEO-like objects) |

CLI overrides: `--output-dir` replaces `output.dir`, `--workers` replaces
`runtime.workers` (0 = CPU count), `--max-satellites` replaces
`runtime.max_satellites`. See `python -m satpass_gen.generate_dataset --help`.

## `output` — output chunks

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `dir` | str | "outputs" | Directory for parquet files |
| `prefix` | str | "sat_passes_chunk" | File name prefix |
| `max_chunk_rows` | int | 245000 | Rows per parquet file |

## `runtime` — execution parameters

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `workers` | int | 16 | Number of processes (0 = auto by CPU) |
| `seed` | int | 42 | Main generation seed |
| `max_satellites` | int | 20000 | Satellite limit (None = all) |
| `save_state_every` | int | 500 | Checkpoint every N satellites |

## Minimal Config Example

```yaml
station:
  lat_deg: 55.7558
  lon_deg: 37.6173
  alt_km: 0.156

threshold_deg: 5.0
n_obs_per_pass: 60
window_days: 2.0

leo_filter:
  enabled: true

observation_noise:
  enabled: false

output:
  dir: outputs
  prefix: sat_passes_chunk
  max_chunk_rows: 245000

runtime:
  workers: 8
  seed: 42
  max_satellites: 100
```
