# Modal decomposition (POD and DMD)

`sequence_pod` and `sequence_dmd` find the few spatial patterns a transient result is made of. POD (proper orthogonal decomposition) gives the orthonormal modes that hold the most energy. DMD (dynamic mode decomposition) gives modes that each grow, decay and oscillate at one rate, with those rates. Both read the steps one at a time, so a run of a thousand volume meshes never has to fit in memory.

```python
import meshioplusplus as mp

pod, report = mp.sequence_pod("wake_*.vtu", "U", num_modes=8, return_report=True)
report["captured_energy"]                       # 0.997
pod.point_data["pod:mode_0"]                    # the most energetic pattern
pod.field_data["pod:time_coefficients"]         # (steps, modes)

dmd = mp.sequence_dmd("wake_*.vtu", "U", rank=6)
dmd.field_data["dmd:frequencies"]               # cycles per unit time
dmd.field_data["dmd:growth_rates"]
```

The source is a glob, a list of files, a multi-step file, a `TimeSeries`, or meshes in memory (a list of meshes or of `(time, mesh)` pairs). Every step must have the first step's points and cells. From the native bindings it is an open `mio_sequence`; in WASM, an array of meshes.

## The inner product

Both work in `⟨a, b⟩ = Σ mᵢ aᵢ·bᵢ` with `m` the lumped mass: each cell's measure shared equally among its nodes, or the cell's own measure for a cell field. A mode then does not depend on how finely each region is meshed. `mass_weighted=False` is the plain sum over nodes.

## POD

`u(x, tⱼ) = mean(x) + Σₖ aₖ(tⱼ) φₖ(x)`, the modes `φₖ` in descending order of energy. Two routes lead to the same modes:

- **`snapshots`** ([Sirovich 1987](./references.md#sirovich-1987)) diagonalises the matrix of the inner products between steps. It reads the run in tiles of `max_snapshots` steps, so a run longer than that is read about `steps / max_snapshots` times over.
- **`randomized`** ([Halko, Martinsson and Tropp 2011](./references.md#halko-et-al-2011)) sketches the space the steps span with `num_modes + oversampling` seeded random combinations and refines it `power_iterations` times. It reads each step `2 + power_iterations` times however long the run is, and is accurate when the energies fall off past the modes asked for.

`auto` takes the snapshots up to `4 × max_snapshots` steps and the sketch beyond. A run of at most `max_snapshots` steps is read once and kept.

The result is the first step's geometry with:

| Array | Meaning |
| --- | --- |
| `pod:mean`, `pod:mode_<k>` | at the field's location |
| `field_data["pod:singular_values"]` | `σₖ`, `K` values |
| `field_data["pod:energy_fraction"]` | `σₖ² / Σσ²` |
| `field_data["pod:time_coefficients"]` | `aₖ(tⱼ)`, steps × modes |
| `field_data["pod:times"]` | the time of each step |

| Option | Default | Meaning |
| --- | --- | --- |
| `field` | required | The numeric array to decompose. |
| `location` | `"point"` | "point" or "cell". |
| `num_modes` | `10` | Modes to return at most. |
| `method` | `"auto"` | "auto", "snapshots" or "randomized". |
| `oversampling` | `10` | Extra directions of the randomized sketch. |
| `power_iterations` | `1` | Passes that refine the sketch. |
| `seed` | `0` | Seed of the sketch. |
| `max_snapshots` | `64` | The most steps held in memory at once. |
| `subtract_mean` | `True` | Decompose the fluctuation about the mean. |
| `mass_weighted` | `True` | Weigh by the lumped mass. |

| Report field | Meaning |
| --- | --- |
| `num_steps` | Steps of the sequence. |
| `num_modes` | Modes returned. |
| `num_reads` | Steps read, repeats included. |
| `total_energy` | The squared norm of all steps. |
| `captured_energy` | The share of it the modes hold. |
| `method` | The route taken: `"snapshots"` or `"randomized"` (the C report has the flag `randomized`). |

## DMD

The best linear map from each step to the next, `x_(j+1) = A xⱼ`, found from its action on the POD subspace (the exact DMD of [Tu et al. 2014](./references.md#tu-et-al-2014)): `u(x, t) = Σₖ bₖ φₖ(x) μₖ^((t − t₀)/Δt)`. The steps must be evenly spaced.

**`delays` matters.** A linear map can carry only as many oscillations as the steps have independent directions. A travelling wave has two patterns, a sine and a cosine, and comes out right with the default. A standing wave `cos(ωt) f(x)` has one pattern and needs two, so with `delays=1` its frequency is wrong and `residual` is large. `delays=2` stacks two consecutive steps into one state, which supplies the missing direction. Raise it when `residual` is not small.

| Array | Meaning |
| --- | --- |
| `dmd:mode_<k>_real`, `dmd:mode_<k>_imag` | at the field's location, by descending amplitude |
| `field_data["dmd:eigenvalues_real"]`, `["dmd:eigenvalues_imag"]` | `μₖ` |
| `field_data["dmd:growth_rates"]` | `ln‖μₖ‖ / Δt`, negative for a decay |
| `field_data["dmd:frequencies"]` | `arg(μₖ) / (2πΔt)`, in cycles per unit time |
| `field_data["dmd:amplitudes"]` | `bₖ` |

The modes have unit mass norm and are rotated so that every amplitude is real and not negative. A complex mode comes with its conjugate next to it, the positive frequency first. The amplitudes are the least-squares fit to every step, and `sparsity` keeps only the modes that matter ([Jovanović, Schmid and Nichols 2014](./references.md#jovanovic-et-al-2014)). `subtract_mean` fits the fluctuation about the mean, returned as `dmd:mean`; by default the mean flow is itself a mode, with `μ = 1`.

| Option | Default | Meaning |
| --- | --- | --- |
| `field` | required | The numeric array to decompose. |
| `location` | `"point"` | "point" or "cell". |
| `rank` | `0` | The rank of the linear map; 0 is every direction above `tolerance`. |
| `tolerance` | `1e-10` | The smallest singular value kept, over the largest. |
| `delays` | `1` | Consecutive steps stacked into one state. |
| `sparsity` | `0.0` | 0 keeps every mode, towards 1 fewer. |
| `time_step` | `0.0` | The spacing of the steps; 0 takes it from their times. |
| `method` | `"auto"` | "auto", "snapshots" or "randomized". |
| `oversampling` | `10` | Extra directions of the randomized sketch. |
| `power_iterations` | `1` | Passes that refine the sketch. |
| `seed` | `0` | Seed of the sketch. |
| `max_snapshots` | `64` | The most steps held in memory at once. |
| `max_directions` | `64` | The largest subspace when `rank` is 0. |
| `subtract_mean` | `False` | Fit the fluctuation about the mean. |
| `mass_weighted` | `True` | Weigh by the lumped mass. |

| Report field | Meaning |
| --- | --- |
| `num_steps` | Steps of the sequence. |
| `rank` | The rank of the linear map. |
| `num_modes` | Modes kept. |
| `num_reads` | Steps read, repeats included. |
| `time_step` | The spacing of the steps. |
| `residual` | The relative error of the reconstruction. |

## Results

A synthetic wake of 200 steps, a mean flow and two modes that decay at different rates while they turn at the same frequency:

- `sequence_pod` finds the two modes, orthonormal in the mass of the mesh to 1e-13, that hold all the energy to 1e-15. The two methods give the same singular values to 1e-10.
- `sequence_dmd(rank=5, delays=2)` finds the decay rates and frequencies to 1.2e-13 and rebuilds the run to 8e-14. With `delays=1` the two modes of one frequency cannot be told from a single standing wave.

![Two POD modes of a transient and their coefficients](/images/math_pod.png)

The notebook [`106_math_on_meshes.ipynb`](https://github.com/loumalouomega/meshioplusplus/blob/master/example/python/106_math_on_meshes.ipynb) draws it.

## Everywhere else

### `sequence_pod`

| Surface | Call |
| --- | --- |
| Python | `sequence_pod(source, field, *, location="point", num_modes=10, method="auto", oversampling=10, power_iterations=1, seed=0, max_snapshots=64, subtract_mean=True, mass_weighted=True, times=None, time_from="auto", file_format=None, sort="numeric", return_report=False)` |
| Both CLIs | `meshioplusplus pod 'out_*.vtu' OUT --field U [--location NAME] [--num-modes N] [--method NAME] [--oversampling N] [--power-iterations N] [--seed N] [--max-snapshots N] [--no-subtract-mean] [--no-mass-weighted] [--input FILE] [--time-from WHERE] [--times T,T,...] [--json]` |
| C | `mio_sequence_pod_opts_init(&o); o.field = "U"; mio_mesh* out = mio_sequence_pod(sequence, &o, &report);` |
| Fortran | `out = seq%pod('U', report=rep, stat=ierr)` |
| Julia | `r = sequence_pod(seq, "U"; kwargs...)`; `r.mesh`, ... |
| R | `r <- mio_sequence_pod(seq, "U", ...)`; `r$mesh`, ... |
| Octave / MATLAB | `r = mio.sequence_pod(seq, 'U', 'name', value, ...)`; `r.mesh`, ... |
| Rust | `sequence.pod(&SequencePodOptions { field: "U", ..Default::default() })?` |
| WASM | `m.sequencePod([mesh, ...], {field: 'U'})` over meshes in memory, `times` their times |
| MCP | tool `sequence_pod(output_path, field, input_pattern, ...)` |

### `sequence_dmd`

| Surface | Call |
| --- | --- |
| Python | `sequence_dmd(source, field, *, location="point", rank=0, tolerance=1e-10, delays=1, sparsity=0.0, time_step=0.0, method="auto", oversampling=10, power_iterations=1, seed=0, max_snapshots=64, max_directions=64, subtract_mean=False, mass_weighted=True, times=None, time_from="auto", file_format=None, sort="numeric", return_report=False)` |
| Both CLIs | `meshioplusplus dmd 'out_*.vtu' OUT --field U [--location NAME] [--rank N] [--tolerance X] [--delays N] [--sparsity X] [--time-step X] [--method NAME] [--oversampling N] [--power-iterations N] [--seed N] [--max-snapshots N] [--max-directions N] [--subtract-mean] [--no-mass-weighted] [--input FILE] [--time-from WHERE] [--times T,T,...] [--json]` |
| C | `mio_sequence_dmd_opts_init(&o); o.field = "U"; mio_mesh* out = mio_sequence_dmd(sequence, &o, &report);` |
| Fortran | `out = seq%dmd('U', report=rep, stat=ierr)` |
| Julia | `r = sequence_dmd(seq, "U"; kwargs...)`; `r.mesh`, ... |
| R | `r <- mio_sequence_dmd(seq, "U", ...)`; `r$mesh`, ... |
| Octave / MATLAB | `r = mio.sequence_dmd(seq, 'U', 'name', value, ...)`; `r.mesh`, ... |
| Rust | `sequence.dmd(&SequenceDmdOptions { field: "U", ..Default::default() })?` |
| WASM | `m.sequenceDmd([mesh, ...], {field: 'U'})` over meshes in memory, `times` their times |
| MCP | tool `sequence_dmd(output_path, field, input_pattern, ...)` |

Neither has a pipeline step, since a pipeline handles one mesh or maps over the steps, and neither has a numpy twin. The random sketch is seeded, so a result is the same on every backend and thread count.
