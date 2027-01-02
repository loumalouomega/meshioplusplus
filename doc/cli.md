# CLI Reference

The `meshioplusplus` command-line tool is installed alongside the Python package.

```
meshioplusplus --version
meshioplusplus --help
meshioplusplus <subcommand> --help
```

`python -m meshioplusplus` runs the same command line, for an environment whose scripts are not on `PATH`.

The same verbs are also available as a **standalone native C++ binary** that needs no Python interpreter and no pybind11 extension — see [Native CLI (C API)](./c_api.md#native-command-line-binary) for how to build it (`build/configure.sh --cli --build`), or download a ready-to-run, statically-linked build for Linux/macOS/Windows from the [GitHub Releases](https://github.com/loumalouomega/meshioplusplus/releases) page. It has no Python fallback for formats whose C++ reader raises. Named sets are [regions](./regions.md) in the core: `info` prints them, `diff` compares them, and single-mesh `convert -s/-d` converts point/cell sets↔scalar integer data. Neither conversion flag combines with selective reads or sequences; use the pipeline `SetsToData` / `DataToSets` steps instead. Everything below otherwise applies identically to both, except for the verbs each section marks **Python only**: the `grid-*` family, `subsample`, `proximity-graph`, `predict`, `guard-fit`/`guard-check` and `dataset` have no native binary counterpart (the native binary does have a `surface` alias for `extract-surface`, not documented as its own section since it behaves identically).

---

## Coming from meshio {#coming-from-meshio}

Every call of upstream meshio 5.3.5's command line runs unchanged with `meshioplusplus` in place of `meshio`, in both CLIs: the verbs `convert` (`c`), `info` (`i`), `ascii` (`a`), `binary` (`b`), `compress` and `decompress` with their options and short options, `--version` and `--help`. Checked in January 2027 by running 108 calls through upstream, the Python CLI and the native one and comparing exit status and the mesh written. What differs:

- `ascii`, `binary` and `compress` keep a Gmsh `.msh` file a Gmsh file. Upstream takes the first format of the extension and rewrites it as Ansys Fluent, without its data.
- `--float-format` on a writer that takes none is a note, where upstream ends with a `TypeError`.
- Upstream's `compress` and `decompress` fail on some CGNS and H5M files that these verbs rewrite.
- The sizes and some encodings of the files differ: XDMF and VTU headers, for instance.

meshio has no `increase-order` or `decrease-order` verb; here they are `meshioplusplus convert-cells`.

## meshioplusplus convert

Convert a mesh file from one format to another.

Every verb that reads a mesh reads it compressed too: `convert cube.msh.gz cube.vtu` strips `.gz`, `.bz2`, `.xz`, `.zst` or a single-member `.zip` to infer the format, in both CLIs ([compressed files](formats.md#compressed-files)).

The Python CLI also reads URLs (`meshioplusplus convert https://example.org/cube.vtu cube.msh`, `s3://...`) with the optional fsspec; the native CLI reads local paths, by decision ([remote files](formats.md#remote-files)).

```
meshioplusplus convert [options] INFILE OUTFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--input-format FORMAT` | `-i` | Force input format (skip extension detection) |
| `--output-format FORMAT` | `-o` | Force output format |
| `--ascii` | `-a` | Write ASCII variant (default: binary where available) |
| `--compression gzip` | | Gzip every file of an OpenFOAM case (`points.gz`, `faces.gz`, ..., as `writeCompression on` does; [OpenFOAM](formats/openfoam.md#compressed-cases)); any other output format, a sequence, and `--appended` are errors. Combines with `--ascii` |
| `--share-faces` | | Store a polyhedron face shared by two cells once (`.vtu` and `.vtkhdf`, see [VTU](formats/vtu.md#polyhedra)): a smaller file that older VTK readers do not know. Any other output format, a sequence and `--compression` are errors; combines with `--ascii` and `--appended` |
| `--appended` | | Write a `.vtu`'s arrays as raw binary in one `<AppendedData>` section, no base64 (see [VTU](formats/vtu.md)); any other output format is an error (a series output such as `.pvd`/`.pvtu`/`.pvtp` included, since its pieces are not named `vtu`), and it is mutually exclusive with `--ascii` |
| `--float-format FMT` | `-f` | Float format string for ASCII output (default: `.16e`) |
| `--sets-to-int-data` | `-s` | Convert point/cell sets to integer data arrays |
| `--int-data-to-sets` | `-d` | Convert integer data arrays to point/cell sets |
| `--json` | | Print a JSON summary of what was written (see [JSON output](#json-output)) |

**CAD geometry** — a [Kratos CAD JSON](formats/cad_json.md), STEP or IGES input converted to a `.cad.json` output carries its B-rep (the NURBS faces, trimming loops and edges) rather than its sampling, in both CLIs: `meshioplusplus convert part.step part.cad.json` turns a CAD model into Kratos IGA geometry (STEP and IGES reading needs the OpenCASCADE backend, which the release binaries and the wheels include).

**Transient sequences** — treat a set of files, or the steps inside one file, as one dataset (see [sequences](sequences.md)):

| Option | Description |
|--------|-------------|
| `--input FILE` | An extra input file, appended after `INFILE`; repeatable |
| `--times T1,T2,...` | Explicit per-step times; the count must match |
| `--time-from WHICH` | `auto` (default), `file`, `filename` or `index` |
| `--sequence` | Force sequence handling |
| `--no-sequence` | Force single-file handling (for a filename containing `*` or `{step}`) |

```bash
meshioplusplus convert 'out_*.vtu' series.xdmf          # fan-in (quote the glob!)
meshioplusplus convert series.xdmf 'step_{step}.vtu'    # fan-out
meshioplusplus convert a.vtu --input b.vtu out.xdmf     # pre-expanded argv
```

**Quote the pattern.** A shell expands `out_*.vtu` before the CLI sees it, so the unquoted form arrives as a dozen positionals and fails on the argument count; use `--input` when something else has already expanded the glob.

Ordering is natural-numeric, so `out_10.vtu` follows `out_9.vtu`. A multi-step input aimed at a single-step output is an **error** naming `{step}` and `--time-step`, never a silent write of step 0 — pass `--time-step=N` when you genuinely want one step.

**Data-driven colouring** (SVG/TikZ/glTF output only):

| Option | Description |
|--------|-------------|
| `--color-by NAME` | `point_data` or `cell_data` array to colour the faces by |
| `--component I` | Component of a multi-component array (default: its magnitude) |
| `--cmap NAME` | `viridis` (default), `coolwarm`, `turbo`, `magma`, `inferno`, `plasma`, `grey` or `synthwave` (an original neon palette for the [synthwave theme](tui.md#the-synthwave-theme), not perceptually uniform), or a reversed `_r` variant of any |
| `--vmin V` / `--vmax V` | Colour range (default: the drawn faces' finite range) |
| `--nan-color C` | Colour for NaN/infinite values (default: `#808080` / `gray`) |
| `--colorbar` | Append a gradient bar with min/max labels (SVG/TikZ only) |

Point data colours a face by the mean of its corner values, cell data by its owning cell's value — for a volume mesh, found through the skin's `surface:parent_cell` provenance. For glTF output the array is baked into the linear `COLOR_0` vertex colour of the exported surface — point data per vertex, cell data per triangle — and the material becomes unlit; see [glTF](./formats/gltf.md). `--color-by` with any other output format is an error, as is any of the modifier flags without `--color-by`. See the [SVG](./formats/svg.md#data-driven-colouring) and [TikZ](./formats/tikz.md) format pages for the full semantics.

**glTF output options** (`.glb`/`.gltf` only; either is an error for any other output format):

| Option | Description |
|--------|-------------|
| `--split-angle DEG` | Duplicate vertices where the surface creases by more than `DEG` degrees, `0` to `180` (default `30`) |
| `--up-axis {auto,x,y,z}` | The source axis that points up (default `auto`: `y` for a flat mesh, else `z`) |
| `--compression meshopt` | Lossless [meshopt compression](./formats/gltf.md#compression), in a build with meshoptimizer |

**Examples:**

```sh
meshioplusplus convert mesh.msh mesh.vtu
meshioplusplus convert -i gmsh -o vtk mesh.msh mesh.vtk
meshioplusplus convert --ascii mesh.msh mesh.vtu
meshioplusplus convert --sets-to-int-data mesh.inp mesh.xdmf
meshioplusplus convert mesh.msh skin.stl   # volume mesh -> boundary-skin STL

# colour a vector figure by a field
meshioplusplus convert mesh.vtu figure.svg --color-by temperature --colorbar
meshioplusplus convert mesh.vtu figure.tikz --color-by damage --cmap coolwarm \
    --vmin 0 --vmax 1

# a web-native surface (glTF), coloured by a field
meshioplusplus convert result.vtu result.glb --color-by temperature --cmap turbo
meshioplusplus convert part.vtu part.glb --split-angle 45 --up-axis z
```

Converting a 3D volume mesh to STL, PLY or glTF writes its extracted boundary skin (the writers' default — see [Skin extraction](./extract_skin.md)); converting to SVG or TikZ renders it with the default isometric camera.

## Shell completions

Both CLIs write a completion script for bash, zsh or fish, generated from their own argument parsers, so it lists exactly the verbs and options that binary has: the Python CLI's from its argparse tree, the native CLI's from the option table each verb hands its parser.

```sh
meshioplusplus completion bash > ~/.local/share/bash-completion/completions/meshioplusplus
meshioplusplus completion zsh  > "${fpath[1]}/_meshioplusplus"     # then: autoload -U compinit && compinit
meshioplusplus completion fish > ~/.config/fish/completions/meshioplusplus.fish
```

The first word completes to a verb (or an alias such as `c`), the next to the sub-verbs of `data` and `dataset` and to the shells of `completion`, a word starting with `-` to the verb's options, and anything else to file names. Regenerate the script after upgrading, since the verbs follow the release.

---

## JSON output

Every verb that prints a report takes `--json`: `info` (with or without `--fast`), `quality`, `check`, `check-conformity`, `check-tetrahedra`, `diagnose`, `split-non-manifold`, `fill-holes`, `fix-cell-orientation`, `stitch`, `remove-degenerate-faces`, `resolve-self-intersections`, `wrap`, `repair-ladder`, `find-intersections`, `thickness`, `deviation`, `deviation-regions`, `exaggerate`, `colorize`, `diff`, `convert`, `stats`, `regions`, `data info`, `data integrate`, `pipeline`, `feature-edges`, `segment`, `refine-patches`, `fit-primitives`, `tessellate`, `region-adjacency`, `find-interface`, `contact-pairs`, `split-interface`, `hausdorff`, `periodic`, `graph`, `geodesic`, `parameterize`, `eigenmodes`, `morph`, `untangle`, `metric`, `coordinates`, `hull`, `delaunay`, `point-normals`, `filter-points`, `mass`, `cast-rays`, `locate`, `reconstruct`, `fit-curves`, `silhouette`, `step-elements`, `measure`, `align-datums`, `remove-islands`, `flip-normals`, `clip`, `offset-surface`, `thicken`, `hollow`, `face-support`, `fit-cad-iterate`, `constrain-primitives`, `recognize-holes`, `profile-solid`, `register`, `register-landmarks`, `auto-align`, `symmetry-plane`, `agglomerate` and `resample`, and the Python-only `guard-check`, `grid-spectrum` and `dataset list`. The output is always strict JSON — a non-finite number is `null`, never a bare `NaN` — and both CLIs print **the same shape** for every verb they share: the same keys, strings, integers, booleans and nulls, and floats that round-trip (`tests/python/test_cli_json.py` holds the shared reports to it). The shapes are the Python API's own reports:

| Verb | JSON |
|---|---|
| `info --fast` | `read_metadata`'s dict: `num_points`, `point_dim`, `num_cells`, `cell_blocks` (`type`, `num_cells`, `nodes_per_cell`, `ragged`), the three `*_data_names`, `format`, `time_values`, `regions`, `provenance`, `provenance_recognised`, `fell_back_to_full_read`, and `bbox_min`/`bbox_max` when the header gives them |
| `info` | the same counts and names from a full read, plus `consistent` and `num_unused_points` (`null` when inconsistent) |
| `quality` | `compute_quality`'s dict without the per-cell arrays |
| `check` | `check_quality`'s dict: `passed`, the counts and `checks` |
| `check-conformity` | `check_conformity`'s report: `dimension`, the six counts, `conforming`, `interface_mode` and `warnings` |
| `check-tetrahedra` | `check_tetrahedra`'s report: `num_tetrahedra`, `num_inverted`, `num_degenerate`, `num_overlaps`, `min_volume`, `max_volume`, `valid` and `warnings` |
| `diagnose` | [`diagnose`](./diagnose.md)'s report: `verdict`, `surface`, `volume`, `quality`, `examples`, `skipped`, `warnings`; byte-identical between the two CLIs |
| `split-non-manifold` | `num_non_manifold_edges_before`, `num_non_manifold_vertices_before`, `num_non_manifold_edges_after`, `num_non_manifold_vertices_after`, `num_vertices_split`, `num_points_added`, `num_edges_cut`, `defects_remain`, `examples`, `skipped`, `warnings`; byte-identical between the two CLIs |
| `fill-holes` | `num_holes`, `num_holes_filled`, `num_holes_skipped`, `num_faces_added`, `num_points_added`, `num_boundary_edges_before`, `num_boundary_edges_after`, `defects_remain`, `examples`, `skipped`, `warnings`; byte-identical between the two CLIs |
| `fix-cell-orientation` | `num_cells_checked`, `num_mirrored_before`, `num_mirrored_after`, `num_flipped`, `num_tangled`, `num_flat`, `defects_remain`, `examples`, `skipped`, `warnings`; byte-identical between the two CLIs |
| `stitch` | `num_boundary_edges_before`, `num_boundary_edges_after`, `num_edges_stitched`, `num_points_merged`, `num_t_junctions_split`, `num_pairs_refused`, `num_same_direction`, `rounds`, `defects_remain`, `examples`, `skipped`, `warnings`; byte-identical between the two CLIs |
| `remove-degenerate-faces` | `num_needles_before`, `num_caps_before`, `num_needles_after`, `num_caps_after`, `num_edges_collapsed`, `num_edges_flipped`, `num_faces_removed`, `num_points_removed`, `iterations`, `defects_remain`, `examples`, `skipped`, `warnings`; byte-identical between the two CLIs |
| `resolve-self-intersections` | `num_pairs_before`, `num_pairs_after`, `num_faces_removed`, `num_faces_added`, `num_points_added`, `iterations`, `defects_remain`, `examples`, `skipped`, `warnings`; byte-identical between the two CLIs |
| `wrap` | `num_points`, `num_faces`, `num_components`, `num_projected`, `num_projection_refused`, `num_lattice_cells`, with their options `num_feature_points` and `num_faces_far`, or with `--local` `num_places`, `num_places_left`, `num_faces_removed`, `num_faces_added`, `num_points_added`, `num_defects_before`, `num_defects_after`, `iterations`; `defects_remain`, `examples`, `skipped`, `warnings`; byte-identical between the two CLIs |
| `repair-ladder` | `before`, `after` (as `diagnose`), `steps` (`round`, `step`, `report`), `rounds`, `fully_repaired`; byte-identical between the two CLIs |
| `find-intersections` | `find_intersections`'s counts, `truncated`, `clean`, `pairs` (a list of `[cell_a, cell_b]`) and `warnings` |
| `thickness` | `thickness`'s report (`direction`, `method`, the counts, `min`, `max`, `mean`, `p2`, `p95`, `min_cell`, `min_point`, `max_distance`, `warnings`), plus `threshold` and `passed` with `--min` |
| `deviation` | `deviation`'s report (the counts, `min`, `max`, `mean`, `rms`, `sigma`, `percentiles`, `histogram_edges`, `histogram_counts`, `share_within`, `suggested_range`, `warnings`), plus `min_share` and `passed` with `--min-share`, and `registered`, `matrix` and `registration_rms` with `--register` |
| `diff` | `diff`'s report plus `equal` (the exit-code decision); the Python CLI adds its `sets` section |
| `convert` | `input`, `output`, `num_points`, `num_cells`, `cell_blocks`, the data names and `num_regions`; for a sequence, `mode`, `num_steps` and `num_files` |
| `agglomerate` | `cells_in`, `cells_out`, `num_faces_merged` and `num_rejected` |
| `isosurface` | `cells_out`, `num_vertices_pulled` and `num_crossing_faces` |
| `tet-to-poly` | `cells_in`, `cells_out`, `num_new_points`, `num_boundary_faces`, `num_split_vertices`, `num_parts`, `num_non_convex`, `num_collapsed_edges` and `max_tilt_deg` |
| `poly-to-tet` | `cells_in`, `cells_out`, `num_exact_tets` and `num_fanned_cells` |
| `resample` | `method`, `num_steps` and the target `times` |
| `select` | `num_candidates`, `num_selected`, `num_grown` and `num_components` |
| `segment` | `num_patches`, `num_merged`, `num_feature_edges`, `num_boundary_edges` and `num_non_manifold_edges` |
| `refine-patches` | `num_patches`, `num_iterations`, `num_splits`, `num_merges`, `num_absorbed`, `num_primitive`, `num_freeform`, `num_facets`, `tolerance`, `explained_area_fraction`, `initial_explained_area_fraction`, `hausdorff_max`, `hausdorff_rms`, `initial_energy`, `energy` and `stop` (`unchanged`, `small_gain`, `iteration_cap` or `energy_rose`) |
| `fit-primitives` | `num_patches`, one count per type (`num_plane` … `num_torus`), `num_unfitted`, `num_feature_cells` and `warnings` |
| `iga-refine`, `iga-sample`, `iga-bezier`, `iga-remove-knots` | `operation`, `model` (`nurbs` or `brep`), `num_patches`, `num_points`, `num_cells` and `cell_blocks` |
| `iga-evaluate` | `num_points`, `space_dim`, `points`, `fields` (`components`, `values`), and with `--derivatives 1` `derivatives` and `normals` (`2` adds `second_derivatives`); for a B-rep face `inside`; arrays flattened row-major |
| `tessellate` | `Tessellation.schema` without `version`: `levels`, `curved`, the source and output counts, `stencil_width` and the `watertight` facet counts |
| `to-cad` | `backend` (`occt` or `native`, v17.9.0), `valid`, `tolerance`, the volumes and their ratio, `max_deviation`, the faces by type (`num_bspline`, `num_fillet` and `num_helical` among them, and of those `num_variable_fillet`, `num_blend` and `num_rounded_thread`), `num_vertex_blend` and `num_chamfer` (v17.2.0) and, of the fillets and threads, `num_conic_blend`, `num_tapered_thread` and `num_variable_pitch_thread`, `num_faceted_faces`, `num_patches`, `num_demoted`, the exact and approximated edges, `num_solids` and `num_split_patches`; `closed` (v17.11.0, always); with `--refine` (v17.11.0) also `refined`, `refine_iterations`, `num_refine_splits`, `num_refine_merges`, `initial_explained_area_fraction`, `explained_area_fraction` and `refinement_kept`; with `--freeform-general` `num_freeform_general`, `num_freeform_refinements` and `avg_freeform_poles`; with `--extend-surfaces` `num_extended_edges`; with `--snap-junctions` `num_snapped_junctions`; with `--face-deviation` `hausdorff_max` and `hausdorff_rms`; with `--constrain-primitives` `num_constrained_primitives` and `num_constraint_groups`; with `--validation-report` (unreleased) `validation_reported`, `cad_to_mesh_max`, `cad_to_mesh_p95`, `cad_to_mesh_p99`, `mesh_to_cad_max`, `mesh_to_cad_p95`, `mesh_to_cad_p99`, `normal_deviation_max_deg`, `normal_deviation_p95_deg`, `step_round_trip_checked`, `step_round_trip_valid`, `step_round_trip_volume_ratio` and `total_freeform_control_points`; outside `--freeform-mode legacy` (v17.12.0) also `freeform_mode`, `brep_checked`, `num_freeform_adaptive`, `num_network_patches`, `num_network_edges`, `num_extraordinary_vertices`, `num_resegmented`, `num_escalations`, `facet_area_fraction`, `max_g1_angle_deg`, `max_freeform_distance`, `rms_freeform_distance` and `faces`, one record per patch tried as a surface (`patch`, `face`, `kind`, `param_method`, `num_ctrl`, `iterations`, `refinements`, `max_dist`, `rms_dist`, `reverse_max_dist`, `max_g1_angle_deg`, `escalation_steps`, `demotion_reason`) |
| `region-adjacency` | `facets` and `measure` |
| `find-interface` | pair counts, area, maximum gap, unmatched counts and both Side-entry lists |
| `contact-pairs` | `num_pairs`, the pair table and unmatched slave-point ids |
| `split-interface` | duplicated-point and cohesive-cell counts |
| `graph` | `output`, `kind`, `format`, `num_vertices`, `num_edges`, `max_degree` |
| `streamlines` | `output`, `num_lines`, `num_points`, `num_seeds_outside`, `dim` |
| `geodesic` | `output`, `num_sources`, `num_unreached`, `num_degenerate`, `max_distance`, `time_step`, `heat_iterations`, `poisson_iterations`, `converged` |
| `error-metric` | `output`, `complexity`, `max_anisotropy`, `num_graded`, `num_unrecovered` |
| `vortex-criteria` | `output`, `num_skipped`, `num_fallback`, `num_wall_facets`, `num_wall_skipped`, `wall_area`, `wall_force` |
| `vector-field-topology` | `output`, `num_attracting_nodes`, `num_repelling_nodes`, `num_attracting_foci`, `num_repelling_foci`, `num_saddles`, `num_centers`, `num_degenerate`, `num_separatrices`, `num_connected`, `num_skipped` |
| `helmholtz-hodge` | `output`, `energy`, `energy_exact`, `energy_coexact`, `energy_harmonic`, `num_edges`, `num_clamped` |
| `pod` | `output`, `num_steps`, `num_modes`, `num_reads`, `total_energy`, `captured_energy`, `method` |
| `dmd` | `output`, `num_steps`, `rank`, `num_modes`, `num_reads`, `time_step`, `residual` |
| `mortar-interface` | `output`, `num_slave_facets`, `num_master_facets`, `num_pairs`, `num_quadrature`, `num_partial`, `num_uncovered`, `num_lumped`, `slave_area`, `master_area`, `overlap_area`, `gap`, `max_gap` |
| `dec-operators` | `output`, `dim`, `num_edges`, `num_faces`, `num_clamped`, `num_degenerate` |
| `check-curved-jacobian` | `output`, `num_checked`, `num_valid`, `num_invalid`, `num_undecided`, `num_skipped`, `worst_cell`, `min_bound`, `min_sampled`, `min_scaled`, `warnings` |
| `untangle-curved` | `output`, `num_checked`, `num_skipped`, `num_invalid_before`, `num_invalid_after`, `num_moved`, `iterations`, `min_scaled_before`, `min_scaled_after`, `max_displacement`, `warnings` |
| `sweep-path` | `output`, `num_layers`, `num_cells`, `num_hexahedra`, `num_wedges`, `num_quads`, `num_cap_triangles`, `num_flipped`, `num_folded`, `length`, `holonomy`, `min_scaled_jacobian`, `warnings` |
| `loft` | `output`, `num_layers`, `num_cells`, `num_hexahedra`, `num_wedges`, `num_quads`, `num_cap_triangles`, `num_flipped`, `num_folded`, `length`, `min_scaled_jacobian`, `warnings` |
| `sweep-hex` | `output`, `num_layers`, `num_loops`, `num_hexahedra`, `num_wedges`, `num_new_points`, `num_inverted_placed`, `num_inverted`, `min_scaled_jacobian`, `target_copied`, `warnings` |
| `clean-quads` | `output`, `num_doublets`, `num_flat_corners`, `num_collapsed`, `num_opened`, `num_swapped`, `num_doublets_left`, `num_irregular_before`, `num_irregular_after`, `defect_before`, `defect_after`, `iterations`, `min_quality_before`, `min_quality_after`, `warnings` |
| `pillow-hex` | `output`, `num_pillows`, `num_new_points`, `num_added`, `num_multi_face_before`, `num_multi_face_after`, `min_scaled_jacobian_before`, `min_scaled_jacobian_after`, `warnings` |
| `tile` | `num_tiles`, `num_leaves`, `num_levels`, `num_triangles`, `num_tile_triangles`, `num_root_triangles`, `num_oversized`, `num_bytes`, `root_error`, `warnings` |
| `parameterize` | `output`, `num_charts`, `num_flipped`, `stretch`, `packing_efficiency`, `num_seam_points`, `distortion` |
| `deform-arap` | `output`, `num_nodes_moved`, `max_displacement`, `num_inverted`, `num_handles`, `num_fixed`, `num_free`, `iterations`, `converged`, `energy` |
| `deform-cage` | `output`, `num_nodes_moved`, `max_displacement`, `num_inverted`, `num_outside` |
| `eigenmodes` | `output`, `eigenvalues`, `iterations`, `max_residual`, `converged`, `num_degenerate` |
| `morph` | `output`, `num_constrained`, `num_free`, `num_inverted`, `iterations`, `max_displacement`, `converged` |
| `untangle` | `output`, `num_inverted_before`, `num_inverted_after`, `min_quality_before`, `min_quality_after`, `sweeps`, `moves`, `num_quadratic_checked`, `num_quadratic_invalid` |
| `metric` | `output`, `complexity_before`, `complexity_after`, `num_graded`, `sweeps` |
| `coordinates` | `output`, `system`, `num_arrays`, `num_singular` |
| `hull` | `output`, `dimension`, `num_vertices`, `num_facets`, `area`, `volume`, `perimeter` |
| `point-normals` | `output`, `num_degenerate`, `num_components` |
| `filter-points` | `output`, `num_kept`, `num_input`, `num_removed_statistical`, `num_removed_radius`, `num_removed_voxel`, `num_removed_poisson`, `warnings` |
| `mass` | `kind`, `total`, `regions`, `warnings`; each entry `name`, `num_cells`, `measure`, `mass`, `centre`, `inertia`, `principal_moments`, `principal_axes`, `gyration_radii` |
| `cast-rays` | `output`, `num_rays`, `num_hits` |
| `locate` | `output`, `num_points`, `num_located` |
| `reconstruct` | `output`, `num_samples`, `spacing`, `cell_size`, `max_distance`, `num_lattice_points`, `num_undefined`, `num_triangles`, `num_components`, `estimated_normals`, `depth`, `num_leaves`, `iso_value`, `radii`, `num_unused` |
| `register` | `output` (with `--output`), `matrix` (4 rows of 4), `initial_rms`, `rms`, `iterations`, `num_pairs`, `converged`, `num_rejected`, `candidate_rms`, `chosen_candidate`, `warnings` |
| `fit-curves` | `pieces` (`type`, `start`, `end`, `centre`, `radius`, `sweep`, `residual`, `num_points`, `chain`, `frame`), `frames` (4 rows of 4 each), `num_lines`, `num_arcs`, `num_circles`, `max_residual`, `tolerance`, `warnings` |
| `silhouette` | `num_loops`, `num_outer`, `num_holes`, `num_triangles`, `area`, `perimeter`, `min_height`, `max_height`, `warnings` |
| `step-elements` | `num_planes`, `num_spheres`, `num_cylinders`, `num_cones`, `num_tori`, `num_skipped`, `warnings` |
| `measure` | the report: `elements`, `dimensions`, `tolerances` (each `value`, `nominal`, `tolerance`, `deviation`, `pass`), `num_fail`, `warnings`; exit status 1 when a check fails |
| `align-datums` | `matrix` (4 rows of 4) |
| `remove-islands` | `num_components`, `num_removed`, `num_cells_removed`, `num_points_removed`, `component_cells`, `component_diagonal`, `component_area`, `component_removed` |
| `flip-normals` | `num_flipped` |
| `clip` | `num_kept`, `num_split`, `num_cap_triangles`, `num_loops`, `num_open_chains`, `warnings` |
| `offset-surface`, `thicken`, `hollow` | `num_not_visible`, `num_clamped`, `num_folded`, `num_rim_quads`, `max_move`, `warnings` |
| `profile-solid` | `volume`, `area`, `num_faces`, `valid`, `provider`, `warnings` |
| `face-support` | `face_share`, `face_class`, `num_measured`, `num_partial`, `num_inferred`, `share_within`, `tolerance` |
| `fit-cad-iterate` | `rounds` (each `share_within`, `explained`, `hausdorff_max`, `segment_tolerance`, `num_patches`, `num_faces`, `resegmented`), `best_round`, `target_within`, `target_met`, `stop_reason`, the support counts, `valid`, `num_faces` |
| `constrain-primitives` | `num_constrained`, `num_groups`, `face_tolerance`, `relations` (each `patch_a`, `patch_b`, `relation`, `angle_deg`, `distance`, `forced`), `unmet` |
| `recognize-holes` | `holes` (each `kind`, `reason`, `through`, `axis`, `centre`, `diameter`, `depth`, `steps`, `residual`, `support`, `pattern`, `patches`, `faces`), `patterns` (each `model`, `axis`, `diameter`, `depth`, `residual`, `members`, `missing`, `outliers`, `grid`, `circle`), `num_classified`, `num_bosses`, `tolerance`, `units` |
| `register-landmarks` | `output` (with `--mesh` and `--output`), `matrix` (4 rows of 4), `residuals`, `rms` |
| `auto-align` | `matrix` (4 rows of 4), `mode`, `primary`, `secondary`, `share`, `face_share`, `axis_share`, `opening_area`, `warnings` |
| `symmetry-plane` | `origin`, `normal`, `rms`, `share`, `tolerance`, `candidate_rms`, `chosen_candidate`, `warnings` |
| `delaunay` | `output`, `num_triangles`, `num_duplicates`, `num_boundary` |
| `mesh-cad-surface` | `mesh_cad_surface`'s report: the counts, the open, non-manifold and misoriented edges, the extreme angles and edge lengths, `tolerance`, `max_edge_gap`, `faces` (`status`, `reason`, counts and extremes per face, `below_bound`, `bound_deg`, `min_input_angle_deg` and `corners`), `warnings`, `num_refinement_points`, `num_faces_below_bound`, `num_smoothed`, `angle_histogram` and `num_curved_straightened` |
| `boundary-layer` | `boundary_layer`'s report: the cell counts by type, `num_shrunk`, `num_collapsed`, `num_not_visible`, `num_fewer_layers`, `num_front_crossings`, `min_scaled_jacobian`, the thickness range, `cap_closed` and `warnings` |
| `extrude`, `revolve` | the sweep's report: the cell counts by type, `num_flipped`, `min_scaled_jacobian`, `warnings`; `revolve` adds `num_on_axis` and `full` |
| `mirror` | `num_flipped_cells`, `num_points_on_plane`, `num_dropped_cells`, `num_dropped_sides`, `warnings`, and with `--plane auto` `plane` (the `symmetry-plane` report) |
| `tetrahedralize` | `tetrahedralize`'s report: `num_tetrahedra`, `num_points`, `num_new_points`, `num_regions`, `num_boundary_triangles`, `boundary_preserved`, `hausdorff_to_surface`, the dihedral range, `volume`, `backend` and `warnings` |
| `cut`, `cut-quadrature` | `cut_level_set`'s report (`num_cells`, `num_cut_cells`, `num_uncut_cells`, `num_pieces`, `dimension`, `measure`) or `cut_quadrature`'s (`num_rules`, `num_points`, `sum_weights`, `dimension`), with `selection`, `backend` and `warnings` |
| `remesh-quads` | `remesh_quads`'s report: `num_quads`, `num_triangles`, `num_points`, `min_scaled_jacobian`, `mean_scaled_jacobian`, `hausdorff_to_surface`, `backend` and `warnings` |

The exit codes are unchanged by `--json`.

---

## meshioplusplus bake-texture

Bake a point or cell array into a texture through the mesh's `uv` ([bake_texture](./bake_texture.md)):

```sh
meshioplusplus bake-texture part_uv.vtu part.glb --array height --width 1024 --height 1024 --cmap turbo --vmin 0 --vmax 10 --image part.png
```

`--component` picks one component of a vector array (the magnitude otherwise). The output mesh carries the texture (glTF embeds it, OBJ writes a `.mtl` and `.png` beside it); `--image` also writes the PNG. `--json` prints `output`, `vmin`, `vmax` and `covered_pixels`.

## meshioplusplus detect

Rank every format a file could be (roadmap 2.4.9):

```sh
meshioplusplus detect part.msh
meshioplusplus detect part.msh --json
```

Each candidate is `certain` (a content signature matched, what `sniff_format` reports), `likely` (the extension names the format and its metadata reads as it) or `guess` (the extension alone names it), best first; two `likely` entries and no `certain` one is an ambiguous file. The extensions several formats share (`.msh`, `.inp`, `.dat`, `.mesh`, `.ele`, `.node`) list every one. The exit code is 1 when nothing matches. `--json` prints `{"path", "candidates": [{"format", "confidence", "reason"}]}`; both CLIs print the same document (the Python CLI also lists its Python-only formats).

## meshioplusplus info

Print a summary of a mesh file.

```
meshioplusplus info [options] INFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--input-format FORMAT` | `-i` | Force input format |
| `--fast` | | Summarize from the file header instead of loading it |
| `--json` | | Print the summary as JSON (see [JSON output](#json-output)) |

Output includes: number of points, cell blocks and their types/counts, point/cell/**side** sets (see [Named regions](./regions.md)), point/cell data names, field data names. It also warns if cells reference nonexistent points or if there are unused points.

**Example:**

```sh
meshioplusplus info mesh.msh
```

---

## meshioplusplus quality

Print a per-cell [mesh quality](./mesh_quality.md) report (min/mean/max and counts of inverted/degenerate cells).

```
meshioplusplus quality [options] INFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--input-format FORMAT` | `-i` | Force input format |
| `--output FILE` | `-o` | Also write the metrics into `FILE` as `cell_data` |
| `--json` | | Print the report as JSON |

**Examples:**

```sh
meshioplusplus quality part.vtu
meshioplusplus quality part.vtu -o part_quality.vtu
```

---

## meshioplusplus check

The [quality gate](./mesh_quality.md#quality-gate): score every cell and test thresholds on the per-cell values. Exits **0** when every check passes, **1** when one fails, **2** when the check could not run (an unreadable file, a malformed specification).

```
meshioplusplus check [options] INFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--require SPEC` | `-r` | Thresholds, e.g. `"scaled_jacobian >= 0.2; aspect_ratio <= 5 @ 1%"` (repeatable) |
| `--gate FILE` | | Read thresholds from `FILE`, one clause per line, `#` comments |
| `--max-inverted N` | | The most inverted cells allowed; negative disables (default `0`) |
| `--max-degenerate N` | | The most degenerate cells allowed; negative disables (default `0`) |
| `--json` | | Print every check as JSON |
| `--input-format FORMAT` | `-i` | Force input format |

**Example** — a CI step:

```sh
meshioplusplus check part.vtu -r "scaled_jacobian >= 0.2" -r "aspect_ratio <= 5 @ 1%" \
    || { echo "mesh failed its quality gate"; exit 1; }
```

## meshioplusplus check-conformity

The [conformity check](./check_conformity.md): hanging nodes, T-junctions, partly overlapping and unwelded facets, and the `find_interface` mode that suits the mesh. Exits **0** when the mesh is conforming, **1** when it is not, **2** when the check could not run.

```
meshioplusplus check-conformity [options] INFILE [OUTFILE]
```

| Option | Short | Description |
|--------|-------|-------------|
| `--tolerance T` | | Distances at or below this fraction of the facets' bounding-box diagonal count as zero (default `1e-9`) |
| `--json` | | Print the report as JSON |
| `--input-format FORMAT` | `-i` | Force input format |
| `--output-format FORMAT` | `-o` | Force output format of `OUTFILE`, which carries the `conformity:hanging` point data |

## meshioplusplus check-tetrahedra

The [tetrahedron check](./check_tetrahedra.md): the inverted, degenerate and overlapping tetrahedra of a mesh. Exits **0** when the tetrahedra are valid, **1** when any is not, **2** when the check could not run.

```
meshioplusplus check-tetrahedra [options] INFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--zero-volume-factor X` | | A volume under this fraction of the longest edge cubed counts as zero (default `1e-6`) |
| `--json` | | Print the report as JSON |
| `--input-format FORMAT` | `-i` | Force input format |

## meshioplusplus diagnose

[Everything that is wrong with a mesh](./diagnose.md), in one read-only pass, with a verdict: `clean`, `repairable` (a meshio++ operation fixes each kind of defect found) or `defective`. Exits **0** when the mesh is clean, **1** when it is not, **2** when it could not be examined.

```
meshioplusplus diagnose [options] INFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--tolerance T` | | Length below which two things coincide, as a fraction of the bounding-box diagonal (default `1e-9`) |
| `--absolute` | | `--tolerance` is a length |
| `--no-intersections` | | Skip the self-intersection check, the most expensive one |
| `--no-quality` | | Skip the quality summary |
| `--needle-ratio R` | | A triangle whose shortest edge is below `R` times its longest is a needle (default `0.01`) |
| `--cap-angle DEG` | | A triangle with an angle above `DEG` degrees is a cap (default `177`) |
| `--max-listed N` | | Entries kept in each list of the report (default `100`) |
| `--fail-on KEY[,KEY...]` | | Exit 1 only when one of these counts is not zero |
| `--json` | | Print the report as JSON |
| `--input-format FORMAT` | `-i` | Force input format |

## meshioplusplus split-non-manifold

[Cut a surface apart where it is not manifold](./split_non_manifold.md). Edges used by more than two faces are cut so that at most two faces share each, and points whose faces form several fans get one copy per fan. No face is added or removed and nothing moves. Exits **0** when nothing of this is left, **1** when some is (the output is written all the same), **2** when it could not run.

```
meshioplusplus split-non-manifold [options] INFILE OUTFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--no-vertices` |  | Do not split the points whose faces form several fans |
| `--no-edges` |  | Do not split the edges used by more than two faces |
| `--record-parent-ids` |  | Attach repair:parent_cell and repair:source_point |
| `--json` | | Print the report as JSON |
| `--quiet` | `-q` | Print no summary |
| `--input-format FORMAT` | `-i` | Force input format |
| `--output-format FORMAT` | `-o` | Force output format |

## meshioplusplus fill-holes

[Close the holes of a surface with patches](./fill_holes.md). Each hole is closed by the triangulation of its rim that bends least, refined to the density of the rim and faired, after [Liepa (2003)](./references.md#liepa-2003). Exits **0** when nothing of this is left, **1** when some is (the output is written all the same), **2** when it could not run.

```
meshioplusplus fill-holes [options] INFILE OUTFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--max-hole-edges N` |  | The most edges a hole may have to be closed; 0 for no limit (default `100`) |
| `--max-hole-size X` |  | The longest bounding-box diagonal of a hole to close; 0 for no limit (default `0.1`) |
| `--absolute` |  | Max_hole_size is a length |
| `--fill-style fan\|flat\|curved` |  | How a hole is filled: fan, flat or curved (default `curved`) |
| `--no-refine` |  | Do not refine the patch to the density of the rim |
| `--density X` |  | The higher, the finer the patch (default `sqrt(2)`) |
| `--keep-boundaries A,B` |  | Regions whose holes stay open: side regions, cell regions of lines or point regions |
| `--fill-value X` |  | The floating-point data of the new cells; NaN when not given |
| `--region-for-new-cells NAME` |  | The cell region the new cells join |
| `--record-parent-ids` |  | Attach repair:parent_cell and repair:source_point |
| `--json` | | Print the report as JSON |
| `--quiet` | `-q` | Print no summary |
| `--input-format FORMAT` | `-i` | Force input format |
| `--output-format FORMAT` | `-o` | Force output format |

## meshioplusplus fix-cell-orientation

[Turn the mirrored volume cells of a mesh right side out](./fix_cell_orientation.md). A volume cell whose corners are all inside out is renumbered. A cell with corners of both signs is tangled: it is left alone and counted, for untangle. Exits **0** when nothing of this is left, **1** when some is (the output is written all the same), **2** when it could not run.

```
meshioplusplus fix-cell-orientation [options] INFILE OUTFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--types A,B` |  | The cell types to look at; all when not given |
| `--json` | | Print the report as JSON |
| `--quiet` | `-q` | Print no summary |
| `--input-format FORMAT` | `-i` | Force input format |
| `--output-format FORMAT` | `-o` | Force output format |

## meshioplusplus stitch

[Join the boundary edges of a surface that lie on each other](./stitch.md). Boundary edges that run opposite ways between the same places within the tolerance are joined, the lower point staying, and edges are cut where a boundary point lies on them (T-junctions). Exits **0** when nothing of this is left, **1** when some is (the output is written all the same), **2** when it could not run.

```
meshioplusplus stitch [options] INFILE OUTFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--tolerance X` |  | How far apart two points may be to be joined (default `1e-06`) |
| `--absolute` |  | Tolerance is a length |
| `--no-t-junctions` |  | Do not cut edges where a boundary point lies on them |
| `--only-within-component` |  | Join only edges of one connected component |
| `--record-parent-ids` |  | Attach repair:parent_cell and repair:source_point |
| `--json` | | Print the report as JSON |
| `--quiet` | `-q` | Print no summary |
| `--input-format FORMAT` | `-i` | Force input format |
| `--output-format FORMAT` | `-o` | Force output format |

## meshioplusplus remove-degenerate-faces

[Remove the needles and caps of a triangle surface](./remove_degenerate_faces.md). Needles are collapsed and caps are flipped or cut away, where that keeps the surface manifold and turns no face over. Exits **0** when nothing of this is left, **1** when some is (the output is written all the same), **2** when it could not run.

```
meshioplusplus remove-degenerate-faces [options] INFILE OUTFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--needle-ratio X` |  | A triangle whose shortest edge is below this fraction of its longest is a needle (default `0.01`) |
| `--cap-angle X` |  | A triangle with an angle of at least this, in degrees, is a cap (default `177`) |
| `--max-iterations N` |  | Rounds at most (default `10`) |
| `--no-preserve-boundary` |  | Do not keep the boundary where it is |
| `--no-preserve-features` |  | Do not keep the edges where the faces meet at more than feature_angle |
| `--feature-angle X` |  | The angle of a feature edge, in degrees (default `30`) |
| `--record-parent-ids` |  | Attach repair:parent_cell and repair:source_point |
| `--json` | | Print the report as JSON |
| `--quiet` | `-q` | Print no summary |
| `--input-format FORMAT` | `-i` | Force input format |
| `--output-format FORMAT` | `-o` | Force output format |

## meshioplusplus resolve-self-intersections

[Cut the self-intersections out of a surface and close the gaps](./resolve_self_intersections.md). The faces that pass through each other and the faces round them are removed and patched, in rounds, while that lowers the number of intersecting pairs. This is no union of bodies: a component that would lose more than half of its faces is left alone. Exits **0** when nothing of this is left, **1** when some is (the output is written all the same), **2** when it could not run.

```
meshioplusplus resolve-self-intersections [options] INFILE OUTFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--ring N` |  | Rings of faces to remove round the intersecting ones (default `1`) |
| `--max-iterations N` |  | Rounds at most (default `10`) |
| `--max-hole-edges N` |  | The most edges a hole may have to be closed; 0 for no limit (default `100`) |
| `--fill-value X` |  | The floating-point data of the new cells; NaN when not given |
| `--region-for-new-cells NAME` |  | The cell region the new cells join |
| `--record-parent-ids` |  | Attach repair:parent_cell and repair:source_point |
| `--json` | | Print the report as JSON |
| `--quiet` | `-q` | Print no summary |
| `--input-format FORMAT` | `-i` | Force input format |
| `--output-format FORMAT` | `-o` | Force output format |

## meshioplusplus wrap

[A new closed manifold surface round what a surface encloses](./wrap.md). For surfaces past mending: soups, overlapping bodies, large holes. The new surface follows the winding number of the input, or a distance to it with an offset. It has no data and no regions of the input unless `--transfer-data` is given. With `--local`, only the places with defects are rebuilt and every other cell stays as it is. Exits **0** when nothing of this is left, **1** when some is (the output is written all the same), **2** when it could not run.

```
meshioplusplus wrap [options] INFILE OUTFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--cell-size X` |  | The size of the lattice cells at the input (default `0.01`) |
| `--offset X` |  | Everything within this distance of the input counts as inside (default `0`) |
| `--absolute` |  | `--cell-size`, `--offset`, `--close-gaps` and `--max-hole-size` are lengths, not fractions of the bounding-box diagonal |
| `--isovalue X` |  | The winding number that counts as inside, between 0 and 1 (default `0.5`) |
| `--no-project` |  | Do not move the points onto the input where it is near (not with an offset) |
| `--max-cells N` |  | The most lattice cells to make (default `20000000`) |
| `--sharp-edges` |  | Put points on the edges and corners of the input |
| `--feature-angle X` |  | The least angle between two faces that makes the edge between them sharp, in degrees (default `30`) |
| `--close-gaps X` |  | Fill the gaps up to this width without making the rest thicker; 0 for none; in the units of cell_size (default `0`) |
| `--transfer-data` |  | Give the new cells and points the data and the cell regions of the nearest input |
| `--local` |  | Rebuild only the places with defects and keep every other cell |
| `--rings N` |  | With local: rings of cells round a defect to rebuild as well (default `1`) |
| `--max-hole-size X` |  | With local: the longest bounding-box diagonal of a hole to close, in the units of cell_size; 0 for no limit (default `0.1`) |
| `--keep-boundaries A,B` |  | With local: regions whose holes stay open: side regions, cell regions of lines or point regions; separated by commas |
| `--json` | | Print the report as JSON |
| `--quiet` | `-q` | Print no summary |
| `--input-format FORMAT` | `-i` | Force input format |
| `--output-format FORMAT` | `-o` | Force output format |

## meshioplusplus repair-ladder

[Run the repair ladder](./repair.md#the-repair-ladder): every repair operation in order, in rounds, with a diagnosis before and after. The steps repeat while diagnose counts fewer defects and at most max_rounds times; a round that makes things worse is taken back. With a `--fallback`, what the rounds leave is wrapped, and that is kept when it has fewer defects. Exits **0** when nothing of this is left, **1** when some is (the output is written all the same), **2** when it could not run.

```
meshioplusplus repair-ladder [options] INFILE OUTFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--steps A,B` |  | The steps of a round, in order: clean, split_non_manifold, orient, stitch, fill_holes, orient_outward, remove_degenerate_faces, resolve_self_intersections, remove_islands, remove_orphans; the default ones when not given |
| `--max-rounds N` |  | Rounds at most (default `3`) |
| `--weld-tolerance X` |  | The distance within which points are joined (default `1e-09`) |
| `--absolute` |  | Weld_tolerance is a length |
| `--no-check-intersections` |  | Do not count self-intersections in the diagnoses |
| `--resolve-self-intersections` |  | Add that step to the default ones |
| `--remove-islands` |  | Add that step to the default ones |
| `--stitch-tolerance X` |  | Stitch's tolerance, as a fraction of the bounding-box diagonal (default `1e-06`) |
| `--max-hole-edges N` |  | The most edges a hole may have to be closed; 0 for no limit (default `100`) |
| `--max-hole-size X` |  | The largest hole to close, as a fraction of the mesh's bounding-box diagonal; 0 for no limit (default `0.1`) |
| `--fill-style fan\|flat\|curved` |  | How a hole is filled: fan, flat or curved (default `curved`) |
| `--keep-boundaries A,B` |  | Regions whose holes stay open: side regions, cell regions of lines or point regions |
| `--needle-ratio X` |  | A triangle whose shortest edge is below this fraction of its longest is a needle (default `0.01`) |
| `--cap-angle X` |  | A triangle with an angle of at least this, in degrees, is a cap (default `177`) |
| `--feature-angle X` |  | The angle of an edge that remove_degenerate_faces keeps, in degrees (default `30`) |
| `--ring N` |  | Rings of faces that resolve_self_intersections removes (default `1`) |
| `--min-island-diagonal X` |  | Remove_islands drops the components below this fraction of the mesh's bounding-box diagonal (default `0.01`) |
| `--fill-value X` |  | The floating-point data of the new cells; NaN when not given |
| `--region-for-new-cells NAME` |  | The cell region the new cells join |
| `--record-parent-ids` |  | Attach repair:parent_cell and repair:source_point |
| `--fallback NAME` |  | What to do when the rounds leave defects: none, local (wrap the places that have some) or full (wrap the whole surface) |
| `--fallback-cell-size X` |  | The lattice cells of the fallback, as a fraction of the bounding-box diagonal (default `0.01`) |
| `--fallback-sharp-edges` |  | Put points on the edges and corners of the input in the fallback |
| `--json` | | Print the report as JSON |
| `--quiet` | `-q` | Print no summary |
| `--input-format FORMAT` | `-i` | Force input format |
| `--output-format FORMAT` | `-o` | Force output format |

## meshioplusplus find-intersections

[Self-intersections](./find_intersections.md) of a surface, or with `--other` where two surfaces interpenetrate or touch, by exact triangle–triangle tests. Exits **0** when nothing intersects, **1** when something does, **2** when the check could not run.

```
meshioplusplus find-intersections [options] INFILE [OUTFILE]
```

| Option | Short | Description |
|--------|-------|-------------|
| `--other FILE` | | A second surface: report where the two meet instead of self-intersections |
| `--other-format FORMAT` | | Force the format of `--other` |
| `--segments FILE` | | Write the intersection segments as a line mesh |
| `--region R` | | Test only this named cell region |
| `--region-other R` | | Test only this named cell region of `--other` |
| `--max-pairs N` | | List at most `N` pairs (default 0: all); the counts still cover every pair |
| `--json` | | Print the report as JSON |
| `--input-format FORMAT` | `-i` | Force input format |
| `--output-format FORMAT` | `-o` | Force output format of `OUTFILE`, which carries the `intersections:count` cell data |

## meshioplusplus thickness

[Wall thickness or clearance](./thickness.md) per facet of a consistently oriented surface, by a ray from each cell's centroid along its normal.

```
meshioplusplus thickness [options] INFILE [OUTFILE]
```

| Option | Short | Description |
|--------|-------|-------------|
| `--other FILE` | | Measure the clearance to this surface |
| `--other-format FORMAT` | | Force the format of `--other` |
| `--direction D` | | `inward` (wall thickness), `outward` (clearance) or `auto` (default: inward for one surface, outward for two) |
| `--max-distance D` | | The longest ray (default 0: the bounding-box diagonal) |
| `--min T` | | Count the facets below `T`; exit **1** when there are any |
| `--region R` | | Measure only this named cell region |
| `--region-other R` | | Reach only this named cell region of the target |
| `--method ray\|sphere\|cone` | | One ray, twice the ray midpoint's distance to the nearest other surface, or the shortest of a cone of rays ([beyond one ray](/thickness#beyond-one-ray); default `ray`) |
| `--cone-angle DEG` / `--cone-rays N` | | The cone's half-angle (default 15) and rays (default 16) |
| `--two-sided` | | Rays both ways along the normal, either face of a triangle counting (a scan's winding); the ray is then a fifth of the diagonal by default |
| `--max-normal-deviation DEG` | | Step over faces more edge-on to the ray than this (default 90) |
| `--json` | | Print the report as JSON |
| `--input-format FORMAT` | `-i` | Force input format |
| `--output-format FORMAT` | `-o` | Force output format of `OUTFILE`, which carries `thickness:distance` and `thickness:hit_cell` |

## meshioplusplus deviation

[Signed deviation](./deviation.md) of every point of a scan from a reference surface, or from a fitted primitive, and its statistics.

```
meshioplusplus deviation [options] SCAN REFERENCE [OUTFILE]
```

| Option | Short | Description |
|--------|-------|-------------|
| `--patch ID` | | Measure against this patch label's fitted primitive of `REFERENCE`, a mesh `fit-primitives` wrote |
| `--element NAME` | | Measure against this element of the reference's element table (`measure`; roadmap 7.4.2) |
| `--tolerance T` | | Report the share of points within `+-T` |
| `--min-share S` | | With `--tolerance`, exit **1** when the share within it is below `S` |
| `--bins N` | | Histogram bins (default 20) |
| `--range LO,HI` | | Histogram range (default `+-max |d|`) |
| `--max-normal-angle DEG` | | The far-side rule: skip reference triangles facing away by more (default 90; 180 turns it off) |
| `--reference-region R` | | Measure against only this named cell region of `REFERENCE` |
| `--register` | | Register the scan to `REFERENCE` first (an automatic start, point-to-plane ICP, adaptive trimming); `OUTFILE` is then the registered scan |
| `--json` | | Print the report as JSON |
| `--input-format FORMAT` | `-i` | Force the format of `SCAN` |
| `--reference-format FORMAT` | | Force the format of `REFERENCE` |
| `--output-format FORMAT` | `-o` | Force output format of `OUTFILE`, which carries `deviation:distance` |

## meshioplusplus exaggerate

A copy of a measured surface with each point [moved along its normal](./deviation.md#exaggerated-maps) by a scaled, clamped, smoothed deviation, for a figure.

```
meshioplusplus exaggerate [options] INFILE OUTFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--field F` | | The signed deviation point data (default `deviation:distance`) |
| `--scale S` | | Displacement per unit deviation (default 10) |
| `--clamp C` | | Clamp the deviation to `+-C` first (default 0: the suggested colour range) |
| `--smooth-fraction F` | | Smooth over this fraction of the bounding-box diagonal (default 0.01; 0 off) |
| `--json` | | Print the report as JSON |
| `--input-format FORMAT` | `-i` | Force input format |
| `--output-format FORMAT` | `-o` | Force output format |

## meshioplusplus colorize

[Bake a field into colours](./colorize.md): UInt8 `red`, `green` and `blue` data through a colormap.

```
meshioplusplus colorize [options] INFILE OUTFILE --field F
```

| Option | Short | Description |
|--------|-------|-------------|
| `--field F` | | The point or cell data to colour by (required) |
| `--cmap NAME` | | A colormap (default `viridis`) |
| `--vmin V`, `--vmax V` | | The range (default: the field's min and max) |
| `--symmetric` | | With the automatic range, `+-max |v|` |
| `--steps N` | | Bands at fixed steps (default 0: continuous) |
| `--nan-color #rrggbb` | | The colour of a non-finite value (default `#808080`) |
| `--component K` | | Colour by this 0-based component (default: the magnitude) |
| `--json` | | Print the report as JSON |
| `--input-format FORMAT` | `-i` | Force input format |
| `--output-format FORMAT` | `-o` | Force output format |

## meshioplusplus deviation-regions

The [connected excess and missing-material regions](./deviation.md#excess-and-missing-material) of a measured surface beyond a tolerance, written as named cell regions.

```
meshioplusplus deviation-regions [options] INFILE OUTFILE --tolerance T
```

| Option | Short | Description |
|--------|-------|-------------|
| `--tolerance T` | | Cells beyond `+-T` are excess or missing material (required) |
| `--field F` | | The signed deviation point data (default `deviation:distance`) |
| `--prefix P` | | Region names are `<P>excess_<k>` and `<P>missing_<k>` (default `deviation:`) |
| `--min-area A` | | Drop regions smaller than `A` |
| `--json` | | Print the report as JSON |
| `--input-format FORMAT` | `-i` | Force input format |
| `--output-format FORMAT` | `-o` | Force output format |

---

## meshioplusplus extract-surface

Extract the [boundary surface/edges](./extract_surface.md) of a mesh (volume → faces, 2D surface → edges) and write it out.

```
meshioplusplus extract-surface [options] INFILE OUTFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--input-format FORMAT` | `-i` | Force input format |
| `--output-format FORMAT` | `-o` | Force output format |
| `--parent-ids` | `-p` | Record each facet's parent cell id as `cell_data` |

**Examples:**

```sh
meshioplusplus extract-surface part.vtu surface.stl
meshioplusplus extract-surface --parent-ids part.vtu surface.vtu
```

The native binary also accepts `surface` as an alias for this verb; the Python CLI does not.

---

## meshioplusplus reorder

[Renumber](./reorder.md) a mesh's nodes/elements to reduce matrix bandwidth (RCM) or improve cache locality (Morton / Hilbert), as a pure permutation.

```
meshioplusplus reorder [options] INFILE OUTFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--method METHOD` | `-m` | `rcm` (default), `morton`, or `hilbert` |
| `--report` | `-r` | Print the connectivity bandwidth before and after |
| `--input-format FORMAT` | `-i` | Force input format |
| `--output-format FORMAT` | `-o` | Force output format |

**Examples:**

```sh
meshioplusplus reorder part.vtu reordered.vtu
meshioplusplus reorder part.vtu reordered.vtu --method hilbert
meshioplusplus reorder part.vtu reordered.vtu --method rcm --report
```

---

## Interface and contact commands

`region-adjacency` writes conforming shared facets for named Cell regions (or cell blocks when fewer than two Cell regions exist). `find-interface` matches boundary facets by shared node ids or geometric proximity; `contact-pairs` projects a Point region to master facets and prints a CSV table unless `--json` is requested; `split-interface` duplicates point fans along an existing Side region or explicit Side-entry pairs. See [Interfaces and contact](/region_adjacency) for matching, index and cohesive-element conventions.

```sh
meshioplusplus region-adjacency parts.vtu shared.vtu --regions upper,lower --json
meshioplusplus find-interface parts.vtu interface.vtu --region-a upper --region-b lower --mode proximity --gap-tolerance 0.01 --json
meshioplusplus contact-pairs slave.vtu master.vtu --slave-region nodes --master-region skin --output pairs.csv
meshioplusplus split-interface parts.vtu split.vtu --side-region crack --add-cohesive --json
meshioplusplus split-interface parts.vtu split.vtu --side-entries '[[4,2],[7,0]]'
```

`find-interface` and `contact-pairs` accept separate input files; their region selectors are Cell regions for facets and a Point region for slave nodes, respectively. `region-adjacency --regions` accepts comma-separated names (repeat the option to append groups; the Python CLI also accepts space-separated names). In `split-interface`, side-entry cell ids are zero-based global cell ids and local-facet ordinals are zero-based.

---

## meshioplusplus diff

[Compare](./diff.md) two meshes and report whether they are equivalent within a tolerance. The **exit code is nonzero when the meshes differ** and zero when they are equal, so it drops straight into CI / shell scripts / Makefiles.

```
meshioplusplus diff [options] INFILE_A INFILE_B
```

| Option | Short | Description |
|--------|-------|-------------|
| `--atol ATOL` | | Absolute tolerance in `abs_err <= atol + rtol*|expected|` (default `1e-12`) |
| `--rtol RTOL` | | Relative tolerance (default `1e-9`) |
| `--unordered` | | Match points by spatial proximity (tolerant to a shuffled node order) |
| `--exact` | | Only a bitwise-identical result passes (tolerated drift exits nonzero) |
| `--quiet` | `-q` | Print nothing; communicate equality only via the exit code |
| `--json` | | Print the report as JSON, plus `equal` |
| `--input-format-a FORMAT` | | Force the format of the first file |
| `--input-format-b FORMAT` | | Force the format of the second file |

**Examples:**

```sh
meshioplusplus diff a.vtu b.vtu
meshioplusplus diff a.vtu b.vtu --atol 1e-8 --rtol 1e-6
meshioplusplus diff a.msh b.vtu --unordered
meshioplusplus diff expected.vtu actual.vtu --quiet || echo "regression!"
```

---

## meshioplusplus merge

Merge two or more mesh files into one.

```
meshioplusplus merge [options] FILE... OUTFILE
```

Takes two or more input meshes followed by the output file.

| Option | Short | Description |
|--------|-------|-------------|
| `--input-format FORMAT` | `-i` | Force input format (applied to every input) |
| `--output-format FORMAT` | `-o` | Force output format |
| `--weld` | | Merge coincident nodes within `--atol` |
| `--atol ATOL` | | Coincidence tolerance for `--weld` (default `1e-8`) |
| `--data-policy POLICY` | | `intersection` (default, keep only data keys present in every input) or `fill` (keep every key, filling missing rows with NaN) |
| `--drop-duplicate-cells` | | With `--weld`, drop cells that become identical after welding |
| `--no-source-tag` | | Do not add the per-cell `source_mesh_id` tag |
| `--quiet` | `-q` | Do not print the merge summary |

Prints a summary of points/cells in and out (and points welded, with `--weld`) unless `--quiet` is given.

**Examples:**

```sh
meshioplusplus merge a.vtu b.vtu merged.vtu
meshioplusplus merge a.vtu b.vtu c.vtu merged.vtu --weld --atol 1e-6
meshioplusplus merge a.vtu b.vtu merged.vtu --data-policy fill
```

---

## meshioplusplus merge-partitions

Merge the pieces of one decomposition back into one mesh (see [merge partitions](/merge_partitions)): each piece's halo is dropped and the owned cells are merged by `global:node_id` / `global:cell_id`, or by the pieces' `partition:original_*` ids.

```
meshioplusplus merge-partitions [options] PIECE... OUTFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--input-format FORMAT` | `-i` | Force input format (applied to every piece) |
| `--output-format FORMAT` | `-o` | Force output format |
| `--keep-ghosts` | | Keep each piece's halo (each shared cell still comes out once) |
| `--quiet` | `-q` | Do not print the summary |

Prints the pieces merged, the ghost cells dropped and the points and cells out unless `--quiet` is given.

```sh
meshioplusplus merge-partitions p0.vtu p1.vtu p2.vtu p3.vtu serial.vtu
```

---

## meshioplusplus transform

Apply an affine transform to a mesh's point coordinates (see [transform](/transform)).

```
meshioplusplus transform [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--translate x,y,z` | Translation |
| `--scale sx,sy,sz` | Per-axis scale (or a single scalar for uniform) |
| `--rotate axis,deg` | Rotation; `axis` is `x`/`y`/`z` or `nx,ny,nz` (angle in degrees) |
| `--matrix m00,...,m33` | A row-major 4×4 affine matrix (16 values) |
| `--scale-units FACTOR` | Uniform unit-scale factor (e.g. `0.001`) |
| `--rotate-data` | Also rotate vector/tensor `point_data` by the transform |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Give exactly one transform source. Values starting with `-` need the `=` form (`--translate=-1,0,0`).

**Examples:**

```sh
meshioplusplus transform in.vtu out.vtu --translate 1,2,3
meshioplusplus transform in.vtu out.vtu --rotate z,90
meshioplusplus transform in.vtu out.vtu --scale-units 0.001
```

---

## meshioplusplus clean

Weld / prune / de-dup a mesh in one pass (see [clean](/clean)).

```
meshioplusplus clean [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--weld` | Fuse coincident points within `--atol` |
| `--atol ATOL` | Weld tolerance (default `1e-8`) |
| `--remove-orphans` | Drop unused points |
| `--drop-degenerate` | Drop degenerate cells |
| `--drop-duplicates` | Drop exact-duplicate cells |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

With no step flags, the default set runs (remove-orphans + drop-degenerate + drop-duplicates, **no** weld). A removal summary is printed.

**Examples:**

```sh
meshioplusplus clean in.vtu out.vtu
meshioplusplus clean in.vtu out.vtu --weld --atol 1e-6
```

---

## meshioplusplus crop

Extract part of a mesh — inside a bounding box, inside a half-space, or the cells a `cell_data` comparison selects (see [crop](/crop)).

```
meshioplusplus crop [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--bbox xmin,ymin,zmin,xmax,ymax,zmax` | Axis-aligned bounding box |
| `--plane px,py,pz,nx,ny,nz` | Half-space (point + normal), keep `(p−point)·normal ≥ 0` |
| `--where 'NAME OP VALUE'` | A scalar `cell_data` predicate, `OP` one of `<`, `<=`, `>`, `>=`, `==`, `!=`. A non-finite cell value never matches |
| `--mode all\|any` | Keep a cell if ALL (default) or ANY node is inside. `--bbox`/`--plane` only |
| `--record-ids` | Attach original point/cell ids as data arrays |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Give exactly one of `--bbox`/`--plane`/`--where`. Negative values need the `=` form (`--bbox=-1,-1,-1,1,1,1`). `--mode` alongside `--where` is an **error** rather than being ignored: a per-cell value has nothing for an all/any rule to reduce.

**Examples:**

```sh
meshioplusplus crop in.vtu out.vtu --bbox 0,0,0,1,1,1
meshioplusplus crop in.vtu out.vtu --plane 0.5,0,0,1,0,0 --mode any
meshioplusplus crop in.vtu out.vtu --where 'quality:scaled_jacobian < 0.3'

# inside a surface, composed:
meshioplusplus sdf shell.stl field.vtu --resolution 64,64,64 --location center
meshioplusplus crop field.vtu inside.vtu --where 'sdf:distance < 0'
```

---

## meshioplusplus select

Write one named point, cell or side region chosen by geometry, a data or quality threshold, a component or a patch grown from a seed (see [select](/select)). Every criterion given must pass; at least one is required.

```text
meshioplusplus select [options] INFILE OUTFILE
```

| Option | Description |
|---|---|
| `-i/--input-format`, `-o/--output-format` | Explicit formats |
| `-n/--name NAME` | The region's name (required); a region of the same name and kind is replaced |
| `--kind cell\|point\|side` | What the region groups (default `cell`) |
| `--tag N` | The region's integer tag (default `-1`, none) |
| `--box XMIN,YMIN,ZMIN,XMAX,YMAX,ZMAX` | Inside the box |
| `--plane PX,PY,PZ,NX,NY,NZ` | On the `+normal` side of the plane |
| `--sphere CX,CY,CZ,R` | Inside the ball |
| `--mode all\|any\|centroid` | How a cell or side reduces its nodes for the box, plane and ball (default `all`) |
| `--where 'NAME OP VALUE'` | A `point_data` (points) or `cell_data` (cells and sides) comparison |
| `--quality 'METRIC OP VALUE'` | A quality comparison, e.g. `'scaled_jacobian < 0.3'` (cells and sides) |
| `--component K` | The k-th node-connected component, 0-based as `split --by component` numbers its pieces |
| `--seed X,Y,Z` | A patch grown from the facet nearest the point |
| `--feature-angle DEG` | The largest dihedral angle the growth crosses (default `30`) |
| `--normal-tolerance DEG` | The largest angle to the seed's normal (default off) |
| `--all-facets` | Side regions take interior facets too |
| `--json`, `-q/--quiet` | Machine-readable counts, or no summary |

```sh
meshioplusplus select part.vtu part.vtu --name inlet --kind side --seed 0,0,-1
meshioplusplus select part.vtu part.msh --name slivers --quality 'min_dihedral < 10'
```

---

## meshioplusplus slice

Compute the planar cross-section of a mesh — the intersection with a plane, one dimension below the cut cells (a volume mesh → a `triangle`/`quad` surface, a 2D surface → a `line` mesh). See [slice](/slice).

```
meshioplusplus slice [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--origin x,y,z` | A point on the cutting plane (default `0,0,0`) |
| `--normal x,y,z` | The plane normal (default `0,0,1`; non-zero) |
| `--record-parent-ids` | Attach `slice:parent_cell` (the input cell each section cell was cut from) |
| `--chain` | Walk a surface's line section into polylines, with `section:chain` and `section:closed` cell data ([chained sections](/slice#chained-sections)) |
| `--min-length L` | With `--chain`, drop chains shorter than `L` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

`meshioplusplus fit-curves IN [OUT] [--tolerance T] [--snap-angle DEG] [--normal x,y,z] [--min-arc-points N] [--min-arc-sweep DEG] [--json]` (both CLIs) fits lines, arcs and circles to a chained section ([fit curves](/fit_curves)).

`meshioplusplus silhouette IN [OUT] [--normal x,y,z] [--clearance D] [--round-angle DEG] [--arc-segments N] [--extrude] [--region NAME] [--merge-tolerance T] [--json]` (both CLIs) writes the outline of a part along a direction, holes included, as a chained line mesh `fit-curves` reads, offset by a clearance (negative shrinks it) or, with `--extrude`, as the closed surface of the prism over it ([silhouette](/silhouette)).

`meshioplusplus step-elements IN OUT [--patches 1,2] [--segments N] [--json]` (both CLIs) writes the primitives `fit-primitives` fitted as exact STEP planes, balls, lidded cylinders, frusta and tori ([STEP elements](/formats/step#elements)).

`meshioplusplus measure IN SPEC.json [OUT] [--json]` (both CLIs) measures a scan by a spec: elements, dimensions and GD&T tolerances, a table with PASS and FAIL, exit status 1 when a check fails; `meshioplusplus align-datums IN OUT --primary A --secondary B [--origin C] [--json]` lays a measured mesh on its datums ([measure](/measure)).

`meshioplusplus remove-islands IN OUT [--connectivity edge|point] [--min-diagonal F] [--min-area F] [--min-cells N] [--absolute] [--dry-run] [--json]` (both CLIs) drops a scan's small connected components, the thresholds fractions of the whole mesh's diagonal and area unless `--absolute` ([remove islands](remove_islands.md)); `meshioplusplus flip-normals IN OUT [--region NAME] [--json]` reverses the winding of every cell or a region's ([flip normals](flip_normals.md)); `meshioplusplus clip IN OUT [--origin x,y,z] [--normal x,y,z] [--keep below|above] [--no-cap] [--json]` cuts a surface by a plane, keeps a side and caps the cut ([clip](clip.md)). `meshioplusplus offset-surface IN OUT --distance D`, `meshioplusplus thicken IN OUT --thickness T [--side inward|outward|both]` and `meshioplusplus hollow IN OUT --wall W` (both CLIs, each with `[--smooth N] [--json]`) offset a surface, thicken it into a closed shell and hollow a closed one ([offset](offset_surface.md)). `meshioplusplus face-support SOLID SCAN [OUT]`, `meshioplusplus fit-cad-iterate SCAN OUT [--step PATH] [--part-class C] ...` and `meshioplusplus constrain-primitives IN OUT [--force A:B:REL] [--forbid A:B:REL] ...` (both CLIs, each with `--json`) close the reverse-engineering loop ([closing the CAD loop](fit_cad_loop.md), [constraining primitives](constrain_primitives.md)). `meshioplusplus recognize-holes IN [OUT] [--solid SOLID] [--tolerance T] [--angle-tolerance DEG] [--units NAME] [--json]` (both CLIs) lists the holes of a fitted skin and the grids and bolt circles they make ([recognising holes](recognize_holes.md)). `meshioplusplus profile-solid SKETCH OUT --features 'extrude:10;fillet:0.5' [--step PATH] [--scan SCAN]` (both CLIs) builds a profile solid through OpenCASCADE ([profile solids](profile_solid.md)).

`meshioplusplus sections IN OUT --offsets=a,b,... [--direction x,y,z] [--min-length L] [--record-parent-ids]` (both CLIs) slices a surface at the planes `n . x = offsets[k]` and merges the chained sections, with `section:offset` cell data.

Negative components need the `=` form (`--normal=0,0,-1`). Unlike `crop`, which keeps whole cells on one side, `slice` computes the intersection itself.

**Examples:**

```sh
meshioplusplus slice in.vtu section.vtu --origin 0,0,0.5 --normal 0,0,1
meshioplusplus slice part.msh section.vtu --normal=0,0,-1 --record-parent-ids
```

---

## meshioplusplus isosurface

Compute the level set(s) of a scalar `point_data` field — the data-driven sibling of `slice`, and like it one dimension below the cut cells (a volume mesh → a `triangle`/`quad` surface, a 2D surface → a `line` contour). See [isosurface](/isosurface).

```
meshioplusplus isosurface [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--array NAME` | The `point_data` array to contour (**required**) |
| `--values v1,v2,…` | The isovalues (**required**); sorted ascending, duplicates dropped |
| `--component I` | Component of a multi-component array; the row magnitude by default |
| `--record-parent-ids` | Attach `iso:parent_cell` (the input cell each contour cell was cut from) |
| `--method tetra\|dual` | `tetra` (default) cuts every cell; `dual` is [dual contouring](/isosurface#dual-contouring-method-dual), one quadrilateral per crossed interior edge, sharp features kept |
| `--gradient NAME` | `dual` only: a three-component `point_data` gradient to use instead of the computed one |
| `--json` | Print `cells_out`, `num_vertices_pulled` and `num_crossing_faces` as JSON |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Negative isovalues need the `=` form (`--values=-1.5`). A `cell_data` name is rejected: cell data is piecewise constant and has no level set — convert it with `meshioplusplus data to-point` first. Every contour cell is tagged with `iso:value` (Float64) and `iso:index` (Int64, the ordinal — the integer tag `split --by region --tag …` needs).

**Examples:**

```sh
meshioplusplus isosurface part.vtu shell.vtu --array T --values 350
meshioplusplus isosurface part.vtu shells.vtu --array T --values 300,350,400
meshioplusplus isosurface part.vtu shell.vtu --array v --values=-1.5 --component 2

# one file per contour, via the integer ordinal tag
meshioplusplus split shells.vtu 'contour_{key}.vtu' --by region --tag iso:index
```

---

## meshioplusplus split

Partition a mesh into several files by type, region, named Cell regions, or connected component (see [split](/split)).

```
meshioplusplus split [options] INFILE OUTPATTERN
```

`OUTPATTERN` must contain `{key}`, replaced by each piece's key.

| Option | Description |
|--------|-------------|
| `--by type\|region\|regions\|component` | Split criterion (default `type`) |
| `--tag NAME` | For `--by region`: the integer `cell_data` name to split on (unused by `regions`) |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Prints how many pieces were produced and their sizes. `--by regions` (plural) is one piece per named **Cell** [region](/regions) and is **not a partition** — a cell in several regions lands in several pieces, and `Point`/`Side` regions produce no piece at all. Run [`meshioplusplus regions`](#meshioplusplus-regions) first to see what a mesh's regions are.

**Examples:**

```sh
meshioplusplus split in.vtu 'out_{key}.vtu' --by type
meshioplusplus split in.vtu 'out_{key}.vtu' --by component
meshioplusplus split in.inp 'part_{key}.vtu' --by regions
```

---

## meshioplusplus regions

List a mesh's named [regions](/regions) — name, kind, dimension, tag, and entry count (not the entries themselves).

```
meshioplusplus regions [options] INFILE [OUTFILE]
```

| Option | Description |
|--------|-------------|
| `--input-format` (`-i`) | Force input format |
| `--output-format` (`-o`) | Force output format (with edits) |
| `--json` | Emit the regions as JSON |
| `--union OUT=A,B[,...]` | Add `OUT`, the union of regions `A`, `B`, ... |
| `--intersection OUT=A,B[,...]` | Add `OUT`, the entries in every one of them |
| `--difference OUT=A,B[,...]` | Add `OUT`, the entries of `A` in none of the others |
| `--rename OLD=NEW` | Rename a region |
| `--retag NAME=TAG[:DIM]` | Set a region's tag (and dimension); `NAME=:DIM` keeps the tag |
| `--delete NAME` | Remove a region |
| `--drop-inputs` | The set operations remove their input regions |

With any edit flag it [edits the regions](/regions#editing-regions) instead of listing them: the edits apply in command-line order to the mesh read from `INFILE`, the result is written to `OUTFILE`, and the resulting region list is printed. A region name may be prefixed `point:`, `cell:` or `side:` to pick one of several regions sharing a name; a name that still matches several, or none, is an error.

Goes through the same cheap path `info --fast`/`read_metadata` use rather than a full read: whenever the summary already comes from an in-memory mesh (every format lacking a native metadata path, plus Exodus, which always falls back), regions cost nothing extra to report; the native metadata paths of VTU/VTP/XDMF (since v16.27.0) and Gmsh 4.1 read them from their headers and array sizes.

**Example:**

```sh
meshioplusplus regions bracket.inp
# <meshio++ mesh regions> (2)
#   fixed (point, 12 entries, tag=1)
#   solid (cell, 340 entries, dim=3, tag=2)
```

```sh
meshioplusplus regions model.msh bc.msh --union inlet=inlet_a,inlet_b \
    --difference wall=skin,inlet,outlet --retag side:wall=10 --delete scratch
```

---

## meshioplusplus stats

Print geometric statistics of a mesh (see [stats](/stats)).

```
meshioplusplus stats [options] INFILE
```

| Option | Description |
|--------|-------------|
| `--json` | Emit the statistics as JSON |
| `--input-format` (`-i`) | Force input format |

Prints the bounding box, extent, centroid, per-cell-type counts, total area, signed/unsigned volume, and inverted-cell count. This complements `info` (which is topological) with geometric measures.

**Examples:**

```sh
meshioplusplus stats mesh.vtu
meshioplusplus stats mesh.vtu --json
```

---

## meshioplusplus convert-cells

Convert a mesh's element representation (see [convert_cells](/convert_cells)). Distinct from `convert`, which changes the *file format*.

```
meshioplusplus convert-cells [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--mode linearize\|simplexify\|elevate` | Conversion to perform (default `linearize`) |
| `--record-parent-ids` | Attach `convert:parent_cell` cell_data of the source cell indices |
| `--order N` | Target order of `elevate` (default 2) or `reduce` (default 1) |
| `--full` | Elevate to the full-Lagrange family (`quad9`, `hexahedron27`, the VTK Lagrange orders) |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

`linearize` drops higher-order nodes (`tetra10` → `tetra`) and prunes the points that become unreferenced; `simplexify` decomposes cells into simplices of the same dimension (`hexahedron` → 6 `tetra`); `elevate` promotes linear cells to serendipity quadratic (`triangle` → `triangle6`), adding a node per unique edge. A polyhedron block under `simplexify`, and `quad9`/`hexahedron27` under `elevate`, are errors.

**Examples:**

```sh
meshioplusplus convert-cells in.msh out.vtu --mode linearize
meshioplusplus convert-cells in.msh out.vtu --mode simplexify --record-parent-ids
meshioplusplus convert-cells in.msh out.vtu --mode elevate
```

---

## meshioplusplus tessellate

Isoparametric subdivision of a mesh's five higher-order cell types onto a refinement lattice, so a curved cell becomes a set of ordinary linear ones a downstream tool can render or mesh further (see [curved tessellation](/tessellation)).

```
meshioplusplus tessellate [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--levels N` | Divisions per axis of the reference lattice (default `2`) |
| `--no-curved` | Disable curved-cell handling entirely (a full no-op) |
| `--no-fields` | Do not interpolate point_data/cell_data onto the output |
| `--record-stencil` | Also attach `tessellate:stencil`/`weights` as real point_data (expensive; needed to reconstruct a `Tessellation` after a file round trip) |
| `--json` | Print the report as JSON instead of the summary |
| `--quiet` (`-q`) | Suppress the summary output |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

A provenance map (`Tessellation.gather`/`.scatter`/`.aggregate`) moves data between the tessellated mesh and its source; the summary reports `num_curved_source_cells`/`num_pass_through_source_cells` and whether the output is watertight. `--json` prints the full report, the same keys from both CLIs: `levels`, `curved`, `num_source_points`, `num_source_cells`, `num_curved_source_cells`, `num_pass_through_source_cells`, `num_points`, `num_cells`, `stencil_width` and a `watertight` object with `num_boundary_facets`, `num_interior_facets` and `num_facets_with_bad_count` (zero for a conforming tessellation) — `Tessellation.schema` without its `version`.

**Examples:**

```sh
meshioplusplus tessellate curved.msh flat.vtu
meshioplusplus tessellate curved.msh flat.vtu --levels 4 --record-stencil
meshioplusplus tessellate curved.msh flat.vtu --json
```

---

## meshioplusplus subdivide

Polyhedrally refine a mesh: split every eligible 3D cell into one polyhedral child per face, connected to a new interior point (see [subdivide](/subdivide)). Distinct from `refine`, which is built on fixed same-type templates and raises by name on a polyhedron.

```
meshioplusplus subdivide [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--record-parent-ids` | Attach `subdivide:parent_cell` cell_data of the source cell indices |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

No per-type template table is needed: tabulated types (reduced to corners for a quadratic variant) and existing polyhedron blocks are handled uniformly. Automatically conforming — no closure flag, unlike `refine`. Non-3D blocks and the full-Lagrange family (no face table) pass through unchanged.

**Example:**

```sh
meshioplusplus subdivide bracket.msh bracket_subdivided.vtu --record-parent-ids
```

---

## meshioplusplus agglomerate

Polyhedrally coarsen a mesh: merge groups of cells into single larger polyhedral cells via greedy seed-and-grow over the shared-face dual (see [agglomerate](/agglomerate)). Distinct from `decimate`, whose fixed-template QEM edge collapse has no analogue for merging arbitrary polyhedral cells.

```
meshioplusplus agglomerate [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--target-group-size N` | Approximate member cells per output group (default `8`) |
| `--merge-coplanar-faces` | Fuse the coplanar faces two groups (or a group and the boundary) share into one polygon |
| `--coplanar-angle DEG` | Largest normal deviation still coplanar (default `1`) |
| `--min-sphericity S` | Refuse an absorption that would drop a group's sphericity below `S` (default `0`, off) |
| `--json` | Print `cells_in`, `cells_out`, `num_faces_merged` and `num_rejected` as JSON |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Non-volume blocks pass through unchanged; points are never pruned or renumbered (`clean --remove-orphans` is the follow-up for a minimal point set). Conserves volume exactly. `--target-group-size 1` groups every cell by itself.

**Example:**

```sh
meshioplusplus agglomerate fine.vtu coarse.vtu --target-group-size 8
meshioplusplus agglomerate fine.vtu coarse.vtu --merge-coplanar-faces --min-sphericity 0.7 --json
```

---

## meshioplusplus tet-to-poly

Convert a tetrahedral mesh into its polyhedral dual, median or Voronoi: one polyhedron per vertex (see [tetrahedral ⇄ polyhedral](/tet_poly)).

```
meshioplusplus tet-to-poly [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--feature-angle DEG` | Boundary triangles whose normals differ by more start a new dual boundary face (default `1`) |
| `--point-data-to-cell-data` | Also copy each vertex's `point_data` onto its dual cells as `cell_data` |
| `--record-vertex-ids` | Attach a `dual:vertex` `cell_data` array with each cell's source vertex |
| `--dual median\|voronoi` | `median` (default) rings the centroids around each edge; `voronoi` cuts the Voronoi cells of the vertices at the skin |
| `--collapse-edges S` | `voronoi` only: collapse the edges shorter than `S` times the tetrahedra's median edge (default `0`: none) |
| `--json` | Print the counters as JSON |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Each `tetra` block becomes a `polyhedron` block and each `triangle` block a `polygon` block; other blocks are dropped. The input points keep their indices.

**Example:**

```sh
meshioplusplus tet-to-poly domain.msh domain_poly.vtu --json
```

---

## meshioplusplus poly-to-tet

Decompose a polyhedral (or mixed) mesh into tetrahedra: `convert-cells --mode simplexify`, except that a polyhedron that already is a tetrahedron becomes that one `tetra` (see [tetrahedral ⇄ polyhedral](/tet_poly)).

```
meshioplusplus poly-to-tet [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--record-parent-ids` | Attach a `convert:parent_cell` `cell_data` array |
| `--json` | Print `cells_in`, `cells_out`, `num_exact_tets` and `num_fanned_cells` as JSON |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

**Example:**

```sh
meshioplusplus poly-to-tet domain_poly.vtu domain_tets.vtu --json
```

---

## meshioplusplus data stats

Variance, quantiles and histograms of data arrays, whole mesh and per region ([statistics per region](/data_statistics)). Python CLI only.

```
meshioplusplus data stats [options] INFILE
```

`--arrays`, `--location point|cell`, `--quantiles 0.05,0.5,0.95` (empty for none), `--bins N`, `--ddof`, `--weighted` (cell location), `--no-regions` and `--json`.

## meshioplusplus sequence-stats

Per-point (or per-cell) statistics of data arrays over the steps of a sequence, one step in memory at a time (see [statistics over time](/sequence_stats)).

```
meshioplusplus sequence-stats [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--arrays NAME[,NAME...]` | The arrays to reduce (default: every numeric array of the first step) |
| `--stats mean,std,min,max,sum` | The statistics (default `mean,std`) |
| `--ddof N` | Delta degrees of freedom of `std`: `0` population, `1` sample (default `0`) |
| `--location point\|cell` | `point_data` or `cell_data` (default `point`) |
| `--time-from auto\|file\|filename\|index` | Where the step times come from |
| `--json` | Emit the report: `output`, `num_steps`, `first_time`, `last_time`, `arrays` |

A Python CLI verb only. The output carries `<array>:<statistic>` and the first step's geometry.

## meshioplusplus sequence-derivative

The time derivative of an array over a sequence, written as a sequence (see [statistics over time](/sequence_stats)).

```
meshioplusplus sequence-derivative [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--array NAME` | The array to differentiate (required) |
| `--scheme central\|forward` | Second-order central (one-sided at the ends) or forward (default `central`) |
| `--output-name NAME` | The derivative's name (default `<array>:dt`) |
| `--location`, `--time-from` | As for `sequence-stats` |
| `--json` | Emit `output`, `num_steps` and `files` |

`OUTFILE` is a `{step}`/`{index}` pattern or a series file. A Python CLI verb only.

## meshioplusplus resample

Resample a transient sequence onto new times, holding at most two source steps in memory (see [Resampling onto new times](./sequences.md#resampling-onto-new-times)).

```
meshioplusplus resample [options] INPUT OUTPUT (--times SPEC | --times-from PATTERN)
```

`INPUT` is a quoted glob (`'out_*.vtu'`) or the first file, with `--input` for each further one. `OUTPUT` is a `{step}`/`{index}` pattern (one file per target time) or a series file of a format that carries time.

| Option | Description |
|--------|-------------|
| `--times SPEC` | The target times: `START:STOP:STEP` (`STOP` included) or a comma list `T1,T2,...` |
| `--times-from PATTERN` | Take the target times from another sequence (a quoted glob), resolved with the same `--time-from` |
| `--method M` | `linear` (default; blend the bracketing steps), `nearest` or `previous` |
| `--clamp` | A target outside the source range takes the end step instead of failing |
| `--blend-points` | Blend the point coordinates too (a moving mesh) |
| `--time-from SRC` | Where the source times come from: `auto` (default), `file`, `filename` or `index` |
| `--input FILE` | An extra input file, appended after `INPUT`; repeatable |
| `--input-format` (`-i`) | Force the input format |
| `--json` | Print `method`, `num_steps` and the target `times` as JSON |

**Examples:**

```sh
meshioplusplus resample 'run/out_*.vtu' 'uniform/u_{index}.vtu' --times 0:2:0.1
meshioplusplus resample 'fine/out_*.vtu' fine_on_coarse.xdmf --times-from 'coarse/out_*.vtu'
```

---

## meshioplusplus refine

Refine a mesh, subdividing cells into same-type children — every cell, or a selected subset with a conforming closure (see [refine](/refine)).

```
meshioplusplus refine [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--levels N` | How many times to subdivide (default `1`) |
| `--record-parent-ids` | Attach `refine:parent_cell` cell_data of the original cell indices |
| `--cells i,j,k` | Refine only these global (block-major) cells |
| `--region NAME` | Refine a named region (a cell region selects its cells, a point region every cell touching it; a side region is an error) |
| `--where "EXPR"` | Refine the cells satisfying a threshold on a scalar cell_data array, e.g. `"quality:scaled_jacobian < 0.3"` |
| `--closure redgreen\|propagate\|balanced` | How to resolve hanging nodes (default `redgreen`) |
| `--record-levels` | Attach `refine:level` cell_data of each cell's refinement depth |
| `--record-hierarchy` | Attach `refine:cell_id`/`refine:parent_id` cell_data — the persistent parent/child hierarchy a multigrid caller resolves across the sequence of meshes it keeps; also forces `refine:entity` to be attached even when the closure leaves no hanging node |
| `--undo-green-first` | Undo the input's green closures first, from its own `refine:cell_id`/`refine:parent_id` hierarchy |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

At most one of `--cells`, `--region` and `--where` may be given; with none, every cell is refined. `--closure redgreen` keeps the extra refinement local — a single refined quadrilateral costs one row of a structured grid, a hexahedron one dual sheet. `--closure propagate` is defined for every cell type but reaches the whole edge-connected component, so on a connected mesh it *is* the uniform refinement. `--closure balanced` does not close at all: it keeps the hanging nodes and only enforces 2:1 balance, so the output is **not conforming** (the constrained nodes are listed in `refine:hanging`) but the cost is bounded by the selection — one cell of a 4×4×4 block costs 7 extra cells, against 61 and 448.

One level splits a `triangle`/`quad` into 4 and a `tetra`/`wedge`/`hexahedron` into 8, inserting nodes at edge, quad-face and body midpoints. Those nodes are shared between neighbouring cells, so the result has no hanging nodes, and `point_data` is interpolated onto them. Higher-order cells, `pyramid`, and ragged polygon/polyhedron blocks have no same-type subdivision and are errors — `convert-cells --mode linearize` (or `--mode simplexify`) first.

Note the cell count grows as `4^levels` (2D) or `8^levels` (3D), so `--levels 3` is already a 512× increase on a volume mesh.

**Examples:**

```sh
meshioplusplus refine in.msh out.vtu
meshioplusplus refine in.msh out.vtu --levels 2
meshioplusplus refine coarse.vtu fine.vtu --levels 2 --record-parent-ids
meshioplusplus refine coarse.vtu graded.vtu --cells 12,13,44 --record-levels
meshioplusplus refine coarse.vtu graded.vtu --where "quality:scaled_jacobian < 0.3"
meshioplusplus refine coarse.vtu fine.vtu --cells 12,13 --record-hierarchy
```

---

## meshioplusplus undo-green

Restore a transitional (green) cell back to its coarse parent, read verbatim from the COARSE mesh — the standard "restore and re-split from scratch" rule for a selective refinement pass over a region a prior pass already closed up (see [green-element undo](/undo_green)). A two-mesh verb, like `interpolate`.

```
meshioplusplus undo-green [options] COARSE FINE OUTFILE
meshioplusplus undo-green [options] FINE OUTFILE
```

With two paths the groups come from FINE's own `refine:cell_id`/`refine:parent_id` hierarchy and the coarse mesh is not needed (roadmap 9.6.1).

| Option | Description |
|--------|-------------|
| `--quiet` (`-q`) | Suppress the undo summary |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input (both files) / output format |

`FINE` must be the output of a prior `refine COARSE FINE --record-hierarchy --record-levels` call (both flags — `--record-hierarchy` alone does not imply `--record-levels`); it fails by name otherwise, or when a `refine:parent_id` cannot be resolved against `COARSE`'s id space. The six reserved `refine:*` arrays are dropped from the output. Only a single-pass (`--levels 1`) hierarchy is supported.

**Examples:**

```sh
meshioplusplus refine coarse.vtu fine.vtu --cells 12,13 --record-hierarchy --record-levels
meshioplusplus undo-green coarse.vtu fine.vtu restored.vtu
meshioplusplus refine restored.vtu regraded.vtu --cells 44,58 --record-hierarchy --record-levels
```

---

## meshioplusplus subdivide-surface

Loop or Catmull-Clark subdivision of a surface with Hoppe crease and boundary rules (see [smooth subdivision](/subdivide_surface)).

```
meshioplusplus subdivide-surface [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--scheme loop\|catmull_clark` | Loop (triangles, default) or Catmull-Clark (polygons to quads) |
| `--levels N` | Subdivision levels (default 1) |
| `--crease-angle DEG` | Dihedral angle above which an edge is a sharp crease (default 60; 0 disables) |
| `--no-preserve-boundary` | Smooth open boundaries like interior edges |
| `--no-interpolate` | Do not interpolate floating-point point data |
| `--record-parent-ids` | Attach `subdivide:parent_cell` |
| `--json` | Emit `output`, `num_cells`, `num_crease_edges`, `num_boundary_edges` |

---

## meshioplusplus convert-units

Convert every declared field unit (`meshio:unit:<array>`) and the points to a consistent unit system (see [units and CRS](/units)).

```
meshioplusplus convert-units [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--system SI\|mm-t-s\|mm-kg-ms\|cm-g-s\|mm-g-ms` | Target system (default SI) |
| `--lenient` | Leave arrays without a declared unit unchanged, with a warning, instead of failing |
| `--json` | Emit `output`, `system`, `num_arrays_converted` |

---

## meshioplusplus mesh-boolean

Union, difference or intersection of two closed, oriented triangle surfaces through the registered boolean provider, Manifold (see [surface booleans](/mesh_boolean)).

```
meshioplusplus mesh-boolean [options] A B OUTFILE
```

| Option | Description |
|--------|-------------|
| `--op union\|difference\|intersection` | The boolean (default union) |
| `--backend NAME` | Insist on this provider (default: the registered one) |
| `--json` | Emit `output`, `backend`, `num_triangles` |

---

## meshioplusplus decimate

Reduce a surface mesh's face count by quadric-error-metric edge collapse — the resolution-reducing inverse of `refine` (see [decimation](/decimate)).

```
meshioplusplus decimate [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--ratio R` | Fraction of the (triangulated) faces to KEEP, in (0, 1] |
| `--target-faces N` | Absolute face count to stop at (within one collapse) |
| `--max-error E` | Collapse only while the cheapest quadric error is at most `E` |
| `--max-deviation D` | The lightest mesh whose two-sided sample distance from the input is at most `D` on the `--coverage` share (roadmap 7.8.5) |
| `--coverage C` | The share of samples `--max-deviation` holds for (default `0.999`) |
| `--max-faces N` | At most `N` faces, a cap on any criterion (alone, the target) |
| `--placement P` | `optimal` (default), `midpoint`, or `endpoint` |
| `--no-preserve-boundary` | Allow boundary vertices to collapse (the outline may change) |
| `--no-preserve-features` | Allow sharp corners/creases to collapse |
| `--feature-angle A` | Degrees between face normals above which a vertex is a feature (default `30`) |
| `--quiet` (`-q`) | Do not print the collapse summary |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Exactly one of `--ratio`, `--target-faces`, `--max-error` and `--max-deviation` must be given (`--max-faces` alone counts as one; see [deviation-bounded decimation](decimate.md#deviation-bounded-decimation)). Surface meshes only: `quad`/`polygon` blocks are triangulated first (the output is all-triangle), and a volume mesh is an error — run `extract-surface` first. Boundary and feature vertices are pinned by default, and the link condition plus a normal-flip guard reject any collapse that would change topology or fold the surface.

**Examples:**

```sh
meshioplusplus decimate scan.stl coarse.stl --ratio 0.25
meshioplusplus decimate skin.vtu coarse.vtu --target-faces 5000
meshioplusplus decimate skin.vtu coarse.vtu --max-error 1e-6 --placement midpoint
meshioplusplus decimate scan.stl light.stl --max-deviation 0.05 --max-faces 50000
meshioplusplus decimate open_patch.vtu out.vtu --ratio 0.1 --no-preserve-features -q
```

---

## meshioplusplus decimate-volume

Reduce a tetrahedral mesh's cell count by quadric-error-metric **tet**-edge collapse — the volume-mesh sibling of `decimate`, a separate verb rather than a mode on it (see [volume decimation](/decimate_volume)).

```
meshioplusplus decimate-volume [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--ratio R` | Fraction of the tets to KEEP, in (0, 1] |
| `--target-cells N` | Absolute tet count to stop at (within one collapse) |
| `--max-error E` | Collapse only while the cheapest boundary-touching quadric error is at most `E` |
| `--placement P` | `optimal` (default), `midpoint`, or `endpoint` |
| `--preserve-boundary` | Pin every boundary vertex outright, reproducing `decimate`'s own default instead of letting boundary vertices participate |
| `--no-preserve-features` | Allow sharp boundary corners/creases to collapse |
| `--feature-angle A` | Degrees between boundary-triangle normals above which a vertex is a feature (default `30`) |
| `--quiet` (`-q`) | Do not print the collapse summary |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Exactly one of `--ratio`, `--target-cells` and `--max-error` must be given. Tet meshes only: a non-tetra 3D block is an error — run `convert-cells --mode simplexify` first. Note `--preserve-boundary` is opt-**in** here, the mirror image of `decimate`'s opt-out `--no-preserve-boundary` — boundary vertices participate in decimation by real quadric error by default. Validity guards reject any collapse that would change topology, invert a tet, or (for boundary-touching collapses) fold the outer surface.

**Examples:**

```sh
meshioplusplus decimate-volume solid.vtu coarse.vtu --ratio 0.25
meshioplusplus decimate-volume solid.vtu coarse.vtu --target-cells 5000
meshioplusplus decimate-volume solid.vtu coarse.vtu --max-error 1e-6 --placement midpoint
meshioplusplus decimate-volume solid.vtu coarse.vtu --ratio 0.1 --preserve-boundary -q
```

---

## meshioplusplus adapt

Remesh a simplicial mesh to a size or a metric with [MMG](/mmg): mmg3d for tetrahedra, mmg2d for a planar triangle mesh, mmgs for another triangle surface. Needs a build with `MESHIOPLUSPLUS_WITH_MMG`; otherwise it fails naming the flag.

```
meshioplusplus adapt [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--hsiz H` | A constant target edge size |
| `--size NAME` | A one-component `point_data` array: the size per point |
| `--metric NAME` | A six-component (three in 2-D) `point_data` metric in the lower-triangle order of a Medit `.sol` |
| `--hmin`, `--hmax`, `--hausd`, `--hgrad`, `--hgradreq` | MMG's sizes, Hausdorff distance and gradations (MMG's defaults when absent) |
| `--angle-detection DEG` | Ridge angle in degrees (default `45`; `0` turns detection off) |
| `--optim`, `--noinsert`, `--noswap`, `--nomove`, `--nosurf`, `--nreg`, `--opnbdy` | MMG's switches |
| `--frozen REGION` | A point region MMG must keep |
| `--required REGION` | A region whose entities MMG must keep (repeatable) |
| `--verbose-mmg N` | MMG's verbosity (default `-1`, silent) |
| `--quiet` (`-q`) | Do not print the summary |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Give at most one of `--hsiz`, `--size` and `--metric`. Cell and side regions come back under their names; other point and cell data is dropped. The summary names the MMG library, its status (`success`, or `low failure` for a valid mesh MMG could not finish) and the counts in and out.

```sh
meshioplusplus adapt part.mesh out.mesh --hsiz 0.05 --hausd 0.001
meshioplusplus adapt square.vtu out.vtu --metric metric --required inlet
```

---

## meshioplusplus discretize-levelset

Embed the isovalue of a `point_data` level set conformally in a simplicial mesh and remesh both sides with [MMG](/mmg#discretize_levelset) (mmg3d, mmg2d or mmgs by the mesh, as `adapt`). Needs a build with `MESHIOPLUSPLUS_WITH_MMG`.

```
meshioplusplus discretize-levelset --level-set NAME [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--level-set NAME` | The one-component `point_data` level set (required) |
| `--isovalue V` | The value to cut at (default `0`) |
| `--rmc F` | Remove the cut's components smaller than this volume fraction (MMG's `rmc`) |
| `--material REF,SPLIT,IN,OUT` | A material: the cells of `medit:ref` `REF` cut (`SPLIT` 1) into `IN` and `OUT`, or kept whole (`SPLIT` 0); repeatable |
| `adapt`'s MMG options | `--hmin` … `--required`, `--verbose-mmg`, `--quiet`, `-i`/`-o` |

The elements carry `medit:ref` (3 inside, 2 outside, or the materials') and the cell regions `inside` and `outside`; the interface is the side region `interface`.

```sh
meshioplusplus discretize-levelset box.vtu cut.vtu --level-set sdf:distance --hausd 0.005
```

---

## meshioplusplus mesh-2d

Triangulate the planar domain the `line` cells of a mesh bound with [MMG](/mmg#mesh_domain)'s `MMG2D_mmg2dmesh`. Needs a build with `MESHIOPLUSPLUS_WITH_MMG`.

```
meshioplusplus mesh-2d [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--hsiz H` | A constant target edge size |
| `--size NAME` | A one-component `point_data` array: the size at the boundary's points |
| `--hole X,Y` | A point inside a region to leave out (repeatable) |
| `adapt`'s MMG options | `--hmin` … `--required`, `--verbose-mmg`, `--quiet`, `-i`/`-o` |

Each enclosed region is a cell region `subdomain:<k>`; the summary adds the subdomain and hole counts.

```sh
meshioplusplus mesh-2d annulus.vtu out.vtu --hsiz 0.05 --hole 0,0
```

---

## meshioplusplus move

Move a tetrahedral or planar triangle mesh by the displacement of part of its boundary and remesh as it deforms, with [MMG](/mmg#move)'s Lagrangian mode. Needs a build with `MESHIOPLUSPLUS_WITH_MMG` and an MMG built with ELAS.

```
meshioplusplus move --displacement NAME --moving REGION [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--displacement NAME` | The `point_data` displacement vector (required) |
| `--moving REGION` | A cell or side region whose boundary facets move (required, repeatable); the rest of the boundary stays |
| `--lagrangian 0\|1\|2` | MMG's `lag`: 0 moves only, 1 also swaps (default), 2 also inserts and collapses |
| `adapt`'s MMG options | `--hmin` … `--required`, `--verbose-mmg`, `--quiet`, `-i`/`-o` |

```sh
meshioplusplus move holed.vtu moved.vtu --displacement d --moving hole
```

---

## meshioplusplus remesh

Replace a **surface** mesh's own triangulation with a new, near-uniformly-sized, well-shaped one at a caller-chosen vertex count, by approximated centroidal Voronoi diagram (ACVD) clustering (see [remeshing](/remesh)).

```
meshioplusplus remesh [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--num-clusters N` | Target output vertex count (required) |
| `--subdivide N` | Uniform `refine` passes applied before clustering; `-1` (default) auto-picks from `--subsample-ratio` |
| `--subsample-ratio R` | Target items per cluster driving the auto-`subdivide` pick (default `10`) |
| `--max-subdivide N` | Cap on the auto-picked subdivide count (default `4`) |
| `--iterations N` | Energy-minimisation sweeps (default `10`) |
| `--repair-passes N` | Max repair passes for disconnected/non-manifold clusters (default `3`) |
| `--metric isotropic\|quadric\|anisotropic` | Clustering metric (default `isotropic`) |
| `--gradation G` | Curvature-weighting exponent; `0` (default) disables curvature weighting entirely |
| `--no-preserve-boundary` | Let boundary-adjacent triangles drop from the dual instead of emitting a boundary `line` block |
| `--max-anisotropy A` | `metric anisotropic` only: cap on a vertex's principal-curvature-length ratio (default `4`) |
| `--quiet` (`-q`) | Do not print the clustering summary |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

The output is a brand-new mesh with new points and new connectivity — there is no point/cell map, and `point_data`/`cell_data`/named regions are dropped (`field_data` passes through); transfer a field with `interpolate`/`conservative-interpolate` afterwards. `--metric anisotropic` shapes clusters with a per-vertex curvature tensor rather than isotropic distance, so elongated features (a fillet, a pipe, a rib) get elongated elements; `--max-anisotropy` is an error under any other `--metric`.

**Examples:**

```sh
meshioplusplus remesh bracket.stl out.vtu --num-clusters 5000
meshioplusplus remesh bracket.stl out.vtu --num-clusters 5000 --metric quadric
meshioplusplus remesh bracket.stl out.vtu --num-clusters 5000 --metric anisotropic --max-anisotropy 4
meshioplusplus remesh bracket.stl out.vtu --num-clusters 2000 --gradation 1.5 --no-preserve-boundary -q
```

---

## meshioplusplus remesh-volume

Retetrahedralize a **volume** mesh (or a closed surface) at a caller-chosen resolution by isosurface stuffing on a graded body-centered cubic (BCC) lattice — the volumetric sibling of `remesh` (see [volumetric remeshing](/remesh_volume)). Unlike `remesh`, this accepts a volume mesh directly; its boundary is extracted internally.

```
meshioplusplus remesh-volume [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--resolution nx,ny,nz` | Cell counts of the root lattice (exactly one of `--resolution`/`--cell-size`) |
| `--cell-size S` | Cubic cell size of the root lattice |
| `--bounds xlo,ylo,zlo,xhi,yhi,zhi` | Explicit bounds; the mesh's own bounding box by default (negatives need the `--bounds=` form) |
| `--padding P` | Grow the box by this on every side, in world units |
| `--padding-relative R` | Grow the box by this fraction of its diagonal (default `0.1`) |
| `--max-cells N` | Refuse to generate a root lattice above this many cells |
| `--max-tets N` | Refuse an output with more tets than this (checked after cutting; unlike `--max-cells`, has no "lifts the limit" value) |
| `--method cut\|stuffing` | `stuffing` (default) bounds the dihedral angles and keeps the boundary manifold; `cut` was the default before v24.0.0 |
| `--warp-fraction F` | `cut` only (another value than the default is an error under `stuffing`): fraction of a lattice vertex's shortest incident edge within which it may be warped onto the surface; `0` disables warping (default `0.35`; negatives need the `--warp-fraction=` form) |
| `--sign pseudonormal\|winding-number` | How lattice vertices are classified inside/outside |
| `--watertight-check off\|warn\|error` | What to do about a non-watertight input surface (default `warn`) |
| `--quiet` (`-q`) | Do not print the run summary |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

The output is a brand-new single-`tetra`-block mesh with new points and new connectivity — there is no point/cell map, and `point_data`/`cell_data`/named regions are dropped (`field_data` passes through); transfer a field with `interpolate`/`conservative-interpolate` afterwards. Under `--method cut`, warping trades a small, measured chance of non-manifold boundary edges (reported as `non-manifold edges` in the summary) for better boundary tets; `--warp-fraction 0` gives an exactly watertight but lower-quality boundary. See [remesh_volume](/remesh_volume) for the two methods measured.

**Examples:**

```sh
meshioplusplus remesh-volume part.vtu out.vtu --cell-size 0.5
meshioplusplus remesh-volume part.vtu out.vtu --resolution 64,64,64 --method cut --warp-fraction 0.2
meshioplusplus remesh-volume part.vtu out.vtu --cell-size 0.5 --method cut
meshioplusplus remesh-volume surface.stl out.vtu --cell-size 0.3 --watertight-check error
```

---

## meshioplusplus optimize-volume

ODT-remesh a **tetrahedral** mesh: raise its worst element quality by relocating vertices AND changing connectivity, predicate-free — by default raising the least dihedral angle and never lowering it (guarded relocation, 2-3 flips, edge and multi-face removal, worst-cell smoothing), or with `--objective energy` the ODT energy with scaled-Jacobian flips — the genuine "ODT remeshing" sibling of `remesh-volume` (which generates a fresh lattice mesh) and of `smooth --method odt` (which only moves points on fixed connectivity). See [ODT remeshing](/optimize_volume).

```sh
meshioplusplus optimize-volume [options] INFILE OUTFILE
```

| Option | Description |
| --- | --- |
| `--max-iterations N` | optimisation sweeps (relocation + flips); stops early at a fixed point (default: 10) |
| `--no-relocate` | skip the ODT vertex-relocation half (flips only) |
| `--no-flip` | skip the topological-flip half (reduces to ODT smoothing) |
| `--no-preserve-boundary` | allow boundary vertices to move during relocation (may drift off the surface) |
| `--min-improvement E` | strict gain a move must deliver to be accepted: degrees of dihedral angle under `worst`, scaled Jacobian under `energy` (default: 1e-6) |
| `--objective worst\|energy` | `worst` (default): the least dihedral angle, never lowered; `energy`: the ODT energy, as up to v18.0.0 |
| `--max-ring-size K` | `worst` only: the largest ring an edge or multi-face removal takes (default: 7) |
| `--insert-vertices` | `worst` only: last, insert vertices in the tets still below `--improve-below` where that raises the least angle |
| `--reconnect` | `worst` only: last, search small cavities around those tets for a better connectivity |
| `--improve-below A` | The least dihedral angle those two work below, in degrees (default: 20) |
| `--quiet`, `-q` | suppress the summary |

The point set is invariant (`--insert-vertices` appends to it), so `point_data`/`field_data` and named Point regions carry through; `cell_data` and Cell/Side regions are dropped (a flip has no cell correspondence). With `--no-preserve-boundary` off (the default) the boundary surface is exactly preserved. Tet-only: a non-`tetra` block errors pointing at `convert-cells --mode simplexify`.

**Examples:**

```sh
meshioplusplus optimize-volume volume.vtu optimized.vtu
meshioplusplus optimize-volume volume.vtu optimized.vtu --max-iterations 20
meshioplusplus optimize-volume volume.vtu optimized.vtu --objective energy
```

---


## meshioplusplus adapt-surface

Remesh a **surface** to a graded isotropic size field while staying within `--hausd` of it, keeping corners, ridges, open borders, materials and regions (see [adapt_surface](/adapt_surface)). Both CLIs take the same flags and print the same `--json` report (timings left out).

```
meshioplusplus adapt-surface [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--hausd D` | How far the surface may lie from the input (default: 1e-3 of the diagonal); `--hausd-relative` reads it as a fraction of the diagonal |
| `--hmin H` / `--hmax H` | Target edge length bounds (default: `--hausd`, an eighth of the diagonal) |
| `--hgrad G` | Gradation (default: 1.3) |
| `--size-array NAME` | A point-data array of target sizes |
| `--sizing geometry\|input` | Size by curvature (default) or keep the input's resolution |
| `--min-angle A` | The least angle the last pass works towards (default: 30 degrees) |
| `--feature-angle A` / `--corner-angle A` | Ridge and corner angles (default: 30 degrees) |
| `--max-normal-deviation A` | The most a triangle turns per edit (default: 30 degrees) |
| `--preserve-boundary` | Leave the open border bit for bit |
| `--no-preserve-features` | Let ridges and corners go |
| `--material-arrays A,B` | Integer cell-data arrays whose interfaces stay |
| `--max-iterations N` | Split / collapse / flip / relax cycles (default: 10) |
| `--no-collapse`, `--no-split`, `--no-swap`, `--no-smooth` | Turn a pass off |
| `--avoid-intersections` | Refuse an edit whose triangles would pass through others |
| `--json` | Print the report as JSON |

```bash
meshioplusplus adapt-surface part.stl out.vtu --hausd 0.05 --hmax 2
```

## meshioplusplus adapt-volume

Remesh a **tetrahedral** mesh to a graded isotropic size field: collapse, split, swap and smooth under a bound on how far the boundary moves, keeping corners, ridges, materials, regions and boundary tags (see [adapt_volume](/adapt_volume)). Both CLIs take the same flags and print the same `--json` report (timings left out, as they differ from run to run).

```
meshioplusplus adapt-volume [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--hmin H` / `--hmax H` | Target edge length bounds (default: automatic) |
| `--hgrad G` | Gradation (default: 1.3) |
| `--hausd D` | How far the boundary may move (default: 1e-3 of the diagonal); `--hausd-relative` reads it as a fraction of the diagonal |
| `--size-array NAME` | A point-data array of target sizes |
| `--curvature-sizing` | Bound boundary sizes by curvature |
| `--feature-angle A` / `--corner-angle A` | Ridge and corner angles (default: 30 degrees) |
| `--max-normal-deviation A` | The most a boundary face turns per edit (default: 30 degrees) |
| `--preserve-boundary` | Leave the boundary bit for bit |
| `--no-preserve-features` | Let ridges and corners go |
| `--quality-metric M` | `min_dihedral` (default), `mean_ratio` or `amips` |
| `--quality-min Q` | The quality floor of an edit (default: 10 degrees or 0.2) |
| `--max-iterations N` | Collapse / split / swap / smooth cycles (default: 10) |
| `--target-min-dihedral A` | Stop once the least dihedral angle reaches A |
| `--boundary-sizing input\|geometry` | Keep the boundary's resolution (default) or size it by curvature, `hmax` where flat |
| `--insert-vertices`, `--reconnect`, `--improve-below A` | A last pass over the tetrahedra below `A` degrees (default: 20), as in `optimize-volume` |
| `--no-collapse`, `--no-split`, `--no-swap`, `--no-smooth` | Turn a pass off |
| `--json` | Print the report as JSON |

```bash
meshioplusplus adapt-volume octree.vtu adapted.vtu --hmin 0.05 --hgrad 1.5
meshioplusplus octree-mesh skin.stl tets.vtu --post-adapt --adapt-hgrad 1.5
```

## meshioplusplus curvature

Per-vertex mean and Gaussian curvature of a surface, by the angle defect and the cotangent Laplace-Beltrami operator (see [curvature](/curvature)).

```
meshioplusplus curvature [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--no-mean` | Do not attach `curvature:mean` |
| `--no-gaussian` | Do not attach `curvature:gaussian` |
| `--dual-area mixed-voronoi\|barycentric` | Dual area each curvature is divided by (default `mixed-voronoi`) |
| `--include-boundary` | Compute a biased value at boundary vertices instead of leaving them NaN |
| `--record-area` | Also attach `curvature:area`, the dual area each curvature was divided by |
| `--record-principal` | Also attach `curvature:principal`, the `(n, 2)` pair `k1 >= k2` |
| `--region NAME` | Restrict to this named cell region (default: every surface cell) |
| `--quiet` (`-q`) | Suppress the summary output |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Runs over no input array at all, like `quality`/`stats`. The summary reports the total angle defect against its Gauss-Bonnet expectation (`2*pi*chi`, `4*pi` for a closed genus-0 surface), the boundary/isolated/degenerate counts, and the input's surface `quality`.

**Examples:**

```sh
meshioplusplus curvature scan.stl scan_k.vtu
meshioplusplus curvature part.vtu part_k.vtu --record-principal --include-boundary
```

---

## meshioplusplus normals

Attach the point and cell normals of a surface, optionally splitting vertices at creases so every point carries exactly one normal (see [normals](/normals)).

```
meshioplusplus normals [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--cell` | Also attach the cell normals |
| `--no-point` | Do not attach the point normals |
| `--weight angle\|area` | How incident faces are weighted into a point normal (default `angle`) |
| `--split-angle DEG` | Duplicate points where the surface creases by more than `DEG` degrees, `0` to `180` (default: no split) |
| `--record-parent-ids` | Attach `normals:parent_point`, the input point each output point came from |
| `--region NAME` | Restrict to this named cell region (default: every surface cell) |
| `--quiet` (`-q`) | Suppress the summary output |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

The arrays are named `normals`, so writing to `.pcd` or `.xyz` emits the normal columns. Points added by a split are appended after the original points and cells keep their numbering. The operation never reorients: the summary reports the input's edge defects, and a nonzero inconsistent-edge count means some normals average faces that disagree about which side is out — run `repair` first. A volume block is refused by name pointing at `extract-surface`.

**Examples:**

```sh
meshioplusplus normals scan.stl scan_n.vtu
meshioplusplus normals part.vtu part_split.vtu --split-angle 30 --cell
meshioplusplus normals part.vtu cloud.xyz --record-parent-ids
```

---

## meshioplusplus feature-edges

Write the sharp, open, non-manifold and inconsistently wound edges of a surface — or of a volume mesh's skin — as a mesh of `line` cells (see [feature edges](/feature_edges)).

```
meshioplusplus feature-edges [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--angle DEG` | Largest dihedral angle still treated as smooth, `0` to `180` (default `30`) |
| `--no-feature` / `--no-boundary` / `--no-non-manifold` / `--no-inconsistent` | Do not report that category |
| `--region NAME` | Restrict to this named cell region |
| `--json` | Emit the edge count and per-category counts as JSON |
| `--quiet` (`-q`) | Suppress the summary output |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

The output keeps the input's points and carries cell data `feature:kind` (1 feature, 2 boundary, 3 non-manifold, 4 inconsistent) and `feature:angle`.

```sh
meshioplusplus feature-edges part.stl part_edges.vtp --angle 45
```

---

## meshioplusplus segment

Split a surface into smooth patches bounded by its feature edges, written as cell data `segment:patch`, field data `segment:adjacency` and one cell region per patch (see [segment](/segment)).

```text
meshioplusplus segment [options] INFILE OUTFILE
```

| Option | Description |
|---|---|
| `-i/--input-format`, `-o/--output-format` | Explicit formats |
| `--angle DEG` | Largest dihedral angle still crossed, `[0, 180]` (default `30`) |
| `--normal-tolerance DEG` | Largest angle between a cell's normal and its patch seed's (default off) |
| `--curvature-tolerance K` | Largest curvature-estimate difference from the patch mean, 1/length (default off) |
| `--min-patch-cells N` | Merge smaller patches into a neighbour (default `1`) |
| `--region NAME` | Restrict to a named cell region |
| `--prefix NAME` | Patch regions are named `NAME:k` (default `patch`) |
| `--method angle\|primitive` | How a patch ends: at creases and the tests above (`angle`, the default), or where the [primitive](/segment#primitive-method) its facets lie on changes |
| `--tolerance T` | `primitive` only: how far a point may lie from its primitive, relative to the diagonal (default `1e-3`) |
| `--json`, `-q/--quiet` | Machine-readable counts, or no summary |

```sh
meshioplusplus segment part.stl part_patches.vtu --curvature-tolerance 1.0 --min-patch-cells 20
meshioplusplus segment bracket.stl bracket_patches.vtu --method primitive
```

---

## meshioplusplus refine-patches

Refine a segmentation by variational shape approximation (v17.11.0): patch boundaries move, a freeform patch is split by seeded RANSAC around the primitive inside it, and neighbours one primitive explains are merged, until a plane, sphere, cylinder, cone or torus explains each patch within the tolerance where one can. A surface without `segment:patch` is segmented first (`segment`'s defaults, at `--feature-angle`). Writes the input with `segment:patch`, `segment:adjacency`, the patch regions and the `fit:*` data of [fit primitives](/fit_primitives) rewritten, and `refine:*` field data added; points and connectivity are untouched. The output is the same on every thread count for a seed. `to-cad --refine` runs the same refinement before building the solid ([fit CAD](/fit_cad#cli)).

```text
meshioplusplus refine-patches [options] INFILE OUTFILE
```

| Option | Description |
|---|---|
| `-i/--input-format` | Explicit input format |
| `--tolerance T` | How far a point may lie from its patch's proxy, relative to the diagonal (default `1e-3`) |
| `--absolute` | `T` is a length, not a fraction of the diagonal |
| `--normal-weight W` | The weight of the normal term in a cell's cost (default `1`) |
| `--epsilon E` | Stop when an iteration adds less than `E` to the area share primitives explain (default `1e-3`) |
| `--feature-angle DEG` | Dihedral angle above which an edge is a feature no patch crosses, also the segmentation's (default `30`) |
| `--max-iterations N` | The most iterations (default `10`) |
| `--min-patch-cells N` | A freeform patch with fewer cells joins a neighbour (default `3`) |
| `--ransac-seed S` | The seed of the RANSAC split, decimal or `0x` hexadecimal (default `0x6d657368696f2b2b`) |
| `--types LIST` | Comma-separated primitives a patch may be, from `plane,sphere,cylinder,cone,torus` (default all) |
| `--no-split`, `--no-merge` | Do not split a primitive out of a freeform patch, or merge neighbours |
| `--prefix NAME` | Patch regions are named `NAME:k` (default `patch`) |
| `--json`, `-q/--quiet` | Machine-readable report, or no summary |

```sh
meshioplusplus refine-patches part.stl part_refined.vtu --feature-angle 40 --json
meshioplusplus refine-patches part_patches.vtu part_refined.vtu --types plane,cylinder --ransac-seed 7
```

---

## meshioplusplus fit-primitives

Fit a plane, sphere, cylinder, cone or torus to each patch and write the input with `fit:*` cell data and `fit:patch_*` field data (see [fit primitives](/fit_primitives)).

```text
meshioplusplus fit-primitives [options] INFILE OUTFILE
```

| Option | Description |
|---|---|
| `-i/--input-format`, `-o/--output-format` | Explicit formats |
| `--patch-data NAME` | Integer cell-data patch label (default `segment:patch`); `''` fits the whole surface |
| `--tolerance T` | Acceptance tolerance on the orthogonal distance (default `1e-3`) |
| `--absolute` | `T` is a length, not a fraction of each patch's bounding-box diagonal |
| `--min-inlier-fraction F` | Share of points that must lie within tolerance (default `0.9`) |
| `--types LIST` | Comma-separated candidates from `plane,sphere,cylinder,cone,torus` (default all) |
| `--max-iterations N` | Levenberg-Marquardt cap per fit (default `50`) |
| `--region NAME` | Fit this named cell region as one patch |
| `--seed X,Y,Z` | Grow and fit a feature from the facet nearest this point (repeatable; see [fit primitives](/fit_primitives#a-feature-from-a-seed-or-a-region)) |
| `--feature-angle DEG` | Seed growth: edges sharper than this are not crossed (default `30`) |
| `--rim-angle DEG` | Seed growth: rim faces turning more from the fit are peeled (default `15`) |
| `--output-region NAME` | Seed growth: the cell region written (default `fit:feature`) |
| `--used-points MODE` | `auto` (default), `all`, `3sigma`, `2sigma` or `1sigma`: sigma trimming |
| `--criterion NAME` | `least_squares` (default), `minimum_zone`, `min_circumscribed` or `max_inscribed`: the reference planes, spheres and cylinders are refitted under ([fit primitives](/fit_primitives#minimum-zone-and-envelope-fits)) |
| `--json`, `-q/--quiet` | Machine-readable counts, or no summary |

```sh
meshioplusplus fit-primitives part_patches.vtu part_fits.vtu --tolerance 2e-3 --json
```

---

## meshioplusplus iga-refine

Refine every patch of a NURBS model exactly (degree elevation, then knot insertion) and write the refined model sampled; an MFEM NURBS mesh (`-o mfem`) or CAD JSON output keeps the refined patches (see [isogeometric layer](/iga)). The input is an MFEM NURBS mesh, CAD JSON, STEP or IGES.

```text
meshioplusplus iga-refine [options] INFILE OUTFILE
```

| Option | Description |
|---|---|
| `-i/--input-format`, `-o/--output-format` | Explicit formats (an MFEM mesh needs `-o mfem`; `.mesh` alone means Medit) |
| `-s/--subdivisions N[,M[,L]]` | Parts every knot span is split into, per direction (default `1`; an MFEM model refines every direction alike) |
| `-e/--elevate N[,M[,L]]` | Degrees to add, per direction, before the knots are inserted (default `0`) |
| `--sample-subdivisions N` | Cells per knot span of the sampling (default `0`, automatic) |
| `--trim-samples N`, `--no-edges`, `--no-trim` | B-rep sampling: trim curve samples per span (default `16`), skip the edge curves, keep cells outside the trimming loops |
| `--json`, `-q/--quiet` | Machine-readable summary, or no summary |

```sh
meshioplusplus iga-refine pipe.mesh fine.mesh -o mfem --subdivisions 2 --elevate 1
meshioplusplus iga-refine plate.cad.json fine.cad.json -s 2,3 -e 0,1
```

---

## meshioplusplus iga-sample

Sample a NURBS model into Lagrange cells (see [isogeometric layer](/iga#sampling)). Takes `iga-refine`'s input, format, sampling and summary options, with `-s/--subdivisions N` the cells per knot span and direction (default `0`, automatic).

```sh
meshioplusplus iga-sample plate.cad.json plate.vtu -s 8
```

---

## meshioplusplus iga-closest-point

Print, as JSON, the point of a NURBS patch closest to each query point (see [isogeometric layer](/iga#closest-point)).

```text
meshioplusplus iga-closest-point [options] INFILE
```

| Option | Meaning |
|---|---|
| `-p`, `--point x[,y[,z]]` | A query point with the patch's space dimension; repeat for more |
| `--patch N` | The patch, 0-based (default 0) |

The JSON carries `num_points`, `space_dim` and the flat row-major arrays `params`, `points` (the closest points) and `distances`.

```sh
meshioplusplus iga-closest-point pipe.mesh -p 1.5,0.2,0.1 --patch 1
```

---

## meshioplusplus iga-remove-knots

Remove knots from one patch of a NURBS model within a tolerance (see [isogeometric layer](/iga#knot-removal)). Takes `iga-refine`'s input, format and summary options; the JSON summary adds `knots`, `requested`, `removed` and `num_removed`.

| Option | Meaning |
|---|---|
| `-d`, `--direction N` | The parametric direction, 0-based (default 0) |
| `-k`, `--knot U` | A knot value to remove one copy of; repeat for more (default: every copy of every interior knot) |
| `-t`, `--tolerance T` | The largest deviation of the geometry; 0 removes only what is exact up to rounding (default 0) |
| `--patch N` | The patch, 0-based (default 0) |
| `--sample-subdivisions N` | Cells per knot span of the written sampling (default 0, automatic) |

```sh
meshioplusplus iga-remove-knots fine.mesh coarse.mesh -o mfem --direction 0 --tolerance 1e-6
```

---

## meshioplusplus iga-bezier

Bezier extraction of one patch of a NURBS model into VTK Bezier cells (see [isogeometric layer](/iga#bezier-extraction)). Takes `iga-sample`'s input, format and summary options, with `--patch N` the patch to extract (default 0). A VTU output keeps the cells as Bezier cells with their `HigherOrderDegrees` and `RationalWeights`.

```sh
meshioplusplus iga-bezier pipe.mesh pipe_bezier.vtu --patch 1
```

---

## meshioplusplus iga-evaluate

Evaluate a patch (a B-rep's face) at parametric coordinates and print the result as JSON (see [isogeometric layer](/iga)).

```text
meshioplusplus iga-evaluate [options] INFILE
```

| Option | Description |
|---|---|
| `-i/--input-format` | Explicit input format |
| `-p/--param u[,v[,w]]` | A parametric point, one number per direction of the patch; repeat for more points |
| `--patch N` | The patch (face), 0-based (default `0`) |
| `--derivatives 0\|1\|2` | `1` adds the first derivatives and the surface normals; `2` also the second derivatives (`second_derivatives`) |
| `--trim-samples N` | B-rep: points per knot span a trimming curve is sampled at (default `16`) |

```sh
meshioplusplus iga-evaluate plate.cad.json -p 0.5,0.5 -p 2,2 --derivatives 1
```

---

## meshioplusplus to-cad

Turn the fitted patches of a closed skin into a CAD solid with analytic faces (and rolling-ball fillet and blend, helical thread and freeform B-spline faces for what no primitive explains) and write it as STEP (see [fit CAD](/fit_cad)). Builds with OpenCASCADE, which the release binaries and the `meshioplusplus-occt` wheel include; a source build that found no OpenCASCADE falls back, with a warning, to the kernel-free [native backend](/fit_cad#the-native-backend), which writes the fitted planes, cylinders, cones, spheres and tori as analytic faces and the rest as planar faces. A skin without `segment:patch` or the `fit:patch_*` table is segmented and fitted first. Exits with 2 when the solid fails the B-rep check.

```text
meshioplusplus to-cad [options] INFILE OUTFILE.step
```

| Option | Description |
|---|---|
| `-i/--input-format` | Explicit input format |
| `--segment-method primitive\|angle` | How an unsegmented skin is segmented (default `primitive`: [one patch per surface](/segment#primitive-method)) |
| `--segment-tolerance T` | The primitive segmentation's tolerance, relative to the diagonal (default `1e-3`) |
| `--curvature-tolerance C` | `segment`'s curvature test, for an unsegmented skin, angle method (default off) |
| `--min-patch-cells N` | `segment`'s smallest patch, for an unsegmented skin (default `1`; a noisy scan wants tens) |
| `--fit-tolerance T` | `fit_primitives`' relative tolerance, for an unfitted skin (default: the primitive segmentation's own tolerance as a length; `1e-3` after the angle method) |
| `--tolerance T` | The largest distance a face may lie from the skin (default three times the largest accepted patch tolerance) |
| `--no-exact-edges` | Approximate every edge between analytic faces with a B-spline |
| `--types LIST` | Fitted types kept as analytic faces, from `plane,sphere,cylinder,cone,torus` (default all) |
| `--mesh-deflection D` | Chordal deflection of the re-meshed solid (default a quarter of the tolerance) |
| `--max-demotion-rounds N` | Rounds of demoting failed faces before every patch is faceted (default `8`) |
| `--no-freeform` | Keep the patches no primitive explains faceted instead of fitting [B-spline faces](/fit_cad#freeform-faces) |
| `--freeform-degree P` | Highest degree of a freeform face, 3–8 (default `3`) |
| `--freeform-max-control N` | Largest freeform sample grid per direction, 4–1024 (default `64`) |
| `--no-freeform-split` | Leave a freeform patch that folds over every flattening faceted instead of [splitting it into pieces](/fit_cad#splitting-curled-patches) |
| `--no-fillets` | Do not try a patch between two fitted faces as a [rolling-ball fillet or blend](/fit_cad#fillets-blends-and-threads) |
| `--no-threads` | Do not try a patch as a [helical thread face](/fit_cad#fillets-blends-and-threads) |
| `--no-merge-faces` | Keep faces on one surface apart once the solid is built |
| `--backend auto\|occt\|native` | The engine (default `auto`: OpenCASCADE when the build carries it, else native) |
| `--refine` | First [refine the patches](#meshioplusplus-refine-patches) by variational shape approximation (v17.11.0) |
| `--max-refine-iterations N` | `--refine`: the most iterations (default `10`) |
| `--refine-epsilon E` | `--refine`: stop when an iteration adds less than `E` to the explained area share (default `1e-3`) |
| `--normal-weight W` | `--refine`: the weight of the normal term in a cell's cost (default `1`) |
| `--no-refine-merge`, `--no-refine-split` | `--refine`: do not merge neighbours one primitive explains, or split a primitive out of a freeform patch |
| `--ransac-seed S` | `--refine`: the seed of the RANSAC split (default `0x6d657368696f2b2b`) |
| `--refine-tolerance T` | `--refine`: how far a point may lie from its refined patch's primitive, relative to the diagonal (default `1e-3`) |
| `--freeform-general` | Try a patch the plane and cylinder freeform fit leaves unexplained as a general B-spline face (disc parametrisation, iterative fit; v17.11.0) |
| `--freeform-tolerance T` | `--freeform-general`: the fit's target at the vertices (default `0`: a quarter of the tolerance) |
| `--freeform-smoothing W` | `--freeform-general`: the thin-plate weight (default `1e-12`) |
| `--max-freeform-poles N` | `--freeform-general`: the most poles per direction, 4 to 1024 (default `40`) |
| `--max-freeform-iterations N` | `--freeform-general`: the iteration budget (default `30`) |
| `--max-freeform-splits N` | `--freeform-general`: how many times a patch the fit cannot explain is halved (default `2`) |
| `--sew-tolerance T` | The tolerance the faces are sewn at (default `0`: the tolerance; OpenCASCADE only) |
| `--extend-surfaces` | Extend freeform B-spline surfaces past their patches before the edges are built (OpenCASCADE only) |
| `--snap-junctions` | Place the corners where analytic faces meet by least squares on their tangent planes (OpenCASCADE only) |
| `--face-deviation` | Measure each face's two-sided distance to the skin: `fit_cad:face_hausdorff` / `fit_cad:face_rms` field data and `hausdorff_max` / `hausdorff_rms` (OpenCASCADE only) |
| `--freeform-mode legacy\|adaptive\|network\|auto` | How the patches no primitive or feature fit explains become faces (default `legacy`: every output as before; see [freeform modes](/fit_cad#freeform-modes), v17.12.0); outside `legacy` the summary adds a `freeform (<mode>):` line with the adaptive faces, network patches, escalations and faceted area, and the re-meshed solid (`--mesh-out`) carries the `fit_cad:face_table` field data |
| `--freeform-parameterization auto\|projection\|lscm\|harmonic` | The freeform parametrisation outside `legacy` (default `auto`) |
| `--g1-tolerance DEG` | The largest normal jump across an edge between network faces, in degrees (default `1`) |
| `--extraordinary-vertex g0\|g1\|g1x\|g1xx` | A patch network's continuity at an extraordinary vertex (default `g1x`) |
| `--local-refine knots\|thb` | How a freeform patch is refined (default `knots`; `thb` is experimental) |
| `--freeform-max-control-points N` | The most poles of one freeform face outside `legacy` (default `400`) |
| `--layout-target-patch-size S` | A quad-layout patch's target size relative to the diagonal (default `0.1`) |
| `--layout-max-valence-deviation N` | The largest departure from valence 4 of a layout vertex, 1 to 3 (default `2`) |
| `--resegment-rounds N` | Re-segmentation rounds of a residual region before demotion (default `2`) |
| `--no-layout-snap-to-features` | Do not snap layout edges to feature edges |
| `--no-validate-by-surface-sampling` | Accept a freeform face without sampling its surface against the skin |
| `--constrain-primitives` | Fit related primitives together: coaxial surfaces share one axis, parallel and perpendicular planes and nearly equal radii are made exact ([constrained primitives](/fit_cad#constrained-primitives)) |
| `--validation-report` | Measure the solid against the skin both ways, the normal deviation and the STEP file read back ([validation report](/fit_cad#validation-report)) |
| `--validation-acceptance` | Hold every freeform face to the validation measures before accepting it |
| `--freeform-g1-solve sweeps\|coupled` | How the patch network reaches G1: each patch in turn, or one solve over each region with its shared edge curves free too (unreleased) |
| `--kinematic-surfaces` | First try a patch no primitive explains as a surface of linear extrusion, of revolution or a helical surface (unreleased) |
| `--freeform-fit-schedule legacy\|continuation` | The freeform B-spline fit's schedule ([the fit's schedule and objective](/fit_cad#the-fit-s-schedule-and-objective)) |
| `--freeform-objective default\|pdm\|tdm\|sdm` | The error that fit minimises |
| `--mesh-out FILE` | Also write the re-meshed solid |
| `--cad-json FILE` | Also write the solid as [Kratos CAD JSON](formats/cad_json.md) (its faces as trimmed NURBS) |
| `--json`, `-q/--quiet` | Machine-readable report, or no summary |

```sh
meshioplusplus to-cad bracket.stl bracket.step
meshioplusplus to-cad scan.stl scan.step --segment-method angle --curvature-tolerance 1 --min-patch-cells 20 --fit-tolerance 2e-3
```

---

## meshioplusplus snapshot

Draw a mesh with the [software rasterizer](/tui): in this terminal, or into a `.png`, `.txt`, `.ansi`, `.html` or `.cast` file. It needs no display, GPU or browser, so it works over SSH, in a container and in a CI log, in the native release binaries as well as the Python CLI. The two CLIs take the same flags and write the same bytes.

```
meshioplusplus snapshot [options] INFILE OUTFILE
```

`OUTFILE` is `-` for this terminal; otherwise its extension picks the form.

| Option | Description |
|--------|-------------|
| `--width N` / `--height N` | PNG size in pixels (default `800` x `600`) |
| `--cols N` / `--rows N` | Text size in cells (this terminal's, less one row, for `-`; otherwise `100` x `40`) |
| `--encoding NAME` | `halfblock` (default), `quadrant`, `sextant`, `braille`, `ascii`, or the graphics protocols `kitty`, `iterm2`, `sixel` |
| `--color-depth NAME` | `auto` (from `NO_COLOR`, `COLORTERM`, `TERM`; the default for `-`), `truecolor` (the default for files), `256`, `16` or `mono` |
| `--cell-aspect R` | Height over width of a terminal cell (default `2`, or the terminal's own when it reports its pixel size) |
| `--tmux` | Wrap a graphics protocol for tmux passthrough; one is refused inside tmux without it |
| `--no-notes` | Do not print the colour range and scale bar under a text picture |
| `--view NAME` | `iso`, `+x`, `-x`, `+y`, `-y`, `+z`, `-z`: the side the camera sits on |
| `--azimuth DEG` / `--elevation DEG` / `--roll DEG` | The camera direction (default: isometric); exclusive with `--view` |
| `--perspective` / `--fov DEG` | A pinhole camera, and its vertical field of view (default `30`) |
| `--zoom R` / `--pan-x R` / `--pan-y R` | Magnify the fitted view; shift it by a fraction of the frame |
| `--shading NAME` | `none`, `flat` (default) or `smooth`; `--one-sided`, `--ambient R` (default `0.25`), `--split-angle DEG` (default `30`) |
| `--edges NAME` | `none` (default), `all` element edges, or the `feature` edges (`--feature-angle DEG`) |
| `--edge-color` / `--fill` / `--line-color` / `--background` | `#rrggbb`, `#rrggbbaa` or `none` (transparent) |
| `--point-radius R` | Disc radius of drawn points, in pixels |
| `--supersample N` | `1` (default), `2` or `4` samples per pixel along each axis |
| `--axes` / `--scale-bar` | Draw the world axes; a scale bar (orthographic only) |
| `--color-by NAME` | Colour by a point or cell data array; with `--component`, `--cmap`, `--vmin`, `--vmax`, `--nan-color`, `--colorbar` as for `convert` |
| `--expr TEXT` / `--reduce NAME` | Colour by a [`data_calc`](/data_calc) expression, or by `mises`/`hydrostatic`/`principal` of the `--color-by` tensor array |
| `--clip LOW,HIGH` / `--symmetric` | Bound the automatic range by percentiles (either end may be empty); make it symmetric about zero |
| `--scale NAME` / `--scale-threshold T` | `linear` (default), `log` or `symlog`, the last linear within `T` of zero |
| `--categorical` / `--color-regions` / `--category-edges` | Colour integer data, or the named cell regions, from a fixed palette with a key; draw the edges where categories meet |
| `--isolines N` / `--iso-levels A,B,...` / `--iso-color` | Contour lines of the point array `--color-by` |
| `--vectors NAME` / `--vector-count N` / `--vector-length L` / `--vector-color` | Arrows for a vector point array |
| `--streamlines NAME` / `--stream-seeds N` / `--stream-length L` / `--stream-color` | Streamlines of a vector point array: about `N` seeds (default 40) spread at equal area or volume, each line at most `L` model diagonals (default 0.5) in each direction, over the mesh's own cells; on a volume they run inside it, so add a `--cutaway` |
| `--warp NAME` / `--warp-scale S` / `--warp-outline` / `--outline-color` | Move the points by a displacement array; draw the undeformed outline |
| `--diagnostic NAME` / `--quality-metric M` | `quality`, `inverted`, `degenerate`, `orientation`, `free-edges` or `edge-length` |
| `--cutaway PLANE` / `--cutaway-tint` | Clip a half-space away (twice at most): `PX,PY,PZ,NX,NY,NZ` (a point and the normal of the side kept) or `AXIS:OFFSET`, `AXIS` one of `+x -x +y -y +z -z` (`+x:0.5` keeps x ≥ 0.5); the back faces then in view are drawn in the tint (default `#e88034`) |
| `--theme synthwave` / `--grid-floor` | An optional 1980s look: a banded sunset behind the model, neon defaults and the `synthwave` colormap; a perspective grid under it (see [the theme](tui.md#the-synthwave-theme)) |
| `--bloom` / `--fringe` / `--scanlines` | Post-processes on the final frame, in that order, with or without a theme |
| `--png-compress 1..9` | Compress a PNG through zlib (default: stored blocks, the same bytes everywhere) |
| `--cast-frames N` / `--cast-fps R` / `--cast-degrees DEG` | An asciicast orbit: frame count (`36`), rate (`12`), sweep (`360`) |
| `--input-format` (`-i`) | Force the input format |

```sh
meshioplusplus snapshot part.vtu -                                   # in this terminal
meshioplusplus snapshot part.vtu part.png --edges feature --axes
meshioplusplus snapshot result.vtu - --color-by temperature --colorbar --cmap turbo --encoding braille
meshioplusplus snapshot part.vtu orbit.cast --cast-frames 72        # asciinema play orbit.cast
```

`--cmap`, `--vmin`, `--vmax`, `--nan-color`, `--colorbar` and `--symmetric` also apply to `--expr` and to the `quality` and `edge-length` diagnostics; without any of those they are refused by name. See [terminal rendering](/tui#field-rendering) for each option.

Without Polyscope (in the release binaries: without [its plugin](#provider-plugins)) `screenshot` draws its PNG through the same rasterizer, and `view` points at `snapshot`.

---

## meshioplusplus tui

Orbit, zoom and pan a mesh inside this terminal, with no display, GPU or browser: the [interactive viewer](/tui#the-interactive-viewer-tui) around the software rasterizer. It needs a terminal on standard input and output, and refuses by name otherwise (use [`snapshot`](#meshioplusplus-snapshot) for one frame to a file or a pipe).

```
meshioplusplus tui [options] INFILE
```

![The interactive viewer](/images/tui_loop.svg)

Drag to orbit, the wheel or `+` `-` to zoom, the arrow keys to pan, `1`…`7` for the named views, `p` perspective, `e` edges, `s` shading, `a` `b` `c` axes, scale bar and colour bar, a click to probe a cell (`i` pins it), `x` `y` `z` to cut the model away at the middle (`,` `.` slide the plane), `[` `]` to step a series, `:` for a command line that takes the flags of `snapshot`, `r` reset, `?` help, `q` quit. The terminal is restored however it ends; a signal ends it with exit code 128 plus the signal number.

It takes every render option of `snapshot` (the camera, shading, edges, colouring and field options listed there; the frame size is the terminal's), and:

| Option | Description |
|--------|-------------|
| `--encoding NAME` | `halfblock` (default), `quadrant`, `sextant`, `braille`, `ascii`, or `kitty`, `iterm2`, `sixel` (these redraw the whole image on every change) |
| `--color-depth NAME` | `auto` (from `NO_COLOR`, `COLORTERM`, `TERM`; the default), `truecolor`, `256`, `16` or `mono` |
| `--cell-aspect R` | Height over width of a terminal cell (default: the terminal's own when it reports its pixel size, else `2`) |
| `--tmux` | Wrap a graphics protocol for tmux passthrough; one is refused inside tmux without it |
| `INFILE...` | Several files, or a quoted glob (`'out_*.vtu'`), make a time series: `[` `]` step, space plays |
| `--compare FILE` / `--diff` / `--separate-ranges` | Draw a second mesh beside the first under one camera and one colour range; `--diff` draws `\|B − A\|` of the `--color-by` point array instead of B |
| `--follow` / `--follow-interval MS` / `--settle MS` | Watch the series (or the file) for a new step and show it once its file has stopped changing for `--settle` ms (default 300) |
| `--fps R` | Steps per second when playing (default 4) |
| `--session FILE` | Read a session if the file exists and write it when the viewer ends |
| `--replay FILE` | Play a recorded input stream on a `--cols` by `--rows` screen (default `100` x `40`) and print what the viewer writes, instead of using the terminal |
| `--music` / `--music-out FILE.wav` | Play a generated synthwave loop on an external player (silent in CI and over SSH unless `--music-over-ssh`); or write it to a file for your own player. `m` mutes, `<` `>` change the volume ([the soundtrack](tui.md#the-soundtrack)) |
| `--volume V` / `--tempo BPM` / `--music-seed N` / `--music-key K` | The loop's loudness (0.05 to 0.9, default 0.3), tempo (60 to 140, default 100), variation and tonic (`C`…`B` or 0 to 11) |
| `--pulse` / `--reduced-motion` | With a theme: step the grid on every beat of `--tempo` (`--music` implies it); never, whatever else is asked (also `REDUCED_MOTION` in the environment) |
| `--input-format` (`-i`) | Force the input format |

```sh
meshioplusplus tui part.vtu
meshioplusplus tui part.vtu --theme synthwave --grid-floor --bloom --music
meshioplusplus tui result.vtu --color-by temperature --colorbar --cmap magma --edges feature
meshioplusplus tui part.vtu --encoding braille --color-depth 256
```

The Python CLI has the same verb, and `meshioplusplus view --backend terminal` (Python and native) runs it.

---

## meshioplusplus hausdorff

Print the Hausdorff distance between the surfaces of two meshes — how far apart they are at their worst (see [Hausdorff distance](/hausdorff)).

```
meshioplusplus hausdorff [options] INFILE_A INFILE_B
```

| Option | Description |
|--------|-------------|
| `--face-samples S` | Also sample the centroids of the `S*S` sub-triangles of every triangle (default `0`: vertices only, a lower bound) |
| `--region-a NAME` / `--region-b NAME` | Restrict a side to this named cell region of surface cells |
| `--input-format-a FMT` / `--input-format-b FMT` | Force a side's input format |
| `--max D` | Exit with status 1 when the distance exceeds `D` |
| `--json` | Emit the report as JSON (with `--max`, also `max` and `passed`) |

```sh
meshioplusplus hausdorff part.stl part_decimated.stl --face-samples 4 --max 1e-3
```

---

## meshioplusplus graph

Write a mesh's node or cell graph as a METIS or Scotch graph file, for an external partitioner or a sparse-matrix preallocation (see [adjacency graphs](/adjacency)).

```
meshioplusplus graph [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--kind node\|clique\|cell` | `node` (default): nodes joined by a cell edge; `clique`: nodes sharing a cell, the FEM sparsity pattern; `cell`: cells sharing a facet, numbered block-major |
| `--format metis\|scotch` | The dialect; by default from the extension (`.graph`/`.metis`, `.grf`) |
| `--json` | Emit `output`, `kind`, `format`, `num_vertices`, `num_edges` and `max_degree` |
| `--input-format` (`-i`) | Force input format |

Both CLIs write the same bytes.

```sh
meshioplusplus graph bracket.vtu bracket.graph --kind cell     # then: gpmetis bracket.graph 16
meshioplusplus graph bracket.vtu bracket.grf --kind clique --json
```

---

## meshioplusplus periodic

Match the nodes of two regions that an affine transform maps onto each other — the node pairs of a periodic boundary condition (see [periodic node pairs](/periodic)).

```
meshioplusplus periodic [options] INFILE --slave NAME --master NAME
```

| Option | Description |
|--------|-------------|
| `--slave NAME` / `--master NAME` | The region whose nodes are mapped, and the one they map onto |
| `--translate DX,DY,DZ` | Slave-to-master translation |
| `--rotate AXIS,DEG` | Rotation by `DEG` degrees about `AXIS` (`x`, `y`, `z`, or `AX,AY,AZ`), applied before `--translate` |
| `--origin X,Y,Z` | The point the rotation turns about (default: the origin) |
| `--matrix M00,...,M33` | A row-major 4x4 affine matrix, overriding `--translate`/`--rotate` |
| `--atol TOL` | Match tolerance (default `1e-8`) |
| `--allow-incomplete` | Report unmatched slave nodes instead of failing |
| `--output FILE` (`-o`) | Write the pairs as `slave,master` CSV rows (0-based ids) |
| `--json` | Emit the pairs as JSON |
| `--input-format` (`-i`) | Force input format |

Numbers are comma-separated; write a value with a leading minus as `--translate=-2,0,0`.

```sh
meshioplusplus periodic channel.msh --slave inlet --master outlet --translate 2,0,0 -o pairs.csv
meshioplusplus periodic rotor.msh --slave cut_a --master cut_b --rotate z,60 --json
```

---

## meshioplusplus repair

Fix a surface's orientation, holes and pinched vertices — the three defects `clean` does not touch (see [surface repair](/repair)).

```
meshioplusplus repair [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--no-fix-orientation` | Do not rewind triangles so neighbours across a manifold edge agree |
| `--no-orient-outward` | Do not flip closed components whose signed volume is negative |
| `--no-fill-holes` | Do not fan-fill boundary loops |
| `--no-split-non-manifold` | Do not duplicate bowtie (pinched) vertices |
| `--max-hole-edges N` | Longest boundary loop still filled; `<= 0` means no limit (default `10`) |
| `--weld-tolerance T` | Weld coincident points within this distance first, through `clean` (default `0`, off) |
| `--record-provenance` | Attach `repair:parent_point` (point) and `repair:hole` (cell) |
| `--quiet` (`-q`) | Suppress the summary output |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

The passes run in the order weld → triangulate → split bowties → orient → fill holes → orient outward, and the summary reports both the input's and the output's defect counts, so what was fixed and what remains are both visible. Orientation uses the topological half-edge rule — two triangles sharing an edge agree iff they traverse it in opposite directions — which is exact where a normal-angle test mis-orients across a sharp crease. Output is all-triangle at the surface with blocks 1:1 with the input, lower-dimensional blocks carried verbatim, and fill triangles in one trailing `triangle` block. Non-manifold *edges* are counted, never split.

**Examples:**

```sh
meshioplusplus repair scan.stl fixed.vtu
meshioplusplus repair scan.stl fixed.vtu --max-hole-edges 0
meshioplusplus repair scan.stl fixed.vtu --weld-tolerance 1e-9
meshioplusplus repair in.vtu out.vtu --no-fill-holes --record-provenance
```

---

## meshioplusplus shrinkwrap

Project a mesh's points onto a target triangle surface (see [shrinkwrap](/shrinkwrap)).

```
meshioplusplus shrinkwrap [options] INFILE TARGET OUTFILE
```

| Option | Description |
|--------|-------------|
| `--offset=X` | Signed offset along the hit feature's unit pseudonormal (a negative value needs the `--offset=` form) |
| `--max-distance D` | Leave points farther than this from the target alone; `<= 0` means unlimited |
| `--weights NAME` | Scalar `point_data` array on the source: integer/bool selects, float blends (unclamped) |
| `--target-region NAME` | Restrict the target to this named cell region |
| `--normal-weight angle\|area` | Vertex-pseudonormal weighting of the target (default `angle`) |
| `--record-distance` | Attach `shrinkwrap:distance` (NaN where not queried) |
| `--record-closest-cell` | Attach `shrinkwrap:closest_cell` (`-1` where not queried) |
| `--quiet` (`-q`) | Suppress the summary output |
| `--target-format` | Force the target's format |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

One projection, not an iteration: there is no self-intersection or inversion guard. Every point of the source moves whatever cells it carries — a volume mesh's interior points too — and only the *target* must be a surface. The offset goes along the hit feature's pseudonormal, which at a crease is the bisector rather than either face's normal.

**Examples:**

```sh
meshioplusplus shrinkwrap template.vtu scan.stl wrapped.vtu
meshioplusplus shrinkwrap template.vtu scan.stl wrapped.vtu --offset=0.5
meshioplusplus shrinkwrap template.vtu scan.stl wrapped.vtu --max-distance 2.0
meshioplusplus shrinkwrap template.vtu scan.stl out.vtu --weights mask --record-distance
```

---

## meshioplusplus register

The rigid motion laying SOURCE onto TARGET by iterative closest points (see [rigid registration](/registration)), printed as a 4 × 4 matrix; with `--output`, the moved source is written too.

```
meshioplusplus register [options] SOURCE TARGET
```

| Option | Description |
|--------|-------------|
| `--output PATH` | Write the moved source here |
| `--method point_to_point\|point_to_plane` | The error minimised (default `point_to_point`; `point_to_plane` converges far faster onto a surface) |
| `--max-iterations N` | Iteration cap (default `50`) |
| `--tolerance T` | Stop below this rotation (radians) and relative motion (default `1e-10`) |
| `--max-distance D` | Drop pairs farther apart than `D` (default `0`: keep all) |
| `--initial identity\|auto` | The start: the identity (default), or `auto`, the best of the 24 principal-frame candidates ([a global start](/registration#a-global-start)) |
| `--symmetric-check` | With `--initial auto`, warn when the part looks symmetric |
| `--source-region R` / `--target-region R` | Pair only this cell region of the source / match only this one of the target |
| `--adaptive-trim K` | Drop pairs beyond `K` median pair distances at each iteration (default `0`: off) |
| `--rotate-data` | Rotate vector and tensor data of the written source too |
| `--json` | Emit the report: `output`, `matrix`, `initial_rms`, `rms`, `iterations`, `num_pairs`, `converged`, `num_rejected`, `candidate_rms`, `chosen_candidate`, `warnings` |
| `--input-format-source` / `--input-format-target` / `--output-format` (`-o`) | Force formats |

Both CLIs print the same JSON.

```sh
meshioplusplus register scan.ply design.stl --method point_to_plane --output aligned.vtu
meshioplusplus register scan.ply design.stl --method point_to_plane --initial auto --adaptive-trim 3
meshioplusplus register run2.vtu run1.vtu --json
```

---

## meshioplusplus register-landmarks

The rigid motion laying picked points onto their targets ([landmarks](/registration#landmarks)), printed as a 4 × 4 matrix; with `--mesh` and `--output`, that mesh moved by it is written too.

```
meshioplusplus register-landmarks [options] "x,y,z;x,y,z;..." "x,y,z;x,y,z;..."
```

| Option | Description |
|--------|-------------|
| `--weights w,w,...` | One non-negative weight per pair |
| `--mesh PATH` / `--output PATH` | A mesh to move, and where to write it |
| `--output-format` (`-o`) | Force the output format |
| `--json` | Emit the report: `output`, `matrix`, `residuals`, `rms` |

---

## meshioplusplus auto-align

Pose a scan from itself alone ([auto-align](/registration#auto-align-from-the-scan-alone)): on its largest flat face, or a cylindrical part on the end of its axis, lowest point at z = 0.

```
meshioplusplus auto-align [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--angle-tolerance DEG` | Degrees within which a normal agrees with a direction (default `10`) |
| `--subdivisions N` | The Gauss-sphere icosahedron's splits (default `3`, 642 bins) |
| `--region R` | Only this cell region votes |
| `--rotate-data` | Rotate vector and tensor data too |
| `--json` | Emit the report: `matrix`, `mode`, `primary`, `secondary`, `share`, `face_share`, `axis_share`, `opening_area`, `warnings` |
| `-i/--input-format` / `-o/--output-format` | Force formats |

---

## meshioplusplus symmetry-plane

The plane a mesh or point cloud is most nearly symmetric about ([the symmetry plane](/registration#the-symmetry-plane)); refused below `--min-share`.

```
meshioplusplus symmetry-plane [options] INFILE
```

| Option | Description |
|--------|-------------|
| `--seed-origin x,y,z` / `--seed-normal x,y,z` | A seed plane tried beside the three principal planes (both or neither) |
| `--tolerance T` | A mirrored sample this close counts as symmetric (default `0`: 0.005 of the diagonal) |
| `--min-share S` | Refuse a plane with a smaller share (default `0.9`) |
| `--max-samples N` | Samples of the fine fit (default `4000`) |
| `--json` | Emit the report: `origin`, `normal`, `rms`, `share`, `tolerance`, `candidate_rms`, `chosen_candidate`, `warnings` |
| `-i/--input-format` | Force the input format |

---

## meshioplusplus point-normals

Normals of a point cloud by local plane fits (see [point-cloud normals](/point_normals)), written as `normals` point data: the normal columns of a `.pcd` or `.xyz` output.

```
meshioplusplus point-normals [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--k N` | Neighbours per plane fit (default `16`) |
| `--orientation consistent\|viewpoint\|none` | How each normal's side is chosen (default `consistent`: a spanning tree, then outward) |
| `--viewpoint X,Y,Z` | The point normals face, with `--orientation viewpoint` |
| `--variation` | Also attach `normals:variation` |
| `--json` | Emit the report: `output`, `num_degenerate`, `num_components` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Both CLIs print the same JSON.

```sh
meshioplusplus point-normals scan.ply scan.pcd
meshioplusplus point-normals scan.xyz out.xyz --k 24 --orientation viewpoint --viewpoint 0,0,2.5 --json
```

---

## meshioplusplus filter-points

Outlier removal and thinning of a point cloud (see [point-cloud conditioning](/filter_points)): up to four steps in a fixed order, each off at its default. The output is the surviving points as a point cloud.

```
meshioplusplus filter-points [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--outliers statistical` | Statistical outlier removal (uses `--k` and `--std-ratio`) |
| `--k N` | Neighbours per mean distance for `--outliers` (default `16`) |
| `--std-ratio R` | Standard deviations above the mean for `--outliers` (default `1`) |
| `--radius R` | Radius outlier removal: a point needs `--min-neighbors` others within this radius |
| `--min-neighbors N` | Others needed within `--radius` (default `4`) |
| `--voxel S` | Voxel thinning: one real point per cube of this side |
| `--poisson D` | Poisson-disk thinning: kept points are at least this far apart |
| `--json` | Emit the report (`output`, `num_kept`, `num_input`, `num_removed_*`, `warnings`) |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

```sh
meshioplusplus filter-points scan.ply clean.ply --outliers statistical --voxel 0.5
meshioplusplus filter-points scan.xyz thin.xyz --poisson 0.02 --json
```

---

## meshioplusplus mass

Mass, centre of mass and inertia of a body: volume cells, a closed surface, or a shell (see [mass properties](/mass_properties)).

```
meshioplusplus mass [options] INFILE
```

| Option | Description |
|--------|-------------|
| `--density D` | Density of every cell (default `1`) |
| `--density-array NAME` | A scalar `cell_data` array of per-cell densities, replacing `--density` |
| `--region NAME` | Restrict the total to this cell region |
| `--thickness T` | Treat surface cells as a shell of this thickness (open surfaces allowed) |
| `--about centroid\|origin` | The point the inertia tensor is taken about (default `centroid`) |
| `--json` | Emit the report (`kind`, `total`, `regions`, `warnings`) |
| `--input-format` (`-i`) | Force the input format |

```sh
meshioplusplus mass part.stl --density 7850 --json
```

---

## meshioplusplus cast-rays

The nearest surface hit of a batch of rays (see [ray casting and point location](/ray_queries)). `RAYS` is a point file whose points are the ray origins; the output is a vertex mesh of the rays that hit, with `ray:index`, `ray:distance`, `ray:cell` and `ray:normal`.

```
meshioplusplus cast-rays [options] SURFACE RAYS OUTFILE
```

| Option | Description |
|--------|-------------|
| `--direction X,Y,Z` | One direction for every ray (default: the point array `directions` of `RAYS`) |
| `--max-distance D` | Ignore hits farther than this (default: no limit) |
| `--region NAME` | Restrict the surface to this cell region |
| `--json` | Emit the report: `output`, `num_rays`, `num_hits` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

---

## meshioplusplus locate

The cell of a volume mesh (or planar triangle mesh) containing each point of a file (see [ray casting and point location](/ray_queries)). The output is a vertex mesh of the points that fell inside, with `locate:cell`, `locate:nodes` and `locate:barycentric`.

```
meshioplusplus locate [options] MESH POINTS OUTFILE
```

| Option | Description |
|--------|-------------|
| `--tolerance T` | A barycentric weight at least `-T` counts as inside (default `1e-12`) |
| `--json` | Emit the report: `output`, `num_points`, `num_located` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

---

## meshioplusplus reconstruct

A triangle surface through an oriented point cloud (see [surface reconstruction](/reconstruct_surface)): the zero level set of the signed distance to the samples' tangent planes, cut by marching tetrahedra on a band of lattice cells about the samples. The normals are the `normals` point data; without them they are estimated first.

```
meshioplusplus reconstruct [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--normals NAME` | The normals' point data (default `normals`) |
| `--k N` | Tangent planes blended per lattice node (default `8`; `1` is Hoppe's field) |
| `--cell-size H` | The lattice cell size (default `0`: `--resolution`, else the sample spacing) |
| `--resolution N` | Cells along the cloud's longest axis, with `--cell-size 0` |
| `--max-distance D` | The trim distance that keeps an open scan open (default `0`: twice the larger of spacing and cell size) |
| `--no-estimate` | Fail instead of estimating missing normals |
| `--normals-k N` | Neighbours per estimated normal (default `16`) |
| `--max-cells N` | The most lattice cells the band, or leaves the octree, may hold (default `20000000`) |
| `--method NAME` | `tangent_plane` (default), `screened_poisson` (a closed surface) or `ball_pivoting` (triangles between the samples themselves) |
| `--depth N` | `screened_poisson`: the octree's finest level, 4 to 20 (default `8`) |
| `--point-weight W` | `screened_poisson`: the samples' own weight (default `4`; `0`: unscreened) |
| `--samples-per-node X` | `screened_poisson`: samples a leaf holds before it splits (default `1.5`) |
| `--radii R[,R...]` | `ball_pivoting`: the balls' radii (default 1.5, 3 and 6 spacings) |
| `--json` | Emit the report: `output`, `num_samples`, `spacing`, `cell_size`, `max_distance`, `num_lattice_points`, `num_undefined`, `num_triangles`, `num_components`, `estimated_normals`, `depth`, `num_leaves`, `iso_value`, `radii`, `num_unused` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Both CLIs print the same JSON.

```sh
meshioplusplus reconstruct scan.ply surface.stl
meshioplusplus reconstruct scan.pcd surface.vtu --resolution 128 --k 1 --json
meshioplusplus reconstruct noisy.ply solid.vtu --method screened_poisson --depth 9
meshioplusplus reconstruct probe.xyz skin.vtu --method ball_pivoting --radii 0.4,0.8
```

---

## meshioplusplus hull

The convex hull of a file's points (see [hull](/hull)): a closed `triangle` surface in 3-D, a `line` loop of the `x, y` outline in 2-D; the extreme points alone, each with `hull:point_id`.

```
meshioplusplus hull [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--dimension 0\|2\|3` | 2 (the `x, y` outline), 3, or 0 to decide from the points (default) |
| `--json` | Emit the report: `output`, `dimension`, `num_vertices`, `num_facets`, `area`, `volume`, `perimeter` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

## meshioplusplus delaunay

The Delaunay triangulation of a file's points in the `x, y` plane (see [hull](/hull)): every point kept with its `z`, one `triangle` block; a point repeating an earlier one in `x, y` is left out. With options, in this order: the file's `line` cells become edges, triangles outside the alpha shape go, and the rest is refined.

```
meshioplusplus delaunay [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--constraints` | Recover the `line` cells as edges |
| `--alpha R` | Keep the triangles of circumradius at most `R` |
| `--max-size H` | Refine until no edge is longer than `H` |
| `--min-angle A` | Refine until no angle is under `A` degrees (up to 33) |
| `--max-points N` | The most points the refinement may add (default 1000000) |
| `--json` | Emit the report: `output`, `num_triangles`, `num_duplicates`, `num_boundary` and the refinement's counts |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Both CLIs print the same JSON.

```sh
meshioplusplus hull scan.xyz hull.stl --json
meshioplusplus hull scan.xyz outline.vtu --dimension 2
meshioplusplus delaunay survey.pcd terrain.vtu
meshioplusplus delaunay outline.vtu plate.vtu --constraints --max-size 0.1 --min-angle 25
```

---

## meshioplusplus delaunay-3d

The Delaunay tetrahedra of a file's points (see [hull](/hull#delaunay-3d)).

```
meshioplusplus delaunay-3d [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--alpha R` | Keep the tetrahedra of circumradius at most `R` |
| `--json` | Emit the report |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

```sh
meshioplusplus delaunay-3d scan.xyz tets.vtu --alpha 0.2 --json
```

---

## meshioplusplus coordinates

Positions, and vector and tensor fields, in cylindrical or spherical components about an axis (see [coordinates](/coordinates)).

```
meshioplusplus coordinates [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--system cylindrical\|spherical` | The system (default `cylindrical`) |
| `--axis X,Y,Z` | Axis direction (default `0,0,1`) |
| `--origin X,Y,Z` | A point on the axis, the spherical centre (default `0,0,0`) |
| `--reference X,Y,Z` | Direction of angle 0, projected off the axis (default `1,0,0`) |
| `--arrays A,B` | Vector or tensor point/cell data to rewrite in local components |
| `--inverse` | Read the arrays as local components and rewrite them as Cartesian |
| `--no-record` | Do not attach `coords:<system>` point data |
| `--json` | Emit the report: `output`, `system`, `num_arrays`, `num_singular` |
| `--system crs --target-crs CRS` | Reproject the points from the mesh's `meshio:crs` to `CRS` (`EPSG:<code>` or WKT2) instead; needs PROJ or pyproj ([units and CRS](/units)) |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

The points do not move. Both CLIs print the same JSON.

```sh
meshioplusplus coordinates rotor.vtu rotor_cyl.vtu --arrays U,stress
meshioplusplus coordinates vessel.vtu out.vtu --system spherical --origin 0,0,1.5 --arrays sigma --json
```

---

## meshioplusplus metric

Intersect, normalise, clamp and grade metric fields (see [metric toolbox](/metric)).

```
meshioplusplus metric [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--arrays A,B` | The metric fields (point data) to intersect (required) |
| `--output NAME` | The result's name (default `metric`) |
| `--target-vertices N` | The vertex count to normalise to (default `0`: skip) |
| `--norm P` | The L^p norm of the normalisation (default `2`; `0`: infinity) |
| `--hmin H` / `--hmax H` | The size range (default `0`: open) |
| `--gradation B` | The largest size growth per unit length, > 1 (default `0`: skip) |
| `--max-sweeps N` | Gradation sweeps at most (default `100`) |
| `--json` | Emit the report: `output`, `complexity_before`, `complexity_after`, `num_graded`, `sweeps` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Both CLIs print the same JSON.

```sh
meshioplusplus metric flow.vtu sized.vtu --arrays m_p,m_T --target-vertices 20000 --hmin 1e-3 --hmax 0.2 --gradation 1.5
```

---

## meshioplusplus untangle

Move nodes until no tetrahedron or hexahedron corner is inverted, keeping the connectivity (see [untangling](/untangle)).

```
meshioplusplus untangle [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--no-fix-boundary` | Let the boundary nodes move |
| `--rings N` | Edge rings around the inverted cells whose nodes may move (default `2`) |
| `--smooth` | Untangle and smooth the whole mesh |
| `--max-sweeps N` | Sweeps at most (default `100`) |
| `--json` | Emit the report: `output`, `num_inverted_before`, `num_inverted_after`, `min_quality_before`, `min_quality_after`, `sweeps`, `moves`, `num_quadratic_checked`, `num_quadratic_invalid` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Both CLIs print the same JSON.

```sh
meshioplusplus untangle deformed.vtu fixed.vtu
meshioplusplus untangle deformed.vtu fixed.vtu --no-fix-boundary --rings 3 --json
```

---

## meshioplusplus morph

Move the boundary (or chosen points) by a displacement and carry it into the mesh (see [morphing](/morph)).

```
meshioplusplus morph [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--array NAME` | Point data: the displacement (required) |
| `--no-fix-boundary` | Do not constrain the boundary points |
| `--constrained-array NAME` | Point data whose nonzero entries constrain their points too |
| `--stiffening S` | Stiffening exponent (default `1`; `0`: plain Laplace) |
| `--steps N` | Increments the displacement is applied in (default `1`) |
| `--allow-inverted` | Write a result with inverted cells instead of failing |
| `--tolerance T` / `--max-iterations N` | Each solve's relative residual (default `1e-10`) and cap (default `0`: automatic) |
| `--json` | Emit the report: `output`, `num_constrained`, `num_free`, `num_inverted`, `iterations`, `max_displacement`, `converged` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Both CLIs print the same JSON.

```sh
meshioplusplus morph duct.vtu moved.vtu --array d
meshioplusplus morph fluid.vtu fluid_t1.vtu --array wall_motion --steps 4 --json
```

---

## meshioplusplus eigenmodes

The lowest eigenpairs of a triangle surface's Laplace–Beltrami operator (see [eigenmodes](/eigenmodes)), written as `laplacian:modes` point data and `laplacian:eigenvalues` field data.

```
meshioplusplus eigenmodes [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--num-modes N` (`-k`) | Eigenpairs wanted (default `10`) |
| `--tolerance T` | Relative residual every pair must reach (default `1e-8`) |
| `--max-iterations N` | Block iterations at most (default `0`: 300) |
| `--intrinsic-delaunay` | Solve on the [intrinsic Delaunay triangulation](/intrinsic_delaunay), for needle triangles |
| `--json` | Emit the report: `output`, `eigenvalues`, `iterations`, `max_residual`, `converged`, `num_degenerate` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Both CLIs print the same JSON.

```sh
meshioplusplus eigenmodes skin.stl modes.vtu -k 16
meshioplusplus eigenmodes skin.stl modes.vtu -k 32 --json
```

---

## meshioplusplus intrinsic-delaunay

The cotangent Laplacian and lumped mass of a triangle surface over its intrinsic Delaunay triangulation, as an `.npz` file (see [intrinsic Delaunay](/intrinsic_delaunay)). Python CLI only.

```
meshioplusplus intrinsic-delaunay [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--max-flips N` | The flip cap (default `0`: automatic) |
| `--json` | Emit the report: `output`, `num_flips`, `num_interior_edges`, `num_boundary_edges`, `num_fixed_edges`, `num_negative_before`, `num_negative_after`, `min_cotan_weight_before`, `min_cotan_weight_after`, `num_degenerate`, `converged`, `warnings` |
| `--input-format` (`-i`) | Force the input format |

The file holds `laplacian_*` and `mass_*` (`indptr`, `indices`, `values`, `shape`), `triangles` and `edge_lengths`.

```sh
meshioplusplus intrinsic-delaunay skin.stl laplacian.npz --json
```

---

## meshioplusplus streamlines

Lines along a point vector field, as a mesh of line segments (see [streamlines](/streamlines)).

```
meshioplusplus streamlines [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--array NAME` | The 2- or 3-component `point_data` array to follow (required) |
| `--seeds N` | About `N` seeds, ranked at equal measure (default `40`) |
| `--seed-points "X,Y,Z;X,Y,Z"` | Explicit seeds instead of `--seeds` |
| `--direction both\|forward\|backward` | Which way from each seed (default `both`) |
| `--integrator rk4\|rk45` | Fixed-step RK4, or adaptive Dormand–Prince 5(4) (default `rk4`) |
| `--step L` | The step as a length at the fastest speed (default `0.005` of the diagonal) |
| `--max-length F` | The longest path each way, a fraction of the diagonal (default `0.5`) |
| `--max-steps N` | The step limit each way (default `0`: 20000) |
| `--terminal-speed V` | A line stops where the speed falls to this (default `0`: `1e-9` of the fastest) |
| `--tolerance T` | The adaptive integrator's tolerance, a fraction of the diagonal (default `1e-6`) |
| `--json` | Emit the report: `output`, `num_lines`, `num_points`, `num_seeds_outside`, `dim` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

The output carries `IntegrationTime`, `Speed`, `SeedId` and the field as point data, and `SeedId` as cell data. Both CLIs print the same JSON.

## meshioplusplus geodesic

The distance along a triangle surface from source points to every point, by the heat method (see [geodesic distance](/geodesic)).

```
meshioplusplus geodesic [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--source ID[,ID...]` | Source point ids, 0-based |
| `--source-region NAME` | A region whose points are sources too |
| `--time-factor F` | Heat time `F h^2`, `h` the mean edge length (default `1`) |
| `--tolerance T` | Relative tolerance of both solves (default `1e-10`) |
| `--max-iterations N` | Iteration cap of each solve (default `0`: automatic) |
| `--intrinsic-delaunay` | Solve on the [intrinsic Delaunay triangulation](/intrinsic_delaunay), for needle triangles |
| `--json` | Emit the report: `output`, `num_sources`, `num_unreached`, `num_degenerate`, `max_distance`, `time_step`, `heat_iterations`, `poisson_iterations`, `converged` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

The output carries `geodesic:distance` point data; a point in no triangle, or in a piece with no source, is `NaN`. Both CLIs print the same JSON.

```sh
meshioplusplus geodesic skin.stl dist.vtu --source 0
meshioplusplus geodesic part.vtu dist.vtu --source-region inlet --time-factor 4 --json
```

---

## meshioplusplus error-metric

Recover the Hessian of a point field patch by patch and turn it into the anisotropic metric that spends `--target-vertices` where the interpolation error is, ready for `adapt` (see [metric from an error](/error_metric)).

```
meshioplusplus error-metric [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--array NAME` | The one-component point field (required) |
| `--target-vertices N` | The vertex count to aim at (required) |
| `--norm X` | The L^p norm of the error (at least 1); 0 is infinity (default `2`) |
| `--hmin X` | The smallest size asked; 0 open (default `0`) |
| `--hmax X` | The largest; 0 is the mesh's diagonal (default `0`) |
| `--gradation X` | The largest growth per unit length (> 1); 0 skips (default `0`) |
| `--output NAME` | The metric's point-data name (default `metric`) |
| `--overwrite` | Replace an existing array of that name |
| `--json` | Emit the report: `output`, `complexity`, `max_anisotropy`, `num_graded`, `num_unrecovered` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

```sh
meshioplusplus error-metric flow.vtu sized.vtu --array T --target-vertices 20000 --gradation 1.5
```

---

## meshioplusplus vortex-criteria

Compute Q, lambda2, Delta, enstrophy, normalized helicity and the wall shear stress of a velocity field from one gradient per cell, into `vortex:*` arrays (see [vortex criteria](/vortex_criteria)).

```
meshioplusplus vortex-criteria [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--velocity NAME` | The 2- or 3-component point field (required) |
| `--criteria A,B` | Of q, lambda2, delta, enstrophy, helicity, wall_shear, all; none is every one but wall_shear |
| `--method NAME` | "green-gauss" or "least-squares" (default `green-gauss`) |
| `--location NAME` | Where the criteria go: "cell" or "point" (default `cell`) |
| `--viscosity X` | The dynamic viscosity of the wall shear (default `1`) |
| `--wall-regions A,B` | The side regions that are walls; none is every outer facet |
| `--wall-facets` | Also return the walls as cells, with their own stress |
| `--overwrite` | Replace existing vortex:* arrays |
| `--json` | Emit the report: `output`, `num_skipped`, `num_fallback`, `num_wall_facets`, `num_wall_skipped`, `wall_area`, `wall_force` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

```sh
meshioplusplus vortex-criteria flow.vtu vortices.vtu --velocity U --criteria q,lambda2
meshioplusplus vortex-criteria flow.vtu wall.vtu --velocity U --criteria wall_shear --viscosity 1.8e-5 --wall-facets --json
```

---

## meshioplusplus vector-field-topology

Find the zeroes of a vector field, classify each by the eigenvalues of its Jacobian and trace the separatrices of the saddles, as a mesh of vertices and lines (see [vector field topology](/vector_field_topology)).

```
meshioplusplus vector-field-topology [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--array NAME` | The 2- or 3-component point field (required) |
| `--tolerance X` | The relative residual Newton stops at (default `1e-10`) |
| `--max-iterations N` | Newton steps at most (default `50`) |
| `--merge-tolerance X` | Zeroes closer than this share of the diagonal are one (default `1e-06`) |
| `--center-tolerance X` | The growth of a center, as a share of its rotation (default `0.01`) |
| `--offset X` | Where lines start off a saddle, as a share of the diagonal (default `0.001`) |
| `--max-length X` | The longest line, in diagonals (default `2`) |
| `--max-steps N` | Steps per line; 0 is 20000 (default `0`) |
| `--no-separatrices` | Leave the separatrices out |
| `--json` | Emit the report: `output`, `num_attracting_nodes`, `num_repelling_nodes`, `num_attracting_foci`, `num_repelling_foci`, `num_saddles`, `num_centers`, `num_degenerate`, `num_separatrices`, `num_connected`, `num_skipped` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

```sh
meshioplusplus vector-field-topology flow.vtu skeleton.vtu --array U --json
```

---

## meshioplusplus helmholtz-hodge

Split a vector field on triangles or tetrahedra into a gradient, a curl and a harmonic part, orthogonal to each other, with the potential and the stream function (see [exterior calculus](/dec_operators)).

```
meshioplusplus helmholtz-hodge [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--array NAME` | The vector field, or an edge form (required) |
| `--location NAME` | "point", "cell", or "field" for one value per edge (default `point`) |
| `--star NAME` | "cotan", "circumcentric" or "barycentric" (default `cotan`) |
| `--tolerance X` | The relative residual iterative solves stop at (default `1e-13`) |
| `--overwrite` | Replace existing output arrays |
| `--json` | Emit the report: `output`, `energy`, `energy_exact`, `energy_coexact`, `energy_harmonic`, `num_edges`, `num_clamped` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

```sh
meshioplusplus helmholtz-hodge skin.vtu parts.vtu --array U --json
```

---

## meshioplusplus dec-operators

The exterior derivatives and Hodge stars of a triangle or tetrahedral mesh, as an `.npz` file (see [exterior calculus](/dec_operators)). Python CLI only.

```
meshioplusplus dec-operators [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--star NAME` | "cotan" (default), "circumcentric" or "barycentric" |
| `--positive` | Raise the star entries that are not positive |
| `--json` | Emit the report: `output`, `dim`, `num_edges`, `num_faces`, `num_clamped`, `num_degenerate` |
| `--input-format` (`-i`) | Force the input format |

The file holds `d0_*`, `d1_*` and, for tetrahedra, `d2_*` (`indptr`, `indices`, `values`, `shape`), `edges`, `faces` and `star0` to `star3`.

```sh
meshioplusplus dec-operators skin.stl dec.npz --json
```

---

## meshioplusplus mortar-interface

The mortar matrices between two surfaces that do not match, as an `.npz` file (see [mortar interfaces](/mortar_interface)). Python CLI only.

```
meshioplusplus mortar-interface [options] SLAVE MASTER OUTFILE
```

| Option | Description |
|--------|-------------|
| `--slave-region NAME` | The slave surface's side or cell region; empty is all of it |
| `--master-region NAME` | The same for the master |
| `--basis NAME` | "dual" or "standard" (default `dual`) |
| `--max-gap X` | The greatest distance between the surfaces; 0 is a tenth of the mean edge (default `0`) |
| `--normal-angle X` | The greatest angle between facets, in degrees (default `45`) |
| `--order N` | The degree of the quadrature; 0 picks it (default `0`) |
| `--quadrature MESH` | Also write the quadrature points, as a mesh of vertices |
| `--json` | Emit the report: `output`, `num_slave_facets`, `num_master_facets`, `num_pairs`, `num_quadrature`, `num_partial`, `num_uncovered`, `num_lumped`, `slave_area`, `master_area`, `overlap_area`, `gap`, `max_gap` |
| `--input-format` (`-i`) | Force the input format |

```sh
meshioplusplus mortar-interface solid.stl fluid.stl mortar.npz --quadrature points.vtu --json
```

---

## meshioplusplus pod

The mass-orthonormal modes that hold the most energy of a field over time, out of core (see [modal decomposition](/modal_decomposition)).

```
meshioplusplus pod [options] PATTERN OUTFILE
```

| Option | Description |
|--------|-------------|
| `--field NAME` | The numeric array to decompose (required) |
| `--location NAME` | "point" or "cell" (default `point`) |
| `--num-modes N` | Modes to return at most (default `10`) |
| `--method NAME` | "auto", "snapshots" or "randomized" (default `auto`) |
| `--oversampling N` | Extra directions of the randomized sketch (default `10`) |
| `--power-iterations N` | Passes that refine the sketch (default `1`) |
| `--seed N` | Seed of the sketch (default `0`) |
| `--max-snapshots N` | The most steps held in memory at once (default `64`) |
| `--no-subtract-mean` | Decompose the field itself, not the fluctuation about its mean |
| `--no-mass-weighted` | Do not weigh by the lumped mass |
| `--input FILE` | A step to add, instead of `PATTERN`; repeatable |
| `--time-from WHERE` | Where the times come from: `auto`, `file`, `filename` or `index` |
| `--times T,T,...` | The times themselves |
| `--json` | Emit the report: `output`, `num_steps`, `num_modes`, `num_reads`, `total_energy`, `captured_energy`, `method` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

```sh
meshioplusplus pod "out_*.vtu" modes.vtu --field U --num-modes 8
```

---

## meshioplusplus dmd

The modes of a field over time that grow, decay or oscillate at one rate each, with their rates, frequencies and amplitudes (see [modal decomposition](/modal_decomposition)).

```
meshioplusplus dmd [options] PATTERN OUTFILE
```

| Option | Description |
|--------|-------------|
| `--field NAME` | The numeric array to decompose (required) |
| `--location NAME` | "point" or "cell" (default `point`) |
| `--rank N` | The rank of the linear map; 0 is every direction above `tolerance` (default `0`) |
| `--tolerance X` | The smallest singular value kept, over the largest (default `1e-10`) |
| `--delays N` | Consecutive steps stacked into one state (default `1`) |
| `--sparsity X` | 0 keeps every mode, towards 1 fewer (default `0`) |
| `--time-step X` | The spacing of the steps; 0 takes it from their times (default `0`) |
| `--method NAME` | "auto", "snapshots" or "randomized" (default `auto`) |
| `--oversampling N` | Extra directions of the randomized sketch (default `10`) |
| `--power-iterations N` | Passes that refine the sketch (default `1`) |
| `--seed N` | Seed of the sketch (default `0`) |
| `--max-snapshots N` | The most steps held in memory at once (default `64`) |
| `--max-directions N` | The largest subspace when `rank` is 0 (default `64`) |
| `--subtract-mean` | Fit the fluctuation about the mean |
| `--no-mass-weighted` | Do not weigh by the lumped mass |
| `--input FILE` | A step to add, instead of `PATTERN`; repeatable |
| `--time-from WHERE` | Where the times come from: `auto`, `file`, `filename` or `index` |
| `--times T,T,...` | The times themselves |
| `--json` | Emit the report: `output`, `num_steps`, `rank`, `num_modes`, `num_reads`, `time_step`, `residual` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

```sh
meshioplusplus dmd "out_*.vtu" modes.vtu --field U --rank 8 --time-step 0.01 --json
```

---

## meshioplusplus deform-arap

Move some points of a surface or a volume and let the rest follow as rigidly as it can (see [as-rigid-as-possible deformation](/deform_arap)). Give the handles as point data of displacements, on the command line, or both.

```
meshioplusplus deform-arap [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--handle-array NAME` | Point data of displacements; a point whose row holds a `NaN` is free |
| `--handles "ID,X,Y,Z[;...]"` | Points to move (0-based) and where to |
| `--fixed-region NAME` | A point or cell region whose points stay |
| `--fixed-points ID[,ID...]` | Points that stay |
| `--max-iterations N` | Steps to take at most (default `25`) |
| `--tolerance T` | Stop when no point moves by more than this times the diagonal in one step (default `1e-5`) |
| `--spokes-only` | Triangles: the 2007 paper's energy instead of spokes and rims |
| `--json` | Emit the report: `output`, `num_nodes_moved`, `max_displacement`, `num_inverted`, `num_handles`, `num_fixed`, `num_free`, `iterations`, `converged`, `energy` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Both CLIs print the same JSON.

```sh
meshioplusplus deform-arap skin.vtu bent.vtu --handles "12,0.4,0,1.2;80,0.5,0,1.1" --fixed-region clamp
meshioplusplus deform-arap bar.vtu bent.vtu --handle-array pull --max-iterations 100 --json
```

---

## meshioplusplus deform-cage

Carry a mesh of any kind along from a closed cage of triangles to the same triangles over moved points (see [cage deformation](/deform_cage)).

```
meshioplusplus deform-cage [options] INFILE CAGE CAGE_DEFORMED OUTFILE
```

| Option | Description |
|--------|-------------|
| `--coordinates NAME` | `mean_value` (default: everywhere, exact for an affine map) or `green` (inside the cage, turning shapes instead of shearing them) |
| `--json` | Emit the report: `output`, `num_nodes_moved`, `max_displacement`, `num_inverted`, `num_outside` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format, the format of all three inputs |

Both CLIs print the same JSON.

```sh
meshioplusplus deform-cage part.vtu cage.stl cage_bent.stl bent.vtu --coordinates green
```

---

## meshioplusplus parameterize

A UV atlas of a triangle surface: charts cut, flattened without flipping a triangle and packed into the unit square (see [parameterize](/parameterize)).

```
meshioplusplus parameterize [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--padding F` | Gap between charts, a fraction of the square root of the surface area (default `0.02`) |
| `--max-depth N` | How many times a piece that does not flatten may be halved (default `8`) |
| `--max-stretch S` | A chart whose L2 stretch exceeds `S` is halved again (default `2`; `inf` keeps every chart that does not fold) |
| `--method NAME` | How a chart is flattened: `lscm` (default) or `slim` (less stretch, fewer charts) |
| `--slim-iterations N` | `slim`: steps per chart at most (default `20`) |
| `--pack-method NAME` | `shelf` (default) or `skyline` (a fuller square) |
| `--json` | Emit the report: `output`, `num_charts`, `num_flipped`, `stretch`, `packing_efficiency`, `num_seam_points`, `distortion` |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

The output carries `uv` point data, the surface split at its seams; written as OBJ, glTF or USD it becomes texture coordinates. Both CLIs print the same JSON.

```sh
meshioplusplus parameterize bunny.stl bunny.obj
meshioplusplus parameterize part.stl part.glb --max-stretch 1.5 --json
meshioplusplus parameterize scan.stl scan.obj --method slim --pack-method skyline
```

---

## meshioplusplus sobolev-deform

Filter a raw displacement field through the mesh's own P1 operators, then move the points by it (see [Sobolev deformation](/sobolev_deform)).

```
meshioplusplus sobolev-deform [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--array NAME` | **Required.** The `point_data` array holding the raw displacement, `(n, dim)` |
| `--length-scale L` | **Required.** The smoothing length in mesh units; `0` applies the raw field at the free points |
| `--fixed-points-array NAME` | An integer/bool `point_data` array whose nonzero entries pin their point |
| `--fix-boundary` | Also pin every point on a boundary facet of the top-dimensional cells |
| `--record-filtered` | Attach `sobolev:displacement`, the filtered field |
| `--max-iterations N` | Conjugate-gradient iteration cap (default `128`) |
| `--tolerance T` | Relative residual tolerance (default `1e-10`) |
| `--quiet` (`-q`) | Suppress the summary output |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Solves `(M + l^2 K) u = M d` and sets `x' = x + u` — a screened-Poisson low-pass filter whose cutoff wavelength is the length scale. Every block at the mesh's top topological dimension must be a linear simplex (`line`, `triangle`, `tetra`); lower-dimensional blocks ride along. Nothing is pinned by default, so a constant displacement is preserved exactly in zero iterations. Non-convergence is reported rather than raised, with the last iterate returned.

**Examples:**

```sh
meshioplusplus sobolev-deform in.vtu out.vtu --array d --length-scale 0.5
meshioplusplus sobolev-deform in.vtu out.vtu --array d --length-scale 0.5 --fix-boundary
meshioplusplus sobolev-deform in.vtu out.vtu --array d --length-scale 1.0 --record-filtered
```

---

## meshioplusplus smooth

Relax point coordinates toward their edge-neighbour centroids to improve element shape (see [smoothing](/smooth)).

```
meshioplusplus smooth [options] INFILE OUTFILE
```

| Option | Description |
|--------|-------------|
| `--method taubin\|laplacian\|odt` | Smoothing operator (default `taubin`, which does not shrink; `laplacian` is stronger per pass but shrinks; `odt` is optimal-Delaunay-triangulation smoothing, tet-only and C++-core only, moving each free interior vertex toward the volume-weighted average of its incident tets' circumcenters) |
| `--iterations N` | How many iterations to run; for `taubin` one iteration is two passes (default `10`) |
| `--lambda L` | Relaxation factor of the smoothing pass, in (0, 1); the default depends on `--method` (`0.5` laplacian, `0.33` taubin, `0.9` odt) |
| `--mu=M` | `taubin` only: un-shrinking factor, must satisfy `mu < -lambda < 0` (default `-0.34`; the negative value needs the `--mu=` form); silently ignored by `laplacian` and `odt` |
| `--no-fix-boundary` | Let boundary nodes move too (they are pinned by default) |
| `--no-preserve-features` | Do not pin feature nodes (sharp corners/creases are kept by default) |
| `--feature-angle A` | Angle in degrees between boundary facet normals above which their shared nodes are pinned as features (default `30`) |
| `--no-guard-inversion` | Do not reject moves that would invert an incident cell |
| `--quiet` (`-q`) | Suppress the summary output |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Only the point coordinates move: connectivity, `cell_data`, `field_data` and `point_data` values come through unchanged, the point and cell counts are unchanged, and the points array keeps its input dtype. Neighbours are the nodes joined by an actual cell *edge*, so a structured hex block is a fixed point. Nodes of blocks whose edge topology is unknown — the higher-order family, the VTK-Lagrange types, `custom` — are pinned rather than guessed at. Unless suppressed, the summary reports the number of nodes moved, the largest net displacement, and how many moves the inversion guard rejected.

**Examples:**

```sh
meshioplusplus smooth noisy.vtu smooth.vtu
meshioplusplus smooth noisy.vtu smooth.vtu --iterations 40
meshioplusplus smooth in.msh out.vtu --method laplacian --lambda 0.4
meshioplusplus smooth in.msh out.vtu --mu=-0.4 --feature-angle 45
meshioplusplus smooth in.msh out.vtu --no-fix-boundary --no-guard-inversion -q
meshioplusplus smooth tangled.vtu out.vtu --method odt --iterations 10
```

---

## meshioplusplus interpolate

Sample data arrays from a SOURCE mesh onto a TARGET mesh (see [interpolation](/interpolate)). The output is a copy of the target — geometry, connectivity and its own data preserved exactly — with the requested source arrays sampled onto it.

```
meshioplusplus interpolate [options] SOURCE TARGET OUTFILE
```

| Option | Description |
|--------|-------------|
| `--method nearest\|barycentric` | Nearest source point (default; dtype-preserving) or linear interpolation in a simplexified source (exact on a linear field; Float64) |
| `--arrays a,b` | Comma-separated source array names to transfer (default: every source `point_data` array; `cell_data` transfers only when named) |
| `--extrapolate` | `barycentric` only: give a target point outside the source domain the nearest source point's value instead of the default value |
| `--default-value=V` | `barycentric` only: fill value for target points outside the source domain (default `0`; negative values need the `--default-value=` form) |
| `--on-conflict error\|overwrite\|suffix` | What to do when a transferred name already exists on the target (default `error`; `suffix` writes to `NAME_interp`) |
| `--quiet` (`-q`) | Suppress the transfer summary |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input (both files) / output format |

Source `point_data` is sampled at the target's points, source `cell_data` at the target's cell centroids — always by nearest source-cell centroid, whatever the method. Under `barycentric` the source is simplexified first, so on a quad/hex source the result is the simplex-linear interpolant, and triangle sources are evaluated in the xy-plane (use `nearest` for a curved surface embedded in 3D).

**Examples:**

```sh
meshioplusplus interpolate coarse.vtu fine.vtu out.vtu
meshioplusplus interpolate coarse.vtu fine.vtu out.vtu --method barycentric
meshioplusplus interpolate a.msh b.msh out.vtu --arrays T,v --on-conflict suffix
meshioplusplus interpolate a.msh b.msh out.vtu --method barycentric --extrapolate
```

---

## meshioplusplus partition

Decompose a mesh into N balanced parts for domain decomposition (see [partitioning](/partition)) — the count-driven complement to `split`.

```
meshioplusplus partition [options] INFILE OUTPATTERN
```

`OUTPATTERN` must contain `{part}` (e.g. `out_{part}.vtu`), expanded once per piece — or be a `.pvtu`/`.pvtp` path (or name `--output-format pvtu|pvtp`) with no `{part}`, which writes **one parallel index over every part** plus one piece file each (see [PVTU](/formats/pvtu)); a `{part}` token wins over an index extension. With `--labels-only` it is a single plain path.

| Option | Description |
|--------|-------------|
| `--nparts N` (`-n`) | Number of parts (required, `>= 1`) |
| `--method M` | `sfc` (Hilbert curve cut, always available), `kahip` (KaHIP `kaffpa`; needs a KaHIP-enabled build, fails by name otherwise), or `auto` (default: kahip when available, else sfc) |
| `--imbalance F` | KaHIP only: allowed imbalance fraction in (0, 1) (default `0.03`) |
| `--mode M` | KaHIP only: `fast` / `eco` / `strong` (default `eco`) |
| `--seed N` | KaHIP only: random seed (deterministic per seed; default `0`) |
| `--weights NAME` | Scalar `cell_data` array of per-cell weights to balance instead of the cell count |
| `--record-ids` | Attach `partition:original_point_id` / `partition:original_cell_id` arrays to every piece |
| `--labels-only` | Write the input once with the Int64 `partition:part` cell_data attached instead of writing pieces |
| `--ghost-layers N` | Grow each piece by `N` shared-node BFS layers of other parts' cells (a halo), tagged `partition:ghost` (`0` = owned). Written to a `.pvtu`/`.pvtp` output they become `vtkGhostType` cells and points and the index's `GhostLevel` |
| `--connected-parts` | Make every non-empty part one facet-connected piece |
| `--input-format` / `--output-format` (`-i`/`-o`) | Force input/output format |

Every piece keeps the input's cell-block structure 1:1 (empty blocks included, unlike `split`), so the pieces recombine into the input — each cell lands in exactly one piece.

**Examples:**

```sh
meshioplusplus partition domain.msh 'domain_{part}.vtu' --nparts 4
meshioplusplus partition domain.msh 'domain_{part}.vtu' -n 16 --method kahip --mode strong
meshioplusplus partition domain.msh labelled.vtu --nparts 4 --labels-only
meshioplusplus partition domain.msh 'p_{part}.vtu' -n 8 --weights cost --record-ids
meshioplusplus partition domain.msh domain.pvtu -n 4 --ghost-layers 1   # one index over four parts, halo kept as vtkGhostType
```

---

## meshioplusplus data

A nested group of eleven verbs operating on a mesh's `point_data` / `cell_data` / `field_data` arrays (see [data operations](/data_operations)). **The geometry is never modified** by any of them — points, connectivity, block order and block types come through bit-identical.

```
meshioplusplus data <subcommand> [options]
```

| Subcommand | Description |
|------------|-------------|
| `info` | Summarize every data array (see [data summary](/data_info)) |
| `rename` | Rename data arrays (see [array management](/data_manage)) |
| `drop` | Drop data arrays by name |
| `keep` | Keep only the named data arrays |
| `to-cell` | Average `point_data` onto the cells (see [averaging](/data_average)) |
| `to-point` | Average `cell_data` onto the points |
| `calc` | Derive an array from an expression (see [expressions](/data_calc)) |
| `clamp` | Clamp values into a range (see [conditioning](/data_condition)) |
| `normalize` | Rescale values to a target range |
| `invariants` | von Mises / principal / hydrostatic / deviatoric of a tensor array (see [tensor invariants](/tensor_invariants)) |
| `gradient` | Differentiate a `point_data` field (see [field derivatives](/gradient)) |
| `hessian` | Second derivative of a scalar `point_data` field (see [second derivatives](/hessian)) |
| `estimate-error` | ZZ recovery-based error indicator, plus marking (see [error estimation](/error)) |
| `error-size` | Per-point size field from a per-cell error indicator, for `mesh-cad-surface --background` (roadmap 6.10.2) |
| `integrate` | Cell-measure-weighted total/mean over cells, per region; `--array` names may carry `point:`, `flux:` and `boundary:` prefixes (see [field integration](/field_integration)) |
| `export` | Export the arrays to Parquet (see [interoperability](/interop)) |
| `export-dataset` | Export a *set* of meshes as one `mesh_id`-keyed dataset (see [ML data handling](/ml)) |
| `export-cae` | Export a *set* of meshes as one `.npz` per case in the [CAE sample layout](/formats/cae) PhysicsNeMo's DoMINO/Transolver datapipes read |

Every verb takes `--input-format` (`-i`), and every verb but `info` and `integrate` takes an `OUTFILE` and `--output-format` (`-o`) — the mesh is never modified by either of those two, so there is nothing to write. `export` and `export-dataset` are the exceptions on the output side: they write Parquet / zarr / hdf5, so they take no `--output-format` (`export-dataset` has `--format parquet|zarr|hdf5` instead, plus `--mesh-id stem|index`, and its input is several paths, one quoted glob, or one multi-step file — the sequence source language). All three are **Python CLI only**; `export` and `export-dataset` need the matching optional extra, while `export-cae` needs none — it is pure numpy.

`export-cae` takes the same sequence source (several paths, one quoted glob, or one multi-step file) plus a target *directory*, and writes `case_{index}.npz` into it. `--surface-fields`/`--volume-fields` name and order the columns of the two concatenated field blocks (default: every numeric array, sorted); `--global NAME=VALUE` and `--global-reference NAME=VALUE` are repeatable case parameters and `--global-order` fixes their stacking order, which DoMINO is sensitive to. One mesh is alive at a time.

```sh
meshioplusplus data export-cae 'run_*.vtu' dataset/ \
    --surface-fields p --global stream_velocity=30 --global-order stream_velocity
```

::: tip `data gradient`, `data hessian`, `data estimate-error`, `data error-size` and `data integrate` are mesh operations
Every other verb in this group belongs to the `data_*` family, which by definition never touches geometry. `gradient` consumes and produces data arrays but **reads** geometry and topology (face areas, cell volumes, cell adjacency), so it lives in the mesh-operations layer; `hessian` is `gradient`'s companion one order further, a composition of two `gradient` calls; `estimate-error` composes `gradient` itself; `integrate` reads the same cell measures to weight its totals. All four are grouped here because that is where a user looks for them. See [field derivatives](/gradient), [second derivatives](/hessian), [error estimation](/error) and [field integration](/field_integration).
:::

::: warning `data export` is not a mesh conversion
It writes `point_data` / `cell_data` to Parquet **for analytics** (pandas, polars, DuckDB) and does not round-trip geometry — Parquet is deliberately not in the format registry, so `meshioplusplus convert mesh.vtu out.parquet` does not work. It needs `pip install meshioplusplus[arrow]`, and it exists in the **Python CLI only**: the native binary has no counterpart.
:::

::: warning Colons in names
Data names routinely contain colons (`gmsh:physical`). `data rename` therefore splits its `OLD:NEW` value on the **last** colon — `--point gmsh:physical:tag` renames `gmsh:physical` to `tag`. `data calc` splits `NAME = EXPR` on the **first** `=`. `drop`/`keep` take a comma-separated name list with no prefix, so colons there are unambiguous. The Python CLI and the native binary implement identical rules.
:::

### data info

| Option | Description |
|--------|-------------|
| `--json` | Emit the summary as JSON |

Prints location, name, dtype, component count, entry count, min/max/mean and NaN/inf counts for every array. Read-only.

### data rename / drop / keep

| Option | Description |
|--------|-------------|
| `--point`, `--cell`, `--field` | `OLD:NEW` for `rename` (repeatable); a comma-separated name list for `drop`/`keep` |
| `--ignore-missing` | Skip names that do not exist instead of failing (`drop`/`keep`) |

For `keep`, a location that is not named at all is left untouched; naming it with an empty list drops everything there.

### data to-cell / to-point

| Option | Description |
|--------|-------------|
| `--keys` | Comma-separated names to convert (default: all at the source location) |
| `--target-suffix` | Append this to each output name (default: keep the same name) |
| `--weighted` | `to-point` only: weight by cell measure (area/volume) instead of counting cells equally |

The output is always `float64` — the mean of an integer field is not an integer.

### data calc

| Option | Description |
|--------|-------------|
| `--point`, `--cell`, `--field` | `NAME = EXPRESSION` (repeatable) |
| `--overwrite` | Allow replacing an array that already exists |

The expression grammar accepts `+ - * /`, unary minus, parentheses, numeric literals, array names, and `abs`/`sqrt`/`min`/`max`/`norm` plus the math functions `exp`, `log`, `log10`, `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `sinh`, `cosh`, `tanh`, `floor`, `ceil`, `sign` and `pow`, and the tuple functions `dot`, `cross`, `det`, `trace`, `transpose`, `mag`, `matmul`, `outer` and `inv`, and the mesh-aware calls `grad`, `div`, `curl`, `area`, `volume` and `size` — nothing else is evaluated.

### data export

| Option | Description |
|--------|-------------|
| `--location` | `point` (default) or `cell` |

### data clamp / normalize

| Option | Description |
|--------|-------------|
| `--point`, `--cell`, `--field` | Comma-separated names (default: all at that location) |
| `--min`, `--max` | `clamp` only: the bounds (both required) |
| `--to LO,HI` | `normalize` only: target range (default `0,1`) |
| `--zero-mean` | `normalize` only: standardize to zero mean / unit std instead |
| `--magnitude` | Condition by row magnitude instead of per component |
| `--nan` | `ignore` (default), `replace` or `fail` |
| `--nan-value` | Replacement used with `--nan replace` |
| `--suffix` | Store as `NAME+SUFFIX` instead of replacing in place |

### data invariants

| Option | Description |
|--------|-------------|
| `--point`, `--cell` | Comma-separated names (default: every 6- or 9-component array at that location); exactly one of the two is required |
| `--outputs` | Comma-separated `mises`/`principal`/`hydrostatic`/`deviatoric` (default: these four) or the opt-in `trace`/`determinant`/`invariants`/`inverse`/`eigenvectors` |
| `--prefix` | Prepended to every output array's name |
| `--suffix` | Appended after the invariant's own name segment |
| `--no-overwrite` | Fail instead of silently overwriting an existing array of the target name |

### data gradient

| Option | Description |
|--------|-------------|
| `--array NAME` | The `point_data` array to differentiate (**required**) |
| `--op` | `gradient` (default), `divergence` or `curl` |
| `--method` | `green-gauss` (default) or `least-squares` |
| `--location` | `cell` (default) or `point` |
| `--output NAME` | Output array name (default `<array>:<op>`) |
| `--component I` | Differentiate only this component (gradient only; default all) |
| `--overwrite` | Replace an existing array of the output name instead of failing |
| `--quiet`, `-q` | Suppress the summary |

Naming a `cell_data` array is an error pointing at `data to-point`: a piecewise constant field has no derivative. Divergence and curl need a 2- or 3-component field. Cells that cannot be differentiated are reported as `cells skipped (NaN)`; least-squares cells with a degenerate neighbourhood fall back to Green-Gauss and are reported separately. See [field derivatives](/gradient) for the exactness guarantees and caveats.

### data hessian

| Option | Description |
|--------|-------------|
| `--array NAME` | The scalar `point_data` array to differentiate twice (**required**) |
| `--method` | `green-gauss` (default) or `least-squares`, forwarded to both internal `gradient` passes |
| `--location` | `cell` (default) or `point` |
| `--output NAME` | Output array name (default `<array>:hessian`) |
| `--overwrite` | Replace an existing array of the output name instead of failing |
| `--quiet`, `-q` | Suppress the summary |

The Hessian (second derivative) of a scalar `point_data` field — `gradient`'s companion one order further, a composition of two `gradient` calls, not a new kernel. Naming a `cell_data` array is an error pointing at `data to-point`, for the same reason `data gradient` rejects one; a multi-component array is an error naming the per-component workaround (Hessian is scalar-only). Cells that cannot be evaluated are reported as `cells skipped (NaN)`. See [second derivatives](/hessian) for the exactness guarantees and the curvature-driven refinement composition.

### data estimate-error

| Option | Description |
|--------|-------------|
| `--array NAME` | The `point_data` array to estimate the error of (**required**) |
| `--method` | `zz` (default; the only estimator family today) |
| `--marking` | `none` (default), `absolute`, `fraction` or `dorfler` |
| `--marking-value V` | Meaning depends on `--marking`: an absolute threshold, a fraction in `(0, 1]` of cells, or the Dörfler bulk fraction theta in `(0, 1]` (ignored for `none`) |
| `--output NAME` | Indicator array name (default `error:zz`) |
| `--marked NAME` | Marking array name (default `error:marked`; ignored when `--marking none`) |
| `--overwrite` | Replace an existing array of an output name instead of failing |
| `--quiet`, `-q` | Suppress the summary |

The Zienkiewicz-Zhu recovery-based error indicator of a `point_data` field: a composition of `gradient` and the point↔cell averaging round trip, not a new kernel. Naming a `cell_data` array is an error pointing at `data to-point`, for the same reason `data gradient` rejects one. Cells that cannot be evaluated are reported as `cells skipped (NaN)` and read `NaN` in `error:zz`, `0` in `error:marked`. With `--marking` not `none`, a second `cell_data` array is attached so [`refine`](/refine)'s own `--where` selector needs no change at all — the intended use is `meshioplusplus refine estimated.vtu adapted.vtu --where "error:marked > 0.5"`. See [error estimation](/error) for the composition, the marking policies and the byte-identity tolerance.

### data error-size

| Option | Description |
|--------|-------------|
| `--target-error E` | The target global error, in the indicator's norm (**required**, positive) |
| `--array NAME` | The one-component `cell_data` indicator (default `error:zz`, what `data estimate-error` writes) |
| `--order P` | The indicator's rate in the cell size (default 1, linear elements) |
| `--min-size H` / `--max-size H` | The sizes' bounds (default 0: no bound) |
| `--output NAME` | The `point_data` array written (default `size`, what `mesh-cad-surface --background` reads) |
| `--overwrite` | Replace an existing array of that name instead of failing |
| `--json` / `--quiet`, `-q` | The report as JSON / no summary |

The adaptive procedure of [Zienkiewicz and Zhu (1987)](./references.md#zienkiewicz-and-zhu-1987): with `N` cells evaluated, a cell of diameter `h` whose indicator is `eta` asks `h (E / sqrt(N) / eta)^(1/P)`, clamped to the bounds; each point takes the least of its cells' sizes, and a point with no evaluated cell reads `NaN` (no size there). The report gives the cells evaluated, skipped (a non-finite indicator or size) and clamped, and the least and greatest size written. Both CLIs. The intended use closes the adaptive loop: `data estimate-error`, then `data error-size`, then `mesh-cad-surface --background sized.vtu`.

### data integrate

| Option | Description |
|--------|-------------|
| `--array NAME` | `cell_data` array to integrate (repeatable; default all `cell_data` arrays) |
| `--json` | Emit the report as JSON |

Cell-measure-weighted total and mean of one or more `cell_data` arrays — `gradient`'s integration counterpart. Every sum is weighted by the cell's own length/area/volume; a cell whose measure is not computable, or a component whose value is non-finite, is excluded from that component's numerator **and** denominator, never given a fallback weight of 1. Reported for the whole mesh and independently for every named `Cell` region — a cell in two regions contributes fully to both, one in none contributes to neither. Naming a `point_data` array is an error pointing at `data to-cell`. Read-only, like `data info`: there is no `OUTFILE`. See [field integration](/field_integration).

**Examples:**

```sh
meshioplusplus data info mesh.vtu
meshioplusplus data info mesh.vtu --json

meshioplusplus data gradient in.vtu out.vtu --array T
meshioplusplus data gradient in.vtu out.vtu --array u --op curl --location point
meshioplusplus data gradient in.vtu out.vtu --array T --method least-squares --output dT

meshioplusplus data hessian in.vtu out.vtu --array T
meshioplusplus data hessian in.vtu out.vtu --array T --location point

meshioplusplus data estimate-error in.vtu out.vtu --array T
meshioplusplus data estimate-error in.vtu out.vtu --array T --marking dorfler --marking-value 0.6
meshioplusplus data error-size estimated.vtu sized.vtu --target-error 1e-3 --min-size 0.01

meshioplusplus data integrate mesh.vtu --array density
meshioplusplus data integrate mesh.vtu --array density --array pressure --json

meshioplusplus data rename in.vtu out.vtu --point T:temperature
meshioplusplus data drop   in.vtu out.vtu --point a,b --cell c
meshioplusplus data keep   in.vtu out.vtu --point T,p --cell mat

meshioplusplus data to-cell  in.vtu out.vtu --keys T,p --target-suffix _c
meshioplusplus data to-point in.vtu out.vtu --keys stress --weighted

meshioplusplus data calc in.vtu out.vtu --point "speed = norm(velocity)"
meshioplusplus data calc in.vtu out.vtu --cell  "dp = p_new - p_old"

meshioplusplus data clamp     in.vtu out.vtu --point T --min 0 --max 100
meshioplusplus data normalize in.vtu out.vtu --cell damage --to 0,1
meshioplusplus data normalize in.vtu out.vtu --point T --zero-mean

meshioplusplus data export in.vtu points.parquet
meshioplusplus data export in.vtu cells.parquet --location cell
```

---

## meshioplusplus mcp

Run the [MCP server](/mcp), which gives AI agents the mesh operations as tools: the same server and options as `meshioplusplus-mcp` (`--root DIR`, `--http` and the rest). Needs the `[mcp]` extra. Python CLI only.

```bash
meshioplusplus mcp --root .
```

## meshioplusplus chat

Ask about mesh files in words: a Claude model calls the same tools as the MCP server, on this machine, and answers. Needs the `[chat]` extra and an Anthropic account. Python CLI only. See [Chat](chat.md) for the flags, the sandbox and what is sent.

```bash
meshioplusplus chat "which of these files has inverted cells?"
meshioplusplus chat --root cases --read-only        # a conversation; writes nothing
```

## meshioplusplus dataset

The second nested group: curate a hand-editable [dataset manifest](datasets.md) — the JSON cataloguing many cases (each possibly a time series) with splits, tags, groups and notes. Python CLI only, like `data export`. Every mutating verb is load → mutate → save against the same file a text editor uses, so hand edits made between two CLI calls survive; sources given on the command line are stored **relative to the manifest's directory** (absolute paths stay absolute), keeping the manifest portable.

```
meshioplusplus dataset <subcommand> [options]
```

| verb | does |
|---|---|
| `add MANIFEST SOURCE...` | add a case — one quoted glob, one file, or several paths; `--id` (default: the stem), `--format`, `--times T,T`, `--time-from`, `--sort`, plus curation `--split`/`--tag` (repeatable)/`--group`/`--notes`/`--meta K=V` (repeatable; `V` parses as JSON when it can). The source is expanded once so an empty glob fails now, by name (`--no-validate` skips). Creates the manifest file if absent. `--target SOURCE` (repeatable) records a paired coarse/fine series, with its own `--target-format`/`--target-times`/`--target-time-from`/`--target-sort`; the two must have the same steps at the same instants, checked here. Omit it for the ordinary self-supervised case ; `--thumbnail PNG` records a picture of the case, `--render-thumbnail` draws one |
| `list MANIFEST` | entries filtered by `--split`/`--tag`/`--group`; `--resolve` expands each plan (checks files exist, reads no mesh); `--json` emits the entries (plus `Resolved` plans) as JSON |
| `split MANIFEST` | `--set S` on `--id` (repeatable) or `--all`; or `--assign train=0.8,valid=0.1,test=0.1` over every entry — deterministic (`--seed`), `--by-group` keeps entries sharing a `Group` together |
| `tag MANIFEST` | `--add T,T` / `--remove T,T` on `--id` (repeatable) or `--all` |
| `annotate MANIFEST --id ID` | set `--notes`, `--group`, merge `--meta K=V`, drop `--del-meta K` |
| `thumbnail MANIFEST` | a picture of the cases on `--id` (repeatable) or `--all`: draws step `--step` (default 0) with the [software rasterizer](tui.md) at `--width`×`--height` (default 256×192; `--color-by`, `--cmap`, `--view`, `--shading`) to `--path` (one id; default `thumbnails/<id>.png` beside the manifest), or records an existing picture with `--set PNG` (one id), or `--clear`s it |

```sh
meshioplusplus dataset add m.json 'runs/c42/out_*.vtu' --split train --meta Re=100
meshioplusplus dataset add m.json a.vtu b.vtu --id pair --tag coarse
meshioplusplus dataset add m.json 'coarse/*.vtu' --target 'fine/*.vtu' --id sr
meshioplusplus dataset split m.json --assign train=0.8,valid=0.1,test=0.1 --seed 0
meshioplusplus dataset list m.json --split train --resolve
meshioplusplus dataset annotate m.json --id pair --notes "restarted at t=0.3"
meshioplusplus dataset add m.json 'runs/c43/out_*.vtu' --render-thumbnail
meshioplusplus dataset thumbnail m.json --all --color-by pressure --cmap coolwarm
```

---

## meshioplusplus pipeline

Run a whole [settings pipeline](pipeline.md): read `Input.Path`, apply the `Operations` chain, write `Output.Path` — one `settings.json` instead of N verb invocations with intermediate files.

```bash
meshioplusplus pipeline settings.json
meshioplusplus pipeline settings.json --input other.msh --output out.vtu
meshioplusplus pipeline settings.json --json          # machine-readable report
meshioplusplus pipeline settings.json --quiet
```

A document whose `Input` is a `Pattern`/`Paths`, or whose `Output.Path` carries `{step}`/`{index}`, runs the chain **per step** over a whole transient dataset — see [sequences](sequences.md). The verb routes it automatically; a plain single-file document takes the unchanged path.

- `--input` / `--output` override the two paths in the settings file (the document itself is untouched).
- The report lists each step with its counters (`step 3: Clean (PointsWelded=12, ...)`) plus any warnings; `--json` prints the same as JSON.
- Parsing is strict: an unknown op, an unknown key, or an `Output` option the format cannot honour is an error naming the offender.
- The exit code is nonzero on any error, so the verb composes with `make`/CI.

The verb exists in **both** CLIs. The Python CLI runs the pure-Python engine (and so inherits the per-format Python fallbacks); the native CLI runs the C++ one. See [the settings pipeline](pipeline.md) for the schema and the full op table.

---

## meshioplusplus compress

Compress the data in a mesh file (formats that support compression, e.g. VTU). A `.pcd` file is rewritten in place as `DATA binary_compressed` (LZF) at the file's own coordinate precision; `decompress` turns it back into `DATA binary`, and `ascii`/`binary` rewrite it as those encodings, in both CLIs.

```
meshioplusplus compress [options] INFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--input-format FORMAT` | `-i` | Force input format |

---

## meshioplusplus decompress

Decompress the data in a mesh file.

```
meshioplusplus decompress [options] INFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--input-format FORMAT` | `-i` | Force input format |

---

## meshioplusplus ascii

Convert a mesh file to its ASCII representation (in-place). A CalculiX `.frd` is rewritten in the long ASCII layout; like every in-place verb it keeps only the first increment of a multi-step file.

```
meshioplusplus ascii [options] INFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--input-format FORMAT` | `-i` | Force input format |

---

## meshioplusplus binary

Convert a mesh file to its binary representation (in-place). A CalculiX `.frd` is rewritten in the binary layout `ccx` writes for `*NODE OUTPUT` (`float64` points, `float32` results; see [CalculiX results](./formats/frd.md#binary-output)), keeping only the first increment of a multi-step file.

```
meshioplusplus binary [options] INFILE
```

| Option | Short | Description |
|--------|-------|-------------|
| `--input-format FORMAT` | `-i` | Force input format |

---

## Format names

The `--input-format` and `--output-format` options accept any of the registered format names. The full list is shown by `meshioplusplus convert --help`. Common values:

`abaqus`, `abaqus_fil`, `amrex`, `ansys`, `ansys_rst`, `ansys_rst_cyclic`, `ansysinp`, `avsucd`, `cgns`, `code_aster`, `dolfin-xml`, `elmer`, `exodus`, `febio`, `femap`, `flac3d`, `gmsh`, `gmsh22`, `h5m`, `hmf`, `libmesh`, `lsdyna`, `lsdyna_binout`, `lsdyna_d3plot`, `marc`, `marc_t19`, `mdpa`, `med`, `medit`, `mfem`, `mphbin`, `mphtxt`, `nastran`, `nastran_op2`, `neuroglancer`, `netgen`, `obj`, `off`, `patran`, `pcd`, `permas`, `ply`, `pvd`, `pvtp`, `pvtu`, `radioss`, `radioss_anim`, `radioss_th`, `stl`, `su2`, `svg`, `szplt` (needs TecIO), `tecplot`, `tetgen`, `ugrid`, `vtk`, `vtk42`, `vtk51`, `vtkhdf`, `vtu`, `vtx` (needs ADIOS2), `wkt`, `xdmf`, `xplt`, `xyz`, `z88`

An input with no recognised extension is sniffed by content, a `.mesh` file whose first line names an MFEM mesh is read as `mfem` rather than Medit (v16.5.0), Z88's fixed file names (`z88i1.txt`, `z88structure.txt`, `z88o2.txt`, `z88o3.txt`) are `z88` rather than xyz, as input and as output (v16.7.0), a `.dat` file that opens as an MSC Marc input deck is read as `marc` rather than Tecplot (v16.8.0), a file named `d3plot` is LS-DYNA's state database, `lsdyna_d3plot`, and its numbered members (`d3plot01`...) are refused with the base file's name (v16.9.0), a file named like `crashA001` (a stem, `A` and three or more digits) is an OpenRadioss animation file, `radioss_anim`, whose run is a sequence (`convert 'crashA*' crash.vtkhdf`, v16.11.0), a file named `binout` (or `binout0000`…) is LS-DYNA's `lsdyna_binout` and one named like `crashT01` an OpenRadioss time-history file, `radioss_th` (both v16.12.0, both also found by content; `radioss_th` is also written, from the `radioss_th:*` field data, to an output named like that or given `-o radioss_th`, and `convert 'in_*.vtu' runT01` of a sequence writes one output per step; `nastran_op2` is written too, to a `.op2` file, and `convert 'in_*.vtu' run.op2` of a sequence writes one file with a block per step; `lsdyna_binout` is written to an output named `binout` or given `-o lsdyna_binout`, and a sequence writes one file with an output folder per step; `abaqus_fil` is written to a `.fil` file, and a sequence writes the model once and an increment per step), and a **directory** by the files it holds (v16.2.0): an Elmer mesh directory, an OpenFOAM case or a DOLFINx VTX `.bp` directory (v16.13.0) needs no `-i` (`meshioplusplus convert box box.vtu`). An output is never sniffed: since v16.17.0, resolving a write goes through `resolve_write_format`, a name-and-extension-only function, so a `.dat` output is always `tecplot` (never `marc`, even though a `.dat` input can read as one) and a Marc deck needs `-o marc` explicitly; writing a directory format to an extension-less path needs `-o` the same way (`meshioplusplus convert box.msh box -o elmer`). Naming a read-only format as the output says so directly ("can be read but not written"), rather than failing as an unknown format. The `ascii`, `binary`, `compress` and `decompress` verbs take the format from the extension alone, so they do not accept a directory.

## Selective reads and fast summaries

`info --fast` summarizes a file from its header instead of loading it, and `convert` can narrow what it reads:

```bash
meshioplusplus info --fast big.vtu
meshioplusplus convert --points-only in.vtu out.vtu     # geometry, no data arrays
meshioplusplus convert --arrays u,p in.vtu out.vtu      # only these data arrays
meshioplusplus convert --time-step=-1 run.exo last.vtu  # the last step of a time series
```

`--points-only` keeps connectivity — it narrows data, not topology. `arrays` with an empty list keeps no arrays; omitting the flag keeps every array.

`--time-step=N` picks one step of a multi-step file: `0` (the default) is the first, negative counts from the end. A negative value needs the `--time-step=-1` form, as with the other negative-valued options. Out of range is an error naming the available count, never a silent clamp; `info --fast` prints `Time steps: N [...]` when a file records more than one. Honoured by formats carrying a time series (currently `exodus`); a format whose reader has no time concept refuses rather than quietly returning the first step.

`--drop-ghosts` (both CLIs) removes the ghost cells (halo) of a partitioned `.pvtu`, `.pvtp` or `.pvd` — every cell with a `vtkGhostType` bit set, and the points only they used — so a partition written with `partition --ghost-layers` reads back as the original mesh; every other reader ignores it, and by default ghost cells are kept.

`--heal` (both CLIs) heals a STEP or IGES input before it is read: `ShapeFix_Shape`, then sewing at `--sew-tolerance T` (a length; 0, the default, is 1e-5 of the bounding-box diagonal), and a positive `--sew-tolerance` sews without `--heal` ([STEP reading](formats/step.md#reading)). `convert` and `mesh-cad-surface` take both; on any other input they are refused. `convert --cad-geometry auto|brep|tessellated` (both CLIs) picks a STEP file's B-rep, which needs OpenCASCADE, or [the triangles an AP242 file stores](formats/step.md#ap242-triangles).

`--piece=N` keeps one piece of a partitioned file (VTKHDF partitions or composite blocks, the pieces of a `.pvtu`/`.pvtp`, or one `part` of a `.pvd` step) instead of the merged mesh: `0` is the first, negative counts from the end (`--piece=-1`). Out of range is an error naming the piece count, and a format with no pieces refuses rather than quietly merging. `compress`/`decompress` deliberately do not handle `vtkhdf`: they rewrite in place from one merged read, which would drop every step but the first from a transient file — use `convert` to a new file instead.

`--lenient` (**native CLI only**) downgrades "this reader cannot represent construct X" errors to a warning plus a skip — currently MDPA's `Table`, `Geometries`, `Mesh` and `Constraints` blocks, which nearly every production `.mdpa` carries, and the missing meshio++ marker of an `.svg` or `.tikz` drawing. It is *not* "ignore all errors": a malformed row, a bad node reference or a duplicate node id still fail, because continuing past those returns a mesh that is quietly wrong rather than merely incomplete. The Python CLI has no such flag, deliberately: its MDPA reader is the pure-Python reference, which already accepts every construct the flag covers.

Formats without a header-only path are read in full and `info --fast` says so explicitly (`no header-only path for this format; the file was read in full`) rather than implying a saving that did not happen. See [Selective reads](selective_read.md).

`--points-only`/`--arrays` are rejected alongside `-s`/`-d`, which convert exactly the data arrays that were skipped.

## Compression codecs

```bash
meshioplusplus compress --codec lz4 mesh.vtu
```

`--codec zlib|lz4|zstd` selects the VTK XML block codec for `.vtu`/`.vtp`. zlib is the default; `lz4` stays ParaView-readable, `zstd` is a meshio++ extension that ParaView cannot read. The flag is **rejected** for formats with no block codec rather than silently ignored. See [Compression codecs](codecs.md).

Both CLIs — the Python one and the native `meshioplusplus` binary — accept these identically.

## `view` / `screenshot` — the native viewer

```sh
meshioplusplus view part.msh
meshioplusplus view part.msh --kind surface --color-by material
meshioplusplus screenshot part.msh out.png --size 1600x1200
```

Options: `--input-format/-i`, `--kind {auto,surface,volume,curve,points}`, `--color-by NAME`, `--name NAME`; `view` adds `--backend {auto,polyscope,terminal}` (`auto` is Polyscope when there is one and a display, else the [terminal viewer](#meshioplusplus-tui) when standard input and output are terminals; a [plugin](./c_plugins.md)'s viewer is chosen by its name); `screenshot` adds `--size WIDTHxHEIGHT` and `--transparent`.

These mirror the Python CLI's verbs. The **native binary** gets [Polyscope](https://polyscope.run) in one of two ways: from the release's [plugins](#provider-plugins), which is how the release executables stay free of OpenGL, GLFW and X11, or linked in by a build from source:

```sh
git submodule update --init --recursive     # Polyscope vendors its own submodules
build/configure.sh --cli --with-polyscope --build
```

Without either, `view` says so and points at [`snapshot`](#meshioplusplus-snapshot), which draws in a terminal with no viewer, and `screenshot` draws its PNG with the same software rasterizer, noting that on stderr. Polygons and polyhedra of mixed sizes reach a plugin's viewer as triangles and tetrahedra.

## `generate`

```bash
meshioplusplus generate box block.vtu --dims 8,8,8 --cell-type tetra --order 2
meshioplusplus generate uv-sphere ball.vtu --radius 2 --nu 32 --nv 16 --cell-type quad
meshioplusplus generate reference-cells cells.vtu --types tetra,hexahedron20,polyhedron
```

Build a mesh from parameters, in both CLIs. `SHAPE` is `rectangle`, `box`, `disk`, `uv-sphere`, `icosa-sphere`, `cylinder`, `reference-triangle`, `ngon`, `annulus`, `lshape`, `plate-with-hole`, `honeycomb`, `reference-cells`, `line`, `circle`, `helix`, `sphere-points`, `box-points`, `tetra-sphere`, `octa-sphere`, `cube-sphere`, `geo-sphere`, `torus`, `moebius`, `tube`, `cone`, `capsule`, `box-surface`, `platonic`, `ball`, `spherical-shell`, `pipe`, `fichera` or `solid-torus`, and `OUTFILE` is written in the format its extension names (`-o/--output-format` overrides it). Vector flags take comma-separated values, and negatives need the `=` form (`--origin=-1,-1,0`).

| flag | shapes | meaning |
|---|---|---|
| `--dims nx,ny[,nz]` | `rectangle`, `box`, `honeycomb`, `box-surface` | cell counts |
| `--size lx,ly[,lz]` / `--size L` | `rectangle`, `box`, `reference-triangle`, `box-points`, `box-surface` / `lshape`, `plate-with-hole`, `fichera` | side lengths / one side |
| `--origin x,y[,z]` | `rectangle`, `box`, `reference-triangle`, `honeycomb` | lo corner |
| `--center x,y,z` | the round shapes, `ngon`, `annulus`, `lshape`, `plate-with-hole` | centre |
| `--radius R` / `--height H` | round shapes, `ngon`, `plate-with-hole` (the hole) / `cylinder` | radius and height |
| `--inner-radius R --outer-radius R --ntheta N --nr N --angle A` | `annulus` | radii, cells around and across, opening angle in radians (a sector keeps its seam pair) |
| `--n N` / `--nu N --nv N` / `--subdivisions N` / `--nxy N --nz N` | `disk`, `reference-triangle`, `lshape` / `uv-sphere` / `icosa-sphere` / `cylinder` | the counts of each shape |
| `--sides N --rings N` / `--nt N --nr N` / `--edge L` | `ngon` / `plate-with-hole` / `honeycomb` | the counts and the hexagon edge |
| `--start x,y,z --end x,y,z` | `line` | the two end points |
| `--pitch P --turns T` | `helix` | rise per turn and number of turns |
| `--seed S` | `box-points` | the splitmix64 seed |
| `--major-radius R --minor-radius r` | `torus`, `solid-torus` | the centre circle and the tube |
| `--width W --num-twists K` | `moebius` | the band's width and half-twists |
| `--ncap N` | `capsule` | rings on each cap |
| `--ratio Q` | `spherical-shell`, `pipe` | each wall layer's thickness over the one inside it |
| `--name N` | `platonic` | `tetrahedron`, `cube`, `octahedron`, `dodecahedron` or `icosahedron` |
| `--cell-type T` | the shapes that build more than one cell type | `quad`, `triangle`, `hexahedron`, `tetra` or `wedge`, as the shape allows |
| `--split S` | `rectangle` | `zigzag`, `up`, `down` or `center` triangle layout |
| `--order 2` / `--order 3..10` / `--complete` | all but `reference-cells`, `honeycomb`, `platonic` and the point clouds | quadratic cells with mid-edge nodes on the exact geometry / the `VTK_LAGRANGE_*` family / with order 2, `quad9`, `hexahedron27` and `wedge18` |
| `--max-cells N` | all but `reference-cells` | refuse above this many cells (default 20 000 000, 0 lifts it) |
| `--types a,b` / `--pairs` | `reference-cells` | the cell types (all by default) / two cells sharing a facet |

The summary lists the points, each cell block and each side region; `--quiet` suppresses it. See [`doc/primitives.md`](primitives.md).

## `voxelize`

```bash
meshioplusplus voxelize bunny.stl shell.vtu --resolution 64,64,64 --fill surface
meshioplusplus voxelize bunny.stl solid.vtu --cell-size 0.5 --fill inside
```

| flag | meaning |
|---|---|
| `--resolution nx,ny,nz` | cell counts; give exactly one of this and `--cell-size` (`nx,ny` selects 2-D pixels) |
| `--cell-size S` | cubic cell size |
| `--plane auto\|xy\|xz\|yz` | the plane of a 2-D skin; `auto` takes the axis of zero extent |
| `--bounds=xlo,...,zhi` | explicit bounds; the mesh's own by default (negatives need the `=` form) |
| `--padding` / `--padding-relative` | grow the box on every side |
| `--fill all\|surface\|inside` | which cells to keep |
| `--sign pseudonormal\|winding-number` | how `--fill=inside` decides what is inside |
| `--attach-occupancy` | attach the `voxel:occupancy` array |
| `--max-cells N` | refuse above this many cells (default ~256³) |

See [`doc/voxelize.md`](voxelize.md) and [`doc/sdf.md`](sdf.md).

## `octree`

```bash
meshioplusplus octree bunny.stl tree.vtu --max-level 6
meshioplusplus octree bunny.stl solid.vtu --max-level 6 --fill inside --balance full
meshioplusplus octree circle.vtu quadtree.vtu --max-level 7 --fill inside
```

| flag | meaning |
|---|---|
| `--root-cells nx,ny,nz` | root cells per axis (default one) |
| `--min-level N` / `--max-level N` | split every leaf down to `N` / never beyond `N` (at most 20) |
| `--bounds=xlo,...,zhi` | explicit bounds; the skin's own by default (negatives need the `=` form) |
| `--padding` / `--padding-relative` | grow the box on every side |
| `--dimension 0\|2\|3` | 2 for a planar skin (quadtree), 3 for a surface, 0 to decide from the cells |
| `--sample-distance D` | refine further within `D` of the skin |
| `--balance none\|face\|full` | 2:1 neighbour balance |
| `--fill all\|surface\|inside` | which leaves to keep |
| `--sign pseudonormal\|winding-number` | how `--fill=inside` decides what is inside (3-D) |
| `--attach-distance` | attach the signed distance at leaf centres as `sdf:distance` |
| `--even-odd` | 2-D: even-odd rule instead of the winding number |
| `--transition hanging\|polyhedra\|templates` | output where a fine leaf meets a coarse one (the last two are conforming) |
| `--snap` | move the outer nodes onto the skin without inverting a leaf (needs `--fill surface\|inside`) |
| `--surface-level N` | split cut leaves down to `N` only; the criteria below refine further |
| `--curvature-threshold K` / `--feature-angle D` | refine to `--max-level` where \|mean curvature\| exceeds `K` / along edges sharper than `D` degrees |
| `--size-array NAME` | `point_data` array of target edge lengths on the skin |
| `--plane auto\|xy\|xz\|yz` | plane of a 2-D skin |
| `--max-cells N` | refuse above this many leaves |

See [`doc/octree.md`](octree.md).

## `octree-mesh`

```bash
meshioplusplus octree-mesh part.stl part.vtu --min-size 0.01 --max-size 0.2
meshioplusplus octree-mesh part.stl cells.vtu --output castellated --fill cover --json
meshioplusplus octree-mesh part.stl hexes.vtu --output hex --surface-size 0.05
```

| flag | meaning |
|---|---|
| `--output castellated\|tet\|hex` | castellated hexahedra with surrogate-boundary tags, conforming tetrahedra (default) or all-hexahedra |
| `--min-size H` / `--max-size H` | smallest / largest leaf edge (0: `max-size / 32` / an eighth of the skin's diagonal) |
| `--max-level N` | cap on the finest level (at most 19) |
| `--bounds=xlo,...,zhi` / `--padding` / `--padding-relative` | the box to mesh (negatives need the `=` form) |
| `--curvature-angle D` | degrees a leaf edge may subtend on the skin (0: off) |
| `--feature-angle D` / `--corner-angle D` / `--feature-size H` | sharp features: edges sharper than `D`, corners turning by more than `D`, the size along them |
| `--gap-cells N` / `--gap-outside` | leaves across the local thickness (0: off), also between parts |
| `--size-array NAME` / `--surface-region NAME` | target sizes from a `point_data` array / mesh only this region's skin |
| `--grading-layers N` | rings of leaves around the skin at its level |
| `--skin-grading graded\|uniform` / `--surface-size H` | let the size vary along the skin, or keep it at one level; `H` is also the hexahedral output's cell size |
| `--winding-threshold W` / `--winding-beta B` | inside where the winding number exceeds `W`; its accuracy (0: exact) |
| `--conformity stuffing\|cleaving`, `--alpha-long`, `--alpha-short` | how tetrahedra conform to the skin; `cleaving` gives one material per nested shell, for the tetrahedral and the hexahedral output |
| `--no-preserve-features`, `--fit-iterations N`, `--no-dihedral-floor-guard` | feature snapping and optimisation |
| `--fill all\|inside\|cover` | castellated output: every leaf, the inside ones, or inside and cut |
| `--keep-outside`, `--no-distance`, `--attach-quality` | also mesh the outside; skip `sdf:*`; attach `quality:*` |
| `--no-pillow`, `--hex-grading uniform\|graded`, `--untangle-iterations N`, `--hex-retries N`, `--hex-balance strong\|weak` | hexahedral output |
| `--no-volume-fix`, `--zero-volume-factor X`, `--cap-flatness X`, `--crossing-margin X`, `--crossing-gap X` | tetrahedral output: skip the [volume fix](octree_mesh.md#the-tetrahedral-output), or set what counts as degenerate, a flat cap, and crossing sliver edges |
| `--max-cells N` / `--max-tets N` | refuse above this many leaves / output cells |
| `--json` | the report as JSON (without the timings, which vary from run to run) |

See [`doc/octree_mesh.md`](octree_mesh.md).

## `mesh-cad-surface`

Triangulate a CAD model's faces into one conforming surface mesh at a target edge size, with no CAD kernel (see [mesh generation from CAD](mesh_cad.md)). The input is anything that reads with a B-rep side channel: Kratos CAD JSON, or STEP and IGES where OpenCASCADE is linked.

```bash
meshioplusplus mesh-cad-surface part.cad.json part.vtu --size 0.1
meshioplusplus mesh-cad-surface part.step part.msh -o gmsh --size 2 --deflection 0.01 --strict --json
meshioplusplus mesh-cad-surface part.cad.json part.vtu --size 0.1 --min-angle 25 --smooth 3
meshioplusplus mesh-cad-surface part.cad.json part.msh -o gmsh --size 0.2 --order 2
meshioplusplus mesh-cad-surface part.step part.vtu --size 2 --curvature-deviation 0.01 --cells-across-gaps 2 --min-angle 25
meshioplusplus mesh-cad-surface sphere.cad.json sphere.vtu --size 0.2 --min-angle 25 --pole-rings 2
meshioplusplus mesh-cad-surface part.step part.vtu --size 2 --face-sizes 3=0.5 --edge-sizes 12=0.2 --background sizes.vtu --metric varying --virtual-edges --min-angle 25 --json
meshioplusplus mesh-cad-surface part.step part.vtu --size 2 --min-angle 25 --reparam-condition-number 4 --json
```

| flag | meaning |
|---|---|
| `-i/--input-format`, `-o/--output-format` | explicit formats |
| `-s/--size H` | the target edge length (required, > 0) |
| `--deflection D` | the largest distance of a boundary segment from its edge (0: off) |
| `--min-points-per-edge N` | at least this many points inside every edge |
| `--tolerance T` | geometric tolerance (0: `1e-7` of the control nets' diagonal) |
| `--no-face-ids` / `--no-edges` | no `cad:face` data and `face:<k>` regions / no `line` block of the edges |
| `--no-match` | do not pair the trims no edge references |
| `--strict` | fail (exit 1) when any face cannot be meshed, instead of reporting it |
| `--max-points N` | the most points in the result (default 50000000) |
| `--min-angle DEG` | refine every face until its triangles' smallest angles on the surface reach `DEG` (under 60; 0, the default, is off) |
| `--smooth N` / `--smooth-method laplacian\|odt` | passes of guarded smoothing (default 0) and how a point moves |
| `--order 1\|2\|3` | 1 (the default) linear triangles; 2 or 3 curved `triangle6`/`triangle10` with `line3`/`line4` edges, every node on the surface and the edges; an element whose Jacobian is not positive everywhere is written straight-sided and counted |
| `--curvature-deviation D` | size curved regions so a triangle sits at most `D` from the surface (0, the default, is off) |
| `--cells-across-gaps N` | at least `N` elements across a thin wall or a gap (0, the default, is off) |
| `--grading G` | how fast the size may grow, a ratio above 1 (0, the default, is 1.5 when a size source is on) |
| `--pole-rings M` | `M` rings of points (0 to 8) around each pole, so its triangles are graded (0, the default, is the fan) |
| `--face-sizes K=H,…` / `--edge-sizes K=H,…` | sizes given per face / per edge (0-based `BrepFace` / `BrepEdge` indices); they only refine below `--size`, and the report's faces list the edges that limit them (`limited_by_edges`) |
| `--background PATH` / `--background-array NAME` | a mesh whose point data `NAME` (default `size`) is the size at its points |
| `--metric mean\|varying` | `mean` (the default), one affine map per face, or `varying`, the surface's own metric |
| `--virtual-edges` | suppress the corners between slivers of edges and their neighbours (order 1 only); the chains are reported as `virtual_edges` |
| `--reparam-condition-number K` | mesh a face whose parameters stretch the surface more than `K` (above 1) in a flattening of its coarse mesh instead (any order; 0, the default, is off); reported as `reparametrised` |
| `--no-virtual-faces` | do not mesh a sliver face, narrower than the size, with the neighbour it meets tangentially (on by default since v19.0.0, at any order; `--virtual-faces` is still accepted); reported as `merged_faces` |
| `--no-model-tolerances` | do not accept (on by default since v19.0.0; `--model-tolerances` is still accepted) the gaps each edge's own declared tolerance or vertex's own declared tolerance allows (a STEP or IGES read declares OpenCASCADE's; a Kratos file's `tolerances.model_tolerance` is their floor and pairs the trims no edge names); reported as `tolerance_uses` |
| `--lop-corners` | lop acute corners ([Pav and Walkington 2005](./references.md#pav-and-walkington-2005)) in place of concentric shells, and state the angle bound they prove on a planar face; reported as `lopped_corners` |
| `--metric-background PATH` / `--metric-array NAME` / `--metric-error E` | a mesh whose 9-component point data `NAME` is a field's Hessian (`hessian` writes `<array>:hessian`), or whose 1-component one is the field itself (its Hessian then taken), and the interpolation error `E` (> 0) to reach: the anisotropic metric `R \|Λ\| Rᵀ / (8 E)` sizes and stretches the triangles at any order; reported as `min_metric_angle`, the least corner angle in the metric |
| `--untangle` | at order 2 or 3, move the high-order nodes of folded elements on the surface to make them valid before any is straightened ([Toulorge et al. 2013](./references.md#toulorge-et-al-2013)), then slide the nodes on CAD edges along their edges (quads' nodes too); reported as `num_untangled` |
| `--quads none\|dominant\|all` | `dominant` recombines triangle pairs into quads by quality ([Borouchaki and Frey 1998](./references.md#borouchaki-and-frey-1998)), `all` splits a mesh at twice the size into quads only and takes no `--virtual-edges`; with `--order 2` or `3` either writes curved `quad9` or `quad16` cells; reported as `num_quads`, `num_leftover_triangles` and `min_quad_scaled_jacobian` |
| `--quad-pairs matching\|greedy` | how triangles pair into quads: `matching` (the default) a maximum-weight matching per face ([Remacle et al. 2012](./references.md#remacle-et-al-2012)), `greedy` the best pairs first |
| `--heal` / `--sew-tolerance T` | a STEP or IGES input healed before it is read (`ShapeFix_Shape`, then sewing at `T`, 0 automatic; see [STEP reading](formats/step.md#reading)) |
| `--json` / `-q/--quiet` | the report as JSON / no summary |

A face that cannot be meshed is left out and named in the summary with its reason; the exit code is 0 unless `--strict` is given. With `--min-angle`, the summary also names each corner under 60 degrees and each pole that keeps triangles below the bound.

## `project-to-cad`

Move a mesh's points back onto the CAD model it was made from, by the `cad:face` and `cad:edge` cell data `mesh-cad-surface` writes (see [project to CAD](/project_to_cad)). Both CLIs.

```
meshioplusplus project-to-cad INFILE MODEL OUTFILE [options]
```

| Option | Description |
|--------|-------------|
| `--face-array NAME` / `--edge-array NAME` | the cell data naming each cell's face and each line's edge (`cad:face`, `cad:edge`) |
| `--max-distance D` | leave a point farther than `D` from where it would go (0, the default, is no limit) |
| `--trim-samples N` | samples per knot span when testing a face's trims (16) |
| `--json` / `-q/--quiet` | the report as JSON / no summary |
| `-i/--input-format` / `-o/--output-format` | force the mesh's input / the output format |

```sh
meshioplusplus mesh-cad-surface part.cad.json skin.vtu --size 0.1
meshioplusplus smooth skin.vtu smoothed.vtu --iterations 10 --method laplacian
meshioplusplus project-to-cad smoothed.vtu part.cad.json back.vtu --json
```

## `boundary-layer`

Grow prismatic layers from a triangle and quad surface along its normals (see [boundary layers](/boundary_layer)). Both CLIs.

```
meshioplusplus boundary-layer INFILE OUTFILE --first-height H [options]
```

| Option | Description |
|--------|-------------|
| `--first-height H` | the first layer's thickness (required) |
| `--num-layers N` | how many layers (3) |
| `--growth G` | each layer's thickness over the one before (1.2) |
| `--reverse` | grow against the faces' normals |
| `--collision-fraction F` | the share of the distance to the surface a point's ray hits that its layers may take (0.45) |
| `--smooth N` | passes smoothing that share over neighbours (5) |
| `--max-shrink N` | halvings of a point's layers before they collapse (6) |
| `--collapse points\|layers` | how a point whose cells fold gives way: its layers halved and then collapsed (`points`, the default) or its top layer dropped, so it grows fewer layers (`layers`) |
| `--normal-smooth N` | Laplacian passes over the growth directions (0) |
| `--no-front-check` | skip testing the last layer's faces against each other and the surface |
| `--json` / `-q/--quiet` | the report as JSON / no summary |
| `-i/--input-format` / `-o/--output-format` | force the input / output format |

The summary and the JSON report count, besides the cells, the points shrunk and collapsed, `num_fewer_layers` (with `--collapse layers`) and `num_front_crossings`.

```sh
meshioplusplus boundary-layer skin.vtu layers.vtu --first-height 1e-3 --num-layers 8 --growth 1.25
meshioplusplus boundary-layer skin.vtu layers.vtu --first-height 1e-3 --collapse layers --normal-smooth 5
```

## `extrude`

Sweep a surface's triangles and quads into wedges and hexahedra (or, with no 2-D cells, its lines into quads) along a vector, in layers (see [sweeps](/extrude)). Both CLIs.

```
meshioplusplus extrude INFILE OUTFILE [options]
```

| Option | Description |
|--------|-------------|
| `--direction=x,y,z` | the whole displacement of the last level (`0,0,1`; negatives need the `=` form) |
| `--num-layers N` | how many layers (1) |
| `--ratio R` | each layer's thickness over the one below's (1, uniform) |
| `--offsets a,b,...` | explicit level fractions, increasing and ending at 1 (not with `--ratio`) |
| `--record-layers` | attach the Int32 `extrude:layer` cell data |
| `--max-cells N` | refuse more profile cells times layers (20000000) |
| `--json` / `-q/--quiet` | the report as JSON / no summary |
| `-i/--input-format` / `-o/--output-format` | force the input / output format |

## `revolve`

Sweep a surface (or a curve) around an axis; points on the axis stay put and the cells around them collapse (see [sweeps](/extrude#revolve)). Both CLIs.

```
meshioplusplus revolve INFILE OUTFILE [options]
```

| Option | Description |
|--------|-------------|
| `--axis=x,y,z` | the axis direction (`0,1,0`) |
| `--axis-point=x,y,z` | a point of the axis (`0,0,0`) |
| `--angle DEG` | degrees, right-hand rule about the axis (360, a full turn) |
| `--num-layers N` | steps of the turn (16; at least 3 for a full turn) |
| `--tolerance T` | on the axis: a fraction of the bounding-box diagonal (1e-9) |
| `--record-layers` | attach the Int32 `revolve:layer` cell data |
| `--max-cells N` | refuse more profile cells times layers (20000000) |
| `--json` / `-q/--quiet` | the report as JSON / no summary |
| `-i/--input-format` / `-o/--output-format` | force the input / output format |

## `mirror`

Reflect a mesh across a plane with every cell right side out (see [mirror](/mirror)). Both CLIs.

```
meshioplusplus mirror INFILE OUTFILE [options]
```

| Option | Description |
|--------|-------------|
| `--origin=x,y,z` | a point of the plane (`0,0,0`) |
| `--normal=x,y,z` | the plane's normal (`1,0,0`) |
| `--plane auto` | the mesh's own symmetry plane (`symmetry-plane`); `--origin` and `--normal` are ignored |
| `--keep-original` | write the input followed by its image |
| `--no-weld` | with `--keep-original`, duplicate the points on the plane rather than share them |
| `--tolerance T` | on the plane: a fraction of the bounding-box diagonal (1e-9) |
| `--reflect-data` | reflect float vector and tensor data on the reflected copies |
| `--json` / `-q/--quiet` | the report as JSON / no summary |
| `-i/--input-format` / `-o/--output-format` | force the input / output format |

```sh
meshioplusplus extrude profile.vtu slab.vtu --direction=0,0,-0.5 --num-layers 6 --ratio 1.2
meshioplusplus revolve section.vtu body.vtu --angle 90 --num-layers 8
meshioplusplus mirror half.vtu whole.vtu --normal=1,0,0 --keep-original
```

## `check-curved-jacobian`

Bound the Jacobian determinant of every cell of orders 1 to 4 by its Bernstein coefficients, splitting the cell until its sign is proved, and attach the cell data `curved:bound`, `curved:sampled`, `curved:scaled` and `curved:status` (see [curved cells](/untangle_curved)). Both CLIs.

```
meshioplusplus check-curved-jacobian INFILE OUTFILE [options]
```

| Option | Description |
|--------|-------------|
| `--no-attach` | do not attach the four `curved:*` arrays |
| `--tighten` | close the gap between the two bounds of valid cells to a hundredth, instead of stopping at the proof |
| `--max-parts N` | parts a cell may be split into before it is left undecided (4096) |
| `--json` / `-q/--quiet` | the report as JSON / no summary |
| `-i/--input-format` / `-o/--output-format` | force the input / output format |

```sh
meshioplusplus check-curved-jacobian part_p2.vtu checked.vtu --tighten --json
```

## `untangle-curved`

Move the nodes on the edges and faces and inside curved cells, then the inner corners, by a moving log barrier until every cell's Jacobian determinant is proved positive (see [curved cells](/untangle_curved)). Both CLIs.

```
meshioplusplus untangle-curved INFILE OUTFILE [options]
```

| Option | Description |
|--------|-------------|
| `--no-fix-boundary` | move the points on the mesh's boundary too |
| `--frozen NAME` | point data whose nonzero entries keep their point |
| `--no-move-corners` | never move a corner |
| `--target X` | the least Bernstein coefficient to reach, as a part of the straight cell's determinant; in [0, 1) (0.1) |
| `--max-iterations N` | sweeps at most for each of the two rounds (100) |
| `--rings N` | rings of cells around one short of the target whose nodes move (1) |
| `--json` / `-q/--quiet` | the report as JSON / no summary |
| `-i/--input-format` / `-o/--output-format` | force the input / output format |

```sh
meshioplusplus untangle-curved part_p2.vtu valid.vtu --target 0.2
```

## `sweep-path`

Carry a profile of triangles and quads (or of lines) along a rail in frames that do not twist, into wedges and hexahedra (or quads) (see [sweeping along a rail](/sweep_path)). Both CLIs.

```
meshioplusplus sweep-path INFILE OUTFILE [options]
```

| Option | Description |
|--------|-------------|
| `--rail FILE` | a mesh with one chain of lines (this or `--points`) |
| `--points "x,y,z;..."` | the rail's points (use the `=` form when the first is negative) |
| `--smooth-rail` | run the cubic spline through the rail's points instead of the polyline |
| `--subdivisions N` | levels added inside every rail segment (0) |
| `--scale-start X` | the profile's scale at the rail's start (1) |
| `--scale-end X` | the profile's scale at the rail's end (1) |
| `--twist X` | the profile's turn about the rail from start to end, in degrees (0) |
| `--closed` | join the rail's end to its start |
| `--no-cap-ends` | leave the ends of a swept closed loop of lines open |
| `--up=x,y,z` | the direction the profile's x axis starts out nearest to; zero picks an axis (0,0,0) |
| `--in-place` | the profile already stands at the rail's first point |
| `--allow-folded` | return folded cells, counted, instead of refusing them |
| `--record-layers` | attach `sweep_path:layer` cell data |
| `--max-cells N` | refuse more profile cells times layers; 0 or less has no limit (20000000) |
| `--json` / `-q/--quiet` | the report as JSON / no summary |
| `-i/--input-format` / `-o/--output-format` | force the input / output format |

```sh
meshioplusplus sweep-path profile.vtu pipe.vtu --rail axis.vtk --smooth-rail
meshioplusplus sweep-path profile.vtu bend.vtu --points '0,0,0;0,0,1;0,1,2' --subdivisions 4
```

## `loft`

Join two or more sections of the same connectivity, node by node, into wedges and hexahedra (or quads from curves) (see [sweeping along a rail](/sweep_path)). Both CLIs.

```
meshioplusplus loft IN1 IN2 [IN3 ...] OUTFILE [options]
```

| Option | Description |
|--------|-------------|
| `--subdivisions-per-span N` | layers between two consecutive sections (4) |
| `--interpolation NAME` | the curve through each node's places: "linear", "catmull-rom" or "bspline" (catmull-rom) |
| `--closed` | join the last section to the first |
| `--no-cap-ends` | leave the ends of a swept closed loop of lines open |
| `--allow-folded` | return folded cells, counted, instead of refusing them |
| `--record-layers` | attach `loft:layer` cell data |
| `--max-cells N` | refuse more section cells times layers; 0 or less has no limit (20000000) |
| `--json` / `-q/--quiet` | the report as JSON / no summary |
| `-i/--input-format` / `-o/--output-format` | force the input / output format |

```sh
meshioplusplus loft root.vtu mid.vtu tip.vtu blade.vtu --subdivisions-per-span 8
```

## `sweep-hex`

Sweep the cells of the source cap to the target cap inside a skin whose wall is layers of quads (see [swept hexahedra](/sweep_hex)). Both CLIs.

```
meshioplusplus sweep-hex INFILE OUTFILE [options]
```

| Option | Description |
|--------|-------------|
| `--source NAME` | the cell region of the source cap (source) |
| `--target NAME` | the cell region of the target cap; empty when the target is open (target) |
| `--wall NAME` | the cell region of the wall; empty takes every other surface cell (none) |
| `--copy-target` | put the source's cells on the target even where its own match |
| `--no-untangle` | leave the inner points where they were placed |
| `--record-layers` | attach `sweep_hex:layer` cell data |
| `--max-cells N` | refuse more cells than this; 0 or less has no limit (20000000) |
| `--json` / `-q/--quiet` | the report as JSON / no summary |
| `-i/--input-format` / `-o/--output-format` | force the input / output format |

```sh
meshioplusplus sweep-hex skin.inp solid.vtu --source inlet --target outlet
```

## `tile`

Write a surface, or the skin of a volume, as an OGC 3D Tiles 1.1 directory: a level-of-detail pyramid of `.glb` files and a `tileset.json`, for viewers that stream (see [3D Tiles](/tile)). Both CLIs.

```
meshioplusplus tile INFILE OUTDIR [options]
```

| Option | Description |
|--------|-------------|
| `--max-triangles N` | no tile holds more triangles, where the decimation can reach it (65536) |
| `--max-depth N` | the octree is not split beyond this level (20) |
| `--feature-angle DEG` | edges sharper than this are creases (30) |
| `--scale S` | source unit to metres; `0.001` for a model in millimetres (1) |
| `--up-axis z\|y\|x` | the source axis that points up (z) |
| `--array NAME` | point or cell data to export; repeatable (all) |
| `--no-fields` | leave out the data and the regions |
| `--no-normals` | leave out the vertex normals |
| `--compression meshopt` | compress the tiles without loss, in a build with meshoptimizer |
| `--overwrite` | replace an earlier tileset in the directory, and nothing else |
| `--json` | the report as JSON |
| `-i/--input-format` | force the input format |

```sh
meshioplusplus tile terrain.ply terrain_tiles/ --max-triangles 32768 --array "height (m)"
```

## `clean-quads`

Remove doublets and flat boundary corners and lower the irregular points of a quad surface by local moves, with creases, borders and regions held (see [quad clean-up](/clean_quads)). Both CLIs.

```
meshioplusplus clean-quads INFILE OUTFILE [options]
```

| Option | Description |
|--------|-------------|
| `--no-doublets` | keep doublets |
| `--no-flat-corners` | keep quads with a flat boundary corner |
| `--no-valence` | no collapse, opening or swap |
| `--feature-angle X` | the dihedral angle, in degrees, above which an edge is a crease (30) |
| `--flat-corner-angle X` | a boundary corner of at least this many degrees is flat (165) |
| `--min-quality X` | the least corner scaled Jacobian a move may leave, or the worst there before; in [0, 1) (0.2) |
| `--max-iterations N` | passes at most (20) |
| `--json` / `-q/--quiet` | the report as JSON / no summary |
| `-i/--input-format` / `-o/--output-format` | force the input / output format |

```sh
meshioplusplus clean-quads quads.vtu cleaned.vtu --feature-angle 40
```

## `pillow-hex`

Double the points of the skin of a set of hexahedra, shrink the set away from it and fill the gap with one hexahedron per face, then optimise around the sheet (see [pillowing](/pillow_hex)). Both CLIs.

```
meshioplusplus pillow-hex INFILE OUTFILE [options]
```

| Option | Description |
|--------|-------------|
| `--region NAME` | a cell or side region to pillow; empty for the whole skin (none) |
| `--thickness X` | the sheet's thickness over the shortest edge at a point; in (0, 0.5) (0.3) |
| `--iterations N` | rounds of optimisation; 0 leaves the points where they were put (3) |
| `--rings N` | edges from the sheet the optimisation reaches (4) |
| `--no-hold-interfaces` | move the points between cell regions and blocks too |
| `--record-layer` | attach `pillow:layer` cell data |
| `--json` / `-q/--quiet` | the report as JSON / no summary |
| `-i/--input-format` / `-o/--output-format` | force the input / output format |

```sh
meshioplusplus pillow-hex hexes.vtu mended.vtu --region wall
```

## `remesh-quads`

Remesh a triangle surface into field-aligned quads through an installed QuadriFlow or Instant Meshes, run as a separate process (see [remesh_quads](/remesh_quads)). Both CLIs; no remesher installed fails naming the programs, and `meshioplusplus --version` lists the ones found. Lines and vertices in the input are skipped; any other cell type is refused by name.

```
meshioplusplus remesh-quads INFILE OUTFILE [options]
```

| Option | Description |
|--------|-------------|
| `-f/--faces N` | the number of faces asked for (0: half the triangles) |
| `--backend NAME` | `auto` (QuadriFlow, else Instant Meshes), `quadriflow` or `instant_meshes` |
| `--sharp` | align with and keep the sharp edges |
| `--no-boundary` | do not keep the boundary of an open surface |
| `--adaptive` | let the face size follow the curvature (QuadriFlow) |
| `--dominant` | allow triangles where quads fit badly (Instant Meshes) |
| `--seed S` | the program's random seed (0) |
| `--max-cells N` | refuse a target or result of more faces (50000000) |
| `--json` / `-q/--quiet` | the report as JSON / no summary |
| `-i/--input-format` / `-o/--output-format` | force the input / output format |

The summary gives the quads, triangles and points, the least and mean scaled Jacobian, the distance to the input and the remesher; the JSON report has `num_quads`, `num_triangles`, `num_points`, `min_scaled_jacobian`, `mean_scaled_jacobian`, `hausdorff_to_surface`, `backend` and `warnings`.

```sh
meshioplusplus mesh-cad-surface sphere.cad.json skin.stl --size 0.1 --no-edges
meshioplusplus remesh-quads skin.stl quads.vtu --json
```

## `cut`

Cut a mesh by level sets through CutCells and write the part a selection picks (see [level-set cutting](/cut)). Both CLIs; a build without CutCells fails naming `MESHIOPLUSPLUS_WITH_CUTCELLS`.

```
meshioplusplus cut INFILE OUTFILE [options]
```

| Option | Description |
|--------|-------------|
| `-l/--level-set NAME` | a scalar `point_data` array that is a level set (repeatable) |
| `--plane OX,OY,OZ,NX,NY,NZ` | a plane level set, named `plane0`, `plane1`, ... (repeatable) |
| `-s/--selection EXPR` | the part: `phi < 0`, `phi = 0` (the interface), `a < 0 and b > 0`, ... (default `<first> < 0`) |
| `--cut-only` | only the pieces of the cut cells, not the whole cells inside |
| `--backend B` | `auto`, `lut` (straight pieces) or `quadrays` (curved pieces) |
| `--degree K` | quadrays: the pieces' Lagrange degree (2) |
| `--triangulate` | lut: split the pieces into simplices |
| `--no-parent-ids` | do not write `cut:parent_cell` |
| `--json` | print the report as JSON |

## `cut-quadrature`

Quadrature rules on the same part, written as a point cloud with `quadrature:weight`, `quadrature:reference`, `quadrature:rule` and `quadrature:parent_cell` point data: the options of `cut`, and `--order K` (2), the polynomial degree the rules integrate exactly.

```
meshioplusplus cut-quadrature INFILE OUTFILE --plane 0.3,0,0,1,0,0 --selection "plane0 = 0" --order 3
```

## `tetrahedralize`

Fill a closed, manifold, consistently oriented triangle surface with tetrahedra, its triangles and points kept exactly through Netgen, kept without Netgen by the built-in `native` backend, or its boundary fitted through the octree backend (see [tetrahedralize](/tetrahedralize)). Each shell bounds a region, so a box inside a box gives two. Both CLIs; `--backend auto` takes Netgen when the build has it (`-DMESHIOPLUSPLUS_WITH_NETGEN=ON`) and `octree` otherwise, and `--backend netgen` without it fails naming the flag. Lines and vertices in the input are skipped; quads, polygons and an open, non-manifold or misoriented surface are refused by name.

```
meshioplusplus tetrahedralize INFILE OUTFILE [options]
```

| Option | Description |
|--------|-------------|
| `--max-size H` | the largest edge asked of the tetrahedra (0: none, the surface's triangles size the inside) |
| `--max-volume V` | the largest volume asked of a tetrahedron (0: none) |
| `--grading G` | how fast the size grows away from the surface, in [0, 1] (0.3) |
| `--optimize-steps N` | passes of the backend's volume optimisation, 0 to 100 (3) |
| `--max-cells N` | refuse a result of more tetrahedra (50000000) |
| `--face-array NAME` | the cell data naming each triangle's CAD face, carried to the triangles (`cad:face`) |
| `--backend NAME` | the backend: `auto` (Netgen when built in, else `octree`), `netgen`, `octree`, `native`, or `tetgen` / `gmsh`, the installed programs run as separate processes with the surface kept (`meshioplusplus --version` lists the names this install takes) |
| `--post-optimize` | `optimize_volume` on each region afterwards, the boundary and the points kept |
| `--strict-boundary` | fail when the native backend had to add points on the surface, rather than report it |
| `--resolve-intersections` | mend a surface that crosses itself first, rather than refuse it |
| `--json` / `-q/--quiet` | the report as JSON / no summary |
| `-i/--input-format` / `-o/--output-format` | force the input / output format |

The summary gives the tetrahedra, regions and new points, the dihedral angle range, the volume, the backend and whether the boundary is preserved; the JSON report has `num_tetrahedra`, `num_points`, `num_new_points`, `num_regions`, `num_boundary_triangles`, `boundary_preserved`, `hausdorff_to_surface`, `min_dihedral_deg`, `max_dihedral_deg`, `volume`, `backend`, `num_boundary_points_added`, `boundary_subdivided`, `surface_changed`, `num_intersections_resolved`, `surface_deviation`, `num_flat_tetrahedra`, `num_forced_flat_tetrahedra` and `warnings`.

```sh
meshioplusplus mesh-cad-surface part.cad.json skin.vtu --size 0.1
meshioplusplus tetrahedralize skin.vtu volume.vtu --max-size 0.1 --json
```

## `grid-sample`, `grid-scatter`, `grid-resample`, `grid-spectrum`

*(Python only — no native equivalent.)* The mesh-to-grid data path a convolutional or superresolution model needs.

```bash
meshioplusplus grid-sample   case.vtu grid.vti --resolution 64,64,64
meshioplusplus grid-resample grid.vti fine.vti --factor 2
meshioplusplus grid-scatter  fine.vti case.vtu predicted.vtu
meshioplusplus grid-spectrum grid.vti --field T --json
```

Write grids as **`.vti`**: it stores the lattice as origin/spacing/extent and regenerates the points arithmetically, so the grid is recovered exactly on the way back in. A grid written to `.vtu` is a lossy round trip for this purpose and reading one back as a grid fails by name.

| flag | verb | meaning |
|---|---|---|
| `--resolution nx,ny,nz` / `--cell-size S` | sample | the lattice; exactly one, the same six-field vocabulary as `voxelize` and `sdf` |
| `--bounds=xlo,...,zhi` | sample | explicit bounds. For a coarse/fine pair take the box from the **fine** mesh, so every fine node is inside the coarse grid |
| `--padding` / `--padding-relative` | sample | grow the box on every side |
| `--fields a,b` | all | which point data to carry; every array by default |
| `--extrapolate` | sample | give a grid point outside the mesh its nearest value instead of the fill |
| `--fill-value=V` | sample | what an outside point gets (`nan` makes the fill visible downstream) |
| `--factor N` / `--resolution nx,ny,nz` | resample | integer upscale, or explicit counts, over the same box; exactly one |
| `--on-conflict error\|overwrite\|suffix` | scatter | when the target already has an array of that name |
| `--field NAME` | spectrum | required; a multi-component array's components are summed |
| `--max-bins N` / `--json` | spectrum | truncate the printed table / emit JSON |

`grid-sample` reports the **coverage**, the fraction of grid points inside the mesh — a grid around a concave domain is mostly fill, and a model trained on it learns the fill. `cell_data` is refused in both directions: convert it with `data to-point` first.

## `subsample`

*(Python only — no native equivalent.)* Reduce a mesh to a point cloud of exactly `--count` points, so a large surface fits a transformer's token budget.

```bash
meshioplusplus subsample wing.stl wing_4096.vtp --count 4096                 # farthest-point sampling
meshioplusplus subsample wing.stl wing_4096.vtp --count 4096 --method grid   # O(N + count^2), for big clouds
meshioplusplus subsample wing.stl tip.vtp --count 512 --bounds=0.8,-1,-1,1,1,1 --record-ids
```

| flag | meaning |
|---|---|
| `--count N` | required; how many points to keep |
| `--method farthest\|grid\|random` | exact farthest-point sampling (`O(N*count)`, the most uniform coverage), lattice representatives then farthest-point sampling (`O(N + count^2)`, the scalable choice above a few hundred thousand points), or a uniform draw |
| `--start N` / `--start random` | the first selected point for `farthest`/`grid`; `random` draws it from `--seed` |
| `--seed S` | drives `random`, and `--start random` |
| `--bounds=xlo,...,zhi` | only points inside this box are candidates |
| `--record-ids` | attach `budget:original_point_id`, each point's index in the source |

The output keeps the selected points, their `point_data` and Point regions, and gets a `vertex` block so every format can hold it; cells, `cell_data` and Cell/Side regions are dropped with a warning naming what went. See [point-cloud budgets](point_budgets.md).

See [`doc/grids.md`](grids.md).

## `proximity-graph`

*(Python only — no native CLI verb; the underlying pair search itself runs in the C++ core since v16.18.0, see [proximity graphs](/proximity_graphs).)* Build a graph from geometry rather than connectivity: the neighbourhoods a particle method needs, where the interaction radius and not a shared element is what links two points.

```bash
meshioplusplus proximity-graph particles.vtu graph.vtu --radius 0.015
meshioplusplus proximity-graph particles.vtu graph.vtu --knn 16
meshioplusplus proximity-graph particles.vtu graph.vtu --radius 0.015 --box 2.0   # periodic
```

| flag | meaning |
|---|---|
| `--radius R` | link every pair closer than `R`; one of `--radius`/`--knn` is required |
| `--knn K` | link each point to its `K` nearest, then symmetrize (near-constant degree) |
| `--box L` / `--box Lx,Ly,Lz` | a periodic box: pairs are linked by their minimum image, and a radius past half the smallest side is refused |
| `--kind node\|cell` | vertices are mesh points (default) or block-major cell centroids |

The graph is written as `line` cells over those positions with a `degree` point array, and the summary prints the vertex and edge counts, the degree spread and how many vertices came out isolated — the numbers that say whether the radius was well chosen. See [proximity graphs](proximity_graphs.md).

## `predict`

*(Python only — no native equivalent.)* Run a trained PhysicsNeMo checkpoint on one mesh file — no manifest, no split, no entry.

```bash
meshioplusplus predict runs/example/checkpoints/best.mdlus part.vtu part_pred.vtu
meshioplusplus predict best.mdlus series.xdmf step_pred.vtu --time-step 4
```

| flag | meaning |
|---|---|
| `--time-step N` | which step of a multi-step input to predict on (default the first) |
| `--target PATH` | the paired mesh a t→t+n or coarse/fine checkpoint compares against |
| `--device auto\|cpu\|cuda[:N]` | where to run (default `auto`) |

Everything else comes from the checkpoint's own model card, including which model family wrote it. A mesh carrying no truth predicts anyway, and the summary says the error was not measured rather than reporting one against the input itself. Needs `nvidia-physicsnemo` (and `torch_geometric` for a graph checkpoint); without them the verb fails by name and returns 1. See [PhysicsNeMo integration](physicsnemo.md#single-mesh-inference).

## `guard-fit`, `guard-check`

*(Python only — no native equivalent.)* Fit a description of the shapes a dataset contains, and score a new mesh against it — the check a trained surrogate cannot make for itself.

```bash
meshioplusplus guard-fit dataset_manifest.json guard.json --split train --margin 1.5
meshioplusplus guard-check guard.json new_part.vtu
meshioplusplus guard-check runs/example/checkpoints/best.mdlus.card.json new_part.vtu --json
```

| flag | meaning |
|---|---|
| `--split S` | which split to fit on (default `train`) |
| `--margin M` | threshold = `M` × the worst training score (default 1.5) |
| `--no-quality` | skip the quality descriptors (faster on large meshes) |
| `--top N` | how many descriptors `guard-check` names (default 3) |
| `--json` | emit the raw report |

`guard-check` accepts a fitted guard or a **model card** carrying one, and prints the verdict, the score against the threshold and the descriptors that put it there. The descriptors are deliberately not scale- or position-invariant: a scaled part is a different part. See [geometry guardrails](geometry_guardrails.md).

## `sdf`

```bash
meshioplusplus sdf bunny.stl field.vti --resolution 128,128,128
meshioplusplus sdf bunny.stl tree.vtu  --structure octree --max-depth 5
```

| flag | meaning |
|---|---|
| `--structure voxel\|octree` | a dense lattice, or one refined near the surface |
| `--resolution nx,ny,nz` / `--cell-size S` | size a **voxel** grid; exactly one, and an **error** with `--structure octree` |
| `--root-resolution N` / `--max-depth N` / `--band-cells R` | octree: the root lattice, how many halving passes, and the band width in cell diagonals |
| `--bounds=xlo,...,zhi` | explicit bounds; the surface's own by default |
| `--padding` / `--padding-relative` | grow the box on every side (relative defaults to 0.1) |
| `--sign` / `--location` / `--band` / `--watertight-check` | as `distance_to_surface` |
| `--max-cells N` | refuse above this many cells, re-checked after every octree pass |

Write the result as `.vti` to keep the grid header — no other format carries it. The octree's output is 1-irregular (it has hanging nodes). See [`doc/sdf.md`](sdf.md).

## Provider plugins

The release binaries have OpenCASCADE linked in. Netgen and MMG, and any other provider, come as shared libraries that are loaded at run time, on Linux, macOS and Windows: `meshioplusplus-cli-plugins-<version>-<platform>` of the same [release](./download.md#netgen-mmg-and-polyscope) holds both with the libraries they need, and [Polyscope](./viewer.md#from-the-native-cli) for `view` and `screenshot`.

```bash
tar xzf meshioplusplus-cli-plugins-24.0.0-linux-x86_64.tar.gz -C /opt
export MESHIOPLUSPLUS_PLUGIN_PATH=/opt/meshioplusplus-cli-plugins-24.0.0-linux-x86_64
meshioplusplus --version                               # providers: OpenCASCADE yes, Netgen yes, MMG yes
meshioplusplus tetrahedralize skin.stl solid.vtu --backend netgen
meshioplusplus adapt solid.vtu fine.vtu --hsiz 0.1
```

`MESHIOPLUSPLUS_PLUGIN_PATH` names plugin libraries and directories, separated by `:` (`;` on Windows); a directory is searched for `meshioplusplus_plugin_*`. It is read once, when the first backend is asked for. A plugin that cannot be loaded is skipped with a warning, and none ever replaces a backend the binary already has. `meshioplusplus --version` ends with what this run has, built in or loaded.

A plugin of the [C contract](./c_plugins.md), as these are, works with any later release and any build of the CLI, the C API library and Python; [writing one](./c_plugins.md) takes one C header. One of the older [C++ contract](./cpp_api.md#providers-and-plugins) must come from the same release and compiler, and does not load into the release executables for Linux and Windows.
