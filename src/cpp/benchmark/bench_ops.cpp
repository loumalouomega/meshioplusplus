//  ██████   ██████ ██████████  █████████  █████   █████ █████    ███████
// ░░██████ ██████ ░░███░░░░░█ ███░░░░░███░░███   ░░███ ░░███   ███░░░░░███      ███         ███
//  ░███░█████░███  ░███  █ ░ ░███    ░░░  ░███    ░███  ░███  ███     ░░███    ░███        ░███
//  ░███░░███ ░███  ░██████   ░░█████████  ░███████████  ░███ ░███      ░███ ███████████ ███████████
//  ░███ ░░░  ░███  ░███░░█    ░░░░░░░░███ ░███░░░░░███  ░███ ░███      ░███░░░░░███░░░ ░░░░░███░░░
//  ░███      ░███  ░███ ░   █ ███    ░███ ░███    ░███  ░███ ░░███     ███     ░███        ░███
//  █████     █████ ██████████░░█████████  █████   █████ █████ ░░░███████░      ░░░         ░░░
// ░░░░░     ░░░░░ ░░░░░░░░░░  ░░░░░░░░░  ░░░░░   ░░░░░ ░░░░░    ░░░░░░░
//
//
//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE
//
//  Main authors:    Vicente Mataix Ferrandiz
//
//

/**
 * @file bench_ops.cpp
 * @brief Timings of the mesh operations over a size sweep (roadmap §2/§3).
 *
 * The companion of `bench_backends.cpp` for operations rather than I/O: the
 * operations below on the same structured tetrahedral cube (or its surface),
 * at several sizes. The parallel backend is a compile-time choice, so a binary
 * measures one backend; `tools/bench_ops.sh` builds SEQ, OpenMP and TBB trees
 * and sweeps `OMP_NUM_THREADS`. Warmup plus the median of N runs,
 * `std::chrono::steady_clock`, no framework.
 *
 * Output, one CSV row per (tier, op) on stdout:
 * `backend,threads,op,cells,median_s,runs,digest`.
 *
 * `digest` is empty unless `--hash` is given; then it is a 64-bit FNV-1a
 * digest of the warmup run's result -- points, every block's connectivity,
 * point/cell/field data and regions, in block and sorted-name order, plus the
 * result's index maps and counters -- so `tools/bench_ops.sh --check` can
 * prove a row's output is byte-identical across parallel backends and thread
 * counts (roadmap §3, "The determinism check the section assumes"). The warmup
 * run is the one hashed, so hashing never enters a timing. `--canonical` hashes the
 * values without their width, to compare mesh backends (`mesh_digest.hpp`).
 *
 * Usage: `meshioplusplus_bench_ops [--tier S|M|L|XL]... [--ops a,b,...] [--runs N] [--hash]
 * [--canonical] [--dump DIR] [--instructions] [--list]`. `--dump` (with `--hash
 * --canonical`) writes what each row hashes to `DIR/<op>_<cells>.bin`, which
 * `tools/compare_digests.py` compares between platforms.
 *
 * `--instructions` replaces the timed runs by one run between Cachegrind's
 * start and stop requests, after the untimed warmup that builds the row's
 * inputs, so a process run under `valgrind --tool=cachegrind
 * --instr-at-start=no` counts the instructions of that run alone
 * (`tools/bench_instructions.py`, the pull-request gate of roadmap 5.1.1);
 * `median_s` is then that run's wall time under valgrind. `--list` prints the
 * names of the rows the chosen tiers would run, one per line, and runs none.
 * The default tiers are S, M and L (about 10k, 160k and 750k tetrahedra);
 * XL (about 10M) is opt-in, since it needs several GB.
 */

// System includes
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <functional>
#include <map>
#include <optional>
#include <string>
#include <thread>
#include <vector>

// Project includes
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/detail/value_io.hpp"
#include "meshioplusplus/mesh_api.hpp"
#include "meshioplusplus/detail/surface_distance.hpp"
#include "meshioplusplus/registry.hpp"
#include "meshioplusplus/write_options.hpp"
#include "meshioplusplus/formats/ansys_rst.hpp"
#include "meshioplusplus/formats/ensight.hpp"
#include "meshioplusplus/formats/gltf.hpp"
#include "meshioplusplus/formats/gmsh.hpp"
#include "meshioplusplus/formats/lsdyna_d3plot.hpp"
#include "meshioplusplus/formats/nastran_op2.hpp"
#include "meshioplusplus/formats/stl.hpp"
#include "meshioplusplus/formats/wkt.hpp"
#include "meshioplusplus/formats/xplt.hpp"
#include "meshioplusplus/operations/adjacency.hpp"
#include "meshioplusplus/operations/agglomerate.hpp"
#include "meshioplusplus/operations/clean.hpp"
#include "meshioplusplus/operations/convert_cells.hpp"
#include "meshioplusplus/operations/data_average.hpp"
#include "meshioplusplus/operations/curvature.hpp"
#include "meshioplusplus/operations/gradient.hpp"
#include "meshioplusplus/operations/decimate.hpp"
#include "meshioplusplus/operations/decimate_volume.hpp"
#include "meshioplusplus/operations/conservative_interpolate.hpp"
#include "meshioplusplus/operations/diff.hpp"
#include "meshioplusplus/operations/hessian.hpp"
#include "meshioplusplus/operations/interfaces.hpp"
#include "meshioplusplus/operations/interpolate.hpp"
#include "meshioplusplus/operations/intrinsic_delaunay.hpp"
#include "meshioplusplus/operations/isosurface.hpp"
#include "meshioplusplus/operations/merge.hpp"
#include "meshioplusplus/operations/merge_partitions.hpp"
#include "meshioplusplus/operations/mirror.hpp"
#include "meshioplusplus/operations/feature_edges.hpp"
#include "meshioplusplus/operations/flip_normals.hpp"
#include "meshioplusplus/operations/crop.hpp"
#include "meshioplusplus/operations/extrude.hpp"
#include "meshioplusplus/operations/find_intersections.hpp"
#include "meshioplusplus/operations/multiscale_graph.hpp"
#include "meshioplusplus/operations/neighbors.hpp"
#include "meshioplusplus/operations/tet_poly.hpp"
#include "meshioplusplus/operations/thickness.hpp"
#include "meshioplusplus/operations/auto_align.hpp"
#include "meshioplusplus/operations/bake_texture.hpp"
#include "meshioplusplus/operations/blend.hpp"
#include "meshioplusplus/operations/check_conformity.hpp"
#include "meshioplusplus/operations/check_tetrahedra.hpp"
#include "meshioplusplus/operations/diagnose.hpp"
#include "meshioplusplus/operations/clip.hpp"
#include "meshioplusplus/operations/constrain_primitives.hpp"
#include "meshioplusplus/operations/fit_cad_loop.hpp"
#include "meshioplusplus/operations/colorize.hpp"
#include "meshioplusplus/operations/coordinates.hpp"
#include "meshioplusplus/operations/cut.hpp"
#include "meshioplusplus/operations/data_calc.hpp"
#include "meshioplusplus/operations/data_condition.hpp"
#include "meshioplusplus/operations/data_info.hpp"
#include "meshioplusplus/operations/data_integrate.hpp"
#include "meshioplusplus/operations/data_manage.hpp"
#include "meshioplusplus/operations/deform_arap.hpp"
#include "meshioplusplus/operations/deform_cage.hpp"
#include "meshioplusplus/operations/deviation.hpp"
#include "meshioplusplus/operations/eigenmodes.hpp"
#include "meshioplusplus/operations/error.hpp"
#include "meshioplusplus/operations/dec_operators.hpp"
#include "meshioplusplus/operations/error_metric.hpp"
#include "meshioplusplus/operations/error_size.hpp"
#include "meshioplusplus/operations/modal_decomposition.hpp"
#include "meshioplusplus/operations/mortar_interface.hpp"
#include "meshioplusplus/operations/vector_field_topology.hpp"
#include "meshioplusplus/operations/vortex_criteria.hpp"
#include "meshioplusplus/operations/fit_curves.hpp"
#include "meshioplusplus/operations/geodesic.hpp"
#include "meshioplusplus/operations/hull.hpp"
#include "meshioplusplus/operations/iga.hpp"
#include "meshioplusplus/operations/measure.hpp"
#include "meshioplusplus/operations/metric.hpp"
#include "meshioplusplus/operations/morph.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"
#include "meshioplusplus/operations/offset_surface.hpp"
#include "meshioplusplus/operations/parameterize.hpp"
#include "meshioplusplus/operations/point_normals.hpp"
#include "meshioplusplus/operations/quality_gate.hpp"
#include "meshioplusplus/operations/recognize_holes.hpp"
#include "meshioplusplus/operations/reconstruct_surface.hpp"
#include "meshioplusplus/operations/refine_patches.hpp"
#include "meshioplusplus/operations/region_ops.hpp"
#include "meshioplusplus/operations/registration.hpp"
#include "meshioplusplus/operations/remove_islands.hpp"
#include "meshioplusplus/operations/select.hpp"
#include "meshioplusplus/operations/silhouette.hpp"
#include "meshioplusplus/operations/cast_rays.hpp"
#include "meshioplusplus/operations/filter_points.hpp"
#include "meshioplusplus/operations/locate_points.hpp"
#include "meshioplusplus/operations/mass_properties.hpp"
#include "meshioplusplus/operations/stats.hpp"
#include "meshioplusplus/operations/streamlines.hpp"
#include "meshioplusplus/operations/tensor_invariants.hpp"
#include "meshioplusplus/operations/tessellate.hpp"
#include "meshioplusplus/operations/untangle.hpp"
#include "meshioplusplus/operations/untangle_curved.hpp"
#include "meshioplusplus/operations/clean_quads.hpp"
#include "meshioplusplus/operations/pillow_hex.hpp"
#include "meshioplusplus/operations/sweep_hex.hpp"
#include "meshioplusplus/operations/sweep_path.hpp"
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/fit_primitives.hpp"
#include "meshioplusplus/operations/segment.hpp"
#include "meshioplusplus/operations/hausdorff.hpp"
#include "meshioplusplus/operations/normals.hpp"
#include "meshioplusplus/operations/octree.hpp"
#include "meshioplusplus/operations/mesh_cad.hpp"
#include "meshioplusplus/operations/project_to_cad.hpp"
#include "meshioplusplus/operations/boundary_layer.hpp"
#include "meshioplusplus/operations/tetrahedralize.hpp"
#include "meshioplusplus/operations/tile.hpp"
#include "meshioplusplus/detail/data_ops.hpp"
#include "meshioplusplus/operations/octree_mesh.hpp"
#include "meshioplusplus/operations/optimize_volume.hpp"
#include "meshioplusplus/operations/adapt_surface.hpp"
#include "meshioplusplus/operations/adapt_volume.hpp"
#include "meshioplusplus/operations/partition.hpp"
#include "meshioplusplus/operations/periodic.hpp"
#include "meshioplusplus/operations/pipeline.hpp"
#include "meshioplusplus/operations/quality.hpp"
#include "meshioplusplus/operations/refine.hpp"
#include "meshioplusplus/operations/remesh.hpp"
#include "meshioplusplus/operations/remesh_volume.hpp"
#include "meshioplusplus/operations/reorder.hpp"
#include "meshioplusplus/operations/repair.hpp"
#include "meshioplusplus/operations/sdf.hpp"
#include "meshioplusplus/operations/shrinkwrap.hpp"
#include "meshioplusplus/operations/slice.hpp"
#include "meshioplusplus/operations/smooth.hpp"
#include "meshioplusplus/operations/sobolev_deform.hpp"
#include "meshioplusplus/operations/split.hpp"
#include "meshioplusplus/operations/subdivide.hpp"
#include "meshioplusplus/operations/surface.hpp"
#include "meshioplusplus/operations/transform.hpp"
#include "meshioplusplus/operations/render.hpp"
#include "meshioplusplus/operations/undo_green.hpp"
#include "meshioplusplus/operations/voxelize.hpp"
#include "meshioplusplus/operations/primitives.hpp"
#include "meshioplusplus/operations/wrap.hpp"
#include "meshioplusplus/operations/stitch.hpp"
#include "meshioplusplus/operations/split_non_manifold.hpp"
#include "meshioplusplus/operations/resolve_self_intersections.hpp"
#include "meshioplusplus/operations/repair_ladder.hpp"
#include "meshioplusplus/operations/remove_degenerate_faces.hpp"
#include "meshioplusplus/operations/fix_cell_orientation.hpp"
#include "meshioplusplus/operations/fill_holes.hpp"
#include "meshioplusplus/parallel.hpp"
#include "meshioplusplus/skin.hpp"
#include "mesh_digest.hpp"
#if defined(MESHIOPLUSPLUS_BENCH_ALLOCS)
#include "bench_allocs.hpp"
#endif

// `--instructions` brackets one run of a row with Cachegrind's client requests
// (valgrind >= 3.22), so `valgrind --tool=cachegrind --instr-at-start=no`
// counts that run alone (tools/bench_instructions.py, roadmap 5.1.1).
#if defined(__has_include)
#if __has_include(<valgrind/cachegrind.h>)
#include <valgrind/cachegrind.h>
#define MESHIOPLUSPLUS_BENCH_CACHEGRIND 1
#endif
#endif

using meshioplusplus::DType;
using meshioplusplus::Mesh;
using meshioplusplus::NDArray;
using meshioplusplus::bench::MeshDigest;

namespace {

/** @brief Structured tet cube: (n+1)^3 shared vertices, 6 tets per hex (Kuhn). */
Mesh bench_ops_tet_cube(std::size_t n) {
    const std::size_t np = n + 1;
    NDArray pts = NDArray::Uninit(DType::Float64, {np * np * np, 3});
    double* p = pts.As<double>();
    for (std::size_t k = 0; k < np; ++k)
        for (std::size_t j = 0; j < np; ++j)
            for (std::size_t i = 0; i < np; ++i) {
                const std::size_t idx = (k * np + j) * np + i;
                p[idx * 3 + 0] = static_cast<double>(i) / static_cast<double>(n);
                p[idx * 3 + 1] = static_cast<double>(j) / static_cast<double>(n);
                p[idx * 3 + 2] = static_cast<double>(k) / static_cast<double>(n);
            }
    static const int tets[6][4][3] = {
        {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {1, 1, 1}}, {{0, 0, 0}, {1, 0, 0}, {1, 0, 1}, {1, 1, 1}},
        {{0, 0, 0}, {0, 1, 0}, {1, 1, 0}, {1, 1, 1}}, {{0, 0, 0}, {0, 1, 0}, {0, 1, 1}, {1, 1, 1}},
        {{0, 0, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}}, {{0, 0, 0}, {0, 0, 1}, {0, 1, 1}, {1, 1, 1}},
    };
    // Half the Kuhn tets are negatively oriented as listed; swapping their
    // last two corners makes every tet positive, so the extracted surface is
    // consistently wound (decimate and compute_sdf need that to do real work).
    int order[6][4];
    for (int s = 0; s < 6; ++s) {
        const int* a = tets[s][0];
        int e[3][3];
        for (int v = 1; v < 4; ++v)
            for (int d = 0; d < 3; ++d)
                e[v - 1][d] = tets[s][v][d] - a[d];
        const int det = e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1]) -
                        e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0]) +
                        e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0]);
        const bool flip = det < 0;
        order[s][0] = 0;
        order[s][1] = 1;
        order[s][2] = flip ? 3 : 2;
        order[s][3] = flip ? 2 : 3;
    }
    NDArray conn = NDArray::Uninit(DType::Int64, {6 * n * n * n, 4});
    std::int64_t* c = conn.As<std::int64_t>();
    std::size_t t = 0;
    for (std::size_t k = 0; k < n; ++k)
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t i = 0; i < n; ++i)
                for (int s = 0; s < 6; ++s, ++t)
                    for (int v = 0; v < 4; ++v)
                        c[t * 4 + v] = static_cast<std::int64_t>(
                            ((k + tets[s][order[s][v]][2]) * np + (j + tets[s][order[s][v]][1])) *
                                np +
                            (i + tets[s][order[s][v]][0]));
    Mesh m;
    m.AssignPoints(std::move(pts));
    m.AddCellBlock("tetra", std::move(conn));
    return m;
}

/**
 * @brief A planar triangle lattice of `m x m` squares (two triangles each) at
 * unit size, with two-component points: the 2-D input the Triangle reader
 * needs, which the 3-D cube cannot supply.
 */
Mesh bench_ops_tri_plate(std::size_t m) {
    const std::size_t np = m + 1;
    NDArray pts = NDArray::Uninit(DType::Float64, {np * np, 2});
    double* p = pts.As<double>();
    for (std::size_t j = 0; j < np; ++j)
        for (std::size_t i = 0; i < np; ++i) {
            p[(j * np + i) * 2 + 0] = static_cast<double>(i) / static_cast<double>(m);
            p[(j * np + i) * 2 + 1] = static_cast<double>(j) / static_cast<double>(m);
        }
    NDArray conn = NDArray::Uninit(DType::Int64, {2 * m * m, 3});
    std::int64_t* c = conn.As<std::int64_t>();
    std::size_t t = 0;
    for (std::size_t j = 0; j < m; ++j)
        for (std::size_t i = 0; i < m; ++i) {
            const std::int64_t a = static_cast<std::int64_t>(j * np + i);
            const std::int64_t b = a + 1;
            const std::int64_t d = a + static_cast<std::int64_t>(np);
            const std::int64_t e = d + 1;
            c[t * 3 + 0] = a;
            c[t * 3 + 1] = b;
            c[t * 3 + 2] = e;
            ++t;
            c[t * 3 + 0] = a;
            c[t * 3 + 1] = e;
            c[t * 3 + 2] = d;
            ++t;
        }
    Mesh mesh;
    mesh.AssignPoints(std::move(pts));
    mesh.AddCellBlock("triangle", std::move(conn));
    return mesh;
}

/**
 * @brief A copy of `rMesh` whose points are moved by `f(point index, xyz)`.
 * Used for the jittered cube (`optimize_volume` has nothing to flip on the
 * regular one) and the inflated surface `shrinkwrap` projects back.
 */
// ---- Sparse, shuffled ids for the readers' id maps (roadmap 5.22.2) -------
// The writers number points and elements 1..n in file order, so a reader's
// map from file id to index never leaves its dense case. These rewrite a
// written file in place: every point and element id i becomes stride * i +
// offset, and the point lines and the element lines are each permuted by a
// seeded Fisher-Yates shuffle (hand-written, so the file is the same on every
// standard library). The mesh read back has the same points and cells.

std::string bench_ops_read_text(const std::string& rPath) {
    auto in = meshioplusplus::detail::make_classic_ifstream(rPath, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

void bench_ops_write_text(const std::string& rPath, const std::string& rText) {
    auto out = meshioplusplus::detail::make_classic_ofstream(rPath, std::ios::binary);
    out << rText;
}

std::vector<std::string> bench_ops_lines(const std::string& rText) {
    std::vector<std::string> lines;
    std::size_t at = 0;
    while (at < rText.size()) {
        std::size_t eol = rText.find('\n', at);
        if (eol == std::string::npos)
            eol = rText.size();
        lines.push_back(rText.substr(at, eol - at));
        at = eol + 1;
    }
    return lines;
}

// A permutation of [0, n) by Fisher-Yates over a splitmix64 stream.
std::vector<std::size_t> bench_ops_permutation(std::size_t N, std::uint64_t Seed) {
    std::vector<std::size_t> p(N);
    for (std::size_t i = 0; i < N; ++i)
        p[i] = i;
    std::uint64_t state = Seed;
    for (std::size_t i = N; i > 1; --i) {
        state += 0x9E3779B97F4A7C15ull;
        std::uint64_t z = state;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        z ^= z >> 31;
        std::swap(p[i - 1], p[static_cast<std::size_t>(z % i)]);
    }
    return p;
}

// Permute lines [rFirst, rFirst + count) in groups of `Group` lines.
void bench_ops_shuffle_lines(std::vector<std::string>& rLines, std::size_t First, std::size_t Count,
                             std::size_t Group, std::uint64_t Seed) {
    const std::size_t groups = Count / Group;
    const std::vector<std::size_t> perm = bench_ops_permutation(groups, Seed);
    std::vector<std::string> out;
    out.reserve(Count);
    for (std::size_t g = 0; g < groups; ++g)
        for (std::size_t k = 0; k < Group; ++k)
            out.push_back(rLines[First + perm[g] * Group + k]);
    for (std::size_t i = 0; i < out.size(); ++i)
        rLines[First + i] = std::move(out[i]);
}

std::string bench_ops_join(const std::vector<std::string>& rLines) {
    std::string text;
    for (const std::string& l : rLines) {
        text += l;
        text += '\n';
    }
    return text;
}

std::int64_t bench_ops_sparse_id(std::int64_t Id) {
    return 7 * Id + 3;
}

// Split `l` at `Sep` into fields (kept verbatim).
std::vector<std::string> bench_ops_split(const std::string& rLine, char Sep) {
    std::vector<std::string> fields;
    std::size_t at = 0;
    while (true) {
        const std::size_t cut = rLine.find(Sep, at);
        if (cut == std::string::npos) {
            fields.push_back(rLine.substr(at));
            return fields;
        }
        fields.push_back(rLine.substr(at, cut - at));
        at = cut + 1;
    }
}

void bench_ops_sparsify_gmsh22(const std::string& rPath) {
    std::vector<std::string> lines = bench_ops_lines(bench_ops_read_text(rPath));
    for (std::size_t i = 0; i + 1 < lines.size(); ++i) {
        const bool nodes = lines[i] == "$Nodes";
        if (!nodes && lines[i] != "$Elements")
            continue;
        const std::size_t count = static_cast<std::size_t>(std::stoull(lines[i + 1]));
        const std::size_t first = i + 2;
        for (std::size_t k = 0; k < count; ++k) {
            std::string& line = lines[first + k];
            std::vector<std::string> f = bench_ops_split(line, ' ');
            f[0] = std::to_string(bench_ops_sparse_id(std::stoll(f[0])));
            if (!nodes) {
                const std::size_t ntags = static_cast<std::size_t>(std::stoull(f[2]));
                for (std::size_t j = 3 + ntags; j < f.size(); ++j)
                    f[j] = std::to_string(bench_ops_sparse_id(std::stoll(f[j])));
            }
            line.clear();
            for (std::size_t j = 0; j < f.size(); ++j)
                line += (j ? " " : "") + f[j];
        }
        bench_ops_shuffle_lines(lines, first, count, 1, nodes ? 17 : 29);
    }
    bench_ops_write_text(rPath, bench_ops_join(lines));
}

void bench_ops_sparsify_abaqus(const std::string& rPath) {
    std::vector<std::string> lines = bench_ops_lines(bench_ops_read_text(rPath));
    for (std::size_t i = 0; i < lines.size(); ++i) {
        const bool nodes = lines[i].starts_with("*NODE");
        if (!nodes && !lines[i].starts_with("*ELEMENT"))
            continue;
        std::size_t last = i + 1;
        while (last < lines.size() && !lines[last].empty() && lines[last][0] != '*')
            ++last;
        for (std::size_t k = i + 1; k < last; ++k) {
            std::vector<std::string> f = bench_ops_split(lines[k], ',');
            f[0] = std::to_string(bench_ops_sparse_id(std::stoll(f[0])));
            if (!nodes)
                for (std::size_t j = 1; j < f.size(); ++j)
                    f[j] = std::to_string(bench_ops_sparse_id(std::stoll(f[j])));
            lines[k].clear();
            for (std::size_t j = 0; j < f.size(); ++j)
                lines[k] += (j ? "," : "") + f[j];
        }
        bench_ops_shuffle_lines(lines, i + 1, last - i - 1, 1, nodes ? 17 : 29);
        i = last - 1;
    }
    bench_ops_write_text(rPath, bench_ops_join(lines));
}

// Nastran: `GRID*` plus its continuation line (the id is the 16 characters
// after the 8 of the keyword), and `CTETRA` and friends in 8-character fields
// (element id, property id, then the nodes).
void bench_ops_sparsify_nastran(const std::string& rPath) {
    std::vector<std::string> lines = bench_ops_lines(bench_ops_read_text(rPath));
    std::size_t grid_first = lines.size(), grid_last = 0, cell_first = lines.size(), cell_last = 0;
    const auto field = [](std::string& rLine, std::size_t At, std::size_t Width, bool Ids) {
        if (rLine.size() < At + 1)
            return;
        std::string cell = rLine.substr(At, Width);
        const std::size_t end = cell.find_last_not_of(' ');
        if (end == std::string::npos || !Ids)
            return;
        cell = std::to_string(bench_ops_sparse_id(std::stoll(cell.substr(0, end + 1))));
        cell.resize(Width, ' ');
        rLine.replace(At, Width, cell);
    };
    for (std::size_t i = 0; i < lines.size(); ++i) {
        std::string& l = lines[i];
        if (l.starts_with("GRID*")) {
            field(l, 8, 16, true);
            grid_first = std::min(grid_first, i);
            grid_last = i + 2;
            ++i;  // its continuation line
        } else if (l.starts_with("C") && l.size() > 8 && l.starts_with("CTETRA")) {
            field(l, 8, 8, true);
            for (std::size_t at = 24; at < l.size(); at += 8)
                field(l, at, 8, true);
            cell_first = std::min(cell_first, i);
            cell_last = i + 1;
        }
    }
    if (grid_last > grid_first)
        bench_ops_shuffle_lines(lines, grid_first, grid_last - grid_first, 2, 17);
    if (cell_last > cell_first)
        bench_ops_shuffle_lines(lines, cell_first, cell_last - cell_first, 1, 29);
    bench_ops_write_text(rPath, bench_ops_join(lines));
}

Mesh bench_ops_moved(const Mesh& rMesh, const std::function<void(std::size_t, double*)>& rF) {
    NDArray pts = NDArray::Uninit(DType::Float64, {rMesh.NumPoints(), 3});
    std::memcpy(pts.Data(), rMesh.Points().Data(), pts.Nbytes());
    double* p = pts.As<double>();
    for (std::size_t i = 0; i < rMesh.NumPoints(); ++i)
        rF(i, p + 3 * i);
    Mesh m;
    m.AssignPoints(std::move(pts));
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        NDArray conn = NDArray::Uninit(cb.Conn().Dtype(), cb.Conn().Shape());
        std::memcpy(conn.Data(), cb.Conn().Data(), conn.Nbytes());
        m.AddCellBlock(cb.Type(), std::move(conn));
    }
    return m;
}

/// A mesh of one `Type` block over flat `(n, 3)` points and flat connectivity.
Mesh bench_ops_flat_mesh(const std::vector<double>& rPoints, const char* pType,
                         const std::vector<std::int64_t>& rConn, std::size_t Corners) {
    NDArray pts = NDArray::Uninit(DType::Float64, {rPoints.size() / 3, 3});
    NDArray conn = NDArray::Uninit(DType::Int64, {rConn.size() / Corners, Corners});
    std::memcpy(pts.Data(), rPoints.data(), pts.Nbytes());
    std::memcpy(conn.Data(), rConn.data(), conn.Nbytes());
    Mesh m;
    m.AssignPoints(std::move(pts));
    m.AddCellBlock(pType, std::move(conn));
    return m;
}

/**
 * @brief @p rSurface without the triangles round every 60th point, and with
 * @p Apart each triangle with three points of its own: a surface with holes, and
 * a soup.
 */
Mesh bench_ops_torn(const Mesh& rSurface, bool Apart) {
    const NDArray& r_conn = rSurface.Cells(0).Conn();
    const double* p = rSurface.Points().As<double>();
    std::vector<double> pts(p, p + 3 * rSurface.NumPoints());
    std::vector<double> own;
    std::vector<std::int64_t> conn;
    for (std::size_t c = 0; c < r_conn.Shape()[0]; ++c) {
        std::array<std::int64_t, 3> v{};
        for (std::size_t k = 0; k < 3; ++k)
            v[k] = meshioplusplus::detail::read_int(r_conn, 3 * c + k);
        if (std::any_of(v.begin(), v.end(), [](std::int64_t V) { return V % 60 == 31; }))
            continue;
        for (const std::int64_t n : v) {
            conn.push_back(Apart ? static_cast<std::int64_t>(conn.size()) : n);
            own.insert(own.end(), p + 3 * n, p + 3 * n + 3);
        }
    }
    return bench_ops_flat_mesh(Apart ? own : pts, "triangle", conn, 3);
}

/// A closed plate with `N x N` pyramids on its top: hundreds of creases and a
/// corner at every apex and foot, as a scan of a machined part has.
Mesh bench_ops_creased_skin(std::int64_t N) {
    const double h = 1.0 / static_cast<double>(N);
    std::vector<double> pts;
    std::vector<std::int64_t> tris;
    const auto point = [&](double X, double Y, double Z) {
        pts.insert(pts.end(), {X, Y, Z});
        return static_cast<std::int64_t>(pts.size() / 3) - 1;
    };
    const auto quad = [&](std::int64_t A, std::int64_t B, std::int64_t C, std::int64_t D) {
        tris.insert(tris.end(), {A, B, C, A, C, D});
    };
    const std::int64_t side = N + 1;
    for (int level = 0; level < 2; ++level)
        for (std::int64_t j = 0; j < side; ++j)
            for (std::int64_t i = 0; i < side; ++i)
                point(static_cast<double>(i) * h, static_cast<double>(j) * h, 0.25 * level);
    const auto id = [&](std::int64_t I, std::int64_t J, std::int64_t Level) {
        return Level * side * side + J * side + I;
    };
    for (std::int64_t j = 0; j < N; ++j)
        for (std::int64_t i = 0; i < N; ++i) {
            quad(id(i, j, 0), id(i, j + 1, 0), id(i + 1, j + 1, 0), id(i + 1, j, 0));
            const std::int64_t top = point((static_cast<double>(i) + 0.5) * h,
                                           (static_cast<double>(j) + 0.5) * h, 0.25 + 0.5 * h);
            const std::int64_t ring[4] = {id(i, j, 1), id(i + 1, j, 1), id(i + 1, j + 1, 1),
                                          id(i, j + 1, 1)};
            for (int k = 0; k < 4; ++k)
                tris.insert(tris.end(), {ring[k], ring[(k + 1) % 4], top});
        }
    for (std::int64_t i = 0; i < N; ++i) {
        quad(id(i, 0, 0), id(i + 1, 0, 0), id(i + 1, 0, 1), id(i, 0, 1));
        quad(id(i + 1, N, 0), id(i, N, 0), id(i, N, 1), id(i + 1, N, 1));
        quad(id(0, i + 1, 0), id(0, i, 0), id(0, i, 1), id(0, i + 1, 1));
        quad(id(N, i, 0), id(N, i + 1, 0), id(N, i + 1, 1), id(N, i, 1));
    }
    return bench_ops_flat_mesh(pts, "triangle", tris, 3);
}

/// `N` cubed boxes turned off the lattice axes, each by its own angles: where an
/// edge runs skew to the lattice, chain nodes are left apart by a notch that
/// `octree_mesh` fills.
Mesh bench_ops_skew_boxes(std::int64_t N) {
    static constexpr int kQuads[6][4] = {{0, 2, 3, 1}, {4, 5, 7, 6}, {0, 1, 5, 4},
                                         {2, 6, 7, 3}, {0, 4, 6, 2}, {1, 3, 7, 5}};
    std::vector<double> pts;
    std::vector<std::int64_t> tris;
    for (std::int64_t b = 0; b < N * N * N; ++b) {
        const double u = 0.6121 + 0.05 * static_cast<double>(b % 7),
                     v = 0.7236 + 0.03 * static_cast<double>(b % 5);
        const double cu = std::cos(u), su = std::sin(u), cv = std::cos(v), sv = std::sin(v);
        const auto first = static_cast<std::int64_t>(pts.size() / 3);
        for (int c = 0; c < 8; ++c) {
            const double x = (c & 1) ? 0.33 : -0.33, y = (c & 2) ? 0.24 : -0.24,
                         z = (c & 4) ? 0.17 : -0.17;
            const double yr = cv * y - sv * z, zr = sv * y + cv * z;
            const double at[3] = {cu * x - su * yr, su * x + cu * yr, zr};
            const std::int64_t cell[3] = {b % N, (b / N) % N, b / (N * N)};
            for (int k = 0; k < 3; ++k)
                pts.push_back((static_cast<double>(cell[k]) + 0.5 + at[k]) /
                              static_cast<double>(N));
        }
        for (const auto& q : kQuads)
            for (const int k : {0, 1, 2, 0, 2, 3})
                tris.push_back(first + q[k]);
    }
    return bench_ops_flat_mesh(pts, "triangle", tris, 3);
}

/// @p rMesh, its first two nodes swapped in every other tetrahedron.
Mesh bench_ops_half_mirrored(const Mesh& rMesh) {
    const NDArray& r_conn = rMesh.Cells(0).Conn();
    const double* p = rMesh.Points().As<double>();
    std::vector<std::int64_t> conn(r_conn.Size());
    for (std::size_t i = 0; i < conn.size(); ++i)
        conn[i] = meshioplusplus::detail::read_int(r_conn, i);
    for (std::size_t c = 0; 4 * c < conn.size(); c += 2)
        std::swap(conn[4 * c], conn[4 * c + 1]);
    return bench_ops_flat_mesh({p, p + 3 * rMesh.NumPoints()}, "tetra", conn, 4);
}

/**
 * @brief `rVolume`'s points with its tetrahedra recast as a polyhedron block
 * (four triangular faces each) and one triangle per tetrahedron as a polygon
 * block: the ragged input the `reorder` CSR rows run on.
 */
Mesh bench_ops_ragged(const Mesh& rVolume) {
    const auto cb = rVolume.Cells(0);
    const std::size_t nc = cb.NumCells();
    static const int faces[4][3] = {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {0, 3, 2}};
    std::vector<std::int64_t> flat, rows{0}, cells{0}, ring, poly_rows{0};
    flat.reserve(nc * 12);
    rows.reserve(nc * 4 + 1);
    cells.reserve(nc + 1);
    ring.reserve(nc * 3);
    poly_rows.reserve(nc + 1);
    for (std::size_t c = 0; c < nc; ++c) {
        const std::int64_t* v = cb.Conn().As<std::int64_t>() + 4 * c;
        for (const auto& f : faces) {
            for (int k = 0; k < 3; ++k)
                flat.push_back(v[f[k]]);
            rows.push_back(static_cast<std::int64_t>(flat.size()));
        }
        cells.push_back(static_cast<std::int64_t>(rows.size() - 1));
        for (int k = 0; k < 3; ++k)
            ring.push_back(v[faces[0][k]]);
        poly_rows.push_back(static_cast<std::int64_t>(ring.size()));
    }
    NDArray pts = NDArray::Uninit(DType::Float64, {rVolume.NumPoints(), 3});
    std::memcpy(pts.Data(), rVolume.Points().Data(), pts.Nbytes());
    Mesh m;
    m.AssignPoints(std::move(pts));
    m.AddPolyhedronBlock("polyhedron4", std::move(flat), std::move(rows), std::move(cells));
    m.AddPolygonBlock("polygon", std::move(ring), std::move(poly_rows));
    return m;
}

/**
 * @brief `rMesh` with non-canonical storage: float32 points and point data,
 * int32 connectivity. The `_narrow` rows run on it, because the dtype-hoisted
 * loops are zero-copy on float64/int64 and only a narrower input exercises the
 * one converted copy (roadmap §3.3.2).
 */
Mesh bench_ops_narrowed(const Mesh& rMesh) {
    const auto narrow = [](const NDArray& rA, DType To) {
        NDArray out = NDArray::Uninit(To, rA.Shape());
        const std::size_t n = rA.Size();
        if (To == DType::Float32) {
            float* d = out.As<float>();
            for (std::size_t i = 0; i < n; ++i)
                d[i] = static_cast<float>(meshioplusplus::detail::read_double(rA, i));
        } else {
            std::int32_t* d = out.As<std::int32_t>();
            for (std::size_t i = 0; i < n; ++i)
                d[i] = static_cast<std::int32_t>(meshioplusplus::detail::read_int(rA, i));
        }
        return out;
    };
    Mesh m;
    m.AssignPoints(narrow(rMesh.Points(), DType::Float32));
    for (std::size_t b = 0; b < rMesh.NumCellBlocks(); ++b) {
        const auto cb = rMesh.Cells(b);
        m.AddCellBlock(cb.Type(), narrow(cb.Conn(), DType::Int32));
    }
    for (const std::string& name : rMesh.PointDataNames())
        m.AddPointData(name, narrow(rMesh.PointData(name), DType::Float32));
    return m;
}

double bench_ops_median(const std::function<void()>& rFn, int Runs) {
    std::vector<double> ts;
    for (int r = 0; r < Runs; ++r) {
        const auto t0 = std::chrono::steady_clock::now();
        rFn();
        ts.push_back(std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    }
    std::sort(ts.begin(), ts.end());
    return ts[ts.size() / 2];
}

// A derived input built on first use. At tier XL (10M tetrahedra) every
// derived mesh held at once is more than a 15 GiB machine has, so a run that
// selects rows with `--ops` builds only the inputs those rows read. What a row
// times and hashes is unchanged: the mesh is built before its warmup run.
class BenchLazyMesh {
public:
    explicit BenchLazyMesh(std::function<Mesh()> Make) : mMake(std::move(Make)) {}
    const Mesh& Get() const {
        if (!mMesh)
            mMesh.emplace(mMake());
        return *mMesh;
    }
    operator const Mesh&() const { return Get(); }
    const Mesh* operator->() const { return &Get(); }

private:
    std::function<Mesh()> mMake;
    mutable std::optional<Mesh> mMesh;
};

}  // namespace

int main(int argc, char** argv) {
    namespace mio = meshioplusplus;
    const std::map<std::string, std::size_t> tiers = {{"S", 12}, {"M", 30}, {"L", 50}, {"XL", 120}};
    std::vector<std::string> chosen;
    std::vector<std::string> ops;
    int runs = 3;
    bool hash = false;
    bool canonical = false;
    std::string dump;
    bool instructions = false;
    bool allocs = false;
    bool list = false;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--tier" && i + 1 < argc) {
            chosen.push_back(argv[++i]);
        } else if (a == "--ops" && i + 1 < argc) {
            const std::string list = argv[++i];
            for (std::size_t at = 0; at <= list.size();) {
                const std::size_t comma = std::min(list.find(',', at), list.size());
                if (comma > at)
                    ops.push_back(list.substr(at, comma - at));
                at = comma + 1;
            }
        } else if (a == "--runs" && i + 1 < argc) {
            runs = std::max(1, std::atoi(argv[++i]));
        } else if (a == "--hash") {
            hash = true;
        } else if (a == "--canonical") {
            canonical = true;
        } else if (a == "--dump" && i + 1 < argc) {
            dump = argv[++i];
        } else if (a == "--instructions") {
            instructions = true;
        } else if (a == "--allocs") {
            allocs = true;
        } else if (a == "--list") {
            list = true;
        } else {
            std::fprintf(
                stderr,
                "usage: %s [--tier S|M|L|XL]... [--ops a,b,...] [--runs N] [--hash] [--canonical] "
                "[--dump DIR] [--instructions] [--allocs] [--list]\n",
                argv[0]);
            return 2;
        }
    }
#if !defined(MESHIOPLUSPLUS_BENCH_CACHEGRIND)
    if (instructions) {
        std::fprintf(stderr, "--instructions: built without <valgrind/cachegrind.h>\n");
        return 2;
    }
#endif
#if !defined(MESHIOPLUSPLUS_BENCH_ALLOCS)
    if (allocs) {
        std::fprintf(stderr, "--allocs: use the meshioplusplus_bench_ops_allocs target\n");
        return 2;
    }
#endif
    if (instructions && allocs) {
        std::fprintf(stderr, "--instructions and --allocs are mutually exclusive\n");
        return 2;
    }
    if (chosen.empty())
        chosen = {"S", "M", "L"};
    // OMP_NUM_THREADS is honoured by OpenMP itself and read by the THREADS
    // pool (after MESHIOPLUSPLUS_NUM_THREADS); TBB has no such variable, so the
    // same one caps it here, keeping tools/bench_ops.sh's sweep uniform.
    const char* env_threads = std::getenv("OMP_NUM_THREADS");
    const std::string threads =
        env_threads ? env_threads : std::to_string(std::thread::hardware_concurrency());
#if defined(MESHIOPLUSPLUS_PARALLEL_TBB)
    std::optional<tbb::global_control> cap;
    if (env_threads && std::atoi(env_threads) > 0)
        cap.emplace(tbb::global_control::max_allowed_parallelism,
                    static_cast<std::size_t>(std::atoi(env_threads)));
#endif
    // Every row and row wrapper asks this first, once per row: under `--list`
    // it names the row and declines it.
    const auto wanted = [&](const char* pOp) {
        const bool chosen_op = ops.empty() || std::find(ops.begin(), ops.end(), pOp) != ops.end();
        if (list && chosen_op)
            std::printf("%s\n", pOp);
        return chosen_op && !list;
    };

    if (!list) {
        if (allocs)
            std::printf("backend,threads,op,cells,allocs,total_bytes,peak_live_bytes,digest\n");
        else
            std::printf("backend,threads,op,cells,median_s,runs,digest\n");
    }
    for (const std::string& tier : chosen) {
        auto it = tiers.find(tier);
        if (it == tiers.end()) {
            std::fprintf(stderr, "unknown tier '%s'\n", tier.c_str());
            return 2;
        }
        const std::size_t n = it->second;
        const Mesh volume = bench_ops_tet_cube(n);
        const Mesh surface = mio::extract_surface(volume);
        const std::size_t ncells = volume.Cells(0).NumCells();
        // A deterministic jitter of up to 0.3 of a lattice step on every
        // point (boundary points slide in their face plane only, which keeps
        // the cube's boundary intact for `optimize_volume`).
        const double h = 1.0 / static_cast<double>(n);
        const BenchLazyMesh jittered([&] {
            return bench_ops_moved(volume, [&](std::size_t i, double* pP) {
                for (int d = 0; d < 3; ++d) {
                    if (pP[d] <= 0.0 || pP[d] >= 1.0)
                        continue;
                    pP[d] += 0.3 * h * std::sin(1.7 * static_cast<double>(3 * i + d) + 0.3);
                }
            });
        });
        // The cube with every coordinate cubed: a graded lattice, its cells
        // from about h^3 near the origin corner to about 3h at the far one
        // (the map is monotone, so no cell inverts). The distance rows' graded
        // target (roadmap 5.3.2), where a uniform bucket grid is at its worst.
        const BenchLazyMesh graded([&] {
            return bench_ops_moved(volume, [](std::size_t, double* pP) {
                for (int d = 0; d < 3; ++d)
                    pP[d] = pP[d] * pP[d] * pP[d];
            });
        });
        const BenchLazyMesh graded_surface([&] { return mio::extract_surface(graded); });
        const BenchLazyMesh inflated([&] {
            return bench_ops_moved(surface, [](std::size_t, double* pP) {
                for (int d = 0; d < 3; ++d)
                    pP[d] = 0.5 + 1.25 * (pP[d] - 0.5);
            });
        });
        // Two copies of the cube, unwelded: the welding rows' input.
        const BenchLazyMesh doubled([&] {
            mio::MergeOptions o;
            o.source_tag = false;
            return mio::merge({&volume, &volume}, o).mMesh;
        });
        // The volume with a smooth point field, for `hessian`.
        const BenchLazyMesh with_field([&] {
            Mesh m = bench_ops_moved(volume, [](std::size_t, double*) {});
            NDArray u = NDArray::Uninit(DType::Float64, {m.NumPoints()});
            const double* p = m.Points().As<double>();
            for (std::size_t i = 0; i < m.NumPoints(); ++i)
                u.As<double>()[i] = p[3 * i] * p[3 * i] + p[3 * i + 1] * p[3 * i + 2];
            m.AddPointData("u", std::move(u));
            return m;
        });
        // The cube elevated to quadratic tetrahedra, for `linearize`.
        const BenchLazyMesh quadratic([&] {
            mio::ConvertCellsOptions o;
            o.mMode = mio::ConvertCellsMode::Elevate;
            return mio::convert_cells(volume, o).mMesh;
        });
        // A green-closed refinement of every 7th cell, for `undo_green`.
        const BenchLazyMesh green([&] {
            mio::RefineOptions o;
            for (std::size_t c = 0; c < ncells; c += 7)
                o.mCells.push_back(static_cast<std::int64_t>(c));
            o.mRecordHierarchy = true;
            o.mRecordLevels = true;
            return mio::refine(volume, o).mMesh;
        });
        // The same meshes with float32 points/data and int32 connectivity.
        const BenchLazyMesh volume_narrow([&] { return bench_ops_narrowed(volume); });
        const BenchLazyMesh with_field_narrow([&] { return bench_ops_narrowed(with_field); });
        const BenchLazyMesh jittered_narrow([&] { return bench_ops_narrowed(jittered); });
        const BenchLazyMesh quadratic_narrow([&] { return bench_ops_narrowed(quadratic); });
        using Hashed = std::function<void(MeshDigest*)>;
        const auto row = [&](const char* pOp, const Hashed& rFn) {
            if (!wanted(pOp))
                return;
            MeshDigest digest(canonical);
            std::FILE* p_dump = nullptr;
            if (hash && !dump.empty()) {
                const std::string path =
                    dump + "/" + pOp + "_" + std::to_string(ncells) + ".bin";
                p_dump = std::fopen(path.c_str(), "wb");
                if (p_dump == nullptr)
                    std::fprintf(stderr, "cannot write %s\n", path.c_str());
            }
            digest.DumpTo(p_dump);
            rFn(hash ? &digest : nullptr);  // warmup, hashed with --hash
            if (p_dump != nullptr)
                std::fclose(p_dump);
            char dig[24] = "";
            if (hash)
                std::snprintf(dig, sizeof dig, "%016llx",
                              static_cast<unsigned long long>(digest.Value()));
            if (allocs) {
#if defined(MESHIOPLUSPLUS_BENCH_ALLOCS)
                mio::bench::alloc_counter_start();
                rFn(nullptr);
                const mio::bench::AllocStats st = mio::bench::alloc_counter_stop();
                std::printf("%s,%s,%s,%zu,%llu,%llu,%llu,%s\n", mio::parallel_backend_name(),
                            threads.c_str(), pOp, ncells,
                            static_cast<unsigned long long>(st.mAllocs),
                            static_cast<unsigned long long>(st.mTotalBytes),
                            static_cast<unsigned long long>(st.mPeakLiveBytes), dig);
                std::fflush(stdout);
#endif
                return;
            }
            double s = 0.0;
            if (instructions) {
#if defined(MESHIOPLUSPLUS_BENCH_CACHEGRIND)
                const auto t0 = std::chrono::steady_clock::now();
                CACHEGRIND_START_INSTRUMENTATION;
                rFn(nullptr);
                CACHEGRIND_STOP_INSTRUMENTATION;
                s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
#endif
            } else {
                s = bench_ops_median([&] { rFn(nullptr); }, runs);
            }
            std::printf("%s,%s,%s,%zu,%.6f,%d,%s\n", mio::parallel_backend_name(), threads.c_str(),
                        pOp, ncells, s, instructions ? 1 : runs, dig);
            std::fflush(stdout);
        };
        // Wraps a call returning a mesh (or a result carrying one) so the
        // digest covers what the row produces.
        const auto of = [](MeshDigest* pD, const Mesh& rM) {
            if (pD)
                pD->Of(rM);
        };
        row("extract_surface", [&](MeshDigest* pD) { of(pD, mio::extract_surface(volume)); });
        row("extract_skin", [&](MeshDigest* pD) { of(pD, mio::extract_skin(volume)); });
        row("smooth", [&](MeshDigest* pD) {
            mio::SmoothOptions o;
            o.mIterations = 10;
            auto r = mio::smooth(surface, o);
            of(pD, r.mMesh);
            if (pD)
                pD->U64(static_cast<std::uint64_t>(r.mNumNodesMoved));
        });
        row("smooth_volume", [&](MeshDigest* pD) {
            mio::SmoothOptions o;
            o.mIterations = 10;
            auto r = mio::smooth(jittered, o);
            of(pD, r.mMesh);
            if (pD)
                pD->U64(static_cast<std::uint64_t>(r.mNumNodesMoved));
        });
        // A topology-preserving step feeding a facet reader: both build their own
        // facet table over the same cells. The row times the chain, so the cost of
        // building that table twice is visible next to the `smooth_volume` and
        // `extract_surface` rows it is made of (doc/benchmarks.md, "Pipeline row:
        // what a shared facet table could save").
        row("pipeline_smooth_surface", [&](MeshDigest* pD) {
            mio::PipelineStep smooth_step;
            smooth_step.mOp = "Smooth";
            smooth_step.mParams["Iterations"] = std::int64_t{10};
            mio::PipelineStep surface_step;
            surface_step.mOp = "ExtractSurface";
            mio::PipelineReport report;
            of(pD, mio::run_pipeline_steps(mio::detail::clone_mesh(jittered),
                                           {smooth_step, surface_step}, report));
        });
        // The volume with a vector point field and a vector cell field, so the
        // transform rows rotate data as well as points (roadmap 5.14).
        const BenchLazyMesh with_vectors([&] {
            Mesh m = bench_ops_moved(volume, [](std::size_t, double*) {});
            const std::size_t np = m.NumPoints();
            NDArray v = NDArray::Uninit(DType::Float64, {np, 3});
            const double* p = m.Points().As<double>();
            for (std::size_t i = 0; i < np; ++i) {
                v.As<double>()[3 * i] = p[3 * i + 1];
                v.As<double>()[3 * i + 1] = -p[3 * i];
                v.As<double>()[3 * i + 2] = p[3 * i + 2];
            }
            m.AddPointData("velocity", std::move(v));
            const std::size_t nc = m.Cells(0).NumCells();
            NDArray f = NDArray::Uninit(DType::Float64, {nc, 3});
            for (std::size_t c = 0; c < 3 * nc; ++c)
                f.As<double>()[c] = static_cast<double>(c % 7) - 3.0;
            m.AddCellData("flux", {std::move(f)});
            return m;
        });
        // A rotation about a skew axis, then a translation: every matrix entry
        // is non-trivial.
        const mio::AffineTransform skew_xform =
            mio::transform_compose(mio::transform_translation(0.5, -1.0, 2.0),
                                   mio::transform_rotation(1.0, 2.0, 3.0, 0.7));
        row("transform",
            [&](MeshDigest* pD) { of(pD, mio::transform(with_vectors, skew_xform, true)); });
        row("mirror", [&](MeshDigest* pD) {
            mio::MirrorOptions o;
            o.mOrigin = {0.5, 0.0, 0.0};
            o.mReflectVectorData = true;
            auto r = mio::mirror(with_vectors, o);
            of(pD, r.mMesh);
            if (pD)
                pD->U64(static_cast<std::uint64_t>(r.mNumFlippedCells));
        });
        row("flip_normals", [&](MeshDigest* pD) {
            auto r = mio::flip_normals(surface);
            of(pD, r.mMesh);
            if (pD)
                pD->U64(static_cast<std::uint64_t>(r.mNumFlipped));
        });
        // Three transforms then a write: what an in-place transform could save
        // is the share of the chain the copies take (roadmap 5.14). The digest
        // covers the mesh the chain hands the writer.
        row("pipeline_transform_chain", [&](MeshDigest* pD) {
            mio::PipelineStep translate;
            translate.mOp = "Transform";
            translate.mParams["Translate"] = std::vector<double>{0.5, -1.0, 2.0};
            mio::PipelineStep scale;
            scale.mOp = "Transform";
            scale.mParams["Scale"] = std::vector<double>{2.0, 2.0, 2.0};
            mio::PipelineStep rotate;
            rotate.mOp = "Transform";
            rotate.mParams["RotateAxis"] = std::vector<double>{1.0, 2.0, 3.0};
            rotate.mParams["RotateDegrees"] = 40.0;
            mio::PipelineReport report;
            const Mesh out = mio::run_pipeline_steps(mio::detail::clone_mesh(with_vectors),
                                                     {translate, scale, rotate}, report);
            const std::filesystem::path dir =
                std::filesystem::temp_directory_path() / "meshioplusplus_bench_transform_chain";
            std::filesystem::create_directories(dir);
            mio::registry_write_ex((dir / "mesh.vtu").string(), out, "vtu", mio::WriteOptions{});
            std::filesystem::remove_all(dir);
            of(pD, out);
        });
        row("refine", [&](MeshDigest* pD) {
            auto r = mio::refine(volume);
            of(pD, r.mMesh);
            if (pD)
                pD->Array(r.mPointMap);
        });
        row("elevate", [&](MeshDigest* pD) {
            mio::ConvertCellsOptions o;
            o.mMode = mio::ConvertCellsMode::Elevate;
            auto r = mio::convert_cells(volume, o);
            of(pD, r.mMesh);
            if (pD) {
                pD->Array(r.mPointMap);
                pD->Arrays(r.mCellMaps);
            }
        });
        row("merge", [&](MeshDigest* pD) {
            mio::MergeOptions o;
            o.weld = true;
            auto r = mio::merge({&volume, &volume}, o);
            of(pD, r.mMesh);
            if (pD) {
                pD->Arrays(r.mPointMaps);
                pD->Arrays(r.mCellMaps);
            }
        });
        const auto clean_row = [&](const char* pOp, const Mesh& rIn, bool weld) {
            row(pOp, [&](MeshDigest* pD) {
                mio::CleanOptions o;
                o.weld = weld;
                auto r = mio::clean(rIn, o);
                of(pD, r.mMesh);
                if (pD) {
                    pD->Array(r.mPointMap);
                    pD->Arrays(r.mCellMaps);
                    pD->U64(static_cast<std::uint64_t>(r.mPointsWelded));
                    pD->U64(static_cast<std::uint64_t>(r.mCellsDroppedDuplicate));
                }
            });
        };
        clean_row("clean", volume, false);
        clean_row("clean_weld", doubled, true);
        row("compute_sdf", [&](MeshDigest* pD) {
            mio::SdfOptions o;
            o.mResolution = std::array<std::int64_t, 3>{48, 48, 48};
            of(pD, mio::compute_sdf(surface, o).mMesh);
        });
        row("decimate", [&](MeshDigest* pD) {
            mio::DecimateOptions o;
            o.mTargetRatio = 0.5;
            auto r = mio::decimate(surface, o);
            of(pD, r.mMesh);
            if (pD)
                pD->Array(r.mPointMap);
        });
        row("partition", [&](MeshDigest* pD) {
            mio::PartitionOptions o;
            o.mNParts = 8;
            auto r = mio::partition(volume, o);
            if (pD)
                for (const auto& piece : r.mPieces) {
                    pD->U64(static_cast<std::uint64_t>(piece.mPartId));
                    pD->Of(piece.mMesh);
                    pD->Array(piece.mPointMap);
                    pD->Arrays(piece.mCellMaps);
                }
        });
        if (wanted("merge_partitions")) {
            // merge_partitions (roadmap 10.4): a ghosted 8-way decomposition of
            // the volume, cut once outside the timed body, put back together.
            mio::PartitionOptions po;
            po.mNParts = 8;
            po.mGhostLayers = 1;
            po.mRecordIds = true;
            const mio::PartitionResult parts = mio::partition(volume, po);
            row("merge_partitions", [&](MeshDigest* pD) {
                std::vector<const Mesh*> pieces;
                pieces.reserve(parts.mPieces.size());
                for (const auto& piece : parts.mPieces)
                    pieces.push_back(&piece.mMesh);
                auto r = mio::merge_partitions(pieces);
                of(pD, r.mMesh);
                if (pD)
                    pD->U64(static_cast<std::uint64_t>(r.mNumGhostCells));
            });
        }
        const auto reorder_row = [&](const char* pOp, mio::ReorderMethod method) {
            row(pOp, [&, method](MeshDigest* pD) {
                auto r = mio::reorder(volume, method);
                of(pD, r.mMesh);
                if (pD) {
                    pD->Array(r.mNodePermutation);
                    pD->Arrays(r.mCellPermutations);
                }
            });
        };
        reorder_row("reorder", mio::ReorderMethod::RCM);
        reorder_row("reorder_hilbert", mio::ReorderMethod::Hilbert);
        const BenchLazyMesh ragged([&] { return bench_ops_ragged(volume); });
        row("reorder_ragged", [&](MeshDigest* pD) {
            auto r = mio::reorder(ragged, mio::ReorderMethod::RCM);
            of(pD, r.mMesh);
            if (pD) {
                pD->Array(r.mNodePermutation);
                pD->Arrays(r.mCellPermutations);
            }
        });
        // Simplexify of the same ragged mesh: every polyhedron fans into
        // tetrahedra and every polygon into triangles, which is where the
        // fan paths' output vectors grow (roadmap §3.2.2).
        row("simplexify_ragged", [&](MeshDigest* pD) {
            mio::ConvertCellsOptions o;
            o.mMode = mio::ConvertCellsMode::Simplexify;
            auto r = mio::convert_cells(ragged, o);
            of(pD, r.mMesh);
            if (pD) {
                pD->Array(r.mPointMap);
                pD->Arrays(r.mCellMaps);
            }
        });
        // Linearize of the same ragged mesh changes nothing in either block, so
        // both pass through convert_cells' staging: the copy of every polyhedron
        // and polygon into the block that is emitted.
        row("linearize_ragged", [&](MeshDigest* pD) {
            mio::ConvertCellsOptions o;
            o.mMode = mio::ConvertCellsMode::Linearize;
            auto r = mio::convert_cells(ragged, o);
            of(pD, r.mMesh);
            if (pD) {
                pD->Array(r.mPointMap);
                pD->Arrays(r.mCellMaps);
            }
        });
        // Subdivide of the same ragged mesh: one apex point per polyhedron,
        // whose source-node list is the allocation of roadmap §3.2.2.
        row("subdivide_ragged", [&](MeshDigest* pD) {
            auto r = mio::subdivide(ragged);
            of(pD, r.mMesh);
            if (pD)
                pD->Arrays(r.mCellMaps);
        });
        // The ragged mesh with a smooth point field and one cell field per
        // block: the per-cell and per-polyhedron scratch rows of roadmap
        // §3.2.3 (quality, data_average, interpolate's cell_data and the SFC
        // partition's centroids) run on it.
        const BenchLazyMesh ragged_field([&] {
            Mesh m = bench_ops_ragged(volume);
            NDArray u = NDArray::Uninit(DType::Float64, {m.NumPoints()});
            const double* p = m.Points().As<double>();
            for (std::size_t i = 0; i < m.NumPoints(); ++i)
                u.As<double>()[i] = p[3 * i] * p[3 * i] + p[3 * i + 1] * p[3 * i + 2];
            m.AddPointData("u", std::move(u));
            std::vector<NDArray> blocks;
            for (const auto cb : m.CellRange()) {
                NDArray c = NDArray::Uninit(DType::Float64, {cb.NumCells()});
                for (std::size_t i = 0; i < cb.NumCells(); ++i)
                    c.As<double>()[i] = std::sin(0.01 * static_cast<double>(i));
                blocks.push_back(std::move(c));
            }
            m.AddCellData("c", std::move(blocks));
            return m;
        });
        row("quality", [&](MeshDigest* pD) { of(pD, mio::attach_quality(volume)); });
        row("quality_ragged", [&](MeshDigest* pD) { of(pD, mio::attach_quality(ragged)); });
        row("data_average",
            [&](MeshDigest* pD) { of(pD, mio::point_data_to_cell_data(with_field)); });
        row("data_average_ragged",
            [&](MeshDigest* pD) { of(pD, mio::point_data_to_cell_data(ragged_field)); });
        row("interpolate_cells", [&](MeshDigest* pD) {
            mio::InterpolateOptions o;
            o.mArrays = {"c"};
            o.mOnConflict = mio::InterpolateConflict::Overwrite;
            of(pD, mio::interpolate(ragged_field, ragged_field, o));
        });
        row("partition_ragged", [&](MeshDigest* pD) {
            mio::PartitionOptions o;
            o.mNParts = 8;
            o.mMethod = mio::PartitionMethod::SFC;
            auto r = mio::partition(ragged, o);
            if (pD)
                for (const auto& piece : r.mPieces) {
                    pD->U64(static_cast<std::uint64_t>(piece.mPartId));
                    pD->Of(piece.mMesh);
                    pD->Array(piece.mPointMap);
                    pD->Arrays(piece.mCellMaps);
                }
        });
        // The dual graph (cells sharing a facet) through `adjacency`, on the
        // tetrahedra and on the mixed tetrahedron/polyhedron mesh, whose
        // polyhedral faces take the wide facet keys (roadmap 5.4.3); and the
        // ragged mesh's surface, the same key paths in `extract_surface`.
        const auto adjacency_row = [&](const char* pOp, const Mesh& rIn) {
            row(pOp, [&](MeshDigest* pD) {
                auto r = mio::adjacency(rIn, mio::AdjacencyKind::Cell);
                if (pD) {
                    pD->Array(r.mIndptr);
                    pD->Array(r.mIndices);
                }
            });
        };
        adjacency_row("adjacency_cell", volume);
        adjacency_row("adjacency_cell_ragged", ragged);
        row("extract_surface_ragged",
            [&](MeshDigest* pD) { of(pD, mio::extract_surface(ragged)); });
        row("feature_edges_ragged",
            [&](MeshDigest* pD) { of(pD, mio::feature_edges(ragged).mMesh); });
        // Reads through the registry: the file is written once, outside the
        // timed region. A format whose writer declines the mesh is skipped, so
        // the rows never fail the sweep.
        const auto read_row = [&](const char* pOp, const char* pFormat, const char* pExt,
                                  const Mesh& rSource) {
            if (!wanted(pOp))
                return;
            // Per row: the gates run several rows at once.
            const std::filesystem::path dir = std::filesystem::temp_directory_path() /
                                              (std::string("meshioplusplus_bench_") + pOp);
            std::filesystem::create_directories(dir);
            const std::string path = (dir / (std::string("mesh") + pExt)).string();
            try {
                mio::registry_writers().at(pFormat)(path, rSource);
                row(pOp, [&](MeshDigest* pD) {
                    of(pD, mio::registry_read(path, pFormat, mio::ReadOptions{}));
                });
            } catch (const std::exception& rExc) {
                std::fprintf(stderr, "skip %s: %s\n", pOp, rExc.what());
            }
            std::filesystem::remove_all(dir);
        };
        read_row("read_ragged_ensight", "ensight", ".case", ragged);
        read_row("read_ragged_tecplot", "tecplot", ".dat", ragged);
        // The ASCII readers that parse their numbers in parallel (roadmap 5.38).
        read_row("read_tecplot", "tecplot", ".dat", with_field);
        if (wanted("read_ensight_ascii")) {
            const std::filesystem::path dir =
                std::filesystem::temp_directory_path() / "meshioplusplus_bench_read_ensight_ascii";
            std::filesystem::create_directories(dir);
            const std::string path = (dir / "mesh.case").string();
            mio::write_ensight(path, with_field, /*binary=*/false);
            row("read_ensight_ascii", [&](MeshDigest* pD) {
                of(pD, mio::registry_read(path, "ensight", mio::ReadOptions{}));
            });
            std::filesystem::remove_all(dir);
        }
        // The registry's STL writer is ASCII, so this times the ASCII reader
        // over a triangle surface (roadmap §3.1.1.1).
        read_row("read_stl", "stl", ".stl", surface);
        // Reads of a file written some other way than the registry's default
        // writer: the binary STL, the glTF the writer splits per smooth fan
        // (read back welded) and the WKT TIN -- the three readers that weld
        // vertices by exact position (roadmap 5.7.3).
        const auto file_row = [&](const char* pOp, const char* pExt,
                                  const std::function<void(const std::string&)>& rWrite,
                                  const std::function<Mesh(const std::string&)>& rRead) {
            if (!wanted(pOp))
                return;
            const std::filesystem::path dir = std::filesystem::temp_directory_path() /
                                              (std::string("meshioplusplus_bench_") + pOp);
            std::filesystem::create_directories(dir);
            const std::string path = (dir / (std::string("mesh") + pExt)).string();
            try {
                rWrite(path);
                row(pOp, [&](MeshDigest* pD) { of(pD, rRead(path)); });
            } catch (const std::exception& rExc) {
                std::fprintf(stderr, "skip %s: %s\n", pOp, rExc.what());
            }
            std::filesystem::remove_all(dir);
        };
        file_row(
            "read_stl_binary", ".stl",
            [&](const std::string& rPath) {
                mio::WriteOptions o;
                o.mEncoding = mio::WriteEncoding::Binary;
                mio::registry_write_ex(rPath, surface, "stl", o);
            },
            [](const std::string& rPath) { return mio::read_stl(rPath); });
        file_row(
            "read_gltf_weld", ".glb",
            [&](const std::string& rPath) { mio::write_gltf(rPath, surface); },
            [](const std::string& rPath) {
                mio::GltfReadOptions o;
                o.mWeld = true;
                return mio::read_gltf(rPath, o);
            });
        file_row(
            "read_wkt", ".wkt", [&](const std::string& rPath) { mio::write_wkt(rPath, surface); },
            [](const std::string& rPath) { return mio::read_wkt(rPath); });
        // OBJ over the cube's triangle surface with a normal and a texture
        // coordinate per point, so the `vn` and `vt` lines are parsed too; the
        // write row times the same mesh (roadmap §3.1.1.1 keeps an OBJ writer
        // observation open, and the two rows isolate the read from it).
        const Mesh obj_surface = [&] {
            Mesh m = bench_ops_moved(surface, [](std::size_t, double*) {});
            const std::size_t np = m.NumPoints();
            const double* p = m.Points().As<double>();
            NDArray vn = NDArray::Uninit(DType::Float64, {np, std::size_t(3)});
            NDArray vt = NDArray::Uninit(DType::Float64, {np, std::size_t(2)});
            for (std::size_t i = 0; i < np; ++i) {
                for (std::size_t d = 0; d < 3; ++d)
                    vn.As<double>()[3 * i + d] = 0.5 - p[3 * i + d];
                vt.As<double>()[2 * i] = p[3 * i];
                vt.As<double>()[2 * i + 1] = p[3 * i + 1];
            }
            m.AddPointData("obj:vn", std::move(vn));
            m.AddPointData("obj:vt", std::move(vt));
            return m;
        }();
        read_row("read_obj", "obj", ".obj", obj_surface);
        if (wanted("write_obj")) {
            const std::filesystem::path dir =
                std::filesystem::temp_directory_path() / "meshioplusplus_bench_write_obj";
            std::filesystem::create_directories(dir);
            const std::string path = (dir / "mesh.obj").string();
            row("write_obj", [&](MeshDigest* pD) {
                mio::registry_writers().at("obj")(path, obj_surface);
                if (pD)
                    of(pD, mio::registry_read(path, "obj", mio::ReadOptions{}));
            });
            std::filesystem::remove_all(dir);
        }
        // The text-token readers of roadmap §3.1.1.1: TetGen's `.node`/`.ele`
        // pair over the cube with its point field (so an attribute column is
        // parsed too), and Triangle's over a planar lattice of about as many
        // triangles as the cube has tetrahedra.
        read_row("read_tetgen", "tetgen", ".node", with_field);
        const Mesh tri_plate = bench_ops_tri_plate(
            static_cast<std::size_t>(std::sqrt(3.0 * static_cast<double>(n * n * n))));
        read_row("read_triangle", "triangle", ".node", tri_plate);
        // FreeFEM's `.msh` (a name only: the registry is given the format) and
        // UGRID's ASCII flavour (`.ugrid` carries no binary key), both over the
        // tetrahedral cube with its point field.
        read_row("read_freefem", "freefem", ".msh", with_field);
        read_row("read_ugrid", "ugrid", ".ugrid", with_field);
        // OpenFOAM's ASCII polyMesh (a `.foam` marker; the case directory is
        // written beside it) over the tetrahedral cube with its point field.
        read_row("read_openfoam", "openfoam", ".foam", with_field);
        // Elmer's text mesh (a directory of `mesh.nodes`, `mesh.elements` and
        // `mesh.boundary`) over the cube's tetrahedra plus the triangles of its
        // surface, so a boundary file is parsed too.
        const Mesh elmer_mesh = [&] {
            Mesh m = bench_ops_moved(volume, [](std::size_t, double*) {});
            m.AddCellBlock("triangle", surface.Cells(0).Conn());
            return m;
        }();
        read_row("read_elmer", "elmer", ".elmer", elmer_mesh);
        // The result-file readers, over a file of four states written through
        // each format's series writer: the readers' cost is in the state
        // records, so each row reads the last state (roadmap 5.1.2). The vector
        // point field carries the name each writer keeps.
        const auto series_row = [&](const char* pOp, const char* pFormat, const char* pExt,
                                    const char* pField, auto make_writer) {
            if (!wanted(pOp))
                return;
            const std::filesystem::path dir = std::filesystem::temp_directory_path() /
                                              (std::string("meshioplusplus_bench_") + pOp);
            std::filesystem::create_directories(dir);
            const std::string path = (dir / (std::string("mesh") + pExt)).string();
            try {
                auto writer = make_writer(path);
                const std::size_t np = volume.NumPoints();
                const double* p = volume.Points().As<double>();
                for (int step = 0; step < 4; ++step) {
                    Mesh m = bench_ops_moved(volume, [](std::size_t, double*) {});
                    NDArray u = NDArray::Uninit(DType::Float64, {np, 3});
                    const double scale = 0.01 * static_cast<double>(step + 1);
                    for (std::size_t i = 0; i < 3 * np; ++i)
                        u.As<double>()[i] = scale * p[i];
                    m.AddPointData(pField, std::move(u));
                    writer.Write(static_cast<double>(step + 1), m);
                }
                writer.Finalize();
                mio::ReadOptions o;
                o.mTimeStep = -1;
                row(pOp, [&](MeshDigest* pD) { of(pD, mio::registry_read(path, pFormat, o)); });
            } catch (const std::exception& rExc) {
                std::fprintf(stderr, "skip %s: %s\n", pOp, rExc.what());
            }
            std::filesystem::remove_all(dir);
        };
        series_row("read_d3plot", "lsdyna_d3plot", ".d3plot", "displacement",
                   [](const std::string& rPath) { return mio::LsdynaD3plotSeriesWriter(rPath); });
        series_row("read_op2", "nastran_op2", ".op2", "DISPLACEMENT",
                   [](const std::string& rPath) { return mio::NastranOp2SeriesWriter(rPath); });
        series_row("read_rst", "ansys_rst", ".rst", "U",
                   [](const std::string& rPath) { return mio::AnsysRstSeriesWriter(rPath); });
        series_row("read_xplt", "xplt", ".xplt", "displacement",
                   [](const std::string& rPath) { return mio::XpltSeriesWriter(rPath); });
        // The ASCII readers chunked number parsing reaches (roadmap 5.7.2):
        // VTU and legacy VTK ASCII, Gmsh 4.1 and 2.2 ASCII, and Medit, each over
        // the tetrahedral cube with its point field. The writers' ASCII rows
        // (roadmap 5.7.1) time the write and digest the file read back.
        const auto ascii_write = [&](const char* pFormat) {
            return [&, pFormat](const std::string& rPath) {
                mio::WriteOptions o;
                o.mEncoding = mio::WriteEncoding::Ascii;
                mio::registry_write_ex(rPath, with_field, pFormat, o);
            };
        };
        const auto registry_reader = [](const char* pFormat) {
            return [pFormat](const std::string& rPath) {
                return mio::registry_read(rPath, pFormat, mio::ReadOptions{});
            };
        };
        file_row("read_vtu_ascii", ".vtu", ascii_write("vtu"), registry_reader("vtu"));
        file_row("read_vtk_ascii", ".vtk", ascii_write("vtk"), registry_reader("vtk"));
        // The binary encodings: base64 payloads in a VTU and a big-endian legacy
        // VTK, the byte-level paths roadmap 5.15 weighs for vector kernels.
        const auto binary_write = [&](const char* pFormat) {
            return [&, pFormat](const std::string& rPath) {
                mio::WriteOptions o;
                o.mEncoding = mio::WriteEncoding::Binary;
                mio::registry_write_ex(rPath, with_field, pFormat, o);
            };
        };
        file_row("read_vtu_base64", ".vtu", binary_write("vtu"), registry_reader("vtu"));
        file_row("read_vtk_binary", ".vtk", binary_write("vtk"), registry_reader("vtk"));
        file_row("read_gmsh_ascii", ".msh", ascii_write("gmsh"), registry_reader("gmsh"));
        file_row(
            "read_gmsh22_ascii", ".msh",
            [&](const std::string& rPath) {
                mio::write_gmsh22(rPath, with_field, /*binary=*/false);
            },
            registry_reader("gmsh"));
        // The readers' id maps (roadmap 5.22.2): the writers number points and
        // elements 1..n, so the dense rows reach a map's easy case; the sparse
        // rows rewrite the same file with ids 7 i + 3 and shuffled lines. The
        // setup checks that the sparse file reads back as the same mesh.
        const auto dense_write = [&](const char* pFormat) {
            return [&, pFormat](const std::string& rPath) {
                mio::registry_write_ex(rPath, with_field, pFormat, mio::WriteOptions{});
            };
        };
        const auto sparse_write = [&](const char* pFormat, void (*pSparsify)(const std::string&)) {
            return [&, pFormat, pSparsify](const std::string& rPath) {
                mio::registry_write_ex(rPath, with_field, pFormat, mio::WriteOptions{});
                const Mesh dense = mio::registry_read(rPath, pFormat, mio::ReadOptions{});
                pSparsify(rPath);
                const Mesh sparse = mio::registry_read(rPath, pFormat, mio::ReadOptions{});
                if (sparse.NumPoints() != dense.NumPoints() ||
                    sparse.NumCellBlocks() != dense.NumCellBlocks() ||
                    sparse.Cells(0).NumCells() != dense.Cells(0).NumCells())
                    throw std::runtime_error("the sparse-id file does not read back as the mesh");
            };
        };
        file_row(
            "read_gmsh22_sparse", ".msh",
            [&](const std::string& rPath) {
                mio::write_gmsh22(rPath, with_field, /*binary=*/false);
                const Mesh dense = mio::registry_read(rPath, "gmsh", mio::ReadOptions{});
                bench_ops_sparsify_gmsh22(rPath);
                const Mesh sparse = mio::registry_read(rPath, "gmsh", mio::ReadOptions{});
                if (sparse.NumPoints() != dense.NumPoints() ||
                    sparse.Cells(0).NumCells() != dense.Cells(0).NumCells())
                    throw std::runtime_error("the sparse-id file does not read back");
            },
            registry_reader("gmsh"));
        file_row("read_abaqus", ".inp", dense_write("abaqus"), registry_reader("abaqus"));
        file_row("read_abaqus_sparse", ".inp", sparse_write("abaqus", bench_ops_sparsify_abaqus),
                 registry_reader("abaqus"));
        file_row("read_nastran", ".bdf", dense_write("nastran"), registry_reader("nastran"));
        file_row("read_nastran_sparse", ".bdf", sparse_write("nastran", bench_ops_sparsify_nastran),
                 registry_reader("nastran"));
        read_row("read_medit", "medit", ".mesh", with_field);
        const auto write_row = [&](const char* pOp, const char* pFormat, const char* pExt,
                                   const Mesh& rSource, mio::WriteEncoding Encoding) {
            if (!wanted(pOp))
                return;
            const std::filesystem::path dir = std::filesystem::temp_directory_path() /
                                              (std::string("meshioplusplus_bench_") + pOp);
            std::filesystem::create_directories(dir);
            const std::string path = (dir / (std::string("mesh") + pExt)).string();
            try {
                row(pOp, [&](MeshDigest* pD) {
                    mio::WriteOptions o;
                    o.mEncoding = Encoding;
                    mio::registry_write_ex(path, rSource, pFormat, o);
                    if (pD)
                        of(pD, mio::registry_read(path, pFormat, mio::ReadOptions{}));
                });
            } catch (const std::exception& rExc) {
                std::fprintf(stderr, "skip %s: %s\n", pOp, rExc.what());
            }
            std::filesystem::remove_all(dir);
        };
        write_row("write_gmsh", "gmsh", ".msh", with_field, mio::WriteEncoding::Ascii);
        write_row("write_vtu_base64", "vtu", ".vtu", with_field, mio::WriteEncoding::Binary);
        write_row("write_off", "off", ".off", surface, mio::WriteEncoding::Default);
        write_row("write_stl", "stl", ".stl", surface, mio::WriteEncoding::Ascii);
        row("optimize_volume", [&](MeshDigest* pD) {
            auto r = mio::optimize_volume(jittered);
            of(pD, r.mMesh);
            if (pD)
                pD->U64(static_cast<std::uint64_t>(r.mNumFlips));
        });
        row("optimize_volume_cavities", [&](MeshDigest* pD) {
            mio::OptimizeVolumeOptions o;
            o.mInsertVertices = o.mReconnect = true;
            auto r = mio::optimize_volume(jittered, o);
            of(pD, r.mMesh);
            if (pD) {
                pD->U64(static_cast<std::uint64_t>(r.mNumInserted));
                pD->U64(static_cast<std::uint64_t>(r.mNumReconnected));
            }
        });
        row("agglomerate", [&](MeshDigest* pD) {
            auto r = mio::agglomerate(volume);
            of(pD, r.mMesh);
            if (pD)
                pD->Array(r.mCellMap);
        });
        // The tetrahedral cube cut into two Cell regions (the lower and upper
        // halves of its cell list, a planar interface), for the interface rows.
        const Mesh with_halves = [&] {
            Mesh m = bench_ops_moved(volume, [](std::size_t, double*) {});
            const std::size_t half = ncells / 2;
            for (int side = 0; side < 2; ++side) {
                mio::Region region;
                region.mName = side == 0 ? "lower" : "upper";
                region.mKind = mio::RegionKind::Cell;
                region.mDim = 3;
                region.mTag = -1;
                const std::size_t first = side == 0 ? 0 : half;
                const std::size_t count = side == 0 ? half : ncells - half;
                region.mEntries = NDArray::Uninit(DType::Int64, {count});
                std::int64_t* e = region.mEntries.As<std::int64_t>();
                for (std::size_t i = 0; i < count; ++i)
                    e[i] = static_cast<std::int64_t>(first + i);
                m.AddRegion(std::move(region));
            }
            return m;
        }();
        row("region_adjacency",
            [&](MeshDigest* pD) { of(pD, mio::region_adjacency(with_halves)); });
        row("find_interface", [&](MeshDigest* pD) {
            auto r = mio::find_interface(with_halves, mio::RegionSelector{"lower"},
                                         mio::RegionSelector{"upper"});
            of(pD, r.mMesh);
            if (pD) {
                pD->U64(static_cast<std::uint64_t>(r.mReport.mNumPairs));
                pD->Bytes(&r.mReport.mArea, sizeof r.mReport.mArea);
            }
        });
        // The same halves matched by proximity (roadmap 5.4.2): every lower
        // boundary facet projected onto the upper side's.
        row("find_interface_proximity", [&](MeshDigest* pD) {
            mio::FindInterfaceOptions o;
            o.mMode = mio::InterfaceMode::Proximity;
            auto r = mio::find_interface(with_halves, mio::RegionSelector{"lower"},
                                         mio::RegionSelector{"upper"}, o);
            of(pD, r.mMesh);
            if (pD) {
                pD->U64(static_cast<std::uint64_t>(r.mReport.mNumPairs));
                pD->U64(static_cast<std::uint64_t>(r.mReport.mUnmatchedA));
                pD->U64(static_cast<std::uint64_t>(r.mReport.mUnmatchedB));
                pD->Bytes(&r.mReport.mArea, sizeof r.mReport.mArea);
                pD->Bytes(&r.mReport.mMaxGap, sizeof r.mReport.mMaxGap);
                pD->Array(r.mSideA.mEntries);
                pD->Array(r.mSideB.mEntries);
            }
        });
        // The upper half's facets on the planar interface, as a Side region,
        // split with cohesive cells (roadmap 5.18: the staging of
        // `split_interface`).
        {
            mio::FindInterfaceOptions fo;
            fo.mMode = mio::InterfaceMode::Proximity;
            auto found = mio::find_interface(with_halves, mio::RegionSelector{"lower"},
                                             mio::RegionSelector{"upper"}, fo);
            Mesh cut_mesh = bench_ops_moved(with_halves, [](std::size_t, double*) {});
            found.mSideA.mName = "cut";
            cut_mesh.AddRegion(std::move(found.mSideA));
            row("split_interface", [&](MeshDigest* pD) {
                mio::SplitInterfaceOptions o;
                o.mAddCohesive = true;
                auto r = mio::split_interface(cut_mesh, mio::RegionSelector{"cut"}, o);
                of(pD, r.mMesh);
                if (pD) {
                    pD->U64(static_cast<std::uint64_t>(r.mNumDuplicatedPoints));
                    pD->U64(static_cast<std::uint64_t>(r.mNumCohesiveCells));
                    // The plain split, without cohesive cells, on the same cut.
                    mio::SplitInterfaceOptions plain;
                    auto q = mio::split_interface(cut_mesh, mio::RegionSelector{"cut"}, plain);
                    of(pD, q.mMesh);
                    pD->U64(static_cast<std::uint64_t>(q.mNumDuplicatedPoints));
                }
            });
        }
        // The cube's x = 0 and x = 1 faces as Point regions, matched by the
        // unit translation (roadmap 5.1.2): (n+1)^2 node pairs.
        const Mesh with_faces = [&] {
            Mesh m = bench_ops_moved(volume, [](std::size_t, double*) {});
            const std::size_t np = n + 1;
            for (int side = 0; side < 2; ++side) {
                mio::Region region;
                region.mName = side == 0 ? "xmin" : "xmax";
                region.mKind = mio::RegionKind::Point;
                region.mDim = 0;
                region.mTag = -1;
                region.mEntries = NDArray::Uninit(DType::Int64, {np * np});
                std::int64_t* e = region.mEntries.As<std::int64_t>();
                const std::size_t i = side == 0 ? 0 : n;
                for (std::size_t k = 0; k < np; ++k)
                    for (std::size_t j = 0; j < np; ++j)
                        e[k * np + j] = static_cast<std::int64_t>((k * np + j) * np + i);
                m.AddRegion(std::move(region));
            }
            return m;
        }();
        row("periodic", [&](MeshDigest* pD) {
            mio::PeriodicOptions o;
            o.mTransform = mio::transform_translation(-1.0, 0.0, 0.0);
            auto r = mio::match_periodic_nodes(with_faces, mio::RegionSelector{"xmax"},
                                               mio::RegionSelector{"xmin"}, o);
            if (pD) {
                pD->Array(r.mSlave);
                pD->Array(r.mMaster);
                pD->U64(static_cast<std::uint64_t>(r.mNumFixed));
                pD->Bytes(&r.mMaxResidual, sizeof r.mMaxResidual);
            }
        });
        row("split", [&](MeshDigest* pD) {
            auto r = mio::split(doubled, mio::SplitBy::Component);
            if (pD)
                for (const auto& piece : r.mPieces) {
                    pD->Str(piece.mKey);
                    pD->Of(piece.mMesh);
                    pD->Array(piece.mPointMap);
                    pD->Arrays(piece.mCellMaps);
                }
        });
        row("undo_green", [&](MeshDigest* pD) {
            auto r = mio::undo_green(volume, green);
            of(pD, r.mMesh);
            if (pD)
                pD->Arrays(r.mCellMaps);
        });
        row("hessian", [&](MeshDigest* pD) {
            mio::HessianOptions o;
            o.mArrayName = "u";
            o.mLocation = mio::DataLocation::Point;
            of(pD, mio::hessian(with_field, o).mMesh);
        });
        row("compute_normals",
            [&](MeshDigest* pD) { of(pD, mio::compute_normals(surface).mMesh); });
        row("compute_curvature",
            [&](MeshDigest* pD) { of(pD, mio::compute_curvature(surface).mMesh); });
        // Rows for operations that had none (roadmap 5.1.2). `decimate_volume`
        // runs at tier S only: its greedy order grows one vertex's star to
        // hundreds of tets, and every attempt on it walks the whole star, so
        // it grows far faster than the cell count (10 s at 16,464 tets, over
        // 17 min at tier M; benchmarks.md). `conservative_interpolate` grows
        // linearly but costs about 65 us a target tet, so it stops at tier M.
        if (tier == "S")
            row("decimate_volume", [&](MeshDigest* pD) {
                mio::DecimateVolumeOptions o;
                o.mTargetRatio = 0.5;
                auto r = mio::decimate_volume(volume, o);
                of(pD, r.mMesh);
                if (pD)
                    pD->Array(r.mPointMap);
            });
        // The field of `with_field` carried onto the cube coarsened by half.
        const BenchLazyMesh coarse_cube(
            [&] { return bench_ops_tet_cube(std::max<std::size_t>(2, n / 2)); });
        if (tier == "S" || tier == "M")
            row("conservative_interpolate", [&](MeshDigest* pD) {
                of(pD, mio::conservative_interpolate(with_field, coarse_cube));
            });
        const BenchLazyMesh shifted([&] {
            return bench_ops_moved(surface, [](std::size_t, double* pP) {
                pP[0] += 0.31;
                pP[1] += 0.17;
                pP[2] += 0.07;
            });
        });
        const BenchLazyMesh polyhedral([&] { return mio::tet_to_poly(volume).mMesh; });
        row("find_intersections", [&](MeshDigest* pD) {
            auto r = mio::find_intersections(surface, shifted);
            of(pD, r.mSegments);
            if (pD)
                pD->U64(static_cast<std::uint64_t>(r.mNumPairs));
        });
        row("tet_to_poly", [&](MeshDigest* pD) { of(pD, mio::tet_to_poly(volume).mMesh); });
        row("poly_to_tet", [&](MeshDigest* pD) { of(pD, mio::poly_to_tet(polyhedral).mMesh); });
        row("thickness", [&](MeshDigest* pD) { of(pD, mio::thickness(surface).mMesh); });
        row("extrude", [&](MeshDigest* pD) {
            mio::ExtrudeOptions o;
            o.mNumLayers = 3;
            // Oblique, so no face of the cube's skin is parallel to it.
            o.mDirection = {{0.1, 0.2, 0.3}};
            of(pD, mio::extrude(surface, o).mMesh);
        });
        row("crop", [&](MeshDigest* pD) {
            const double lo[3] = {0.2, 0.2, 0.2};
            const double hi[3] = {0.7, 0.8, 0.9};
            auto r = mio::crop_bbox(volume, lo, hi);
            of(pD, r.mMesh);
            if (pD)
                pD->Array(r.mPointMap);
        });
        row("neighbors", [&](MeshDigest* pD) {
            mio::NeighborOptions o;
            o.mRadius = 1.5 * h;
            auto r = mio::neighbor_pairs(volume.Points(), o);
            if (pD) {
                pD->Array(r.mSource);
                pD->Array(r.mTarget);
            }
        });
        // Rows for roadmap §5's analysis operations (v16.23.0).
        row("feature_edges", [&](MeshDigest* pD) { of(pD, mio::feature_edges(volume).mMesh); });
        // Rows for roadmap §6.3's skin to CAD: the cube's skin segments into its
        // six faces (the growth is the serial phase), and each face fits a plane.
        const BenchLazyMesh segmented([&] { return mio::segment(surface).mMesh; });
        row("segment", [&](MeshDigest* pD) { of(pD, mio::segment(surface).mMesh); });
        row("fit_primitives",
            [&](MeshDigest* pD) { of(pD, mio::fit_primitives(segmented).mMesh); });
        // Rows for fit_cad's freeform modes (v17.12.0): the same skin with a
        // monkey saddle lifted onto its top, fitted kernel-free, the saddle as
        // one adaptive B-spline face and as a patch network.
        const BenchLazyMesh saddle_fitted([&] {
            const double* q = surface.Points().As<double>();
            double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
            for (std::size_t i = 0; i < surface.NumPoints(); ++i)
                for (int j = 0; j < 3; ++j) {
                    lo[j] = std::min(lo[j], q[3 * i + j]);
                    hi[j] = std::max(hi[j], q[3 * i + j]);
                }
            const Mesh lifted = bench_ops_moved(surface, [&](std::size_t, double* pP) {
                if (pP[2] < hi[2])
                    return;
                const double u = 2.0 * (pP[0] - lo[0]) / (hi[0] - lo[0]) - 1.0;
                const double v = 2.0 * (pP[1] - lo[1]) / (hi[1] - lo[1]) - 1.0;
                pP[2] += 0.15 * (hi[2] - lo[2]) * (u * u * u - 3.0 * u * v * v);
            });
            return mio::fit_primitives(mio::segment(lifted).mMesh).mMesh;
        });
        for (const auto mode :
             {mio::FitCadFreeformMode::Adaptive, mio::FitCadFreeformMode::Network}) {
            row(mode == mio::FitCadFreeformMode::Adaptive ? "fit_cad_adaptive" : "fit_cad_network",
                [&, mode](MeshDigest* pD) {
                    mio::FitCadOptions o;
                    o.mBackend = mio::FitCadBackend::Native;
                    o.mFreeformMode = mode;
                    of(pD, mio::fit_cad(saddle_fitted, "", o).mMesh);
                });
        }
        // Rows for roadmap §7's software rasterizer (v16.33.0): a terminal-sized
        // frame of the volume (its skin extraction is part of the cost), and a
        // 4x-supersampled image of the field mesh with smooth shading, a mapped
        // field and every edge. The digest covers the pixels and the id buffer,
        // so the determinism check holds the raster to its contract.
        const auto frame_of = [](MeshDigest* pD, const mio::Frame& rF) {
            if (!pD)
                return;
            pD->Bytes(rF.mRgba.data(), rF.mRgba.size());
            pD->Bytes(rF.mCellIds.data(), rF.mCellIds.size() * sizeof(std::int64_t));
        };
        row("render_frame_160x96", [&](MeshDigest* pD) {
            mio::RenderOptions o;
            o.mWidth = 160;
            o.mHeight = 96;
            frame_of(pD, mio::render(volume, o));
        });
        row("render_ss4_800x480", [&](MeshDigest* pD) {
            mio::RenderOptions o;
            o.mWidth = 800;
            o.mHeight = 480;
            o.mSupersample = 4;
            o.mShading = mio::RenderShading::Smooth;
            o.mEdges = mio::RenderEdges::All;
            o.mColorBy = "u";
            frame_of(pD, mio::render(with_field, o));
        });
        // v16.37.0: streamlines through a cut-away volume. The digest covers the
        // pixels and the id buffer, so it holds the tracer (its point locator, its
        // seeds and its parallel per-seed buffers) to the same contract.
        const Mesh with_flow = [&] {
            Mesh m = bench_ops_moved(volume, [](std::size_t, double*) {});
            NDArray v = NDArray::Uninit(DType::Float64, {m.NumPoints(), std::size_t(3)});
            const double* p = m.Points().As<double>();
            for (std::size_t i = 0; i < m.NumPoints(); ++i) {
                v.As<double>()[3 * i] = -(p[3 * i + 1] - 0.5);
                v.As<double>()[3 * i + 1] = p[3 * i] - 0.5;
                v.As<double>()[3 * i + 2] = 0.1;
            }
            m.AddPointData("flow", std::move(v));
            return m;
        }();
        row("render_streamlines_320x192", [&](MeshDigest* pD) {
            mio::RenderOptions o;
            o.mWidth = 320;
            o.mHeight = 192;
            o.mSupersample = 2;
            o.mStreamlines = "flow";
            o.mStreamSeeds = 200;
            mio::RenderCutaway cut;
            cut.mPoint = {0.0, 0.0, 0.5};
            cut.mNormal = {0.0, 0.0, -1.0};
            o.mCutaways = {cut};
            frame_of(pD, mio::render(with_flow, o));
        });
        // v16.38.0: the synthwave theme (a sunset, the grid floor and the three
        // post-processes) on the cut-away volume.
        row("render_synthwave_320x192", [&](MeshDigest* pD) {
            mio::RenderOptions o;
            o.mWidth = 320;
            o.mHeight = 192;
            o.mSupersample = 2;
            o.mTheme = mio::RenderTheme::Synthwave;
            o.mGridFloor = true;
            o.mBloom = true;
            o.mFringe = true;
            o.mScanlines = true;
            o.mThemePhase = 3;
            frame_of(pD, mio::render(with_flow, o));
        });
        row("hausdorff", [&](MeshDigest* pD) {
            mio::HausdorffOptions o;
            o.mFaceSamples = 2;
            const mio::HausdorffResult r = mio::hausdorff_distance(inflated, surface, o);
            if (!pD)
                return;
            pD->Bytes(&r.mDistance, sizeof r.mDistance);
            pD->Bytes(&r.mMeanAtoB, sizeof r.mMeanAtoB);
            pD->Bytes(&r.mRmsBtoA, sizeof r.mRmsBtoA);
            pD->Bytes(r.mWorstPointA.data(), sizeof r.mWorstPointA);
        });
        row("shrinkwrap",
            [&](MeshDigest* pD) { of(pD, mio::shrinkwrap(inflated, surface).mMesh); });
        row("voxelize", [&](MeshDigest* pD) {
            mio::VoxelOptions o;
            o.mResolution = std::array<std::int64_t, 3>{48, 48, 48};
            of(pD, mio::voxelize(volume, o).mMesh);
        });
        // The parametric generators read no input mesh, so each row measures
        // construction alone, sized by the tier's lattice resolution. The budget
        // is lifted: the XL tier is far above the default limit by design.
        row("box", [&](MeshDigest* pD) {
            const auto m = static_cast<std::int64_t>(n);
            of(pD, mio::box({{m, m, m}}, {{1.0, 1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "hexahedron", 1, 0));
        });
        row("rectangle", [&](MeshDigest* pD) {
            const auto m = static_cast<std::int64_t>(4 * n);
            of(pD, mio::rectangle({{m, m}}, {{1.0, 1.0}}, {{0.0, 0.0, 0.0}}, "triangle", "zigzag",
                                  1, 0));
        });
        row("uv_sphere", [&](MeshDigest* pD) {
            const auto m = static_cast<std::int64_t>(4 * n);
            of(pD, mio::uv_sphere(1.0, 2 * m, m, {{0.0, 0.0, 0.0}}, "triangle", 1, 0));
        });
        row("icosa_sphere",
            [&](MeshDigest* pD) { of(pD, mio::icosa_sphere(1.0, 6, {{0.0, 0.0, 0.0}}, 1, 0)); });
        row("cylinder", [&](MeshDigest* pD) {
            const auto m = static_cast<std::int64_t>(n);
            of(pD, mio::cylinder(1.0, 1.0, m, m, {{0.0, 0.0, 0.0}}, "hexahedron", 1, 0));
        });
        // Rows for roadmap §3's remaining operation items (v16.19.0).
        row("remesh", [&](MeshDigest* pD) {
            mio::RemeshOptions o;
            o.mNumClusters = static_cast<std::int64_t>(surface.NumPoints() / 4);
            of(pD, mio::remesh(surface, o).mMesh);
        });
        row("remesh_volume", [&](MeshDigest* pD) {
            mio::RemeshVolumeOptions o;
            o.mCellSize = 1.5 / static_cast<double>(n);
            of(pD, mio::remesh_volume(surface, o, mio::RemeshVolumeMethod::Cut).mMesh);
        });
        row("remesh_volume_stuffing", [&](MeshDigest* pD) {
            mio::RemeshVolumeOptions o;
            o.mCellSize = 1.5 / static_cast<double>(n);
            of(pD, mio::remesh_volume(surface, o, mio::RemeshVolumeMethod::Stuffing).mMesh);
        });
        row("adapt_surface", [&](MeshDigest* pD) {
            auto r = mio::adapt_surface(inflated);
            of(pD, r.mMesh);
            if (pD) {
                pD->U64(static_cast<std::uint64_t>(r.mNumCollapsed));
                pD->U64(static_cast<std::uint64_t>(r.mNumSwapped));
            }
        });
        // The octree around the cube's surface (the baseline of the next two
        // rows), and `octree_mesh`'s castellated and tetrahedral outputs on a
        // size field from one to eight lattice steps.
        const double octree_step = 1.0 / static_cast<double>(n);
        row("octree", [&](MeshDigest* pD) {
            mio::OctreeOptions o;
            o.mMaxLevel =
                static_cast<std::int64_t>(std::ceil(std::log2(static_cast<double>(n)))) + 1;
            o.mFill = mio::VoxelFill::Inside;
            of(pD, mio::octree(surface, o).mMesh);
        });
        row("octree_mesh_castellated", [&](MeshDigest* pD) {
            mio::OctreeMeshOptions o;
            o.mOutput = mio::OctreeMeshOutput::Castellated;
            o.mMinSize = octree_step;
            o.mMaxSize = 8.0 * octree_step;
            of(pD, mio::octree_mesh(surface, o).mMesh);
        });
        row("octree_mesh_tet", [&](MeshDigest* pD) {
            mio::OctreeMeshOptions o;
            o.mMinSize = octree_step;
            o.mMaxSize = 8.0 * octree_step;
            of(pD, mio::octree_mesh(surface, o).mMesh);
        });
        // The repair passes the cube exercises none of (roadmap 5.49): a skin
        // of hundreds of creases, and one whose chains leave notches to fill.
        row("octree_mesh_tet_creased", [&](MeshDigest* pD) {
            mio::OctreeMeshOptions o;
            o.mMinSize = 0.5 * octree_step;
            o.mMaxSize = 8.0 * octree_step;
            of(pD, mio::octree_mesh(bench_ops_creased_skin(n / 2), o).mMesh);
        });
        row("octree_mesh_tet_gaps", [&](MeshDigest* pD) {
            mio::OctreeMeshOptions o;
            o.mMinSize = 0.5 * octree_step;
            o.mMaxSize = 4.0 * octree_step;
            of(pD, mio::octree_mesh(bench_ops_skew_boxes(2), o).mMesh);
        });
        // adapt_volume on those tetrahedra (a loose gradation, so it coarsens).
        const BenchLazyMesh octree_tets([&] {
            mio::OctreeMeshOptions o;
            o.mMinSize = octree_step;
            o.mMaxSize = 8.0 * octree_step;
            return mio::octree_mesh(surface, o).mMesh;
        });
        row("adapt_volume", [&](MeshDigest* pD) {
            mio::AdaptVolumeOptions o;
            o.mHgrad = 2.0;
            auto r = mio::adapt_volume(octree_tets, o);
            of(pD, r.mMesh);
            if (pD) {
                pD->U64(static_cast<std::uint64_t>(r.mNumCollapsed));
                pD->U64(static_cast<std::uint64_t>(r.mNumSplit));
                pD->U64(static_cast<std::uint64_t>(r.mNumSwapped));
                pD->U64(static_cast<std::uint64_t>(r.mNumSmoothed));
            }
        });
        row("octree_mesh_hex", [&](MeshDigest* pD) {
            mio::OctreeMeshOptions o;
            o.mOutput = mio::OctreeMeshOutput::Hexa;
            o.mSurfaceSize = 2.0 * octree_step;
            o.mMaxSize = 8.0 * octree_step;
            of(pD, mio::octree_mesh(surface, o).mMesh);
        });
        row("octree_mesh_hex_graded", [&](MeshDigest* pD) {
            mio::OctreeMeshOptions o;
            o.mOutput = mio::OctreeMeshOutput::Hexa;
            o.mHexGrading = mio::OctreeMeshHexGrading::Graded;
            o.mMinSize = 2.0 * octree_step;
            o.mMaxSize = 8.0 * octree_step;
            of(pD, mio::octree_mesh(surface, o).mMesh);
        });
        // The CAD models of the mesh_cad_surface rows, built inside each row's
        // timed body as before.
        const auto cad_box = [&]() {
            mio::BrepInfo box;
            const double sides[6][3][3] = {
                {{0, 0, 0}, {0, 1, 0}, {1, 0, 0}}, {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}},
                {{0, 0, 0}, {1, 0, 0}, {0, 0, 1}}, {{0, 1, 0}, {0, 0, 1}, {1, 0, 0}},
                {{0, 0, 0}, {0, 0, 1}, {0, 1, 0}}, {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
            for (int f = 0; f < 6; ++f) {
                mio::NurbsPatch p;
                p.mDegrees = {1, 1};
                p.mKnots = {{0, 0, 1, 1}, {0, 0, 1, 1}};
                p.mControlPoints = NDArray(mio::DType::Float64, {4, 3});
                p.mWeights = NDArray(mio::DType::Float64, {4});
                for (int j = 0; j < 2; ++j)
                    for (int i = 0; i < 2; ++i)
                        for (int k = 0; k < 3; ++k)
                            p.mControlPoints.As<double>()[3 * (2 * j + i) + k] =
                                sides[f][0][k] + i * sides[f][1][k] + j * sides[f][2][k];
                for (int i = 0; i < 4; ++i)
                    p.mWeights.As<double>()[i] = 1.0;
                box.mPatches.push_back(p);
                mio::BrepFace face;
                face.mId = f + 1;
                face.mPatch = f;
                box.mFaces.push_back(face);
            }
            return box;
        };
        const auto cad_plate = [&]() {
            constexpr double kTwoPi = 6.283185307179586;
            // A full circle in the plane's parameters: four rational quarters
            // from angle A0, run counter-clockwise or not.
            const auto circle = [&](double Cx, double Cy, double R, double A0, bool Ccw) {
                mio::BrepTrim t;
                t.mDirection = Ccw;
                mio::BrepCurve& c = t.mCurve;
                c.mDegree = 2;
                c.mRational = true;
                const double q = 0.25 * kTwoPi;
                c.mKnots = {0, 0, 0, q, q, 2 * q, 2 * q, 3 * q, 3 * q, 4 * q, 4 * q, 4 * q};
                c.mControlPoints = NDArray(mio::DType::Float64, {9, 3});
                c.mWeights = NDArray(mio::DType::Float64, {9});
                const double w = std::sqrt(0.5);
                for (int k = 0; k < 9; ++k) {
                    const double a = A0 + 0.5 * q * k;
                    const double r = k % 2 ? R / w : R;
                    double* p = c.mControlPoints.As<double>() + 3 * k;
                    p[0] = Cx + r * std::cos(a);
                    p[1] = Cy + r * std::sin(a);
                    p[2] = 0.0;
                    c.mWeights.As<double>()[k] = k % 2 ? w : 1.0;
                }
                return t;
            };
            mio::BrepInfo plate;
            mio::NurbsPatch p;
            p.mDegrees = {1, 1};
            p.mKnots = {{-2.5, -2.5, 2.5, 2.5}, {-2.5, -2.5, 2.5, 2.5}};
            p.mControlPoints = NDArray(mio::DType::Float64, {4, 3});
            p.mWeights = NDArray(mio::DType::Float64, {4});
            for (int j = 0; j < 2; ++j)
                for (int i = 0; i < 2; ++i) {
                    double* x = p.mControlPoints.As<double>() + 3 * (2 * j + i);
                    x[0] = i ? 2.5 : -2.5;
                    x[1] = j ? 2.5 : -2.5;
                    x[2] = 0.0;
                    p.mWeights.As<double>()[2 * j + i] = 1.0;
                }
            plate.mPatches.push_back(p);
            mio::BrepFace face;
            face.mId = 1;
            face.mPatch = 0;
            face.mTrimmed = true;
            face.mRational = true;
            face.mLoops.resize(2);
            face.mLoops[0].mTrims.push_back(circle(0.0, 0.0, 2.0, 0.625 * kTwoPi, true));
            face.mLoops[1].mType = "inner";
            face.mLoops[1].mTrims.push_back(circle(0.98, 0.0, 1.0, 0.0, false));
            mio::BrepTrim line;
            line.mCurve.mDegree = 1;
            line.mCurve.mKnots = {0, 0, 1, 1};
            line.mCurve.mControlPoints = NDArray(mio::DType::Float64, {2, 3});
            line.mCurve.mWeights = NDArray(mio::DType::Float64, {2});
            const double ends[6] = {-1.6, -0.6, 0.0, -0.4, 1.2, 0.0};
            std::copy(ends, ends + 6, line.mCurve.mControlPoints.As<double>());
            line.mCurve.mWeights.As<double>()[0] = 1.0;
            line.mCurve.mWeights.As<double>()[1] = 1.0;
            face.mEmbeddedEdges.push_back(line);
            plate.mFaces.push_back(face);
            return plate;
        };
        // mesh_cad_surface (v17.13.0): the unit box as six untrimmed bilinear
        // patches with no edge topology (the trims are paired by their
        // images), meshed at one lattice step.
        row("mesh_cad_surface", [&](MeshDigest* pD) {
            const mio::BrepInfo box = cad_box();
            mio::MeshCadSurfaceOptions o;
            o.mTargetSize = octree_step;
            of(pD, mio::mesh_cad_surface(box, o).mMesh);
        });
        // mesh_cad_surface on trimmed geometry (v17.14.0): a disc plate of
        // radius 2 with a hole of radius 1 whose edge comes within 0.02 of the
        // rim, and an embedded line across the plate. At h = 1.1 the coarse
        // loops cross and are split until they do not; at the tier's step
        // the plate is filled around the embedded edge.
        row("mesh_cad_surface_trimmed", [&](MeshDigest* pD) {
            const mio::BrepInfo plate = cad_plate();
            for (const double h : {1.1, 4.0 * octree_step}) {
                mio::MeshCadSurfaceOptions o;
                o.mTargetSize = h;
                of(pD, mio::mesh_cad_surface(plate, o).mMesh);
            }
        });
        // Delaunay refinement (v17.15.0): the same two models refined to 25
        // degrees on the surface (the plate also smoothed twice), against
        // the two rows above at the same sizes for refinement's cost.
        row("mesh_cad_surface_refined", [&](MeshDigest* pD) {
            const mio::BrepInfo box = cad_box();
            const mio::BrepInfo plate = cad_plate();
            mio::MeshCadSurfaceOptions o;
            o.mTargetSize = octree_step;
            o.mMinAngleDeg = 25.0;
            of(pD, mio::mesh_cad_surface(box, o).mMesh);
            for (const double h : {1.1, 4.0 * octree_step}) {
                o.mTargetSize = h;
                o.mSmoothIterations = 2;
                of(pD, mio::mesh_cad_surface(plate, o).mMesh);
            }
        });
        // Curved elements (v17.16.0): the same two models at orders 2 and 3,
        // their nodes placed on the geometry and every element's Jacobian
        // bounded, against the unrefined rows above at the same sizes.
        row("mesh_cad_surface_curved", [&](MeshDigest* pD) {
            const mio::BrepInfo box = cad_box();
            const mio::BrepInfo plate = cad_plate();
            for (const std::int32_t order : {2, 3}) {
                mio::MeshCadSurfaceOptions o;
                o.mOrder = order;
                o.mTargetSize = octree_step;
                of(pD, mio::mesh_cad_surface(box, o).mMesh);
                for (const double h : {1.1, 4.0 * octree_step}) {
                    o.mTargetSize = h;
                    of(pD, mio::mesh_cad_surface(plate, o).mMesh);
                }
            }
        });
        // A size field (v17.18.0): the unit box squashed to a slab two
        // lattice steps thick, with two cells across its walls, so the first
        // uniform pass, the gap rays, the graded field and the sized edges
        // and faces all run, against mesh_cad_surface at the same step.
        row("mesh_cad_surface_sized", [&](MeshDigest* pD) {
            mio::BrepInfo slab = cad_box();
            for (mio::NurbsPatch& r_p : slab.mPatches)
                for (std::size_t i = 0; i < 4; ++i)
                    r_p.mControlPoints.As<double>()[3 * i + 2] *= 2.0 * octree_step;
            mio::MeshCadSurfaceOptions o;
            o.mTargetSize = octree_step;
            o.mCellsAcrossGaps = 2.0;
            o.mGrading = 1.3;
            of(pD, mio::mesh_cad_surface(slab, o).mMesh);
        });
        // Given sizes (v17.19.0): the unit box at four lattice steps with one
        // face given one step, graded into the rest.
        row("mesh_cad_surface_given_sizes", [&](MeshDigest* pD) {
            const mio::BrepInfo box = cad_box();
            mio::MeshCadSurfaceOptions o;
            o.mTargetSize = 4.0 * octree_step;
            mio::MeshCadSizeSources src;
            src.mFaceSizes = {{1, octree_step}};
            of(pD, mio::mesh_cad_surface(box, o, src).mMesh);
        });
        // A metric source (roadmap 6.10.2): the unit box at four lattice
        // steps, a constant Hessian asking for one step along x alone, so the
        // triangles stretch along y and z.
        row("mesh_cad_surface_metric", [&](MeshDigest* pD) {
            const mio::BrepInfo box = cad_box();
            mio::MeshCadSurfaceOptions o;
            o.mTargetSize = 4.0 * octree_step;
            o.mEdges = false;
            mio::Mesh bg = mio::mesh_cad_surface(box, o).mMesh;
            NDArray hess(mio::DType::Float64, {bg.NumPoints(), 9});
            for (std::size_t i = 0; i < bg.NumPoints(); ++i)
                for (std::size_t k = 0; k < 9; ++k)
                    hess.As<double>()[9 * i + k] = k == 0 ? 8.0 / (octree_step * octree_step) : 0.0;
            bg.AddPointData("hessian", std::move(hess));
            mio::MeshCadSizeSources src;
            src.pMetricBackground = &bg;
            src.mMetricArray = "hessian";
            src.mMetricError = 1.0;
            of(pD, mio::mesh_cad_surface(box, o, src).mMesh);
        });
        // Bilinear patches over z = 0, each from its four corners (u fastest).
        const auto bilinear = [&](const std::vector<std::array<double, 12>>& rCorners) {
            mio::BrepInfo b;
            for (std::size_t f = 0; f < rCorners.size(); ++f) {
                mio::NurbsPatch p;
                p.mDegrees = {1, 1};
                p.mKnots = {{0, 0, 1, 1}, {0, 0, 1, 1}};
                p.mControlPoints = NDArray(mio::DType::Float64, {4, 3});
                p.mWeights = NDArray(mio::DType::Float64, {4});
                for (int i = 0; i < 12; ++i)
                    p.mControlPoints.As<double>()[i] = rCorners[f][static_cast<std::size_t>(i)];
                for (int i = 0; i < 4; ++i)
                    p.mWeights.As<double>()[i] = 1.0;
                b.mPatches.push_back(p);
                mio::BrepFace face;
                face.mId = static_cast<std::int64_t>(f) + 1;
                face.mPatch = static_cast<std::int64_t>(f);
                b.mFaces.push_back(face);
            }
            return b;
        };
        // The discrete reparametrisation (v17.20.0): a patch whose two corner
        // control points coincide, flattened by its conformal map, refined to
        // 25 degrees.
        row("mesh_cad_surface_reparam", [&](MeshDigest* pD) {
            const mio::BrepInfo patch = bilinear({{0, 0, 0, 1, 0, 0, 0, 2, 0, 0, 2, 0}});
            mio::MeshCadSurfaceOptions o;
            o.mTargetSize = 2.0 * octree_step;
            o.mMinAngleDeg = 25.0;
            o.mReparamConditionNumber = 4.0;
            of(pD, mio::mesh_cad_surface(patch, o).mMesh);
        });
        // Virtual faces (v17.20.0): three plates in a row, the middle one a
        // twentieth of the step wide, merged into a neighbour.
        row("mesh_cad_surface_virtual_faces", [&](MeshDigest* pD) {
            const double w = 0.05 * octree_step;
            const mio::BrepInfo strip =
                bilinear({{0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0},
                          {0, 1, 0, 1, 1, 0, 0, 1 + w, 0, 1, 1 + w, 0},
                          {0, 1 + w, 0, 1, 1 + w, 0, 0, 2 + w, 0, 1, 2 + w, 0}});
            mio::MeshCadSurfaceOptions o;
            o.mTargetSize = octree_step;
            o.mMinAngleDeg = 25.0;
            mio::MeshCadSurfaceExtras extras;
            extras.mVirtualFaces = true;
            of(pD, mio::mesh_cad_surface(strip, o, mio::MeshCadSizeSources{}, extras).mMesh);
        });
        // Corner lopping (v17.20.0): a parallelogram with two 30-degree
        // corners, lopped and refined to 20 degrees.
        row("mesh_cad_surface_lop_corners", [&](MeshDigest* pD) {
            const double c = std::sqrt(3.0), sh = 1.0;
            const mio::BrepInfo para = bilinear({{0, 0, 0, 2, 0, 0, c, sh, 0, 2 + c, sh, 0}});
            mio::MeshCadSurfaceOptions o;
            o.mTargetSize = octree_step;
            o.mMinAngleDeg = 20.0;
            mio::MeshCadSurfaceExtras extras;
            extras.mLopCorners = true;
            of(pD, mio::mesh_cad_surface(para, o, mio::MeshCadSizeSources{}, extras).mMesh);
        });
        // Untangling (roadmap 6.6.3): the plate's curved rows again, its
        // folded elements' own nodes moved on the surface before any is
        // straightened.
        row("mesh_cad_surface_untangle", [&](MeshDigest* pD) {
            const mio::BrepInfo plate = cad_plate();
            mio::MeshCadSurfaceExtras extras;
            extras.mUntangle = true;
            for (const std::int32_t order : {2, 3})
                for (const double h : {1.1, 4.0 * octree_step}) {
                    mio::MeshCadSurfaceOptions o;
                    o.mOrder = order;
                    o.mTargetSize = h;
                    of(pD,
                       mio::mesh_cad_surface(plate, o, mio::MeshCadSizeSources{}, extras).mMesh);
                }
        });
        // Quadrilaterals (roadmap 6.8): the box and the plate refined to 25
        // degrees, recombined quad-dominant, and the box all-quad.
        row("mesh_cad_surface_quads", [&](MeshDigest* pD) {
            const mio::BrepInfo box = cad_box();
            const mio::BrepInfo plate = cad_plate();
            mio::MeshCadSurfaceOptions o;
            o.mMinAngleDeg = 25.0;
            mio::MeshCadSurfaceExtras extras;
            extras.mQuads = mio::MeshCadQuads::Dominant;
            o.mTargetSize = octree_step;
            of(pD, mio::mesh_cad_surface(box, o, mio::MeshCadSizeSources{}, extras).mMesh);
            o.mTargetSize = 4.0 * octree_step;
            of(pD, mio::mesh_cad_surface(plate, o, mio::MeshCadSizeSources{}, extras).mMesh);
            extras.mQuads = mio::MeshCadQuads::All;
            o.mTargetSize = octree_step;
            of(pD, mio::mesh_cad_surface(box, o, mio::MeshCadSizeSources{}, extras).mMesh);
        });
        // The same quad-dominant meshes paired greedily (roadmap 6.8.1: the
        // matching is the default).
        row("mesh_cad_surface_quads_greedy", [&](MeshDigest* pD) {
            const mio::BrepInfo box = cad_box();
            const mio::BrepInfo plate = cad_plate();
            mio::MeshCadSurfaceOptions o;
            o.mMinAngleDeg = 25.0;
            mio::MeshCadSurfaceExtras extras;
            extras.mQuads = mio::MeshCadQuads::Dominant;
            extras.mQuadPairs = mio::MeshCadQuadPairs::Greedy;
            o.mTargetSize = octree_step;
            of(pD, mio::mesh_cad_surface(box, o, mio::MeshCadSizeSources{}, extras).mMesh);
            o.mTargetSize = 4.0 * octree_step;
            of(pD, mio::mesh_cad_surface(plate, o, mio::MeshCadSizeSources{}, extras).mMesh);
        });
        // Curved all-quad meshes (roadmap 6.8.3): the box and the plate as
        // quad9, and the plate sized by its gaps at twice the size.
        row("mesh_cad_surface_quad9", [&](MeshDigest* pD) {
            const mio::BrepInfo box = cad_box();
            const mio::BrepInfo plate = cad_plate();
            mio::MeshCadSurfaceOptions o;
            o.mOrder = 2;
            mio::MeshCadSurfaceExtras extras;
            extras.mQuads = mio::MeshCadQuads::All;
            o.mTargetSize = octree_step;
            of(pD, mio::mesh_cad_surface(box, o, mio::MeshCadSizeSources{}, extras).mMesh);
            o.mTargetSize = 4.0 * octree_step;
            of(pD, mio::mesh_cad_surface(plate, o, mio::MeshCadSizeSources{}, extras).mMesh);
            o.mOrder = 1;
            o.mCellsAcrossGaps = 2.0;
            of(pD, mio::mesh_cad_surface(plate, o, mio::MeshCadSizeSources{}, extras).mMesh);
        });
        // Back onto the CAD (roadmap 6.10.1): the plate's mesh lifted off its
        // plane and moved in it, projected back onto its face and edges.
        row("project_to_cad", [&](MeshDigest* pD) {
            const mio::BrepInfo plate = cad_plate();
            mio::MeshCadSurfaceOptions o;
            o.mTargetSize = octree_step;
            const mio::Mesh m = mio::mesh_cad_surface(plate, o).mMesh;
            mio::Mesh off = mio::detail::clone_mesh(m);
            mio::NDArray p =
                mio::NDArray::Uninit(mio::DType::Float64, {m.NumPoints(), std::size_t{3}});
            const double* src = m.Points().As<double>();
            for (std::size_t i = 0; i < m.NumPoints(); ++i) {
                p.As<double>()[3 * i] = src[3 * i] + 0.01 * std::sin(double(i));
                p.As<double>()[3 * i + 1] = src[3 * i + 1] + 0.01 * std::cos(double(i));
                p.As<double>()[3 * i + 2] = src[3 * i + 2] + 0.05 * std::sin(3.0 * double(i));
            }
            off.AssignPoints(std::move(p));
            of(pD, mio::project_to_cad(off, plate).mMesh);
        });
        // Boundary layers (roadmap 6.9): four layers grown out of the box's
        // surface and into its all-quad one.
        row("boundary_layer", [&](MeshDigest* pD) {
            const mio::BrepInfo box = cad_box();
            mio::MeshCadSurfaceOptions o;
            o.mTargetSize = octree_step;
            mio::BoundaryLayerOptions b;
            b.mFirstHeight = 0.05 * octree_step;
            b.mNumLayers = 4;
            of(pD, mio::boundary_layer(mio::mesh_cad_surface(box, o).mMesh, b).mMesh);
            mio::MeshCadSurfaceExtras ex;
            ex.mQuads = mio::MeshCadQuads::All;
            b.mReverse = true;
            of(pD, mio::boundary_layer(
                       mio::mesh_cad_surface(box, o, mio::MeshCadSizeSources{}, ex).mMesh, b)
                       .mMesh);
        });
        // Tetrahedra filling the box's skin (roadmap 6.7), only where the
        // Netgen backend is built in; its calls are serialised, so the digest
        // is the same at every thread count.
        if (mio::tetrahedralize_has_netgen())
            row("tetrahedralize", [&](MeshDigest* pD) {
                const mio::BrepInfo box = cad_box();
                mio::MeshCadSurfaceOptions o;
                o.mTargetSize = octree_step;
                mio::TetrahedralizeOptions t;
                t.mBackend = mio::TetrahedralizeBackend::Netgen;
                t.mMaxSize = octree_step;
                of(pD, mio::tetrahedralize(mio::mesh_cad_surface(box, o).mMesh, t).mMesh);
            });
        // The same skin through the native octree backend, always built.
        row("tetrahedralize_octree", [&](MeshDigest* pD) {
            const mio::BrepInfo box = cad_box();
            mio::MeshCadSurfaceOptions o;
            o.mTargetSize = octree_step;
            mio::TetrahedralizeOptions t;
            t.mBackend = mio::TetrahedralizeBackend::Octree;
            of(pD, mio::tetrahedralize(mio::mesh_cad_surface(box, o).mMesh, t).mMesh);
        });
        row("tetrahedralize_native", [&](MeshDigest* pD) {
            const mio::BrepInfo box = cad_box();
            mio::MeshCadSurfaceOptions o;
            o.mTargetSize = 2.0 * octree_step;
            mio::TetrahedralizeOptions t;
            t.mBackend = mio::TetrahedralizeBackend::Named;
            t.mProvider = "native";
            of(pD, mio::tetrahedralize(mio::mesh_cad_surface(box, o).mMesh, t).mMesh);
        });
        row("sample_distance", [&](MeshDigest* pD) {
            const NDArray d = mio::sample_distance(surface, jittered->Points());
            if (pD)
                pD->Array(d);
        });
        row("distance_to_surface",
            [&](MeshDigest* pD) { of(pD, mio::distance_to_surface(jittered, surface).mMesh); });
        // Every point of the graded cube against its own graded skin.
        row("distance_to_surface_graded", [&](MeshDigest* pD) {
            of(pD, mio::distance_to_surface(graded, graded_surface).mMesh);
        });
        // The accelerator alone (roadmap §3.3.1.2): the tree and the normal
        // tables of a surface's triangle soup, per call. The soup is made
        // once, by the hashed warm-up call, so it is outside the timed runs.
        // In hash mode the digest also walks the tree -- every node's box and
        // range, and the leaf order -- so a change of its layout cannot hide
        // behind the tables. (A bucket grid until ABI 40, roadmap 5.3: the
        // digest changed with it.)
        std::optional<mio::detail::TriangleSoup> distance_soup;
        row("distance_build", [&](MeshDigest* pD) {
            if (!distance_soup)
                distance_soup = mio::detail::build_triangle_soup(surface, "");
            const mio::detail::DistanceQuery q =
                mio::detail::build_distance_query(*distance_soup, mio::SurfaceDistanceOptions{});
            if (!pD)
                return;
            pD->Bytes(q.mFaceNormal.data(), q.mFaceNormal.size() * sizeof(mio::detail::Vec3));
            pD->Bytes(q.mVertexNormal.data(), q.mVertexNormal.size() * sizeof(mio::detail::Vec3));
            pD->Bytes(q.mEdgeOfCorner.data(), q.mEdgeOfCorner.size() * sizeof(std::int64_t));
            pD->Bytes(q.mEdgeNormals.data(), q.mEdgeNormals.size() * sizeof(mio::detail::Vec3));
            pD->Bytes(q.mBvh.mOrder.data(), q.mBvh.mOrder.size() * sizeof(std::int64_t));
            for (const mio::detail::SurfaceBvhNode& rNode : q.mBvh.mNodes) {
                pD->Bytes(rNode.mLo.data(), sizeof(double) * 3);
                pD->Bytes(rNode.mHi.data(), sizeof(double) * 3);
                pD->U64(static_cast<std::uint64_t>(rNode.mBegin));
                pD->U64(static_cast<std::uint64_t>(rNode.mCount));
                pD->U64(static_cast<std::uint64_t>(rNode.mRight));
            }
        });
        // The nearest point from every point of a mesh to a skin through the
        // distance query alone (roadmap 5.3): the accelerator built and
        // searched per call, the soup and the query points made once outside
        // the timed runs, the hits digested as (point, distance, source cell).
        // On the graded cube too, where a uniform grid was at its worst.
        struct ClosestInput {
            mio::detail::TriangleSoup mSoup;
            std::vector<mio::detail::Vec3> mPoints;
        };
        const auto closest_input = [](const Mesh& rSkin, const Mesh& rQueries) {
            ClosestInput in{mio::detail::build_triangle_soup(rSkin, ""), {}};
            const NDArray& pts = rQueries.Points();
            const std::size_t dim = rQueries.PointDim();
            in.mPoints.resize(rQueries.NumPoints());
            for (std::size_t i = 0; i < in.mPoints.size(); ++i)
                for (std::size_t d = 0; d < 3; ++d)
                    in.mPoints[i][d] = d < dim ? mio::detail::read_double(pts, i * dim + d) : 0.0;
            return in;
        };
        std::optional<ClosestInput> closest_uniform, closest_graded;
        const auto closest_row = [&](const char* pOp, std::optional<ClosestInput>& rIn,
                                     const std::function<ClosestInput()>& rMake) {
            row(pOp, [&](MeshDigest* pD) {
                if (!rIn)
                    rIn = rMake();
                const mio::detail::DistanceQuery q =
                    mio::detail::build_distance_query(rIn->mSoup, mio::SurfaceDistanceOptions{});
                const auto hits = mio::detail::query_closest_points(q, rIn->mPoints);
                if (pD)
                    for (const auto& rHit : hits) {
                        pD->Bytes(rHit.mPoint.data(), sizeof(double) * 3);
                        pD->Bytes(&rHit.mDistance, sizeof rHit.mDistance);
                        pD->U64(static_cast<std::uint64_t>(rHit.mSourceCell));
                    }
            });
        };
        closest_row("closest_points", closest_uniform,
                    [&] { return closest_input(surface, jittered); });
        closest_row("closest_points_graded", closest_graded,
                    [&] { return closest_input(graded_surface, graded); });
        row("isosurface", [&](MeshDigest* pD) {
            mio::IsosurfaceOptions o;
            o.mArrayName = "u";
            o.mIsovalues = {0.3, 0.6};
            of(pD, mio::isosurface(with_field, o));
        });
        row("isosurface_dual", [&](MeshDigest* pD) {
            mio::IsosurfaceOptions o;
            o.mArrayName = "u";
            o.mIsovalues = {0.3, 0.6};
            of(pD, mio::isosurface(with_field, o, mio::IsosurfaceMethod::Dual));
        });
        row("slice", [&](MeshDigest* pD) {
            mio::SliceOptions o;
            o.mOrigin = {0.5, 0.45, 0.47};
            o.mNormal = {0.3, 0.2, 1.0};
            of(pD, mio::slice(with_field, o));
        });
        row("linearize", [&](MeshDigest* pD) {
            mio::ConvertCellsOptions o;
            o.mMode = mio::ConvertCellsMode::Linearize;
            of(pD, mio::convert_cells(quadratic, o).mMesh);
        });
        row("interpolate", [&](MeshDigest* pD) {
            mio::InterpolateOptions o;
            o.mMethod = mio::InterpolateMethod::Barycentric;
            o.mExtrapolate = true;
            of(pD, mio::interpolate(with_field, jittered, o));
        });
        row("repair", [&](MeshDigest* pD) { of(pD, mio::repair(surface).mMesh); });
        row("sobolev_deform", [&](MeshDigest* pD) {
            Mesh m = bench_ops_moved(surface, [](std::size_t, double*) {});
            NDArray disp = NDArray::Uninit(DType::Float64, {m.NumPoints(), 3});
            for (std::size_t i = 0; i < m.NumPoints() * 3; ++i)
                disp.As<double>()[i] = 0.01 * static_cast<double>((i * 7) % 13) - 0.06;
            m.AddPointData("d", std::move(disp));
            mio::SobolevOptions o;
            o.mArrayName = "d";
            o.mLengthScale = 2.0 / static_cast<double>(n);
            of(pD, mio::sobolev_deform(m, o).mMesh);
        });
        row("gradient", [&](MeshDigest* pD) {
            mio::GradientOptions o;
            o.mArrayName = "u";
            o.mMethod = mio::GradientMethod::LeastSquares;
            o.mLocation = mio::DataLocation::Point;
            of(pD, mio::gradient(with_field, o).mMesh);
        });
        // Green-Gauss reads each cell's corner connectivity and field values
        // through grad_load_cell, which the least-squares row above does not.
        row("gradient_gg", [&](MeshDigest* pD) {
            mio::GradientOptions o;
            o.mArrayName = "u";
            o.mMethod = mio::GradientMethod::GreenGauss;
            o.mLocation = mio::DataLocation::Point;
            of(pD, mio::gradient(with_field, o).mMesh);
        });
        row("gradient_narrow", [&](MeshDigest* pD) {
            mio::GradientOptions o;
            o.mArrayName = "u";
            o.mMethod = mio::GradientMethod::GreenGauss;
            o.mLocation = mio::DataLocation::Point;
            of(pD, mio::gradient(with_field_narrow, o).mMesh);
        });
        // Green-Gauss on the triangulated surface: the 2-D ring path.
        row("gradient_surface", [&](MeshDigest* pD) {
            Mesh m = bench_ops_moved(surface, [](std::size_t, double*) {});
            NDArray u = NDArray::Uninit(DType::Float64, {m.NumPoints()});
            const double* p = m.Points().As<double>();
            for (std::size_t i = 0; i < m.NumPoints(); ++i)
                u.As<double>()[i] = p[3 * i] * p[3 * i] + p[3 * i + 1] * p[3 * i + 2];
            m.AddPointData("u", std::move(u));
            mio::GradientOptions o;
            o.mArrayName = "u";
            o.mMethod = mio::GradientMethod::GreenGauss;
            o.mLocation = mio::DataLocation::Point;
            of(pD, mio::gradient(m, o).mMesh);
        });
        // The ordered diff of the cube against its jittered twin: every cell
        // block is compared through diff_cell_nodes.
        const auto diff_digest = [](MeshDigest* pD, const mio::DiffReport& rR) {
            if (!pD)
                return;
            const auto f64 = [&](double v) {
                std::uint64_t bits;
                std::memcpy(&bits, &v, sizeof bits);
                pD->U64(bits);
            };
            pD->U64(static_cast<std::uint64_t>(rR.mVerdict));
            f64(rR.mPoints.mMaxAbsError);
            pD->U64(static_cast<std::uint64_t>(rR.mPoints.mNumExceeding));
            for (const mio::BlockDiff& b : rR.mBlocks)
                pD->U64(static_cast<std::uint64_t>(b.mConnMismatchCount));
        };
        row("diff", [&](MeshDigest* pD) { diff_digest(pD, mio::diff(volume, jittered)); });
        row("diff_narrow",
            [&](MeshDigest* pD) { diff_digest(pD, mio::diff(volume_narrow, jittered_narrow)); });
        row("refine_narrow", [&](MeshDigest* pD) {
            auto r = mio::refine(volume_narrow);
            of(pD, r.mMesh);
            if (pD)
                pD->Array(r.mPointMap);
        });
        row("linearize_narrow", [&](MeshDigest* pD) {
            mio::ConvertCellsOptions o;
            o.mMode = mio::ConvertCellsMode::Linearize;
            of(pD, mio::convert_cells(quadratic_narrow, o).mMesh);
        });
        row("elevate_narrow", [&](MeshDigest* pD) {
            mio::ConvertCellsOptions o;
            o.mMode = mio::ConvertCellsMode::Elevate;
            auto r = mio::convert_cells(volume_narrow, o);
            of(pD, r.mMesh);
            if (pD) {
                pD->Array(r.mPointMap);
                pD->Arrays(r.mCellMaps);
            }
        });
        // Roadmap 5.1.5: a row for each operation that had none, so the
        // determinism check and the instruction gate see a change to it. Each
        // runs on the tier's cube, its surface or its points, with the options
        // a user would pass first; the digest covers the returned mesh and the
        // result's counters and measures.
        const auto f64 = [](MeshDigest* pD, double v) {
            if (pD)
                pD->Bytes(&v, sizeof v);
        };
        const auto i64 = [](MeshDigest* pD, std::int64_t v) {
            if (pD)
                pD->U64(static_cast<std::uint64_t>(v));
        };
        const auto doubles = [](MeshDigest* pD, const auto& rV) {
            if (pD && !rV.empty())
                pD->Bytes(rV.data(), rV.size() * sizeof rV[0]);
        };
        // An offset off the lattice planes, so no cutting plane holds a point.
        const double off = 0.5 + 0.3 * h;
        // The surface's points with no cells: the point-cloud rows' input.
        const BenchLazyMesh cloud([&] {
            NDArray pts = NDArray::Uninit(DType::Float64, {surface.NumPoints(), 3});
            std::memcpy(pts.Data(), surface.Points().Data(), pts.Nbytes());
            Mesh m;
            m.AssignPoints(std::move(pts));
            return m;
        });
        // The cube with a velocity, a cell flux, a smooth displacement, a
        // symmetric stress tensor and a diagonal metric tensor per point.
        const BenchLazyMesh with_tensors([&] {
            Mesh m = bench_ops_moved(volume, [](std::size_t, double*) {});
            const std::size_t np = m.NumPoints();
            const double* p = m.Points().As<double>();
            NDArray vel = NDArray::Uninit(DType::Float64, {np, 3});
            NDArray disp = NDArray::Uninit(DType::Float64, {np, 3});
            NDArray stress = NDArray::Uninit(DType::Float64, {np, 6});
            NDArray metric = NDArray::Uninit(DType::Float64, {np, 6});
            const double inv_h2 = 1.0 / (h * h);
            for (std::size_t i = 0; i < np; ++i) {
                const double x = p[3 * i], y = p[3 * i + 1], z = p[3 * i + 2];
                double* v = vel.As<double>() + 3 * i;
                v[0] = -y + 0.5;
                v[1] = x - 0.5;
                v[2] = 0.1 * z;
                double* d = disp.As<double>() + 3 * i;
                const double s =
                    0.05 * h * std::sin(3.0 * x) * std::sin(3.0 * y) * std::sin(3.0 * z);
                d[0] = s;
                d[1] = 0.5 * s;
                d[2] = -s;
                double* t = stress.As<double>() + 6 * i;
                t[0] = 1.0 + x;
                t[1] = 2.0 - y;
                t[2] = 0.5 + z * z;
                t[3] = 0.1 * x * y;
                t[4] = 0.2 * y * z;
                t[5] = 0.3 * z * x;
                // m11 m21 m22 m31 m32 m33: finer towards the origin corner.
                double* q = metric.As<double>() + 6 * i;
                const double g = inv_h2 * (1.0 + 3.0 * (1.0 - x));
                q[0] = g;
                q[1] = 0.0;
                q[2] = g;
                q[3] = 0.0;
                q[4] = 0.0;
                q[5] = g;
            }
            m.AddPointData("velocity", std::move(vel));
            m.AddPointData("d", std::move(disp));
            m.AddPointData("stress", std::move(stress));
            m.AddPointData("m", std::move(metric));
            const std::size_t nc = m.Cells(0).NumCells();
            NDArray flux = NDArray::Uninit(DType::Float64, {nc, 3});
            for (std::size_t c = 0; c < 3 * nc; ++c)
                flux.As<double>()[c] = std::sin(0.01 * static_cast<double>(c));
            std::vector<NDArray> blocks;
            blocks.push_back(std::move(flux));
            m.AddCellData("flux", std::move(blocks));
            return m;
        });
        row("clip", [&](MeshDigest* pD) {
            mio::ClipOptions o;
            o.mOrigin = {off, off, off};
            o.mNormal = {0.3, 0.2, 1.0};
            auto r = mio::clip(surface, o);
            of(pD, r.mMesh);
            i64(pD, r.mNumCapTriangles);
        });
        row("silhouette", [&](MeshDigest* pD) {
            mio::SilhouetteOptions o;
            o.mNormal = {1.0, 1.0, 1.0};
            auto r = mio::silhouette(surface, o);
            of(pD, r.mMesh);
            i64(pD, r.mNumLoops);
        });
        // A chained section of the surface, for fit_curves.
        const BenchLazyMesh section([&] {
            mio::SliceOptions o;
            o.mOrigin = {off, off, off};
            o.mNormal = {0.0, 0.0, 1.0};
            o.mChain = true;
            return mio::slice(surface, o);
        });
        row("fit_curves", [&](MeshDigest* pD) {
            auto r = mio::fit_curves(section);
            of(pD, r.mMesh);
            i64(pD, static_cast<std::int64_t>(r.mPieces.size()));
            f64(pD, r.mMaxResidual);
        });
        row("intrinsic_delaunay", [&](MeshDigest* pD) {
            auto r = mio::intrinsic_delaunay(surface);
            if (pD) {
                pD->U64(static_cast<std::uint64_t>(r.mNumFlips));
                pD->U64(static_cast<std::uint64_t>(r.mNumNegativeBefore));
            }
            for (const double v : r.mLaplacian.mValues)
                f64(pD, v);
            for (const std::int64_t v : r.mLaplacian.mIndices)
                i64(pD, v);
        });
        row("geodesic", [&](MeshDigest* pD) {
            mio::GeodesicOptions o;
            o.mSources = {0};
            auto r = mio::geodesic_distance(surface, o);
            of(pD, r.mMesh);
            if (pD) {
                pD->U64(static_cast<std::uint64_t>(r.mHeatIterations));
                pD->U64(static_cast<std::uint64_t>(r.mPoissonIterations));
            }
        });
        for (const auto coarsening :
             {mio::MultiscaleCoarsening::Bistride, mio::MultiscaleCoarsening::Decimate}) {
            const bool bistride = coarsening == mio::MultiscaleCoarsening::Bistride;
            row(bistride ? "multiscale_graph" : "multiscale_graph_decimate", [&](MeshDigest* pD) {
                mio::MultiscaleGraphOptions o;
                o.mCoarsening = coarsening;
                auto g = mio::multiscale_graph(bistride ? volume : surface, o);
                if (!pD)
                    return;
                for (const auto& level : g.mLevels)
                    for (const NDArray* p_array : {&level.mEdgeIndex, &level.mEdgeFeatures,
                                                   &level.mIndptr, &level.mIndices, &level.mWeights})
                        pD->Array(*p_array);
            });
        }
        row("streamlines", [&](MeshDigest* pD) {
            mio::StreamlinesOptions o;
            o.mArray = "velocity";
            o.mSeeds = 40;
            auto r = mio::streamlines(with_tensors, o);
            of(pD, r.mMesh);
            i64(pD, r.mNumLines);
        });
        row("parameterize", [&](MeshDigest* pD) {
            auto r = mio::parameterize(surface, {});
            of(pD, r.mMesh);
            i64(pD, r.mNumCharts);
        });
        row("parameterize_slim", [&](MeshDigest* pD) {
            mio::ParameterizeOptions o;
            o.mMethod = mio::ParameterizeMethod::Slim;
            o.mPackMethod = mio::PackMethod::Skyline;
            auto r = mio::parameterize(surface, o);
            of(pD, r.mMesh);
            f64(pD, r.mDistortion);
        });
        // The surface with its UV charts and a point field, for bake_texture.
        const BenchLazyMesh charted([&] {
            Mesh m = mio::parameterize(surface, {}).mMesh;
            NDArray u = NDArray::Uninit(DType::Float64, {m.NumPoints()});
            const double* p = m.Points().As<double>();
            for (std::size_t i = 0; i < m.NumPoints(); ++i)
                u.As<double>()[i] = p[3 * i] * p[3 * i] + p[3 * i + 1] * p[3 * i + 2];
            m.AddPointData("u", std::move(u));
            return m;
        });
        row("bake_texture", [&](MeshDigest* pD) {
            mio::BakeTextureOptions o;
            o.mArray = "u";
            o.mWidth = 256;
            o.mHeight = 256;
            auto r = mio::bake_texture(charted, o);
            if (pD)
                pD->Array(r.mImage);
        });
        row("hull", [&](MeshDigest* pD) {
            auto r = mio::convex_hull(jittered);
            of(pD, r.mMesh);
            f64(pD, r.mVolume);
        });
        // The jittered cube's points on its bottom face, for the planar
        // Delaunay triangulation.
        const BenchLazyMesh bottom([&] {
            const Mesh& rJ = jittered;
            const double* p = rJ.Points().As<double>();
            std::vector<double> kept;
            for (std::size_t i = 0; i < rJ.NumPoints(); ++i)
                if (p[3 * i + 2] <= 0.0)
                    kept.insert(kept.end(), p + 3 * i, p + 3 * i + 3);
            NDArray pts = NDArray::Uninit(DType::Float64, {kept.size() / 3, 3});
            std::memcpy(pts.Data(), kept.data(), pts.Nbytes());
            Mesh m;
            m.AssignPoints(std::move(pts));
            return m;
        });
        row("delaunay_2d", [&](MeshDigest* pD) {
            auto r = mio::delaunay_2d(bottom);
            of(pD, r.mMesh);
            i64(pD, r.mNumDuplicates);
        });
        row("delaunay_2d_refined", [&](MeshDigest* pD) {
            mio::Delaunay2dOptions o;
            o.mMinAngle = 25.0;
            auto r = mio::delaunay_2d(bottom, o);
            of(pD, r.mMesh);
            i64(pD, r.mNumAdded);
        });
        row("delaunay_3d", [&](MeshDigest* pD) {
            auto r = mio::delaunay_3d(jittered);
            of(pD, r.mMesh);
            i64(pD, r.mNumHullFacets);
        });
        row("deviation", [&](MeshDigest* pD) {
            auto r = mio::deviation(inflated, surface);
            of(pD, r.mMesh);
            f64(pD, r.mRms);
            doubles(pD, r.mHistogramCounts);
        });
        row("eigenmodes", [&](MeshDigest* pD) {
            auto r = mio::laplacian_eigenmodes(surface);
            of(pD, r.mMesh);
            doubles(pD, r.mEigenvalues);
            i64(pD, r.mIterations);
        });
        row("registration", [&](MeshDigest* pD) {
            // Point-to-point ICP from the identity: the shift is a few
            // lattice steps, which the default start recovers.
            auto r = mio::register_rigid(shifted, surface);
            doubles(pD, r.mMatrix);
            f64(pD, r.mRms);
            i64(pD, r.mIterations);
        });
        row("register_landmarks", [&](MeshDigest* pD) {
            std::vector<std::array<double, 3>> a(surface.NumPoints()), b(surface.NumPoints());
            std::memcpy(a.data(), surface.Points().Data(), a.size() * sizeof a[0]);
            std::memcpy(b.data(), shifted->Points().Data(), b.size() * sizeof b[0]);
            auto r = mio::register_landmarks(a, b);
            doubles(pD, r.mMatrix);
            doubles(pD, r.mResiduals);
        });
        row("point_normals", [&](MeshDigest* pD) {
            auto r = mio::estimate_normals(cloud);
            of(pD, r.mMesh);
            i64(pD, r.mNumComponents);
        });
        row("reconstruct_surface", [&](MeshDigest* pD) {
            auto r = mio::reconstruct_surface(cloud);
            of(pD, r.mMesh);
            i64(pD, r.mNumLatticePoints);
        });
        row("reconstruct_poisson", [&](MeshDigest* pD) {
            mio::ReconstructSurfaceOptions o;
            o.mMethod = mio::ReconstructMethod::ScreenedPoisson;
            auto r = mio::reconstruct_surface(cloud, o);
            of(pD, r.mMesh);
            f64(pD, r.mIsoValue);
        });
        row("reconstruct_pivot", [&](MeshDigest* pD) {
            mio::ReconstructSurfaceOptions o;
            o.mMethod = mio::ReconstructMethod::BallPivoting;
            auto r = mio::reconstruct_surface(cloud, o);
            of(pD, r.mMesh);
            i64(pD, r.mNumUnused);
        });
        row("offset_surface", [&](MeshDigest* pD) {
            mio::OffsetSurfaceOptions o;
            o.mDistance = 0.5 * h;
            of(pD, mio::offset_surface(surface, o).mMesh);
        });
        row("thicken", [&](MeshDigest* pD) {
            mio::ThickenOptions o;
            o.mThickness = 0.5 * h;
            of(pD, mio::thicken(surface, o).mMesh);
        });
        // The surface with a copy shrunk to a fiftieth of its size beside it:
        // one island below remove_islands' default diagonal.
        const BenchLazyMesh islands([&] {
            const Mesh speck = bench_ops_moved(surface, [](std::size_t, double* pP) {
                for (int d = 0; d < 3; ++d)
                    pP[d] = 1.5 + 0.02 * pP[d];
            });
            mio::MergeOptions o;
            o.source_tag = false;
            return mio::merge({&surface, &speck}, o).mMesh;
        });
        row("remove_islands", [&](MeshDigest* pD) {
            auto r = mio::remove_islands(islands);
            of(pD, r.mMesh);
            i64(pD, r.mNumComponents);
        });
        row("tessellate", [&](MeshDigest* pD) {
            mio::TessellateOptions o;
            o.mLevels = 1;
            of(pD, mio::tessellate(quadratic, o).mMesh);
        });
        // The cube with every 50th interior point pushed 1.5 lattice steps
        // along a diagonal, which inverts cells of its star.
        const BenchLazyMesh tangled([&] {
            return bench_ops_moved(volume, [&](std::size_t i, double* pP) {
                if (i % 50 != 7)
                    return;
                for (int d = 0; d < 3; ++d)
                    if (pP[d] <= 0.0 || pP[d] >= 1.0)
                        return;
                for (int d = 0; d < 3; ++d)
                    pP[d] += (d == 1 ? -1.5 : 1.5) * h;
            });
        });
        row("untangle", [&](MeshDigest* pD) {
            auto r = mio::untangle(tangled);
            of(pD, r.mMesh);
            if (pD) {
                pD->U64(static_cast<std::uint64_t>(r.mNumInvertedAfter));
                pD->U64(static_cast<std::uint64_t>(r.mMoves));
            }
        });
        // Curved cells, sweeps and clean-up (roadmap 16). The quadratic cube
        // with every 200th inner point thrown 0.4 of a step along a diagonal.
        const BenchLazyMesh curved_folds([&] {
            return bench_ops_moved(quadratic, [&](std::size_t i, double* pP) {
                if (i % 200 != 7)
                    return;
                for (int d = 0; d < 3; ++d)
                    if (pP[d] <= 0.0 || pP[d] >= 1.0)
                        return;
                for (int d = 0; d < 3; ++d)
                    pP[d] += (d == 1 ? -0.4 : 0.4) * h;
            });
        });
        row("check_curved_jacobian", [&](MeshDigest* pD) {
            auto r = mio::check_curved_jacobian(curved_folds);
            of(pD, r.mMesh);
            i64(pD, r.mNumInvalid);
        });
        row("untangle_curved", [&](MeshDigest* pD) {
            auto r = mio::untangle_curved(curved_folds);
            of(pD, r.mMesh);
            i64(pD, r.mNumInvalidAfter);
        });
        // A square carried round a trefoil wide enough for it.
        const auto side = static_cast<std::int64_t>(n);
        row("sweep_path", [&](MeshDigest* pD) {
            mio::SweepPathOptions o;
            const std::size_t stations = 8 * n;
            for (std::size_t i = 0; i < stations; ++i) {
                const double t =
                    2.0 * std::acos(-1.0) * static_cast<double>(i) / static_cast<double>(stations);
                o.mRailPoints.push_back({4.0 * (std::sin(t) + 2.0 * std::sin(2.0 * t)),
                                         4.0 * (std::cos(t) - 2.0 * std::cos(2.0 * t)),
                                         -4.0 * std::sin(3.0 * t)});
            }
            o.mClosed = true;
            auto r = mio::sweep_path(mio::rectangle({side, side}), o);
            of(pD, r.mSweep.mMesh);
            f64(pD, r.mHolonomyDeg);
        });
        row("loft", [&](MeshDigest* pD) {
            std::vector<Mesh> sections;
            for (int k = 0; k < 4; ++k)
                sections.push_back(
                    bench_ops_moved(mio::rectangle({side, side}), [&](std::size_t, double* pP) {
                        const double scale = 1.0 + 0.3 * (k % 2);
                        pP[0] = scale * pP[0] + 0.2 * k * k;
                        pP[1] *= scale;
                        pP[2] = k;
                    }));
            mio::LoftOptions o;
            o.mSubdivisionsPerSpan = static_cast<std::int32_t>(n);
            of(pD,
               mio::loft({&sections[0], &sections[1], &sections[2], &sections[3]}, o).mSweep.mMesh);
        });
        // The skin of a block of hexahedra with its bottom and top named and
        // the block bent.
        const BenchLazyMesh caps([&] {
            const Mesh skin = mio::extract_surface(mio::box({side, side, side}));
            const double* p = skin.Points().As<double>();
            const std::int64_t* c = skin.Cells(0).Conn().As<std::int64_t>();
            std::array<std::vector<std::int64_t>, 2> ids;
            for (std::size_t f = 0; f < skin.Cells(0).NumCells(); ++f)
                for (std::size_t k = 0; k < 2; ++k) {
                    bool all = true;
                    for (std::size_t i = 0; i < 4; ++i)
                        all = all && p[3 * c[4 * f + i] + 2] == static_cast<double>(k);
                    if (all)
                        ids[k].push_back(static_cast<std::int64_t>(f));
                }
            Mesh m = bench_ops_moved(skin, [](std::size_t, double* pP) {
                const double z = pP[2];
                pP[0] += z * z;
                pP[2] = 3.0 * z + 0.3 * z * pP[0] * pP[1];
            });
            const std::array<const char*, 2> names{"source", "target"};
            for (std::size_t k = 0; k < 2; ++k) {
                NDArray e = NDArray::Uninit(DType::Int64, {ids[k].size()});
                std::memcpy(e.Data(), ids[k].data(), e.Nbytes());
                m.AddRegion({names[k], mio::RegionKind::Cell, std::move(e)});
            }
            return m;
        });
        row("sweep_hex", [&](MeshDigest* pD) { of(pD, mio::sweep_hex(caps).mMesh); });
        // A square of quads, every 7th split into a doublet.
        const BenchLazyMesh doublets([&] {
            const Mesh grid = mio::rectangle({4 * side, 4 * side});
            const double* p = grid.Points().As<double>();
            std::vector<double> pts(p, p + 3 * grid.NumPoints());
            const std::int64_t* c = grid.Cells(0).Conn().As<std::int64_t>();
            std::vector<std::int64_t> conn;
            for (std::size_t q = 0; q < grid.Cells(0).NumCells(); ++q) {
                const std::int64_t* v = c + 4 * q;
                if (q % 7 != 3) {
                    conn.insert(conn.end(), v, v + 4);
                    continue;
                }
                const auto m = static_cast<std::int64_t>(pts.size() / 3);
                for (int d = 0; d < 3; ++d)
                    pts.push_back(0.5 * (p[3 * v[0] + d] + p[3 * v[2] + d]));
                conn.insert(conn.end(), {v[0], v[1], v[2], m, v[0], m, v[2], v[3]});
            }
            return bench_ops_flat_mesh(pts, "quad", conn, 4);
        });
        row("clean_quads", [&](MeshDigest* pD) {
            auto r = mio::clean_quads(doublets);
            of(pD, r.mMesh);
            i64(pD, r.mNumDoublets);
        });
        row("pillow_hex",
            [&](MeshDigest* pD) { of(pD, mio::pillow_hex(mio::box({side, side, side})).mMesh); });
        // Quadratic layers from the quadratic cube's skin.
        row("boundary_layer_curved", [&](MeshDigest* pD) {
            mio::BoundaryLayerOptions o;
            o.mFirstHeight = 0.05 * h;
            of(pD, mio::boundary_layer(mio::extract_surface(quadratic), o).mMesh);
        });
        row("check_tetrahedra", [&](MeshDigest* pD) {
            auto r = mio::check_tetrahedra(tangled);
            if (pD) {
                pD->U64(static_cast<std::uint64_t>(r.mNumInverted));
                pD->U64(static_cast<std::uint64_t>(r.mNumOverlaps));
            }
            f64(pD, r.mMinVolume);
        });
        // The cube held at x = 0, its far side turned an eighth about x: ten
        // steps of the local and the global one, on one factorization.
        const auto arap = [&](const Mesh& rMesh, MeshDigest* pD) {
            mio::ArapOptions o;
            o.mMaxIterations = 10;
            o.mTolerance = 0.0;
            const double* p = rMesh.Points().As<double>();
            const double c = std::sqrt(0.5);
            for (std::size_t i = 0; i < rMesh.NumPoints(); ++i) {
                const double x = p[3 * i];
                const double y = p[3 * i + 1] - 0.5;
                const double z = p[3 * i + 2] - 0.5;
                if (x < 0.25 * h)
                    o.mFixedPoints.push_back(static_cast<std::int64_t>(i));
                if (x > 1.0 - 0.25 * h) {
                    o.mHandlePoints.push_back(static_cast<std::int64_t>(i));
                    const double to[3] = {x, 0.5 + c * (y - z), 0.5 + c * (y + z)};
                    o.mHandlePositions.insert(o.mHandlePositions.end(), to, to + 3);
                }
            }
            auto r = mio::deform_arap(rMesh, o);
            of(pD, r.mMesh);
            f64(pD, r.mEnergy);
        };
        row("deform_arap", [&](MeshDigest* pD) { arap(surface, pD); });
        // The volume's factor fills as n^4 with the cube's n^3 points: S and M.
        if (tier == "S" || tier == "M")
            row("deform_arap_volume", [&](MeshDigest* pD) { arap(volume, pD); });
        // A pyramid of small tiles, in memory, so that tier S has several levels.
        row("tile", [&](MeshDigest* pD) {
            mio::TileOptions o;
            o.mMaxTriangles = tier == "S" ? 512 : 16384;
            const auto r = mio::tile_files(surface, o);
            if (pD) {
                for (const auto& f : r.mFiles) {
                    pD->Str(f.mPath);
                    pD->Bytes(f.mBytes.data(), f.mBytes.size());
                }
            }
        });
        // A cage of 192 triangles about the cube, sheared.
        const BenchLazyMesh cage([&] {
            return bench_ops_moved(mio::extract_surface(bench_ops_tet_cube(4)),
                                   [](std::size_t, double* pP) {
                                       for (int d = 0; d < 3; ++d)
                                           pP[d] = 0.5 + 1.2 * (pP[d] - 0.5);
                                   });
        });
        const BenchLazyMesh cage_moved([&] {
            return bench_ops_moved(cage,
                                   [](std::size_t, double* pP) { pP[0] += 0.3 * pP[2] * pP[2]; });
        });
        row("deform_cage",
            [&](MeshDigest* pD) { of(pD, mio::deform_cage(volume, cage, cage_moved, {}).mMesh); });
        row("deform_cage_green", [&](MeshDigest* pD) {
            mio::CageOptions o;
            o.mCoordinates = mio::CageCoordinates::Green;
            of(pD, mio::deform_cage(volume, cage, cage_moved, o).mMesh);
        });
        row("morph", [&](MeshDigest* pD) {
            mio::MorphOptions o;
            o.mArray = "d";
            o.mFixBoundary = false;
            auto r = mio::morph(with_tensors, o);
            of(pD, r.mMesh);
            i64(pD, r.mIterations);
        });
        row("check_conformity", [&](MeshDigest* pD) {
            auto r = mio::check_conformity(green);
            of(pD, r.mMesh);
            i64(pD, r.mConforming ? 1 : 0);
        });
        const auto report = [](MeshDigest* pD, const mio::DiagnoseReport& rReport) {
            if (pD)
                pD->Str(mio::diagnose_report_json(rReport));
        };
        row("diagnose", [&](MeshDigest* pD) { report(pD, mio::diagnose(surface)); });
        row("diagnose_volume", [&](MeshDigest* pD) { report(pD, mio::diagnose(volume)); });
        // The repair operations, each on the cube with the defect it mends.
        const auto mended = [&](MeshDigest* pD, const auto& rResult) {
            of(pD, rResult.mMesh);
            if (pD)
                pD->Str(mio::repair_step_report_json(rResult));
        };
        // Two copies of the surface, the second moved by `By` along the first `Axes` axes.
        const auto beside = [&](double By, int Axes, bool Weld) {
            const Mesh other = bench_ops_moved(surface, [&](std::size_t, double* pP) {
                for (int d = 0; d < Axes; ++d)
                    pP[d] += By;
            });
            mio::MergeOptions o;
            o.source_tag = false;
            o.weld = Weld;
            return mio::merge({&surface, &other}, o).mMesh;
        };
        const BenchLazyMesh torn([&] { return bench_ops_torn(surface, false); });
        const BenchLazyMesh soup([&] { return bench_ops_torn(surface, true); });
        const BenchLazyMesh touching([&] { return beside(1.0, 1, true); });
        // Not a multiple of the step: cubes whose edges coincide have no cells that cross.
        const BenchLazyMesh overlapping([&] { return beside(0.73, 3, false); });
        const BenchLazyMesh mirrored_half([&] { return bench_ops_half_mirrored(volume); });
        // Every 50th point almost on the next one of its first triangle.
        const BenchLazyMesh needles([&] {
            const NDArray& r_conn = surface.Cells(0).Conn();
            std::vector<std::int64_t> onto(surface.NumPoints(), -1);
            for (std::size_t c = 0; c < r_conn.Shape()[0]; ++c) {
                const auto at = [&](std::size_t K) {
                    return mio::detail::read_int(r_conn, 3 * c + K);
                };
                const auto v = static_cast<std::size_t>(at(0));
                if (v % 50 == 23 && onto[v] < 0)
                    onto[v] = at(1);
            }
            const double* p = surface.Points().As<double>();
            return bench_ops_moved(surface, [&](std::size_t I, double* pP) {
                if (onto[I] >= 0)
                    for (int d = 0; d < 3; ++d)
                        pP[d] += 0.999 * (p[3 * onto[I] + d] - pP[d]);
            });
        });
        row("split_non_manifold",
            [&](MeshDigest* pD) { mended(pD, mio::split_non_manifold(touching)); });
        row("fill_holes", [&](MeshDigest* pD) { mended(pD, mio::fill_holes(torn)); });
        row("fix_cell_orientation",
            [&](MeshDigest* pD) { mended(pD, mio::fix_cell_orientation(mirrored_half)); });
        row("stitch", [&](MeshDigest* pD) { mended(pD, mio::stitch(soup)); });
        row("remove_degenerate_faces",
            [&](MeshDigest* pD) { mended(pD, mio::remove_degenerate_faces(needles)); });
        row("resolve_self_intersections",
            [&](MeshDigest* pD) { mended(pD, mio::resolve_self_intersections(overlapping)); });
        row("repair_ladder", [&](MeshDigest* pD) {
            const auto r = mio::repair_ladder(soup);
            of(pD, r.mMesh);
            if (pD)
                pD->Str(mio::repair_ladder_report_json(r));
        });
        row("wrap", [&](MeshDigest* pD) {
            mio::WrapOptions o;
            o.mCellSize = 2.0 * h;
            o.mRelative = false;
            mended(pD, mio::wrap(overlapping, o));
        });
        const auto wrap_with = [&](MeshDigest* pD, auto Set) {
            mio::WrapOptions o;
            o.mCellSize = 2.0 * h;
            o.mRelative = false;
            Set(o);
            mended(pD, mio::wrap(overlapping, o));
        };
        row("wrap_sharp", [&](MeshDigest* pD) {
            wrap_with(pD, [](mio::WrapOptions& rO) {
                rO.mSharpEdges = true;
                rO.mTransferData = true;
            });
        });
        row("wrap_close", [&](MeshDigest* pD) {
            wrap_with(pD, [&](mio::WrapOptions& rO) { rO.mCloseGaps = 6.0 * h; });
        });
        row("wrap_local",
            [&](MeshDigest* pD) { wrap_with(pD, [](mio::WrapOptions& rO) { rO.mLocal = true; }); });
        row("refine_patches", [&](MeshDigest* pD) {
            auto r = mio::refine_patches(segmented);
            of(pD, r.mMesh);
            i64(pD, r.mNumPatches);
        });
        row("measure", [&](MeshDigest* pD) {
            const std::string spec =
                R"({"elements": [{"name": "A", "fit": "plane", "seeds": [[0.5, 0.5, 0.0]]},)"
                R"( {"name": "B", "fit": "plane", "seeds": [[0.5, 0.5, 1.0]]}],)"
                R"( "dimensions": [{"name": "AB", "type": "distance", "between": ["A", "B"]}],)"
                R"( "tolerances": [{"name": "flat_A", "type": "flatness", "feature": "A",)"
                R"( "limit": 0.01}]})";
            auto r = mio::measure(surface, spec);
            of(pD, r.mMesh);
            if (pD)
                pD->Str(r.mReportJson);
        });
        row("auto_align", [&](MeshDigest* pD) {
            auto r = mio::auto_align(shifted);
            of(pD, r.mMesh);
            doubles(pD, r.mMatrix);
        });
        row("select", [&](MeshDigest* pD) {
            mio::SelectOptions o;
            o.mName = "box";
            o.mBox = true;
            o.mBoxLo = {0.0, 0.0, 0.0};
            o.mBoxHi = {off, off, off};
            auto r = mio::select_region(volume, o);
            of(pD, r.mMesh);
            i64(pD, r.mNumSelected);
        });
        // The cube with two overlapping box regions, for edit_regions.
        const BenchLazyMesh two_regions([&] {
            mio::SelectOptions o;
            o.mBox = true;
            o.mName = "a";
            o.mBoxLo = {0.0, 0.0, 0.0};
            o.mBoxHi = {off, off, off};
            Mesh m = mio::select_region(volume, o).mMesh;
            o.mName = "b";
            o.mBoxLo = {0.25, 0.25, 0.25};
            o.mBoxHi = {1.0, 1.0, 1.0};
            return mio::select_region(m, o).mMesh;
        });
        row("edit_regions", [&](MeshDigest* pD) {
            std::vector<mio::RegionEdit> edits(3);
            const mio::RegionOp ops[3] = {mio::RegionOp::Union, mio::RegionOp::Intersection,
                                          mio::RegionOp::Difference};
            const char* names[3] = {"a_or_b", "a_and_b", "a_not_b"};
            for (int k = 0; k < 3; ++k) {
                edits[k].mOp = ops[k];
                edits[k].mInputs = {mio::RegionSelector{"a"}, mio::RegionSelector{"b"}};
                edits[k].mOutputName = names[k];
            }
            of(pD, mio::edit_regions(two_regions, edits));
        });
        row("stats", [&](MeshDigest* pD) {
            auto r = mio::compute_stats(volume);
            f64(pD, r.mTotalArea);
            f64(pD, r.mSignedVolume);
            if (pD)
                pD->Bytes(r.mCentroid, sizeof r.mCentroid);
        });
        // Rays from every point of the volume at its skin, and the jittered
        // points located back in the volume: the digests cover every result.
        row("cast_rays", [&](MeshDigest* pD) {
            const std::vector<double> ray_xyz(
                volume.Points().As<double>(),
                volume.Points().As<double>() + 3 * volume.NumPoints());
            const mio::CastRaysResult r = mio::cast_rays(surface, ray_xyz, {0.3, 0.5, 0.8});
            i64(pD, r.mNumHits);
            doubles(pD, r.mDistance);
            doubles(pD, r.mPoint);
            if (pD)
                pD->Bytes(r.mCell.data(), r.mCell.size() * sizeof r.mCell[0]);
        });
        row("filter_points", [&](MeshDigest* pD) {
            mio::PointFilterOptions o;
            o.mStatisticalK = 8;
            o.mStdRatio = 2.0;
            o.mRadius = 0.15;
            o.mMinNeighbors = 3;
            o.mVoxelSize = 0.04;
            o.mMinDistance = 0.05;
            const mio::PointFilterResult r = mio::filter_points(cloud, o);
            if (pD) {
                pD->U64(static_cast<std::uint64_t>(r.mNumRemovedStatistical));
                pD->U64(static_cast<std::uint64_t>(r.mNumRemovedRadius));
            }
            if (pD) {
                pD->U64(static_cast<std::uint64_t>(r.mNumRemovedVoxel));
                pD->U64(static_cast<std::uint64_t>(r.mNumRemovedPoisson));
            }
            if (pD)
                pD->Bytes(r.mPointMap.data(), r.mPointMap.size() * sizeof r.mPointMap[0]);
        });
        row("locate_points", [&](MeshDigest* pD) {
            const Mesh& jit = jittered;
            const std::vector<double> jit_xyz(jit.Points().As<double>(),
                                              jit.Points().As<double>() + 3 * jit.NumPoints());
            const mio::LocatePointsResult r = mio::locate_points(volume, jit_xyz);
            i64(pD, r.mNumLocated);
            doubles(pD, r.mBarycentric);
            if (pD) {
                pD->Bytes(r.mCell.data(), r.mCell.size() * sizeof r.mCell[0]);
                pD->Bytes(r.mNodes.data(), r.mNodes.size() * sizeof r.mNodes[0]);
            }
        });
        row("mass_properties", [&](MeshDigest* pD) {
            // The tetrahedral cube (volume cells) and its closed skin (a body
            // by the divergence theorem); the digest covers both reports.
            for (const Mesh* pMesh : {&volume, &surface}) {
                const mio::MassPropertiesReport r = mio::mass_properties(*pMesh);
                f64(pD, r.mTotal.mMeasure);
                f64(pD, r.mTotal.mMass);
                if (pD) {
                    pD->Bytes(r.mTotal.mCentre.data(), sizeof r.mTotal.mCentre);
                    pD->Bytes(r.mTotal.mInertia.data(), sizeof r.mTotal.mInertia);
                    pD->Bytes(r.mTotal.mPrincipalMoments.data(), sizeof r.mTotal.mPrincipalMoments);
                }
            }
        });
        row("check_quality", [&](MeshDigest* pD) {
            mio::QualityGateOptions o;
            o.mThresholds = mio::parse_quality_thresholds("scaled_jacobian >= 0.2");
            auto r = mio::check_quality(jittered, o);
            for (const auto& c : r.mChecks) {
                i64(pD, c.mViolations);
                f64(pD, c.mWorst);
            }
        });
        row("colorize", [&](MeshDigest* pD) {
            mio::ColorizeOptions o;
            o.mField = "u";
            of(pD, mio::colorize(with_field, o).mMesh);
        });
        row("coordinates", [&](MeshDigest* pD) {
            mio::CoordinateOptions o;
            o.mOrigin = {0.5, 0.5, 0.0};
            o.mArrays = {"velocity"};
            of(pD, mio::convert_coordinates(with_tensors, o).mMesh);
        });
        row("blend", [&](MeshDigest* pD) {
            mio::BlendOptions o;
            o.mBlendPoints = true;
            of(pD, mio::blend_steps(volume, jittered, 0.5, o));
        });
        row("estimate_error", [&](MeshDigest* pD) {
            mio::ErrorOptions o;
            o.mArrayName = "u";
            o.mMarking = mio::ErrorMarking::Fraction;
            o.mMarkingValue = 0.1;
            auto r = mio::estimate_error(with_field, o);
            of(pD, r.mMesh);
            f64(pD, r.mGlobalError);
        });
        // The indicator of `estimate_error`, and half its global error as
        // the target error_size sizes the cells for.
        double target_error = 0.0;
        const BenchLazyMesh with_error([&] {
            mio::ErrorOptions o;
            o.mArrayName = "u";
            auto r = mio::estimate_error(with_field, o);
            target_error = 0.5 * r.mGlobalError;
            return std::move(r.mMesh);
        });
        row("error_size", [&](MeshDigest* pD) {
            const Mesh& rIn = with_error;  // built first: it sets target_error
            mio::ErrorSizeOptions o;
            o.mTargetError = target_error;
            o.mMinSize = 0.25 * h;
            o.mMaxSize = 4.0 * h;
            of(pD, mio::error_size(rIn, o).mMesh);
        });
        row("metric", [&](MeshDigest* pD) {
            mio::PrepareMetricOptions o;
            o.mArrays = {"m"};
            o.mTargetVertices = static_cast<double>(volume.NumPoints());
            o.mHmin = 0.25 * h;
            o.mHmax = 4.0 * h;
            o.mGradation = 1.3;
            auto r = mio::prepare_metric(with_tensors, o);
            of(pD, r.mMesh);
            i64(pD, r.mNumGraded);
        });
        row("estimate_error_spr", [&](MeshDigest* pD) {
            mio::ErrorOptions o;
            o.mArrayName = "u";
            o.mMethod = mio::ErrorMethod::Spr;
            auto r = mio::estimate_error(with_field, o);
            of(pD, r.mMesh);
            f64(pD, r.mGlobalError);
        });
        row("error_metric", [&](MeshDigest* pD) {
            mio::ErrorMetricOptions o;
            o.mArrayName = "u";
            o.mTargetVertices = static_cast<double>(volume.NumPoints());
            o.mHmin = 0.25 * h;
            o.mHmax = 4.0 * h;
            o.mGradation = 1.3;
            auto r = mio::error_metric(with_field, o);
            of(pD, r.mMesh);
            f64(pD, r.mComplexity);
        });
        // The cube with an array of cells of rotation and strain, its phase off
        // the lattice, so that the zeros fall inside elements.
        const BenchLazyMesh with_cells_of_flow([&] {
            Mesh m = bench_ops_moved(volume, [](std::size_t, double*) {});
            const std::size_t np = m.NumPoints();
            const double* p = m.Points().As<double>();
            NDArray flow = NDArray::Uninit(DType::Float64, {np, 3});
            constexpr double kPi2 = 6.283185307179586;
            for (std::size_t i = 0; i < np; ++i) {
                const double x = kPi2 * (p[3 * i] + 0.103), y = kPi2 * (p[3 * i + 1] + 0.057);
                double* f = flow.As<double>() + 3 * i;
                f[0] = std::sin(x) * std::cos(y);
                f[1] = -std::cos(x) * std::sin(y);
                f[2] = 0.3 * std::sin(kPi2 * (p[3 * i + 2] + 0.071));
            }
            m.AddPointData("flow", std::move(flow));
            return m;
        });
        row("vortex_criteria", [&](MeshDigest* pD) {
            mio::VortexCriteriaOptions o;
            o.mVelocityField = "flow";
            o.mCriteria = mio::kVortexVolumeCriteria |
                          static_cast<std::uint32_t>(mio::VortexCriterion::WallShear);
            auto r = mio::vortex_criteria(with_cells_of_flow, o);
            of(pD, r.mMesh);
            f64(pD, r.mWallForce[0]);
        });
        row("vector_field_topology", [&](MeshDigest* pD) {
            mio::VectorFieldTopologyOptions o;
            o.mArray = "flow";
            auto r = mio::vector_field_topology(with_cells_of_flow, o);
            of(pD, r.mMesh);
            i64(pD, r.mNumSaddles);
            i64(pD, r.mNumSeparatrices);
        });
        const auto matrix = [](MeshDigest* pD, const mio::MeshOperatorResult& rA) {
            if (!pD)
                return;
            pD->Bytes(rA.mIndptr.data(), rA.mIndptr.size() * sizeof(std::int64_t));
            pD->Bytes(rA.mIndices.data(), rA.mIndices.size() * sizeof(std::int64_t));
            pD->Bytes(rA.mValues.data(), rA.mValues.size() * sizeof(double));
        };
        row("dec_operators", [&](MeshDigest* pD) {
            auto r = mio::dec_operators(volume);
            matrix(pD, r.mD0);
            matrix(pD, r.mD1);
            matrix(pD, r.mD2);
            if (pD) {
                pD->Bytes(r.mStar1.data(), r.mStar1.size() * sizeof(double));
                pD->Bytes(r.mStar2.data(), r.mStar2.size() * sizeof(double));
            }
        });
        row("helmholtz_hodge", [&](MeshDigest* pD) {
            mio::HelmholtzHodgeOptions o;
            o.mArray = "flow";
            auto r = mio::helmholtz_hodge(with_cells_of_flow, o);
            of(pD, r.mMesh);
            f64(pD, r.mEnergyHarmonic);
        });
        // Two triangulated unit squares that share no edge: 4n and 3n
        // divisions, cut along opposite diagonals.
        const auto mortar_side = [](std::int64_t Divisions, bool Flip) {
            const std::int64_t w = Divisions + 1;
            NDArray points = NDArray::Uninit(DType::Float64, {static_cast<std::size_t>(w * w), 3});
            NDArray tris = NDArray::Uninit(
                DType::Int64, {static_cast<std::size_t>(2 * Divisions * Divisions), 3});
            double* p = points.As<double>();
            std::int64_t* q = tris.As<std::int64_t>();
            for (std::int64_t j = 0; j < w; ++j)
                for (std::int64_t i = 0; i < w; ++i) {
                    *p++ = static_cast<double>(i) / static_cast<double>(Divisions);
                    *p++ = static_cast<double>(j) / static_cast<double>(Divisions);
                    *p++ = 0.0;
                }
            for (std::int64_t j = 0; j < Divisions; ++j)
                for (std::int64_t i = 0; i < Divisions; ++i) {
                    const std::int64_t a = j * w + i, b = a + 1, c = b + w, d = a + w;
                    if (Flip) {
                        for (const std::int64_t id : {a, d, b, b, d, c})
                            *q++ = id;
                    } else {
                        for (const std::int64_t id : {a, b, c, a, c, d})
                            *q++ = id;
                    }
                }
            Mesh m;
            m.AssignPoints(std::move(points));
            m.AddCellBlock("triangle", std::move(tris));
            return m;
        };
        const BenchLazyMesh mortar_slave(
            [&] { return mortar_side(4 * static_cast<std::int64_t>(n), false); });
        const BenchLazyMesh mortar_master(
            [&] { return mortar_side(3 * static_cast<std::int64_t>(n), true); });
        row("mortar_interface", [&](MeshDigest* pD) {
            auto r = mio::mortar_interface(mortar_slave, mortar_master);
            matrix(pD, r.mD);
            matrix(pD, r.mM);
            matrix(pD, r.mP);
            f64(pD, r.mOverlapArea);
        });
        // Forty snapshots of two travelling waves, from memory: the arithmetic
        // of the modes without the files.
        mio::SnapshotSource waves;
        waves.mNumSteps = 40;
        for (int step = 0; step < 40; ++step)
            waves.mTimes.push_back(0.05 * step);
        waves.mVisit = [&](std::size_t Step, const std::function<void(const Mesh&)>& rUse) {
            Mesh m = bench_ops_moved(volume, [](std::size_t, double*) {});
            const std::size_t np = m.NumPoints();
            const double* p = m.Points().As<double>();
            NDArray wave = NDArray::Uninit(DType::Float64, {np});
            const double t = waves.mTimes[Step];
            for (std::size_t i = 0; i < np; ++i)
                wave.As<double>()[i] = std::sin(6.0 * p[3 * i] - 9.0 * t) +
                                       0.4 * std::cos(4.0 * p[3 * i + 1] + 15.0 * t);
            m.AddPointData("w", std::move(wave));
            rUse(m);
        };
        row("sequence_pod", [&](MeshDigest* pD) {
            mio::SequencePodOptions o;
            o.mField = "w";
            o.mNumModes = 4;
            auto r = mio::sequence_pod(waves, o);
            of(pD, r.mMesh);
        });
        row("sequence_dmd", [&](MeshDigest* pD) {
            mio::SequenceDmdOptions o;
            o.mField = "w";
            auto r = mio::sequence_dmd(waves, o);
            of(pD, r.mMesh);
            i64(pD, r.mRank);
        });
        row("iga_sample", [&](MeshDigest* pD) {
            mio::IgaRefineOptions o;
            o.mSubdivisions = {static_cast<std::int32_t>(n), static_cast<std::int32_t>(n), 1};
            o.mElevate = {1, 1, 0};
            of(pD, mio::iga_sample(mio::iga_refine(cad_box(), o)));
        });
        // A degree-2 NURBS block, refined and cut into Bezier hexahedra.
        const auto nurbs_block = [&]() {
            mio::NurbsPatch p;
            p.mDegrees = {2, 2, 2};
            p.mKnots = {{0, 0, 0, 1, 1, 1}, {0, 0, 0, 1, 1, 1}, {0, 0, 0, 1, 1, 1}};
            p.mControlPoints = mio::NDArray(mio::DType::Float64, {27, 3});
            p.mWeights = mio::NDArray(mio::DType::Float64, {27});
            double* x = p.mControlPoints.As<double>();
            double* w = p.mWeights.As<double>();
            for (std::size_t k = 0; k < 3; ++k)
                for (std::size_t j = 0; j < 3; ++j)
                    for (std::size_t i = 0; i < 3; ++i) {
                        const std::size_t c = i + 3 * (j + 3 * k);
                        x[3 * c] = 0.5 * static_cast<double>(i) + 0.1 * static_cast<double>(j * k);
                        x[3 * c + 1] = 0.5 * static_cast<double>(j) + 0.05 * static_cast<double>(i);
                        x[3 * c + 2] =
                            0.5 * static_cast<double>(k) + 0.02 * static_cast<double>(i * j);
                        w[c] = 1.0 + 0.1 * static_cast<double>((i + j + k) % 3);
                    }
            mio::NurbsInfo info;
            info.mPatches.push_back(std::move(p));
            return info;
        };
        row("iga_closest_point", [&](MeshDigest* pD) {
            mio::NurbsPatch sheet;
            sheet.mDegrees = {3, 3};
            sheet.mKnots = {{0, 0, 0, 0, 1, 1, 1, 1}, {0, 0, 0, 0, 1, 1, 1, 1}};
            sheet.mControlPoints = mio::NDArray(mio::DType::Float64, {16, 3});
            sheet.mWeights = mio::NDArray(mio::DType::Float64, {16});
            for (std::size_t j = 0; j < 4; ++j)
                for (std::size_t i = 0; i < 4; ++i) {
                    double* x = sheet.mControlPoints.As<double>() + 3 * (i + 4 * j);
                    x[0] = static_cast<double>(i);
                    x[1] = static_cast<double>(j);
                    x[2] = 0.3 * static_cast<double>((i * j) % 3) - 0.2 * static_cast<double>(i);
                    sheet.mWeights.As<double>()[i + 4 * j] =
                        1.0 + 0.1 * static_cast<double>((i + j) % 3);
                }
            mio::NurbsInfo info;
            info.mPatches.push_back(std::move(sheet));
            mio::IgaRefineOptions o;
            o.mSubdivisions = {2, 2, 1};
            info = mio::iga_refine(info, o);
            const std::size_t m = 64 * static_cast<std::size_t>(n);
            mio::NDArray q(mio::DType::Float64, {m, 3});
            for (std::size_t i = 0; i < m; ++i) {
                const double a = static_cast<double>(i % 37) / 37.0,
                             b = static_cast<double>(i % 29) / 29.0;
                double* x = q.As<double>() + 3 * i;
                x[0] = -0.2 + 3.4 * a;
                x[1] = -0.2 + 3.4 * b;
                x[2] = 0.7 * std::sin(6.0 * a + 3.0 * b);
            }
            const mio::IgaClosestPoint r = mio::iga_closest_point(info, 0, q);
            doubles(pD, std::vector<double>(r.mParams.As<double>(),
                                            r.mParams.As<double>() + r.mParams.Size()));
            doubles(pD, std::vector<double>(r.mPoints.As<double>(),
                                            r.mPoints.As<double>() + r.mPoints.Size()));
            doubles(pD, std::vector<double>(r.mDistances.As<double>(),
                                            r.mDistances.As<double>() + r.mDistances.Size()));
        });
        row("iga_remove_knots", [&](MeshDigest* pD) {
            mio::IgaRefineOptions o;
            o.mSubdivisions = {static_cast<std::int32_t>(n), static_cast<std::int32_t>(n), 2};
            const mio::NurbsInfo refined = mio::iga_refine(nurbs_block(), o);
            mio::IgaRemoveKnotsReport rep;
            mio::NurbsInfo cut = mio::iga_remove_knots(refined, 0, 0, {}, 0.0, &rep);
            std::int64_t removed = rep.mNumRemoved;
            cut = mio::iga_remove_knots(cut, 0, 1, {}, 0.0, &rep);
            removed += rep.mNumRemoved;
            cut = mio::iga_remove_knots(cut, 0, 2, {}, 0.0, &rep);
            removed += rep.mNumRemoved;
            i64(pD, removed);
            of(pD, mio::iga_sample(cut));
        });
        row("iga_bezier_extract", [&](MeshDigest* pD) {
            mio::IgaRefineOptions o;
            o.mSubdivisions = {static_cast<std::int32_t>(n), static_cast<std::int32_t>(n), 2};
            of(pD, mio::iga_bezier_extract(mio::iga_refine(nurbs_block(), o), 0));
        });
        // The data operations: data only, so points and cells pass through.
        row("data_calc", [&](MeshDigest* pD) {
            mio::DataCalcOptions o;
            o.output = "speed";
            of(pD, mio::data_calc(with_tensors, "norm(velocity)*2+1", o));
        });
        row("data_condition", [&](MeshDigest* pD) {
            mio::DataConditionOptions o;
            o.names = {"velocity", "stress"};
            o.mode = mio::ConditionMode::Normalize;
            of(pD, mio::data_condition(with_tensors, o));
        });
        row("data_info", [&](MeshDigest* pD) {
            auto r = mio::data_info(with_tensors);
            for (const auto& a : r.mArrays) {
                i64(pD, a.mNumValues);
                f64(pD, a.mMin);
                f64(pD, a.mMax);
                f64(pD, a.mMean);
            }
        });
        row("data_manage", [&](MeshDigest* pD) {
            mio::DataManageOptions o;
            o.drop = {{mio::DataLocation::Cell, "flux"}};
            o.rename = {{mio::DataLocation::Point, "velocity", "v"}};
            of(pD, mio::data_manage(with_tensors, o).mMesh);
        });
        row("data_integrate", [&](MeshDigest* pD) {
            auto r = mio::data_integrate(with_tensors);
            for (const auto& a : r.mArrays)
                doubles(pD, a.mDomain.mTotalPerComponent);
        });
        row("tensor_invariants", [&](MeshDigest* pD) {
            mio::TensorInvariantsOptions o;
            o.names = {"stress"};
            of(pD, mio::tensor_invariants(with_tensors, o));
        });
        // The ragged clean and merge of roadmap 5.18: the polyhedron and
        // polygon blocks of `reorder_ragged`, cleaned, and welded onto
        // themselves.
        row("clean_ragged", [&](MeshDigest* pD) {
            auto r = mio::clean(ragged, {});
            of(pD, r.mMesh);
            if (pD) {
                pD->Array(r.mPointMap);
                pD->Arrays(r.mCellMaps);
            }
        });
        row("merge_ragged", [&](MeshDigest* pD) {
            mio::MergeOptions o;
            o.weld = true;
            auto r = mio::merge({&ragged.Get(), &ragged.Get()}, o);
            of(pD, r.mMesh);
            if (pD) {
                pD->Arrays(r.mPointMaps);
                pD->Arrays(r.mCellMaps);
            }
        });
        // The cube's six fitted planes, constrained (perpendicular and
        // parallel families), and the segment-fit-build loop of
        // fit_cad_iterate on the kernel-free backend, two rounds.
        const BenchLazyMesh box_fitted([&] { return mio::fit_primitives(segmented).mMesh; });
        row("constrain_primitives", [&](MeshDigest* pD) {
            auto r = mio::constrain_primitives(box_fitted);
            of(pD, r.mMesh);
            if (pD) {
                pD->U64(static_cast<std::uint64_t>(r.mNumConstrained));
                pD->U64(static_cast<std::uint64_t>(r.mNumGroups));
            }
        });
        // An 8 x 8 grid of tubes, fitted: 64 through holes in one pattern.
        const BenchLazyMesh tubes_fitted([&] {
            const auto around = static_cast<std::int64_t>(4 * n);
            const std::vector<std::size_t> shape{static_cast<std::size_t>(256 * around), 3};
            mio::NDArray points(mio::DType::Float64, shape);
            mio::NDArray quads(mio::DType::Int64, {shape[0], 4});
            double* p = points.As<double>();
            std::int64_t* q = quads.As<std::int64_t>();
            for (std::int64_t t = 0; t < 64; ++t)
                for (std::int64_t ring = 0; ring < 4; ++ring)
                    for (std::int64_t k = 0; k < around; ++k) {
                        // Rings: bottom inner and outer, top outer and inner.
                        const double a = 6.283185307179586 * static_cast<double>(k) /
                                         static_cast<double>(around);
                        const double r = ring == 0 || ring == 3 ? 2.0 : 3.0;
                        *p++ = 10.0 * static_cast<double>(t % 8) + r * std::cos(a);
                        *p++ = 8.0 * static_cast<double>(t / 8) + r * std::sin(a);
                        *p++ = ring < 2 ? 0.0 : 4.0;
                        const std::int64_t low = (4 * t + ring) * around;
                        const std::int64_t up = (4 * t + (ring + 1) % 4) * around;
                        const std::int64_t k1 = (k + 1) % around;
                        for (const std::int64_t id : {low + k, low + k1, up + k1, up + k})
                            *q++ = id;
                    }
            Mesh tubes;
            tubes.AssignPoints(std::move(points));
            tubes.AddCellBlock("quad", std::move(quads));
            return mio::fit_primitives(mio::segment(tubes).mMesh).mMesh;
        });
        row("recognize_holes", [&](MeshDigest* pD) {
            auto r = mio::recognize_holes(tubes_fitted);
            of(pD, r.mMesh);
            if (pD) {
                pD->U64(static_cast<std::uint64_t>(r.mNumClassified));
                pD->U64(static_cast<std::uint64_t>(r.mNumBosses));
            }
            i64(pD, static_cast<std::int64_t>(r.mPatterns.size()));
        });
        row("fit_cad_iterate", [&](MeshDigest* pD) {
            mio::FitCadIterateOptions o;
            o.mFitCad.mBackend = mio::FitCadBackend::Native;
            o.mMaxRounds = 2;
            auto r = mio::fit_cad_iterate(surface, "", o);
            of(pD, r.mFit.mMesh);
            i64(pD, r.mBestRound);
            i64(pD, static_cast<std::int64_t>(r.mRounds.size()));
        });
        // cut needs the CutCells backend (MESHIOPLUSPLUS_WITH_CUTCELLS).
        if (mio::cut_has_cutcells()) {
            row("cut", [&](MeshDigest* pD) {
                mio::CutOptions o;
                o.mPlanes = {mio::CutPlane{{off, 0.0, 0.0}, {1.0, 0.0, 0.0}}};
                auto r = mio::cut_level_set(volume, o);
                of(pD, r.mMesh);
            });
            row("cut_quadrature", [&](MeshDigest* pD) {
                mio::CutOptions o;
                o.mPlanes = {mio::CutPlane{{off, 0.0, 0.0}, {1.0, 0.0, 0.0}}};
                auto r = mio::cut_quadrature(volume, o);
                of(pD, r.mMesh);
                i64(pD, r.mNumPoints);
            });
        }
    }
    return 0;
}
