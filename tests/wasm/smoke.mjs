// Smoke test for @meshioplusplus/wasm, run in CI (.github/workflows/wasm.yml)
// after every build and usable as a live usage example. Round-trips a
// synthetic mesh through 3 representative formats (VTU binary+zlib, STL
// binary, OBJ ascii) plus a plain-text read, and exercises writeMesh/
// readMesh/convert/numNodesPerCell through the package's own public API
// (src/index.mjs) -- not the raw embind glue -- so this is exactly what a
// real consumer would call.
//
// The package ships two native artifacts: the sequential meshioplusplus_wasm
// and the threaded (OpenMP/pthreads) meshioplusplus_wasm_mt. The full suite
// below runs against the THREADED build (forced with { variant: 'mt' }) so the
// parallel code paths are what CI exercises -- Wasm threads work under Node
// with no cross-origin-isolation headers. A compact sanity block at the very
// end loads the sequential build too, so both artifacts are proven loadable.
//
// Usage: node tests/wasm/smoke.mjs   (after `build/configure-wasm.sh --build`
// has populated src/wasm/dist/meshioplusplus_wasm{,_mt}.{mjs,wasm})
// MESHIOPLUSPLUS_WASM_VARIANT=seq runs the same suite on a sequential-only build.
// MESHIOPLUSPLUS_WASM_VARIANT=64 runs it on the 64-bit artifact (Node 24 or
// later; `configure-wasm.sh --memory64`), next to the sequential one.
//
// The full artifact (roadmap 6.2; `configure-wasm.sh --full`) runs the same
// suite with MESHIOPLUSPLUS_WASM_VARIANT=full (threaded) or full-seq: every
// step holds there too, the capability steps assert the larger set, and the
// full-only steps (STEP/IGES reading, fitCad, zstd/lz4/bzip2, CutCells) run.

import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { loadMeshioPlusPlus } from '../../src/wasm/src/index.mjs';

// 'mt' (default), 'seq', '64', 'full' (the full artifact, threaded) or 'full-seq'.
const requested = process.env.MESHIOPLUSPLUS_WASM_VARIANT ?? 'mt';
const full = requested === 'full' || requested === 'full-seq';
const memory64 = requested === '64';
const variant =
    requested === 'full' ? 'mt' : requested === 'full-seq' || memory64 ? 'seq' : requested;
// The sequential artifact beside the one under test: itself for the 64-bit one.
const seqOptions = memory64 ? { memory64 } : { variant: 'seq', full };
const distBase = full ? 'meshioplusplus_wasm_full' : 'meshioplusplus_wasm';

let failed = false;
function step(name, fn) {
    try {
        fn();
        console.log(`ok - ${name}`);
    } catch (err) {
        failed = true;
        console.error(`NOT OK - ${name}`);
        console.error(err);
    }
}

async function asyncStep(name, fn) {
    try {
        await fn();
        console.log(`ok - ${name}`);
    } catch (err) {
        failed = true;
        console.error(`NOT OK - ${name}`);
        console.error(err);
    }
}

// Loader diagnostics (see doc/wasm.md's "Loading" section): a bad locateFile
// must surface as a catchable MeshioPlusPlusLoadError naming the variant and
// the requested/resolved file, never a bare Emscripten abort escaping the
// Promise chain (the risk that motivates wrapping onAbort in src/index.mjs).
await asyncStep(
    'locateFile resolving to a missing file rejects with MeshioPlusPlusLoadError',
    async () => {
        await assert.rejects(
            () =>
                loadMeshioPlusPlus(
                    { locateFile: () => '/definitely/does/not/exist.wasm' },
                    seqOptions,
                ),
            (err) => {
                assert.equal(err.name, 'MeshioPlusPlusLoadError');
                assert.equal(err.variant, 'seq');
                assert.equal(err.full, full);
                assert.match(err.resolvedUrl, /does\/not\/exist\.wasm/);
                assert.match(
                    err.message,
                    memory64 ? /'memory64' variant/ : full ? /'full seq' variant/ : /'seq' variant/,
                );
                assert.match(err.message, /does\/not\/exist\.wasm/);
                return true;
            },
        );
    },
);

await (memory64 ? () => {} : asyncStep)(
    // Deliberately the seq glue asked to load the *mt* .wasm, not the other
    // direction: the mt glue's PTHREAD_POOL_SIZE pre-spawns worker threads
    // before instantiation resolves, and on a failed instantiation those
    // workers are never handed back to us to clean up, so provoking the
    // failure through the mt glue hangs the Node process on exit. The
    // mismatched-binary detection logic (locateFile returned the wrong
    // variant's .wasm) is the same either direction.
    'locateFile resolving to the mt .wasm for the seq glue is caught, not silently mislabelled',
    async () => {
        const mtWasmPath = fileURLToPath(
            new URL(`../../src/wasm/dist/${distBase}_mt.wasm`, import.meta.url),
        );
        await assert.rejects(
            () =>
                loadMeshioPlusPlus(
                    { locateFile: (path) => (path.endsWith('.wasm') ? mtWasmPath : path) },
                    seqOptions,
                ),
            (err) => {
                assert.equal(err.name, 'MeshioPlusPlusLoadError');
                assert.equal(err.variant, 'seq');
                return true;
            },
        );
    },
);

const m = await loadMeshioPlusPlus({}, { variant, full, memory64 });
await asyncStep('memory64 refuses the artifacts that do not exist', async () => {
    await assert.rejects(() => loadMeshioPlusPlus({}, { memory64: true, full: true }), TypeError);
    await assert.rejects(
        () => loadMeshioPlusPlus({}, { memory64: true, variant: 'mt' }),
        TypeError,
    );
});
step(`${requested} build reports its expected parallel backend and flavour`, () => {
    // The whole point of the mt artifact: it must actually be the OpenMP build,
    // not a mislabelled sequential one. parallelBackend() is exposed by the
    // embind binding; a build configured with SEQ would report "seq" here.
    assert.equal(typeof m.parallelBackend, 'function');
    assert.equal(m.parallelBackend(), variant === 'mt' ? 'openmp' : 'seq');
    assert.equal(m.buildFlavour(), full ? 'full' : 'lean');
});

step('VTK pieces and legacy structured grids read without Python', () => {
    const xml = `<VTKFile type="ImageData"><ImageData WholeExtent="0 2 0 1 0 1">
      <Piece Extent="0 1 0 1 0 1"/><Piece Extent="1 2 0 1 0 1"/>
      </ImageData></VTKFile>`;
    const legacy = '# vtk DataFile Version 5.1\nindependent\nASCII\nDATASET STRUCTURED_POINTS\nDIMENSIONS 3 2 2\nORIGIN 0 0 0\nSPACING 1 1 1\n';
    for (const [format, text, n] of [['vti', xml, 16], ['vtk', legacy, 12]]) {
        const path = `/pieces.${format}`;
        m.FS.writeFile(path, text);
        const mesh = m.readMesh(path);
        assert.equal(mesh.points.length / 3, n);
        assert.equal(mesh.cells[0].type, 'hexahedron');
        assert.equal(mesh.cells[0].data.length / 8, 2);
    }
});

step('VTK XML: appended raw/base64, UInt64 big-endian and selective reads', () => {
    for (const [format, type] of Object.entries({
        vtp: 'PolyData', vts: 'StructuredGrid', vtr: 'RectilinearGrid', vti: 'ImageData',
    })) {
        const surface = format === 'vtp';
        const n = surface ? 4 : 8;
        const points = Array.from({ length: n }, (_, i) => `${i % 2} ${Math.floor(i / 2) % 2} ${Math.floor(i / 4)}`).join(' ');
        for (const encoding of ['raw', 'base64']) {
            let xml = `<VTKFile type="${type}" byte_order="BigEndian" header_type="UInt64"><${type}${surface ? '' : ' WholeExtent="0 1 0 1 0 1"'}><Piece ${surface ? 'NumberOfPoints="4"' : 'Extent="0 1 0 1 0 1"'}><PointData><DataArray type="Int32" Name="tag" format="appended" offset="0"/></PointData>`;
            if (surface || format === 'vts')
                xml += `<Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">${points}</DataArray></Points>`;
            if (surface)
                xml += '<Polys><DataArray type="Int32" Name="connectivity" format="ascii">0 1 3 2</DataArray><DataArray type="Int32" Name="offsets" format="ascii">4</DataArray></Polys>';
            if (format === 'vtr')
                xml += '<Coordinates>' + '<DataArray type="Float64" format="ascii">0 1</DataArray>'.repeat(3) + '</Coordinates>';
            xml += `</Piece></${type}><AppendedData encoding="${encoding}">_`;
            const payload = new Uint8Array(8 + n * 4);
            const view = new DataView(payload.buffer);
            view.setBigUint64(0, BigInt(n * 4));
            for (let i = 0; i < n; i++) view.setInt32(8 + i * 4, i - 3);
            const bytes = Buffer.concat([
                Buffer.from(xml),
                encoding === 'raw' ? payload : Buffer.from(Buffer.from(payload).toString('base64')),
                Buffer.from('</AppendedData></VTKFile>'),
            ]);
            const path = `/appended_${encoding}.${format}`;
            m.FS.writeFile(path, bytes);
            const mesh = m.readMesh(path, format);
            assert.equal(mesh.points.length / 3, n);
            assert.equal(mesh.cells.length, 1);
            assert.deepEqual(Array.from(mesh.point_data.tag, Number), Array.from({ length: n }, (_, i) => i - 3));
            const meta = m.readMetadata(path, format);
            assert.equal(meta.numPoints, n);
            assert.equal(meta.fellBackToFullRead, false);
            const geometry = m.readMeshSelective(path, { format, pointsOnly: true });
            assert.equal(geometry.cells.length, 1);
            assert.deepEqual(Object.keys(geometry.point_data), []);
        }
    }
});

// A small synthetic tetrahedron + a point/cell data field, built directly as
// a JS mesh object (bypassing file I/O) to test the writeMesh(object) path.
const tet = {
    points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1]),
    dim: 3,
    cells: [{ type: 'tetra', data: new Int32Array([0, 1, 2, 3]), nodesPerCell: 4 }],
    point_data: { temperature: new Float64Array([1, 2, 3, 4]) },
    cell_data: { material: [new Float64Array([7])] },
    field_data: {},
};

// The JS -> core copy takes a typed array in bulk and a plain Array element by
// element (roadmap 5.9); both, and a subarray view, must write the same mesh.
step('writeMesh: typed arrays, plain Arrays and subarrays of the same values agree', () => {
    const roundTrip = (conn, temperature) => {
        const mesh = {
            ...tet,
            cells: [{ type: 'tetra', data: conn, nodesPerCell: 4 }],
            point_data: { temperature },
        };
        m.writeMesh('/typed_arrays.vtk', mesh, 'vtk', { encoding: 'binary' });
        return m.readMesh('/typed_arrays.vtk', 'vtk');
    };
    const ref = roundTrip(new Int32Array([0, 1, 2, 3]), new Float64Array([1, 2, 3, 4]));
    const conns = [
        [0, 1, 2, 3],
        new Uint16Array([0, 1, 2, 3]),
        new BigInt64Array([0n, 1n, 2n, 3n]),
        new Int32Array([7, 0, 1, 2, 3, 7]).subarray(1, 5),
    ];
    const temps = [[1, 2, 3, 4], new Int32Array([1, 2, 3, 4]), new Float32Array([1, 2, 3, 4])];
    for (const conn of conns)
        for (const temperature of temps) {
            const out = roundTrip(conn, temperature);
            assert.deepEqual(Array.from(out.cells[0].data), Array.from(ref.cells[0].data));
            assert.deepEqual(Array.from(out.points), Array.from(ref.points));
            assert.deepEqual(
                Array.from(out.point_data.temperature, Number),
                Array.from(ref.point_data.temperature, Number),
            );
        }
});

step('numNodesPerCell metadata table', () => {
    const table = m.numNodesPerCell();
    assert.equal(table.tetra, 4);
    assert.equal(table.triangle, 3);
});

step('topologicalDimension metadata table', () => {
    const table = m.topologicalDimension();
    assert.equal(table.tetra, 3);
    assert.equal(table.triangle, 2);
});

step('VTU binary+zlib round-trip (object -> file -> object)', () => {
    m.writeMesh('/tet.vtu', tet);
    const back = m.readMesh('/tet.vtu');
    assert.equal(back.points.length, 12);
    assert.equal(back.cells.length, 1);
    assert.equal(back.cells[0].type, 'tetra');
    assert.deepEqual(Array.from(back.cells[0].data), [0, 1, 2, 3]);
    assert.deepEqual(Array.from(back.point_data.temperature), [1, 2, 3, 4]);
    assert.deepEqual(Array.from(back.cell_data.material[0]), [7]);
});

step('dtype carry: BigInt64Array survives VTU with full 64-bit precision', () => {
    // 2**60 + 1 is far outside Float64's exact-integer range (2**53), so this
    // only round-trips exactly if the array crosses as BigInt64Array end to
    // end rather than ever passing through a double (roadmap §1 dtype carry).
    // field_data has no VTU representation (this writer only emits Points/
    // Cells/PointData/CellData -- see the plain VTU round-trip test above),
    // so this uses point_data.
    const big = 2n ** 60n + 1n;
    const withBig = { ...tet, point_data: { big_id: new BigInt64Array([big, big, big, big]) } };
    m.writeMesh('/big.vtu', withBig);
    const back = m.readMesh('/big.vtu');
    assert.ok(back.point_data.big_id instanceof BigInt64Array, 'dtype preserved through VTU');
    assert.equal(back.point_data.big_id[0], big);
});

step('dtype carry: a narrower integer dtype survives the mesh as exact BigInt64Array', () => {
    // The mesh's own in-memory representation only canonicalizes within kind
    // (float -> Float64, integer -> Int64: see native_mesh.hpp's
    // canonicalize_array) -- so a narrower integer input (here Uint8Array) is
    // accepted, but what comes back out is the canonical Int64 form, exact
    // and never silently widened through a double as it was before v11.2.0.
    const withU8 = { ...tet, point_data: { flag: new Uint8Array([1, 0, 1, 255]) } };
    m.writeMesh('/u8.vtu', withU8);
    const back = m.readMesh('/u8.vtu');
    assert.ok(back.point_data.flag instanceof BigInt64Array, 'integer data stays integer, not Float64');
    assert.deepEqual(Array.from(back.point_data.flag, Number), [1, 0, 1, 255]);
});

step('STL binary round-trip', () => {
    // STL is a surface-only format (one triangle soup, no volume cells) --
    // writing a "tetra" block to it is a legitimate no-op (matches native
    // meshio++: `mesh.write("x.stl")` on a tetra-only mesh silently produces
    // an empty "solid\nendsolid\n", with a warning), so this needs its own
    // triangle-only mesh rather than reusing `tet`.
    const tri = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0]),
        dim: 3,
        cells: [{ type: 'triangle', data: new Int32Array([0, 1, 2]), nodesPerCell: 3 }],
    };
    m.writeMesh('/tri.stl', tri, 'stl');
    const back = m.readMesh('/tri.stl', 'stl');
    assert.equal(back.cells.length, 1);
    assert.equal(back.cells[0].type, 'triangle');
    assert.deepEqual(Array.from(back.cells[0].data), [0, 1, 2]);
});

step('OBJ ascii read from a hand-written file', () => {
    const obj = 'v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 3\n';
    m.FS.writeFile('/tri.obj', obj);
    const mesh = m.readMesh('/tri.obj');
    assert.equal(mesh.points.length, 9);
    assert.equal(mesh.cells.length, 1);
    assert.equal(mesh.cells[0].type, 'triangle');
    assert.deepEqual(Array.from(mesh.cells[0].data), [0, 1, 2]);
});

step('convert() reads one format and writes another directly', () => {
    m.convert('/tri.obj', '/tri.vtk');
    const back = m.readMesh('/tri.vtk');
    assert.equal(back.cells[0].type, 'triangle');
});

step('format collision: .msh defaults to gmsh, explicit override selects ansys', () => {
    m.writeMesh('/tet.msh', tet, 'ansys');
    let threw = false;
    try {
        m.readMesh('/tet.msh', 'gmsh'); // an ansys file is not valid gmsh
    } catch (err) {
        threw = true;
        assert.ok(err instanceof Error);
        assert.ok(err.message.length > 0, 'error should carry a real message');
    }
    assert.ok(threw, 'expected reading an ansys-written .msh as gmsh to throw');
});

step('unknown format raises a catchable Error, not an abort', () => {
    assert.throws(() => m.readMesh('/does/not/exist.obj'), /Could not open file/);
});

// A triangle mesh reused across the extra format round-trips below.
const tri2 = {
    points: new Float64Array([0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0]),
    dim: 3,
    cells: [{ type: 'triangle', data: new Int32Array([0, 1, 2, 0, 2, 3]), nodesPerCell: 3 }],
};

step('PLY binary round-trip', () => {
    m.writeMesh('/tri.ply', tri2, 'ply');
    const back = m.readMesh('/tri.ply', 'ply');
    assert.equal(back.cells.length, 1);
    assert.equal(back.cells[0].type, 'triangle');
    assert.deepEqual(Array.from(back.cells[0].data), [0, 1, 2, 0, 2, 3]);
});

step('OFF ascii round-trip', () => {
    m.writeMesh('/tri.off', tri2, 'off');
    const back = m.readMesh('/tri.off', 'off');
    assert.equal(back.cells[0].type, 'triangle');
    assert.deepEqual(Array.from(back.cells[0].data), [0, 1, 2, 0, 2, 3]);
});

step('GMSH ascii round-trip (tetra, volume format)', () => {
    m.writeMesh('/tet.gmsh.msh', tet, 'gmsh');
    const back = m.readMesh('/tet.gmsh.msh', 'gmsh');
    assert.equal(back.cells[0].type, 'tetra');
    assert.deepEqual(Array.from(back.cells[0].data), [0, 1, 2, 3]);
    assert.equal(back.points.length, 12);
});

// --------------------------------------------------------------------------
// HDF5- and netCDF-backed formats. These exist only because
// build/build-wasm-deps.sh produced a wasm32 libhdf5/libnetcdf for this build,
// so they are round-tripped rather than read from a fixture: writing exercises
// the deflate filter (every HDF5 writer here compresses at gzip level 4), and
// a fixture would need a Git-LFS reference file for something the build can
// generate itself.
// --------------------------------------------------------------------------

// Enhanced field units/step metadata still need Python, but ordinary MED
// fields, named meshes and nodal/element profiles are native.
const tetNoData = { points: tet.points, dim: 3, cells: tet.cells };

step('MED named meshes enumerate, select and disambiguate fields', () => {
    const first = { ...tetNoData, point_data: { pressure: new Float64Array(tet.points.length / 3).fill(2) } };
    const second = { ...tetNoData, point_data: { pressure: new Float64Array(tet.points.length / 3).fill(7) } };
    m.writeMedMulti('/multi.med', [first, second], ['z_mesh', 'a_mesh']);
    assert.deepEqual(m.medMeshNames('/multi.med'), ['z_mesh', 'a_mesh']);
    const back = m.readMedNamed('/multi.med', 'a_mesh');
    assert.deepEqual(Array.from(back.point_data.pressure), Array.from(second.point_data.pressure));
    assert.deepEqual(Array.from(back.points), Array.from(tet.points));
    assert.equal(back.info.meshName, 'a_mesh');
    assert.throws(() => m.readMedNamed('/multi.med', 'missing'), /no mesh named/);
    assert.throws(() => m.writeMedMulti('/multi.med', [first, second], ['same', 'same']));
    assert.deepEqual(m.medMeshNames('/multi.med'), ['z_mesh', 'a_mesh']);
});

for (const [format, path, mesh] of [
    ['med', '/tet.med', tetNoData],
    ['cgns', '/tet.cgns', tet],
    ['h5m', '/tet.h5m', tet],
    ['hmf', '/tet.hmf', tet],
    ['vtkhdf', '/tet.vtkhdf', tet],
    ['exodus', '/tet.exo', tet],
]) {
    step(`${format} round-trip (HDF5/netCDF-backed)`, () => {
        m.writeMesh(path, mesh, format);
        // A container that never reached the disk would read back as an
        // unrelated failure below; check the bytes exist first.
        assert.ok(m.FS.stat(path).size > 0, `${path} is empty`);
        const back = m.readMesh(path, format);
        assert.equal(back.points.length, 12);
        assert.equal(back.cells.length, 1);
        assert.equal(back.cells[0].type, 'tetra');
        assert.deepEqual(Array.from(back.cells[0].data), [0, 1, 2, 3]);
    });
}

step('vtkhdf: piece selects one piece, and out of range names the piece count', () => {
    // A plain file has exactly one piece: piece 0 and -1 are that piece, the
    // default (no piece) is the merged mesh, and piece 1 is out of range.
    m.writeMesh('/piece.vtkhdf', tet, 'vtkhdf');
    const whole = m.readMeshSelective('/piece.vtkhdf');
    assert.equal(whole.points.length, 12);
    for (const piece of [0, -1]) {
        const one = m.readMeshSelective('/piece.vtkhdf', { piece });
        assert.equal(one.points.length, 12);
        assert.deepEqual(Array.from(one.cells[0].data), [0, 1, 2, 3]);
    }
    assert.throws(() => m.readMeshSelective('/piece.vtkhdf', { piece: 1 }), /1 piece/);
});

step('exodus SPHERE elements and per-element attributes round-trip', () => {
    // The pair of things a particle/peridynamics mesh is made of, and the
    // surface that actually mattered for
    // https://github.com/loumalouomega/VSCode-MDPA-Preview/issues/63: wasm has
    // no Python fallback, so the C++ reader failing on such a file made Exodus
    // unusable in the browser viewer specifically. One-node SPHERE elements are
    // `vertex` cells, and the radius rides in `cell_data` under `exodus:attr:`.
    //
    // This deliberately writes its own file rather than reading the real
    // PeriLab one at tests/python/meshes/exodus/: that fixture is Git-LFS, and
    // wasm.yml checks out WITHOUT `lfs: true` (only ci.yml sets it), so
    // reaching for it here would hand this test a 130-byte pointer. The
    // NUL-terminated `elem_type` that fixture exists for is a property of the
    // shared C++ reader, and tests/python/test_exodus.py pins it there.
    const spheres = {
        points: [0, 0, 0, 1, 0, 0, 2, 0, 0],
        dim: 3,
        cells: [{ type: 'vertex', data: [0, 1, 2], nodesPerCell: 1 }],
        cell_data: { 'exodus:attr:RADIUS': [[0.5, 0.25, 0.125]] },
    };
    m.writeMesh('/spheres.exo', spheres, 'exodus');
    const back = m.readMesh('/spheres.exo', 'exodus');
    assert.equal(back.cells.length, 1);
    assert.equal(back.cells[0].type, 'vertex');
    assert.deepEqual(Array.from(back.cells[0].data), [0, 1, 2]);
    const radius = back.cell_data['exodus:attr:RADIUS'];
    assert.ok(radius, 'the radius attribute must survive the round-trip');
    assert.deepEqual(Array.from(radius[0]), [0.5, 0.25, 0.125]);
});

step('exodus keeps its records and assemblies through {info}', () => {
    const quads = {
        points: [0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 2, 0, 0, 2, 1, 0],
        dim: 3,
        cells: [{ type: 'quad', data: [0, 1, 2, 3, 1, 4, 5, 2], nodesPerCell: 4 }],
        regions: [{ name: 'plate', kind: 'cell', dim: 2, tag: 7, entries: [0, 1] }],
    };
    const info = {
        format: 'exodus',
        infoRecords: ['made by the smoke test'],
        qaRecords: [['smoke', '1.0', '2026/12/31', '10:00:00']],
        assemblies: [{ name: 'all', id: 100, type: 1, members: ['plate'] }],
    };
    m.writeMesh('/info.exo', quads, 'exodus', { info });
    const back = m.readMeshSelective('/info.exo', { format: 'exodus', info: true });
    assert.deepEqual(back.info, info);
    m.writeMesh('/info2.exo', back, 'exodus');
    assert.deepEqual(m.readMeshSelective('/info2.exo', { format: 'exodus', info: true }).info, info);
});

step('an ASCII read still works after netCDF/HDF5 has run (stack-size guard)', () => {
    // Regression guard for a silent, global corruption, not a niceties check.
    // HDF5's and netCDF-4's frames overran Emscripten's default 64 KiB stack,
    // which grows down into the static data segment: one Exodus write clobbered
    // libc++'s locale facets and every later `istream >> number` -- so every
    // ASCII reader in the module -- trapped. CMakeLists.txt now links with
    // -sSTACK_SIZE=4MB; this asserts that it still does. Order matters: the
    // exodus round-trip above must have run first.
    m.FS.writeFile('/after-exodus.obj', 'v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 3\n');
    const back = m.readMesh('/after-exodus.obj', 'obj');
    assert.equal(back.points.length, 9);
    assert.deepEqual(Array.from(back.cells[0].data), [0, 1, 2]);
});

step('Exodus series lifecycle preserves fixed sets and multiple times', () => {
    const mesh = { ...tet, regions: [
        { name: 'anchors', kind: 'point', dim: 0, tag: 41, entries: Int32Array.from([0, 2]) },
        { name: 'wall', kind: 'side', dim: 2, tag: 91, entries: Int32Array.from([0, 1]) },
    ] };
    const writer = m.createExodusTimeSeriesWriter('/run.e');
    assert.throws(() => writer.writeData(0, mesh), /write_points_cells/);
    writer.writePointsCells(mesh);
    writer.writeData(0.123456789012345, mesh);
    writer.writeData(1.5, mesh);
    assert.equal(writer.numSteps(), 2);
    writer.flush();
    writer.finalize();
    writer.finalize();
    assert.equal(writer.finalized(), true);
    assert.throws(() => writer.writeData(2, mesh), /open series/);
    writer.close();
    writer.close();
    assert.throws(() => writer.numSteps(), /closed|invalid/);
    assert.deepEqual(m.readMetadata('/run.e', 'exodus').timeValues, [0.123456789012345, 1.5]);
    const back = m.readMeshSelective('/run.e', { format: 'exodus', timeStep: -1 });
    assert.deepEqual(Array.from(back.point_data.temperature), [1, 2, 3, 4]);
    assert.ok(back.regions.some(r => r.name === 'anchors' && r.tag === 41));
    assert.ok(back.regions.some(r => r.name === 'wall' && r.tag === 91));
});

step('pipeline Version 2 ordered multi-input and partition fan-out', () => {
    m.writeMesh('/v2_left.vtu', tet, 'vtu');
    m.writeMesh('/v2_right.vtu', tet, 'vtu');
    const report = m.runPipeline({
        Version: 2, Input: { Path: '/v2_left.vtu' },
        Operations: [ { Op: 'Merge', Inputs: ['/v2_right.vtu'] },
                      { Op: 'Partition', Nparts: 2, Method: 'sfc', RecordIds: true } ],
        Output: { Pattern: '/v2_part_{part}.vtu', Codec: 'none' },
    });
    assert.deepEqual(report.steps, [{ op: 'Merge', NumInputs: 2 }, { op: 'Partition', NumPieces: 2 }]);
    for (const part of [0, 1]) {
        const piece = m.readMesh(`/v2_part_${part}.vtu`, 'vtu');
        assert.ok(piece.point_data['partition:original_point_id']);
    }
    assert.throws(() => m.runPipeline({
        Version: 2, Input: { Path: '/v2_left.vtu' },
        Operations: [{ Op: 'Split' }, { Op: 'Quality' }],
        Output: { Pattern: '/v2_{key}.vtu' },
    }), /terminal/);
});

step('MED writes plain point_data/cell_data directly (the single-timestep common case)', () => {
    // Previously this threw unconditionally ("fields handled by Python
    // fallback") on ANY data-carrying mesh -- fatal here, since there is no
    // Python fallback in this build to defer to. Now the C++ writer handles
    // ordinary arrays directly; only the enhanced Python-only conventions
    // (multi-timestep name encoding, units, component names) still defer --
    // and none of those are even expressible through this flat JS API's
    // field_data (Record<string, Float64Array>, numeric only), so a WASM
    // caller can never hit that path at all.
    m.writeMesh('/fields.med', tet, 'med');
    const back = m.readMesh('/fields.med', 'med');
    assert.deepEqual(Array.from(back.point_data.temperature), [1, 2, 3, 4]);
    assert.deepEqual(Array.from(back.cell_data.material[0]), [7]);
});

step('med is an options-aware reader (lenient / timeStep reach it)', () => {
    // v9.9.0 registered MED in `registry_readers_ex()`. That table is what
    // carries ReadOptions to this build at all -- WASM has no Python fallback,
    // so before it a multi-timestep or unit-carrying MED file was simply
    // unreadable here, with no flag that could change that. Asserting through
    // the *wrapper*, not Module.*, per this file's standing rule.
    assert.equal(m.readerSupportsOptions('med'), true);

    // And the options are actually honoured end to end. Our own writer emits
    // the single-step shape, so `lenient` is a no-op on it and `timeStep: 0`
    // is the only in-range step -- which is exactly the point: neither may
    // change a well-formed read, and an out-of-range step must still fail.
    m.writeMesh('/opts.med', tet, 'med');
    const lenient = m.readMeshSelective('/opts.med', { format: 'med', lenient: true });
    assert.deepEqual(Array.from(lenient.point_data.temperature), [1, 2, 3, 4]);
    const first = m.readMeshSelective('/opts.med', { format: 'med', timeStep: 0 });
    assert.deepEqual(Array.from(first.point_data.temperature), [1, 2, 3, 4]);
    assert.throws(
        () => m.readMeshSelective('/opts.med', { format: 'med', timeStep: 5 }),
        /step/i,
    );
});

step('med reports its time steps via a native metadata path (roadmap §1 tier B1)', () => {
    // read_med_metadata (v11.3.0) is a native path over ENS_MAA/MAI attributes
    // and CHA/<field>/<step> PDTs, never a metadata_from_mesh fallback over a
    // full read -- fellBackToFullRead must be false. A genuinely multi-step
    // fixture needs raw HDF5 group/attribute writes this JS layer has no
    // library for, and a committed .med binary fixture would be Git-LFS (see
    // the exodus step above for the same reasoning), so -- exactly like that
    // step -- this proves the format is reachable and the new metadata
    // plumbing is wired end to end; tests/cpp/test_hdf5_formats.cpp's
    // Med.MetadataReportsBothStepsWithoutAFullRead and
    // tests/python/test_med.py's
    // test_read_metadata_reports_both_steps_of_a_multi_step_field hand-build a
    // real two-step field and pin the length-2 case this file cannot.
    m.writeMesh('/meta.med', tet, 'med');
    const meta = m.readMetadata('/meta.med', 'med');
    assert.equal(meta.format, 'med');
    assert.equal(meta.fellBackToFullRead, false);
    assert.equal(meta.timeValues.length, 1);
    assert.equal(meta.timeValues[0], 0);
    assert.equal(meta.numPoints, tet.points.length / 3);
});

step('xdmf writes an HDF companion file when HDF5 is available', () => {
    // The registry's xdmf writer default follows the build (registry.cpp): with
    // HDF5 linked in it emits Format="HDF" heavy data beside the XML, matching
    // the Python reference writer. A JS caller therefore has TWO files to pull
    // back out of the virtual FS, not one -- that is the whole point of this
    // assertion.
    m.writeMesh('/tet.xdmf', tet, 'xdmf');
    assert.ok(m.FS.stat('/tet.xdmf').size > 0);
    assert.ok(m.FS.stat('/tet.h5').size > 0, 'expected the .h5 companion beside /tet.xdmf');
    const back = m.readMesh('/tet.xdmf', 'xdmf');
    assert.equal(back.cells[0].type, 'tetra');
    assert.deepEqual(Array.from(back.point_data.temperature), [1, 2, 3, 4]);
});

step('writeMesh returns every path a multi-file writer touched', () => {
    const paths = m.writeMesh('/multi.xdmf', tet, 'xdmf');
    assert.deepEqual(paths, ['/multi.h5', '/multi.xdmf']);
});

step('writeMesh reports a rewrite of the same path even with identical bytes', () => {
    // Same mesh, same path, twice in a row -- the second write must still be
    // reported (a naive (size, mtime) diff could miss it if both writes land
    // in the same MEMFS millisecond tick; see ensure_new_write_tick).
    const first = m.writeMesh('/rewrite.vtu', tet);
    assert.deepEqual(first, ['/rewrite.vtu']);
    const second = m.writeMesh('/rewrite.vtu', tet);
    assert.deepEqual(second, ['/rewrite.vtu']);
});

step('writeMesh options: encoding/codec select ASCII and no compression', () => {
    const paths = m.writeMesh('/opts.vtu', tet, '', { encoding: 'ascii', codec: 'none' });
    assert.deepEqual(paths, ['/opts.vtu']);
    const text = new TextDecoder().decode(m.FS.readFile('/opts.vtu'));
    assert.match(text, /format="ascii"/);
});

step('writeMesh options: a codec the format cannot honour throws by name', () => {
    const tri = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0]),
        dim: 3,
        cells: [{ type: 'triangle', data: new Int32Array([0, 1, 2]), nodesPerCell: 3 }],
    };
    assert.throws(
        () => m.writeMesh('/opts.stl', tri, 'stl', { codec: 'zlib' }),
        /codec/i,
    );
});

step('convert returns the written paths and accepts write options', () => {
    m.writeMesh('/conv-src.vtu', tet);
    const paths = m.convert('/conv-src.vtu', '/conv-out.vtu', { encoding: 'ascii' });
    assert.deepEqual(paths, ['/conv-out.vtu']);
    const text = new TextDecoder().decode(m.FS.readFile('/conv-out.vtu'));
    assert.match(text, /format="ascii"/);
});

step('malformed file raises a catchable Error, not a WASM abort', () => {
    m.FS.writeFile('/bad.vtu', '<?xml version="1.0"?><NotVTK></NotVTK>');
    assert.throws(
        () => m.readMesh('/bad.vtu', 'vtu'),
        (err) => err instanceof Error && err.message.length > 0,
    );
});

// --- data operations -------------------------------------------------------
// These act on the mesh's data arrays; the geometry must come through
// untouched. `tetv` carries point_data.temperature and cell_data.material.
//
// The WASM mesh-object shape crosses point_data/cell_data/field_data as flat
// Float64Arrays, with the per-array component count carried alongside in a
// sibling `*_components` object (see js_bindings.cpp's mesh_to_val/val_to_mesh,
// and the dedicated round-trip steps further down). The arrays here are plain
// scalars, so they need no such entry -- an absent name means one component.

const tetv = {
    points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1]),
    dim: 3,
    cells: [{ type: 'tetra', data: new Int32Array([0, 1, 2, 3]), nodesPerCell: 4 }],
    point_data: {
        temperature: new Float64Array([1, 2, 3, 4]),
        pressure: new Float64Array([10, 20, 30, 40]),
    },
    cell_data: { material: [new Float64Array([7])] },
    field_data: {},
};

step('dataInfo summarizes every array', () => {
    const arrays = m.dataInfo(tetv);
    assert.equal(arrays.length, 3);
    const t = arrays.find((a) => a.name === 'temperature');
    assert.equal(t.location, 'point_data');
    assert.equal(t.numEntries, 4);
    assert.equal(t.numComponents, 1);
    assert.equal(t.min, 1);
    assert.equal(t.max, 4);
    assert.equal(t.mean, 2.5);
    assert.equal(t.numNan, 0);
    const p = arrays.find((a) => a.name === 'pressure');
    assert.equal(p.min, 10);
    assert.equal(p.max, 40);
});

step('dataIntegrate: cell-measure-weighted total/mean, and per-region', () => {
    const tagged = {
        ...tetv,
        regions: [{ name: 'solid', kind: 'cell', dim: 3, tag: 7, entries: Int32Array.from([0]) }],
    };
    const report = m.dataIntegrate(tagged, ['material']);
    assert.equal(report.length, 1);
    const arr = report[0];
    assert.equal(arr.name, 'material');
    assert.equal(arr.numComponents, 1);
    assert.equal(arr.domain.numCells, 1);
    assert.equal(arr.domain.numSkipped, 0);
    assert.ok(arr.domain.domainMeasurePerComponent[0] > 0);
    assert.ok(
        Math.abs(
            arr.domain.meanPerComponent[0] -
                arr.domain.totalPerComponent[0] / arr.domain.domainMeasurePerComponent[0],
        ) < 1e-9,
    );
    assert.equal(arr.domain.numNanPerComponent[0], 0);
    assert.equal(arr.regions.length, 1);
    assert.equal(arr.regions[0].name, 'solid');
    assert.equal(arr.regions[0].numCells, 1);

    // No array filter means every cell_data array (there's exactly one).
    assert.equal(m.dataIntegrate(tetv).length, 1);

    // A point_data-only name throws, naming the fix.
    assert.throws(() => m.dataIntegrate(tetv, ['temperature']), /point_data_to_cell_data/);
});

step('dataCalc evaluates an expression', () => {
    const out = m.dataCalc(tetv, '2 * temperature + 1', 'point', 'derived', false);
    const derived = out.point_data.derived;
    assert.ok(Math.abs(derived[0] - 3) < 1e-12);
    assert.ok(Math.abs(derived[3] - 9) < 1e-12);
    // Geometry is never modified.
    assert.equal(out.points.length, 12);
    assert.equal(out.cells.length, 1);
});

step('dataCalc rejects an unknown function with a catchable Error', () => {
    assert.throws(
        () => m.dataCalc(tetv, 'foo(temperature)', 'point', 'bad', false),
        (err) => err instanceof Error && err.message.length > 0,
    );
});

step('dataDrop / dataKeep / dataRename', () => {
    const dropped = m.dataDrop(tetv, 'point', ['temperature'], false);
    assert.ok(!('temperature' in dropped.point_data));
    assert.ok('pressure' in dropped.point_data);

    const kept = m.dataKeep(tetv, 'point', ['temperature'], false);
    assert.deepEqual(Object.keys(kept.point_data), ['temperature']);

    const renamed = m.dataRename(tetv, 'point', 'temperature', 'T');
    assert.ok('T' in renamed.point_data);
    assert.ok(!('temperature' in renamed.point_data));
});

step('dataPointToCell / dataCellToPoint', () => {
    const toCell = m.dataPointToCell(tetv, ['temperature'], '_c');
    // Single tetra: the mean of {1,2,3,4}.
    assert.ok(Math.abs(toCell.cell_data.temperature_c[0][0] - 2.5) < 1e-12);

    const toPoint = m.dataCellToPoint(tetv, ['material'], 'uniform', '');
    assert.equal(toPoint.point_data.material.length, 4);
    assert.ok(Math.abs(toPoint.point_data.material[0] - 7) < 1e-12);
});

step('setsToData / dataToSets keep labels, geometry and region semantics', () => {
    const mesh = {...tetv, regions: [
        {name: 'a', kind: 'point', dim: 0, tag: 7, entries: Int32Array.from([0, 1])},
        {name: 'b', kind: 'point', dim: -1, tag: -1, entries: Int32Array.from([1, 2])},
    ]};
    const labels = m.setsToData(mesh, 'point', {order: ['b', 'a']});
    assert.deepEqual(Array.from(labels.point_data['b-a'], Number), [1, 1, 0, -1]);
    assert.equal(labels.regions.length, 0);
    assert.deepEqual(labels.points, mesh.points);
    assert.deepEqual(labels.cells[0].data, mesh.cells[0].data);
    const back = m.dataToSets(labels, 'point', 'b-a');
    assert.ok(!('b-a' in back.point_data));
    assert.equal(back.regions.length, 3);
    assert.throws(() => m.setsToData(mesh, 'field'));
    assert.throws(() => m.dataToSets(mesh, 'point', 'temperature'));
});

step('dataCondition normalizes to [0, 1]', () => {
    const out = m.dataCondition(
        tetv, 'point', ['temperature'], 'normalize', 0, 1,
        'component', 'ignore', 0, '',
    );
    const t = out.point_data.temperature;
    assert.ok(Math.abs(t[0] - 0) < 1e-12);
    assert.ok(Math.abs(t[3] - 1) < 1e-12);
});

step('tensorInvariants: mises, principal, hydrostatic, deviatoric', () => {
    const stressed = {
        points: tetv.points,
        dim: 3,
        cells: tetv.cells,
        point_data: {
            // xx yy zz xy yz zx, repeated once per point (4 points).
            stress: new Float64Array([
                1, 2, 3, 0.5, 0.6, 0.7,
                1, 2, 3, 0.5, 0.6, 0.7,
                1, 2, 3, 0.5, 0.6, 0.7,
                1, 2, 3, 0.5, 0.6, 0.7,
            ]),
        },
        point_data_components: { stress: 6 },
        cell_data: {},
        field_data: {},
    };
    const out = m.tensorInvariants(stressed, 'point', ['stress'], ['mises', 'hydrostatic']);
    const expect = Math.sqrt(
        0.5 * ((1 - 2) ** 2 + (2 - 3) ** 2 + (3 - 1) ** 2 + 6 * (0.5 ** 2 + 0.6 ** 2 + 0.7 ** 2)),
    );
    assert.ok(Math.abs(out.point_data.stress_mises[0] - expect) < 1e-12);
    assert.ok(Math.abs(out.point_data.stress_hydrostatic[0] - 2) < 1e-12);
    assert.ok(!('stress_principal' in out.point_data));

    const algebra = m.tensorInvariants(stressed, 'point', ['stress'], ['trace', 'determinant']);
    assert.ok(Math.abs(algebra.point_data.stress_trace[0] - 6) < 1e-12);
    assert.ok(Math.abs(algebra.point_data.stress_determinant[0] - 4.33) < 1e-12);

    assert.throws(
        () => m.tensorInvariants(stressed, 'field'),
        (err) => err instanceof Error && err.message.length > 0,
    );
});


// ---------------------------------------------------------------------------
// Selective reads, file summaries, and the codec build profile
// ---------------------------------------------------------------------------

const seltri = {
    points: new Float64Array([0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0]),
    dim: 3,
    cells: [{ type: 'triangle', data: new Int32Array([0, 1, 2, 0, 2, 3]), nodesPerCell: 3 }],
    point_data: {
        u: new Float64Array([1, 2, 3, 4]),
        v: new Float64Array([10, 20, 30, 40]),
    },
};
m.writeMesh('/selective.vtu', seltri);

step('readMeshSelective: no options reads every array', () => {
    const mesh = m.readMeshSelective('/selective.vtu');
    assert.deepEqual(Object.keys(mesh.point_data).sort(), ['u', 'v']);
});

step('readMeshSelective: pointsOnly keeps geometry, drops data', () => {
    const mesh = m.readMeshSelective('/selective.vtu', { pointsOnly: true });
    assert.equal(Object.keys(mesh.point_data).length, 0);
    // pointsOnly narrows data, not topology.
    assert.equal(mesh.points.length, 12);
    assert.equal(mesh.cells[0].data.length, 6);
});

step('readMeshSelective: arrays subset, and [] vs null', () => {
    assert.deepEqual(
        Object.keys(m.readMeshSelective('/selective.vtu', { arrays: ['u'] }).point_data), ['u']);
    // The distinction that motivates std::optional all the way down: an empty
    // list means *no* arrays, null means *every* array.
    assert.equal(
        Object.keys(m.readMeshSelective('/selective.vtu', { arrays: [] }).point_data).length, 0);
    assert.deepEqual(
        Object.keys(m.readMeshSelective('/selective.vtu', { arrays: null }).point_data).sort(),
        ['u', 'v']);
});

step('readMetadata summarizes without loading the arrays', () => {
    const meta = m.readMetadata('/selective.vtu');
    assert.equal(meta.numPoints, 4);
    assert.equal(meta.numCells, 2);
    assert.equal(meta.cellBlocks.length, 1);
    assert.equal(meta.cellBlocks[0].type, 'triangle');
    assert.equal(meta.cellBlocks[0].nodesPerCell, 3);
    assert.deepEqual(meta.pointDataNames.sort(), ['u', 'v']);
    assert.equal(meta.format, 'vtu');
    // vtu has a native metadata path, so this really was cheap...
    assert.equal(meta.fellBackToFullRead, false);
    // Always present, so a caller can read .length without testing the key;
    // empty for a format with no time concept.
    assert.deepEqual(meta.timeValues, []);
    // ...and a native summary never decodes the coordinates, so it reports no
    // bbox rather than a fabricated one at the origin.
    assert.ok(!('bboxMin' in meta));
});

step('readMetadata flags a full-read fallback and can then afford a bbox', () => {
    m.writeMesh('/selective.stl', seltri, 'stl');
    const meta = m.readMetadata('/selective.stl');
    assert.equal(meta.fellBackToFullRead, true);
    assert.ok('bboxMin' in meta && 'bboxMax' in meta);
});

step('readerSupportsOptions reports the native paths', () => {
    assert.equal(m.readerSupportsOptions('vtu'), true);
    assert.equal(m.readerSupportsOptions('stl'), false);
    // Exodus became options-aware in v8.6.0 so `timeStep` has somewhere to go.
    // Before that this was false and the format was not readable here at all.
    assert.equal(m.readerSupportsOptions('exodus'), true);
});

step('exodus reads here at all, and reports its time steps', () => {
    // The regression this guards: the reader used to throw on `qa_records`,
    // which every file SEACAS/Cubit/Sierra writes carries -- and there is no
    // Python fallback in this build to defer to. A file written by meshio++'s
    // own writer carries no qa_records, so this cannot prove that part (the
    // pytest suite's hand-authored fixture does); what it does prove is that
    // the format is reachable and the new time plumbing is wired end to end.
    m.writeMesh('/smoke.e', seltri, 'exodus');
    const mesh = m.readMesh('/smoke.e', 'exodus');
    assert.equal(mesh.cells.length, 1);
    assert.equal(mesh.cells[0].type, 'triangle');

    const meta = m.readMetadata('/smoke.e', 'exodus');
    assert.equal(meta.format, 'exodus');
    // meshio++'s writer emits exactly one (dummy) step.
    assert.equal(meta.timeValues.length, 1);

    // Step 0 and -1 both name that single step; anything else is out of range,
    // and must say so rather than silently handing back step 0.
    for (const timeStep of [0, -1]) {
        const one = m.readMeshSelective('/smoke.e', { format: 'exodus', timeStep });
        assert.equal(one.cells[0].type, 'triangle');
    }
    assert.throws(
        () => m.readMeshSelective('/smoke.e', { format: 'exodus', timeStep: 5 }),
        /out of range/,
    );
});

if (!full) {
    step('zstd/lz4 are compiled out of the lean WASM build', () => {
        // zlib (Emscripten's port) is the lean artifact's only block codec;
        // the full one links zstd and lz4 (roadmap 6.2.2).
        assert.equal(m.hasZstd(), false);
        assert.equal(m.hasLz4(), false);
        m.writeMesh('/codec.vtu', seltri);
        const text = new TextDecoder().decode(m.FS.readFile('/codec.vtu'));
        assert.ok(!text.includes('vtkZSTDDataCompressor'));
        assert.ok(!text.includes('vtkLZ4DataCompressor'));
        assert.throws(() => m.writeMesh('/codec-zstd.vtu', seltri, '', { encoding: 'binary', codec: 'zstd' }), /zstd/i);
    });
} else {
    step('the full build writes and reads zstd and lz4 VTK XML blocks', () => {
        // The roadmap 6.2.2 probe. zstd is a meshio++ extension VTK has no
        // compressor for (doc/codecs.md), so the second reader of a zstd file
        // is meshio++'s own native and Python ones, not vtk.js; lz4 is VTK's.
        assert.equal(m.hasZstd(), true);
        assert.equal(m.hasLz4(), true);
        for (const [codec, tag] of [['zstd', 'vtkZSTDDataCompressor'], ['lz4', 'vtkLZ4DataCompressor']]) {
            const path = `/codec-${codec}.vtu`;
            m.writeMesh(path, seltri, '', { encoding: 'binary', codec });
            const text = new TextDecoder().decode(m.FS.readFile(path));
            assert.ok(text.includes(tag), `${codec}: no ${tag}`);
            assert.equal(m.meshesEqual(m.readMesh(path), seltri, 0, 0, false), true, codec);
        }
    });
}

// The geometry operations below are reached through the package wrapper
// (src/index.mjs), not `Module.*` directly. That is the whole point: an embind
// binding the wrapper does not forward is unreachable from
// loadMeshioPlusPlus(), which is exactly how these ops shipped broken before.

const cube = {
    points: new Float64Array([
        0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1,
    ]),
    dim: 3,
    cells: [
        { type: 'hexahedron', data: new Int32Array([0, 1, 2, 3, 4, 5, 6, 7]), nodesPerCell: 8 },
    ],
    point_data: {},
    cell_data: {},
    field_data: {},
};

step('convertCells simplexify: one hexahedron -> 6 tetra', () => {
    const out = m.convertCells(cube, 'simplexify');
    assert.equal(out.cells.length, 1);
    assert.equal(out.cells[0].type, 'tetra');
    assert.equal(out.cells[0].data.length, 6 * 4);
    // The decomposition reuses the parent's own corner nodes.
    assert.equal(out.points.length, 24);
});

step('convertCells elevate/linearize round-trips', () => {
    const up = m.convertCells(tet, 'elevate');
    assert.equal(up.cells[0].type, 'tetra10');
    assert.equal(up.points.length, (4 + 6) * 3);
    const down = m.convertCells(up, 'linearize');
    assert.equal(down.cells[0].type, 'tetra');
    assert.equal(down.points.length, 12);
});

step('convertCells rejects a full-Lagrange elevate target', () => {
    const quad9 = {
        points: new Float64Array(9 * 3),
        dim: 3,
        cells: [
            {
                type: 'quad9',
                data: new Int32Array([0, 1, 2, 3, 4, 5, 6, 7, 8]),
                nodesPerCell: 9,
            },
        ],
        point_data: {},
        cell_data: {},
        field_data: {},
    };
    assert.throws(() => m.convertCells(quad9, 'elevate'));
});

step('subdivide: one hexahedron -> 6 polyhedral children, one apex point', () => {
    // subdivide has no per-type template table: cell_rings/orient_rings
    // handle a tabulated type and a polyhedron block uniformly. One
    // polyhedral child per face (that face unfaned, plus one new triangle
    // per face edge back to a new interior point) -- automatically
    // conforming, unlike refine.
    const out = m.subdivide(cube);
    assert.equal(out.cells.length, 1);
    assert.equal(out.cells[0].type, 'polyhedron');
    // cellOffsets is per-OUTPUT-cell (one per face) -- 6 children -> 7 entries.
    assert.equal(out.cells[0].cellOffsets.length, 7);
    // Each child: 1 original quad face + 4 new triangles = 5 faces;
    // 6 children x 5 faces = 30 faces -> 31 offsets.
    assert.equal(out.cells[0].faceOffsets.length, 31);
    // One new interior point (the apex) added, nothing pruned.
    assert.equal(out.points.length, cube.points.length + 3);
});

step('subdivide: recordParentIds attaches subdivide:parent_cell', () => {
    const out = m.subdivide(cube, true);
    assert.ok('subdivide:parent_cell' in out.cell_data);
    // Parent-id arrays are integer dtype (now BigInt64Array, see roadmap §1's
    // dtype-carry item) -- Number() them before comparing to plain numbers.
    assert.deepEqual(
        Array.from(out.cell_data['subdivide:parent_cell'][0], Number),
        [0, 0, 0, 0, 0, 0],
    );
});

step('subdivide: non-3D blocks pass through unchanged', () => {
    const flatTri = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0]),
        dim: 3,
        cells: [{ type: 'triangle', data: new Int32Array([0, 1, 2]), nodesPerCell: 3 }],
        point_data: {},
        cell_data: {},
        field_data: {},
    };
    const out = m.subdivide(flatTri);
    assert.equal(out.cells[0].type, 'triangle');
    assert.deepEqual(Array.from(out.cells[0].data), Array.from(flatTri.cells[0].data));
    assert.equal(out.points.length, flatTri.points.length);
});

// Two unit hexahedra sharing one face (x=1 plane) -- the fixture agglomerate
// needs a real (non-identity) merge to exercise.
const twoHexes = {
    points: new Float64Array([
        0, 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 2, 0, 0, 2, 1, 0,
        2, 1, 1, 2, 0, 1,
    ]),
    dim: 3,
    cells: [
        {
            type: 'hexahedron',
            data: new Int32Array([0, 1, 2, 3, 4, 5, 6, 7, 4, 5, 6, 7, 8, 9, 10, 11]),
            nodesPerCell: 8,
        },
    ],
    point_data: {},
    cell_data: {},
    field_data: {},
};

step('agglomerate: two adjacent hexes merge into one polyhedron', () => {
    const out = m.agglomerate(twoHexes, 2);
    assert.equal(out.cells.length, 1);
    assert.equal(out.cells[0].type, 'polyhedron');
    // cellOffsets is per-OUTPUT-cell -- one merged cell -> 2 entries.
    assert.equal(out.cells[0].cellOffsets.length, 2);
    // 12 total face-references (6 per hex) minus the 2 references to the 1
    // shared, now-internal face.
    assert.equal(out.cells[0].faceOffsets.length, 11);
    // Points are never pruned.
    assert.equal(out.points.length, twoHexes.points.length);
});

step('agglomerate: targetGroupSize=1 is an identity grouping', () => {
    const out = m.agglomerate(twoHexes, 1);
    assert.equal(out.cells[0].cellOffsets.length, 3);  // 2 singleton groups
});

step('agglomerate rejects a non-manifold mesh', () => {
    const tets = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -1, 1, 1, 1]),
        dim: 3,
        cells: [
            {
                type: 'tetra',
                data: new Int32Array([0, 1, 2, 3, 0, 2, 1, 4, 0, 1, 2, 5]),
                nodesPerCell: 4,
            },
        ],
        point_data: {},
        cell_data: {},
        field_data: {},
    };
    assert.throws(() => m.agglomerate(tets));
});

step('tetToPoly builds one polyhedron per vertex; polyToTet fans them back', () => {
    const twoTets = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -1]),
        dim: 3,
        cells: [
            { type: 'tetra', data: new Int32Array([0, 1, 2, 3, 0, 2, 1, 4]), nodesPerCell: 4 },
        ],
        point_data: {},
        cell_data: {},
        field_data: {},
    };
    const r = m.tetToPoly(twoTets, { recordVertexIds: true }, true);
    assert.equal(r.mesh.cells.length, 1);
    assert.equal(r.mesh.cells[0].type, 'polyhedron');
    assert.equal(r.mesh.cells[0].cellOffsets.length, 6);  // 5 vertices -> 5 cells
    assert.equal(r.vertexMap.length, 5);
    assert.equal(r.numSplitVertices, 0);
    const back = m.polyToTet(r.mesh, false, true);
    assert.equal(back.mesh.cells[0].type, 'tetra');
    assert.equal(back.numExactTets, 0);
    assert.equal(back.numFannedCells, 5);
    assert.throws(() => m.tetToPoly(twoHexes));
});

step('agglomerate is reachable as a convertSurfaceOps pipeline step', () => {
    m.writeMesh('/agg.vtu', twoHexes);
    const out = m.convertSurfaceOps('/agg.vtu', '/agg.vtp', [
        { op: 'agglomerate', targetGroupSize: 2 },
    ]);
    assert.equal(out.steps[0].op, 'agglomerate');
    const rendered = m.readMesh('/agg.vtp');
    assert.ok(rendered.cells[0].data.length > 0);
});

step('refine: one hexahedron -> 8 hexahedra with 27 nodes', () => {
    const out = m.refine(cube);
    assert.equal(out.cells.length, 1);
    assert.equal(out.cells[0].type, 'hexahedron');
    assert.equal(out.cells[0].data.length, 8 * 8);
    // 8 corners + 12 edge mids + 6 face centres + 1 body centre.
    assert.equal(out.points.length, 27 * 3);
});

step('refine levels=2 matches refining twice', () => {
    const direct = m.refine(tet, 2);
    const twice = m.refine(m.refine(tet));
    assert.equal(direct.points.length, twice.points.length);
    assert.deepEqual(Array.from(direct.cells[0].data), Array.from(twice.cells[0].data));
});

step('refine rejects a cell type with no same-type subdivision', () => {
    const up = m.convertCells(tet, 'elevate');
    assert.throws(() => m.refine(up));
});

step('refine: a selection is closed up conformingly, not propagated', () => {
    // A 4 x 4 grid of quadrilaterals; refine one cell.
    const n = 4;
    const points = [];
    for (let j = 0; j <= n; ++j)
        for (let i = 0; i <= n; ++i) points.push(i, j, 0);
    const conn = [];
    for (let j = 0; j < n; ++j)
        for (let i = 0; i < n; ++i) {
            const a = j * (n + 1) + i;
            conn.push(a, a + 1, a + n + 2, a + n + 1);
        }
    const grid = {
        points: Float64Array.from(points),
        dim: 3,
        cells: [{ type: 'quad', data: Int32Array.from(conn), nodesPerCell: 4 }],
        point_data: {},
        cell_data: {},
        field_data: {},
    };

    const uniform = m.refine(grid);
    assert.equal(uniform.cells[0].data.length / 4, 64);

    const selective = m.refine(grid, 1, false, { cells: [5], recordLevels: true });
    assert.equal(selective.cells[0].type, 'quad', 'green quads stay quads');
    const nsel = selective.cells[0].data.length / 4;
    assert.ok(nsel > 16 && nsel < 64, `expected a local refinement, got ${nsel} cells`);
    assert.ok('refine:level' in selective.cell_data, 'recordLevels attaches refine:level');

    // Propagation is the always-works baseline: on a connected mesh it reaches
    // every cell, which is exactly the uniform refinement.
    const propagated = m.refine(grid, 1, false, { cells: [5], closure: 'propagate' });
    assert.equal(propagated.cells[0].data.length / 4, 64);

    // Two selectors at once is an error, surfaced as a catchable JS Error.
    assert.throws(() => m.refine(grid, 1, false, { cells: [5], region: 'nope' }));

    // And through the pipeline, which is path-based. The comparison key there is
    // `compare` because `op` is the step's own discriminant.
    m.writeMesh('/grid.vtu', grid);
    const piped = m.convertSurfaceOps('/grid.vtu', '/grid-ref.vtp', [
        { op: 'refine', cells: [5] },
    ]);
    assert.equal(piped.steps.length, 1);
    assert.equal(piped.steps[0].op, 'refine');
    const back = m.readMesh('/grid-ref.vtp');
    assert.ok(back.cells[0].data.length > 0);
});

step('refine: recordHierarchy attaches the persistent parent/child ids', () => {
    const plain = m.refine(cube, 1, false, { recordHierarchy: false });
    assert.ok(!('refine:cell_id' in plain.cell_data), 'not recorded unless asked');

    const hier = m.refine(cube, 1, false, { recordHierarchy: true });
    assert.ok('refine:cell_id' in hier.cell_data);
    assert.ok('refine:parent_id' in hier.cell_data);
    // Integer-id arrays are now BigInt64Array (roadmap §1 dtype carry);
    // Number() them so the plain-number comparisons below still work.
    const ids = Array.from(hier.cell_data['refine:cell_id'][0], Number);
    const parents = Array.from(hier.cell_data['refine:parent_id'][0], Number);
    assert.equal(new Set(ids).size, ids.length, 'ids are unique');
    // The whole cube is one cell, uniformly refined into 8 -- every child
    // therefore shares parent 0, none can be self-parented (untouched).
    assert.ok(parents.every((p) => p === 0));
    assert.ok(ids.every((id, i) => id !== parents[i]));
    // Also proves the multigrid-stencil fix: redgreen leaves no hanging
    // nodes, so refine:entity would normally never be attached at all.
    assert.ok('refine:entity' in hier.point_data);

    // And through the pipeline (PascalCase keys, generic dispatch).
    m.writeMesh('/cube.vtu', cube);
    const piped = m.convertSurfaceOps('/cube.vtu', '/cube-hier.vtu', [
        { op: 'refine', recordHierarchy: true },
    ]);
    assert.equal(piped.steps.length, 1);
    const backHier = m.readMesh('/cube-hier.vtu');
    assert.ok('refine:cell_id' in backHier.cell_data);
});

step('undoGreen: restores the coarse parent verbatim, read from coarse', () => {
    // A 4 x 4 grid of quadrilaterals; refine one cell selectively so its
    // neighbours pick up transitional (green) closures.
    const n = 4;
    const points = [];
    for (let j = 0; j <= n; ++j)
        for (let i = 0; i <= n; ++i) points.push(i, j, 0);
    const conn = [];
    for (let j = 0; j < n; ++j)
        for (let i = 0; i < n; ++i) {
            const a = j * (n + 1) + i;
            conn.push(a, a + 1, a + n + 2, a + n + 1);
        }
    const coarse = {
        points: Float64Array.from(points),
        dim: 3,
        cells: [{ type: 'quad', data: Int32Array.from(conn), nodesPerCell: 4 }],
        point_data: {},
        cell_data: {},
        field_data: {},
    };

    const fine = m.refine(coarse, 1, false, {
        cells: [5],
        recordHierarchy: true,
        recordLevels: true,
    });
    const fineCells = fine.cells[0].data.length / 4;
    const coarseCells = coarse.cells[0].data.length / 4;

    const undone = m.undoGreen(coarse, fine);
    assert.ok(undone.numGroupsUndone > 0, 'at least one green group was undone');
    assert.ok(undone.numCellsRemoved > 0);
    const undoneCells = undone.mesh.cells[0].data.length / 4;
    assert.ok(undoneCells < fineCells, 'fewer cells than the fine mesh');
    assert.ok(undoneCells > coarseCells, 'more cells than the coarse mesh (red kept)');
    assert.ok(!('refine:cell_id' in undone.mesh.cell_data), 'reserved arrays are dropped');
    assert.ok(!('refine:entity' in undone.mesh.point_data), 'reserved arrays are dropped');

    // Fails by name rather than guessing: no hierarchy at all here.
    assert.throws(() => m.undoGreen(coarse, coarse));

    // It is a two-mesh op, so it is deliberately NOT reachable as a pipeline
    // step -- the same exclusion Merge/Interpolate/Split/Diff already have
    // (it never reaches pipeline_op_table(), so this is the same generic
    // "unknown operation" message those get here, not the C++ engine's more
    // specific excluded-hint text).
    m.writeMesh('/ug-coarse.vtu', coarse);
    assert.throws(
        () => m.convertSurfaceOps('/ug-coarse.vtu', '/ug-out.vtu', [{ op: 'undoGreen' }]),
        /unknown operation 'undoGreen'/,
    );
});

step('decimate: collapses a refined cube skin, pinning its creases', () => {
    // The skin of a refined cube: 24 quads -> 48 triangles, with every cube
    // edge/corner vertex a pinned feature; only face-interior vertices go.
    const skin = m.extractSkin(m.refine(cube), true);
    const out = m.decimate(skin, 0.5);
    assert.equal(out.mesh.cells.length, 1);
    assert.equal(out.mesh.cells[0].type, 'triangle');
    assert.ok(out.mesh.cells[0].data.length / 3 < 48);
    const bounded = m.decimate(skin, -1, -1, -1, 'optimal', true, true, 30, null, false, { maxDeviation: 0.05 });
    assert.ok(bounded.deviationMet && bounded.deviation <= 0.05 && bounded.rounds >= 1);
    assert.ok(out.facesRemoved > 0);
    assert.ok(out.pointsRemoved > 0);
    assert.ok(out.collapsesRejected >= 0);
    assert.ok(out.maxErrorApplied >= 0);
});

step('dtype carry: decimate keeps an Int32Array cell tag and point id exact integers', () => {
    // As on the VTU round trip above: the mesh's own storage canonicalizes an
    // integer input to Int64 (native_mesh.hpp's canonicalize_array), so what
    // comes back is BigInt64Array, not the original Int32Array -- but every
    // value stays an exact integer rather than the pre-v11.2.0 double.
    const skin = m.extractSkin(m.refine(cube), true);
    const numPoints = skin.points.length / skin.dim;
    const withTags = {
        ...skin,
        point_data: { point_id: new Int32Array(Array.from({ length: numPoints }, (_, i) => i)) },
        cell_data: {
            cell_tag: skin.cells.map((cb) =>
                new Int32Array(new Array(cb.data.length / 3).fill(5)),
            ),
        },
    };
    const out = m.decimate(withTags, 0.5);
    assert.ok(out.mesh.point_data.point_id instanceof BigInt64Array, 'point_id stays integer');
    assert.ok(out.mesh.cell_data.cell_tag[0] instanceof BigInt64Array, 'cell_tag stays integer');
    // Every surviving id/tag came from the input, not a decimate artefact
    // (C++ keeps the surviving vertex/cell's own row -- decimate.cpp).
    const inputIds = new Set(withTags.point_data.point_id);
    assert.ok(Array.from(out.mesh.point_data.point_id).every((id) => inputIds.has(Number(id))));
    assert.ok(Array.from(out.mesh.cell_data.cell_tag[0]).every((tag) => tag === 5n));
});

step('decimate rejects a volume mesh and a missing criterion', () => {
    assert.throws(() => m.decimate(cube, 0.5), /extract_surface/);
    const skin = m.extractSkin(cube, true);
    assert.throws(() => m.decimate(skin));
});

step('decimateVolume: collapses tets in a simplexified refined cube', () => {
    const tets = m.convertCells(m.refine(cube), 'simplexify');
    assert.equal(tets.cells[0].type, 'tetra');
    const before = tets.cells[0].data.length / 4;
    const out = m.decimateVolume(tets, 0.5);
    assert.equal(out.mesh.cells[0].type, 'tetra');
    assert.ok(out.mesh.cells[0].data.length / 4 < before);
    assert.ok(out.tetsRemoved > 0);
    assert.ok(out.pointsRemoved >= 0);
    assert.ok(out.collapsesRejected >= 0);
    assert.ok(out.maxErrorApplied >= 0);

    // An out-of-range frozen id throws naming the operation, not decimate's.
    assert.throws(() => m.decimateVolume(tets, 0.5, -1, -1, 'optimal', false, true, 30, [999999]),
        /decimateVolume.*frozen node id 999999/);
});

step('decimateVolume rejects a missing criterion', () => {
    const tets = m.convertCells(m.refine(cube), 'simplexify');
    assert.throws(() => m.decimateVolume(tets));
});

// --- returnMaps: index maps opted into across the ops that prune/renumber
// (roadmap §1 "WASM parity") -- the default (omitted) stays exactly the
// pre-A5 bare-mesh / no-maps shape; these steps check the opt-in adds
// pointMap/cellMaps of the documented shape without changing anything else.
step('returnMaps: clean maps an orphan point to -1, everything else to itself', () => {
    // An extra, unreferenced point appended to the cube: clean(removeOrphans)
    // drops exactly that one, so pointMap is the identity for points 0-7 and
    // -1 for the appended orphan (point 8).
    const withOrphan = {
        ...cube,
        points: Float64Array.from([...cube.points, 5, 5, 5]),
    };
    const out = m.clean(withOrphan, false, 1e-8, true, true, true, true);
    assert.ok(out.pointMap instanceof Int32Array);
    assert.ok(Array.isArray(out.cellMaps));
    assert.deepEqual(Array.from(out.pointMap), [0, 1, 2, 3, 4, 5, 6, 7, -1]);
    assert.equal(out.pointsRemovedOrphan, 1);
    // Without returnMaps, no maps on the result (unchanged default).
    const bare = m.clean(withOrphan);
    assert.equal(bare.pointMap, undefined);
});

step('returnMaps: convertCells simplexify pointMap/cellMaps are the identity', () => {
    // Simplexify never prunes points and gives every input cell 6 children
    // starting at a contiguous run -- pointMap is the identity and cellMaps[0]
    // is [0] (the sole input cell's first child index).
    const out = m.convertCells(cube, 'simplexify', false, true);
    assert.ok(out.pointMap instanceof Int32Array);
    assert.ok(Array.isArray(out.cellMaps));
    assert.deepEqual(Array.from(out.pointMap), [0, 1, 2, 3, 4, 5, 6, 7]);
    assert.deepEqual(Array.from(out.cellMaps[0]), [0]);
    // Without returnMaps, still a bare mesh (unchanged default behaviour).
    const bare = m.convertCells(cube, 'simplexify');
    assert.equal(bare.pointMap, undefined);
    assert.ok(Array.isArray(bare.cells));
});

step('returnMaps: subdivide has cellMaps but no pointMap', () => {
    const out = m.subdivide(cube, false, true);
    assert.ok(Array.isArray(out.cellMaps));
    assert.equal(out.pointMap, undefined, 'subdivide never prunes/renumbers a point');
});

step('returnMaps: agglomerate has one flat cellMap, not per-block cellMaps', () => {
    const grid = m.refine(cube); // 8 hexahedra
    const out = m.agglomerate(grid, 8, true);
    assert.ok(out.cellMap instanceof Int32Array);
    assert.equal(out.cellMap.length, 8, 'flat, one entry per input cell');
    assert.equal(out.cellMaps, undefined);
});

step('agglomerate options: coplanar merge and sphericity gate report their counts', () => {
    const grid = m.refine(m.refine(cube)); // 64 hexahedra
    const out = m.agglomerate(grid, 8, true, { mergeCoplanarFaces: true, minSphericity: 0.5 });
    assert.ok(out.numFacesMerged > 0, 'coplanar hex faces fuse');
    assert.ok(out.numRejected >= 0);
    assert.throws(() => m.agglomerate(grid, 8, false, { bogus: 1 }), /unknown key 'bogus'/);
});

step('blendSteps and resampleSequence', () => {
    const at = (u) => ({ ...tet, point_data: { u: new Float64Array([u, u, u, u]) } });
    m.writeMesh('/rsin_0.vtu', at(0));
    m.writeMesh('/rsin_1.vtu', at(10));
    const h = m.blendSteps(at(0), at(10), 0.25);
    assert.deepEqual(Array.from(h.point_data.u), [2.5, 2.5, 2.5, 2.5]);
    const n = m.resampleSequence('/rsin_*.vtu', '/rs_out_{index}.vtu',
        { Times: [0, 0.5, 1] }, '', { timeFrom: 'index' });
    assert.equal(n, 3);
    assert.deepEqual(Array.from(m.readMesh('/rs_out_1.vtu').point_data.u), [5, 5, 5, 5]);
    assert.throws(() => m.resampleSequence('/rsin_*.vtu', '/rs_bad_{index}.vtu',
        { Times: [2] }, '', { timeFrom: 'index' }));
});

step('returnMaps: refine pointMap is the identity, cellMaps map 1 -> 8 children', () => {
    const out = m.refine(cube, 1, false, undefined, true);
    assert.deepEqual(Array.from(out.pointMap), [0, 1, 2, 3, 4, 5, 6, 7]);
    assert.deepEqual(Array.from(out.cellMaps[0]), [0]);
    assert.equal(out.mesh.cells[0].data.length / 8, 8);
});

step('returnMaps: cropBbox pointMap/cellMaps reach only the kept half', () => {
    const grid = m.refine(cube); // 8 hexahedra in a 2x2x2 arrangement
    const out = m.cropBbox(grid, [0, 0, 0], [0.5, 1, 1], 'all', false, true);
    assert.ok(out.pointMap instanceof Int32Array);
    assert.ok(Array.isArray(out.cellMaps));
    const kept = Array.from(out.pointMap).filter((v) => v >= 0).length;
    assert.equal(kept, out.mesh.points.length / 3);
});

step('returnMaps: merge gives one pointMaps/cellMaps entry per input mesh', () => {
    const a = { ...tet, points: Float64Array.from(tet.points) };
    const b = { ...tet, points: Float64Array.from(tet.points.map((v) => v + 10)) };
    const out = m.merge([a, b], false, 1e-12, true, 'intersection', false, true);
    assert.equal(out.pointMaps.length, 2);
    assert.equal(out.cellMaps.length, 2);
    assert.deepEqual(Array.from(out.pointMaps[0]), [0, 1, 2, 3]);
    assert.deepEqual(Array.from(out.pointMaps[1]), [4, 5, 6, 7]);
});

step('returnMaps: split pieces each carry their own pointMap/cellMaps', () => {
    const out = m.split(m.refine(cube), 'component', '', true);
    assert.ok(out.length >= 1);
    for (const piece of out) {
        assert.ok(piece.pointMap instanceof Int32Array);
        assert.ok(Array.isArray(piece.cellMaps));
    }
    // Without returnMaps, no maps on the pieces (unchanged default).
    const bare = m.split(m.refine(cube), 'component');
    assert.equal(bare[0].pointMap, undefined);
});

step('returnMaps: partition pieces each carry their own pointMap/cellMaps', () => {
    const out = m.partition(m.refine(cube), 2, 'sfc', 0.03, 'eco', 0, false, 0, '', true);
    assert.equal(out.length, 2);
    for (const piece of out) {
        assert.ok(piece.pointMap instanceof Int32Array);
        assert.ok(Array.isArray(piece.cellMaps));
    }
});

step('decimate is reachable as a convertSurfaceOps pipeline step', () => {
    // The pipeline runs against the loaded mesh itself, so hand it a surface
    // mesh (decimate refuses volume input by design).
    m.writeMesh('/dec.vtu', m.extractSkin(m.refine(cube), true));
    const out = m.convertSurfaceOps('/dec.vtu', '/dec.vtp', [{ op: 'decimate' }]);
    assert.equal(out.steps[0].op, 'decimate');
    assert.equal(typeof out.steps[0].facesRemoved, 'number');
    assert.ok(m.readMesh('/dec.vtp').cells[0].data.length / 3 < 48);
});

step('remesh: produces the requested cluster count on a closed surface', () => {
    // Unlike every other geometry op, the output has NO correspondence to
    // the input -- new points, new connectivity -- so it is asserted purely
    // on shape/counters, never against the input's own point/cell ids.
    const skin = m.extractSkin(cube, true);
    const out = m.remesh(skin, 40);
    assert.equal(out.mesh.cells.length, 1);
    assert.equal(out.mesh.cells[0].type, 'triangle');
    assert.equal(out.numClusters, 40);
    assert.equal(out.mesh.points.length / 3, 40);
    assert.ok(out.subdivideApplied > 0, 'the cube skin cannot support 40 clusters unsubdivided');
    assert.ok(out.numIterations >= 0);
    assert.equal(out.numIsolatedClusters, 0);
    assert.ok(out.numNonManifoldVertices >= 0);

    // The quadric ("feature-preserving") metric is accepted too.
    const outQ = m.remesh(skin, 40, -1, 10.0, 4, 100, 10, 'quadric');
    assert.equal(outQ.numClusters, 40);

    // gradation/preserveBoundary reach the C++ core and are honoured.
    const outG = m.remesh(skin, 40, -1, 10.0, 4, 100, 10, 'isotropic', 1.5, false);
    assert.equal(outG.numClusters, 40);

    // The anisotropic metric + maxAnisotropy are accepted too.
    const outA = m.remesh(skin, 40, -1, 10.0, 4, 100, 10, 'anisotropic', 0.0, true, 3.0);
    assert.equal(outA.mesh.cells[0].type, 'triangle');
    assert.ok(outA.numClusters > 0);
});

step('remesh rejects a volume mesh and a too-small cluster count', () => {
    assert.throws(() => m.remesh(cube, 10), /extract_surface/);
    const skin = m.extractSkin(cube, true);
    assert.throws(() => m.remesh(skin, 3));
});

step('remesh is reachable as a convertSurfaceOps pipeline step', () => {
    m.writeMesh('/remesh.vtu', m.extractSkin(cube, true));
    const out = m.convertSurfaceOps('/remesh.vtu', '/remesh.vtp', [
        { op: 'remesh', numClusters: 30, metric: 'quadric', gradation: 1.0 },
    ]);
    assert.equal(out.steps[0].op, 'remesh');
    assert.equal(out.steps[0].numClusters, 30);
    assert.equal(m.readMesh('/remesh.vtp').points.length / 3, 30);

    // MaxAnisotropy joins Gradation/PreserveBoundary in the same step key
    // list -- reachable through the identical generic dispatch.
    const outA = m.convertSurfaceOps('/remesh.vtu', '/remesh_aniso.vtp', [
        { op: 'remesh', numClusters: 30, metric: 'anisotropic', maxAnisotropy: 3.0 },
    ]);
    assert.equal(outA.steps[0].op, 'remesh');
    assert.ok(m.readMesh('/remesh_aniso.vtp').points.length / 3 > 0);
});

step('remeshVolume: retetrahedralizes a volume mesh directly', () => {
    // Unlike remesh, remeshVolume accepts a VOLUME mesh directly (no
    // extractSkin needed first) -- its boundary is extracted internally.
    const out = m.remeshVolume(cube, null, 0.4, null, 0, 0.1, 20000000, 20000000, 0.35,
        'pseudonormal', 'off');
    assert.equal(out.mesh.cells.length, 1);
    assert.equal(out.mesh.cells[0].type, 'tetra');
    assert.ok(out.numTets > 0);
    assert.equal(out.numTets, out.mesh.cells[0].data.length / 4);
    assert.ok(out.numVerticesWarped >= 0);
    assert.ok(out.numTetsRejected >= 0);
    assert.equal(out.numNonManifoldEdges, 0);

    // Also accepts a closed SURFACE directly, extractSkin's own output.
    const skin = m.extractSkin(cube, true);
    const outFromSurface = m.remeshVolume(skin, null, 0.4, null, 0, 0.1, 20000000, 20000000, 0.35,
        'pseudonormal', 'off', 'stuffing');
    assert.ok(outFromSurface.numTets > 0);
    assert.ok(outFromSurface.minDihedral > 10);
    const cut = m.remeshVolume(skin, null, 0.4, null, 0, 0.1, 20000000, 20000000, 0,
        'pseudonormal', 'off', 'cut');
    assert.equal(cut.numVerticesWarped, 0);
});

step('remeshVolume is reachable as a convertSurfaceOps pipeline step', () => {
    // convertSurfaceOps always ends on a boundary extraction (it is the
    // viewer's rendering pipeline), so the VTP output is the tet mesh's own
    // triangle boundary, not the tet mesh itself -- unlike the plain
    // runPipeline test above, which writes exactly what the pipeline
    // produced. The step's own counters are what actually prove the op ran.
    m.writeMesh('/rvol.vtu', cube);
    const out = m.convertSurfaceOps('/rvol.vtu', '/rvol.vtp', [
        { op: 'remeshVolume', cellSize: 0.4, watertightCheck: 'off' },
    ]);
    assert.equal(out.steps[0].op, 'remeshVolume');
    assert.ok(out.steps[0].numTets > 0);
    const rendered = m.readMesh('/rvol.vtp');
    assert.equal(rendered.cells[0].type, 'triangle');
    assert.ok(rendered.cells[0].data.length > 0);
});

step('computeCurvature satisfies Gauss-Bonnet on a closed surface', () => {
    // A cube's boundary skin: closed, consistently wound, so the angle
    // defects sum to 2*pi*chi = 4*pi exactly, whatever the tessellation.
    const skin = m.extractSurface(cube);
    const out = m.computeCurvature(skin, true, true, 'mixed-voronoi', false, true, true, '');
    assert.ok(Math.abs(out.totalAngleDefect - 4 * Math.PI) < 1e-9);
    assert.equal(out.numBoundary, 0);
    assert.equal(out.numIsolated, 0);
    assert.equal(out.numDegenerate, 0);
    assert.equal(out.quality.watertight, true);
    assert.equal(out.quality.inconsistentPairs, 0);
    assert.equal(out.mesh.points.length, skin.points.length); // a pure data step
    // Barycentric gives the same defect: it changes the dual area, and the
    // defect never touches it.
    const bary = m.computeCurvature(skin, true, true, 'barycentric');
    assert.equal(bary.totalAngleDefect, out.totalAngleDefect);
    // An unknown dual area is refused by name, not silently defaulted.
    assert.throws(() => m.computeCurvature(skin, true, true, 'nope'));
});

step('gltf writes a valid GLB header and reads it back', () => {
    const skin = m.extractSurface(cube);
    // The suffix picks the binary container.
    m.writeMesh('/cube.glb', skin);
    const bytes = m.FS.readFile('/cube.glb');
    const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    assert.equal(view.getUint32(0, true), 0x46546C67); // 'glTF'
    assert.equal(view.getUint32(4, true), 2);
    assert.equal(view.getUint32(8, true), bytes.byteLength);
    assert.equal(view.getUint32(16, true), 0x4E4F534A); // the JSON chunk first
    const jsonLength = view.getUint32(12, true);
    const json = JSON.parse(Buffer.from(bytes.subarray(20, 20 + jsonLength)).toString('utf8'));
    assert.ok(json.asset.generator.startsWith('Written by meshio++'));
    assert.equal(json.meshes[0].primitives[0].mode, 4);
    const formats = m.availableFormats ? m.availableFormats() : null;
    if (formats) {
        assert.ok(formats.writers.includes('gltf'));
        assert.ok(formats.readers.includes('gltf'));
    }
    const back = m.readMesh('/cube.glb');
    assert.ok(back.cells.length >= 1 && back.cells[0].type === 'triangle');
});

step('computeNormals splits a closed surface at its creases', () => {
    // The cube's boundary skin: 8 corners smooth, 24 once split at 30 degrees,
    // and every split normal is axis-aligned.
    const skin = m.extractSurface(cube);
    const smooth = m.computeNormals(skin);
    assert.equal(smooth.mesh.points.length, skin.points.length);
    assert.equal(smooth.numAddedPoints, 0);
    assert.equal(smooth.quality.watertight, true);
    const split = m.computeNormals(skin, true, true, 'angle', 30, true);
    assert.equal(split.mesh.points.length / 3, 24); // `points` is flat: 3 numbers per point
    assert.equal(split.numAddedPoints, 16);
    assert.equal(split.numSplitPoints, 8);
    assert.ok(split.mesh.point_data['normals']);
    assert.ok(split.mesh.point_data['normals:parent_point']);
    // An unknown weight and an out-of-range angle are refused by name.
    assert.throws(() => m.computeNormals(skin, true, false, 'nope'));
    assert.throws(() => m.computeNormals(skin, true, false, 'angle', 270));
});

step('computeCurvature is reachable as a convertSurfaceOps pipeline step', () => {
    const skin = m.extractSurface(cube);
    m.writeMesh('/curv.vtu', skin);
    const out = m.convertSurfaceOps('/curv.vtu', '/curv.vtp', [
        { op: 'curvature', recordPrincipal: true },
    ]);
    assert.equal(out.steps[0].op, 'curvature');
    assert.ok(Math.abs(out.steps[0].totalAngleDefect - 4 * Math.PI) < 1e-9);
});

step('repair rewinds, fills and splits a surface', () => {
    // The cube's skin (quads) triangulated, with two facets flipped: repair
    // rewinds exactly those and the output is watertight, no point added.
    const skin = m.convertCells(m.extractSurface(cube), 'simplexify');
    const conn = Array.from(skin.cells[0].data);
    const broken = conn.slice();
    for (const t of [0, 4]) {
        const tmp = broken[t * 3 + 1];
        broken[t * 3 + 1] = broken[t * 3 + 2];
        broken[t * 3 + 2] = tmp;
    }
    const bad = {
        points: skin.points,
        dim: 3,
        cells: [{ type: 'triangle', data: new Int32Array(broken), nodesPerCell: 3 }],
    };
    const out = m.repair(bad);
    assert.ok(out.qualityBefore.inconsistentPairs > 0);
    assert.equal(out.qualityAfter.inconsistentPairs, 0);
    assert.equal(out.qualityAfter.watertight, true);
    assert.equal(out.numFlipped, 2);
    assert.equal(out.numComponents, 1);
    assert.equal(out.numHolesDetected, 0);
    assert.equal(out.mesh.points.length, skin.points.length);

    // Drop one facet: the hole is filled by a centroid fan in a trailing block.
    const holed = {
        points: skin.points,
        dim: 3,
        cells: [{ type: 'triangle', data: new Int32Array(conn.slice(3)), nodesPerCell: 3 }],
    };
    const filled = m.repair(holed);
    assert.equal(filled.numHolesFilled, 1);
    assert.equal(filled.numFacesAdded, 3);
    assert.equal(filled.numPointsAdded, 1);
    assert.equal(filled.qualityAfter.watertight, true);
    assert.equal(filled.mesh.cells.length, 2);
    const open = m.repair(holed, true, true, false);
    assert.equal(open.numHolesDetected, 0);
    assert.equal(open.qualityAfter.boundaryEdges, 3);
    const flat = m.repair(holed, true, true, true, true, 10, 0, false, 'flat');
    assert.equal(flat.numFacesAdded, 1);
    assert.throws(() => m.repair(holed, true, true, true, true, 10, 0, false, 'smooth'), /fill_style/);
    // A volume input is refused by name.
    assert.throws(() => m.repair(cube), /extract_surface/);
});

step('repair is reachable as a convertSurfaceOps pipeline step', () => {
    const skin = m.convertCells(m.extractSurface(cube), 'simplexify');
    m.writeMesh('/rep.vtu', skin);
    const out = m.convertSurfaceOps('/rep.vtu', '/rep.vtp', [{ op: 'repair' }]);
    assert.equal(out.steps[0].op, 'repair');
    assert.equal(out.steps[0].numFlipped, 0);
});

step('shrinkwrap projects points onto a target surface', () => {
    // A z = 0 square as the target; three points land at exactly z = offset,
    // one deselected by an integer weights array.
    const target = {
        points: new Float64Array([0, 0, 0, 4, 0, 0, 4, 4, 0, 0, 4, 0]),
        dim: 3,
        cells: [{ type: 'triangle', data: new Int32Array([0, 1, 2, 0, 2, 3]), nodesPerCell: 3 }],
    };
    const cloud = {
        points: new Float64Array([1, 1, 0.5, 2, 2, -0.7, 3, 1, 1.5]),
        dim: 3,
        cells: [{ type: 'vertex', data: new Int32Array([0, 1, 2]), nodesPerCell: 1 }],
        point_data: { pick: new Float64Array([1, 0, 1]) },
    };
    const out = m.shrinkwrap(cloud, target, 0.25, 0, 'pick', '', 'angle', true, false);
    assert.equal(out.numProjected, 2);
    assert.equal(out.numSkipped, 1);
    assert.equal(out.quality.boundaryEdges, 4);
    const p = out.mesh.points;
    assert.ok(Math.abs(p[2] - 0.25) < 1e-14);
    assert.ok(Math.abs(p[5] + 0.7) < 1e-14); // unselected: untouched
    assert.ok(Math.abs(p[8] - 0.25) < 1e-14);
    assert.ok('shrinkwrap:distance' in out.mesh.point_data);
    // An unknown normal weight is refused by name.
    assert.throws(() => m.shrinkwrap(cloud, target, 0, 0, '', '', 'nope'));
    // A volume target is refused by name.
    assert.throws(() => m.shrinkwrap(cloud, cube), /extract_surface/);
});

step('sobolevDeform filters a displacement field', () => {
    // A 3x3 triangle grid with a checkerboard z-displacement: the filter damps
    // it, an array-pinned corner does not move, and a constant field is
    // preserved exactly in zero iterations.
    const n = 4;
    const pts = [];
    const disp = [];
    for (let j = 0; j < n; ++j)
        for (let i = 0; i < n; ++i) {
            pts.push(i, j, 0);
            disp.push(0, 0, (i + j) % 2 === 1 ? 0.1 : -0.1);
        }
    const conn = [];
    for (let j = 0; j < n - 1; ++j)
        for (let i = 0; i < n - 1; ++i) {
            const a = j * n + i;
            conn.push(a, a + 1, a + n + 1, a, a + n + 1, a + n);
        }
    const pin = new Float64Array(n * n);
    pin[0] = 1;
    const grid = {
        points: new Float64Array(pts),
        dim: 3,
        cells: [{ type: 'triangle', data: new Int32Array(conn), nodesPerCell: 3 }],
        point_data: { d: new Float64Array(disp), pin },
        point_data_components: { d: 3 },
    };
    const out = m.sobolevDeform(grid, 'd', 2.0, 'pin', false, true);
    assert.equal(out.converged, true);
    assert.ok(out.numIterations > 0);
    assert.equal(out.numFixed, 1);
    assert.equal(out.numIsolated, 0);
    assert.ok(out.maxDisplacement > 0 && out.maxDisplacement < 0.1);
    assert.equal(out.mesh.points[2], 0); // the pinned corner
    assert.ok('sobolev:displacement' in out.mesh.point_data);
    // A constant field with nothing pinned: exact, zero iterations.
    const flat = new Float64Array(n * n * 3);
    for (let k = 0; k < n * n; ++k) flat[k * 3 + 1] = 0.4;
    grid.point_data.c = flat;
    grid.point_data_components.c = 3;
    const moved = m.sobolevDeform(grid, 'c', 2.0);
    assert.equal(moved.numIterations, 0);
    for (let k = 0; k < n * n; ++k)
        assert.equal(moved.mesh.points[k * 3 + 1], grid.points[k * 3 + 1] + 0.4);
    // A missing array is refused by name, and so is a non-simplex block (the
    // array check runs first, so the hex mesh needs the array to reach it).
    assert.throws(() => m.sobolevDeform(grid, 'missing', 1.0), /no point_data array/);
    const hex = {
        ...cube,
        point_data: { d: new Float64Array(cube.points.length) },
        point_data_components: { d: 3 },
    };
    assert.throws(() => m.sobolevDeform(hex, 'd', 1.0), /simplexify/);
});

step('sobolevDeform is reachable as a convertSurfaceOps pipeline step', () => {
    const skin = m.convertCells(m.extractSurface(cube), 'simplexify');
    const npts = skin.points.length / 3;
    const d = new Float64Array(npts * 3);
    for (let k = 0; k < npts; ++k) d[k * 3 + 2] = k % 2 ? 0.05 : -0.05;
    skin.point_data = { ...(skin.point_data || {}), d };
    skin.point_data_components = { ...(skin.point_data_components || {}), d: 3 };
    m.writeMesh('/sobo.vtu', skin);
    const out = m.convertSurfaceOps('/sobo.vtu', '/sobo.vtp', [
        { op: 'sobolevDeform', array: 'd', lengthScale: 0.5 },
    ]);
    assert.equal(out.steps[0].op, 'sobolevDeform');
    assert.equal(out.steps[0].converged, 1);
});

step('optimizeVolume: ODT-remeshes a tetrahedral mesh', () => {
    // A tetra mesh (simplexified hex cube). optimizeVolume relocates vertices
    // and flips connectivity; the boundary is preserved and no cell inverts.
    const tetCube = m.convertCells(cube, 'simplexify');
    const out = m.optimizeVolume(tetCube, 5, true, true, true, 1e-6);
    assert.equal(out.mesh.cells.length, 1);
    assert.equal(out.mesh.cells[0].type, 'tetra');
    assert.ok(out.numTets > 0);
    assert.equal(out.mesh.points.length, tetCube.points.length); // point set invariant
    assert.ok(out.minDihedralAfter >= out.minDihedralBefore); // the worst cell never worsens
    assert.ok(out.numFlips >= 0 && out.num23Flips >= 0 && out.num32Flips >= 0);
    const energy = m.optimizeVolume(tetCube, 5, false, true, true, 1e-6, 'energy');
    assert.ok(energy.minQualityAfter >= energy.minQualityBefore - 1e-9); // monotone flips
    assert.equal(energy.numEdgeRemovals + energy.numWorstSmoothed, 0);
    assert.throws(() => m.optimizeVolume(tetCube, 5, true, true, true, 1e-6, 'best'), /objective/);
    const more = m.optimizeVolume(tetCube, 5, true, true, true, 1e-6, 'worst', 7, true, true, 30);
    assert.ok(more.minDihedralAfter >= more.minDihedralBefore && more.numInserted >= 0);
    // The default bound (20 degrees) reaches the core: 80 scattered points have worse tets.
    const points = new Float64Array(240).map(
        (_, k) => ((Math.floor(k / 3) + 1) * Math.sqrt([2, 3, 5][k % 3])) % 1);
    const cloud = m.delaunay3d({ points, dim: 3, cells: [] }).mesh;
    const bound = m.optimizeVolume(cloud, 10, true, true, true, 1e-6, 'worst', 7, true, true);
    assert.ok(bound.numInserted + bound.numReconnected > 0);
});

step('adaptVolume: coarsens a tetrahedral mesh to a size field', () => {
    const box = m.box([5, 5, 5], null, null, 'tetra');
    // geometry sizing coarsens the flat faces too, by far more than the handful of
    // collapses the input-resolution default makes on this mesh
    const out = m.adaptVolume(box, {hmin: 0.3, hmax: 0.4, boundarySizing: 'geometry'});
    assert.ok(out.numTetsAfter < out.numTetsBefore / 2);
    assert.ok(out.maxBoundaryDeviation <= out.hausd);
    assert.ok(Array.isArray(out.warnings));
    assert.throws(() => m.adaptVolume(box, {qualityMetric: 'best'}), /quality_metric/);
    assert.equal(m.adaptVolume(box, {hmax: 0.4, reconnect: true}).numInserted, 0);
});

step('adaptSurface: remeshes a sphere within its bound', () => {
    const ball = m.uvSphere(1, 32, 16);
    const out = m.adaptSurface(ball, {hausd: 0.01});
    assert.equal(out.mesh.cells[0].data.length / 3, out.numTrianglesAfter);
    assert.ok(out.maxDeviation <= out.hausd);
    assert.ok(out.minAngleAfter > out.minAngleBefore);
    assert.throws(() => m.adaptSurface(ball, {sizing: 'best'}), /sizing/);
    assert.throws(() => m.adaptSurface(ball, {bogus: 1}), /bogus/);
});

step('optimizeVolume is reachable as a convertSurfaceOps pipeline step', () => {
    const tetCube = m.convertCells(cube, 'simplexify');
    m.writeMesh('/ovol.vtu', tetCube);
    const out = m.convertSurfaceOps('/ovol.vtu', '/ovol.vtp', [
        { op: 'optimizeVolume', maxIterations: 3 },
    ]);
    assert.equal(out.steps[0].op, 'optimizeVolume');
    assert.ok(out.steps[0].numTets > 0);
});

step('subdivide is reachable as a convertSurfaceOps pipeline step', () => {
    m.writeMesh('/sub.vtu', cube);
    const out = m.convertSurfaceOps('/sub.vtu', '/sub.vtp', [{ op: 'subdivide' }]);
    assert.equal(out.steps[0].op, 'subdivide');
    // Every internal face subdivide adds is shared by exactly two children
    // and cancels out of the boundary, so the rendered surface is geometrically
    // the same box as the input -- this asserts the pipeline step actually ran
    // (a genuinely different, non-empty cell block came back), not a specific
    // facet count.
    const rendered = m.readMesh('/sub.vtp');
    assert.ok(rendered.cells[0].data.length > 0);
});

step('smooth: relaxes an interior node while pinning the boundary', () => {
    // A refined cube is a 3x3x3 node lattice: exactly one node (the body
    // centre) is interior, so it is the only one smoothing may move.
    const grid = m.refine(cube);
    const points = Float64Array.from(grid.points);
    const inside = (v) => v > 1e-9 && v < 1 - 1e-9;
    let interior = -1;
    for (let i = 0; i < points.length / 3; ++i) {
        if (inside(points[3 * i]) && inside(points[3 * i + 1]) && inside(points[3 * i + 2])) {
            interior = i;
            break;
        }
    }
    assert.notEqual(interior, -1, 'the refined cube should have an interior node');

    // Pull it off its own centroid so there is something to relax.
    points[3 * interior] += 0.2;
    const perturbed = { ...grid, points };

    const out = m.smooth(perturbed, 'laplacian', 5);
    // Geometry only: same point count, same connectivity, moved coordinates.
    assert.equal(out.mesh.points.length, perturbed.points.length);
    assert.equal(out.mesh.cells.length, perturbed.cells.length);
    assert.deepEqual(
        Array.from(out.mesh.cells[0].data),
        Array.from(perturbed.cells[0].data),
    );
    assert.notEqual(out.mesh.points[3 * interior], perturbed.points[3 * interior]);
    // The interior node is pulled back toward the centre it was moved from.
    assert.ok(
        Math.abs(out.mesh.points[3 * interior] - 0.5) <
            Math.abs(perturbed.points[3 * interior] - 0.5),
    );
    // Every boundary node is pinned, so only that one node moved.
    for (let i = 0; i < points.length / 3; ++i) {
        if (i === interior) continue;
        for (let c = 0; c < 3; ++c)
            assert.equal(out.mesh.points[3 * i + c], perturbed.points[3 * i + c]);
    }

    assert.equal(out.numNodesMoved, 1);
    assert.ok(out.maxDisplacement > 0);
    assert.equal(typeof out.numSkippedInversion, 'number');
});

step('smooth: frozen pins a node fixBoundary alone would not', () => {
    // Same setup as above, but with fixBoundary off (so nothing is pinned by
    // default) and the interior node itself passed in `frozen` -- it must
    // stay put even though it would otherwise be the one node smoothing
    // relaxes, proving `frozen` reaches the core independently of the
    // boundary/feature pins.
    const grid = m.refine(cube);
    const points = Float64Array.from(grid.points);
    const inside = (v) => v > 1e-9 && v < 1 - 1e-9;
    let interior = -1;
    for (let i = 0; i < points.length / 3; ++i) {
        if (inside(points[3 * i]) && inside(points[3 * i + 1]) && inside(points[3 * i + 2])) {
            interior = i;
            break;
        }
    }
    points[3 * interior] += 0.2;
    const perturbed = { ...grid, points };

    const out = m.smooth(perturbed, 'laplacian', 5, -1, -0.34, false, true, 30, true, [interior]);
    for (let c = 0; c < 3; ++c)
        assert.equal(out.mesh.points[3 * interior + c], perturbed.points[3 * interior + c]);

    // An out-of-range id throws naming the operation, not a silent no-op.
    assert.throws(
        () => m.smooth(perturbed, 'laplacian', 1, -1, -0.34, false, true, 30, true, [999999]),
        /smooth.*frozen node id 999999/,
    );
});

step('smooth: taubin defaults leave a structured hex block alone', () => {
    // The negative default lambda means "the method's own default" and must
    // reach the core unchanged; an already-relaxed lattice is a fixed point.
    const grid = m.refine(cube);
    const out = m.smooth(grid);
    assert.equal(out.numNodesMoved, 0);
    assert.deepEqual(Array.from(out.mesh.points), Array.from(grid.points));
});

step('smooth rejects an unknown method', () => {
    assert.throws(() => m.smooth(cube, 'not-a-method'));
});

step("smooth: method 'odt' moves a tet mesh's free vertices", () => {
    // ODT is tet-only, unlike taubin/laplacian, which run on the hex cube.
    const tets = m.convertCells(cube, 'simplexify');
    const out = m.smooth(tets, 'odt', 3, -1, -0.34, false, false, 30, true);
    assert.equal(out.mesh.cells[0].type, 'tetra');
    assert.equal(out.mesh.points.length, tets.points.length);
    assert.ok(out.numNodesMoved >= 0);

    // ODT refuses a non-tet block by name, rather than silently ignoring it.
    assert.throws(() => m.smooth(cube, 'odt'), /tet/);
});

step('interpolate: transfers fields onto a target mesh', () => {
    // Nearest: the single target point sits next to the second source point.
    const src = {
        points: new Float64Array([0, 0, 0, 1, 0, 0]),
        dim: 3,
        cells: [],
        point_data: { f: new Float64Array([10, 20]) },
        cell_data: {},
        field_data: {},
    };
    const tgt = {
        points: new Float64Array([0.9, 0, 0]),
        dim: 3,
        cells: [],
        point_data: {},
        cell_data: {},
        field_data: {},
    };
    const out = m.interpolate(src, tgt);
    assert.deepEqual(Array.from(out.point_data.f), [20]);

    // Barycentric is exact on a linear field (g = x at the cube's corners).
    const cubeSrc = { ...cube, point_data: { g: new Float64Array([0, 1, 1, 0, 0, 1, 1, 0]) } };
    const probe = {
        points: new Float64Array([0.25, 0.5, 0.5]),
        dim: 3,
        cells: [],
        point_data: {},
        cell_data: {},
        field_data: {},
    };
    const bar = m.interpolate(cubeSrc, probe, 'barycentric');
    assert.ok(Math.abs(bar.point_data.g[0] - 0.25) < 1e-12);

    assert.throws(() => m.interpolate(src, tgt, 'not-a-method'));
    assert.throws(() => m.interpolate(src, tgt, 'nearest', ['nope']));
});

step('conservativeInterpolate: mass-preservingly transfers cell_data', () => {
    // Self-remap of cell_data onto the identical triangle exactly recovers
    // the source value (100% coverage, no clipping loss).
    const tri = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0]),
        dim: 3,
        cells: [{ type: 'triangle', data: new Int32Array([0, 1, 2]), nodesPerCell: 3 }],
        point_data: {},
        cell_data: { f: [new Float64Array([7])] },
        field_data: {},
    };
    const out = m.conservativeInterpolate(tri, tri, ['f'], 0, 'suffix');
    assert.deepEqual(Array.from(out.cell_data.f_interp[0]), [7]);

    assert.throws(() => m.conservativeInterpolate(tri, tri, ['nope']));
});

step('slice: the mid-plane cross-section of the unit cube has area 1', () => {
    const sectioned = m.slice(cube, [0, 0, 0.5], [0, 0, 1], true);
    // A volume mesh sections into surface faces (triangles here).
    let area = 0;
    let nfaces = 0;
    for (const block of sectioned.cells) {
        const npc = block.nodesPerCell;
        const data = block.data;
        for (let c = 0; c < data.length / npc; ++c) {
            nfaces += 1;
            const p = [];
            for (let k = 0; k < npc; ++k) {
                const n = data[c * npc + k];
                p.push([sectioned.points[n * 3], sectioned.points[n * 3 + 1]]);
            }
            // Shoelace on the projected (x, y) ring — the section lies at z = 0.5.
            let s = 0;
            for (let k = 0; k < p.length; ++k) {
                const a = p[k];
                const b = p[(k + 1) % p.length];
                s += a[0] * b[1] - b[0] * a[1];
            }
            area += Math.abs(s) / 2;
        }
    }
    assert.ok(nfaces > 0, 'section is non-empty');
    assert.ok(Math.abs(area - 1) < 1e-9, `section area ${area} != 1`);
    assert.ok('slice:parent_cell' in sectioned.cell_data, 'parent ids attached');
    // A plane missing the mesh yields an empty section.
    const empty = m.slice(cube, [0, 0, 5], [0, 0, 1], false);
    assert.equal(empty.cells.length, 0);
    assert.throws(() => m.slice(cube, [0, 0, 0], [0, 0, 0]));
});

step('isosurface: the f = z level set of the unit cube has area 1', () => {
    // f = z on the cube's 8 corners, so the isosurface at z = 0.5 is the same
    // unit square slice() cuts there -- the data-driven route to it.
    const field = { ...cube, point_data: { f: new Float64Array([0, 0, 0, 0, 1, 1, 1, 1]) } };
    const iso = m.isosurface(field, 'f', 0.5, -1, true);
    let area = 0;
    let nfaces = 0;
    for (const block of iso.cells) {
        const npc = block.nodesPerCell;
        const data = block.data;
        for (let c = 0; c < data.length / npc; ++c) {
            nfaces += 1;
            let s = 0;
            for (let k = 0; k < npc; ++k) {
                const a = data[c * npc + k];
                const b = data[c * npc + ((k + 1) % npc)];
                s += iso.points[a * 3] * iso.points[b * 3 + 1] -
                     iso.points[b * 3] * iso.points[a * 3 + 1];
            }
            area += Math.abs(s) / 2;
        }
    }
    assert.ok(nfaces > 0, 'contour is non-empty');
    assert.ok(Math.abs(area - 1) < 1e-9, `contour area ${area} != 1`);
    // The contoured field reads back as exactly the isovalue.
    for (const v of iso.point_data.f) assert.equal(v, 0.5);
    assert.ok('iso:parent_cell' in iso.cell_data, 'parent ids attached');
    assert.ok('iso:value' in iso.cell_data && 'iso:index' in iso.cell_data, 'contours tagged');

    // Two isovalues land in one mesh, tagged and in ascending order.
    const two = m.isosurface(field, 'f', [0.75, 0.25]);
    const vals = [].concat(...two.cell_data['iso:value'].map((b) => Array.from(b)));
    assert.deepEqual([...new Set(vals)], [0.25, 0.75], 'ascending, tagged');

    // Out of range is an empty contour, not an error; a cell field has no level set.
    assert.equal(m.isosurface(field, 'f', 5).cells.length, 0);
    assert.throws(() => m.isosurface(cube, 'nope', 0.5));
    // Dual contouring faces go round interior edges: a grid has some, one cube none.
    const lattice = m.grid([4, 4, 4]);
    const z = lattice.points.filter((_, i) => i % 3 === 2);
    const dual = m.isosurface(
        { ...lattice, point_data: { f: Float64Array.from(z) } }, 'f', 1.5, -1, false, 'dual');
    assert.equal(dual.cells[0].type, 'quad');
    assert.equal(dual.cells[0].data.length / 4, 9);
    assert.throws(() => m.isosurface(field, 'f', 0.5, -1, false, 'best'), /method/);
});

step('gradient: a linear field is differentiated exactly, and the (n,3) shape survives', () => {
    // A frustum, not the unit cube: on a cube every face is a parallelogram
    // whose corner average IS its area centroid, so the exactness assertion
    // below would pass even with a broken quadrature.
    const frustum = {
        points: new Float64Array([
            0, 0, 0, 2, 0, 0, 2, 2, 0, 0, 2, 0,
            0.5, 0.5, 1, 1.5, 0.5, 1, 1.5, 1.5, 1, 0.5, 1.5, 1,
        ]),
        dim: 3,
        cells: [
            { type: 'hexahedron', data: new Int32Array([0, 1, 2, 3, 4, 5, 6, 7]), nodesPerCell: 8 },
        ],
        point_data: {},
        cell_data: {},
        field_data: {},
    };
    const f = new Float64Array(8);
    for (let i = 0; i < 8; ++i) {
        f[i] = 3 * frustum.points[i * 3] - 2 * frustum.points[i * 3 + 1] +
               5 * frustum.points[i * 3 + 2] + 7;
    }
    const field = { ...frustum, point_data: { f } };

    const g = m.gradient(field, 'f');
    assert.equal(g.numSkipped, 0);
    assert.equal(g.numFallback, 0);
    const grad = g.mesh.cell_data['f:gradient'][0];
    assert.equal(grad.length, 3, 'one cell x 3 components');
    assert.ok(Math.abs(grad[0] - 3) < 1e-12, `d/dx ${grad[0]} != 3`);
    assert.ok(Math.abs(grad[1] + 2) < 1e-12, `d/dy ${grad[1]} != -2`);
    assert.ok(Math.abs(grad[2] - 5) < 1e-12, `d/dz ${grad[2]} != 5`);

    // THE COMPONENT-COUNT ROUND-TRIP (v9.9.0's *_components maps). A flat typed
    // array carries no shape, so without the sibling map an (n, 3) gradient
    // re-enters C++ as (3n, 1). This must cross the OBJECT boundary -- a
    // path-based call never materializes a JS mesh and so cannot detect it.
    assert.equal(g.mesh.cell_data_components['f:gradient'], 3,
                 'the gradient declares 3 components');
    const back = m.gradient(g.mesh, 'f', 'gradient', 'green-gauss', 'cell', 'again');
    assert.equal(back.mesh.cell_data_components['f:gradient'], 3,
                 'the component count survives a round trip through JS');
    assert.equal(back.mesh.cell_data['f:gradient'][0].length, 3,
                 'the array is still one row of 3, not three rows of 1');

    // A 3-component input yields the (n, 9) tensor, declared as 9 components.
    const u = new Float64Array(24);
    for (let i = 0; i < 8; ++i) {
        const x = frustum.points[i * 3], y = frustum.points[i * 3 + 1], z = frustum.points[i * 3 + 2];
        u[i * 3] = 7 * z;
        u[i * 3 + 1] = 11 * x;
        u[i * 3 + 2] = 13 * y;
    }
    const vec = { ...frustum, point_data: { u }, point_data_components: { u: 3 } };
    const tensor = m.gradient(vec, 'u');
    assert.equal(tensor.mesh.cell_data_components['u:gradient'], 9, '(n, 9) tensor');
    assert.equal(tensor.mesh.cell_data['u:gradient'][0].length, 9);

    // curl of (7z, 11x, 13y) is (13, 7, 11): three distinct nonzero components,
    // so any index permutation or sign flip fails.
    const curl = m.gradient(vec, 'u', 'curl');
    const c = curl.mesh.cell_data['u:curl'][0];
    assert.equal(curl.mesh.cell_data_components['u:curl'], 3);
    assert.ok(Math.abs(c[0] - 13) < 1e-12 && Math.abs(c[1] - 7) < 1e-12 &&
              Math.abs(c[2] - 11) < 1e-12, `curl ${Array.from(c)} != 13,7,11`);

    // The point location moves the result into point_data, declared likewise.
    const atPoints = m.gradient(field, 'f', 'gradient', 'green-gauss', 'point');
    assert.equal(atPoints.mesh.point_data_components['f:gradient'], 3);
    assert.equal(atPoints.mesh.point_data['f:gradient'].length, 8 * 3);

    // Least squares on a lone cell has no neighbourhood, so the fallback fires.
    const lsq = m.gradient(field, 'f', 'gradient', 'least-squares');
    assert.equal(lsq.numFallback, 1, 'a cell with no neighbours must fall back');

    // A cell_data field has no derivative, and a scalar has no divergence.
    assert.throws(() => m.gradient(g.mesh, 'f:gradient'));
    assert.throws(() => m.gradient(field, 'f', 'divergence'));
});

step('hessian: exactly zero for a linear field, (n,9), and scalar-only', () => {
    // The exact same frustum fixture the gradient step above builds:
    // f = 3x - 2y + 5z + 7 (linear, so its Hessian is exactly zero
    // everywhere -- the one mesh-shape-independent guarantee), u a genuine
    // 3-vector (rejected: hessian is scalar-only).
    const frustum = {
        points: new Float64Array([
            0, 0, 0, 2, 0, 0, 2, 2, 0, 0, 2, 0,
            0.5, 0.5, 1, 1.5, 0.5, 1, 1.5, 1.5, 1, 0.5, 1.5, 1,
        ]),
        dim: 3,
        cells: [
            { type: 'hexahedron', data: new Int32Array([0, 1, 2, 3, 4, 5, 6, 7]), nodesPerCell: 8 },
        ],
        point_data: {},
        cell_data: {},
        field_data: {},
    };
    const f = new Float64Array(8);
    for (let i = 0; i < 8; ++i) {
        f[i] = 3 * frustum.points[i * 3] - 2 * frustum.points[i * 3 + 1] +
               5 * frustum.points[i * 3 + 2] + 7;
    }
    const field = { ...frustum, point_data: { f } };
    const u = new Float64Array(24);
    const vec = { ...frustum, point_data: { u }, point_data_components: { u: 3 } };

    const h = m.hessian(field, 'f');
    assert.equal(h.numSkipped, 0);
    const hess = h.mesh.cell_data['f:hessian'][0];
    assert.equal(hess.length, 9, 'one cell x 9 components');
    assert.equal(h.mesh.cell_data_components['f:hessian'], 9,
                 'the hessian declares 9 components');
    for (let i = 0; i < 9; ++i)
        assert.ok(Math.abs(hess[i]) < 1e-9, `hessian[${i}] = ${hess[i]} != 0`);

    // The point location moves the result into point_data, declared likewise.
    const atPoints = m.hessian(field, 'f', 'green-gauss', 'point');
    assert.equal(atPoints.mesh.point_data_components['f:hessian'], 9);
    assert.equal(atPoints.mesh.point_data['f:hessian'].length, 8 * 9);

    // A cell_data field has no derivative, and a vector field is scalar-only.
    assert.throws(() => m.hessian(h.mesh, 'f:hessian'));
    assert.throws(() => m.hessian(vec, 'u'));
});

step('estimateError: zero on a linear field, nonzero and markable on a quadratic one', () => {
    // Two unit-cube hexahedra stacked along z, sharing the z=1 face -- a
    // single-cell mesh cannot show a nonzero indicator at all, since
    // averaging one cell's own value back onto itself is a no-op.
    const pts = new Float64Array([
        0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0,
        0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1,
        0, 0, 2, 1, 0, 2, 1, 1, 2, 0, 1, 2,
    ]);
    const conn = new Int32Array([0, 1, 2, 3, 4, 5, 6, 7, 4, 5, 6, 7, 8, 9, 10, 11]);
    const twoCells = {
        points: pts, dim: 3,
        cells: [{ type: 'hexahedron', data: conn, nodesPerCell: 8 }],
        point_data: {}, cell_data: {}, field_data: {},
    };

    // Linear field: raw == recovered everywhere, so the indicator is zero.
    const lin = new Float64Array(12);
    for (let i = 0; i < 12; ++i) lin[i] = 2 * pts[i * 3] - 3 * pts[i * 3 + 1] + 0.5 * pts[i * 3 + 2];
    const linField = { ...twoCells, point_data: { f: lin } };
    const e0 = m.estimateError(linField, 'f');
    assert.equal(e0.numSkipped, 0);
    assert.ok(e0.globalError < 1e-9, `global_error ${e0.globalError} should be ~0 on a linear field`);
    assert.ok(e0.mesh.cell_data['error:zz'][0].every((v) => Math.abs(v) < 1e-9));
    assert.equal(e0.mesh.cell_data['error:marked'], undefined, 'no marking requested');

    // Quadratic field: the two cells' raw gradients genuinely differ, so
    // recovery (averaging across the shared face) gives a nonzero indicator.
    const quad = new Float64Array(12);
    for (let i = 0; i < 12; ++i) {
        const x = pts[i * 3], y = pts[i * 3 + 1], z = pts[i * 3 + 2];
        quad[i] = x * x + y * y + z * z;
    }
    const quadField = { ...twoCells, point_data: { f: quad } };
    const e1 = m.estimateError(quadField, 'f', 'zz', 'absolute', 1e-9, '', '', true);
    assert.equal(e1.numSkipped, 0);
    assert.ok(e1.globalError > 0, 'a quadratic field must give a nonzero global error');
    assert.equal(e1.mesh.cell_data['error:marked'].length, 1, 'one marked block per cell block');
    // Integer flag array, now BigInt64Array (roadmap §1 dtype carry).
    assert.ok(e1.mesh.cell_data['error:marked'][0].every((v) => Number(v) === 0 || Number(v) === 1));

    // A cell_data field has no derivative to recover; an out-of-range
    // marking_value for "fraction" is rejected.
    assert.throws(() => m.estimateError(e1.mesh, 'error:zz'));
    assert.throws(() => m.estimateError(quadField, 'f', 'zz', 'fraction', 1.5));

    // Roadmap 6.10.2: the indicator becomes a per-point size field.
    const s = m.errorSize(e1.mesh, { targetError: 1e-3 });
    assert.equal(s.numCells + s.numSkipped, 2);
    assert.equal(s.mesh.point_data.size.length, 12);
    assert.ok(s.minSize > 0 && s.minSize <= s.maxSize);
    const b = m.errorSize(e1.mesh, { targetError: 1e-3, minSize: 0.5, maxSize: 0.75, output: 'h' });
    assert.ok(b.mesh.point_data.h.every((v) => v >= 0.5 && v <= 0.75));
    assert.throws(() => m.errorSize(e1.mesh, {}), /targetError/);
    assert.throws(() => m.errorSize(e1.mesh, { targetError: 0 }), /target_error/);
    assert.throws(() => m.errorSize(e1.mesh, { targetError: 1e-3, bogus: 1 }), /bogus/);
    assert.throws(() => m.errorSize(quadField, { targetError: 1e-3 }), /error:zz/);

    // Roadmap 3.2.1: a conforming mesh reports nothing and flags no point.
    const c = m.checkConformity(e1.mesh);
    assert.equal(c.conforming, true);
    assert.equal(c.interfaceMode, 'conforming');
    assert.ok(c.mesh.point_data['conformity:hanging'].every((v) => Number(v) === 0));
    assert.throws(() => m.checkConformity(e1.mesh, { tolerance: -1 }), /tolerance/);
    assert.throws(() => m.checkConformity(e1.mesh, { bogus: 1 }), /bogus/);

    // Two tetrahedra over one face: opposite apexes are valid, the same side overlaps.
    const tets = (apex) => ({
        points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, ...apex]),
        dim: 3,
        cells: [{ type: 'tetra', data: new Int32Array([0, 1, 2, 3, 0, 2, 1, 4]), nodesPerCell: 4 }],
    });
    const ok = m.checkTetrahedra(tets([0, 0, -1]));
    assert.equal(ok.numTetrahedra, 2);
    assert.equal(ok.numOverlaps, 0);
    assert.equal(ok.valid, true);
    const flat = m.checkTetrahedra(tets([0, 0, 0.5]), { zeroVolumeFactor: 1e-3 });
    assert.equal(typeof flat.valid, 'boolean');
    assert.ok(flat.minVolume <= flat.maxVolume);
    assert.ok(Array.isArray(flat.warnings));
    assert.throws(() => m.checkTetrahedra(tets([0, 0, -1]), { zeroVolumeFactor: -1 }), /zero_volume_factor/);
    assert.throws(() => m.checkTetrahedra(tets([0, 0, -1]), { bogus: 1 }), /bogus/);

    // The repair operations: a mesh and the report object of the shared JSON.
    const open = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1]),
        dim: 3,
        cells: [{ type: 'triangle', data: new Int32Array([0, 2, 1, 0, 1, 3, 1, 2, 3]), nodesPerCell: 3 }],
    };
    assert.equal(m.splitNonManifold(open).report.num_edges_cut, 0);
    assert.equal(m.stitch(open).report.num_boundary_edges_after, 3);
    assert.equal(m.removeDegenerateFaces(open).report.num_caps_after, 0);
    assert.equal(m.resolveSelfIntersections(open).report.num_pairs_after, 0);
    assert.equal(m.fillHoles(open).report.num_holes_filled, 0);
    const filled = m.fillHoles(open, { maxHoleSize: 0, refine: false, keepBoundaries: [] });
    assert.equal(filled.report.num_faces_added, 1);
    assert.equal(m.diagnose(filled.mesh).surface.is_watertight, true);
    assert.throws(() => m.fillHoles(open, { fillStyle: 'lumpy' }), /lumpy|fill/);
    assert.throws(() => m.stitch(open, { bogus: 1 }), /bogus/);
    assert.equal(m.repairLadder(open, { maxHoleSize: 0 }).report.fully_repaired, true);
    assert.equal(m.repairLadder(open, { steps: ['clean', 'orient'] }).report.fully_repaired, false);
    assert.equal(m.wrap(open, { cellSize: 0.1, offset: 0.1 }).report.num_components, 1);
    const flippedTet = {
        points: open.points,
        dim: 3,
        cells: [{ type: 'tetra', data: new Int32Array([0, 2, 1, 3]), nodesPerCell: 4 }],
    };
    assert.equal(m.fixCellOrientation(flippedTet, { types: ['tetra'] }).report.num_flipped, 1);
    assert.ok(m.clean(open, true, 1e-8, true, true, true, false, 1e-9, -1, 'mean').weldTolerance > 0);
    assert.equal(
        m.repair(open, true, true, true, true, 10, 0, false, 'fan', 'outward', 0, false).numHolesFilled, 1,
    );

    // diagnose: the report object of the shared JSON.
    const d = m.diagnose(tets([0, 0, -1]));
    assert.equal(d.verdict, 'clean');
    assert.equal(d.surface, null);
    assert.equal(d.volume.num_cells, 2);
    assert.ok(d.quality.num_cells === 2 && d.examples.inverted_cells.length === 0);
    assert.equal(m.diagnose(tets([0, 0, -1]), { quality: false }).quality, null);
    assert.throws(() => m.diagnose(tets([0, 0, -1]), { tolerance: -1 }), /tolerance/);
    assert.throws(() => m.diagnose(tets([0, 0, -1]), { bogus: 1 }), /bogus/);
});

step('convertSurfaceOps: gradient is a chainable pipeline step', () => {
    // The pipeline is path-based and re-skins at the end, so a POINT-located
    // gradient is the one that survives to the written surface.
    const f = new Float64Array([0, 0, 0, 0, 1, 1, 1, 1]);
    m.writeMesh('/grad.vtu', { ...cube, point_data: { f } });
    const rep = m.convertSurfaceOps('/grad.vtu', '/grad.vtp', [
        { op: 'gradient', array: 'f', location: 'point', output: 'gf' },
    ]);
    assert.equal(rep.steps[0].op, 'gradient');
    assert.equal(rep.steps[0].numSkipped, 0);
    const skin = m.readMesh('/grad.vtp');
    assert.ok('gf' in skin.point_data, 'the gradient rides through the re-skin');
    // f = z on the cube, so the gradient is (0, 0, 1) everywhere.
    assert.equal(skin.point_data_components.gf, 3);
    for (let i = 0; i < skin.point_data.gf.length / 3; ++i) {
        assert.ok(Math.abs(skin.point_data.gf[i * 3 + 2] - 1) < 1e-9,
                  `d/dz ${skin.point_data.gf[i * 3 + 2]} != 1`);
    }
});

step('convertSurfaceOps: hessian is a chainable pipeline step', () => {
    // f = z on the cube is linear, so its Hessian is exactly zero -- the one
    // mesh-shape-independent guarantee, reused as the pipeline oracle too.
    const f = new Float64Array([0, 0, 0, 0, 1, 1, 1, 1]);
    m.writeMesh('/hess.vtu', { ...cube, point_data: { f } });
    const rep = m.convertSurfaceOps('/hess.vtu', '/hess.vtp', [
        { op: 'hessian', array: 'f', location: 'point', output: 'hf' },
    ]);
    assert.equal(rep.steps[0].op, 'hessian');
    assert.equal(rep.steps[0].numSkipped, 0);
    const skin = m.readMesh('/hess.vtp');
    assert.ok('hf' in skin.point_data, 'the hessian rides through the re-skin');
    assert.equal(skin.point_data_components.hf, 9);
    for (let i = 0; i < skin.point_data.hf.length; ++i)
        assert.ok(Math.abs(skin.point_data.hf[i]) < 1e-9, `hf[${i}] = ${skin.point_data.hf[i]} != 0`);
});

step('partition: refined hexahedra decompose into 2 balanced pieces', () => {
    const grid = m.refine(cube);  // 8 hexahedra
    const pieces = m.partition(grid, 2);
    assert.equal(pieces.length, 2);
    assert.equal(pieces[0].partId, 0);
    assert.equal(pieces[1].partId, 1);
    let total = 0;
    for (const piece of pieces) {
        // Blocks are kept 1:1 with the input (unlike split).
        assert.equal(piece.mesh.cells.length, grid.cells.length);
        total += piece.mesh.cells[0].data.length / 8;
    }
    assert.equal(total, 8);

    const labels = m.partitionLabels(grid, 2);
    assert.equal(labels.length, 1);
    assert.equal(labels[0].length, 8);
    for (const p of labels[0]) {
        assert.ok(p >= 0 && p < 2);
    }
});

step('partition: kahip runs in the full artifact, stays compiled out of the lean pair', () => {
    if (!full) {
        assert.throws(() => m.partition(cube, 2, 'kahip'), /MESHIOPLUSPLUS_WITH_KAHIP/);
        return;
    }
    assert.equal(m.hasKahip(), true, 'the full artifact links KaHIP');
    const grid = m.refine(cube);  // 8 hexahedra, as in the SFC step above
    const pieces = m.partition(grid, 2, 'kahip');
    assert.equal(pieces.length, 2);
    let total = 0;
    for (const piece of pieces) {
        assert.equal(piece.mesh.cells.length, grid.cells.length);
        total += piece.mesh.cells[0].data.length / 8;
    }
    assert.equal(total, 8);
    const labels = m.partitionLabels(grid, 2, 'kahip');
    assert.equal(labels.length, 1);
    assert.equal(labels[0].length, 8);
    for (const p of labels[0]) {
        assert.ok(p >= 0 && p < 2);
    }
});

// The unit cube as a closed, outward-wound triangle surface: the distance
// bindings need a watertight surface, and the other fixtures here are volumes.
const cubeSurface = {
    points: new Float64Array([
        0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0,
        0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1,
    ]),
    dim: 3,
    cells: [{
        type: 'triangle',
        data: new Int32Array([
            0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7,
            0, 1, 5, 0, 5, 4, 1, 2, 6, 1, 6, 5,
            2, 3, 7, 2, 7, 6, 3, 0, 4, 3, 4, 7,
        ]),
        nodesPerCell: 3,
    }],
    point_data: {},
    cell_data: {},
    field_data: {},
};

step('grid builds a lattice from nothing', () => {
    const g = m.grid([2, 2, 2]);
    assert.equal(g.points.length, 27 * 3);
    assert.equal(g.cells.length, 1);
    assert.equal(g.cells[0].type, 'hexahedron');
    // An empty lattice is a legal request, not a throw.
    assert.equal(m.grid([0, 0, 0]).points.length, 0);
});

step('the parametric generators build meshes and refuse bad requests', () => {
    const box = m.box([2, 2, 2], null, null, 'tetra', 2);
    assert.equal(box.cells[0].type, 'tetra10');
    const sphere = m.uvSphere(1, 8, 4, null, 'quad');
    assert.deepEqual(sphere.cells.map((c) => c.type), ['quad', 'triangle']);
    assert.equal(m.rectangle([3, 2], null, null, 'triangle', 'center').points.length, 18 * 3);
    assert.equal(m.icosaSphere(1, 1).points.length, 42 * 3);
    assert.equal(m.disk(1, 3, null, 'triangle').cells[0].type, 'triangle');
    assert.equal(m.cylinder(1, 1, 2, 2, null, 'wedge').cells[0].type, 'wedge');
    assert.deepEqual(m.referenceCells(['tetra', 'wedge']).cells.map((c) => c.type),
        ['tetra', 'wedge']);
    assert.equal(m.referenceCells(null, true).cells.length, 7);
    // The planar domains: closed-form point counts, and an annulus sector keeps
    // its seam apart where a full ring welds it.
    assert.equal(m.referenceTriangle(3).points.length, 10 * 3);
    assert.equal(m.ngon(5, 1, 2).points.length, 16 * 3);
    assert.equal(m.annulus(0.5, 1, 12, 3).points.length, 48 * 3);
    assert.equal(m.annulus(0.5, 1, 6, 2, Math.PI / 2).points.length, 21 * 3);
    assert.equal(m.lshape(3).points.length, 40 * 3);
    assert.equal(m.plateWithHole(0.25, 1, 3, 2).points.length, 36 * 3);
    assert.equal(m.honeycomb([3, 2]).points.length, 22 * 3);
    assert.equal(m.line(4, null, [0, 0, 2]).points.length, 5 * 3);
    assert.equal(m.circle(1, 6, null, 2).points.length, 12 * 3);
    assert.equal(m.helix(1, 1, 2, 10).points.length, 11 * 3);
    assert.equal(m.spherePoints(7).points.length, 7 * 3);
    assert.equal(m.boxPoints(7, null, null, 3).points.length, 7 * 3);
    assert.equal(m.tetraSphere(1, 1).points.length, 10 * 3);
    assert.equal(m.octaSphere(1, 1).points.length, 18 * 3);
    assert.equal(m.cubeSphere(1, 2).points.length, 26 * 3);
    assert.equal(m.geoSphere(1, 2).points.length, 42 * 3);
    assert.equal(m.torus(1, 0.25, 6, 4).points.length, 24 * 3);
    assert.equal(m.moebius(1, 0.5, 6, 2).points.length, 18 * 3);
    assert.equal(m.tube(1, 1, 6, 2).points.length, 18 * 3);
    assert.equal(m.cone(1, 1, 6, 2).points.length, 20 * 3);
    assert.equal(m.capsule(0.5, 1, 6, 1, 2).points.length, 26 * 3);
    assert.equal(m.boxSurface([1, 2, 3]).points.length, 24 * 3);
    assert.equal(m.platonic('dodecahedron').points.length, 20 * 3);
    assert.equal(m.ball(1, 1).points.length, 27 * 3);
    assert.equal(m.sphericalShell(0.5, 1, 2, 1).points.length, 52 * 3);
    assert.equal(m.pipe(0.5, 1, 1, 6, 1, 2).points.length, 36 * 3);
    assert.equal(m.fichera(1).points.length, 26 * 3);
    assert.equal(m.solidTorus(1, 0.25, 2, 5).points.length, 45 * 3);
    assert.equal(m.box(null, null, null, 'hexahedron', 2, 20000000, true).points.length, 27 * 3);
    assert.throws(() => m.platonic('sphere'));
    assert.throws(() => m.plateWithHole(0.9));
    assert.throws(() => m.box([2, 2, 2], null, null, 'blob'));
    assert.throws(() => m.box([100, 100, 100], null, null, 'hexahedron', 1, 1000));
});

step('octree is fine only where the skin is', () => {
    const tree = m.octree(cubeSurface, null, 0, 3,
        [-0.5, -0.5, -0.5, 1.5, 1.5, 1.5], 0, 0, 0, 0, 'face', 'inside', 'pseudonormal',
        false, false, 20000000, 'off');
    assert.equal(tree.dimension, 3);
    assert.ok(tree.numLeaves > 0);
    assert.equal(tree.finestLevel, 3);
    assert.equal(tree.mesh.cells[0].type, 'hexahedron');
    assert.throws(() => m.octree(cubeSurface, null, 0, 3, null, 0, 0, 0, 0, 'diagonal'));
    const conforming = m.octree(cubeSurface, null, 0, 3,
        [-0.5, -0.5, -0.5, 1.5, 1.5, 1.5], 0, 0, 0, 0, 'face', 'all', 'pseudonormal',
        false, false, 20000000, 'off', 'templates');
    assert.equal(conforming.numHanging, 0);
    assert.throws(() => m.octree(cubeSurface, null, 0, 3, null, 0, 0, 0, 0, 'face', 'all',
        'pseudonormal', false, false, 20000000, 'off', 'wedges'));
});

step('octreeMesh meshes the inside of a skin', () => {
    // The default output: conforming tetrahedra fitted to the closed cube.
    const tet = m.octreeMesh(cubeSurface, { maxSize: 0.5, minSize: 0.125 });
    assert.equal(tet.output, 'tet');
    assert.ok(tet.mesh.cells.length > 0);
    for (const block of tet.mesh.cells) assert.equal(block.type, 'tetra');
    assert.ok(tet.numTetrahedra > 0);
    assert.equal(tet.numHexahedra, 0);
    assert.equal(tet.numCells, tet.numTetrahedra);
    assert.equal(tet.numInverted, 0);
    assert.ok(tet.minDihedral > 0);
    assert.ok(tet.numLeaves > 0);
    assert.ok(Array.isArray(tet.leavesPerLevel) && tet.leavesPerLevel.length > 0);
    assert.equal(tet.rootCells.length, 3);
    assert.equal(tet.origin.length, 3);
    assert.ok(Array.isArray(tet.warnings));
    assert.ok(Array.isArray(tet.timings));
    for (const t of tet.timings) {
        assert.equal(typeof t[0], 'string');
        assert.equal(typeof t[1], 'number');
    }
    assert.equal(typeof tet.guaranteeApplies, 'boolean');
    assert.ok('sdf:distance' in tet.mesh.point_data);

    // Castellated: the inside leaves as hexahedra.
    const cast = m.octreeMesh(cubeSurface,
        { output: 'castellated', maxSize: 0.5, minSize: 0.125 });
    assert.equal(cast.output, 'castellated');
    assert.equal(cast.mesh.cells[0].type, 'hexahedron');
    assert.ok(cast.numHexahedra > 0);
    assert.equal(cast.numTetrahedra, 0);
    assert.equal(cast.hausdorffToSkin, -1);

    assert.throws(() => m.octreeMesh(cubeSurface, { bogus: 1 }), /bogus/);
    assert.throws(() => m.octreeMesh(cubeSurface, { output: 'prism' }));
    const hex = m.octreeMesh(cubeSurface,
        { output: 'hex', maxSize: 0.25, hexRetries: 1, hexBalance: 'weak' });
    assert.ok(hex.numHexRetries >= 0 && hex.minScaledJacobian > 0);
    assert.throws(() => m.octreeMesh(cubeSurface, { minSize: 1, maxSize: 0.5 }));
    assert.throws(() => m.octreeMesh(cubeSurface, { bounds: [0, 0, 0] }), /bounds/);
});

step('voxelize keeps the whole box, the shell, or the interior', () => {
    const q = m.surfaceWatertightCheck(cubeSurface);
    assert.equal(q.watertight, true);
    assert.equal(q.boundaryEdges, 0);

    const all = m.voxelize(cubeSurface, [4, 4, 4]);
    assert.equal(all.numOccupied, 64);
    assert.deepEqual(Array.from(all.dims), [4, 4, 4]);
    assert.ok(Math.abs(all.spacing[0] - 0.25) < 1e-12);

    const inside = m.voxelize(cubeSurface, [5, 5, 5], 0,
        [-0.5, -0.5, -0.5, 1.5, 1.5, 1.5], 0, 0, 'inside', 'pseudonormal', false,
        20000000, 'off');
    assert.equal(inside.numOccupied, 27);

    // An unknown fill fails by name rather than silently defaulting.
    assert.throws(() => m.voxelize(cubeSurface, [2, 2, 2], 0, null, 0, 0, 'solid'));

    // 2-D pixels in an explicit plane; an unknown plane is refused.
    const flat = m.voxelize(cubeSurface, [4, 2, 0], 0, null, 0, 0, 'all', 'pseudonormal',
        false, 20000000, 'off', 'yz');
    assert.deepEqual(Array.from(flat.dims), [4, 2, 1]);
    assert.throws(() => m.voxelize(cubeSurface, [4, 2, 0], 0, null, 0, 0, 'all',
        'pseudonormal', false, 20000000, 'off', 'uv'));
});

step('sampleDistance matches the cube\'s closed form', () => {
    // The centre is 0.5 in; the other two are 1.0 out.
    const d = m.sampleDistance(cubeSurface,
        [0.5, 0.5, 0.5, 2.0, 0.5, 0.5, -1.0, 0.5, 0.5], 'pseudonormal', 0, 'off');
    assert.equal(d.length, 3);
    assert.ok(Math.abs(d[0] + 0.5) < 1e-12, `expected -0.5, got ${d[0]}`);
    assert.ok(Math.abs(d[1] - 1.0) < 1e-12);
    assert.ok(Math.abs(d[2] - 1.0) < 1e-12);
});

step('distanceToSurface attaches sdf:distance as ordinary point data', () => {
    const q = m.grid([2, 2, 2], [-0.5, -0.5, -0.5], [1, 1, 1]);
    const out = m.distanceToSurface(q, cubeSurface, 'pseudonormal', 'corner', 0, true, 'off');
    assert.equal(out.numBanded, 0);
    assert.equal(out.quality.watertight, true);
    assert.ok('sdf:distance' in out.mesh.point_data);
    assert.ok('sdf:inside' in out.mesh.point_data);
});

step('computeSdf generates the grid and the field in one call', () => {
    const g = m.computeSdf(cubeSurface, 'voxel', [4, 4, 4], 0, null, 0, 0.1, 8, 4, 1,
        true, 20000000, 'pseudonormal', 'corner', 0, 'off');
    assert.deepEqual(Array.from(g.dims), [4, 4, 4]);
    assert.equal(g.maxDepth, 0);
    assert.ok('sdf:distance' in g.mesh.point_data);
    assert.equal(g.mesh.cells[0].data.length, 64 * 8);
    // The header rides across as ordinary numeric field_data, so every binding
    // carries it -- but no FORMAT does, which is why .vti exists.
    assert.ok('sdf:origin' in g.mesh.field_data);
    assert.ok('sdf:spacing' in g.mesh.field_data);

    // The octree refines only near the surface.
    const tree = m.computeSdf(cubeSurface, 'octree', null, 0, null, 0, 0.1, 4, 2, 1,
        true, 20000000, 'pseudonormal', 'corner', 0, 'off');
    assert.equal(tree.maxDepth, 2);
    const n = tree.mesh.cells[0].data.length / 8;
    assert.ok(n > 64 && n < 4096, `octree produced ${n} cells`);

    // resolution/cellSize size a voxel grid; an octree's finest cell is already
    // determined, so passing one is an error rather than a preference.
    assert.throws(() => m.computeSdf(cubeSurface, 'octree', [4, 4, 4]));
    assert.throws(() => m.computeSdf(cubeSurface, 'quadtree', [4, 4, 4]));
});

step('cropPredicate keeps the cells a data comparison selects', () => {
    const dom = m.grid([4, 4, 4], [-0.5, -0.5, -0.5], [0.5, 0.5, 0.5]);
    const field = m.distanceToSurface(dom, cubeSurface, 'pseudonormal', 'center', 0, false,
        'off');
    const kept = m.cropPredicate(field.mesh, 'sdf:distance', '<', 0);
    assert.equal(kept.cells[0].data.length, 8 * 8);
    // There is no `mode`: a cell_data value is already one per cell.
    assert.throws(() => m.cropPredicate(field.mesh, 'sdf:distance', '~', 0));
    assert.throws(() => m.cropPredicate(field.mesh, 'nope', '<', 0));
});

step('Voxelize is a chainable pipeline step', () => {
    // It is the one step that REPLACES geometry rather than transforming it:
    // a triangle skin goes in and a hexahedron lattice comes out.
    m.writeMesh('/vox-in.vtu', cubeSurface);
    m.convertSurfaceOps('/vox-in.vtu', '/vox-out.vtu',
        [{ op: 'voxelize', resolution: [3, 3, 3] }]);
    const out = m.readMesh('/vox-out.vtu');
    // convertSurfaceOps skins whatever the chain produces, so a 3x3x3 lattice
    // comes back as its boundary: 6 faces x 9 quads. That the result is quads
    // rather than triangles is itself the evidence the step ran -- the input
    // was a triangle skin.
    assert.equal(out.cells[0].type, 'quad');
    assert.equal(out.cells[0].data.length, 54 * 4);
});

step('provenance is opt-in, scoped, and readable back', () => {
    const mesh = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0]),
        dim: 3,
        cells: [{ type: 'triangle', data: new Int32Array([0, 1, 2]), nodesPerCell: 3 }],
    };

    // Default (no scope): exactly the one-line credit, unchanged since v10.15.0.
    m.writeMesh('/off.obj', mesh, 'obj');
    const off = m.readProvenance('/off.obj');
    assert(off.recognised, 'default write should still carry the credit line');
    assert(off.lines.length === 1, `default write leaked a block: ${off.lines}`);

    // Scoped: the full block, and the scope closes on the way out.
    m.withProvenance(1, () => {
        m.provenanceSetSource('in.msh', 'gmsh');
        m.provenanceNote('regions-dropped', 'Side regions have no OBJ equivalent');
        m.writeMesh('/on.obj', mesh, 'obj');
    });
    const on = m.readProvenance('/on.obj');
    assert(on.recognised, 'scoped write should be recognised');
    assert(on.lines.some((l) => l.includes('in.msh')), 'source missing from block');
    assert(
        on.lines.some((l) => l.includes('regions-dropped')),
        'note missing from block',
    );

    // The scope must not have survived the callback.
    m.writeMesh('/after.obj', mesh, 'obj');
    assert(
        m.readProvenance('/after.obj').lines.length === 1,
        'the scope leaked past withProvenance',
    );

    // A throw inside the body still closes the scope -- the whole reason
    // withProvenance exists rather than raw begin/end.
    try {
        m.withProvenance(1, () => {
            throw new Error('boom');
        });
    } catch (e) {
        if (e.message !== 'boom') throw e;
    }
    m.writeMesh('/after2.obj', mesh, 'obj');
    assert(
        m.readProvenance('/after2.obj').lines.length === 1,
        'a throw inside withProvenance stranded the scope',
    );
});

step('every binding is reachable through the wrapper', () => {
    // Regression guard for the v7.2.1 class of bug: every binding must be
    // forwarded by src/index.mjs, not merely bound in js_bindings.cpp.
    // This list is exhaustive on purpose -- it used to cover only the geometry
    // ops, which left the I/O and data surfaces unguarded.
    for (const name of [
        'readMesh',
        'readMeshSelective',
        'readMetadata',
        'readerSupportsOptions',
        'writeMesh',
        'convert',
        'convertSurface',
        'convertSurfaceOps',
        'surfaceBuffersOps',
        'runPipeline',
        'numNodesPerCell',
        'topologicalDimension',
        'availableFormats',
        'hasOcct',
        'hasNetgen',
        'hasMmg',
        'hasMmgElas',
        'adapt',
        'discretizeLevelset',
        'meshDomain',
        'move',
        'metricFromHessian',
        'tetrahedralize',
        'hasZstd',
        'hasLz4',
        'hasMeshopt',
        'hasDraco',
        'hasBzip2',
        'buildFlavour',
        'fitCad',
        'refinePatches',
        'withProvenance',
        'provenanceBegin',
        'provenanceEnd',
        'provenanceNote',
        'provenanceSetSource',
        'provenanceSetTarget',
        'readProvenance',
        'dataDrop',
        'dataKeep',
        'dataRename',
        'dataPointToCell',
        'dataCellToPoint',
        'dataCalc',
        'dataCondition',
        'tensorInvariants',
        'dataInfo',
        'dataIntegrate',
        'extractSurface',
        'extractSkin',
        'attachQuality',
        'sniffFormat',
        'reorder',
        'computeBandwidth',
        'diff',
        'meshesEqual',
        'merge',
        'transform',
        'clean',
        'smooth',
        'interpolate',
        'conservativeInterpolate',
        'undoGreen',
        'slice',
        'isosurface',
        'gradient',
        'hessian',
        'estimateError',
        'errorSize',
        'cropBbox',
        'cropPlane',
        'cropPredicate',
        'split',
        'convertCells',
        'subdivide',
        'agglomerate',
        'refine',
        'decimate',
        'remesh',
        'remeshVolume',
        'optimizeVolume',
        'partition',
        'partitionLabels',
        // Regular grids and signed distance. `grid` is the only binding here
        // that takes no input mesh: it creates one.
        'grid',
        'voxelize',
        'octree',
        'octreeMesh',
        'surfaceWatertightCheck',
        'sampleDistance',
        'distanceToSurface',
        'computeSdf',
        'computeCurvature',
        'repair',
        'shrinkwrap',
        'sobolevDeform',
        'stats',
        'meshBackend',
        'hasCgnslib',
        'parallelBackend',
        // The transient-XDMF surface is a handle, so the wrapper forwards one
        // factory rather than the seven raw xdmfSeries* bindings; the series
        // steps below assert the handle's own methods, which is where a
        // missing raw forward would show up.
        'createXdmfTimeSeriesWriter',
        // Sequences (multi-file / transient datasets) over MEMFS paths.
        'sequenceEntries',
        'sequenceToTimeseries',
        'timeseriesToSequence',
    ]) {
        assert.equal(typeof m[name], 'function', `${name} is not forwarded by the wrapper`);
    }
});

step('a forwarded geometry operation actually runs', () => {
    const skin = m.extractSurface(cube);
    assert.equal(skin.cells[0].type, 'quad');
    assert.equal(skin.cells[0].data.length, 6 * 4);

    const s = m.stats(cube);
    assert.equal(s.numPoints, 8);
    assert.equal(s.numInverted, 0);

    const pieces = m.split(cube, 'type');
    assert.equal(pieces.length, 1);
    assert.equal(pieces[0].key, 'hexahedron');

    assert.equal(m.meshesEqual(cube, cube), true);
    assert.equal(typeof m.meshBackend(), 'string');
});

step('availableFormats reports what this build can read and write', () => {
    const { readers, writers } = m.availableFormats();
    assert.ok(Array.isArray(readers) && Array.isArray(writers));
    assert.ok(readers.includes('vtu') && writers.includes('vtu'));
    // The two lists genuinely differ: gmsh22 is write-only (reading goes through
    // gmsh, which detects the version). A viewer that assumes one list would
    // offer broken menu items. svg, tikz and gltf read back the files meshio++
    // writes, so they are in both.
    assert.ok(writers.includes('gmsh22') && !readers.includes('gmsh22'));
    assert.ok(readers.includes('gltf') && writers.includes('gltf'));
    assert.ok(readers.includes('svg') && writers.includes('svg'));
    assert.ok(readers.includes('tikz') && writers.includes('tikz'));
    // openfoam was read-only until v9.20.0 -- this step used to assert that.
    assert.ok(readers.includes('openfoam') && writers.includes('openfoam'));
    // The HDF5- and netCDF-backed formats are in this build too (the wasm32
    // libhdf5/libnetcdf come from build/build-wasm-deps.sh) -- if any of these
    // is missing, the artifact was linked without its dependency and the
    // regression is silent everywhere else, since the registry simply omits
    // the entry rather than failing.
    for (const fmt of ['cgns', 'h5m', 'hmf', 'med', 'vtkhdf', 'exodus'])
        assert.ok(readers.includes(fmt) && writers.includes(fmt), `missing format: ${fmt}`);
    // Sorted, so a UI can render them without sorting again.
    assert.deepEqual(readers, [...readers].sort());
    assert.deepEqual(writers, [...writers].sort());
    // gmsh22 is a WRITE-ONLY registry key (reading auto-detects the version
    // from the file itself, so there is no separate "gmsh22" reader) --
    // before this entry, WASM could select only the lossy 4.1 writer and had
    // no way to reach the one that round-trips region MEMBERSHIP.
    assert.ok(writers.includes('gmsh22') && !readers.includes('gmsh22'));
    // .vti (VTK XML ImageData), v9.25.0: the one format whose Origin/Spacing/
    // WholeExtent attributes ARE a generated grid's header, so it is the only
    // one that round-trips it. Both directions.
    assert.ok(readers.includes('vti') && writers.includes('vti'));
    // .vts (VTK XML StructuredGrid), v11.6.0 (roadmap §1 tier B4): the
    // explicit-points sibling of .vti -- same implicit connectivity, but a
    // curved structured mesh reads correctly too. Both directions.
    assert.ok(readers.includes('vts') && writers.includes('vts'));
    // .vtr (VTK XML RectilinearGrid), same tier: per-axis coordinate arrays
    // instead of a uniform Origin/Spacing pair. Both directions.
    assert.ok(readers.includes('vtr') && writers.includes('vtr'));
    // .vtm (VTK XML MultiBlock), same tier, part 3 of 3: an index plus one
    // .vtu piece per cell block. Both directions.
    assert.ok(readers.includes('vtm') && writers.includes('vtm'));
    // Point-cloud files (roadmap section 1.1, v15.1.0): PCL's .pcd and headerless .xyz.
    for (const fmt of ['pcd', 'xyz'])
        assert.ok(readers.includes(fmt) && writers.includes(fmt), `missing format: ${fmt}`);
    // LS-DYNA keyword decks (roadmap section 1.1, v15.2.0): .k, .key and .dyn.
    assert.ok(readers.includes('lsdyna') && writers.includes('lsdyna'));
    // Code_Aster native meshes (roadmap section 1.1, v16.0.0): .mail, both directions.
    assert.ok(readers.includes('code_aster') && writers.includes('code_aster'));
    // COMSOL binary meshes (roadmap section 1.2, v16.1.0): .mphbin, both directions.
    assert.ok(readers.includes('mphbin') && writers.includes('mphbin'));
    // CalculiX results (roadmap section 1.1, v15.3.0; the ASCII writer of roadmap 3.2.1): both ways.
    assert.ok(readers.includes('frd') && writers.includes('frd'));
    // Elmer mesh directories and FEBio .feb (v16.2.0) both ways; FEBio .xplt both ways (roadmap 3.2.7).
    for (const fmt of ['elmer', 'febio', 'xplt'])
        assert.ok(readers.includes(fmt) && writers.includes(fmt), `missing format: ${fmt}`);
    // Patran neutral, Femap neutral and MFEM (v16.5.0) both ways.
    for (const fmt of ['patran', 'femap', 'mfem'])
        assert.ok(readers.includes(fmt) && writers.includes(fmt), `missing format: ${fmt}`);
    // Abaqus .fil (v16.7.0) read-only; Z88 and libMesh (its writer is v16.11.0),
    // OpenRadioss starter decks (read v16.7.0, written v16.17.0) and
    // OpenRadioss time-history files (read v16.12.0, written since) both ways.
    // OpenRadioss animation files (read v16.11.0, written since) and LS-DYNA binouts and
    // Abaqus results files (read v16.12.0 and v16.7.0, written since) both ways.
    for (const fmt of ['z88', 'libmesh', 'radioss', 'radioss_th', 'lsdyna_binout', 'abaqus_fil', 'radioss_anim'])
        assert.ok(readers.includes(fmt) && writers.includes(fmt), `missing format: ${fmt}`);
    // MSC Marc decks (read v16.8.0, written v16.17.0) and Marc post files (.t19, written
    // too) both ways; the full rotor of a cyclic Ansys .rst (v16.8.0) read-only.
    assert.ok(readers.includes('marc') && writers.includes('marc'));
    for (const fmt of ['marc_t19'])
        assert.ok(readers.includes(fmt) && writers.includes(fmt), `missing format: ${fmt}`);
    for (const fmt of ['ansys_rst_cyclic'])
        assert.ok(readers.includes(fmt) && !writers.includes(fmt), `bad format: ${fmt}`);
    // LS-DYNA d3plot state databases (read v16.9.0, written since) and Nastran OP2 results
    // (read v16.9.0, written since) go both ways.
    assert.ok(readers.includes('lsdyna_d3plot') && writers.includes('lsdyna_d3plot'));
    assert.ok(readers.includes('nastran_op2') && writers.includes('nastran_op2'));
    // MSC Nastran HDF5 results (roadmap section 1.1, v15.7.0; written since): both ways.
    assert.ok(readers.includes('nastran_h5') && writers.includes('nastran_h5'));
    // DOLFINx VTX and Tecplot SZL (v16.13.0) need ADIOS2 and TecIO, which the
    // Emscripten build never links: compiled out, like KaHIP.
    for (const fmt of ['vtx', 'szplt'])
        assert.ok(!readers.includes(fmt) && !writers.includes(fmt), `unexpected format: ${fmt}`);
    // STEP goes both ways in every build (a B-rep is read by the full one); IGES
    // is read only where OpenCASCADE is linked, the full artifact (roadmap 6.2.1).
    assert.ok(writers.includes('step') && !writers.includes('iges'));
    assert.ok(readers.includes('step'));
    assert.equal(readers.includes('iges'), full, `iges reader in the ${full ? 'full' : 'lean'} build`);
});

step('STEP: the triangles a file stores need no CAD kernel', () => {
    m.FS.writeFile('/face.step', [
        "ISO-10303-21;",
        "HEADER;",
        "ENDSEC;",
        "DATA;",
        "#1=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));",
        "#2=TRIANGULATED_FACE('',#1,3,(),$,(),((1,2,3)));",
        "#3=TESSELLATED_SHAPE_REPRESENTATION('',(#2),$);",
        "ENDSEC;",
        "END-ISO-10303-21;",
    ].join('\n'));
    for (const geometry of ['auto', 'tessellated']) {
        const mesh = m.readMeshSelective('/face.step', { cadRead: { geometry } });
        assert.equal(mesh.points.length, 9);
    }
    assert.throws(() => m.readMeshSelective('/face.step', { cadRead: { geometry: 'mesh' } }), /tessellated/);
});

step('MMG: the full artifact remeshes, the lean one names it (roadmap 3.1.8)', () => {
    const sq = m.rectangle([4, 4], null, null, 'triangle');
    const n = sq.points.length / 3;
    // metricFromHessian needs no MMG: both artifacts. f = x^2 + 10 y^2.
    const h = new Float64Array(n * 9);
    for (let i = 0; i < n; ++i) {
        h[9 * i] = 2;
        h[9 * i + 4] = 20;
    }
    const withH = { ...sq, point_data: { h }, point_data_components: { h: 9 } };
    const metric = m.metricFromHessian(withH, { hessian: 'h', error: 0.01, hmin: 1e-3, hmax: 10 });
    assert.equal(metric.point_data.metric.length, n * 6);
    assert.throws(() => m.metricFromHessian(withH, { hessian: 'h', bogus: 1 }), /bogus/);
    // A unit square's boundary, for meshDomain; a level set, for discretizeLevelset.
    const boundary = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0]),
        dim: 3,
        cells: [{ type: 'line', data: new Int32Array([0, 1, 1, 2, 2, 3, 3, 0]), nodesPerCell: 2 }],
    };
    const ls = new Float64Array(n);
    for (let i = 0; i < n; ++i) ls[i] = sq.points[3 * i] - 0.5;
    const withLs = { ...sq, point_data: { ls }, point_data_components: { ls: 1 } };
    if (full) {
        const a = m.adapt(sq, { hsiz: 0.1 });
        assert.equal(a.report.status, 'success');
        assert.ok(a.report.numPointsOut > a.report.numPointsIn, 'adapt refines to hsiz');
        assert.ok(['mmg2d', 'mmgs'].includes(a.report.library), a.report.library);
        const d = m.meshDomain(boundary, { hsiz: 0.2 });
        assert.equal(d.numSubdomains, 1);
        assert.ok(d.mesh.cells.some((c) => c.type === 'triangle'), 'meshDomain makes triangles');
        const l = m.discretizeLevelset(withLs, { levelSet: 'ls' });
        assert.ok(l.mesh.regions.some((r) => r.name === 'interface'), 'the interface region');
        assert.throws(() => m.move(sq, { displacement: 'd' }), /ELAS/);
        assert.throws(() => m.adapt(sq, { hsiz: 0.1, bogus: 1 }), /bogus/);
    } else {
        for (const [op, args] of [['adapt', [sq, { hsiz: 0.1 }]], ['meshDomain', [boundary, { hsiz: 0.2 }]],
            ['discretizeLevelset', [withLs, { levelSet: 'ls' }]], ['move', [sq, { displacement: 'd' }]]])
            assert.throws(() => m[op](...args), /full: true/, op);
    }
});

step('the stays-out set is exactly what this artifact reports (roadmap 6.2.4)', () => {
    // One table per artifact: what each links, and what neither does. KaHIP
    // (the full artifact only), ADIOS2 (vtx), TecIO
    // (szplt, redistribution terms), the Kokkos backend and memory mapping
    // stay out of the lean pair; the full artifact adds OpenCASCADE, the codecs
    // KaHIP and Netgen.
    const expected = full
        ? { hasOcct: true, hasZstd: true, hasLz4: true, hasMeshopt: true, hasDraco: true, hasBzip2: true, hasKahip: true, hasNetgen: true, hasMmg: true }
        : { hasOcct: false, hasZstd: false, hasLz4: false, hasMeshopt: false, hasDraco: false, hasBzip2: false, hasKahip: false, hasNetgen: false, hasMmg: false };
    for (const [name, value] of Object.entries(expected))
        assert.equal(m[name](), value, name);
    assert.equal(m.hasCgnslib(), true);
    // Roadmap 3.1.8: MMG reaches the full artifact without ELAS (GPL-3.0).
    assert.equal(m.hasMmgElas(), false);
    // Roadmap 6.7: the full artifact links Netgen, so "auto" keeps the
    // surface's triangles; the lean one fits them with the native octree
    // backend and refuses "netgen", naming the full artifact.
    const ico = m.icosaSphere(1, 2);
    const tet = m.tetrahedralize(ico);
    const octree = m.tetrahedralize(ico, { backend: 'octree' });
    assert.equal(octree.backend, 'octree');
    assert.equal(octree.boundaryPreserved, false);
    assert.ok(octree.numTetrahedra > 0 && octree.hausdorffToSurface > 0, 'octree tetrahedra');
    const native = m.tetrahedralize(ico, { backend: 'native', strictBoundary: true });
    assert.equal(native.backend, 'native');
    assert.equal(native.boundaryPreserved, true);
    assert.equal(native.boundarySubdivided, false);
    assert.equal(native.numBoundaryTriangles, 320);
    assert.equal(native.numPoints - native.numNewPoints, ico.points.length / 3);
    if (full) {
        assert.equal(tet.backend, 'netgen');
        assert.equal(tet.boundaryPreserved, true);
        assert.equal(tet.hausdorffToSurface, 0);
        assert.equal(tet.numBoundaryTriangles, 320);
        assert.equal(tet.numPoints - tet.numNewPoints, ico.points.length / 3);
        assert.ok(tet.numTetrahedra > 0 && tet.minDihedralDeg > 0, 'netgen tetrahedra');
        const fine = m.tetrahedralize(ico, { backend: 'netgen', maxSize: 0.2 });
        assert.ok(fine.numTetrahedra > tet.numTetrahedra, 'maxSize refines');
    } else {
        assert.equal(tet.backend, 'octree');
        assert.ok(tet.warnings.some((w) => /MESHIOPLUSPLUS_WITH_NETGEN/.test(w)), 'fallback warned');
        assert.throws(() => m.tetrahedralize(ico, { backend: 'netgen' }), /full: true/);
    }
    assert.throws(() => m.tetrahedralize(ico, { grading: 2 }), /grading/);
    // TetGen and Gmsh are installed programs, which no WebAssembly build can run (roadmap 7.7.2).
    assert.throws(() => m.tetrahedralize(ico, { backend: 'tetgen' }), /no tetrahedral mesher named 'tetgen'/);
    assert.throws(() => m.tetrahedralize(ico, { bogus: 1 }), /bogus/);
    assert.ok(['seq', 'openmp'].includes(m.parallelBackend()));
    const { readers, writers } = m.availableFormats();
    for (const fmt of ['vtx', 'szplt'])
        assert.ok(!readers.includes(fmt) && !writers.includes(fmt), fmt);
    if (!full) {
        // The lean artifact names the full one rather than a CMake flag.
        m.FS.writeFile('/lean.step', 'ISO-10303-21;\nEND-ISO-10303-21;\n');
        assert.throws(() => m.readMesh('/lean.step'), /full: true/);
        assert.throws(() => m.fitCad(cubeSurface, { backend: 'occt' }), /full: true/);
        // Without OpenCASCADE, fitCad runs the kernel-free native backend.
        const native = m.fitCad(cubeSurface, { stepPath: '/lean_cube.step' });
        assert.equal(native.backend, 'native');
        assert.equal(native.valid, true);
        assert.equal(native.numPlane, 6);
        assert.ok(m.FS.readFile('/lean_cube.step', { encoding: 'utf8' }).includes('PLANE('));
    }
    // fitCad's refinement (v17.11.0) needs no OpenCASCADE: both artifacts.
    const plain = m.fitCad(cubeSurface, { backend: 'native' });
    assert.equal(plain.refined, false);
    assert.equal(plain.refinementKept, false);
    assert.equal(plain.numRefineSplits, 0);
    const refined = m.fitCad(cubeSurface, {
        backend: 'native',
        refineSegmentation: true,
        maxRefineIterations: 5,
        ransacSeed: 3,
        allowMerge: true,
        allowSplit: true,
    });
    assert.equal(refined.refined, true);
    assert.equal(refined.numPlane, 6);
    assert.ok(Math.abs(refined.explainedAreaFraction - 1) < 1e-12);
    assert.throws(() => m.fitCad(cubeSurface, { ransacSeed: 0.5 }), /2\^53/);
    // The Phase 3 options and report (v17.11.0): closed on every backend,
    // the deviation NaN unless measured, and an option out of range refused.
    assert.equal(plain.closed, true);
    assert.ok(Number.isNaN(plain.hausdorffMax));
    assert.equal(plain.numSnappedJunctions, 0);
    const general = m.fitCad(cubeSurface, {
        backend: 'native',
        freeformGeneral: true,
        freeformTolerance: 0,
        freeformSmoothing: 1e-10,
        maxFreeformPoles: 20,
        maxFreeformIterations: 5,
        maxFreeformSplits: 0,
        sewTolerance: 0,
        extendSurfaces: true,
        snapJunctions: true,
        faceDeviation: true,
    });
    assert.equal(general.closed, true);
    assert.equal(general.numFreeformGeneral, 0);
    assert.equal(plain.numConstrainedPrimitives, 0);
    assert.equal(plain.numConstraintGroups, 0);
    const constrained = m.fitCad(cubeSurface, { backend: 'native', constrainPrimitives: true });
    assert.equal(constrained.numFaces, 6);
    assert.equal(constrained.numDemoted, 0);
    assert.ok(constrained.numConstrainedPrimitives >= 0 && constrained.numConstrainedPrimitives <= 6);
    assert.equal(plain.validationReported, false);
    const validated = m.fitCad(cubeSurface, { backend: 'native', validationReport: true });
    assert.equal(validated.validationReported, true);
    assert.ok(validated.cadToMeshMax >= 0 && validated.cadToMeshMax <= 1e-9);
    assert.ok(validated.meshToCadMax >= validated.meshToCadP95);
    const scheduled = m.fitCad(cubeSurface, {
        backend: 'native', freeformFitSchedule: 'continuation', freeformObjective: 'sdm',
    });
    assert.equal(scheduled.numFaces, 6);
    assert.throws(() => m.fitCad(cubeSurface, { freeformObjective: 'nope' }), /freeformObjective/);
    const kinematic = m.fitCad(cubeSurface, { backend: 'native', kinematicSurfaces: true });
    assert.equal(kinematic.numExtrusion, 0);
    assert.equal(kinematic.numRevolution, 0);
    const coupled = m.fitCad(cubeSurface, { backend: 'native', freeformG1Solve: 'coupled' });
    assert.equal(coupled.numCoupledRegions, 0);
    assert.throws(() => m.fitCad(cubeSurface, { freeformG1Solve: 'nope' }), /freeformG1Solve/);
    assert.throws(() => m.fitCad(cubeSurface, { maxFreeformPoles: 3 }), /max_freeform_poles/);
    assert.throws(() => m.fitCad(cubeSurface, { sewTolerance: -1 }), /sew_tolerance/);
    if (m.hasOcct()) {
        const snapped = m.fitCad(cubeSurface, { snapJunctions: true, faceDeviation: true });
        assert.equal(snapped.closed, true);
        assert.ok(snapped.numSnappedJunctions > 0);
        assert.ok(Number.isFinite(snapped.hausdorffMax));
        assert.ok('fit_cad:face_hausdorff' in snapped.mesh.field_data);
    }
});

step('.h5 is MSC Nastran HDF5: another HDF5 file under that name is refused, not misread', () => {
    // A real MSC file would be a Git-LFS fixture (see the HDF5 section above), so
    // this proves the dispatch and the schema check: a VTKHDF file renamed .h5
    // reaches the Nastran reader, which names what it expected.
    m.writeMesh('/not-nastran.vtkhdf', m.readMesh('/tri.obj'), 'vtkhdf');
    m.FS.writeFile('/not-nastran.h5', m.FS.readFile('/not-nastran.vtkhdf'));
    assert.throws(() => m.readMesh('/not-nastran.h5'), /MSC Nastran HDF5/);
});

step('.vti round-trips a lattice through MEMFS', () => {
    // The point of the format, over the wrapper rather than through C++: a grid
    // written and read back is the same grid, geometry included.
    const g = m.grid([3, 3, 3], [-0.5, -0.5, -0.5], [0.25, 0.25, 0.25]);
    m.writeMesh('/lattice.vti', g);
    const back = m.readMesh('/lattice.vti');
    assert.equal(back.cells[0].type, 'hexahedron');
    assert.equal(back.cells[0].data.length, 27 * 8);
    assert.equal(back.points.length, g.points.length);
    for (let i = 0; i < g.points.length; ++i)
        assert.ok(Math.abs(back.points[i] - g.points[i]) < 1e-12);
    // A mesh that is not a lattice has no extent to write, and says so.
    assert.throws(() => m.writeMesh('/no.vti', cubeSurface));
});

step('.vts round-trips a lattice through MEMFS, no js_bindings.cpp code needed', () => {
    // No per-format special-casing exists for .vts (or .vti) in js_bindings.cpp
    // at all -- both reach WASM entirely through the generic registry maps,
    // which is the probe this step actually is.
    const g = m.grid([3, 3, 3], [-0.5, -0.5, -0.5], [0.25, 0.25, 0.25]);
    m.writeMesh('/lattice.vts', g);
    const back = m.readMesh('/lattice.vts');
    assert.equal(back.cells[0].type, 'hexahedron');
    assert.equal(back.cells[0].data.length, 27 * 8);
    for (let i = 0; i < g.points.length; ++i)
        assert.ok(Math.abs(back.points[i] - g.points[i]) < 1e-12);
    assert.throws(() => m.writeMesh('/no.vts', cubeSurface));
});

step('.vtr round-trips a lattice through MEMFS', () => {
    const g = m.grid([3, 3, 3], [-0.5, -0.5, -0.5], [0.25, 0.25, 0.25]);
    m.writeMesh('/lattice.vtr', g);
    const back = m.readMesh('/lattice.vtr');
    assert.equal(back.cells[0].type, 'hexahedron');
    assert.equal(back.cells[0].data.length, 27 * 8);
    for (let i = 0; i < g.points.length; ++i)
        assert.ok(Math.abs(back.points[i] - g.points[i]) < 1e-12);
    assert.throws(() => m.writeMesh('/no.vtr', cubeSurface));
});

step('.vtm writes an index plus one .vtu piece per cell block, and reads two blocks back as two meshes', () => {
    // The roadmap's own stated probe for tier B4's .vtm entry, and (like
    // openfoam below) a directory-writing format: MEMFS must hold the index
    // AND its sibling pieces directory for the read back to work at all.
    const twoBlocks = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 2, 0, 0, 3, 0, 0, 2, 1, 0]),
        dim: 3,
        cells: [
            { type: 'tetra', data: new Int32Array([0, 1, 2, 3]), nodesPerCell: 4 },
            { type: 'triangle', data: new Int32Array([4, 5, 6]), nodesPerCell: 3 },
        ],
        point_data: {},
        cell_data: {},
        field_data: {},
    };
    m.writeMesh('/blocks.vtm', twoBlocks);
    const back = m.readMesh('/blocks.vtm');
    assert.equal(back.points.length, 7 * 3);  // disjoint blocks, no point duplication
    assert.deepEqual(back.cells.map((c) => c.type).sort(), ['tetra', 'triangle']);
    assert.ok(Array.isArray(back.regions));
    assert.deepEqual(back.regions.map((r) => r.name).sort(), ['block_0', 'block_1']);
    assert.ok(back.regions.every((r) => r.kind === 'cell'));

    // Each piece is a standalone, independently readable .vtu.
    const piece0 = m.readMesh('/blocks/blocks_0.vtu');
    const piece1 = m.readMesh('/blocks/blocks_1.vtu');
    assert.deepEqual([piece0.cells[0].type, piece1.cells[0].type], ['tetra', 'triangle']);
});

step('.pcd LZF write options select binary_compressed', () => {
    const cloud = {points: new Float64Array([1, 2, 3, 4, 5, 6]), dim: 3, cells: []};
    m.writeMesh('/lzf.pcd', cloud, 'pcd', {codec: 'lzf'});
    const bytes = m.FS.readFile('/lzf.pcd');
    assert.ok(new TextDecoder().decode(bytes).includes('DATA binary_compressed\n'));
    assert.deepEqual(Array.from(m.readMesh('/lzf.pcd').points), Array.from(cloud.points));
    assert.throws(() => m.writeMesh('/bad-lzf.pcd', cloud, 'pcd', {codec: 'lzf', encoding: 'ascii'}));
    assert.throws(() => m.writeMesh('/bad-lzf.vtu', cloud, 'vtu', {codec: 'lzf'}));
});

step('parameterized glTF writes colour and preserves the written-paths contract', () => {
    const mesh = {points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0]), dim: 3,
        cells: [{type: 'triangle', data: new Int32Array([0, 1, 2]), nodesPerCell: 3}],
        point_data: {temperature: new Float64Array([0, 1, 2])}};
    const options = {colorBy: 'temperature', cmap: 'turbo', vmin: 0, vmax: 2, upAxis: 'x', scale: 0.001};
    const paths = m.writeGltf('/colored.gltf', mesh, options);
    assert.ok(paths.includes('/colored.gltf'));
    assert.ok(paths.includes('/colored.bin'));
    const json = JSON.parse(m.FS.readFile('/colored.gltf', {encoding: 'utf8'}));
    assert.ok(json.meshes[0].primitives[0].attributes.COLOR_0 !== undefined);
    assert.throws(() => m.writeGltf('/bad.gltf', mesh, {scale: -1}));
    assert.throws(() => m.writeGltf('/bad.gltf', mesh, {compression: 'draco'}), /compression/);
    if (m.hasMeshopt()) {
        m.writeGltf('/packed.glb', mesh, {...options, compression: 'meshopt'});
        assert.equal(m.meshesEqual(m.readMesh('/packed.glb'), m.readMesh('/colored.gltf'), 0, 0, false), true);
    } else {
        assert.throws(() => m.writeGltf('/packed.glb', mesh, {compression: 'meshopt'}), /MESHOPT/);
    }
    assert.throws(() => m.writeGltf('/bad.gltf', mesh, {upAxis: 'bad'}));
    assert.throws(() => m.writeGltf('/bad.gltf', mesh, {unknown: true}));
});

step('.pcd round-trips a point cloud through MEMFS and the format is picked by extension', () => {
    // Every value is exactly representable in float32, the precision the PCD
    // writer defaults to (PCL's typed loaders accept nothing else).
    const cloud = {
        points: new Float64Array([0.5, 1, -2, 3, 4, 5]),
        dim: 3,
        cells: [{ type: 'vertex', data: [0, 1], nodesPerCell: 1 }],
        point_data: { intensity: new Float64Array([0.25, 0.75]) },
    };
    m.writeMesh('/cloud.pcd', cloud);
    const back = m.readMesh('/cloud.pcd');
    assert.equal(back.cells.length, 1);
    assert.equal(back.cells[0].type, 'vertex');
    assert.deepEqual(Array.from(back.points), [0.5, 1, -2, 3, 4, 5]);
    assert.deepEqual(Array.from(back.point_data.intensity), [0.25, 0.75]);
    // ...and a hand-written ASCII file.
    m.FS.writeFile(
        '/hand.pcd',
        'VERSION 0.7\nFIELDS x y z\nSIZE 4 4 4\nTYPE F F F\nCOUNT 1 1 1\nWIDTH 2\n' +
            'HEIGHT 1\nPOINTS 2\nDATA ascii\n1 2 3\n4 5 6\n',
    );
    assert.deepEqual(Array.from(m.readMesh('/hand.pcd').points), [1, 2, 3, 4, 5, 6]);
    assert.throws(() => m.readMesh('/nonexistent.pcd'));
});

step('.xyz reads its column layouts and refuses chemistry XYZ by name', () => {
    m.FS.writeFile('/cloud.xyz', '# x y z\n1 2 3\n4 5 6\n');
    assert.deepEqual(Array.from(m.readMesh('/cloud.xyz').points), [1, 2, 3, 4, 5, 6]);
    m.FS.writeFile('/counted.pts', '2\n1 2 3\n4 5 6\n');
    assert.equal(m.readMesh('/counted.pts').cells[0].data.length, 2);
    m.FS.writeFile('/water.xyz', '3\nwater\nO 0 0 0\nH 0.7 0 0.7\nH -0.7 0 0.7\n');
    assert.throws(() => m.readMesh('/water.xyz'), /chemistry/);
    const cloud = {
        points: new Float64Array([0.5, 1, -2]),
        dim: 3,
        cells: [{ type: 'vertex', data: [0], nodesPerCell: 1 }],
    };
    m.writeMesh('/out.xyz', cloud);
    assert.deepEqual(Array.from(m.readMesh('/out.xyz').points), [0.5, 1, -2]);
});

step('.frd reads a CalculiX result file: node permutation, steps, tensors, and writes it back', () => {
    const pad = (v, w) => String(v).padStart(w, ' ');
    const e12 = (v) => v.toExponential(5).toUpperCase().replace(/E([+-])(\d)$/, 'E$10$2').padStart(12, ' ');
    const header = (ids) => '    1C\n    2C' + pad(ids.length, 30) + ' '.repeat(37) + '1\n';
    // one he20 (type 4), its 20 nodes on a line so the permutation is visible in the result
    const nodes = Array.from({ length: 20 }, (_, i) => [i, 0, 0]);
    const block = (idx, value, name, comps, rows) =>
        '    1PSTEP' + ' '.repeat(25) + '1           1           1          \n' +
        '  100CL ' + pad(100 + idx, 4) + value.toFixed(9).padStart(12, ' ') + pad(rows.length, 12) +
        ' '.repeat(20) + ' 0' + pad(idx, 5) + ' '.repeat(10) + ' 1\n' +
        ' -4  ' + name.padEnd(8, ' ') + pad(comps.length, 5) + pad(1, 5) + '\n' +
        comps.map((c, k) => ' -5  ' + c.padEnd(8, ' ') + pad(1, 5) + pad(1, 5) + pad(k + 1, 5) + pad(0, 5) + pad(0, 5) + '\n').join('') +
        rows.map(([n, v]) => ' -1' + pad(n, 10) + v.map(e12).join('') + '\n').join('') + ' -3\n';
    const ids = Array.from({ length: 20 }, (_, i) => i + 1);
    const wrap = (l) => [l.slice(0, 10), l.slice(10)].map((c) => ' -2' + c.map((v) => pad(v, 10)).join('') + '\n').join('');
    m.FS.writeFile(
        '/r.frd',
        header(ids) +
            nodes.map(([x, y, z], i) => ' -1' + pad(i + 1, 10) + e12(x) + e12(y) + e12(z) + '\n').join('') +
            ' -3\n    3C' + pad(1, 30) + ' '.repeat(37) + '1\n -1' + pad(1, 10) + pad(4, 5) + pad(0, 5) + pad(1, 5) + '\n' +
            wrap(ids) + ' -3\n' +
            block(1, 0.5, 'NDTEMP', ['T'], ids.map((n) => [n, [n]])) +
            block(2, 1.5, 'STRESS', ['SXX', 'SYY', 'SZZ', 'SXY', 'SYZ', 'SZX'], ids.map((n) => [n, [n, 0, 0, 0, 0, 0]])) +
            '  9999\n',
    );
    const first = m.readMesh('/r.frd');
    assert.deepEqual(first.cells.map((c) => c.type), ['hexahedron20']);
    // the four vertical mid-edge nodes (file 12..15) come after the top ring in meshio++ order
    assert.deepEqual(Array.from(first.cells[0].data), [...Array(12).keys(), 16, 17, 18, 19, 12, 13, 14, 15]);
    assert.equal(first.point_data.NDTEMP[19], 20);
    assert.equal(first.field_data['meshio:time'][0], 0.5);
    const last = m.readMeshSelective('/r.frd', { timeStep: -1 });
    assert.equal(last.field_data['meshio:time'][0], 1.5);
    assert.equal(last.point_data.STRESS.length, 20 * 6);
    assert.throws(() => m.readMeshSelective('/r.frd', { timeStep: 2 }), /out of range/);
    // The writer is the reader's inverse: the written file reads back the same step.
    m.writeMesh('/out.frd', first);
    const again = m.readMesh('/out.frd');
    assert.deepEqual(Array.from(again.cells[0].data), Array.from(first.cells[0].data));
    assert.equal(again.point_data.NDTEMP[19], 20);
    assert.equal(again.field_data['meshio:time'][0], 0.5);
    // The binary layout is an encoding option: float64 points, float32 results.
    m.writeMesh('/out_bin.frd', first, '', { encoding: 'binary' });
    const bin = m.FS.readFile('/out_bin.frd');
    assert.equal(Buffer.from(bin.slice(bin.length - 6)).toString('latin1'), ' 9999\n');
    const binary = m.readMesh('/out_bin.frd');
    assert.deepEqual(Array.from(binary.cells[0].data), Array.from(first.cells[0].data));
    assert.equal(binary.point_data.NDTEMP[19], 20);
    assert.equal(binary.field_data['meshio:time'][0], 0.5);
});

step('.k reads a keyword deck with parts, sets and an *INCLUDE, and writes one back', () => {
    const pad = (v, w) => String(v).padStart(w, ' ');
    const node = (id, x, y, z) => pad(id, 8) + pad(x, 16) + pad(y, 16) + pad(z, 16);
    m.FS.writeFile(
        '/nodes.k',
        '*NODE\n' +
            [[1, 0, 0, 0], [2, 1, 0, 0], [3, 1, 1, 0], [4, 0, 1, 0], [5, 0.5, 0.5, 1]]
                .map(([i, x, y, z]) => node(i, x.toFixed(1), y.toFixed(1), z.toFixed(1)))
                .join('\n') +
            '\n',
    );
    m.FS.writeFile(
        '/deck.k',
        '*KEYWORD\n*INCLUDE\nnodes.k\n*ELEMENT_SOLID\n' +
            // eid 1, pid 7: the element belongs to the part declared below.
            [1, 7, 1, 2, 3, 4, 5, 5, 5, 5].map((v) => pad(v, 8)).join('') +
            '\n*PART\nblock\n' +
            [7, 1, 1].map((v) => pad(v, 10)).join('') +
            '\n*SET_NODE_LIST_TITLE\nbase\n' +
            pad(3, 10) +
            '\n' +
            [1, 2, 3, 4].map((v) => pad(v, 10)).join('') +
            '\n*END\n',
    );
    const mesh = m.readMesh('/deck.k');
    // A hexahedron with n5..n8 repeated is a pyramid.
    assert.deepEqual(mesh.cells.map((c) => c.type), ['pyramid']);
    assert.equal(mesh.points.length, 15);
    const byName = Object.fromEntries(mesh.regions.map((r) => [r.name, r]));
    assert.equal(byName.block.kind, 'cell');
    assert.equal(byName.block.tag, 7);
    assert.equal(byName.block.dim, 3);
    assert.deepEqual(Array.from(byName.block.entries), [0]);
    assert.equal(byName.base.kind, 'point');
    assert.deepEqual(Array.from(byName.base.entries), [0, 1, 2, 3]);
    m.writeMesh('/out.k', mesh);
    const back = m.readMesh('/out.k');
    assert.deepEqual(back.cells.map((c) => c.type), ['pyramid']);
    assert.deepEqual(back.regions.map((r) => r.name).sort(), ['base', 'block']);
    // A deck with no nodes for its elements is refused, not half-read.
    m.FS.writeFile('/bad.k', '*ELEMENT_SHELL\n' + [1, 1, 1, 2, 3, 4].map((v) => pad(v, 8)).join('') + '\n');
    assert.throws(() => m.readMesh('/bad.k'), /undefined node/);
});

step('openfoam writes a polyMesh DIRECTORY into MEMFS and reads it back', () => {
    // The only writer that creates a directory rather than a file, so it is
    // the only one whose MEMFS behaviour is not covered by every other step.
    const hex = {
        points: new Float64Array([
            0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0,
            0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1,
        ]),
        dim: 3,
        cells: [{ type: 'hexahedron', data: new Int32Array([0, 1, 2, 3, 4, 5, 6, 7]), nodesPerCell: 8 }],
    };
    const written = m.writeMesh('/of/case.foam', hex, 'openfoam');
    for (const f of ['points', 'faces', 'owner', 'neighbour', 'boundary'])
        assert.ok(m.FS.readFile(`/of/constant/polyMesh/${f}`).length > 0, `missing ${f}`);
    // Plus the empty `case.foam` marker file itself (the ParaView-reader
    // convention this format's own writer follows).
    assert.deepEqual(
        written,
        [
            '/of/case.foam',
            ...['points', 'faces', 'owner', 'neighbour', 'boundary'].map(
                (f) => `/of/constant/polyMesh/${f}`,
            ),
        ].sort(),
    );

    const back = m.readMesh('/of/case.foam', 'openfoam');
    assert.equal(back.points.length, 24);
    assert.ok(back.cells.some((c) => c.type === 'hexahedron'));
});

step('elmer writes a mesh DIRECTORY into MEMFS and reads it back with no format', () => {
    // An Elmer mesh is a directory with no extension: the write names the
    // format, the read finds it by sniffing the directory's mesh.header.
    const tets = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1]),
        dim: 3,
        cells: [
            { type: 'tetra', data: new Int32Array([0, 1, 2, 3, 1, 2, 3, 4]), nodesPerCell: 4 },
            { type: 'triangle', data: new Int32Array([1, 2, 3]), nodesPerCell: 3 },
        ],
    };
    const written = m.writeMesh('/elmer_mesh', tets, 'elmer');
    assert.deepEqual(
        written,
        ['boundary', 'elements', 'header', 'names', 'nodes'].map((f) => `/elmer_mesh/mesh.${f}`),
    );
    // The shared face has both tets as parents.
    assert.match(new TextDecoder().decode(m.FS.readFile('/elmer_mesh/mesh.boundary')), /^1 1 1 2 303 /);
    const back = m.readMesh('/elmer_mesh');
    assert.deepEqual(back.cells.map((c) => c.type), ['tetra', 'triangle']);
    assert.deepEqual(back.regions.map((r) => r.name).sort(), ['body_1', 'boundary_1']);
});

step('patran, femap and mfem round-trip a quadratic tetrahedron', () => {
    // Corners, then the mid-edge nodes of 0-1, 1-2, 2-0, 0-3, 1-3, 2-3.
    const tet10 = {
        points: new Float64Array([
            0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0.5, 0, 0, 0.5, 0.5, 0, 0, 0.5, 0, 0, 0, 0.5, 0.5, 0,
            0.5, 0, 0.5, 0.5,
        ]),
        dim: 3,
        cells: [{ type: 'tetra10', data: new Int32Array([0, 1, 2, 3, 4, 5, 6, 7, 8, 9]), nodesPerCell: 10 }],
    };
    for (const [path, fmt] of [['/tet.pat', 'patran'], ['/tet.neu', 'femap'], ['/tet.mesh', 'mfem']]) {
        m.writeMesh(path, tet10, fmt);
        // No format given: .pat and .neu are these formats' own extensions, and
        // `.mesh` goes to mfem because the file's first line names an MFEM mesh.
        const back = m.readMesh(path);
        assert.deepEqual(back.cells.map((c) => c.type), ['tetra10'], fmt);
        assert.equal(back.points.length, 30, fmt);
    }
});

step('z88 is found by its file name; libmesh, abaqus_fil and radioss read by extension', () => {
    const tet10 = {
        points: new Float64Array([
            0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0.5, 0, 0, 0.5, 0.5, 0, 0, 0.5, 0, 0, 0, 0.5, 0.5, 0,
            0.5, 0, 0.5, 0.5,
        ]),
        dim: 3,
        cells: [{ type: 'tetra10', data: new Int32Array([0, 1, 2, 3, 4, 5, 6, 7, 8, 9]), nodesPerCell: 10 }],
    };
    m.FS.mkdir('/z88');
    m.writeMesh('/z88/z88i1.txt', tet10, 'z88');
    // No format: `z88i1.txt` is Z88's fixed name, although `.txt` is xyz's.
    const z88 = m.readMesh('/z88/z88i1.txt');
    assert.deepEqual(z88.cells.map((c) => c.type), ['tetra10']);
    const xda =
        'libMesh-0.7.0+\n1\t #\n4\t #\nn/a\t #\nn/a\t #\nn/a\t #\nn/a\t #\n1\t #\n8 0 1 2 3\n' +
        '0 0 0\n1 0 0\n0 1 0\n0 0 1\n';
    m.FS.writeFile('/one_tet.xda', xda);
    assert.deepEqual(m.readMesh('/one_tet.xda').cells.map((c) => c.type), ['tetra']);
    // And written back (v16.11.0), ASCII and XDR.
    for (const ext of ['xda', 'xdr']) {
        m.writeMesh(`/tet10.${ext}`, tet10, 'libmesh');
        assert.deepEqual(m.readMesh(`/tet10.${ext}`).cells.map((c) => c.type), ['tetra10'], ext);
    }
    const i = (v) => `I${String(String(v).length).padStart(2, ' ')}${v}`;
    const d = (v) => `D${v < 0 ? '-' : ' '}${Math.abs(v).toExponential(15).replace('e', 'D').replace(/D([+-])(\d)$/, 'D$10$2')}`;
    const rec = (...items) => `*${i(items.length + 1)}${items.join('')}`;
    let fil = rec(i(1900), i(1), 'AC3D4    ', i(1), i(2), i(3), i(4));
    [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]].forEach((p, k) => {
        fil += rec(i(1901), i(k + 1), d(p[0]), d(p[1]), d(p[2]));
    });
    fil += rec(i(2000), d(1), d(1), d(0), d(0), i(1), i(1), i(1), i(0), d(0), d(0), d(1));
    fil += rec(i(1911), i(1), 'A        ') + rec(i(101), i(4), d(0.5), d(0), d(0)) + rec(i(2001));
    m.FS.writeFile('/job.fil', fil.match(/.{1,80}/g).join('\n') + '\n');
    const res = m.readMesh('/job.fil');
    assert.deepEqual(res.cells.map((c) => c.type), ['tetra']);
    assert.ok('U' in res.point_data);
    const pad = (v, w) => String(v).padStart(w, ' ');
    let rad = '#RADIOSS STARTER\n/BEGIN\nrun\n' + pad(2019, 10) + pad(0, 10) + '\n\n\n/NODE\n';
    [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]].forEach((p, k) => {
        rad += pad(k + 1, 10) + p.map((x) => pad(x.toFixed(1), 20)).join('') + '\n';
    });
    rad += '/PART/1\ntet\n' + pad(1, 10) + pad(1, 10) + pad(0, 10) + '\n/TETRA4/1\n';
    rad += [1, 1, 2, 3, 4].map((v) => pad(v, 10)).join('') + '\n/END\n';
    m.FS.writeFile('/deck_0000.rad', rad);
    const deck = m.readMesh('/deck_0000.rad');
    assert.deepEqual(deck.cells.map((c) => c.type), ['tetra']);
    assert.ok(deck.regions.some((r) => r.name === 'tet'));
    // And written back (v16.17.0), the part with it.
    m.writeMesh('/back_0000.rad', deck);
    const back = m.readMesh('/back_0000.rad');
    assert.deepEqual(back.cells.map((c) => c.type), ['tetra']);
    assert.ok(back.regions.some((r) => r.name === 'tet'));
});

step('d3plot is found by its file name, its states across the family; .op2 by extension', () => {
    // Little-endian 4-byte words, as the gtests build them.
    const words = (list) => {
        const buf = new DataView(new ArrayBuffer(4 * list.length));
        list.forEach(([kind, v], k) => (kind === 'f' ? buf.setFloat32(4 * k, v, true) : buf.setInt32(4 * k, v, true)));
        return new Uint8Array(buf.buffer);
    };
    const control = [];
    for (let i = 0; i < 64; ++i) {
        const v = { 11: 1, 15: 4, 16: 4, 17: 6, 20: 1, 31: 1, 32: 1, 33: 7, 36: -10001, 43: 1000, 44: 1000, 51: 1 }[i] ?? 0;
        control.push(i < 10 ? ['i', 0x20202020] : i === 14 ? ['f', 971] : ['i', v]);
    }
    const xyz = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]];
    const state = (k) => [
        ['f', k * 1e-3],
        ...xyz.flatMap((c) => [['f', c[0]], ['f', c[1]], ['f', c[2] + 0.1 * k]]),
        ...[0, 1, 2, 3, 4, 5].map((c) => ['f', 10 * k + c]),
        ['f', 0.5 * k],
        ['f', k === 0 ? 1 : 0],
    ];
    const geometry = [...xyz.flatMap((c) => c.map((x) => ['f', x])), ['i', 1], ['i', 2], ['i', 3], ['i', 4], ['i', 1], ['f', -999999]];
    m.FS.mkdir('/crash');
    m.FS.writeFile('/crash/d3plot', words([...control, ...geometry, ...state(0)]));
    m.FS.writeFile('/crash/d3plot01', words([...state(1), ['f', -999999]]));
    // No format: `d3plot` is LS-DYNA's fixed name.
    assert.deepEqual(m.readMesh('/crash/d3plot').cells.map((c) => c.type), ['quad']);
    const last = m.readMeshSelective('/crash/d3plot', { format: 'lsdyna_d3plot', timeStep: -1 });
    assert.ok('displacement' in last.point_data && 'lsdyna:alive' in last.cell_data);
    // An OP2 with only a header and an empty result table reads no mesh, and
    // says why: .op2 reaches the Nastran OP2 reader.
    const block = (bytes) => {
        const out = new Uint8Array(bytes.length + 8);
        const dv = new DataView(out.buffer);
        dv.setInt32(0, bytes.length, true);
        out.set(bytes, 4);
        dv.setInt32(4 + bytes.length, bytes.length, true);
        return out;
    };
    const w = (v) => words([['i', v]]);
    const text = (s) => new TextEncoder().encode(s);
    const parts = [block(w(3)), block(words([['i', 9], ['i', 24], ['i', 26]])), block(w(7)),
        block(text('NASTRAN FORT TAPE ID CODE - ')), block(w(2)), block(text('NX2019.2')), block(w(-1)), block(w(0))];
    const op2 = new Uint8Array(parts.reduce((n, p) => n + p.length, 0));
    parts.reduce((at, p) => (op2.set(p, at), at + p.length), 0);
    m.FS.writeFile('/results.op2', op2);
    assert.throws(() => m.readMesh('/results.op2'), /Nastran OP2: the file has no GEOM1 GRID records/);
});

step('a binary Tecplot .plt reads through the tecplot reader (v16.10.0)', () => {
    // #!TDV112, little-endian: one FE triangle zone of X, Y (doubles).
    const bytes = [];
    const dv = (n, set) => {
        const b = new DataView(new ArrayBuffer(n));
        set(b);
        bytes.push(new Uint8Array(b.buffer));
    };
    const i32 = (v) => dv(4, (b) => b.setInt32(0, v, true));
    const f32 = (v) => dv(4, (b) => b.setFloat32(0, v, true));
    const f64 = (v) => dv(8, (b) => b.setFloat64(0, v, true));
    const str = (s) => {
        for (const c of s) i32(c.charCodeAt(0));
        i32(0);
    };
    bytes.push(new TextEncoder().encode('#!TDV112'));
    i32(1); // byte order
    i32(0); // full file
    str('smoke');
    i32(2);
    str('X');
    str('Y');
    f32(299.0); // zone record
    str('tri');
    i32(-1); // parent zone
    i32(-1); // static strand
    f64(0.0); // solution time
    i32(-1);
    i32(2); // FETRIANGLE
    i32(0); // nodal variables
    i32(0); // raw face neighbours
    i32(0); // misc face neighbours
    i32(3); // nodes
    i32(1); // elements
    i32(0), i32(0), i32(0);
    i32(0); // no auxiliary data
    f32(357.0); // end of header
    f32(299.0); // zone data
    i32(2), i32(2); // double X, Y
    i32(0); // no passive variables
    i32(0); // no variable sharing
    i32(-1); // no connectivity sharing
    [0, 1, 0, 1].forEach(f64); // min/max pairs
    [0, 1, 0, 0, 0, 1].forEach(f64); // X then Y
    [0, 1, 2].forEach(i32); // zero-based connectivity
    const plt = new Uint8Array(bytes.reduce((n, b) => n + b.length, 0));
    bytes.reduce((at, b) => (plt.set(b, at), at + b.length), 0);
    m.FS.writeFile('/field.plt', plt);
    const mesh = m.readMesh('/field.plt');
    assert.deepEqual(mesh.cells.map((c) => c.type), ['triangle']);
    assert.equal(mesh.points.length, 3 * mesh.dim);
});

step('a Marc deck named .dat reads as Marc, a Tecplot .dat as Tecplot; .t19 is Marc\'s post file', () => {
    const pad = (v, w) => String(v).padStart(w, ' ');
    let deck = 'title               smoke\nend\nconnectivity\n' + pad(1, 5) + '\n';
    deck += [1, 134, 1, 2, 3, 4].map((v) => pad(v, 5)).join('') + '\ncoordinates\n' + pad(3, 5) + pad(4, 5) + '\n';
    [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]].forEach((p, k) => {
        deck += pad(k + 1, 5) + p.map((x) => pad(x.toFixed(1), 10)).join('') + '\n';
    });
    deck += 'define              element             set                 all\n' + pad(1, 5) + '\nend option\n';
    m.FS.writeFile('/marc_deck.dat', deck);
    const marc = m.readMesh('/marc_deck.dat');
    assert.deepEqual(marc.cells.map((c) => c.type), ['tetra']);
    assert.ok(marc.regions.some((r) => r.name === 'all'));
    // Written back by name (v16.17.0): a .dat alone is Tecplot's.
    m.writeMesh('/marc_back.dat', marc, 'marc');
    const back = m.readMesh('/marc_back.dat');
    assert.deepEqual(back.cells.map((c) => c.type), ['tetra']);
    assert.ok(back.regions.some((r) => r.name === 'all'));
    const tri = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0]),
        dim: 3,
        cells: [{ type: 'triangle', data: new Int32Array([0, 1, 2]), nodesPerCell: 3 }],
    };
    m.writeMesh('/tecplot_file.dat', tri, 'tecplot');
    assert.deepEqual(m.readMesh('/tecplot_file.dat').cells.map((c) => c.type), ['triangle']);
    const i13 = (...v) => v.map((x) => pad(x, 13)).join('');
    const e13 = (x) => (x === 0 ? ' 0.000000E+00' : ` 0.${String(Math.round(x * 1e5)).padStart(6, '0')}E+01`);
    const block = (n, name, lines) => [`=beg=${n} (${name})`, ...lines, '=end='].join('\n') + '\n';
    let post = block(50100, 'Analysis Title', ['          smoke']);
    post += block(50200, 'Analysis Verification Data', [
        i13(0, 4, 1, 3, 1, 0), i13(1, 0, 3, 4, 0, 0), i13(0, 12, 0, 0, 0, 0), i13(0, 0, 0, 0, 0, 0), i13(0, 0, 0, 0, 0, 0),
    ]);
    post += block(50700, 'Element Connectivities', [i13(1, 134, 4, 1, 2, 3), i13(4)]);
    const xyz = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]];
    post += block(50800, 'Nodal Coordinates', xyz.map((p, k) => pad(k + 1, 13) + p.map(e13).join('')));
    post += '****\n' + block(51701, 'Integer Increment Verification Data', [i13(0, 1, 0, 2, 1, 0), i13(0, 0, 0, 0, 0, 0)]);
    post += block(51801, 'Real Increment Verification Data', [i13(1), e13(0.5)]);
    post += block(52401, 'Nodal Results', [
        i13(1, 3), 'Displacement'.padEnd(48, ' '), i13(1, 0, 0, 3, 0, 0), i13(-1, 0, 0, 0, 0, 0),
        [1, 0, 0, 0, 0, 0].map(e13).join(''), [0, 0, 0, 0, 0, 0].map(e13).join(''),
    ]);
    post += '----\n++++\n';
    m.FS.writeFile('/job.t19', post);
    const res = m.readMesh('/job.t19');
    assert.deepEqual(res.cells.map((c) => c.type), ['tetra']);
    assert.ok('Displacement' in res.point_data);
});

step('febio writes a spec-4.0 .feb and reads its surface back as a side region', () => {
    const tet = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1]),
        dim: 3,
        cells: [
            { type: 'tetra', data: new Int32Array([0, 1, 2, 3]), nodesPerCell: 4 },
            { type: 'triangle', data: new Int32Array([0, 2, 1]), nodesPerCell: 3 },
        ],
    };
    m.writeMesh('/model.feb', tet, 'febio');
    const text = new TextDecoder().decode(m.FS.readFile('/model.feb'));
    assert.match(text, /<febio_spec version="4.0">/);
    assert.match(text, /<Surface name="Surface2">/);
    const back = m.readMesh('/model.feb');
    assert.deepEqual(back.cells.map((c) => c.type), ['tetra']);
    const kinds = Object.fromEntries(back.regions.map((r) => [r.name, r.kind]));
    assert.equal(kinds.Surface2, 'side');
});

step('openfoam reports and reads two time-directory fields (roadmap §1 tier B2)', () => {
    // Plain text, like Tecplot/Gmsh -- a genuine two-step fixture, not a
    // wiring-only probe. Reuses the /of/case.foam single-hex polyMesh the
    // previous step wrote.
    m.FS.mkdir('/of/0');
    m.FS.writeFile(
        '/of/0/p',
        'FoamFile\n{\n format ascii;\n class volScalarField;\n object p;\n}\n' +
            'internalField   uniform 1;\n',
    );
    m.FS.mkdir('/of/1');
    m.FS.writeFile(
        '/of/1/p',
        'FoamFile\n{\n format ascii;\n class volScalarField;\n object p;\n}\n' +
            'internalField   uniform 2;\n',
    );

    const meta = m.readMetadata('/of/case.foam', 'openfoam');
    assert.equal(meta.format, 'openfoam');
    assert.equal(meta.fellBackToFullRead, true);
    assert.deepEqual(Array.from(meta.timeValues), [0, 1]);

    const hexBlock = (mesh) => mesh.cells.findIndex((c) => c.type === 'hexahedron');
    const first = m.readMeshSelective('/of/case.foam', { format: 'openfoam', timeStep: 0 });
    assert.equal(first.cell_data.p[hexBlock(first)][0], 1);
    const second = m.readMeshSelective('/of/case.foam', { format: 'openfoam', timeStep: 1 });
    assert.equal(second.cell_data.p[hexBlock(second)][0], 2);
});

// --- Side channel (info): format metadata a generic Mesh cannot represent
// (roadmap §1 "WASM parity"). readMeshSelective(path, {info: true}) attaches
// it as mesh.info; writeMesh(path, mesh, format, {info}) (or a matching
// mesh.info with no explicit options.info) writes it back.
step('info: unsupported for a format silently has no effect, not an error', () => {
    const withInfo = m.readMeshSelective('/of/case.foam', { format: 'openfoam', info: true });
    assert.ok('info' in withInfo, 'openfoam has a side channel');
    m.writeMesh('/plain.vtu', tet);
    const noInfo = m.readMeshSelective('/plain.vtu', { info: true });
    assert.equal(noInfo.info, undefined, 'vtu has no side channel');
});

step('info: writing it for a format with no Info-bearing writer throws naming it', () => {
    assert.throws(
        () => m.writeMesh('/x.vtu', tet, '', { info: { format: 'vtu' } }),
        /'vtu' has no side-channel 'info' writer/,
    );
});

step('info: openfoam patch names/types round-trip through a hand-written case', () => {
    // A cube with two boundary patches, written by hand (the same fixture
    // shape tests/python/test_openfoam.py's own patch-round-trip test uses),
    // so the read side has real cell_tags/patch types to report -- an
    // untagged write (as above) only ever produces a single defaultFaces.
    const hdr = (cls, obj) =>
        `FoamFile\n{\n format ascii;\n class ${cls};\n object ${obj};\n}\n`;
    m.FS.mkdir('/of2');
    m.FS.mkdir('/of2/constant');
    m.FS.mkdir('/of2/constant/polyMesh');
    m.FS.writeFile(
        '/of2/constant/polyMesh/points',
        hdr('vectorField', 'points') +
            '8\n(\n(0 0 0)\n(1 0 0)\n(1 1 0)\n(0 1 0)\n(0 0 1)\n(1 0 1)\n(1 1 1)\n(0 1 1)\n)\n',
    );
    m.FS.writeFile(
        '/of2/constant/polyMesh/faces',
        hdr('faceList', 'faces') +
            '6\n(\n4(0 3 2 1)\n4(4 5 6 7)\n4(0 1 5 4)\n4(2 3 7 6)\n4(1 2 6 5)\n4(0 4 7 3)\n)\n',
    );
    m.FS.writeFile('/of2/constant/polyMesh/owner', hdr('labelList', 'owner') + '6\n(\n0\n0\n0\n0\n0\n0\n)\n');
    m.FS.writeFile(
        '/of2/constant/polyMesh/boundary',
        hdr('polyBoundaryMesh', 'boundary') +
            '2\n(\nlower { type wall; nFaces 1; startFace 0; }\n' +
            'rest { type symmetry; nFaces 5; startFace 1; }\n)\n',
    );

    const mesh = m.readMeshSelective('/of2/case.foam', { format: 'openfoam', info: true });
    assert.equal(mesh.info.format, 'openfoam');
    const byName = Object.fromEntries(mesh.info.patches.map((p) => [p.names[0], p.type]));
    assert.deepEqual(byName, { lower: 'wall', rest: 'symmetry' });

    m.writeMesh('/of2out/case.foam', mesh, 'openfoam', { info: mesh.info });
    const back = m.readMeshSelective('/of2out/case.foam', { format: 'openfoam', info: true });
    const namesBack = new Set(back.info.patches.flatMap((p) => p.names));
    assert.deepEqual(namesBack, new Set(['lower', 'rest']));
    const typesBack = new Set(back.info.patches.map((p) => p.type));
    assert.deepEqual(typesBack, new Set(['wall', 'symmetry']));
});

step('info: mdpa entity names and property sets round-trip together', () => {
    const withInfo = {
        ...tet,
        propertySets: [
            { id: 1, values: [{ key: 'YOUNG_MODULUS', values: [2.1e11], text: '', isTable: false }] },
        ],
    };
    m.writeMesh('/pi.mdpa', withInfo, 'mdpa', {
        info: { format: 'mdpa', entityNames: [{ name: 'SmallDisplacementElement3D4N', isCondition: false }] },
    });
    const back = m.readMeshSelective('/pi.mdpa', { format: 'mdpa', info: true });
    assert.equal(back.info.format, 'mdpa');
    assert.deepEqual(back.info.entityNames, [
        { name: 'SmallDisplacementElement3D4N', isCondition: false },
    ]);
    assert.equal(back.propertySets.length, 1);
    assert.equal(back.propertySets[0].id, 1);
    assert.equal(back.propertySets[0].values[0].key, 'YOUNG_MODULUS');
    assert.equal(back.propertySets[0].values[0].values[0], 2.1e11);
});

step('info: an MFEM NURBS mesh keeps and writes back its patches', () => {
    const w = '0.70710678118654757';
    m.FS.writeFile('/annulus.mesh', [
        'MFEM NURBS mesh v1.0', 'dimension', '2', 'elements', '1', '5 3 0 1 2 3',
        'boundary', '0', 'edges', '4', '0 0 1', '0 3 2', '1 0 3', '1 1 2',
        'vertices', '4', 'knotvectors', '2', '2 3 0 0 0 1 1 1', '1 2 0 0 1 1',
        'weights', '1', '1', '1', '1', w, w,
        'FiniteElementSpace', 'FiniteElementCollection: NURBS2', 'VDim: 2', 'Ordering: 1',
        '1 0', '0 1', '0 2', '2 0', '1 1', '2 2', '',
    ].join('\n'));
    const mesh = m.readMeshSelective('/annulus.mesh', { format: 'mfem', info: true });
    assert.equal(mesh.info.format, 'mfem');
    assert.equal(mesh.info.patches.length, 1);
    const p = mesh.info.patches[0];
    assert.deepEqual(Array.from(p.degrees), [2, 1]);
    assert.deepEqual(Array.from(p.knots[1]), [0, 0, 1, 1]);
    assert.equal(p.spaceDim, 2);
    assert.deepEqual(Array.from(p.controlPoints.slice(0, 4)), [1, 0, 1, 1]);
    assert.equal(p.weights[1], Math.SQRT1_2);
    assert.equal(Number(mesh.info.topology.numVertices), 4);
    assert.deepEqual(Array.from(mesh.info.cellPatch, Number), [0]);
    m.writeMesh('/annulus_out.mesh', mesh, 'mfem', { info: mesh.info });
    assert.ok(new TextDecoder().decode(m.FS.readFile('/annulus_out.mesh')).startsWith('MFEM NURBS mesh v1.0'));
    const back = m.readMeshSelective('/annulus_out.mesh', { format: 'mfem', info: true });
    assert.deepEqual(Array.from(back.info.patches[0].controlPoints), Array.from(p.controlPoints));
    assert.deepEqual(Array.from(back.info.patches[0].weights), Array.from(p.weights));
});

step('igaRefine, igaSample, igaEvaluate: a NURBS model refined exactly and written back', () => {
    const mesh = m.readMeshSelective('/annulus.mesh', { format: 'mfem', info: true });
    const fine = m.igaRefine(mesh.info, { subdivisions: 3, elevate: 1 });
    assert.equal(fine.info.format, 'mfem');
    assert.deepEqual(Array.from(fine.info.patches[0].degrees), [3, 2]);
    m.writeMesh('/annulus_fine.mesh', fine.mesh, 'mfem', { info: fine.info });
    assert.ok(new TextDecoder().decode(m.FS.readFile('/annulus_fine.mesh')).startsWith('MFEM NURBS mesh v1.0'));
    const uv = [0.3, 0.7, 0.9, 0.2];
    const a = m.igaEvaluate(mesh.info, 0, uv, { derivatives: 1 });
    const c2 = m.igaEvaluate(mesh.info, 0, uv, { derivatives: 2 });
    assert.equal(c2.secondDerivatives.length, (uv.length / 2) * 2 * 2 * c2.spaceDim);
    assert.equal(a.secondDerivatives, undefined);
    const b = m.igaEvaluate(fine.info, 0, uv);
    assert.equal(a.spaceDim, 2);
    for (let i = 0; i < 4; i++) assert.ok(Math.abs(a.points[i] - b.points[i]) < 1e-13);
    assert.equal(a.derivatives.length, 2 * 2 * 2);
    assert.equal(a.normals, undefined);
    assert.equal(a.inside, undefined);
    assert.throws(() => m.igaEvaluate(mesh.info, 0, [2.0, 0.5]), /knot range/);
    assert.throws(() => m.igaRefine(mesh.info, { subdivisions: [2, 3] }), /every direction alike/);
    assert.throws(() => m.igaRefine({ format: 'gmsh' }), /not a NURBS model/);
    const s = m.igaSample(mesh.info);
    assert.equal(s.info.format, 'mfem');
    assert.equal(s.mesh.cells[0].type, 'quad9');
    // The closest point: the annulus is a surface in 2-D here.
    const cp = m.igaClosestPoint(mesh.info, 0, [3, 0, 0, 1.5]);
    assert.equal(cp.paramDim, 2);
    assert.ok(Math.abs(cp.points[0] - 2) < 1e-12 && Math.abs(cp.distances[0] - 1) < 1e-12);
    assert.throws(() => m.igaClosestPoint(mesh.info, 4, [3, 0]), /patch/);
    // Knot removal undoes the refinement's insertions: two knots per direction.
    const red = m.igaRemoveKnots(fine.info, { direction: 0 });
    assert.equal(red.report.numRemoved, 2);
    assert.deepEqual(Array.from(red.report.removed), [1, 1]);
    assert.ok(Math.abs(red.report.knots[0] - 1 / 3) < 1e-15);
    assert.equal(red.info.format, 'mfem');
    assert.throws(() => m.igaRemoveKnots(fine.info, { knots: [0.5] }), /knot/);
    assert.throws(() => m.igaRemoveKnots(fine.info, { direction: 4 }), /direction/);
    // Bezier extraction: the annulus has unequal degrees (refused); a
    // bi-quadratic square is one Bezier cell of nine points.
    assert.throws(() => m.igaBezierExtract(mesh.info, 0), /unequal degrees/);
    m.FS.writeFile('/square.mesh', [
        'MFEM NURBS mesh v1.0', 'dimension', '2', 'elements', '1', '5 3 0 1 2 3', 'boundary', '0',
        'edges', '4', '0 0 1', '0 3 2', '1 0 3', '1 1 2', 'vertices', '4', 'knotvectors', '2',
        '2 3 0 0 0 1 1 1', '2 3 0 0 0 1 1 1', 'weights', ...new Array(9).fill('1'),
        'FiniteElementSpace', 'FiniteElementCollection: NURBS2', 'VDim: 2', 'Ordering: 1',
        '0 0', '1 0', '1 1', '0 1', '0.5 0', '0.5 1', '0 0.5', '1 0.5', '0.5 0.5',
    ].join('\n') + '\n');
    const square = m.readMeshSelective('/square.mesh', { format: 'mfem', info: true });
    const bez = m.igaBezierExtract(square.info);
    assert.equal(bez.cells[0].type, 'VTK_BEZIER_QUADRILATERAL');
    assert.ok(bez.points.length > 0);
    assert.throws(() => m.igaBezierExtract(square.info, 1), /out of range/);
});

step('meshCadSurface: a trimmed CAD JSON face triangulated and reported', () => {
    m.FS.writeFile('/triangle.cad.json', JSON.stringify({
        breps: [{
            brep_id: 1,
            faces: [{
                brep_id: 2,
                surface: {
                    is_trimmed: true, degrees: [1, 1], knot_vectors: [[0, 2], [0, 2]],
                    control_points: [[1, [0, 0, 0, 1]], [2, [2, 0, 0, 1]], [3, [0, 2, 0, 1]], [4, [2, 2, 0, 1]]],
                },
                boundary_loops: [{
                    loop_type: 'outer',
                    trimming_curves: [[[0, 0], [1.5, 0]], [[1.5, 0], [0, 1.5]], [[0, 1.5], [0, 0]]].map(([a, b], i) => ({
                        trim_index: i, curve_direction: true,
                        parameter_curve: {
                            degree: 1, knot_vector: [0, 0, 1, 1], active_range: [0, 1],
                            control_points: [[[a[0], a[1], 0, 1]], [[b[0], b[1], 0, 1]]],
                        },
                    })),
                }],
            }],
            edges: [],
        }],
    }));
    const read = m.readMeshSelective('/triangle.cad.json', { info: true });
    const r = m.meshCadSurface(read.info, { targetSize: 0.1 });
    assert.equal(r.numFaces, 1);
    assert.equal(r.numFailed, 0);
    assert.ok(r.numTriangles > 100);
    assert.equal(r.numPoints, r.mesh.points.length / 3);
    assert.ok(r.minAngleDeg > 10);
    assert.equal(r.faces[0].status, 'ok');
    assert.deepEqual(r.warnings, []);
    assert.equal(r.mesh.cells[0].type, 'triangle');
    assert.throws(() => m.meshCadSurface(read.info, { targetSize: 0 }), /target_size/);
    assert.throws(() => m.meshCadSurface(read.info, { targetSize: 0.1, bogus: 1 }), /bogus/);
    // Roadmap 6.10.1: projected back onto its face, the mesh does not move.
    const back = m.projectToCad(r.mesh, read.info);
    assert.equal(back.numProjected, r.numPoints);
    assert.ok(back.maxMove < 1e-12);
    assert.ok(back.numOnCurves >= 0 && back.numOnCurves <= back.numOnEdges);
    assert.deepEqual(back.outsideTrim, []);
    assert.throws(() => m.projectToCad(read, read.info), /cad:face/);
    assert.throws(() => m.projectToCad(r.mesh, read.info, { bogus: 1 }), /bogus/);
    // Roadmap 6.9: layers grown from the triangle are wedges.
    const bl = m.boundaryLayer(r.mesh, { firstHeight: 0.01, numLayers: 2 });
    assert.ok(bl.numWedges > 0 && bl.minScaledJacobian > 0);
    assert.throws(() => m.boundaryLayer(r.mesh, { numLayers: 2 }), /firstHeight/);
    assert.equal(bl.numFewerLayers, 0);
    assert.ok(bl.numFrontCrossings >= 0);
    // Roadmap 6.9.1: a layers collapse, smoothed normals, no front test.
    const bl2 = m.boundaryLayer(r.mesh, {
        firstHeight: 0.01, numLayers: 2, collapse: 'layers', normalSmoothIterations: 2,
        frontCheck: false,
    });
    assert.ok(bl2.numWedges > 0);
    assert.equal(bl2.numFrontCrossings, 0);
    assert.throws(() => m.boundaryLayer(r.mesh, { firstHeight: 0.01, collapse: 'rows' }),
        /collapse/);
    assert.throws(
        () => m.boundaryLayer(r.mesh, { firstHeight: 0.01, normalSmoothIterations: 5000 }),
        /normal_smooth_iterations/);
    // v17.15.0: refined to 25 degrees and smoothed; the two 45-degree corners
    // are reported, every angle counted.
    const q = m.meshCadSurface(read.info, {
        targetSize: 0.1, minAngle: 25, smoothIterations: 2, smoothMethod: 'odt',
    });
    assert.ok(q.minAngleDeg >= 25 - 1e-9);
    assert.ok(q.numSmoothed > 0);
    assert.equal(q.angleHistogram.length, 18);
    assert.equal(q.angleHistogram.reduce((a, b) => a + b, 0), 3 * q.numTriangles);
    assert.equal(q.faces[0].corners.length, 2);
    for (const c of q.faces[0].corners) {
        assert.equal(c.pole, false);
        assert.ok(Math.abs(c.angleDeg - 45) < 1e-9);
    }
    assert.ok(Math.abs(q.faces[0].minInputAngleDeg - 45) < 1e-9);
    assert.throws(() => m.meshCadSurface(read.info, { targetSize: 0.1, smoothMethod: 'none' }),
                  /smoothMethod/);
    assert.throws(() => m.meshCadSurface(read.info, { targetSize: 0.1, minAngle: 60 }),
                  /min_angle/);
    // v17.16.0: curved triangles, their nodes on the geometry.
    for (const [order, type] of [[2, 'triangle6'], [3, 'triangle10']]) {
        const c = m.meshCadSurface(read.info, { targetSize: 0.1, order });
        assert.equal(c.numTriangles, r.numTriangles);
        assert.ok(c.numPoints > r.numPoints);
        assert.equal(c.numCurvedStraightened, 0);
        assert.ok(c.mesh.cells.some((b) => b.type === type));
    }
    assert.equal(r.numCurvedStraightened, 0);
    assert.throws(() => m.meshCadSurface(read.info, { targetSize: 0.1, order: 4 }), /order/);
    // v17.18.0: a size field and pole rings are accepted; a flat face with no
    // other face has no curvature nor gap to size by, so the mesh is the same.
    const z = m.meshCadSurface(read.info, {
        targetSize: 0.1, curvatureDeviation: 0.01, cellsAcrossGaps: 2, grading: 1.3, poleRings: 2,
    });
    assert.equal(z.numFailed, 0);
    assert.equal(z.numTriangles, r.numTriangles);
    assert.throws(() => m.meshCadSurface(read.info, { targetSize: 0.1, grading: 0.5 }), /grading/);
    assert.throws(() => m.meshCadSurface(read.info, { targetSize: 0.1, poleRings: 9 }), /pole_rings/);
    // v17.19.0: a size given to face 0 refines it.
    const g = m.meshCadSurface(read.info, { targetSize: 0.1, faceSizes: { 0: 0.025 } });
    assert.equal(g.numFailed, 0);
    assert.ok(g.numTriangles > 4 * r.numTriangles);
    assert.deepEqual(g.virtualEdges, []);
    assert.ok(Array.isArray(g.faces[0].limitedByEdges));
    assert.throws(() => m.meshCadSurface(read.info, { targetSize: 0.1, faceSizes: { 7: 0.025 } }),
                  /face_sizes/);
    // v17.20.0: a planar face is never flattened, and nothing is a sliver.
    const x = m.meshCadSurface(read.info, {
        targetSize: 0.1, reparamConditionNumber: 4, modelTolerances: true, virtualFaces: true,
    });
    assert.equal(x.numFailed, 0);
    assert.equal(x.numTriangles, r.numTriangles);
    assert.deepEqual(x.reparametrised, []);
    assert.deepEqual(x.mergedFaces, []);
    assert.deepEqual(x.toleranceUses, []);
    assert.deepEqual(x.loppedCorners, []);
    // Corner lopping at 20 degrees: the two 45-degree corners, under the
    // straight-segment bound.
    const l = m.meshCadSurface(read.info, { targetSize: 0.1, minAngle: 20, lopCorners: true });
    assert.equal(l.loppedCorners.length, 2);
    for (const c of l.loppedCorners) {
        assert.ok(Math.abs(c.angleDeg - 45) < 1e-9);
        assert.ok(c.statedBoundDeg > 20.7 && c.guaranteed && c.reason === '');
    }
    assert.throws(() => m.meshCadSurface(read.info, { targetSize: 0.1, reparamConditionNumber: 0.5 }),
                  /reparam_condition_number/);
    // A metric error without a metric background is refused (roadmap 6.10.2).
    assert.throws(() => m.meshCadSurface(read.info, { targetSize: 0.1, metricError: 1 }),
                  /metric_background/);
    // Quads (roadmap 6.8) and untangling (6.6.3).
    const quads = m.meshCadSurface(read.info, { targetSize: 0.1, minAngle: 25, quads: 'dominant' });
    assert.ok(quads.numQuads > 0 && quads.minQuadScaledJacobian > 0);
    assert.equal(quads.minMetricAngle, 0);
    assert.throws(() => m.meshCadSurface(read.info, { targetSize: 0.1, quads: 'hex' }), /quads/);
    const greedy = m.meshCadSurface(read.info,
                               { targetSize: 0.1, minAngle: 25, quads: 'dominant', quadPairs: 'greedy' });
    assert.ok(greedy.numQuads > 0 && greedy.numLeftoverTriangles >= quads.numLeftoverTriangles);
    assert.throws(() => m.meshCadSurface(read.info, { targetSize: 0.1, quads: 'dominant', quadPairs: 'best' }),
                  /quadPairs/);
    assert.throws(() => m.meshCadSurface(read.info, { targetSize: 0.1, untangle: true }), /untangle/);
    assert.equal(m.meshCadSurface(read.info, { targetSize: 0.1, order: 2, untangle: true }).numUntangled, 0);
});

step('info: the mdpa blocks a mesh cannot hold round-trip through info', () => {
    m.FS.writeFile('/side.mdpa', [
        'Begin ModelPartData', '    SOLVER_TYPE static', 'End ModelPartData',
        'Begin Table 1 TIME VALUE', '    0.0 1.0', '    2.0 3.0', 'End Table',
        'Begin Nodes', '1 0 0 0', '2 1 0 0', '3 0 1 0', '4 0 0 1', 'End Nodes',
        'Begin Elements Element3D4N', '1 0 1 2 3 4', 'End Elements',
        'Begin Geometries Triangle3D3', '7 2 3 4', 'End Geometries',
        'Begin SubModelPart Part', '    Begin SubModelPart Inner',
        '        Begin SubModelPartGeometries', '            7', '        End SubModelPartGeometries',
        '        Begin SubModelPartConstraints', '            1', '        End SubModelPartConstraints',
        '    End SubModelPart', 'End SubModelPart',
        'Begin Mesh 5', '    Begin MeshNodes', '        4', '    End MeshNodes', 'End Mesh',
        'Begin Constraints LinearMasterSlaveConstraint',
        '    1 1 DISPLACEMENT_X 2 DISPLACEMENT_X 1.0 0.0', 'End Constraints', '',
    ].join('\n'));
    const r = m.readMeshSelective('/side.mdpa', { format: 'mdpa', info: true });
    assert.equal(r.info.modelPartData[0].text, 'static');
    assert.equal(r.info.tables[0].key, '1 TIME VALUE');
    assert.deepEqual(Array.from(r.info.geometries[0].conn), [1, 2, 3]);
    assert.deepEqual(r.info.geometries[0].ids, [7]);
    assert.equal(r.info.subModelParts[0].name, 'Part/Inner');
    assert.deepEqual(r.info.subModelParts[0].geometryIds, [7]);
    assert.deepEqual(r.info.subModelParts[0].constraintIds, [1]);
    assert.deepEqual(r.info.meshBlocks[0].nodes, [3]);
    assert.equal(r.info.rawBlocks[0].end, 'End Constraints');
    m.writeMesh('/side_out.mdpa', r, 'mdpa', { info: r.info });
    const back = m.readMeshSelective('/side_out.mdpa', { format: 'mdpa', info: true });
    assert.deepEqual(back.info.rawBlocks, r.info.rawBlocks);
    assert.equal(back.info.geometries[0].name, 'Triangle3D3');
    assert.deepEqual(back.info.subModelParts, r.info.subModelParts);
    // Info dictionaries made by older callers need not have the new fields.
    const legacyInfo = structuredClone(r.info);
    delete legacyInfo.subModelParts[0].geometryIds;
    delete legacyInfo.subModelParts[0].constraintIds;
    m.writeMesh('/side_legacy.mdpa', r, 'mdpa', { info: legacyInfo });
    const legacy = m.readMeshSelective('/side_legacy.mdpa', { format: 'mdpa', info: true });
    assert.deepEqual(legacy.info.subModelParts, []);
});

step('gmsh 4.0: ASCII and both binary producer count widths', () => {
    // No host-sized long: a wasm32 reader must also read a 64-bit producer.
    for (const width of [0, 4, 8]) {
        const parts = [];
        const text = (s) => parts.push(new TextEncoder().encode(s));
        const put = (values, kind) => {
            if (width === 0) {
                text(values.join(' ') + '\n');
                return;
            }
            const size = kind === 'double' ? 8 : kind === 'count' ? width : 4;
            const bytes = new Uint8Array(size * values.length);
            const view = new DataView(bytes.buffer);
            values.forEach((v, i) => {
                if (kind === 'double') view.setFloat64(i * size, v, true);
                else if (kind === 'count' && width === 8) view.setBigUint64(i * size, BigInt(v), true);
                else view.setInt32(i * size, v, true);
            });
            parts.push(bytes);
        };
        text(`$MeshFormat\n4.0 ${width === 0 ? 0 : 1} 8\n`);
        if (width !== 0) { put([1], 'int'); text('\n'); }
        text('$EndMeshFormat\n$PhysicalNames\n1\n2 7 "plate"\n$EndPhysicalNames\n$Entities\n');
        put([1, 0, 1, 0], 'count');
        put([5], 'int');
        put([0, 0, 0, 0, 0, 0], 'double'); // 4.0 point bbox also has six doubles
        put([0], 'count');
        put([22], 'int');
        put([0, 0, 0, 1, 1, 0], 'double');
        put([1], 'count');
        put([7], 'int');
        put([0], 'count');
        text('\n$EndEntities\n$Nodes\n');
        put([1, 3], 'count');
        put([22, 2, 0], 'int');
        put([3], 'count');
        for (const [tag, xyz] of [[30, [1, 0, 0]], [10, [0, 0, 0]], [20, [0, 1, 0]]]) {
            put([tag], 'int'); put(xyz, 'double');
        }
        text('\n$EndNodes\n$Elements\n');
        put([1, 1], 'count');
        put([22, 2, 2], 'int');
        put([1], 'count');
        put([90, 10, 30, 20], 'int');
        text('\n$EndElements\n');
        const data = new Uint8Array(parts.reduce((n, p) => n + p.length, 0));
        let offset = 0;
        for (const part of parts) { data.set(part, offset); offset += part.length; }
        m.FS.writeFile('/gmsh40.msh', data);
        const mesh = m.readMesh('/gmsh40.msh', 'gmsh');
        assert.equal(mesh.points.length, 9);
        assert.equal(mesh.cells[0].type, 'triangle');
        assert.deepEqual(Array.from(mesh.cells[0].data), [1, 0, 2]);
        assert.equal(mesh.point_data['gmsh:dim_tags'], undefined);
        assert.deepEqual(Array.from(mesh.cell_data['gmsh:physical'][0], Number), [7]);
        assert.equal(mesh.regions[0].name, 'plate');
        assert.deepEqual(Array.from(mesh.regions[0].entries), [0]);
        m.writeMesh('/gmsh40.vtu', mesh, 'vtu');
        assert.deepEqual(Array.from(m.readMesh('/gmsh40.vtu', 'vtu').cells[0].data), [1, 0, 2]);
    }
});

step('info: gmsh periodic sparse tags and duplicate pairs round trip', () => {
    // A sparse-tag periodic file needs an info-bearing read, not a silent loss.
    const periodic = `$MeshFormat
4.0 0 8
$EndMeshFormat
$Nodes
1 3
22 2 0 3
30 1 0 0
10 0 0 0
20 0 1 0
$EndNodes
$Elements
1 1
22 2 2 1
90 10 30 20
$EndElements
$Periodic
1
1 12 33
3
30 10
20 10
30 10
$EndPeriodic
`;
    m.FS.writeFile('/periodic.msh', periodic);
    assert.throws(() => m.readMesh('/periodic.msh', 'gmsh'), /Periodic.*requires/);
    const pm = m.readMeshSelective('/periodic.msh', { format: 'gmsh', info: true });
    assert.deepEqual(pm.info.periodic[0].entity, [1, 12, 33]);
    assert.deepEqual(pm.info.periodic[0].affine, []);
    assert.deepEqual(Array.from(pm.info.periodic[0].nodePairs, Number), [0, 1, 2, 1, 0, 1]);
    for (const format of ['gmsh', 'gmsh22']) {
        m.writeMesh('/periodic_out.msh', pm, format);
        const back = m.readMeshSelective('/periodic_out.msh', { format: 'gmsh', info: true });
        assert.deepEqual(back.info.periodic, pm.info.periodic);
    }
    const invalid = structuredClone(pm.info);
    invalid.periodic[0].nodePairs = [99, 0];
    assert.throws(() => m.writeMesh('/periodic_invalid.msh', pm, 'gmsh', { info: invalid }), /point index/);
});

step('info: gmsh bounding entities survive a real $Entities round trip', () => {
    // A real gmsh 4.1 file: two tagged curves and a tagged surface.
    const msh = [
        '$MeshFormat', '4.1 0 8', '$EndMeshFormat',
        '$PhysicalNames', '2', '1 8 "bottom"', '2 7 "plate"', '$EndPhysicalNames',
        '$Entities', '4 2 1 0',
        '1 0 0 0 0', '2 1 0 0 0', '3 1 1 0 0', '4 0 1 0 0',
        '1 0 0 0 1 0 0 1 8 2 1 -2',
        '2 1 0 0 1 1 0 0 2 2 -3',
        '1 0 0 0 1 1 0 1 7 2 1 2',
        '$EndEntities',
        '$Nodes', '3 4 1 4',
        '0 1 0 1', '1', '0 0 0',
        '0 2 0 1', '2', '1 0 0',
        '2 1 0 2', '3', '4', '1 1 0', '0 1 0',
        '$EndNodes',
        '$Elements', '3 4 1 5',
        '1 1 1 1', '1 1 2',
        '1 2 1 1', '2 2 3',
        '2 1 2 2', '4 1 2 3', '5 1 3 4',
        '$EndElements', '',
    ].join('\n');
    m.FS.writeFile('/gi.msh', msh);

    const mesh = m.readMeshSelective('/gi.msh', { format: 'gmsh', info: true });
    assert.equal(mesh.info.format, 'gmsh');
    assert.equal(mesh.info.boundingEntities.length, mesh.cells.length);
    assert.ok(mesh.info.boundingEntities.some((block) => block.length > 0));

    m.writeMesh('/gi-rt.msh', mesh, 'gmsh', { info: mesh.info });
    const backMesh = m.readMeshSelective('/gi-rt.msh', { format: 'gmsh', info: true });
    assert.deepEqual(backMesh.regions.map((r) => r.name).sort(), ['bottom', 'plate']);
    assert.ok(backMesh.info.boundingEntities.some((block) => block.length > 0));
});

step('info: ansysinp and unv point/cell sets round-trip (shared shape)', () => {
    const info = {
        pointSets: { MYNODES: [0, 1] },
        cellSets: { MYCELLS: [[0]] },
    };
    for (const [format, ext] of [['ansysinp', 'cdb'], ['unv', 'unv']]) {
        const path = `/pcs.${ext}`;
        m.writeMesh(path, tet, format, { info: { format, ...info } });
        const back = m.readMeshSelective(path, { format, info: true });
        assert.equal(back.info.format, format);
        assert.deepEqual(Array.from(back.info.pointSets.MYNODES), info.pointSets.MYNODES);
        assert.equal(back.info.cellSets.MYCELLS.length, 1);
        assert.deepEqual(Array.from(back.info.cellSets.MYCELLS[0]), info.cellSets.MYCELLS[0]);
    }
});

step('.cdb: degenerate SOLID185 wedge, components as regions, a Workbench node format', () => {
    const deck = 'ET,1,SOLID185\n' +
        'NBLOCK,6,SOLID\n(1i7,2i9,6e21.13)\n' +
        '      1        0        0  0.0000000000000E+00  0.0000000000000E+00  0.0000000000000E+00\n' +
        '      2        0        0  1.0000000000000E+00  0.0000000000000E+00  0.0000000000000E+00\n' +
        '      3        0        0  0.0000000000000E+00  1.0000000000000E+00  0.0000000000000E+00\n' +
        '      4        0        0  0.0000000000000E+00  0.0000000000000E+00  1.0000000000000E+00\n' +
        '      5        0        0  1.0000000000000E+00  0.0000000000000E+00  1.0000000000000E+00\n' +
        '      6        0        0  0.0000000000000E+00  1.0000000000000E+00  1.0000000000000E+00\n' +
        'N,R5.3,LOC,       -1,\n' +
        'EBLOCK,19,SOLID\n(19i9)\n' +
        '        1        1        1        1        0        0        0        0        8' +
        '        0        1        1        2        3        3        4        5        6        6\n' +
        '       -1\n' +
        'CMBLOCK,BASE,NODE,       2  ! the bottom face\n(8i10)\n         1        -3\n' +
        'FINISH\n';
    m.FS.writeFile('/deck.cdb', deck);
    const mesh = m.readMesh('/deck.cdb');
    assert.equal(mesh.cells.length, 1);
    assert.equal(mesh.cells[0].type, 'wedge');
    const base = mesh.regions.find((r) => r.name === 'BASE');
    assert.ok(base, 'expected the BASE component as a region');
    assert.deepEqual(Array.from(base.entries), [0, 1, 2]);
    m.writeMesh('/back.cdb', mesh);
    const text = new TextDecoder().decode(m.FS.readFile('/back.cdb'));
    assert.ok(text.includes('ET,1,185') && text.includes('CMBLOCK,BASE,NODE'));
});

step('.fem: HyperMesh components are regions and optimization cards are skipped', () => {
    const deck = 'BEGIN BULK\n' +
        'GRID    1               0.0     0.0     0.0\n' +
        'GRID    2               1.0     0.0     0.0\n' +
        'GRID    3               0.0     1.0     0.0\n' +
        'CTRIA3  7       1       1       2       3\n' +
        'DESVAR  1       T1      0.1     0.01    1.0\n' +
        '$HMMOVE        4\n' +
        '$              7\n' +
        '$HMNAME COMP                   4"shell"\n' +
        'ENDDATA\n';
    m.FS.writeFile('/deck.fem', deck);
    const mesh = m.readMesh('/deck.fem');
    assert.equal(mesh.cells[0].type, 'triangle');
    assert.equal(mesh.regions.length, 1);
    assert.equal(mesh.regions[0].name, 'shell');
    assert.equal(mesh.regions[0].tag, 4);
    assert.deepEqual(Array.from(mesh.regions[0].entries), [0]);
});

step('.mphtxt/.mphbin: COMSOL selections are regions, text and binary alike', () => {
    const grouped = {
        ...tet,
        regions: [{ name: 'Solid 1', kind: 'cell', dim: 3, tag: -1, entries: Int32Array.from([0]) }],
    };
    for (const path of ['/c.mphtxt', '/c.mphbin']) {
        m.writeMesh(path, grouped);
        const back = m.readMesh(path);
        assert.equal(back.regions.length, 1, path);
        assert.equal(back.regions[0].name, 'Solid 1', path);
        assert.deepEqual(Array.from(back.regions[0].entries), [0], path);
    }
});

step('.mail: Code_Aster groups are regions and a HEXA20 keeps its node order', () => {
    const grouped = {
        ...tet,
        regions: [
            { name: 'FIXED', kind: 'point', dim: -1, tag: -1, entries: Int32Array.from([0, 1]) },
            { name: 'SOLID', kind: 'cell', dim: 3, tag: -1, entries: Int32Array.from([0]) },
        ],
    };
    m.writeMesh('/g.mail', grouped, 'code_aster');
    const back = m.readMesh('/g.mail');
    const byName = Object.fromEntries(back.regions.map((r) => [`${r.name}:${r.kind}`, r]));
    assert.deepEqual(Array.from(byName['FIXED:point'].entries), [0, 1]);
    assert.deepEqual(Array.from(byName['SOLID:cell'].entries), [0]);
    // Code_Aster lists a HEXA20's vertical mid-edges before its top ring.
    let coor = 'COOR_3D\n';
    const corners = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]];
    const edges = [[0, 1], [1, 2], [2, 3], [3, 0], [0, 4], [1, 5], [2, 6], [3, 7], [4, 5], [5, 6], [6, 7], [7, 4]];
    const nodes = corners.concat(edges.map(([a, b]) => corners[a].map((v, i) => (v + corners[b][i]) / 2)));
    nodes.forEach((p, i) => (coor += ` N${i + 1} ${p.join(' ')}\n`));
    const names = nodes.map((_, i) => `N${i + 1}`);
    const text = coor + 'FINSF\nHEXA20\n M1 ' + names.slice(0, 8).join(' ') + '\n  ' +
        names.slice(8).join(' ') + '\nFINSF\nFIN\n';
    m.FS.writeFile('/h.mail', text);
    const hex = m.readMesh('/h.mail');
    assert.equal(hex.cells[0].type, 'hexahedron20');
    // meshio++ slot 12 is the top-ring mid-edge 4-5, Code_Aster's node 17.
    assert.equal(hex.cells[0].data[12], 16);
});

step('.unv/.uff: groups are regions, results are steps (no info needed)', () => {
    const grouped = {
        ...tet,
        regions: [
            { name: 'fixed', kind: 'point', dim: -1, tag: 5, entries: Int32Array.from([0, 1]) },
            { name: 'solid', kind: 'cell', dim: 3, tag: 9, entries: Int32Array.from([0]) },
        ],
    };
    m.writeMesh('/g.unv', grouped, 'unv');
    const back = m.readMesh('/g.unv');
    const byName = Object.fromEntries(back.regions.map((r) => [`${r.name}:${r.kind}`, r]));
    assert.deepEqual(Array.from(byName['fixed:point'].entries), [0, 1]);
    assert.equal(byName['solid:cell'].tag, 9);

    // Two transient steps of one temperature (dataset 2414, analysis type 4).
    const head = (s, t) =>
        `    -1\n  2414\n${String(s).padStart(10)}\nT\n         1\nNONE\nNONE\nNONE\nNONE\nNONE\n` +
        '         1         4         1         5         2         1\n' +
        `         0         0         0         0         0         0${String(s).padStart(10)}         0\n` +
        '         0         0\n' +
        `${t.toExponential(5).toUpperCase().padStart(13)}  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00\n` +
        '  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00\n';
    const nodes = '    -1\n  2411\n         1         1         1        11\n   0.0   0.0   0.0\n    -1\n';
    const text =
        nodes + head(1, 0.5) + '         1\n  1.00000E+00\n    -1\n' + head(2, 1.5) + '         1\n  2.00000E+00\n    -1\n';
    m.FS.writeFile('/t.uff', text);
    const last = m.readMeshSelective('/t.uff', { timeStep: -1 });
    assert.equal(last.point_data.T[0], 2);
    assert.equal(last.field_data['meshio:time'][0], 1.5);
});

step('info: med meshName/description round-trip', () => {
    m.writeMesh('/mi.med', tet, 'med', { info: { format: 'med', meshName: 'MyMesh', description: 'hi' } });
    const back = m.readMeshSelective('/mi.med', { format: 'med', info: true });
    assert.equal(back.info.format, 'med');
    assert.equal(back.info.meshName, 'MyMesh');
    assert.equal(back.info.description, 'hi');
});

step('gmsh22 and gmsh (4.1) both round-trip a region-only, block-aligned mesh', () => {
    const tagged = {
        ...tet,
        regions: [{ name: 'solid', kind: 'cell', dim: 3, tag: 7, entries: Int32Array.from([0]) }],
    };
    m.writeMesh('/regions22.msh', tagged, 'gmsh22');
    const back22 = m.readMesh('/regions22.msh', 'gmsh');
    assert.equal(back22.regions.length, 1);
    assert.equal(back22.regions[0].name, 'solid');
    assert.deepEqual(Array.from(back22.regions[0].entries), [0]);

    // 4.1 records membership in $Entities, which describes the *geometry* --
    // so it can only be written for a mesh that says which entity each node
    // belongs to (gmsh:dim_tags). This mesh came from another format and has
    // none of its own, but `tet` is a single cell, so the region covers its
    // WHOLE (only) block: $Entities is synthesized from the region instead
    // (roadmap §1 tier B3, v11.5.0), and it round-trips here too. A region
    // covering only PART of a block cannot be represented this way -- see
    // the write-side note in doc/formats/gmsh.md#named-regions.
    m.writeMesh('/regions41.msh', tagged, 'gmsh');
    const back41 = m.readMesh('/regions41.msh', 'gmsh');
    assert.equal(back41.regions.length, 1);
    assert.equal(back41.regions[0].name, 'solid');
});

step('gmsh 4.1 $Entities: physical groups read, and survive a 4.1 round-trip', () => {
    // A real gmsh 4.1 file: $Entities carries the physical tags, so it is the
    // only thing standing between a mesher's own output and this build. It
    // used to throw outright, which made every 4.1 file unreadable here.
    // The unit square as two triangles; surface 1 -> tag 7 "plate", curve 1 ->
    // tag 8 "bottom", curve 2 deliberately untagged.
    const msh = [
        '$MeshFormat', '4.1 0 8', '$EndMeshFormat',
        '$PhysicalNames', '2', '1 8 "bottom"', '2 7 "plate"', '$EndPhysicalNames',
        '$Entities', '4 2 1 0',
        '1 0 0 0 0', '2 1 0 0 0', '3 1 1 0 0', '4 0 1 0 0',
        '1 0 0 0 1 0 0 1 8 2 1 -2',
        '2 1 0 0 1 1 0 0 2 2 -3',
        '1 0 0 0 1 1 0 1 7 2 1 2',
        '$EndEntities',
        '$Nodes', '3 4 1 4',
        '0 1 0 1', '1', '0 0 0',
        '0 2 0 1', '2', '1 0 0',
        '2 1 0 2', '3', '4', '1 1 0', '0 1 0',
        '$EndNodes',
        '$Elements', '3 4 1 5',
        '1 1 1 1', '1 1 2',
        '1 2 1 1', '2 2 3',
        '2 1 2 2', '4 1 2 3', '5 1 3 4',
        '$EndElements', '',
    ].join('\n');
    m.FS.writeFile('/entities.msh', msh);

    const mesh = m.readMesh('/entities.msh', 'gmsh');
    assert.equal(mesh.points.length / 3, 4);
    assert.deepEqual(mesh.cells.map((c) => c.type), ['line', 'line', 'triangle']);
    const names = mesh.regions.map((r) => r.name).sort();
    assert.deepEqual(names, ['bottom', 'plate']);
    const plate = mesh.regions.find((r) => r.name === 'plate');
    assert.equal(plate.dim, 2);
    assert.equal(plate.tag, 7);
    // Global block-major cell indices: the two lines are 0 and 1, so the
    // surface's two triangles are 2 and 3.
    assert.deepEqual(Array.from(plate.entries), [2, 3]);

    // And back out as 4.1: the entity structure rides along, so membership
    // survives -- which before $Entities was written only gmsh22 could do.
    m.writeMesh('/entities-rt.msh', mesh, 'gmsh');
    const back = m.readMesh('/entities-rt.msh', 'gmsh');
    assert.deepEqual(back.regions.map((r) => r.name).sort(), ['bottom', 'plate']);
    const plateBack = back.regions.find((r) => r.name === 'plate');
    assert.equal(plateBack.dim, 2);
    assert.equal(plateBack.tag, 7);
    assert.deepEqual(Array.from(plateBack.entries), [2, 3]);
});

step('gmsh 4.1 with physical groups converts straight to MED (no Python fallback)', () => {
    // The exact downstream repro (CAD-Preview's Gmsh -> MED bridge): a real
    // MSH 4.1 file with $PhysicalNames, one cell block per *entity* (so two
    // "line" blocks here -- MED's own same-type restriction, which the
    // gmsh:physical throw used to make unreachable together), converted
    // straight through this build with no Python anywhere to fall back to.
    const msh = [
        '$MeshFormat', '4.1 0 8', '$EndMeshFormat',
        '$PhysicalNames', '2', '1 8 "bottom"', '2 7 "plate"', '$EndPhysicalNames',
        '$Entities', '4 2 1 0',
        '1 0 0 0 0', '2 1 0 0 0', '3 1 1 0 0', '4 0 1 0 0',
        '1 0 0 0 1 0 0 1 8 2 1 -2',
        '2 1 0 0 1 1 0 0 2 2 -3',
        '1 0 0 0 1 1 0 1 7 2 1 2',
        '$EndEntities',
        '$Nodes', '3 4 1 4',
        '0 1 0 1', '1', '0 0 0',
        '0 2 0 1', '2', '1 0 0',
        '2 1 0 2', '3', '4', '1 1 0', '0 1 0',
        '$EndNodes',
        '$Elements', '3 4 1 5',
        '1 1 1 1', '1 1 2',
        '1 2 1 1', '2 2 3',
        '2 1 2 2', '4 1 2 3', '5 1 3 4',
        '$EndElements', '',
    ].join('\n');
    m.FS.writeFile('/plate.msh', msh);

    // No throw: this used to be "MED: gmsh physical groups handled by
    // Python fallback", fatal with no Python anywhere in this build.
    m.convert('/plate.msh', '/plate.med');
    assert.ok(m.FS.stat('/plate.med').size > 0, '/plate.med is empty');

    const back = m.readMesh('/plate.med', 'med');
    // Both "line" entities consolidated into ONE MED section rather than
    // throwing "MED files cannot have two sections of the same cell type" --
    // i.e. exactly two blocks survive (line, triangle), not three.
    assert.deepEqual(back.cells.map((c) => c.type).sort(), ['line', 'triangle']);
    const names = back.regions.map((r) => r.name).sort();
    assert.deepEqual(names, ['bottom', 'plate']);
});

step('MED consolidates same-type blocks instead of rejecting them', () => {
    // Isolates gap 2 from gap 1: two "triangle" blocks with no gmsh
    // involvement at all, which used to throw
    // "MED files cannot have two sections of the same cell type." up front.
    const mesh = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 2, 0, 0]),
        dim: 3,
        cells: [
            { type: 'triangle', data: new Int32Array([0, 1, 2]), nodesPerCell: 3 },
            { type: 'triangle', data: new Int32Array([0, 2, 3, 1, 4, 2]), nodesPerCell: 3 },
        ],
    };
    m.writeMesh('/two-tri.med', mesh, 'med');
    const back = m.readMesh('/two-tri.med', 'med');
    assert.equal(back.cells.length, 1);
    assert.equal(back.cells[0].type, 'triangle');
    assert.equal(back.cells[0].data.length, 9);  // 3 triangles total, consolidated
});

step('CGNS round-trips a surface-only (triangle) mesh', () => {
    // Gap 3's exact repro: the pre-v9.8.0 writer only ever emitted the
    // FIRST "tetra" block, so a triangle-only mesh wrote a file with empty
    // ElementRange/ElementConnectivity groups -- readable by nothing,
    // including this build's own reader.
    m.writeMesh('/tri.cgns', tri2, 'cgns');
    assert.ok(m.FS.stat('/tri.cgns').size > 0, '/tri.cgns is empty');
    const back = m.readMesh('/tri.cgns', 'cgns');
    assert.equal(back.cells.length, 1);
    assert.equal(back.cells[0].type, 'triangle');
    assert.deepEqual(Array.from(back.cells[0].data), [0, 1, 2, 0, 2, 3]);
});

step('cgns reports its time steps via a native metadata path (roadmap §1 tier B1)', () => {
    // read_cgns_metadata (v11.3.0) is a native path over Zone_t's own
    // dimension triple and BaseIterativeData_t/TimeValues, never a full read
    // -- fellBackToFullRead must be false. A genuinely transient fixture
    // needs raw HDF5 group/attribute writes this JS layer has no library for
    // (BaseIterativeData_t/ZoneIterativeData_t/FlowSolutionPointers), and a
    // committed .cgns binary fixture would be Git-LFS (see the exodus/med
    // steps above for the same reasoning), so -- exactly like those steps --
    // this proves the format is reachable and the new metadata plumbing is
    // wired end to end; tests/cpp/test_cgns.cpp's
    // Cgns.TransientReadSelectsOneStepByFlowSolutionPointers and
    // CgnsMll.TransientReadSelectsOneStepByFlowSolutionPointers hand-build a
    // real two-step file (against real cgnslib bytes, for the MLL path) and
    // pin the length-2 case this file cannot.
    m.writeMesh('/meta.cgns', tet, 'cgns');
    const meta = m.readMetadata('/meta.cgns', 'cgns');
    assert.equal(meta.format, 'cgns');
    assert.equal(meta.fellBackToFullRead, false);
    assert.equal(meta.timeValues.length, 0);
    assert.equal(meta.numPoints, tet.points.length / 3);
});

step('tecplot reports and reads both zones of a transient file (roadmap §1 tier B1)', () => {
    // Unlike med/cgns (HDF5, needing a library this JS layer doesn't have),
    // Tecplot ASCII is plain text, so this is a genuine two-step fixture,
    // not a wiring-only probe -- two FEBLOCK zones sharing STRANDID=1.
    const dat = [
        'VARIABLES = "X" "Y" "u"',
        'ZONE N=3 E=1 DATAPACKING=BLOCK ZONETYPE=FETRIANGLE SOLUTIONTIME=0.0 STRANDID=1',
        '0.0 1.0 0.0',
        '0.0 0.0 1.0',
        '10.0 20.0 30.0',
        '1 2 3',
        'ZONE N=3 E=1 DATAPACKING=BLOCK ZONETYPE=FETRIANGLE SOLUTIONTIME=2.5 STRANDID=1',
        '0.0 1.0 0.0',
        '0.0 0.0 1.0',
        '11.0 21.0 31.0',
        '1 2 3',
        '',
    ].join('\n');
    m.FS.writeFile('/transient.dat', dat);

    const meta = m.readMetadata('/transient.dat', 'tecplot');
    assert.equal(meta.format, 'tecplot');
    assert.equal(meta.fellBackToFullRead, false);
    assert.deepEqual(Array.from(meta.timeValues), [0, 2.5]);
    assert.equal(meta.numPoints, 3);

    const first = m.readMeshSelective('/transient.dat', { format: 'tecplot', timeStep: 0 });
    assert.equal(first.point_data.u[0], 10);
    const second = m.readMeshSelective('/transient.dat', { format: 'tecplot', timeStep: 1 });
    assert.equal(second.point_data.u[0], 11);
    const last = m.readMeshSelective('/transient.dat', { format: 'tecplot', timeStep: -1 });
    assert.equal(last.point_data.u[0], 11);
    assert.throws(
        () => m.readMeshSelective('/transient.dat', { format: 'tecplot', timeStep: 5 }),
        /step/i,
    );
});

step('gmsh 4.1 reports and reads both steps of a $NodeData timeline (roadmap §1 tier B1)', () => {
    // Plain text, like Tecplot -- a genuine two-step fixture: write a base
    // mesh with one point_data array (its own $NodeData section, time=0),
    // then append a second $NodeData section for the same name by hand.
    m.writeMesh('/transient.msh', tet, 'gmsh', { encoding: 'ascii' });
    const base = m.FS.readFile('/transient.msh', { encoding: 'utf8' });
    const n = tet.points.length / 3;
    const second = [
        '$NodeData',
        '1',
        '"temperature"',
        '1',
        '2.5',
        '3',
        '1',
        '1',
        String(n),
        ...Array.from({ length: n }, (_, i) => `${i + 1} ${11 + i * 10}`),
        '$EndNodeData',
        '',
    ].join('\n');
    m.FS.writeFile('/transient.msh', base + second);

    const meta = m.readMetadata('/transient.msh', 'gmsh');
    assert.equal(meta.format, 'gmsh');
    assert.equal(meta.fellBackToFullRead, false);
    assert.deepEqual(Array.from(meta.timeValues), [0, 2.5]);

    const first = m.readMeshSelective('/transient.msh', { format: 'gmsh', timeStep: 0 });
    assert.equal(first.point_data.temperature[0], 1);
    const step1 = m.readMeshSelective('/transient.msh', { format: 'gmsh', timeStep: 1 });
    assert.equal(step1.point_data.temperature[0], 11);
    const last = m.readMeshSelective('/transient.msh', { format: 'gmsh', timeStep: -1 });
    assert.equal(last.point_data.temperature[0], 11);
    assert.throws(
        () => m.readMeshSelective('/transient.msh', { format: 'gmsh', timeStep: 5 }),
        /step/i,
    );
});

step('ensight reports and reads a transient .case VARIABLE timeline (roadmap §1 tier B1)', () => {
    // Plain text, like Tecplot/Gmsh -- a genuine two-step fixture. EnSight's
    // own convention is one file per step (unlike the others' one file with
    // several sections), so this appends TIME/VARIABLE to the .case
    // writeMesh already produces, then writes two per-node scalar files.
    m.writeMesh('/transient.case', tri2, 'ensight');
    const caseText = m.FS.readFile('/transient.case', { encoding: 'utf8' });
    m.FS.writeFile(
        '/transient.case',
        caseText +
            'TIME\n' +
            'time set:              1\n' +
            'number of steps:       2\n' +
            'filename start number: 0\n' +
            'filename increment:    1\n' +
            'time values:\n' +
            '0.0\n' +
            '2.5\n' +
            'VARIABLE\n' +
            'scalar per node:    1  pressure  pressure.****.scl\n',
    );
    const n = tri2.points.length / 3;
    for (const [step, base] of [[0, 10], [1, 11]]) {
        const lines = ['pressure', 'part', '         1', 'coordinates'];
        for (let i = 0; i < n; ++i)
            lines.push(String(base + i * 10));
        m.FS.writeFile(`/pressure.${String(step).padStart(4, '0')}.scl`, lines.join('\n') + '\n');
    }

    const meta = m.readMetadata('/transient.case', 'ensight');
    assert.equal(meta.format, 'ensight');
    assert.equal(meta.fellBackToFullRead, true);
    assert.deepEqual(Array.from(meta.timeValues), [0, 2.5]);

    const first = m.readMeshSelective('/transient.case', { format: 'ensight', timeStep: 0 });
    assert.equal(first.point_data.pressure[0], 10);
    const second = m.readMeshSelective('/transient.case', { format: 'ensight', timeStep: 1 });
    assert.equal(second.point_data.pressure[0], 11);
    const last = m.readMeshSelective('/transient.case', { format: 'ensight', timeStep: -1 });
    assert.equal(last.point_data.pressure[0], 11);
    assert.throws(
        () => m.readMeshSelective('/transient.case', { format: 'ensight', timeStep: 5 }),
        /step/i,
    );
});

// --- multi-component (vector/tensor) data across the object boundary --------
//
// Before v9.9.0 point_data/cell_data/field_data crossed as flat, SHAPELESS
// Float64Arrays: an (n,3) vector field re-entered C++ as (3n,1), so MED refused
// to read its own output ("field data size does not match its declared shape")
// and every operation silently passed the array through untouched instead of
// gathering it. The fix is the sibling `*_components` objects, which
// `mesh_to_val` now emits and `val_to_mesh` now honours. Note these steps go
// through the OBJECT entry points (writeMesh/readMesh/refine) on purpose --
// convertSurfaceOps is path-in/path-out and never crossed the boundary at all,
// which is why its own multi-component step passed even while this was broken.

const vecMesh = {
    points: new Float64Array([0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0]),
    dim: 3,
    cells: [{ type: 'triangle', data: new Int32Array([0, 1, 2, 0, 2, 3]), nodesPerCell: 3 }],
    point_data: {
        temperature: new Float64Array([1, 2, 3, 4]),
        // 4 points x 3 components, interleaved.
        velocity: new Float64Array([1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]),
    },
    point_data_components: { velocity: 3 },
    cell_data: {
        // 2 cells x 6 components.
        stress: [new Float64Array([1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12])],
    },
    cell_data_components: { stress: 6 },
};

for (const [format, path] of [['med', '/vec.med'], ['vtu', '/vec.vtu']]) {
    step(`${format}: a vector field survives a JS -> write -> read -> JS round trip`, () => {
        m.writeMesh(path, vecMesh, format);
        assert.ok(m.FS.stat(path).size > 0, `${path} is empty`);
        const back = m.readMesh(path, format);

        // The component counts come back, so the shape is not merely correct by
        // accident of length -- a consumer can reconstruct the (n,3) view.
        assert.equal(back.point_data_components.velocity, 3, 'velocity components');
        assert.equal(back.cell_data_components.stress, 6, 'stress components');
        // A scalar gets no entry at all: absent means one component.
        assert.equal(back.point_data_components.temperature, undefined);

        assert.deepEqual(
            Array.from(back.point_data.velocity),
            [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12],
        );
        assert.deepEqual(Array.from(back.point_data.temperature), [1, 2, 3, 4]);
        assert.deepEqual(
            Array.from(back.cell_data.stress[0]),
            [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12],
        );
    });
}

step('a vector field survives an operation that changes the point count', () => {
    // The silently-broken case: with a (3n,) array the operation's
    // rows == num_points test failed, so it took the pass-through branch and
    // returned the ORIGINAL 12 values against a refined point count.
    const refined = m.refine(vecMesh, 1);
    const nPoints = refined.points.length / 3;
    assert.ok(nPoints > 4, `expected more than 4 points, got ${nPoints}`);
    assert.equal(refined.point_data_components.velocity, 3);
    // One value per point per component -- interpolated, so the length is what
    // proves the gather ran rather than the array being handed back untouched.
    assert.equal(refined.point_data.velocity.length, nPoints * 3);
    // The four original points keep their exact values (refine appends).
    assert.deepEqual(
        Array.from(refined.point_data.velocity.slice(0, 12)),
        [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12],
    );
});

step('a bad component count throws a catchable Error', () => {
    const bad = {
        ...vecMesh,
        point_data_components: { velocity: 5 },  // 12 is not a multiple of 5
    };
    assert.throws(
        () => m.writeMesh('/bad-components.vtu', bad, 'vtu'),
        (err) => err instanceof Error && /components/.test(err.message),
    );
    assert.throws(
        () => m.writeMesh('/bad-components.vtu', { ...vecMesh, point_data_components: { velocity: 0 } }, 'vtu'),
        (err) => err instanceof Error,
    );
});

step('convertSurface turns a volume mesh into its renderable boundary', () => {
    m.writeMesh('/cube.vtu', cube);
    m.convertSurface('/cube.vtu', '/cube-surf.vtp');
    const surf = m.readMesh('/cube-surf.vtp');
    // One hexahedron -> 6 boundary quads, and no 3D cells left.
    assert.equal(surf.cells.length, 1);
    assert.equal(surf.cells[0].data.length, 6 * 4);
    assert.equal(surf.points.length, 8 * 3);
});

step('convertSurface carries cell data onto the boundary facets', () => {
    // extract_surface drops cell data (a facet is not a cell), but for a
    // viewer the useful answer is the owning cell's value -- colouring a solid
    // by its material tag is the common case, and without the parent-id gather
    // the array would simply vanish on the way to the renderer.
    const tagged = { ...cube, cell_data: { material: [new Float64Array([7])] } };
    m.writeMesh('/tagged.vtu', tagged);
    m.convertSurface('/tagged.vtu', '/tagged-surf.vtp');
    const surf = m.readMesh('/tagged-surf.vtp');
    assert.deepEqual(Array.from(surf.cell_data.material[0]), [7, 7, 7, 7, 7, 7]);
    // The provenance array is plumbing; it must not clutter a colour-by menu.
    assert.equal(surf.cell_data['surface:parent_cell'], undefined);
});

step('convertSurface passes a surface mesh through, linearized', () => {
    const tri6 = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0, 0.5, 0, 0, 0.5, 0.5, 0, 0, 0.5, 0]),
        dim: 3,
        cells: [{ type: 'triangle6', data: new Int32Array([0, 1, 2, 3, 4, 5]), nodesPerCell: 6 }],
        point_data: {},
        cell_data: {},
        field_data: {},
    };
    m.writeMesh('/tri6.vtu', tri6);
    m.convertSurface('/tri6.vtu', '/tri6-surf.vtp');
    const out = m.readMesh('/tri6-surf.vtp');
    // Linearized to a 3-node triangle: a renderer has no mid-side nodes, and
    // drawing the 6-node connectivity verbatim would be visible garbage.
    assert.equal(out.cells[0].data.length, 3);
});

step('convertSurface keeps data the flat JS mesh would have dropped', () => {
    // The reason this binding exists rather than readMesh -> extractSkin ->
    // writeMesh: a 3-component array cannot survive the JS mesh boundary.
    const vtu = `<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">
 <UnstructuredGrid><Piece NumberOfPoints="4" NumberOfCells="1">
  <Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">
   0 0 0  1 0 0  0 1 0  0 0 1</DataArray></Points>
  <PointData>
   <DataArray type="Float64" Name="disp" NumberOfComponents="3" format="ascii">
    1 2 3  4 5 6  7 8 9  10 11 12</DataArray>
  </PointData>
  <Cells>
   <DataArray type="Int64" Name="connectivity" format="ascii">0 1 2 3</DataArray>
   <DataArray type="Int64" Name="offsets" format="ascii">4</DataArray>
   <DataArray type="UInt8" Name="types" format="ascii">10</DataArray>
  </Cells>
 </Piece></UnstructuredGrid>
</VTKFile>`;
    m.FS.writeFile('/vec.vtu', vtu);
    m.convertSurface('/vec.vtu', '/vec-surf.vtp');
    const text = new TextDecoder().decode(m.FS.readFile('/vec-surf.vtp'));
    assert.match(text, /Name="disp"/);
    assert.match(text, /NumberOfComponents="3"/);
});

step('convertSurfaceOps with an empty pipeline is exactly convertSurface', () => {
    // The viewer calls this for both the plain and the post-operation display,
    // so if the two ever diverged, applying and then undoing an operation
    // would silently change the picture.
    m.writeMesh('/eq.vtu', cube);
    m.convertSurface('/eq.vtu', '/eq-a.vtp');
    const report = m.convertSurfaceOps('/eq.vtu', '/eq-b.vtp', []);
    assert.deepEqual(
        Array.from(m.FS.readFile('/eq-a.vtp')),
        Array.from(m.FS.readFile('/eq-b.vtp'))
    );
    assert.deepEqual(report.steps, []);
    assert.deepEqual(report.warnings, []);
});

step('convertSurfaceOps runs each operation and reports its counters', () => {
    m.writeMesh('/ops.vtu', cube);

    const q = m.convertSurfaceOps('/ops.vtu', '/ops-q.vtp', [{ op: 'quality' }]);
    assert.equal(q.steps[0].op, 'quality');
    assert.ok('quality:scaled_jacobian' in m.readMesh('/ops-q.vtp').cell_data);

    const c = m.convertSurfaceOps('/ops.vtu', '/ops-c.vtp', [{ op: 'clean', weld: true }]);
    assert.equal(typeof c.steps[0].pointsWelded, 'number');

    const s = m.convertSurfaceOps('/ops.vtu', '/ops-s.vtp', [
        { op: 'smooth', method: 'laplacian', iterations: 3, fixBoundary: false },
    ]);
    assert.equal(typeof s.steps[0].numNodesMoved, 'number');

    const r = m.convertSurfaceOps('/ops.vtu', '/ops-r.vtp', [{ op: 'refine', levels: 1 }]);
    assert.equal(r.steps[0].op, 'refine');
    // One hexahedron refines to 8, whose boundary is 6*4 = 24 quads.
    assert.equal(m.readMesh('/ops-r.vtp').cells[0].data.length, 24 * 4);

    const p = m.convertSurfaceOps('/ops.vtu', '/ops-p.vtp', [{ op: 'partition', nparts: 2 }]);
    assert.ok('partition:part' in m.readMesh('/ops-p.vtp').cell_data);

    // Operations compose, in order.
    const both = m.convertSurfaceOps('/ops.vtu', '/ops-both.vtp', [
        { op: 'refine', levels: 1 },
        { op: 'quality' },
    ]);
    assert.deepEqual(both.steps.map((x) => x.op), ['refine', 'quality']);
});

step('runPipeline runs a settings document (object, text, and MEMFS path)', () => {
    // The PascalCase settings vocabulary; convertSurfaceOps' camelCase op
    // specs above dispatch through the same core engine, so the two cannot
    // drift -- this step exercises the settings spelling and the wrapper's
    // three input forms.
    m.writeMesh('/pipe.vtu', cube);
    const settings = {
        Version: 1,
        Input: { Path: '/pipe.vtu' },
        Operations: [{ Op: 'ConvertCells', Mode: 'simplexify' }, { Op: 'Quality' }],
        Output: { Path: '/pipe-out.vtu' },
    };
    const rep = m.runPipeline(settings);
    assert.deepEqual(rep.steps.map((x) => x.op), ['ConvertCells', 'Quality']);
    assert.deepEqual(rep.warnings, []);
    const out = m.readMesh('/pipe-out.vtu');
    assert.equal(out.cells[0].type, 'tetra');
    assert.ok('quality:scaled_jacobian' in out.cell_data);

    // JSON text and a MEMFS settings-file path resolve to the same run.
    settings.Output.Path = '/pipe-out2.vtu';
    m.runPipeline(JSON.stringify(settings));
    assert.equal(m.readMesh('/pipe-out2.vtu').cells[0].type, 'tetra');

    settings.Output.Path = '/pipe-out3.vtu';
    m.FS.writeFile('/pipe.json', JSON.stringify(settings));
    m.runPipeline('/pipe.json');
    assert.equal(m.readMesh('/pipe-out3.vtu').cells[0].type, 'tetra');

    // Strict: an unknown op or key fails by name, and excluded multi-mesh
    // ops point at the CLI verb.
    assert.throws(
        () => m.runPipeline({ Input: { Path: '/pipe.vtu' }, Operations: [{ Op: 'Nope' }], Output: { Path: '/x.vtu' } }),
        /unknown operation 'Nope'/
    );
    assert.throws(
        () => m.runPipeline({ Input: { Path: '/pipe.vtu' }, Operations: [], Output: { Path: '/x.vtu' }, Bogus: 1 }),
        /unknown key 'Bogus'/
    );
    assert.throws(
        () => m.runPipeline({ Input: { Path: '/pipe.vtu' }, Operations: [{ Op: 'Merge' }], Output: { Path: '/x.vtu' } }),
        /CLI verb/
    );
});

step('sequences: natural ordering, fan-in, fan-out over MEMFS', () => {
    // A set of MEMFS files treated as one transient dataset. Deliberately
    // UNPADDED names, so the ordering rule has something to prove: a plain
    // sort would put out_10 third.
    m.FS.mkdir('/seq');
    for (let i = 0; i < 12; ++i) m.writeMesh(`/seq/out_${i}.vtu`, cube);

    const plan = m.sequenceEntries('/seq/out_*.vtu');
    assert.equal(plan.length, 12);
    assert.deepEqual(
        plan.map((e) => e.path.split('/').pop()),
        Array.from({ length: 12 }, (_, i) => `out_${i}.vtu`),
        'sequence entries must be in natural-numeric order (out_9 before out_10)'
    );
    // Times come from each filename's trailing digit run, and the entry says so.
    assert.deepEqual(plan.map((e) => e.time), Array.from({ length: 12 }, (_, i) => i));
    assert.equal(plan[0].timeSource, 'filename');
    assert.equal(plan[0].step, 0);

    // Fan-in: 12 single-step files -> one multi-step XDMF.
    const written = m.sequenceToTimeseries('/seq/out_*.vtu', '/seq/series.xdmf');
    assert.equal(written, 12);
    const series = m.sequenceEntries('/seq/series.xdmf');
    assert.equal(series.length, 12, 'the series must report its own 12 steps');
    assert.equal(series[3].timeSource, 'file', 'a series knows its own step times');
    assert.equal(series[3].step, 3);

    // Fan-out: back to one file per step, {step} zero-padded to four digits.
    const paths = m.timeseriesToSequence('/seq/series.xdmf', '/seq/back_{step}.vtu');
    assert.equal(paths.length, 12);
    assert.equal(paths[0], '/seq/back_0000.vtu');
    assert.equal(paths[11], '/seq/back_0011.vtu');
    const back = m.readMesh('/seq/back_0011.vtu');
    assert.equal(back.points.length, cube.points.length);

    // An explicit path list is a stated order and is NOT re-sorted.
    const listed = m.sequenceEntries(['/seq/out_2.vtu', '/seq/out_0.vtu']);
    assert.equal(listed[0].path, '/seq/out_2.vtu');
    assert.equal(m.sequenceEntries(['/seq/out_2.vtu', '/seq/out_0.vtu'], { sort: true })[0].path,
                 '/seq/out_0.vtu');

    // Explicit times win, and report themselves as such.
    const timed = m.sequenceEntries('/seq/out_*.vtu',
                                    { times: Array.from({ length: 12 }, (_, i) => i * 0.25) });
    assert.equal(timed[4].time, 1.0);
    assert.equal(timed[4].timeSource, 'explicit');
});

step('sequences fail by name rather than truncating', () => {
    // A format that cannot hold a series names itself and the remedy.
    assert.throws(
        () => m.sequenceToTimeseries('/seq/out_*.vtu', '/seq/bad.vtu'),
        /cannot hold a multi-step series/
    );
    // A fan-out needs a {step}/{index} token.
    assert.throws(
        () => m.timeseriesToSequence('/seq/series.xdmf', '/seq/plain.vtu'),
        /\{step\}/
    );
    // A pattern matching nothing is an error, never an empty sequence.
    assert.throws(() => m.sequenceEntries('/seq/nothing_*.vtu'), /matched no files/);
    // The directory component of a pattern is taken literally.
    assert.throws(() => m.sequenceEntries('/se*/out_*.vtu'), /taken literally/);
    // A mistyped option is named.
    assert.throws(() => m.sequenceEntries('/seq/out_*.vtu', { timeFrom: 'vibes' }), /TimeFrom/);
    assert.throws(() => m.sequenceEntries('/seq/out_*.vtu', { bogus: 1 }), /unknown key 'bogus'/);
});

step('openSequence: stateful reader over the /seq fixture', () => {
    // Static geometry across all steps but WITH data this time (tet, not
    // cube), so pointsOnly has something to prove it dropped.
    m.FS.mkdir('/seq2');
    for (let i = 0; i < 12; ++i) m.writeMesh(`/seq2/out_${i}.vtu`, tet);

    const reader = m.openSequence('/seq2/out_*.vtu');
    assert.equal(reader.count, 12);
    assert.equal(reader.time(10), 10);
    assert.equal(reader.timeSource(0), 'filename');
    assert.equal(reader.path(3), '/seq2/out_3.vtu');
    // Each /seq2 file is single-step, so its own step index is always 0 --
    // unlike the XDMF series below, whose step is the position within it.
    assert.equal(reader.step(3), 0);
    assert.deepEqual(reader.entry(3), {
        path: '/seq2/out_3.vtu', step: 0, time: 3, timeSource: 'filename',
    });
    assert.equal(reader.entries().length, 12);
    assert.deepEqual(reader.entries()[3], reader.entry(3));

    const full = reader.read(3);
    assert.ok('temperature' in full.point_data);
    const partial = reader.read(3, { pointsOnly: true });
    assert.deepEqual(Object.keys(partial.point_data), []);

    // Out-of-range throws naming the count, not a silent clamp.
    assert.throws(() => reader.read(12), /sequence index 12 is out of range \(count 12\)/);

    // The XDMF series' own steps come through the same reader, with the
    // series' file-based times/timeSource (not the filename fallback).
    const seriesReader = m.openSequence('/seq/series.xdmf');
    assert.equal(seriesReader.step(3), 3);
    assert.equal(seriesReader.timeSource(3), 'file');
    seriesReader.close();

    reader.close();
    reader.close(); // idempotent, safe to call twice / from a `finally`
    assert.throws(() => reader.read(0), /invalid or already-closed sequence handle/);
});

step('runPipeline runs a whole transient dataset per step', () => {
    // The composition that makes the pipeline a batch post-processor: a
    // Pattern input and a {step} output route the SAME document to the
    // sequence driver, with the chain applied to every step.
    const rep = m.runPipeline({
        Version: 1,
        Input: { Pattern: '/seq/out_*.vtu' },
        Operations: [{ Op: 'Quality' }],
        Output: { Path: '/seq/post_{step}.vtu' },
    });
    assert.equal(rep.steps.length, 12, 'one report entry per (step, op)');
    assert.deepEqual(new Set(rep.steps.map((x) => x.op)), new Set(['Quality']));
    const post = m.readMesh('/seq/post_0007.vtu');
    assert.ok('quality:scaled_jacobian' in post.cell_data);

    // Mode ASSERTS the inferred shape rather than selecting it.
    assert.throws(
        () => m.runPipeline({
            Version: 1,
            Mode: 'fan-in',
            Input: { Paths: ['/seq/out_0.vtu'] },
            Output: { Path: '/seq/one.xdmf' },
        }),
        /Mode says 'fan-in'/
    );
    // A multi-step input aimed at a single-step output refuses to truncate.
    assert.throws(
        () => m.runPipeline({
            Version: 1,
            Input: { Path: '/seq/series.xdmf' },
            Output: { Path: '/seq/trunc.vtu' },
        }),
        /12 time steps/
    );
});

step('convertSurfaceOps takes a planar cross-section (slice)', () => {
    m.writeMesh('/sec.vtu', cube);
    // The mid-plane cross-section of the unit cube is a non-empty surface (a
    // unit square of section faces at z = 0.5), rendered directly.
    const r = m.convertSurfaceOps('/sec.vtu', '/sec.vtp', [
        { op: 'section', point: [0.5, 0.5, 0.5], normal: [0, 0, 1] },
    ]);
    assert.equal(r.steps[0].op, 'section');
    assert.equal(r.warnings.length, 0, 'a plane through the mesh must not warn');
    const sec = m.readMesh('/sec.vtp');
    assert.ok(sec.cells.length > 0, 'the section is non-empty');
    for (const block of sec.cells)
        for (let i = 2; i < sec.points.length; i += 3)
            assert.ok(Math.abs(sec.points[i] - 0.5) < 1e-9, 'section lies at z = 0.5');

    // A plane that misses the mesh yields an empty section, and that is warned.
    const miss = m.convertSurfaceOps('/sec.vtu', '/sec-miss.vtp', [
        { op: 'section', point: [0.5, 0.5, 5], normal: [0, 0, 1] },
    ]);
    assert.ok(miss.warnings.length > 0, 'an empty section must warn');
});

step('convertSurfaceOps keeps multi-component data through an operation', () => {
    // The whole reason this binding exists: the same pipeline expressed as
    // readMesh -> smooth -> writeMesh would flatten `disp` on the way through.
    const vtu = `<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">
 <UnstructuredGrid><Piece NumberOfPoints="4" NumberOfCells="1">
  <Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">
   0 0 0  1 0 0  0 1 0  0 0 1</DataArray></Points>
  <PointData>
   <DataArray type="Float64" Name="disp" NumberOfComponents="3" format="ascii">
    1 2 3  4 5 6  7 8 9  10 11 12</DataArray>
  </PointData>
  <Cells>
   <DataArray type="Int64" Name="connectivity" format="ascii">0 1 2 3</DataArray>
   <DataArray type="Int64" Name="offsets" format="ascii">4</DataArray>
   <DataArray type="UInt8" Name="types" format="ascii">10</DataArray>
  </Cells>
 </Piece></UnstructuredGrid>
</VTKFile>`;
    m.FS.writeFile('/vec-ops.vtu', vtu);
    m.convertSurfaceOps('/vec-ops.vtu', '/vec-ops.vtp', [{ op: 'quality' }]);
    const text = new TextDecoder().decode(m.FS.readFile('/vec-ops.vtp'));
    assert.match(text, /Name="disp"/);
    assert.match(text, /NumberOfComponents="3"/);
});

step('convertSurfaceOps can keep the provenance array for a picker', () => {
    m.writeMesh('/prov.vtu', cube);
    m.convertSurfaceOps('/prov.vtu', '/prov.vtp', [], { keepProvenance: true });
    assert.ok('surface:parent_cell' in m.readMesh('/prov.vtp').cell_data);
    m.convertSurfaceOps('/prov.vtu', '/prov2.vtp', []);
    assert.equal(m.readMesh('/prov2.vtp').cell_data['surface:parent_cell'], undefined);
});

step('convertSurfaceOps can write an uncompressed VTP for a caller that parses it at once', () => {
    m.writeMesh('/zc.vtu', cube);
    m.convertSurfaceOps('/zc.vtu', '/zc_default.vtp', []);
    m.convertSurfaceOps('/zc.vtu', '/zc_raw.vtp', [], { compressVtp: false });
    const text = (path) => m.FS.readFile(path, { encoding: 'utf8' });
    // Uncompressed but still binary (base64), never ASCII: a codec without an
    // explicit encoding would select ASCII, which is larger and slower to parse.
    assert.ok(!/compressor=/.test(text('/zc_raw.vtp')));
    assert.ok(/format="binary"/.test(text('/zc_raw.vtp')));
    assert.ok(!/format="ascii"/.test(text('/zc_raw.vtp')));
    const raw = m.readMesh('/zc_raw.vtp');
    const def = m.readMesh('/zc_default.vtp');
    assert.deepEqual(Array.from(raw.points), Array.from(def.points));
    assert.deepEqual(
        raw.cells.map((c) => Array.from(c.data)),
        def.cells.map((c) => Array.from(c.data))
    );
    // A non-VTP output ignores the option rather than failing on it.
    m.convertSurfaceOps('/zc.vtu', '/zc_out.vtu', [], { compressVtp: false });
});

// --- surfaceBuffersOps: the viewer's render path ------------------------- //

/**
 * Decode an uncompressed binary VTP (`compressVtp: false`) into plain arrays:
 * points, each section's connectivity in VTK's legacy layout, and the point
 * and cell data -- what vtk.js's own reader builds -- so `surfaceBuffersOps`
 * can be checked against the VTP writer value for value, cell id for cell id.
 */
function decodeVtp(text) {
    const header = /header_type="UInt64"/.test(text) ? 8 : 4;
    const ctor = {
        Float32: Float32Array,
        Float64: Float64Array,
        Int8: Int8Array,
        Int16: Int16Array,
        Int32: Int32Array,
        Int64: BigInt64Array,
        UInt8: Uint8Array,
        UInt16: Uint16Array,
        UInt32: Uint32Array,
        UInt64: BigUint64Array,
    };
    const arrays = (body) => {
        const out = {};
        const re =
            /<DataArray type="(\w+)" Name="([^"]*)"(?: NumberOfComponents="(\d+)")? format="binary">\s*([A-Za-z0-9+/=]*)\s*<\/DataArray>/g;
        for (const [, type, name, ncomp, b64] of body.matchAll(re)) {
            const bytes = Buffer.from(b64, 'base64');
            const raw = bytes.subarray(header);
            const copy = new Uint8Array(raw.length);
            copy.set(raw);
            const values = Array.from(new ctor[type](copy.buffer), Number);
            out[name] = { type, components: ncomp ? Number(ncomp) : 1, values };
        }
        return out;
    };
    const section = (tag) => {
        const body = text.match(new RegExp(`<${tag}>([\\s\\S]*?)</${tag}>`));
        return body ? arrays(body[1]) : {};
    };
    const legacy = (tag) => {
        const s = section(tag);
        if (!s.offsets) return [];
        const out = [];
        let prev = 0;
        for (const end of s.offsets.values) {
            out.push(end - prev, ...s.connectivity.values.slice(prev, end));
            prev = end;
        }
        return out;
    };
    return {
        points: section('Points').Points,
        verts: legacy('Verts'),
        lines: legacy('Lines'),
        polys: legacy('Polys'),
        pointData: section('PointData'),
        cellData: section('CellData'),
    };
}

/** `surfaceBuffersOps` must hand over exactly what the VTP of it holds. */
function assertSameAsVtp(path, ops, options = {}) {
    const out = m.surfaceBuffersOps(path, ops, options);
    m.convertSurfaceOps(path, '/sbo-ref.vtp', ops, { ...options, compressVtp: false });
    const ref = decodeVtp(m.FS.readFile('/sbo-ref.vtp', { encoding: 'utf8' }));
    const s = out.surface;
    assert.deepEqual(Array.from(s.points), ref.points.values);
    assert.equal(s.points.constructor.name, ref.points.type === 'Float32' ? 'Float32Array' : 'Float64Array');
    for (const sec of ['verts', 'lines', 'polys']) {
        assert.ok(s[sec] instanceof Uint32Array, sec);
        assert.deepEqual(Array.from(s[sec]), ref[sec], sec);
    }
    for (const [mine, theirs] of [
        [s.pointData, ref.pointData],
        [s.cellData, ref.cellData],
    ]) {
        assert.deepEqual(
            mine.map((a) => a.name),
            Object.keys(theirs)
        );
        for (const a of mine) {
            const r = theirs[a.name];
            assert.equal(a.components, r.components, a.name);
            assert.deepEqual(Array.from(a.values), r.values, a.name);
            assert.ok(!(a.values instanceof BigInt64Array || a.values instanceof BigUint64Array));
        }
    }
    return out;
}

step('surfaceBuffersOps matches the VTP of a skinned volume, with and without provenance', () => {
    const solid = {
        ...cube,
        point_data: { disp: new Float64Array(Array.from({ length: 24 }, (_, i) => i / 7)) },
        point_data_components: { disp: 3 },
        cell_data: { mat: [new BigInt64Array([7n])], heat: [new Float32Array([1.5])] },
    };
    m.writeMesh('/sbo-solid.vtu', solid);
    const kept = assertSameAsVtp('/sbo-solid.vtu', [], { keepProvenance: true });
    const names = kept.surface.cellData.map((a) => a.name);
    assert.ok(names.includes('surface:parent_cell'));
    // An int64 array whose values fit arrives as Int32Array, as vtk.js
    // narrows it. (Float dtypes follow the surface pipeline, which may widen
    // them before either path sees them; assertSameAsVtp checks they agree.)
    const mat = kept.surface.cellData.find((a) => a.name === 'mat');
    assert.ok(mat.values instanceof Int32Array);
    assert.deepEqual(Array.from(mat.values), [7, 7, 7, 7, 7, 7]);
    assert.equal(kept.surface.pointData.find((a) => a.name === 'disp').components, 3);
    const dropped = assertSameAsVtp('/sbo-solid.vtu', [], { keepProvenance: false });
    assert.ok(!dropped.surface.cellData.some((a) => a.name === 'surface:parent_cell'));
    assert.deepEqual(kept.steps, []);
    assert.deepEqual(kept.warnings, []);
});

step('surfaceBuffersOps numbers mixed cells in Verts, Lines, Polys order', () => {
    // Blocks deliberately out of VTK's order, with a ragged polygon block:
    // the cell ids the picker reads must be the VTP file's.
    const mixed = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 2, 0, 0, 2, 1, 0, 3, 0, 0]),
        dim: 3,
        cells: [
            { type: 'quad', data: new Int32Array([0, 1, 2, 3]), nodesPerCell: 4 },
            { type: 'line', data: new Int32Array([4, 5, 5, 6]), nodesPerCell: 2 },
            { type: 'polygon', data: new Int32Array([1, 4, 5, 1, 4, 6, 5, 2]), rowOffsets: new Int32Array([0, 3, 8]) },
            { type: 'vertex', data: new Int32Array([6]), nodesPerCell: 1 },
            { type: 'triangle', data: new Int32Array([0, 2, 3]), nodesPerCell: 3 },
        ],
        point_data: {},
        cell_data: {
            id: [
                new BigInt64Array([10n]),
                new BigInt64Array([20n, 21n]),
                new BigInt64Array([30n, 31n]),
                new BigInt64Array([40n]),
                new BigInt64Array([50n]),
            ],
        },
    };
    m.writeMesh('/sbo-mixed.vtu', mixed);
    const out = assertSameAsVtp('/sbo-mixed.vtu', []);
    const id = out.surface.cellData.find((a) => a.name === 'id');
    assert.deepEqual(Array.from(id.values), [40, 20, 21, 10, 30, 31, 50]);
    assert.deepEqual(Array.from(out.surface.verts), [1, 6]);
});

step('surfaceBuffersOps pads 2-D points, agrees on float32 input and never truncates an int64', () => {
    const flat = {
        points: new Float64Array([0, 0, 1, 0, 0, 1]),
        dim: 2,
        cells: [{ type: 'triangle', data: new Int32Array([0, 1, 2]), nodesPerCell: 3 }],
        point_data: {},
        cell_data: { big: [new BigInt64Array([2n ** 40n])] },
    };
    m.writeMesh('/sbo-flat.vtu', flat);
    const out = assertSameAsVtp('/sbo-flat.vtu', []);
    assert.deepEqual(Array.from(out.surface.points), [0, 0, 0, 1, 0, 0, 0, 1, 0]);
    const big = out.surface.cellData.find((a) => a.name === 'big');
    // vtk.js would keep the low 32 bits (0); the buffers keep the value.
    assert.ok(big.values instanceof Float64Array);
    assert.deepEqual(Array.from(big.values), [2 ** 40]);

    m.FS.writeFile(
        '/sbo-f32.vtu',
        `<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">
<UnstructuredGrid><Piece NumberOfPoints="3" NumberOfCells="1">
<Points><DataArray type="Float32" NumberOfComponents="3" format="ascii">0 0 0 1 0 0 0 1 0.5</DataArray></Points>
<Cells>
<DataArray type="Int64" Name="connectivity" format="ascii">0 1 2</DataArray>
<DataArray type="Int64" Name="offsets" format="ascii">3</DataArray>
<DataArray type="UInt8" Name="types" format="ascii">5</DataArray>
</Cells>
</Piece></UnstructuredGrid>
</VTKFile>`
    );
    assertSameAsVtp('/sbo-f32.vtu', []);
});

step('surfaceBuffersOps runs the pipeline and reports it like convertSurfaceOps', () => {
    m.writeMesh('/sbo-ops.vtu', cube);
    const ops = [{ op: 'refine', levels: 1 }, { op: 'quality' }];
    const out = assertSameAsVtp('/sbo-ops.vtu', ops, { keepProvenance: true });
    assert.deepEqual(
        out.steps.map((s) => s.op),
        ['refine', 'quality']
    );
    // One hexahedron refines to 8, whose boundary is 6*4 = 24 quads.
    assert.equal(out.surface.polys.length, 24 * 5);
    assert.ok(out.surface.cellData.some((a) => a.name === 'quality:scaled_jacobian'));
    assert.throws(
        () => m.surfaceBuffersOps('/sbo-ops.vtu', [{ op: 'teleport' }]),
        /unknown operation 'teleport'/
    );
});

step('convertSurfaceOps rejects an unknown operation by name', () => {
    m.writeMesh('/bad.vtu', cube);
    assert.throws(
        () => m.convertSurfaceOps('/bad.vtu', '/bad.vtp', [{ op: 'teleport' }]),
        /unknown operation 'teleport'/
    );
});

step('named regions round-trip through the wrapper', () => {
    // Regions ride on the mesh object rather than through a callable, so this
    // is their equivalent of the exhaustive forward guard above: if
    // `mesh_to_val` / `val_to_mesh` stopped carrying them, this fails.
    // (That is also why the list above did not grow -- nothing new is
    // forwarded by src/index.mjs; see doc/regions.md.)
    const tagged = {
        ...tet,
        regions: [
            { name: 'fixed', kind: 'point', dim: -1, tag: -1, entries: Int32Array.from([0, 3]) },
            { name: 'solid', kind: 'cell', dim: 3, tag: 42, entries: Int32Array.from([0]) },
            { name: 'wall', kind: 'side', dim: 2, tag: -1, entries: Int32Array.from([0, 1]) },
        ],
    };
    m.writeMesh('/regions.inp', tagged);
    const back = m.readMesh('/regions.inp');
    assert.ok(Array.isArray(back.regions), 'regions is an array');

    const byName = Object.fromEntries(back.regions.map((r) => [r.name, r]));
    assert.deepEqual(Object.keys(byName).sort(), ['fixed', 'solid', 'wall']);
    assert.equal(byName.fixed.kind, 'point');
    assert.deepEqual(Array.from(byName.fixed.entries), [0, 3]);
    assert.equal(byName.solid.kind, 'cell');
    assert.equal(byName.wall.kind, 'side');
    // A side region's entries are (cell, facet) pairs, so two values per entry.
    assert.equal(byName.wall.entries.length % 2, 0);
    assert.deepEqual(Array.from(byName.wall.entries), [0, 1]);
});

step('regions survive an operation', () => {
    const tagged = {
        ...tet,
        regions: [
            { name: 'solid', kind: 'cell', dim: 3, tag: 7, entries: Int32Array.from([0]) },
        ],
    };
    const out = m.cropBbox(tagged, [-9, -9, -9], [9, 9, 9], 'all', false);
    const solid = out.regions.find((r) => r.name === 'solid');
    assert.ok(solid, 'the region survived the crop');
    assert.equal(solid.tag, 7, 'the format-native id rides along');
});

step('sniffFormat identifies a file by its leading bytes', () => {
    // Deliberately misleading extension: sniffing must go by content.
    m.writeMesh('/sniffme.vtu', tet);
    m.FS.writeFile('/sniffme.dat', m.FS.readFile('/sniffme.vtu'));
    assert.equal(m.sniffFormat('/sniffme.dat'), 'vtu');
    // Only a confident signature match is claimed; anything else returns "".
    m.FS.writeFile('/ambiguous.dat', 'nothing recognizable here\n');
    assert.equal(m.sniffFormat('/ambiguous.dat'), '');
});

step('ragged (polygon) cell blocks cross the JS boundary as CSR arrays', () => {
    // Previously any ragged block threw unconditionally ("not supported by
    // the JS API yet") on BOTH read and write. Represented as two flat CSR
    // arrays -- `data` (every row's node ids concatenated) and `rowOffsets`
    // (each cell's start index into `data`, length numCells + 1) -- since
    // embind has no efficient representation for a nested array of arrays.
    const poly = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 1, 1, 0, 2, 0, 0, 2, 1, 0]),
        dim: 3,
        cells: [
            {
                type: 'polygon',
                data: new Int32Array([0, 1, 2, 1, 3, 4, 2]), // a triangle then a 4-gon
                rowOffsets: new Int32Array([0, 3, 7]),
            },
        ],
    };
    // MED is the C++ core's ragged-polygon-capable writer (POG/POG2).
    m.writeMesh('/ragged.med', poly, 'med');
    const back = m.readMesh('/ragged.med', 'med');
    assert.equal(back.cells.length, 1);
    assert.equal(back.cells[0].type, 'polygon');
    assert.deepEqual(Array.from(back.cells[0].data), [0, 1, 2, 1, 3, 4, 2]);
    assert.deepEqual(Array.from(back.cells[0].rowOffsets), [0, 3, 7]);
});

step('ragged (polyhedron) cell blocks cross the JS boundary as CSR arrays', () => {
    // 2-level ragged (cell -> faces -> node ids), as three flat CSR arrays:
    // `data`, `faceOffsets` (per-face start into `data`), `cellOffsets`
    // (per-cell start into the face list). The boundary itself is exercised
    // first via an operation instead of a file, then a MED write/read below:
    // val_to_mesh -> clean() (a no-op with every flag off) -> mesh_to_val
    // must reproduce the exact input.
    const tetra = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1]),
        dim: 3,
        cells: [
            {
                type: 'polyhedron',
                data: new Int32Array([0, 1, 2, 0, 3, 1, 1, 3, 2, 2, 3, 0]), // 4 triangular faces
                faceOffsets: new Int32Array([0, 3, 6, 9, 12]),
                cellOffsets: new Int32Array([0, 4]),
            },
        ],
    };
    const result = m.clean(tetra, false, 0.0, false, false, false);
    const cb = result.mesh.cells[0];
    assert.equal(cb.type, 'polyhedron');
    assert.deepEqual(Array.from(cb.data), Array.from(tetra.cells[0].data));
    assert.deepEqual(Array.from(cb.faceOffsets), Array.from(tetra.cells[0].faceOffsets));
    assert.deepEqual(Array.from(cb.cellOffsets), Array.from(tetra.cells[0].cellOffsets));

    // MED gained MED_POLYHEDRON (POE) in v9.19.0, so this now ROUND-TRIPS
    // rather than throwing -- which is what this step used to assert.
    m.writeMesh('/polyhedron.med', tetra, 'med');
    const back = m.readMesh('/polyhedron.med', 'med');
    assert.equal(back.cells.length, 1);
    assert.ok(back.cells[0].cellOffsets, 'a polyhedron block must come back 2-level');
    assert.equal(back.cells[0].cellOffsets.length, 2);
    assert.equal(back.cells[0].faceOffsets.length, 5); // 4 faces + 1

    // A format that genuinely cannot hold a polyhedron must still fail cleanly
    // -- a catchable Error naming the reason, never a WASM abort. VTP is the
    // honest example: PolyData is 2-D by definition.
    assert.throws(
        () => m.writeMesh('/polyhedron.vtp', tetra, 'vtp'),
        (err) => err instanceof Error && /polyhedron/.test(err.message),
    );
});

step('malformed ragged CSR offsets fail by name, not by reading out of range', () => {
    // val_to_mesh is hostile to caller input by contract: the offsets are the
    // one way a JS caller can steer a read past the end of `data`. The polygon
    // branch always checked this; the polyhedron branch's faceOffsets did not
    // until v9.15.0, which is what this pins.
    const base = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1]),
        dim: 3,
    };
    const withCells = (cells) => ({ ...base, cells });

    // faceOffsets running past the end of `data`.
    assert.throws(
        () =>
            m.clean(
                withCells([
                    {
                        type: 'polyhedron',
                        data: new Int32Array([0, 1, 2]),
                        faceOffsets: new Int32Array([0, 99]),
                        cellOffsets: new Int32Array([0, 1]),
                    },
                ]),
                false, 0.0, false, false, false,
            ),
        (err) => err instanceof Error && /faceOffsets/.test(err.message),
    );

    // cellOffsets naming a face the faceOffsets array does not have.
    assert.throws(
        () =>
            m.clean(
                withCells([
                    {
                        type: 'polyhedron',
                        data: new Int32Array([0, 1, 2]),
                        faceOffsets: new Int32Array([0, 3]),
                        cellOffsets: new Int32Array([0, 5]),
                    },
                ]),
                false, 0.0, false, false, false,
            ),
        (err) => err instanceof Error && /cellOffsets/.test(err.message),
    );

    // rowOffsets running past the end of `data`.
    assert.throws(
        () =>
            m.clean(
                withCells([
                    {
                        type: 'polygon',
                        data: new Int32Array([0, 1, 2]),
                        rowOffsets: new Int32Array([0, 42]),
                    },
                ]),
                false, 0.0, false, false, false,
            ),
        (err) => err instanceof Error && /rowOffsets/.test(err.message),
    );
});

// ---------------------------------------------------------------------------
// Transient (time-series) XDMF -- the one STATEFUL binding: an opaque handle
// whose output lands in MEMFS across several calls, rather than a pure
// function over a mesh object. See src/wasm/index.d.ts's XdmfTimeSeriesWriter
// doc comment for why the raw binding is a handle + free functions and not an
// embind class_.
// ---------------------------------------------------------------------------

// A step's mesh: same geometry every time (the writer ignores it after the
// first call), only the field changes.
const seriesStep = (k) => ({
    ...tet,
    point_data: { temperature: new Float64Array([k, k + 1, k + 2, k + 3]) },
    cell_data: { material: [new Float64Array([10 * k])] },
});

step('XDMF time series (HDF): 3 steps, and the .h5 companion is written too', () => {
    const w = m.createXdmfTimeSeriesWriter('/series.xdmf'); // 'HDF' by default
    assert.equal(typeof w.writePointsCells, 'function');
    assert.equal(typeof w.writeData, 'function');
    assert.equal(typeof w.finalize, 'function');
    assert.equal(typeof w.numSteps, 'function');
    assert.equal(typeof w.finalized, 'function');
    assert.equal(typeof w.close, 'function');

    w.writePointsCells({ ...tet, regions: [
        { name: 'anchors', kind: 'point', dim: 0, tag: 7, entries: Int32Array.from([0, 3]) },
        { name: 'wall', kind: 'side', dim: 2, tag: 9, entries: Int32Array.from([0, 1]) },
        { name: 'empty', kind: 'cell', entries: new Int32Array(0) },
    ] });
    assert.equal(w.numSteps(), 0);
    for (let k = 0; k < 3; ++k) w.writeData(k * 0.5, seriesStep(k));
    assert.equal(w.numSteps(), 3);
    assert.equal(w.finalized(), false);
    w.close();

    // TWO files: the light-data .xdmf and its SIBLING heavy-data .h5 (the C++
    // writer resolves it next to the .xdmf, not in the CWD). A consumer that
    // copies only the first one out of MEMFS ships an unreadable series.
    const xdmf = m.FS.readFile('/series.xdmf');
    const h5 = m.FS.readFile('/series.h5');
    assert.ok(xdmf.length > 0, '.xdmf written');
    assert.ok(h5.length > 0, '.h5 companion written');
    assert.match(new TextDecoder().decode(xdmf), /CollectionType="Temporal"/);

    // The wasm build links a wasm32 HDF5 (v8.0.0+), so 'HDF' really is the
    // HDF path -- assert the payload is an actual HDF5 file, not a fallback.
    assert.deepEqual(Array.from(h5.slice(0, 4)), [0x89, 0x48, 0x44, 0x46], 'HDF5 magic');
});

step('XDMF time series (HDF): reads back with the right per-step values', () => {
    // read_xdmf resolves the temporal collection structurally; timeStep picks
    // the step (0 first, negative from the end).
    const meta = m.readMetadata('/series.xdmf');
    assert.deepEqual(Array.from(meta.timeValues), [0, 0.5, 1]);

    for (let k = 0; k < 3; ++k) {
        const back = m.readMeshSelective('/series.xdmf', { timeStep: k });
        assert.equal(back.cells[0].type, 'tetra');
        assert.deepEqual(Array.from(back.cells[0].data), [0, 1, 2, 3]);
        assert.deepEqual(Array.from(back.points), Array.from(tet.points));
        assert.deepEqual(Array.from(back.point_data.temperature), [k, k + 1, k + 2, k + 3]);
        assert.deepEqual(Array.from(back.cell_data.material[0]), [10 * k]);
        assert.equal(back.regions.length, 3);
        const wall = back.regions.find(r => r.name === 'wall');
        assert.equal(wall.tag, 9);
        assert.deepEqual(Array.from(wall.entries), [0, 1]);
        assert.deepEqual(Array.from(back.regions.find(r => r.name === 'anchors').entries), [0, 3]);
        assert.equal(back.regions.find(r => r.name === 'empty').entries.length, 0);
    }
    // -1 is the last step.
    assert.deepEqual(
        Array.from(m.readMeshSelective('/series.xdmf', { timeStep: -1 }).point_data.temperature),
        [2, 3, 4, 5],
    );
});

step('XDMF time series (XML): one self-contained file, no companion', () => {
    const w = m.createXdmfTimeSeriesWriter('/series-xml.xdmf', { dataFormat: 'XML' });
    w.writePointsCells(tet);
    w.writeData(0.0, seriesStep(0));
    w.writeData(1.0, seriesStep(1));
    w.close();

    const text = new TextDecoder().decode(m.FS.readFile('/series-xml.xdmf'));
    assert.match(text, /Format="XML"/);
    assert.throws(() => m.FS.readFile('/series-xml.h5'), 'no HDF companion for XML');

    const back = m.readMeshSelective('/series-xml.xdmf', { timeStep: 1 });
    assert.deepEqual(Array.from(back.point_data.temperature), [1, 2, 3, 4]);
});

step('XDMF time series: flush makes a partial series readable', () => {
    // Without this the light data appears only at finalize, so a run that is
    // killed leaves heavy data and nothing readable.
    const w = m.createXdmfTimeSeriesWriter('/flushed.xdmf', { dataFormat: 'XML' });
    w.writePointsCells(tet);
    w.writeData(0.0, seriesStep(0));
    w.flush();
    assert.deepEqual(Array.from(m.readMetadata('/flushed.xdmf').timeValues), [0]);
    w.writeData(1.0, seriesStep(1));
    w.flush();
    assert.deepEqual(Array.from(m.readMetadata('/flushed.xdmf').timeValues), [0, 1]);
    w.close();
});

step('XDMF time series: append continues an existing collection', () => {
    const w2 = m.createXdmfTimeSeriesWriter('/flushed.xdmf', {
        dataFormat: 'XML',
        mode: 'append',
    });
    assert.equal(w2.numSteps(), 2, 'existing steps are counted');
    w2.writeData(2.0, seriesStep(2));
    w2.close();
    assert.deepEqual(Array.from(m.readMetadata('/flushed.xdmf').timeValues), [0, 1, 2]);
    // Nothing earlier was overwritten.
    assert.deepEqual(
        Array.from(m.readMeshSelective('/flushed.xdmf', { timeStep: 0 }).point_data.temperature),
        [0, 1, 2, 3],
    );
});

step('XDMF time series: writeDataArrays takes raw solver arrays', () => {
    const w = m.createXdmfTimeSeriesWriter('/arrays.xdmf', { dataFormat: 'XML' });
    w.writePointsCells(tet);
    w.writeDataArrays(0.0, { temperature: new Float64Array([1, 2, 3, 4]) });
    w.close();
    const back = m.readMeshSelective('/arrays.xdmf', { timeStep: 0 });
    assert.deepEqual(Array.from(back.point_data.temperature), [1, 2, 3, 4]);
});

step('XDMF time series: nothing is on the FS until the series is finalized', () => {
    // Still true without an explicit flush: the collection element has to
    // enclose every step, so the light data is written at the end by default.
    const w = m.createXdmfTimeSeriesWriter('/pending.xdmf', { dataFormat: 'XML' });
    w.writePointsCells(tet);
    w.writeData(0.0, seriesStep(0));
    assert.throws(() => m.FS.readFile('/pending.xdmf'), 'not written before finalize');
    w.finalize();
    assert.equal(w.finalized(), true);
    assert.ok(m.FS.readFile('/pending.xdmf').length > 0);
    w.close(); // finalize() then close() must not double-write or throw
});

step('XDMF time series: misuse throws readable JS Errors, never a WASM abort', () => {
    assert.throws(
        () => m.createXdmfTimeSeriesWriter('/bad.xdmf', { dataFormat: 'Parquet' }),
        (err) => err instanceof Error && /unknown data format/i.test(err.message),
    );

    const w = m.createXdmfTimeSeriesWriter('/misuse.xdmf', { dataFormat: 'XML' });
    assert.throws(
        () => w.writeData(0.0, seriesStep(0)),
        (err) => err instanceof Error && /WritePointsCells/.test(err.message),
        'writeData before writePointsCells',
    );
    w.writePointsCells(tet);
    assert.throws(
        () => w.writePointsCells(tet),
        (err) => err instanceof Error && /more than once/.test(err.message),
    );
    w.finalize();
    assert.throws(
        () => w.writeData(1.0, seriesStep(0)),
        (err) => err instanceof Error && /finalized/.test(err.message),
    );

    // The handle is a table index, not a pointer: using a closed series is a
    // thrown Error, not a use-after-free in linear memory.
    w.close();
    assert.throws(
        () => w.numSteps(),
        (err) => err instanceof Error && /already-closed|invalid/.test(err.message),
    );
    w.close(); // idempotent -- close() belongs in a `finally`
});

// ---------------------------------------------------------------------------
// The full artifact only (roadmap 6.2): bzip2, STEP and IGES reading through
// OpenCASCADE, and fitCad. The lean artifact refuses each by name (above).
// ---------------------------------------------------------------------------

// The capped cylinder of the native fit_cad tests (tests/cpp/
// analytic_surfaces.hpp, closed_revolve + capped_cylinder): a profile of
// (r, z) rings revolved N times, closed by two cap fans, wound outward.
function closedRevolve(profile, zBottom, zTop, n = 32) {
    const pts = [0, 0, zBottom];
    for (const [r, z] of profile)
        for (let k = 0; k < n; ++k) {
            const a = (2 * Math.PI * k) / n;
            pts.push(r * Math.cos(a), r * Math.sin(a), z);
        }
    const top = pts.length / 3;
    pts.push(0, 0, zTop);
    const ring = (i, k) => 1 + i * n + (k % n);
    const last = profile.length - 1;
    const tris = [];
    for (let k = 0; k < n; ++k) tris.push(0, ring(0, k + 1), ring(0, k));
    for (let k = 0; k < n; ++k) tris.push(top, ring(last, k), ring(last, k + 1));
    for (let i = 0; i < last; ++i)
        for (let k = 0; k < n; ++k)
            tris.push(ring(i, k), ring(i, k + 1), ring(i + 1, k + 1),
                ring(i, k), ring(i + 1, k + 1), ring(i + 1, k));
    return {
        points: new Float64Array(pts),
        dim: 3,
        cells: [{ type: 'triangle', data: new Int32Array(tris), nodesPerCell: 3 }],
        point_data: {},
        cell_data: {},
        field_data: {},
    };
}

function cappedCylinder(r = 1, h = 2, rings = 6, n = 32) {
    const profile = [];
    for (let i = 1; i <= 3; ++i) profile.push([(r * i) / 3, 0]);
    for (let i = 1; i <= rings; ++i) profile.push([r, (h * i) / rings]);
    for (let i = 2; i >= 1; --i) profile.push([(r * i) / 3, h]);
    return closedRevolve(profile, 0, h, n);
}

if (full) {
    step('the full build writes and reads bzip2 libMesh meshes natively', () => {
        assert.equal(m.hasBzip2(), true);
        m.writeMesh('/bz.xda.bz2', tet);
        const bytes = m.FS.readFile('/bz.xda.bz2');
        assert.equal(String.fromCharCode(bytes[0], bytes[1], bytes[2]), 'BZh');
        const back = m.readMesh('/bz.xda.bz2');
        assert.equal(back.cells[0].type, 'tetra');
        assert.deepEqual(Array.from(back.cells[0].data), [0, 1, 2, 3]);
    });

    step('fitCad builds the analytic solid of a capped cylinder and writes STEP', () => {
        const skin = cappedCylinder();
        const fitted = m.fitPrimitives(m.segment(skin).mesh).mesh;
        const r = m.fitCad(fitted, { stepPath: '/part.step' });
        assert.equal(r.valid, true);
        assert.equal(r.numCylinder, 1);
        assert.equal(r.numPlane, 2);
        assert.equal(r.numFacetedFaces, 0);
        for (const k of ['numVertexBlend', 'numChamfer', 'numConicBlend', 'numTaperedThread', 'numVariablePitchThread'])
            assert.equal(r[k], 0, k);
        assert.ok(Math.abs(r.volume - 2 * Math.PI) < 0.02, `volume ${r.volume}`);
        assert.ok(r.maxDeviation <= r.tolerance);
        assert.equal(r.info.format, 'cad_json');
        assert.equal(r.info.faces.length, 3);
        assert.ok(r.mesh.cell_data['fit_cad:type']);
        const text = new TextDecoder().decode(m.FS.readFile('/part.step'));
        assert.ok(text.includes('CYLINDRICAL_SURFACE'));
        assert.throws(() => m.fitCad(fitted, { bogus: 1 }), /bogus/);
    });

    step('the full build reads STEP as its triangulation plus its B-rep', () => {
        const mesh = m.readMesh('/part.step');
        assert.equal(mesh.cells[0].type, 'triangle');
        const withInfo = m.readMeshSelective('/part.step', { info: true });
        assert.equal(withInfo.info.format, 'cad_json');
        assert.equal(withInfo.info.faces.length, 3);
        // The B-rep writes back as CAD JSON and samples like any other.
        m.writeMesh('/part.cad.json', withInfo, 'cad_json', { info: withInfo.info });
        const again = m.readMeshSelective('/part.cad.json', { info: true });
        assert.equal(again.info.faces.length, 3);
        assert.ok(m.igaSample(withInfo.info).mesh.points.length > 0);
        // The CAD readers' info is read-only: STEP writes faceted solids.
        assert.throws(() => m.writeMesh('/x.step', mesh, 'step', { info: withInfo.info }), /info/);
    });

    step('the full build reads IGES', () => {
        // A unit box written by OpenCASCADE 7.6 (tests/wasm/fixtures/box.igs).
        const igs = readFileSync(new URL('./fixtures/box.igs', import.meta.url));
        m.FS.writeFile('/box.igs', igs);
        const mesh = m.readMesh('/box.igs');
        assert.equal(mesh.cells[0].type, 'triangle');
        // stats' volumes count 3-D cells only: the unit box's skin has area 6.
        const s = m.stats(mesh);
        assert.ok(Math.abs(s.totalArea - 6) < 1e-9, `area ${s.totalArea}`);
        assert.deepEqual(s.extent, [1, 1, 1]);
        const withInfo = m.readMeshSelective('/box.igs', { info: true });
        assert.equal(withInfo.info.faces.length, 6);
    });
}

// ---------------------------------------------------------------------------
// The sequential artifact. The suite above ran on the threaded build; this
// block proves the *other* shipped artifact also loads and round-trips, and
// that it really is the sequential one (not a second copy of the mt build).
// Both must be present, since the loader auto-selects between them at runtime.
// ---------------------------------------------------------------------------
const mSeq = await loadMeshioPlusPlus({}, seqOptions);

step('hasCgnslib reports whether the CGNS MLL is linked into this artifact', () => {
    // Without a probe, a build that silently dropped cgnslib reads every file
    // we produce ourselves identically -- the regression would surface only on
    // a user's ADF-backed file. This artifact is built with it.
    assert.equal(typeof m.hasCgnslib(), 'boolean');
    assert.ok(m.hasCgnslib(), 'this artifact should be linked against cgnslib');
});

step('sequential (seq) build loads and reports the seq parallel backend', () => {
    assert.equal(mSeq.parallelBackend(), 'seq');
    assert.equal(mSeq.buildFlavour(), full ? 'full' : 'lean');
});

step('sequential build round-trips a mesh (VTU) and runs an operation', () => {
    mSeq.writeMesh('/seq.vtu', tet);
    const back = mSeq.readMesh('/seq.vtu');
    assert.equal(back.cells[0].type, 'tetra');
    assert.deepEqual(Array.from(back.cells[0].data), [0, 1, 2, 3]);
    assert.deepEqual(Array.from(back.point_data.temperature), [1, 2, 3, 4]);

    // An operation, so the sequential parallel_for paths are exercised too.
    const surf = mSeq.extractSurface(cube);
    assert.equal(surf.cells[0].type, 'quad');
    assert.equal(surf.cells[0].data.length, 6 * 4);
});

step('sequential build reads VTK pieces and legacy structured grids', () => {
    for (const [format, n] of [['vti', 16], ['vtk', 12]]) {
        const path = `/pieces.${format}`;
        mSeq.FS.writeFile(path, m.FS.readFile(path));
        const mesh = mSeq.readMesh(path);
        assert.equal(mesh.points.length / 3, n);
        assert.equal(mesh.cells[0].data.length / 8, 2);
    }
});

step('checkQuality gates on thresholds', () => {
    const ok = m.checkQuality(cubeSurface, 'min_angle >= 30');
    assert.equal(ok.passed, true);
    assert.equal(ok.checks.length, 3); // the threshold plus the two counts
    const bad = m.checkQuality(cubeSurface, 'min_angle >= 50');
    assert.equal(bad.passed, false);
    assert.ok(bad.summary.includes('FAIL'));
    assert.throws(() => m.checkQuality(cubeSurface, 'bogus >= 1'));
});

step('render, renderText, renderPng', () => {
    const f = m.render(cubeSurface, { width: 48, height: 32, background: [255, 255, 255, 255] });
    assert.equal(f.width, 48);
    assert.equal(f.height, 32);
    assert.ok(f.rgba instanceof Uint8ClampedArray);
    assert.equal(f.rgba.length, 48 * 32 * 4);
    assert.equal(f.cellIds.length, 48 * 32);
    assert.deepEqual(Array.from(f.rgba.slice(0, 4)), [255, 255, 255, 255]);
    assert.ok(Array.from(f.cellIds).filter((c) => c >= 0).length > 100);
    assert.equal(f.range, null);

    const text = m.renderText(cubeSurface, {}, { cols: 20, rows: 6, colorDepth: 'mono' });
    assert.equal(text.split('\n').length - 1, 6);
    assert.ok(!text.includes('\x1b'));
    assert.ok(m.renderText(cubeSurface, {}, { cols: 20, rows: 6, format: 'html' }).startsWith('<!DOCTYPE html>'));
    assert.throws(() => m.renderText(cubeSurface, {}, { encoding: 'kitty' }), /encoding must be one of/);

    const png = m.renderPng(cubeSurface, { width: 30, height: 20 });
    assert.ok(png instanceof Uint8Array);
    assert.deepEqual(Array.from(png.slice(0, 8)), [0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a]);

    // A cut-away: the camera sits on -x and a plane keeps x >= 0.5, so the near face
    // is gone. The cube closes, so the cut is capped (no cell, the fill colour)
    // rather than showing the far face from inside, in the tint.
    const side = { width: 32, height: 32, view: '-x', shading: 'none', background: [0, 0, 0, 255] };
    const whole = m.render(cubeSurface, side);
    const cut = m.render(cubeSurface, { ...side, cutaway: [0.5, 0, 0, 1, 0, 0], cutawayTint: [10, 200, 30, 255] });
    const centre = 16 * 32 + 16;
    assert.notEqual(cut.cellIds[centre], whole.cellIds[centre]);
    assert.equal(cut.cellIds[centre], -1);
    assert.notEqual(cut.rgba[centre * 4 + 1], 200);
    assert.ok(m.render(cubeSurface, { ...side, cutaway: [[0.5, 0, 0, 1, 0, 0], [0, 0.5, 0, 0, 1, 0]] }));
    assert.throws(() => m.render(cubeSurface, { cutaway: [1, 2, 3] }), /six numbers/);
    assert.throws(() => m.render(cubeSurface, { cutaway: [0, 0, 0, 0, 0, 0] }), /normal/);

    // Streamlines: a vector point array drawn as lines in their colour.
    const cubeFlow = {
        ...cubeSurface,
        point_data: {
            flow: new Float64Array([
                0.5, -0.5, 0, 0.5, 0.5, 0, -0.5, 0.5, 0, -0.5, -0.5, 0,
                0.5, -0.5, 0, 0.5, 0.5, 0, -0.5, 0.5, 0, -0.5, -0.5, 0,
            ]),
        },
    };
    const flowView = { width: 64, height: 64, view: '+z', shading: 'none', background: [0, 0, 0, 255] };
    const redCount = (f) => {
        let n = 0;
        for (let i = 0; i < f.rgba.length; i += 4) n += f.rgba[i] === 255 && f.rgba[i + 1] === 0 && f.rgba[i + 2] === 0;
        return n;
    };
    assert.equal(redCount(m.render(cubeFlow, flowView)), 0);
    assert.ok(redCount(m.render(cubeFlow, { ...flowView, streamlines: 'flow', streamColor: [255, 0, 0, 255] })) > 20);
    assert.throws(() => m.render(cubeFlow, { streamlines: 'nope' }), /nope/);
    assert.throws(() => m.render(cubeFlow, { streamlines: 'flow', streamSeeds: 0 }), /seeds/);

    assert.throws(() => m.render(cubeSurface, { bogus: 1 }), /unknown option 'bogus'/);
    assert.throws(() => m.render(cubeSurface, { shading: 'plastic' }), /shading must be one of/);
    assert.throws(() => m.render(cubeSurface, { colorBy: 'nope' }), /nope/);
    assert.throws(() => m.render(cubeSurface, { supersample: 3 }), /supersample/);
});

step('featureEdges, hausdorffDistance, editRegions, matchPeriodicNodes', () => {
    const fe = m.featureEdges(cubeSurface);
    assert.equal(fe.numFeature, 12);
    assert.equal(fe.numBoundary, 0);
    assert.equal(fe.mesh.cells[0].type, 'line');
    assert.throws(() => m.featureEdges(cubeSurface, 200));

    const sg = m.segment(cubeSurface);
    assert.equal(sg.numPatches, 6);
    const fp = m.fitPrimitives(sg.mesh);
    assert.equal(fp.numPlane, 6);
    const mz = m.fitPrimitives(sg.mesh, 'segment:patch', 1e-3, true, 0.9, undefined, 50, {
        criterion: 'minimum_zone',
    });
    assert.equal(mz.numPlane, 6);
    const el = m.writeStepElements('/elements.step', fp.mesh);
    assert.equal(el.numPlanes, 6);
    assert.ok(m.FS.readFile('/elements.step', { encoding: 'utf8' }).includes('SHELL_BASED_SURFACE_MODEL'));
    assert.throws(() => m.writeStepElements('/elements.step', fp.mesh, { patches: [99] }), /patch/);
    assert.equal(m.clip(cubeSurface, [0, 0, 0.5], [0, 0, 1]).numLoops, 1);
    assert.equal(m.flipNormals(cubeSurface).numFlipped, 12);
    assert.equal(m.offsetSurface(cubeSurface, 0.1).numFolded, 0);
    assert.equal(m.hollow(cubeSurface, 0.1).numRimQuads, 0);
    assert.throws(() => m.thicken(cubeSurface, 0.1, { side: 'sideways' }), /side/);
    const it = m.fitCadIterate(cubeSurface, { backend: 'native' });
    assert.ok(it.targetMet && it.rounds.length === 1);
    assert.equal(m.faceSupport(it.mesh, cubeSurface).numMeasured, 6);
    assert.throws(() => m.constrainPrimitives(cubeSurface), /fit_primitives/);
    // recognizeHoles (roadmap 17.5): three tubes in a row.
    const tubePoints = [];
    const tubeQuads = [];
    for (let t = 0; t < 3; ++t) {
        for (const [r, z] of [[2, 0], [3, 0], [2, 4], [3, 4]])
            for (let k = 0; k < 24; ++k) {
                const a = (2 * Math.PI * k) / 24;
                tubePoints.push(10 * t + r * Math.cos(a), r * Math.sin(a), z);
            }
        for (let k = 0; k < 24; ++k) {
            const i = 96 * t + k;
            const j = 96 * t + ((k + 1) % 24);
            tubeQuads.push(i + 24, j + 24, j + 72, i + 72, i, i + 48, j + 48, j);
            tubeQuads.push(i + 48, i + 72, j + 72, j + 48, i, j, j + 24, i + 24);
        }
    }
    const tubes = {
        points: new Float64Array(tubePoints),
        dim: 3,
        cells: [{ type: 'quad', data: new Int32Array(tubeQuads), nodesPerCell: 4 }],
        point_data: {},
        cell_data: {},
        field_data: {},
    };
    const rh = m.recognizeHoles(m.fitPrimitives(m.segment(tubes).mesh).mesh, { units: 'mm' });
    assert.equal(rh.holes.length, 3);
    assert.equal(rh.numBosses, 3);
    assert.equal(rh.holes[1].kind, 'through');
    assert.ok(Math.abs(rh.holes[1].centre[0] - 10) < 1e-6);
    assert.equal(rh.patterns.length, 1);
    assert.equal(rh.patterns[0].model, 'grid');
    assert.deepEqual(rh.patterns[0].grid.count, [3, 1]);
    assert.deepEqual(rh.patterns[0].members, [0, 1, 2]);
    assert.equal(rh.patterns[0].circle, null);
    assert.equal(rh.units, 'mm');
    assert.throws(() => m.recognizeHoles(tubes), /fit_primitives/);
    assert.throws(() => m.profileSolid(cubeSurface, 'extrude:1'), /sketch/);
    const ri = m.removeIslands(cubeSurface);
    assert.equal(ri.numComponents, 1);
    assert.throws(() => m.removeIslands(cubeSurface, { connectivity: 'face' }), /connectivity/);
    const ms = m.measure(cubeSurface, {
        elements: [
            { name: 'A', fit: 'plane', seeds: [[0.5, 0.5, 0.0]] },
            { name: 'B', fit: 'plane', seeds: [[1.0, 0.5, 0.5]] },
        ],
        tolerances: [{ type: 'perpendicularity', feature: 'B', datum: 'A', limit: 1e-9 }],
    });
    assert.equal(ms.numFail, 0);
    assert.equal(ms.report.elements.length, 2);
    assert.equal(m.alignDatums(ms.mesh, 'A', 'B').matrix.length, 16);
    assert.equal(m.measureElementPrimitive(ms.mesh, 'A').type, 1);
    assert.throws(() => m.segment(cubeSurface, 200));
    assert.throws(() => m.fitPrimitives(sg.mesh, 'segment:patch', 1e-3, true, 0.9, ['blob']));
    const seeded = m.fitPrimitives(sg.mesh, 'segment:patch', 1e-3, true, 0.9, ['plane'], 50,
        { seeds: [[0.5, 0.5, 1.0]] });
    assert.equal(seeded.numPlane, 1);
    assert.ok(seeded.numFeatureCells > 0);
    assert.throws(() => m.fitPrimitives(sg.mesh, 'segment:patch', 1e-3, true, 0.9, ['plane'], 50,
        { usedPoints: '5sigma' }), /usedPoints/);

    // refinePatches (both artifacts): a box segmented at its creases is left
    // alone, six planes explaining all of it.
    const rp = m.refinePatches(sg.mesh, { ransacSeed: 7, types: ['plane'] });
    assert.equal(rp.numPatches, 6);
    assert.equal(rp.numPrimitive, 6);
    assert.ok(Math.abs(rp.explainedAreaFraction - 1) < 1e-12);
    assert.equal(rp.stop, 'unchanged');
    assert.ok('segment:patch' in rp.mesh.cell_data);
    assert.throws(() => m.refinePatches(cubeSurface), /segment:patch/);
    assert.throws(() => m.refinePatches(sg.mesh, { bogus: 1 }), /bogus/);
    assert.throws(() => m.refinePatches(sg.mesh, { ransacSeed: 2 ** 53 + 2 }), /2\^53/);
    assert.throws(() => m.refinePatches(sg.mesh, { ransacSeed: -1 }), /2\^53/);

    const noisyCloud = {
        points: new Float64Array([...Array(20).keys()].flatMap((i) => [0.1 * i, 0, 0]).concat([50, 50, 50])),
        dim: 3,
        cells: [],
        point_data: {},
        cell_data: {},
        field_data: {},
    };
    const fpr = m.filterPoints(noisyCloud, { radius: 0.5, minNeighbors: 2 });
    assert.equal(fpr.mesh.points.length, 20 * 3);
    assert.deepEqual(Array.from(fpr.pointMap), Array.from({ length: 20 }, (_, i) => i));
    assert.equal(fpr.numRemoved.radius, 1);
    assert.throws(() => m.filterPoints(noisyCloud), /no step/);
    assert.throws(() => m.filterPoints(noisyCloud, { bogus: 1 }), /bogus/);

    const cr = m.castRays(cubeSurface, [-1, 0.5, 0.5, -1, 9, 9], [1, 0, 0]);
    assert.deepEqual(Array.from(cr.hit), [1, 0]);
    assert.ok(Math.abs(cr.distance[0] - 1) < 1e-12);
    assert.ok(Number.isNaN(cr.distance[1]));
    assert.equal(cr.cell[1], -1);
    assert.equal(cr.numHits, 1);
    assert.throws(() => m.castRays(cubeSurface, [0, 0, 0], [0, 0, 0]), /direction/);
    const lp = m.locatePoints(tetv, [0.1, 0.1, 0.1, 99, 99, 99]);
    assert.equal(lp.cell.length, 2);
    assert.equal(lp.nodes.length, 8);
    assert.equal(lp.barycentric.length, 8);
    assert.equal(lp.cell[1], -1);

    const mp = m.massProperties(cubeSurface, 2);
    assert.equal(mp.kind, 'solid');
    assert.ok(Math.abs(mp.total.mass - 2) < 1e-12);
    assert.ok(Math.abs(mp.total.centre[0] - 0.5) < 1e-12);
    assert.ok(Math.abs(mp.total.inertia[0] - 1 / 3) < 1e-12);
    assert.equal(mp.regions.length, 0);
    assert.throws(() => m.massProperties(cubeSurface, 1, '', 'nope'), /nope/);

    const h = m.hausdorffDistance(cubeSurface, cubeSurface, 2);
    assert.ok(Math.abs(h.distance) < 1e-12); // face samples: rounding, not exactly 0
    assert.equal(h.numSamplesA, 8 + 12 * 4);

    const tagged = {
        ...cubeSurface,
        regions: [
            { name: 'bottom', kind: 'point', entries: Int32Array.from([0, 1, 2, 3]) },
            { name: 'top', kind: 'point', entries: Int32Array.from([4, 5, 6, 7]) },
        ],
    };
    const edited = m.editRegions(tagged, [
        { op: 'union', inputs: ['bottom', 'top'], output: 'all' },
        { op: 'retag', inputs: [{ name: 'all', kind: 'point' }], tag: 5 },
    ]);
    assert.equal(edited.regions.length, 3);
    assert.equal(edited.regions.find((r) => r.name === 'all').tag, 5);
    assert.throws(() => m.editRegions(tagged, [{ op: 'xor', inputs: ['bottom'] }]));

    const shift = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 1];
    const p = m.matchPeriodicNodes(tagged, 'bottom', 'top', shift);
    assert.deepEqual(Array.from(p.slave), [0, 1, 2, 3]);
    assert.deepEqual(Array.from(p.master), [4, 5, 6, 7]);
    assert.equal(p.numFixed, 0);
    shift[11] = 0.5;
    assert.throws(() => m.matchPeriodicNodes(tagged, 'bottom', 'top', shift));
});

step('prepareMetric refuses a missing field', () => {
    assert.throws(() => m.prepareMetric(cubeSurface, { arrays: ['missing'] }));
});

step('math on meshes: the square [-1, 1]^2 as 32 triangles', () => {
    const square = (time = 0) => {
        const points = [];
        const turn = [];
        const saddle = [];
        const bowl = [];
        const wave = [];
        const tris = [];
        for (let j = 0; j < 5; j++) {
            for (let i = 0; i < 5; i++) {
                const [x, y] = [0.5 * i - 1, 0.5 * j - 1];
                points.push(x, y, 0);
                turn.push(-y, x);
                saddle.push(x, -y);
                bowl.push(x * x + y * y);
                wave.push(Math.cos(0.4 * time) * x + Math.sin(0.4 * time) * y);
                const a = 5 * j + i;
                if (i < 4 && j < 4) tris.push(a, a + 1, a + 6, a, a + 6, a + 5);
            }
        }
        return {
            points: Float64Array.from(points),
            dim: 3,
            cells: [{ type: 'triangle', data: Int32Array.from(tris), nodesPerCell: 3 }],
            point_data: {
                turn: Float64Array.from(turn),
                saddle: Float64Array.from(saddle),
                bowl: Float64Array.from(bowl),
                wave: Float64Array.from(wave),
            },
            point_data_components: { turn: 2, saddle: 2 },
        };
    };
    const mesh = square();
    const metric = m.errorMetric(mesh, { array: 'bowl', targetVertices: 100 });
    assert.ok(Math.abs(metric.complexity - 100) < 1e-6);
    const vortex = m.vortexCriteria(mesh, { velocity: 'turn', criteria: ['q', 'wall_shear'] });
    assert.equal(vortex.numWallFacets, 16);
    assert.ok(Math.abs(vortex.wallArea - 8) < 1e-12);
    assert.throws(() => m.vortexCriteria(mesh, { velocity: 'turn', criteria: 'swirl' }));
    const topology = m.vectorFieldTopology(mesh, { array: 'saddle' });
    assert.equal(topology.numSaddles, 1);
    assert.equal(topology.numSeparatrices, 4);
    const hodge = m.helmholtzHodge(mesh, { array: 'saddle' });
    assert.ok(Math.abs(hodge.energyExact - hodge.energy) < 1e-10);
    const dec = m.decOperators(mesh);
    assert.equal(dec.dim, 2);
    assert.equal(25 - dec.edges.length / 2 + dec.faces.length / 3, 1);
    assert.ok(Math.abs(dec.star0.reduce((a, b) => a + b) - 4) < 1e-12);
    const mortar = m.mortarInterface(mesh, mesh, { returnQuadrature: true });
    assert.ok(Math.abs(mortar.overlapArea - 4) < 1e-12);
    assert.ok(mortar.quadrature !== null);
    const steps = Array.from({ length: 9 }, (_, k) => square(k));
    const pod = m.sequencePod(steps, { field: 'wave' });
    assert.equal(pod.numModes, 2);
    assert.equal(pod.method, 'snapshots');
    const dmd = m.sequenceDmd(steps, { field: 'wave' });
    assert.equal(dmd.rank, 2);
    assert.ok(dmd.residual < 1e-10);
});

step('untangle refuses a surface', () => {
    assert.throws(() => m.untangle(cubeSurface));
});

step('morph refuses a missing displacement', () => {
    assert.throws(() => m.morph(cubeSurface, { array: 'missing' }));
});

step('laplacianEigenmodes of the cube surface', () => {
    const r = m.laplacianEigenmodes(cubeSurface, { numModes: 4 });
    assert.ok(r.converged);
    assert.equal(r.eigenvalues.length, 4);
    assert.equal(r.eigenvalues[0], 0);
    assert.ok('laplacian:modes' in r.mesh.point_data);
    assert.throws(() => m.laplacianEigenmodes(cubeSurface, { numModes: 9 }));
});

step('registerRigid of the cube onto itself', () => {
    const r = m.registerRigid(cubeSurface, cubeSurface);
    assert.ok(r.converged);
    assert.equal(r.matrix.length, 16);
    assert.ok(Math.abs(r.matrix[0] - 1) < 1e-12 && Math.abs(r.matrix[3]) < 1e-12);
    assert.throws(() => m.registerRigid(cubeSurface, cubeSurface, { method: 'affine' }));
});

step('alignment beyond local ICP (roadmap 7.3)', () => {
    const a = m.registerRigid(cubeSurface, cubeSurface, { initial: 'auto', symmetricCheck: true });
    assert.equal(a.candidateRms.length, 24);
    assert.ok(a.chosenCandidate >= 0 && a.warnings.length >= 1);
    assert.throws(() => m.registerRigid(cubeSurface, cubeSurface, { initial: 'guess' }));
    const l = m.registerLandmarks([0, 0, 0, 1, 0, 0, 0, 2, 0], [1, 2, 3, 2, 2, 3, 1, 4, 3]);
    assert.ok(Math.abs(l.matrix[3] - 1) < 1e-12 && l.rms < 1e-12);
    assert.throws(() => m.registerLandmarks([0, 0, 0, 1, 0, 0], [0, 0, 0, 1, 0, 0]));
    const p = m.findSymmetryPlane(cubeSurface);
    assert.ok(p.share > 0.9 && p.normal.length === 3);
    const al = m.autoAlign(cubeSurface);
    assert.equal(al.mode, 'face');
    assert.equal(al.matrix.length, 16);
    const d = m.deviation(cubeSurface, { reference: cubeSurface, register: true });
    assert.ok(d.registered && d.matrix.length === 16);
});

step('estimateNormals of the cube corners', () => {
    const r = m.estimateNormals(cubeSurface, { k: 3 });
    assert.equal(r.numDegenerate, 0);
    assert.equal(r.numComponents, 1);
    assert.ok('normals' in r.mesh.point_data);
    assert.throws(() => m.estimateNormals(cubeSurface, { orientation: 'inward' }));
});

step('remeshQuads is refused by name: no quad remesher runs in WebAssembly', () => {
    const tri = {
        points: new Float64Array([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1]),
        dim: 3,
        cells: [{ type: 'triangle', data: new Int32Array([0, 2, 1, 0, 1, 3, 1, 2, 3, 0, 3, 2]), nodesPerCell: 3 }],
    };
    assert.throws(() => m.remeshQuads(tri), /quad remesher|QuadriFlow/);
    assert.throws(() => m.remeshQuads(tri, { noSuchOption: 1 }), /noSuchOption/);
});

step('cutLevelSet and cutQuadrature: CutCells, or refused by name', () => {
    const plane = { planes: [[[0.3, 0, 0], [1, 0, 0]]] };
    // The full artifact links CutCells (build-wasm-deps.sh --full); the lean
    // one refuses by name.
    assert.equal(m.hasCutcells(), requested.startsWith('full'));
    if (!m.hasCutcells()) {
        assert.throws(() => m.cutLevelSet(cubeSurface, plane), /CutCells/);
        assert.throws(() => m.cutQuadrature(cubeSurface, plane), /CutCells/);
        return;
    }
    // The cube's skin where x < 0.3: four strips of 0.3 and the face x = 0;
    // the interface is the square loop around it.
    const r = m.cutLevelSet(cubeSurface, plane);
    assert.ok(Math.abs(r.measure - 2.2) < 1e-12, r.measure);
    const q = m.cutQuadrature(cubeSurface, { ...plane, selection: 'plane0 = 0' });
    assert.ok(Math.abs(q.sumWeights - 4) < 1e-12, q.sumWeights);
});

step('reconstructSurface of a sphere cloud', () => {
    const cloud = m.spherePoints(800);
    const r = m.reconstructSurface(cloud);
    assert.ok(r.estimatedNormals);
    assert.equal(r.numComponents, 1);
    assert.ok(r.numTriangles > 0);
    assert.equal(r.mesh.cells[0].type, 'triangle');
    assert.throws(() => m.reconstructSurface(cloud, { k: 0 }));
    assert.throws(() => m.reconstructSurface(cloud, { estimateNormals: false }));
    const closed = m.reconstructSurface(cloud, { method: 'screened_poisson', depth: 6 });
    assert.ok(closed.depth > 0 && closed.depth <= 6 && closed.numLeaves > 0);
    assert.ok('reconstruct:density' in closed.mesh.point_data);
    const balls = m.reconstructSurface(cloud, { method: 'ball_pivoting' });
    assert.equal(balls.radii.length, 3);
    assert.deepEqual(Array.from(balls.mesh.points), Array.from(cloud.points));
    assert.throws(() => m.reconstructSurface(cloud, { method: 'poisson' }));
});

step('convexHull and delaunay2d of the cube corners', () => {
    const h = m.convexHull(cubeSurface);
    assert.equal(h.numVertices, 8);
    assert.equal(h.numFacets, 12);
    assert.ok(Math.abs(h.volume - 1) < 1e-12);
    assert.equal(m.convexHull(cubeSurface, { dimension: 2 }).numVertices, 4);
    assert.equal(m.delaunay2d(cubeSurface).numTriangles, 2);
    const fine = m.delaunay2d(cubeSurface, { maxSize: 0.3 });
    assert.ok(fine.numAdded > 0 && fine.longestEdge <= 0.3 + 1e-12);
    const tets = m.delaunay3d(cubeSurface);
    assert.ok(Math.abs(tets.volume - 1) < 1e-12);
    assert.equal(tets.numOpenEdges, 0);
    assert.throws(() => m.delaunay3d(cubeSurface, { bogus: 1 }), /bogus/);
    assert.throws(() => m.convexHull(cubeSurface, { dimension: 5 }));
});

step('convertCoordinates about the cube centre', () => {
    const r = m.convertCoordinates(cubeSurface, { system: 'spherical', origin: [0.5, 0.5, 0.5] });
    assert.equal(r.numSingular, 0);
    assert.ok('coords:spherical' in r.mesh.point_data);
    assert.throws(() => m.convertCoordinates(cubeSurface, { axis: [0, 0, 0] }));
});

step('geodesicDistance from a cube corner', () => {
    const r = m.geodesicDistance(cubeSurface, 0);
    assert.equal(r.numSources, 1);
    assert.equal(r.numUnreached, 0);
    assert.ok(r.converged);
    assert.ok(r.maxDistance > 1.8 && r.maxDistance < 2.6);
    assert.ok('geodesic:distance' in r.mesh.point_data);
    assert.throws(() => m.geodesicDistance(cubeSurface, []));
});

step('intrinsicDelaunay flips the long edge of a kite', () => {
    // Two obtuse triangles across their long edge.
    const kite = {
        points: new Float64Array([-1, 0, 0, 1, 0, 0, 0, 0.1, 0, 0, -0.1, 0]),
        dim: 3,
        cells: [{ type: 'triangle', data: new Int32Array([0, 1, 2, 1, 0, 3]), nodesPerCell: 3 }],
        point_data: {},
        cell_data: {},
        field_data: {},
    };
    const r = m.intrinsicDelaunay(kite);
    assert.equal(r.numFlips, 1);
    assert.equal(r.numNegativeBefore, 1);
    assert.equal(r.numNegativeAfter, 0);
    assert.ok(r.converged);
    const op = m.meshOperator(kite, { intrinsicDelaunay: true });
    assert.deepEqual(op.values, r.laplacian.values);
    assert.throws(() => m.meshOperator(kite, { kind: 'gradient', intrinsicDelaunay: true }));
    const d = m.geodesicDistance(cubeSurface, 0, { intrinsicDelaunay: true });
    assert.ok(d.converged && d.maxDistance > 1.8 && d.maxDistance < 2.6);
});

step('parameterize a closed cube', () => {
    const r = m.parameterize(cubeSurface);
    assert.ok(r.numCharts >= 2);
    assert.equal(r.numFlipped, 0);
    assert.ok(r.numSeamPoints > 0);
    assert.ok('uv' in r.mesh.point_data);
    assert.throws(() => m.parameterize(cubeSurface, { maxStretch: 0.5 }));
    const slim = m.parameterize(cubeSurface, { method: 'slim', packMethod: 'skyline' });
    assert.equal(slim.numFlipped, 0);
    assert.ok(slim.distortion >= 1 - 1e-9);
    assert.throws(() => m.parameterize(cubeSurface, { method: 'abf' }));
});

step('deformArap and deformCage move a cube', () => {
    // Three corners pushed one along x: the rest follows whole.
    const p = Array.from(cubeSurface.points);
    const handlePoints = [0, 1, 3];
    const handlePositions = handlePoints.flatMap((i) => [p[3 * i] + 1, p[3 * i + 1], p[3 * i + 2]]);
    const r = m.deformArap(cubeSurface, { handlePoints, handlePositions, maxIterations: 200 });
    assert.equal(r.numHandles, 3);
    assert.equal(r.numNodesMoved, 8);
    assert.ok(Math.abs(r.maxDisplacement - 1) < 1e-6 && r.energy < 1e-10);
    assert.throws(() => m.deformArap(cubeSurface, {}));
    for (const coordinates of ['mean_value', 'green']) {
        const c = m.deformCage(cubeSurface, cubeSurface, r.mesh, { coordinates });
        assert.equal(c.numNodesMoved, 8);
        assert.equal(c.numOutside, 0);
    }
    assert.throws(() => m.deformCage(cubeSurface, cubeSurface, r.mesh, { coordinates: 'x' }));
});

step('tile returns a tileset', () => {
    const r = m.tile(cubeSurface, { maxTriangles: 4, upAxis: 'y' });
    assert.equal(r.numTriangles, 12);
    assert.ok(r.numTiles > 1 && r.numLevels >= 2 && r.warnings.length === 0);
    assert.equal(r.files.length, r.numTiles + 1);
    assert.equal(r.files[0].path, 'tileset.json');
    const doc = JSON.parse(new TextDecoder().decode(r.files[0].bytes));
    assert.equal(doc.asset.version, '1.1');
    const root = r.files.find((f) => f.path === doc.root.content.uri);
    assert.equal(new TextDecoder().decode(root.bytes.slice(0, 4)), 'glTF');
    assert.equal(r.files.reduce((sum, f) => sum + f.bytes.length, 0), r.numBytes);
    assert.throws(() => m.tile(cubeSurface, { arrays: ['nope'] }), /nope/);
    assert.throws(() => m.tile(cubeSurface, { upAxis: 'up' }), /up axis/);
    assert.throws(() => m.tile(cubeSurface, { depth: 2 }), /depth/);
});

step('multiscaleGraph', () => {
    const g = m.multiscaleGraph(cubeSurface, { numLevels: 1, worldRadius: 1.1 });
    assert.equal(g.levels.length, 2);
    const [fine, coarse] = g.levels;
    assert.equal(fine.pointDim, 3);
    assert.equal(fine.edgeIndex.length, 2 * 2 * 18);
    assert.equal(fine.edgeFeatures.length, 4 * 2 * 18);
    assert.equal(fine.indptr[8], fine.weights.length);
    assert.equal(coarse.points.length, 3 * fine.ids.length);
    assert.equal(coarse.ids, null);
    assert.equal(g.worldEdgeIndex.length, 0); // every pair that near has an edge
    assert.throws(() => m.multiscaleGraph(cubeSurface, { coarsening: 'random' }), /unknown/);
});

step('adjacency and writeGraph', () => {
    const g = m.adjacency(cubeSurface);
    assert.equal(g.indptr.length, 9);
    assert.equal(g.indptr[8], 2 * 18); // 12 edges + 6 face diagonals
    assert.equal(m.adjacency(cubeSurface, 'cell').indptr.length, 12 + 1);
    assert.throws(() => m.adjacency(cubeSurface, 'edge'));
    const s = m.writeGraph(cubeSurface, '/cube.graph');
    assert.equal(s.format, 'metis');
    assert.equal(s.numEdges, 18);
    const text = new TextDecoder().decode(m.FS.readFile('/cube.graph'));
    assert.ok(text.startsWith('8 18\n'));
    assert.equal(m.writeGraph(cubeSurface, '/cube.grf').format, 'scotch');
    assert.throws(() => m.writeGraph(cubeSurface, '/cube.txt'));
});

step('tessellate: curved tetra10 + quad9, pass-through line', () => {
    // A straight-sided tetra10 (points 0-9), a slightly bowed quad9
    // (points 10-18) and a pass-through line. levels 2 is 2^2 = 4 divisions per
    // tetra edge (64 tets, 35 lattice points, 4 * 16 boundary facets) and 2 per
    // quad axis (8 triangles, 9 points); the counts match the numpy twin.
    const tc = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]];
    const tetEdges = [[0, 1], [1, 2], [0, 2], [0, 3], [1, 3], [2, 3]];
    const curvedMesh = {
        points: new Float64Array([
            ...tc.flat(),
            ...tetEdges.flatMap(([a, b]) => tc[a].map((x, k) => (x + tc[b][k]) / 2)),
            2, 0, 0, 3, 0, 0, 3, 1, 0, 2, 1, 0,
            2.5, -0.2, 0, 3, 0.5, 0, 2.5, 1, 0, 2, 0.5, 0, 2.5, 0.5, 0,
        ]),
        dim: 3,
        cells: [
            { type: 'line', data: new Int32Array([0, 1]), nodesPerCell: 2 },
            { type: 'tetra10', data: Int32Array.from({ length: 10 }, (_, i) => i), nodesPerCell: 10 },
            { type: 'quad9', data: Int32Array.from({ length: 9 }, (_, i) => 10 + i), nodesPerCell: 9 },
        ],
        point_data: { t: Float64Array.from({ length: 19 }, (_, i) => i) },
        cell_data: {},
        field_data: {},
    };
    const ts = m.tessellate(curvedMesh);
    assert.equal(ts.numSourcePoints, 19);
    assert.equal(ts.numSourceCells, 3);
    assert.equal(ts.numCurvedSourceCells, 2);
    assert.equal(ts.numPassThroughSourceCells, 1);
    assert.equal(ts.numPoints, 44);
    assert.equal(ts.numCells, 73);
    assert.equal(ts.numBoundaryFacets, 64);
    assert.equal(ts.numInteriorFacets, 96);
    assert.equal(ts.numFacetsWithBadCount, 0);
    assert.deepEqual(ts.mesh.cells.map((c) => c.type), ['line', 'triangle', 'tetra']);
    assert.equal(ts.mesh.points.length, 44 * 3);
    const tsSource = Array.from(ts.mesh.point_data['tessellate:source_point'], Number);
    assert.equal(tsSource.length, 44);
    assert.deepEqual(tsSource.slice(0, 9), [0, 1, 2, 3, 10, 11, 12, 13, -1]);
    assert.equal(tsSource.filter((s) => s >= 0).length, 8);
    assert.ok(ts.mesh.cell_data['tessellate:source_cell']);
    assert.ok(ts.mesh.cell_data['tessellate:sub_index']);
    assert.deepEqual(Array.from(ts.mesh.point_data.t.slice(0, 8)), [0, 1, 2, 3, 10, 11, 12, 13]);
    assert.equal(ts.mesh.point_data['tessellate:stencil'], undefined);
    const tsStencil = m.tessellate(curvedMesh, 2, true, false, true);
    assert.equal(tsStencil.mesh.point_data['tessellate:stencil'].length, 44 * 27);
    assert.equal(tsStencil.mesh.point_data['tessellate:weights'].length, 44 * 27);
    assert.equal(tsStencil.mesh.point_data_components['tessellate:stencil'], 27);
    assert.equal(tsStencil.mesh.point_data.t, undefined);
    const tsFlat = m.tessellate(curvedMesh, 2, false);
    assert.equal(tsFlat.numCurvedSourceCells, 0);
    assert.equal(tsFlat.numPassThroughSourceCells, 3);
    assert.deepEqual(tsFlat.mesh.cells.map((c) => c.type), ['line', 'tetra10', 'quad9']);
    assert.throws(() => m.tessellate(curvedMesh, -1), /levels/);
    assert.throws(() => m.tessellate(curvedMesh, 1.5), /levels/);
});

step('curved, swept and hex-dominant meshes (roadmap 16)', () => {
    const rect = m.rectangle([3, 2]);
    const s = m.sweepPath(rect, [[0, 0, 0], [0, 0, 1], [0, 0, 2]]);
    assert.equal(s.numHexahedra, 12);
    assert.equal(s.length, 2);
    assert.throws(() => m.sweepPath(rect, [[0, 0, 0]]), /sweep_path/);
    assert.throws(() => m.sweepPath(rect, [[0, 0, 0], [0, 0, 1]], { bogus: 1 }), /bogus/);
    const top = { ...rect, points: Float64Array.from(rect.points, (x, i) => (i % 3 === 2 ? 1 : x)) };
    const l = m.loft([rect, top], { subdivisionsPerSpan: 2 });
    assert.equal(l.numLayers, 2);
    assert.throws(() => m.loft([rect, top], { interpolation: 'cubic' }), /interpolation/);
    const q = m.cleanQuads(rect);
    assert.equal(q.numDoublets, 0);
    assert.equal(q.minQualityAfter, 1);
    assert.throws(() => m.sweepHex(rect), /source/);
    const box = m.box([3, 3, 3]);
    const p = m.pillowHex(box);
    assert.equal(p.numPillows, 54);
    assert.equal(p.numMultiFaceAfter, 0);
    const tets = m.box([2, 2, 2], null, null, 'tetra', 2);
    assert.equal(m.checkCurvedJacobian(tets).numValid, 48);
    const u = m.untangleCurved(tets, { frozen: [0, 1] });
    assert.equal(u.numInvalidAfter, 0);
    assert.throws(() => m.untangleCurved(tets, { target: 1 }), /target/);
});

step('extrude, revolve and mirror (roadmap 3.1.2, 3.1.3, 3.2.5)', () => {
    const rect = m.rectangle([3, 2]);
    const e = m.extrude(rect, { numLayers: 4 });
    assert.equal(e.numHexahedra, 24);
    assert.equal(e.mesh.points.length, m.box([3, 2, 4]).points.length);
    assert.ok(e.mesh.regions.some((r) => r.name === 'top' && r.kind === 'side'));
    assert.throws(() => m.extrude(rect, { direction: [0, 1, 0] }), /parallel/);
    assert.throws(() => m.extrude(rect, { bogus: 1 }), /bogus/);
    const v = m.revolve(rect, { numLayers: 8 });
    assert.equal(v.full, true);
    assert.equal(v.numOnAxis, 3);
    assert.equal(v.numWedges, 16);
    assert.throws(() => m.revolve(rect, { numLayers: 2 }), /3 steps/);
    const box = m.box([2, 2, 2], null, null, 'tetra');
    const mr = m.mirror(box);
    assert.equal(mr.numFlippedCells, 48);
    const k = m.mirror(box, { keepOriginal: true });
    assert.equal(k.numPointsOnPlane, 9);
    assert.equal(k.mesh.points.length, (2 * 27 - 9) * 3);
    assert.throws(() => m.mirror(box, { normal: [0, 0, 0] }), /normal/);
});

step('findIntersections and thickness (roadmap 3.1.2, 3.1.4)', () => {
    const a = m.icosaSphere(1, 3);
    const b = m.icosaSphere(1, 3, [1, 0, 0]);
    const one = m.findIntersections(a);
    assert.equal(one.clean, true);
    assert.equal(one.other, null);
    const two = m.findIntersections(a, { other: b });
    assert.ok(two.numPairs > 0);
    assert.equal(two.pairs.length, 2 * two.numPairs);
    assert.ok(two.segments.points.length > 0);
    assert.throws(() => m.findIntersections(a, { bogus: 1 }), /bogus/);
    const t = m.thickness(a);
    assert.equal(t.direction, 'inward');
    assert.equal(t.numMissed, 0);
    assert.ok(Math.abs(t.min - 2) < 0.05);
    assert.throws(() => m.thickness(a, { direction: 'sideways' }), /direction/);
    const ts = m.thickness(a, { method: 'cone', coneAngle: 20, coneRays: 8, twoSided: true });
    assert.equal(ts.method, 'cone');
    assert.ok(ts.p2 <= ts.p95);
    assert.throws(() => m.thickness(a, { method: 'laser' }), /method/);
    const ch = m.slice(a, [0, 0, 0.1], [0, 0, 1], false, { chain: true });
    assert.ok('section:chain' in ch.cell_data);
    const ss = m.sections(a, [0, 0, 1], [-0.5, 0.5]);
    assert.ok('section:offset' in ss.cell_data);
    const fc = m.fitCurves(ch);
    assert.equal(fc.numCircles, 1);
    assert.equal(fc.pieces[0].type, 'circle');
    const sil = m.silhouette(a, { clearance: 0.05 });
    assert.equal(sil.numLoops, 1);
    assert.equal(sil.numHoles, 0);
    assert.ok('section:chain' in sil.mesh.cell_data);
    assert.throws(() => m.silhouette(a, { arcSegments: 2 }), /arc_segments/);
});

step('deviation (roadmap 7.4)', () => {
    const ref = m.icosaSphere(1, 3);
    const scan = m.icosaSphere(1.01, 3);
    const d = m.deviation(scan, { reference: ref, tolerance: 0.02 });
    assert.ok(Math.abs(d.mean - 0.01) < 1e-9);
    assert.equal(d.shareWithin, 1);
    assert.equal(d.histogramCounts.length, 20);
    const p = m.deviation(scan, { primitive: { type: 'sphere', params: [0, 0, 0, 0, 0, 0, 1, 0, 0, 0] } });
    assert.ok(Math.abs(p.mean - 0.01) < 1e-12);
    assert.throws(() => m.deviation(scan, { bogus: 1 }), /bogus/);
    assert.throws(() => m.deviation(scan), /reference/);
    const g = m.deviationRegions(d.mesh, { tolerance: 0.005 });
    assert.equal(g.numExcess, 1);
    assert.equal(g.regions[0].name, 'deviation:excess_0');
    const e = m.exaggerate(d.mesh, { scale: 20 });
    assert.ok(e.numMoved > 0);
    const c = m.colorize(d.mesh, { field: 'deviation:distance', steps: 4 });
    assert.equal(c.location, 'point');
});

step('selectRegion writes one named region', () => {
    const box = m.box([2, 2, 2], [2, 2, 2]);
    const left = m.selectRegion(box, 'left', {
        kind: 'side', box: [-1, -1, -1, 1e-9, 3, 3],
    });
    assert.equal(left.numCandidates, 24);
    assert.equal(left.numSelected, 4);
    assert.equal(left.numGrown, -1);
    assert.ok(left.mesh.regions.some(r => r.name === 'left' && r.kind === 'side'));
    const top = m.selectRegion(box, 'top', { kind: 'side', seed: [1, 1, 5] });
    assert.equal(top.numGrown, 4);
    const half = m.selectRegion(box, 'half', {
        plane: [1, 0, 0, 1, 0, 0], mode: 'centroid', quality: ['scaled_jacobian', '>', 0.5],
    });
    assert.equal(half.numSelected, 4);
    assert.throws(() => m.selectRegion(box, 'none'), /criterion/);
    assert.throws(() => m.selectRegion(box, 'x', { bogus: 1 }), /bogus/);
});

step('findInterface, contactPairs and splitInterface', () => {
    const parts = {
        points: new Float64Array([
            0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -1,
        ]),
        dim: 3,
        cells: [{
            type: 'tetra',
            data: new Int32Array([0, 1, 2, 3, 0, 2, 1, 4]),
            nodesPerCell: 4,
        }],
        regions: [
            { name: 'upper', kind: 'cell', dim: 3, tag: -1, entries: new Int32Array([0]) },
            { name: 'lower', kind: 'cell', dim: 3, tag: -1, entries: new Int32Array([1]) },
            { name: 'slave', kind: 'point', dim: -1, tag: -1, entries: new Int32Array([0]) },
            { name: 'cut', kind: 'side', dim: -1, tag: -1, entries: new Int32Array([0, 3]) },
        ],
    };
    const found = m.findInterface(parts, 'upper', 'lower');
    assert.equal(found.report.numPairs, 1);
    assert.equal(found.report.sideA.length, 1);
    assert.equal(found.mesh.cells[0].type, 'triangle');

    const pairs = m.contactPairs(parts, 'slave', 'lower', { tolerance: 10 });
    assert.equal(pairs.slavePoint.length, 1);
    assert.equal(pairs.masterCell[0], 1);
    assert.equal(pairs.unmatched.length, 0);

    const split = m.splitInterface(parts, 'cut', { addCohesive: true });
    assert.equal(split.report.numDuplicatedPoints, 3);
    assert.equal(split.report.numCohesiveCells, 1);
    assert.equal(split.mesh.cells[1].type, 'wedge');
});

step('createMcpServer: messages, MEMFS tools and a JavaScript tool', () => {
    m.FS.mkdirTree('/mcp');
    const server = m.createMcpServer({ root: '/mcp', name: 'app' });
    const ask = (method, params) =>
        JSON.parse(server.handle({ jsonrpc: '2.0', id: 1, method, params })).result;
    const call = (name, args) => ask('tools/call', { name, arguments: args });
    assert.equal(ask('initialize', {}).serverInfo.name, 'app');
    assert.equal(
        server.handle('{"jsonrpc":"2.0","method":"notifications/initialized"}'), null);
    assert.ok(ask('tools/list', {}).tools.length > 150);

    const ball = call('icosa_sphere', { output_path: 'ball.vtk', subdivisions: 1 });
    assert.ok(!ball.isError, ball.content[0].text);
    assert.equal(m.readMesh('/mcp/ball.vtk').points.length, 3 * 42);
    assert.equal(call('info', { input_path: 'ball.vtk' }).structuredContent.num_points, 42);
    assert.ok(call('info', { input_path: '../ball.vtk' }).isError);

    server.addTool('selection', 'What is selected.',
        { type: 'object', properties: { n: { type: 'integer' } }, required: ['n'] },
        ({ n }) => ({ ids: Array.from({ length: n }, (_, i) => i) }));
    server.addTool('broken', '', null, () => { throw new Error('no selection'); });
    assert.deepEqual(call('selection', { n: 3 }).structuredContent, { ids: [0, 1, 2] });
    assert.ok(call('selection', {}).isError);
    const broken = call('broken', {});
    assert.ok(broken.isError && broken.content[0].text.includes('no selection'));
    assert.throws(() => server.addTool('info', '', null, () => 0), /already/);
    server.free();
    server.free();
    assert.throws(() => server.handle('{}'), /already-freed/);
    assert.throws(() => m.createMcpServer({ tools: ['no_such_tool'] }), /no_such_tool/);
    assert.throws(() => m.createMcpServer({ root: '' }), /root is empty/);
});

if (failed) {
    console.error('\nSMOKE TEST FAILED');
    process.exit(1);
}
console.log('\nSMOKE TEST PASSED');
