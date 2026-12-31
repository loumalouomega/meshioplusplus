import assert from 'node:assert/strict';
import { test } from 'node:test';

import { MeshoptEncoder } from 'meshoptimizer/encoder';
import { decoderReady, parseTile, readGlb } from '../../../src/viewer/src/tiles/glb.ts';
import { compose, maxScale, multiply, transformPoint } from '../../../src/viewer/src/tiles/matrix.ts';
import { folderSource, parseTileset, urlSource, volumeBounds } from '../../../src/viewer/src/tiles/tileset.ts';
import {
    adaptError,
    distanceTo,
    inView,
    makeView,
    screenSpaceError,
    selectEvictions,
    selectTiles,
} from '../../../src/viewer/src/tiles/traversal.ts';

const close = (a, b, eps = 1e-9) => a.forEach((v, i) => assert.ok(Math.abs(v - b[i]) < eps, `${a} vs ${b}`));

// --- a small GLB writer ----------------------------------------------------------- //

/** Pack typed arrays into buffer views and wrap the JSON around them. */
function glb(json, arrays) {
    const views = [];
    const chunks = [];
    let at = 0;
    for (const a of arrays) {
        const bytes = Buffer.from(a.buffer, a.byteOffset, a.byteLength);
        views.push({ buffer: 0, byteOffset: at, byteLength: bytes.length });
        const pad = Buffer.alloc((8 - (bytes.length % 8)) % 8);
        chunks.push(bytes, pad);
        at += bytes.length + pad.length;
    }
    const doc = { asset: { version: '2.0' }, bufferViews: views, buffers: [{ byteLength: at }], ...json };
    let text = JSON.stringify(doc);
    text += ' '.repeat((4 - (text.length % 4)) % 4);
    const head = Buffer.alloc(20);
    head.writeUInt32LE(0x46546c67, 0);
    head.writeUInt32LE(2, 4);
    head.writeUInt32LE(20 + text.length + 8 + at, 8);
    head.writeUInt32LE(text.length, 12);
    head.writeUInt32LE(0x4e4f534a, 16);
    const bin = Buffer.alloc(8);
    bin.writeUInt32LE(at, 0);
    bin.writeUInt32LE(0x004e4942, 4);
    const all = Buffer.concat([head, Buffer.from(text), bin, ...chunks]);
    return all.buffer.slice(all.byteOffset, all.byteOffset + all.length);
}

const H = Math.SQRT1_2;

/** Two triangles with a scalar, a vector, and a region per triangle, as `meshioplusplus tile` writes them. */
function tile(change = () => {}) {
    const json = {
        extensionsUsed: ['EXT_mesh_features', 'EXT_structural_metadata'],
        extensions: {
            EXT_structural_metadata: {
                schema: {
                    id: 'x',
                    enums: { region: { valueType: 'UINT32', values: [{ name: 'none', value: 0 }, { name: 'inlet', value: 7 }] } },
                    classes: {
                        point: {
                            properties: {
                                t: { name: 'T (K)', type: 'SCALAR', componentType: 'FLOAT32' },
                                v: { name: 'velocity', type: 'VEC3', componentType: 'FLOAT32' },
                            },
                        },
                        cell: {
                            properties: {
                                region: { name: 'region', type: 'ENUM', enumType: 'region' },
                                p: { name: 'p', type: 'SCALAR', componentType: 'FLOAT64' },
                            },
                        },
                    },
                },
                propertyAttributes: [{ class: 'point', properties: { t: { attribute: '_T' }, v: { attribute: '_V' } } }],
                propertyTables: [{ class: 'cell', count: 2, properties: { region: { values: 5 }, p: { values: 6 } } }],
            },
        },
        scenes: [{ nodes: [0] }],
        nodes: [{ name: 'meshio++', children: [1], rotation: [-H, 0, 0, H] }, { mesh: 0 }],
        meshes: [
            {
                primitives: [
                    {
                        attributes: { POSITION: 1, _FEATURE_ID_0: 2, _T: 3, _V: 4 },
                        indices: 0,
                        extensions: {
                            EXT_mesh_features: { featureIds: [{ featureCount: 2, attribute: 0, propertyTable: 0 }] },
                            EXT_structural_metadata: { propertyAttributes: [0] },
                        },
                    },
                ],
            },
        ],
        accessors: [
            { bufferView: 0, componentType: 5123, count: 6, type: 'SCALAR' },
            { bufferView: 1, componentType: 5126, count: 6, type: 'VEC3' },
            { bufferView: 2, componentType: 5126, count: 6, type: 'SCALAR' },
            { bufferView: 3, componentType: 5126, count: 6, type: 'SCALAR' },
            { bufferView: 4, componentType: 5126, count: 6, type: 'VEC3' },
        ],
    };
    const arrays = [
        Uint16Array.of(0, 1, 2, 3, 4, 5),
        Float32Array.of(0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0),
        Float32Array.of(0, 0, 0, 1, 1, 1),
        Float32Array.of(1, 2, 3, 4, 5, 6),
        Float32Array.from({ length: 18 }, (_, i) => i),
        Uint32Array.of(0, 7),
        Float64Array.of(1.5, -2.5),
    ];
    change(json, arrays);
    return glb(json, arrays);
}

test('a tile is read with its fields, their full names and its regions', () => {
    const [s, ...rest] = parseTile(tile());
    assert.equal(rest.length, 0);
    assert.deepEqual([...s.indices], [0, 1, 2, 3, 4, 5]);
    assert.equal(s.positions.length, 18);
    assert.equal(s.normals, null);
    assert.deepEqual(s.pointFields.map((f) => [f.name, f.components]), [['T (K)', 1], ['velocity', 3]]);
    assert.deepEqual([...s.pointFields[0].values], [1, 2, 3, 4, 5, 6]);
    assert.deepEqual([...s.featureIds], [0, 0, 0, 1, 1, 1]);
    assert.deepEqual(s.featureFields.map((f) => f.name), ['region', 'p']);
    assert.deepEqual([...s.featureFields[0].values], [0, 7]);
    assert.equal(s.featureFields[0].labels.get(7), 'inlet');
    assert.deepEqual([...s.featureFields[1].values], [1.5, -2.5]);
    // The node's turn to Y up and 3D Tiles' turn back cancel exactly, not nearly.
    assert.deepEqual([...s.matrix], [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]);
});

test('the arrays do not hold on to the file', () => {
    const bytes = tile();
    const [s] = parseTile(bytes);
    for (const a of [s.positions, s.indices, ...s.pointFields.map((f) => f.values)]) assert.notEqual(a.buffer, bytes);
});

test('plain glTF from another tool is turned from Y up to Z up', () => {
    const [s] = parseTile(
        tile((json) => {
            json.nodes = [{ mesh: 0, translation: [10, 20, 30] }];
        })
    );
    close(transformPoint(s.matrix, [0, 0, 0]), [10, -30, 20]);
    close(transformPoint(s.matrix, [0, 1, 0]), [10, -30, 21]);
});

test('interleaved and normalised attributes are unpacked', () => {
    // x, y, z, t interleaved as floats; the vector field as normalised bytes.
    const [s] = parseTile(withStride(1, 16));
    assert.deepEqual([...s.positions.slice(3, 6)], [1, 2, 3]);
    assert.deepEqual([...s.pointFields[0].values], [100, 101, 102, 103, 104, 105]);
    assert.ok([...s.pointFields[1].values].every((v) => v === 1));
});

/** `tile()` with its vertex and index views compressed, as `compression: 'meshopt'` writes them. */
function meshoptTile(extension, change = () => {}) {
    const { json, binOffset, binLength } = readGlb(tile());
    const plain = new Uint8Array(tile(), binOffset, binLength);
    const modes = [
        ['TRIANGLES', 2],
        ['ATTRIBUTES', 12],
        ['ATTRIBUTES', 4],
        ['ATTRIBUTES', 4],
        ['ATTRIBUTES', 12],
    ];
    const arrays = json.bufferViews.map((v, i) => {
        const bytes = plain.slice(v.byteOffset, v.byteOffset + v.byteLength);
        return modes[i] ? MeshoptEncoder.encodeGltfBuffer(bytes, v.byteLength / modes[i][1], modes[i][1], modes[i][0], 0) : bytes;
    });
    // glb() lays the packed arrays out one after another; the views then point at the fallback buffer.
    const laid = arrays.reduce((all, a) => [...all, all.at(-1) + a.length + ((8 - (a.length % 8)) % 8)], [0]);
    const views = json.bufferViews.map((v, i) =>
        modes[i]
            ? {
                  buffer: 1,
                  byteOffset: v.byteOffset,
                  byteLength: v.byteLength,
                  extensions: {
                      [extension]: {
                          buffer: 0,
                          byteOffset: laid[i],
                          byteLength: arrays[i].length,
                          byteStride: modes[i][1],
                          count: v.byteLength / modes[i][1],
                          mode: modes[i][0],
                      },
                  },
              }
            : { buffer: 0, byteOffset: laid[i], byteLength: v.byteLength }
    );
    change(views, extension);
    return glb({ ...json, extensionsRequired: [extension], bufferViews: views, buffers: [{ byteLength: laid.at(-1) }, { byteLength: binLength, extensions: { [extension]: { fallback: true } } }] }, arrays);
}

test('a meshopt-compressed tile holds the values of the plain one', async () => {
    await Promise.all([decoderReady, MeshoptEncoder.ready]);
    const [plain] = parseTile(tile());
    for (const extension of ['EXT_meshopt_compression', 'KHR_meshopt_compression']) {
        const [s] = parseTile(meshoptTile(extension));
        assert.deepEqual([...s.indices], [...plain.indices]);
        assert.deepEqual([...s.positions], [...plain.positions]);
        assert.deepEqual([...s.featureIds], [...plain.featureIds]);
        assert.deepEqual(s.pointFields.map((f) => [...f.values]), plain.pointFields.map((f) => [...f.values]));
        assert.deepEqual([...s.featureFields[1].values], [1.5, -2.5]);
    }
    const bad = [
        (v, e) => (v[1].extensions[e].count = 1 << 30),
        (v, e) => (v[1].extensions[e].byteStride = 10),
        (v, e) => (v[1].extensions[e].byteLength = 1 << 20),
        (v, e) => (v[1].extensions[e].mode = 'OTHER'),
        (v, e) => (v[1].extensions[e].filter = 'COLOR'),
        (v, e) => (v[0].extensions[e].count = 5),
        (v, e) => (v[1].extensions[e].byteOffset += 1),
    ];
    for (const change of bad) assert.throws(() => parseTile(meshoptTile('EXT_meshopt_compression', change)));
});

test('what cannot be read is refused by name', () => {
    assert.throws(() => parseTile(tile((j) => (j.extensionsRequired = ['KHR_draco_mesh_compression']))), /KHR_draco/);
    assert.throws(() => parseTile(tile((j) => (j.accessors[1].sparse = {}))), /sparse/);
    assert.throws(() => parseTile(new ArrayBuffer(64)), /not a binary glTF/);
});

test('a file with bad indices or offsets throws instead of reading past its arrays', () => {
    const bad = [
        (j, a) => (a[0] = Uint16Array.of(0, 1, 2, 3, 4, 6)),
        (j) => (j.accessors[1].count = 600),
        (j) => (j.accessors[1].count = -1),
        (j) => (j.accessors[1].byteOffset = 8),
        (j) => (j.accessors[0].bufferView = 40),
        (j) => (j.accessors[3].count = 5),
        (j) => (j.nodes[1].mesh = 3),
        (j) => (j.nodes[1].children = [0]),
        (j) => (j.scenes[0].nodes = [9]),
        (j, a) => (a[2] = Float32Array.of(0, 0, 0, 1, 1, 2)),
        (j) => (j.extensions.EXT_structural_metadata.propertyTables[0].count = 1e6),
    ];
    for (const change of bad) assert.throws(() => parseTile(tile(change)), Error, String(change));
    const whole = tile();
    for (const n of [0, 11, 19, 40, whole.byteLength - 40]) assert.throws(() => parseTile(whole.slice(0, n)), Error, `cut at ${n}`);
});

/** `tile()` with a byte stride on one buffer view (written into the JSON after packing). */
function withStride(view, stride) {
    const bytes = tile((json, arrays) => {
        const mixed = new Float32Array(24);
        for (let i = 0; i < 6; i++) mixed.set([i, i * 2, i * 3, 100 + i], i * 4);
        arrays[1] = mixed;
        json.accessors[3] = { bufferView: 1, byteOffset: 12, componentType: 5126, count: 6, type: 'SCALAR' };
        arrays[4] = Uint8Array.from({ length: 18 }, () => 255);
        json.accessors[4] = { bufferView: 4, componentType: 5121, normalized: true, count: 6, type: 'VEC3' };
    });
    const { json, binOffset, binLength } = readGlb(bytes);
    const bin = Buffer.from(bytes, binOffset, binLength);
    json.bufferViews[view].byteStride = stride;
    let text = JSON.stringify(json);
    text += ' '.repeat((4 - (text.length % 4)) % 4);
    const head = Buffer.alloc(20);
    head.writeUInt32LE(0x46546c67, 0);
    head.writeUInt32LE(2, 4);
    head.writeUInt32LE(28 + text.length + binLength, 8);
    head.writeUInt32LE(text.length, 12);
    head.writeUInt32LE(0x4e4f534a, 16);
    const mid = Buffer.alloc(8);
    mid.writeUInt32LE(binLength, 0);
    mid.writeUInt32LE(0x004e4942, 4);
    const all = Buffer.concat([head, Buffer.from(text), mid, bin]);
    return all.buffer.slice(all.byteOffset, all.byteOffset + all.length);
}

// --- tileset.json ------------------------------------------------------------------- //

const box = (x, y, z, hx, hy, hz) => ({ box: [x, y, z, hx, 0, 0, 0, hy, 0, 0, 0, hz] });

/** Four quarters of [-1, 1]^2, each split again: levels 0, 1, 2. */
function quadtree(extra = {}) {
    const node = (x, y, h, level) => ({
        boundingVolume: box(x, y, 0, h, h, 0),
        geometricError: [0.4, 0.1, 0][level],
        content: { uri: `tiles/${level}/${x}_${y}.glb` },
        ...(level < 2
            ? { children: [-1, 1].flatMap((i) => [-1, 1].map((j) => node(x + (i * h) / 2, y + (j * h) / 2, h / 2, level + 1))) }
            : {}),
    });
    return { asset: { version: '1.1' }, geometricError: 3, root: { refine: 'REPLACE', ...node(0, 0, 1, 0) }, ...extra };
}

test('a tileset is read into a tree with its transforms applied', () => {
    const json = quadtree();
    json.root.transform = [2, 0, 0, 0, 0, 2, 0, 0, 0, 0, 2, 0, 100, 200, 300, 1];
    const t = parseTileset(json);
    assert.equal(t.numTiles, 21);
    assert.equal(t.numLevels, 3);
    assert.deepEqual(volumeBounds(t.root.volume), [98, 102, 198, 202, 300, 300]);
    assert.equal(t.root.geometricError, 0.8);
    assert.equal(t.root.children[0].children.length, 4);
    assert.equal(t.root.children[3].refine, 'REPLACE');
    const ids = new Set();
    const walk = (x) => (ids.add(x.id), x.children.forEach(walk));
    walk(t.root);
    assert.equal(ids.size, 21);
});

test('meshio++ tilesets are shown in the coordinates of their source', () => {
    // The root transforms `tile` writes for a mesh centred on (1, 2, 3), scaled by 10.
    const cases = {
        z: { m: [10, 0, 0, 0, 0, 10, 0, 0, 0, 0, 10, 0, 10, 20, 30, 1] },
        y: { m: [10, 0, 0, 0, 0, 0, 10, 0, 0, -10, 0, 0, 10, -30, 20, 1] },
        x: { m: [0, 0, 10, 0, -10, 0, 0, 0, 0, -10, 0, 0, -20, -30, 10, 1] },
    };
    for (const [upAxis, { m }] of Object.entries(cases)) {
        const json = quadtree({ extras: { meshioplusplus: { triangles: 5, upAxis, scale: 10 } } });
        json.root.transform = m;
        const t = parseTileset(json);
        close(transformPoint(t.root.matrix, [0.25, 0.5, 0.75]), [1.25, 2.5, 3.75], 1e-12);
        assert.ok(Math.abs(t.root.geometricError - 0.4) < 1e-12);
        assert.equal(t.triangles, 5);
    }
});

test('the field ranges come from the statistics, under the full names', () => {
    const t = parseTileset(
        quadtree({
            schema: { classes: { point: { properties: { v_: { name: 'v (m/s)' } } } } },
            statistics: {
                classes: {
                    point: { properties: { v_: { min: [0, -1, 2], max: [1, 1, 5], extras: { magnitude: { min: 0.5, max: 6 } } } } },
                    cell: { properties: { id: { min: 3, max: 9 }, name: {} } },
                },
            },
        })
    );
    const v = t.point.get('v (m/s)');
    assert.deepEqual(v.ranges.map((r) => [r.min, r.max]), [[0, 1], [-1, 1], [2, 5]]);
    assert.equal(v.magnitude.max, 6);
    assert.deepEqual([...t.cell.keys()], ['id']);
});

test('tilesets this viewer cannot show are refused by name', () => {
    const cases = [
        [(j) => (j.asset.version = '2.0'), /version 2\.0/],
        [(j) => (j.root.implicitTiling = {}), /implicit/],
        [(j) => (j.root.boundingVolume = { region: [0, 0, 0, 0, 0, 0] }), /region/],
        [(j) => (j.root.content.uri = 'a.b3dm'), /a\.b3dm/],
        [(j) => delete j.root.geometricError, /geometricError/],
        [(j) => delete j.root.boundingVolume, /bounding/],
    ];
    for (const [change, message] of cases) {
        const json = quadtree();
        change(json);
        assert.throws(() => parseTileset(json), message);
    }
    assert.throws(() => parseTileset([]), /not a 3D Tiles/);
});

// --- the camera and the traversal ----------------------------------------------------- //

const camera = (over = {}) => ({
    position: [0, 0, 10],
    focalPoint: [0, 0, 0],
    viewUp: [0, 1, 0],
    parallel: false,
    parallelScale: 1,
    viewAngle: 30,
    ...over,
});
const tileset = () => parseTileset(quadtree());

test('boxes are culled against the sides of the view, in both projections', () => {
    const at = (x, y, z) => ({ center: [x, y, z], axes: [[0.1, 0, 0], [0, 0.1, 0], [0, 0, 0.1]], radius: 0.2 });
    const persp = makeView(camera(), 200, 100);
    const half = 10 * Math.tan(Math.PI / 12);
    assert.ok(inView(at(0, 0, 0), persp));
    assert.ok(inView(at(2 * half - 0.1, 0, 0), persp));
    assert.ok(!inView(at(2 * half + 0.3, 0, 0), persp));
    assert.ok(!inView(at(0, half + 0.3, 0), persp));
    assert.ok(!inView(at(0, 0, 11), persp), 'behind the eye');
    const flat = makeView(camera({ parallel: true, parallelScale: 1 }), 200, 100);
    assert.ok(inView(at(1.9, 0.9, 0), flat));
    assert.ok(!inView(at(2.3, 0, 0), flat));
    assert.ok(!inView(at(0, 1.3, 0), flat));
});

test('the screen-space error is what the error measures on screen', () => {
    const t = tileset().root;
    const h = 600;
    const view = makeView(camera(), 800, h);
    // The visible height at distance 10 is 20 tan(15 degrees).
    assert.ok(Math.abs(screenSpaceError(t, view) - (0.4 * h) / (20 * Math.tan(Math.PI / 12))) < 1e-9);
    const flat = makeView(camera({ parallel: true, parallelScale: 2 }), 800, h);
    assert.ok(Math.abs(screenSpaceError(t, flat) - (0.4 * h) / 4) < 1e-9);
    // On the surface everything needs refining, except what is exact already.
    const inside = makeView(camera({ position: [0.1, 0.1, 0], focalPoint: [1, 0, 0] }), 800, h);
    assert.equal(screenSpaceError(t, inside), Infinity);
    let leaf = t;
    while (leaf.children.length) leaf = leaf.children[0];
    assert.equal(screenSpaceError(leaf, inside), 0);
});

test('distances to boxes, flat ones included', () => {
    const cube = { center: [0, 0, 0], axes: [[1, 0, 0], [0, 1, 0], [0, 0, 1]], radius: 1.8 };
    assert.equal(distanceTo(cube, [0.5, -0.5, 1]), 0);
    assert.ok(Math.abs(distanceTo(cube, [3, 0, 0]) - 2) < 1e-12);
    assert.ok(Math.abs(distanceTo(cube, [2, 2, 2]) - Math.sqrt(3)) < 1e-12);
    const plate = { ...cube, axes: [[1, 0, 0], [0, 1, 0], [0, 0, 0]] };
    assert.ok(Math.abs(distanceTo(plate, [0, 0, 4]) - 4) < 1e-12);
    assert.ok(Math.abs(distanceTo(plate, [4, 0, 4]) - 5) < 1e-12);
});

/** Load everything asked for until the selection is stable. */
function converge(root, view, maxError, loaded = new Set()) {
    const state = (t) => (loaded.has(t.id) ? 'ready' : 'absent');
    for (let i = 0; i < 20; i++) {
        const s = selectTiles(root, view, maxError, state);
        if (!s.fetch.length) return s;
        for (const t of s.fetch) loaded.add(t.id);
    }
    throw new Error('did not converge');
}

test('a far view is one tile, and a near one only refines what it sees', () => {
    const { root } = tileset();
    const far = converge(root, makeView(camera({ position: [0, 0, 100] }), 800, 600), 8);
    assert.deepEqual(far.draw.map((t) => t.id), [root.id]);

    const close = makeView(camera({ position: [0.75, 0.75, 0.3], focalPoint: [0.75, 0.75, 0] }), 600, 600);
    const near = converge(root, close, 1);
    assert.ok(near.draw.every((t) => t.depth === 2));
    assert.ok(near.draw.length < 16, 'the tiles out of view are left out');
    // The ancestors stay, so zooming out has something to show at once.
    assert.ok(near.keep.includes(root));
});

test('the parent stays on screen until all its visible children are there', () => {
    const { root } = tileset();
    const view = makeView(camera({ position: [0, 0, 3] }), 800, 800);
    const loaded = new Set([root.id]);
    const state = (t) => (loaded.has(t.id) ? 'ready' : 'absent');
    let s = selectTiles(root, view, 20, state);
    assert.deepEqual(s.draw, [root]);
    assert.equal(s.fetch.length, 4);
    for (const t of s.fetch.slice(0, 3)) loaded.add(t.id);
    s = selectTiles(root, view, 20, state);
    assert.deepEqual(s.draw, [root], 'three of four would leave a hole');
    loaded.add(s.fetch[0].id);
    s = selectTiles(root, view, 20, state);
    assert.equal(s.draw.length, 4);
    assert.ok(!s.draw.includes(root));
});

test('every selection covers the view exactly once, whatever is loaded', () => {
    const { root } = tileset();
    const all = [];
    const walk = (t, parents) => (all.push({ t, parents }), t.children.forEach((c) => walk(c, [...parents, t])));
    walk(root, []);
    let seed = 7;
    const random = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
    for (let trial = 0; trial < 300; trial++) {
        // Any set closed under "the parent is loaded" can occur.
        const loaded = new Set([root.id]);
        for (const { t, parents } of all) if (random() < 0.7 && parents.every((p) => loaded.has(p.id))) loaded.add(t.id);
        const eye = [random() * 2 - 1, random() * 2 - 1, 0.2 + random() * 3];
        const view = makeView(camera({ position: eye, focalPoint: [random() - 0.5, random() - 0.5, 0] }), 900, 600);
        const { draw } = selectTiles(root, view, 4, (t) => (loaded.has(t.id) ? 'ready' : 'absent'));
        for (const { t, parents } of all.filter((x) => !x.t.children.length)) {
            if (!inView(t.volume, view)) continue;
            const covering = [...parents, t].filter((x) => draw.includes(x));
            assert.equal(covering.length, 1, `leaf ${t.id} is covered ${covering.length} times`);
        }
    }
});

test('the worst errors are fetched first, and a failed tile is not asked for again', () => {
    const json = quadtree();
    json.root.children[2].geometricError = 0.3;
    const { root } = parseTileset(json);
    const view = makeView(camera({ position: [0, 0, 2.5] }), 800, 800);
    const loaded = new Set([root.id, ...root.children.map((c) => c.id)]);
    let s = selectTiles(root, view, 1, (t) => (loaded.has(t.id) ? 'ready' : 'absent'));
    assert.deepEqual(new Set(s.fetch.slice(0, 4)), new Set(root.children[2].children));

    const broken = root.children[2].children[0].id;
    const state = (t) => (t.id === broken ? 'failed' : loaded.has(t.id) ? 'ready' : 'absent');
    s = selectTiles(root, view, 1, state);
    assert.ok(!s.fetch.some((t) => t.id === broken));
    for (const t of s.fetch) loaded.add(t.id);
    s = selectTiles(root, view, 1, state);
    assert.equal(s.fetch.length, 0);
    assert.ok(s.draw.includes(root.children[2]), 'the parent stands in for it');
    assert.ok(!s.draw.includes(root.children[2].children[1]));
});

test('additive tiles are drawn together with their children', () => {
    const json = quadtree();
    json.root.refine = 'ADD';
    const { root } = parseTileset(json);
    const s = converge(root, makeView(camera({ position: [0, 0, 1] }), 800, 800), 1);
    assert.ok(s.draw.includes(root));
    assert.ok(s.draw.some((t) => t.depth === 2));
});

test('eviction drops the least recently used and never what is in use', () => {
    const tiles = [
        { id: 1, bytes: 40, used: 5 },
        { id: 2, bytes: 40, used: 1 },
        { id: 3, bytes: 40, used: 3 },
        { id: 4, bytes: 40, used: 0 },
    ];
    assert.deepEqual(selectEvictions(tiles, new Set([4]), 200), []);
    assert.deepEqual(selectEvictions(tiles, new Set([4]), 100), [2, 3]);
    assert.deepEqual(selectEvictions(tiles, new Set([1, 2, 3, 4]), 10), []);
});

test('the allowed error settles at a level the budget can hold', () => {
    // A surface's memory goes with the inverse square of the error allowed.
    for (const full of [0.5, 1.01, 3, 40, 1000]) {
        let factor = 1;
        for (let i = 0; i < 60; i++) factor = adaptError(factor, full / factor ** 2, 1);
        const used = full / factor ** 2;
        assert.ok(used <= 1, `${full}: ${used}`);
        assert.equal(adaptError(factor, used, 1), factor, `${full} is stable`);
        // Zooming away gives the detail back.
        for (let i = 0; i < 60; i++) factor = adaptError(factor, 0.01, 1);
        assert.equal(factor, 1);
    }
});

// --- sources ---------------------------------------------------------------------------- //

test('a folder source finds the outermost tileset and stays inside the folder', async () => {
    const file = (path, text) => ({ webkitRelativePath: path, name: path.split('/').pop(), arrayBuffer: async () => new TextEncoder().encode(text).buffer });
    const files = [
        file('my model/inner/tileset.json', 'inner'),
        file('my model/tileset.json', 'outer'),
        file('my model/tiles/0/0_0_0.glb', 'root'),
        file('secret.txt', 'secret'),
    ];
    const source = folderSource(files);
    const read = async (uri) => new TextDecoder().decode(await source.read(uri));
    assert.equal(source.name, 'my model');
    assert.equal(await read('tileset.json'), 'outer');
    assert.equal(await read('tiles/0/0_0_0.glb'), 'root');
    assert.equal(await read('./tiles/../tiles/0/0_0_0.glb'), 'root');
    await assert.rejects(read('tiles/1/0_0_0.glb'), /missing/);
    assert.throws(() => folderSource([file('a/b.txt', '')]), /no tileset\.json/);
});

test('a url source resolves tiles beside the tileset', async () => {
    const asked = [];
    const real = globalThis.fetch;
    globalThis.fetch = async (u) => (asked.push(String(u)), { ok: !String(u).includes('gone'), status: 404, statusText: 'Not Found', arrayBuffer: async () => new ArrayBuffer(1) });
    try {
        const s = urlSource('data/bridge/tileset.json?key=1', 'https://example.org/viewer/');
        assert.equal(s.name, 'bridge');
        await s.read('tileset.json');
        await s.read('tiles/0/0_0_0.glb');
        await assert.rejects(s.read('gone.glb'), /404/);
        assert.deepEqual(asked.slice(0, 2), [
            'https://example.org/viewer/data/bridge/tileset.json?key=1',
            'https://example.org/viewer/data/bridge/tiles/0/0_0_0.glb',
        ]);
    } finally {
        globalThis.fetch = real;
    }
});

test('matrices', () => {
    const m = compose([1, 2, 3], [0, 0, H, H], [2, 2, 2]);
    close(transformPoint(m, [1, 0, 0]), [1, 4, 3], 1e-12);
    close(transformPoint(multiply(m, m), [1, 0, 0]), transformPoint(m, transformPoint(m, [1, 0, 0])), 1e-12);
    assert.ok(Math.abs(maxScale(m) - 2) < 1e-12);
});
