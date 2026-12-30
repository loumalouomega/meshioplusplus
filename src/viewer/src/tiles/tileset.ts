/**
 * `tileset.json`: the tree of tiles and what is known about the fields before
 * any tile is loaded.
 *
 * Reads the explicit tilesets of OGC 3D Tiles 1.0 and 1.1 with `box` and
 * `sphere` bounding volumes. What this viewer cannot show (implicit tiling,
 * geographic regions, other content formats) is refused by name rather than
 * drawn wrong. Pure: no vtk.js, no DOM.
 */
import type { ScalarRange, Vector3 } from '../types';
import { type Matrix4, identity, maxScale, multiply, transformPoint } from './matrix';

/** An oriented box in scene coordinates: a centre and three half-axes. A sphere has equal axes. */
export interface Volume {
    center: Vector3;
    axes: [Vector3, Vector3, Vector3];
    /** Radius of the sphere around it. */
    radius: number;
}

export interface Tile {
    /** Position in the tileset's own order; stable, and unique within the tileset. */
    id: number;
    depth: number;
    volume: Volume;
    /** In scene units: how far this tile's surface may lie from the full one. */
    geometricError: number;
    refine: 'REPLACE' | 'ADD';
    /** Relative to `tileset.json`; null for a tile that only groups others. */
    uri: string | null;
    /** Tile to scene coordinates. */
    matrix: Matrix4;
    children: Tile[];
}

/** A field's range over the full mesh, from the tileset's statistics. */
export interface FieldStatistics {
    /** One per component. */
    ranges: ScalarRange[];
    magnitude: ScalarRange | null;
}

export interface Tileset {
    root: Tile;
    numTiles: number;
    numLevels: number;
    /** Triangles of the full mesh, when `meshioplusplus tile` wrote the tileset. */
    triangles: number | null;
    /** What wrote it, or empty. */
    generator: string;
    point: Map<string, FieldStatistics>;
    cell: Map<string, FieldStatistics>;
}

type Json = Record<string, unknown>;
const isObject = (v: unknown): v is Json => typeof v === 'object' && v !== null && !Array.isArray(v);
const isNumbers = (v: unknown, n: number): v is number[] =>
    Array.isArray(v) && v.length === n && v.every((x) => typeof x === 'number' && Number.isFinite(x));

/** Deep enough for any octree of 21 bits an axis with room to spare; a guard against a hostile file. */
const MAX_DEPTH = 256;

function volumeOf(v: unknown, m: Matrix4): Volume {
    const turn = (a: number[]): Vector3 => [
        m[0] * a[0] + m[4] * a[1] + m[8] * a[2],
        m[1] * a[0] + m[5] * a[1] + m[9] * a[2],
        m[2] * a[0] + m[6] * a[1] + m[10] * a[2],
    ];
    if (isObject(v)) {
        if (isNumbers(v.box, 12)) {
            const b = v.box;
            const axes: [Vector3, Vector3, Vector3] = [turn(b.slice(3, 6)), turn(b.slice(6, 9)), turn(b.slice(9, 12))];
            const squares = axes.reduce((s, a) => s + a[0] ** 2 + a[1] ** 2 + a[2] ** 2, 0);
            return { center: transformPoint(m, b), axes, radius: Math.sqrt(squares) };
        }
        if (isNumbers(v.sphere, 4)) {
            const r = v.sphere[3] * maxScale(m);
            return { center: transformPoint(m, v.sphere), axes: [[r, 0, 0], [0, r, 0], [0, 0, r]], radius: r };
        }
        if (v.region !== undefined) throw new Error('tileset.json: geographic "region" volumes are not supported');
    }
    throw new Error('tileset.json: a tile has no bounding box or sphere');
}

/** The corners' extent of a volume, as vtk.js bounds: xmin, xmax, ymin, ymax, zmin, zmax. */
export function volumeBounds(v: Volume): [number, number, number, number, number, number] {
    const h = [0, 1, 2].map((k) => Math.abs(v.axes[0][k]) + Math.abs(v.axes[1][k]) + Math.abs(v.axes[2][k]));
    const [x, y, z] = v.center;
    return [x - h[0], x + h[0], y - h[1], y + h[1], z - h[2], z + h[2]];
}

/**
 * The transform from the tileset's frame to the viewer's.
 *
 * `meshioplusplus tile` puts the up axis and the unit scale in the root
 * transform and names them in `extras`; undoing both shows the mesh in the
 * coordinates of the file it came from, as opening that file would.
 */
export function sourceFrame(extras: unknown): Matrix4 {
    const own = isObject(extras) && isObject(extras.meshioplusplus) ? extras.meshioplusplus : null;
    if (!own) return identity();
    const s = typeof own.scale === 'number' && own.scale > 0 ? 1 / own.scale : 1;
    // Rows of the inverse rotation: the source axes in tileset coordinates.
    if (own.upAxis === 'y') return Float64Array.of(s, 0, 0, 0, 0, 0, -s, 0, 0, s, 0, 0, 0, 0, 0, 1);
    if (own.upAxis === 'x') return Float64Array.of(0, -s, 0, 0, 0, 0, -s, 0, s, 0, 0, 0, 0, 0, 0, 1);
    return Float64Array.of(s, 0, 0, 0, 0, s, 0, 0, 0, 0, s, 0, 0, 0, 0, 1);
}

function statisticsOf(json: Json, wanted: string): Map<string, FieldStatistics> {
    const out = new Map<string, FieldStatistics>();
    const statistics = isObject(json.statistics) && isObject(json.statistics.classes) ? json.statistics.classes : {};
    const schema = isObject(json.schema) && isObject(json.schema.classes) ? json.schema.classes : {};
    const stats = statistics[wanted];
    const cls = schema[wanted];
    if (!isObject(stats) || !isObject(stats.properties)) return out;
    const defs = isObject(cls) && isObject(cls.properties) ? cls.properties : {};
    for (const [id, p] of Object.entries(stats.properties)) {
        if (!isObject(p)) continue;
        const lo = Array.isArray(p.min) ? p.min : [p.min];
        const hi = Array.isArray(p.max) ? p.max : [p.max];
        if (!lo.length || lo.length !== hi.length || ![...lo, ...hi].every((v) => typeof v === 'number')) continue;
        const ranges = lo.map((v, i) => ({ min: Number(v), max: Number(hi[i]), nanCount: 0 }));
        const extra = isObject(p.extras) && isObject(p.extras.magnitude) ? p.extras.magnitude : null;
        const magnitude =
            extra && typeof extra.min === 'number' && typeof extra.max === 'number'
                ? { min: extra.min, max: extra.max, nanCount: 0 }
                : null;
        const def = defs[id];
        out.set(isObject(def) && typeof def.name === 'string' ? def.name : id, { ranges, magnitude });
    }
    return out;
}

export function parseTileset(json: unknown): Tileset {
    if (!isObject(json) || !isObject(json.asset) || !isObject(json.root)) throw new Error('not a 3D Tiles tileset.json');
    const version = String(json.asset.version);
    if (version !== '1.0' && version !== '1.1') throw new Error(`3D Tiles version ${version} is not supported`);

    const frame = sourceFrame(json.extras);
    let numTiles = 0;
    let numLevels = 0;
    const read = (t: Json, parent: Matrix4, inherited: Tile['refine'], depth: number): Tile => {
        if (depth > MAX_DEPTH) throw new Error('tileset.json: the tile tree is too deep');
        if (t.implicitTiling !== undefined) throw new Error('tileset.json: implicit tiling is not supported');
        if (typeof t.geometricError !== 'number' || !(t.geometricError >= 0)) {
            throw new Error('tileset.json: a tile has no geometricError');
        }
        const matrix = isNumbers(t.transform, 16) ? multiply(parent, t.transform) : parent;
        const refine = t.refine === 'ADD' || t.refine === 'REPLACE' ? t.refine : inherited;
        const contents = Array.isArray(t.contents) ? t.contents : t.content !== undefined ? [t.content] : [];
        if (contents.length > 1) throw new Error('tileset.json: tiles with several contents are not supported');
        const content = contents[0];
        // 3D Tiles 1.0 drafts wrote `url`.
        const uri = isObject(content) ? (content.uri ?? content.url) : undefined;
        if (uri !== undefined && typeof uri !== 'string') throw new Error('tileset.json: a content uri is not a string');
        if (typeof uri === 'string' && !/\.glb([?#]|$)/i.test(uri)) {
            throw new Error(`tileset.json: only .glb content is supported, not ${uri.split('/').pop()}`);
        }
        const tile: Tile = {
            id: numTiles++,
            depth,
            volume: volumeOf(t.boundingVolume, matrix),
            geometricError: t.geometricError * maxScale(matrix),
            refine,
            uri: uri ?? null,
            matrix,
            children: [],
        };
        numLevels = Math.max(numLevels, depth + 1);
        tile.children = (Array.isArray(t.children) ? t.children : []).filter(isObject).map((c) => read(c, matrix, refine, depth + 1));
        return tile;
    };
    const root = read(json.root, frame, 'REPLACE', 0);

    const own = isObject(json.extras) && isObject(json.extras.meshioplusplus) ? json.extras.meshioplusplus : {};
    const generator = isObject(json.asset.extras) ? json.asset.extras.generator : undefined;
    return {
        root,
        numTiles,
        numLevels,
        triangles: typeof own.triangles === 'number' ? own.triangles : null,
        generator: Array.isArray(generator) ? String(generator[0] ?? '') : typeof generator === 'string' ? generator : '',
        point: statisticsOf(json, 'point'),
        cell: statisticsOf(json, 'cell'),
    };
}

/** Where a tileset's files come from. */
export interface TileSource {
    name: string;
    read(uri: string, signal?: AbortSignal): Promise<ArrayBuffer>;
}

/** The files beside a `tileset.json` on a web server. */
export function urlSource(tilesetUrl: string, base: string): TileSource {
    const url = new URL(tilesetUrl, base);
    const parts = url.pathname.split('/').filter(Boolean);
    const file = parts.pop() ?? 'tileset.json';
    return {
        name: parts.pop() ?? file,
        async read(uri, signal) {
            const target = uri === 'tileset.json' ? url : new URL(uri, url);
            const response = await fetch(target, { signal });
            if (!response.ok) throw new Error(`${target.pathname}: ${response.status} ${response.statusText}`);
            return response.arrayBuffer();
        },
    };
}

/** A folder the user picked, as `<input webkitdirectory>` lists it. */
export function folderSource(files: Iterable<File>): TileSource {
    const byPath = new Map<string, File>();
    let top: string | null = null;
    for (const file of files) {
        const path = file.webkitRelativePath || file.name;
        byPath.set(path, file);
        // The outermost one, should the folder hold several tilesets.
        if (/(^|\/)tileset\.json$/.test(path) && (top === null || path.split('/').length < top.split('/').length)) top = path;
    }
    if (top === null) throw new Error('this folder has no tileset.json');
    const dir = top.slice(0, -'tileset.json'.length);
    return {
        name: dir.replace(/\/$/, '').split('/').pop() || 'tileset',
        async read(uri) {
            // Resolved as a URL would be, so `./` and `../` cannot leave the picked folder.
            const path = decodeURIComponent(new URL(uri, `file:///${encodeURI(dir)}`).pathname.slice(1));
            const file = byPath.get(path);
            if (!file) throw new Error(`${uri} is missing from the folder`);
            return file.arrayBuffer();
        },
    };
}
