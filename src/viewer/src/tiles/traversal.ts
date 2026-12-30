/**
 * Which tiles to draw and which to fetch, for one view of one tileset.
 *
 * Pure functions of the tree, the camera and what is loaded, so the behaviour
 * that matters (no holes, no needless detail, a bounded memory) is unit-tested
 * in Node.
 *
 * The rule is replacement refinement with one simplification: a tile's children
 * are only asked for once the tile itself is loaded, and the ancestors of what
 * is drawn stay loaded. There is then always something to draw while a finer
 * level is on its way, and zooming out never waits.
 */
import type { Vector3 } from '../types';
import type { Tile, Volume } from './tileset';

/** What the traversal needs from the camera. */
export interface TileView {
    /** Inward half-spaces `[nx, ny, nz, d]` with unit normals: the sides of the view, and what is behind the eye. */
    planes: [number, number, number, number][];
    eye: Vector3;
    /** Viewport height in pixels. */
    height: number;
    /** Perspective: twice the tangent of half the vertical view angle. Parallel: the visible height. */
    span: number;
    parallel: boolean;
}

export interface CameraPose {
    position: Vector3;
    focalPoint: Vector3;
    viewUp: Vector3;
    parallel: boolean;
    /** Half the visible height (parallel projection). */
    parallelScale: number;
    /** Vertical view angle in degrees (perspective). */
    viewAngle: number;
}

const cross = (a: Vector3, b: Vector3): Vector3 => [
    a[1] * b[2] - a[2] * b[1],
    a[2] * b[0] - a[0] * b[2],
    a[0] * b[1] - a[1] * b[0],
];
const dot = (a: ArrayLike<number>, b: ArrayLike<number>) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const unit = (a: Vector3): Vector3 => {
    const l = Math.hypot(...a) || 1;
    return [a[0] / l, a[1] / l, a[2] / l];
};

export function makeView(camera: CameraPose, width: number, height: number): TileView {
    const eye = camera.position;
    const f = unit([camera.focalPoint[0] - eye[0], camera.focalPoint[1] - eye[1], camera.focalPoint[2] - eye[2]]);
    const right = unit(cross(f, camera.viewUp));
    const up = cross(right, f);
    const through = (n: Vector3, p: Vector3): [number, number, number, number] => [n[0], n[1], n[2], -dot(n, p)];
    const add = (a: Vector3, s: number, b: Vector3, t: number): Vector3 => [
        a[0] * s + b[0] * t,
        a[1] * s + b[1] * t,
        a[2] * s + b[2] * t,
    ];
    const minus = (a: Vector3): Vector3 => [-a[0], -a[1], -a[2]];
    const aspect = height > 0 ? width / height : 1;
    if (camera.parallel) {
        const h = camera.parallelScale;
        const w = h * aspect;
        return {
            planes: [
                through(right, add(eye, 1, right, -w)),
                through(minus(right), add(eye, 1, right, w)),
                through(up, add(eye, 1, up, -h)),
                through(minus(up), add(eye, 1, up, h)),
            ],
            eye,
            height,
            span: 2 * h,
            parallel: true,
        };
    }
    const t = Math.tan((camera.viewAngle * Math.PI) / 360);
    const s = t * aspect;
    return {
        planes: [
            through(f, eye),
            through(unit(add(f, s, right, 1)), eye),
            through(unit(add(f, s, right, -1)), eye),
            through(unit(add(f, t, up, 1)), eye),
            through(unit(add(f, t, up, -1)), eye),
        ],
        eye,
        height,
        span: 2 * t,
        parallel: false,
    };
}

/** Whether any part of the volume may be in view. */
export function inView(v: Volume, view: TileView): boolean {
    for (const p of view.planes) {
        const reach = Math.abs(dot(p, v.axes[0])) + Math.abs(dot(p, v.axes[1])) + Math.abs(dot(p, v.axes[2]));
        if (dot(p, v.center) + p[3] < -reach) return false;
    }
    return true;
}

/** Distance from a point to the volume; 0 inside it. */
export function distanceTo(v: Volume, eye: Vector3): number {
    const d: Vector3 = [eye[0] - v.center[0], eye[1] - v.center[1], eye[2] - v.center[2]];
    let sum = 0;
    let rest = dot(d, d);
    for (const a of v.axes) {
        const l = Math.hypot(...a);
        if (l === 0) continue;
        const along = dot(d, a) / l;
        rest -= along * along;
        sum += Math.max(0, Math.abs(along) - l) ** 2;
    }
    // A flat box has an axis of length 0: what is left over is the distance to its plane.
    const flat = v.axes.some((a) => Math.hypot(...a) === 0);
    return Math.sqrt(sum + (flat ? Math.max(0, rest) : 0));
}

/** How large the tile's error looks, in pixels. */
export function screenSpaceError(tile: Tile, view: TileView): number {
    if (view.parallel) return (tile.geometricError * view.height) / view.span;
    const distance = distanceTo(tile.volume, view.eye);
    if (distance <= 0) return tile.geometricError > 0 ? Infinity : 0;
    return (tile.geometricError * view.height) / (distance * view.span);
}

export type TileState = 'absent' | 'ready' | 'failed';

export interface Selection {
    draw: Tile[];
    /** Every loaded tile the view uses: those drawn and their ancestors. These may not be evicted. */
    keep: Tile[];
    /** What to fetch, the most needed first. */
    fetch: Tile[];
}

/**
 * Pick the tiles for a view.
 *
 * @param maxError the largest screen-space error, in pixels, that may stay unrefined
 */
export function selectTiles(root: Tile, view: TileView, maxError: number, state: (t: Tile) => TileState): Selection {
    const draw: Tile[] = [];
    const keep: Tile[] = [];
    const wanted: { tile: Tile; need: number }[] = [];

    /** Whether everything visible under `tile` could be drawn. */
    const visit = (tile: Tile, need: number): boolean => {
        if (!inView(tile.volume, view)) return true;
        const has = tile.uri === null ? 'ready' : state(tile);
        if (has === 'failed') return false;
        if (has === 'absent') {
            wanted.push({ tile, need });
            return false;
        }
        keep.push(tile);
        const error = screenSpaceError(tile, view);
        const mark = draw.length;
        const add = tile.refine === 'ADD';
        if (tile.uri !== null && add) draw.push(tile);
        if (tile.children.length && (error > maxError || tile.uri === null)) {
            let complete = true;
            for (const child of tile.children) complete = visit(child, error) && complete;
            // Additive children only add detail; a missing one leaves no hole.
            if (complete || add || tile.uri === null) return add || complete;
            draw.length = mark;
        }
        if (!add && tile.uri !== null) draw.push(tile);
        return true;
    };
    visit(root, Infinity);

    wanted.sort((a, b) => (a.need === b.need ? a.tile.depth - b.tile.depth || a.tile.id - b.tile.id : b.need > a.need ? 1 : -1));
    return { draw, keep, fetch: wanted.map((w) => w.tile) };
}

/**
 * The tiles to drop so the total fits, least recently used first. Never one of
 * those in use; the total can therefore stay above the budget, which
 * {@link adaptError} answers by asking for less detail.
 */
export function selectEvictions(
    resident: Iterable<{ id: number; bytes: number; used: number }>,
    inUse: ReadonlySet<number>,
    budget: number
): number[] {
    const all = [...resident];
    let total = all.reduce((s, t) => s + t.bytes, 0);
    const out: number[] = [];
    for (const t of all.filter((x) => !inUse.has(x.id)).sort((a, b) => a.used - b.used || a.id - b.id)) {
        if (total <= budget) break;
        out.push(t.id);
        total -= t.bytes;
    }
    return out;
}

const ERROR_STEP = 1.25;

/**
 * The factor on the allowed error that keeps one view within the budget: up
 * while the tiles in use exceed it, back down once there is room. A surface's
 * memory goes with the inverse square of the error, so the two thresholds are
 * further apart than one step moves it and the factor settles.
 */
export function adaptError(factor: number, usedBytes: number, budget: number): number {
    if (usedBytes > budget) return factor * ERROR_STEP;
    if (factor > 1 && usedBytes < 0.55 * budget) return Math.max(1, factor / ERROR_STEP);
    return factor;
}
