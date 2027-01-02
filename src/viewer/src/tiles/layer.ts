/**
 * The streamed surface: one vtk.js actor per loaded tile.
 *
 * On every camera change the traversal (`traversal.ts`) says which tiles to
 * draw and which to fetch; this class owns what follows from that: a bounded
 * number of requests, the actors, and the eviction that keeps the page's
 * memory within a budget however large the tileset is.
 *
 * Every actor shares the renderer's surface and edge properties and its colour
 * table, so opacity, representation, lighting and the colour range reach the
 * tiles without this class knowing about them. Changing the coloured field
 * uses data the tiles already carry and never fetches one again.
 */
import vtkActor from '@kitware/vtk.js/Rendering/Core/Actor';
import vtkCellArray from '@kitware/vtk.js/Common/Core/CellArray';
import vtkDataArray from '@kitware/vtk.js/Common/Core/DataArray';
import vtkMapper from '@kitware/vtk.js/Rendering/Core/Mapper';
import vtkPolyData from '@kitware/vtk.js/Common/DataModel/PolyData';

import type { ArrayEntry, PickInfo, ScalarRange, TilesState, Vector3 } from '../types';
import type { Renderer, SurfaceColoring, TileScene } from '../render/renderer';
import { configureScalarMapper, listComponents } from '../render/scalars';
import { type Ranges, setUserMatrix, uploadWithRanges } from '../vtk-shims';
import { type TileField, type TileSurface, decoderReady, parseTile } from './glb';
import { multiply, transformPoint } from './matrix';
import { type FieldStatistics, type Tile, type TileSource, type Tileset, volumeBounds } from './tileset';
import { adaptError, makeView, selectEvictions, selectTiles } from './traversal';

/** JavaScript and GPU copies of the loaded tiles together. */
export const DEFAULT_BUDGET = 256 * 1024 * 1024;
/** Browsers open six connections to an HTTP/1.1 host; more would only queue. */
const MAX_REQUESTS = 6;
/** Per-vertex array holding the coloured cell field. */
const CELL_ARRAY = 'viewer:cell';

interface Part {
    surface: TileSurface;
    polydata: vtkPolyData;
    mapper: vtkMapper;
    actor: vtkActor;
    edges: { mapper: vtkMapper; actor: vtkActor } | null;
    /** Content to scene coordinates, column-major. */
    matrix: Float64Array;
}

interface Resident {
    id: number;
    tile: Tile;
    parts: Part[];
    bytes: number;
    used: number;
    numPoints: number;
    numTriangles: number;
}

export interface LayerOptions {
    renderer: Renderer;
    source: TileSource;
    tileset: Tileset;
    budget?: number;
    onState: (state: TilesState) => void;
    /** The first tile is drawn (its fields are known), or it could not be. */
    onOverview: (error: Error | null) => void;
    /** A later tile failed; its parent stays on screen in its place. */
    onTileError: (error: Error) => void;
}

const emptyRange = (): ScalarRange => ({ min: Infinity, max: -Infinity, nanCount: 0 });

/** What a tile costs once drawn: the arrays kept here, and the buffers vtk.js uploads. */
export function surfaceBytes(s: TileSurface, edges: boolean): number {
    const points = s.positions.length / 3;
    const fields = [...s.pointFields, ...s.featureFields].reduce((n, f) => n + f.values.byteLength, 0);
    const index = points > 65535 ? 4 : 2;
    const polys = (s.indices.length / 3) * 4 * index;
    const kept = s.positions.byteLength + (s.normals?.byteLength ?? 0) + fields + (s.featureIds?.byteLength ?? 0) + polys;
    // Mapped colours are held on both sides; positions, normals and colours are uploaded.
    const uploaded = points * (12 + (s.normals ? 12 : 0) + 4 + 4) + s.indices.length * index;
    // Wireframe edges: a second position buffer and two indices per edge.
    return kept + uploaded + (edges ? points * 12 + s.indices.length * 2 * index : 0);
}

export class TileLayer implements TileScene {
    private readonly o: LayerOptions;
    private readonly budget: number;
    private readonly resident = new Map<number, Resident>();
    private readonly requests = new Map<number, AbortController>();
    private readonly failed = new Set<number>();
    private readonly stopCamera: () => void;
    private drawn = new Set<number>();
    private coloring: SurfaceColoring | null = null;
    private showEdges = false;
    private maxError = 4;
    private factor = 1;
    private tick = 0;
    private frame = 0;
    private disposed = false;
    private fetches = 0;
    private overviewMs: number | null = null;
    /** Tiles the last choice asked for. */
    private pending = 0;
    /** The ranges tiles are uploaded with, by their placement. */
    private readonly ranges = new Map<string, Ranges>();
    private readonly openedAt = performance.now();
    private fields: ArrayEntry[] = [];

    constructor(options: LayerOptions) {
        this.o = options;
        this.budget = options.budget ?? DEFAULT_BUDGET;
        this.stopCamera = options.renderer.onCameraChanged(() => this.schedule());
        this.schedule();
    }

    dispose(): void {
        this.disposed = true;
        this.stopCamera();
        if (this.frame) cancelAnimationFrame(this.frame);
        for (const request of this.requests.values()) request.abort();
        this.requests.clear();
        for (const r of [...this.resident.values()]) this.drop(r);
    }

    // --- what the renderer asks ------------------------------------------------ //

    bounds(): [number, number, number, number, number, number] {
        return volumeBounds(this.o.tileset.root.volume);
    }

    arrays(): ArrayEntry[] {
        return this.fields;
    }

    /** The range over the full mesh when the tileset states it, else over what is loaded. */
    rangeOf(entry: ArrayEntry): ScalarRange | null {
        const known: FieldStatistics | undefined = this.o.tileset[entry.location].get(entry.name);
        if (known) {
            const range =
                entry.component < 0 && known.ranges.length > 1 ? known.magnitude : known.ranges[Math.max(0, entry.component)];
            if (range) return { ...range };
        }
        const out = emptyRange();
        for (const field of this.loadedFields(entry)) {
            const n = field.values.length / field.components;
            for (let i = 0; i < n; i++) {
                const v = component(field, i, entry.component);
                if (!Number.isFinite(v)) out.nanCount++;
                else {
                    out.min = Math.min(out.min, v);
                    out.max = Math.max(out.max, v);
                }
            }
        }
        return out.min <= out.max ? out : null;
    }

    /** The labels of an enumeration field (the region names), in value order. */
    labelsOf(entry: ArrayEntry): { value: number; label: string }[] | null {
        for (const field of this.loadedFields(entry)) {
            if (field.labels) return [...field.labels].map(([value, label]) => ({ value, label })).sort((a, b) => a.value - b.value);
        }
        return null;
    }

    setColoring(coloring: SurfaceColoring | null): void {
        this.coloring = coloring;
        for (const r of this.resident.values()) for (const part of r.parts) this.colour(part);
    }

    setEdgeVisibility(visible: boolean): void {
        this.showEdges = visible;
        for (const r of this.resident.values()) {
            const drawn = this.drawn.has(r.id);
            for (const part of r.parts) this.placeEdges(part, drawn);
            r.bytes = this.bytesOf(r);
        }
        this.schedule();
    }

    touch(): void {
        for (const r of this.resident.values()) for (const part of r.parts) part.mapper.modified();
    }

    /** What lies under a picked cell of one of this layer's actors. */
    describePick(actor: vtkActor, cellId: number, local: Vector3): { info: PickInfo; corners: Vector3[] } | null {
        for (const r of this.resident.values()) {
            const part = r.parts.find((p) => p.actor === actor);
            if (!part) continue;
            const { positions, indices, pointFields, featureFields, featureIds } = part.surface;
            if (cellId < 0 || cellId * 3 + 2 >= indices.length) return null;
            const ids = [indices[cellId * 3], indices[cellId * 3 + 1], indices[cellId * 3 + 2]];
            const at = (p: number): Vector3 => [positions[p * 3], positions[p * 3 + 1], positions[p * 3 + 2]];
            const away = (p: number) => Math.hypot(at(p)[0] - local[0], at(p)[1] - local[1], at(p)[2] - local[2]);
            const nearest = ids.reduce((best, p) => (away(p) < away(best) ? p : best));
            const values = (fields: TileField[], index: number) =>
                fields.map((f) => ({
                    name: f.labels ? `${f.name}: ${f.labels.get(Number(f.values[index])) ?? ''}` : f.name,
                    components: Array.from({ length: f.components }, (_, c) => Number(f.values[index * f.components + c])),
                }));
            return {
                info: {
                    cellId,
                    cellType: 'triangle',
                    pointId: nearest,
                    position: transformPoint(part.matrix, at(nearest)),
                    hit: transformPoint(part.matrix, local),
                    parentCell: null,
                    cellValues: featureIds ? values(featureFields, featureIds[ids[0]]) : [],
                    pointValues: values(pointFields, nearest),
                    tile: { name: r.tile.uri ?? '', simplified: r.tile.geometricError > 0 },
                },
                corners: ids.map((p) => transformPoint(part.matrix, at(p))),
            };
        }
        return null;
    }

    // --- streaming ------------------------------------------------------------- //

    /** The largest error, in pixels, that may stay on screen. */
    setMaxError(pixels: number): void {
        this.maxError = pixels;
        this.factor = 1;
        this.schedule();
    }

    private schedule(): void {
        if (this.frame || this.disposed) return;
        this.frame = requestAnimationFrame(() => {
            this.frame = 0;
            this.update();
        });
        // The choice on screen is out of date from here on, not from the next frame.
        this.publish(this.pending);
    }

    private update(): void {
        const pose = this.o.renderer.cameraPose();
        if (this.disposed || !pose) return;
        const view = makeView(pose.camera, pose.width, pose.height);
        const selection = selectTiles(this.o.tileset.root, view, this.maxError * this.factor, (t) =>
            this.failed.has(t.id) ? 'failed' : this.resident.has(t.id) ? 'ready' : 'absent'
        );

        this.tick++;
        let used = 0;
        const inUse = new Set<number>();
        for (const tile of selection.keep) {
            const r = this.resident.get(tile.id);
            if (!r) continue;
            r.used = this.tick;
            used += r.bytes;
            inUse.add(r.id);
        }

        const next = new Set(selection.draw.map((t) => t.id));
        let changed = next.size !== this.drawn.size;
        for (const id of next) changed ||= !this.drawn.has(id);
        if (changed) {
            for (const id of this.drawn) if (!next.has(id)) this.place(id, false);
            for (const id of next) if (!this.drawn.has(id)) this.place(id, true);
            this.drawn = next;
        }

        const factor = adaptError(this.factor, used, this.budget);
        if (factor !== this.factor) {
            this.factor = factor;
            this.schedule();
        }

        const wanted = new Set(selection.fetch.map((t) => t.id));
        for (const [id, request] of this.requests) {
            if (wanted.has(id)) continue;
            request.abort();
            this.requests.delete(id);
        }
        // What is in use already fills the budget: asking for more would only push it over.
        const room = used < this.budget;
        for (const tile of selection.fetch) {
            if (this.requests.size >= MAX_REQUESTS || !room) break;
            if (!this.requests.has(tile.id)) this.request(tile);
        }

        for (const id of selectEvictions(this.resident.values(), inUse, this.budget)) {
            const r = this.resident.get(id);
            if (r) this.drop(r);
        }

        if (changed) {
            this.o.renderer.refreshClippingRange();
            this.o.renderer.render();
        }
        this.publish(room ? selection.fetch.length : 0);
    }

    private request(tile: Tile): void {
        const controller = new AbortController();
        this.requests.set(tile.id, controller);
        this.fetches++;
        Promise.all([this.o.source.read(tile.uri ?? '', controller.signal), decoderReady])
            .then(([bytes]) => {
                if (controller.signal.aborted || this.disposed) return;
                this.requests.delete(tile.id);
                this.add(tile, parseTile(bytes));
                this.schedule();
            })
            .catch((e: unknown) => {
                if (controller.signal.aborted || this.disposed) return;
                this.requests.delete(tile.id);
                this.failed.add(tile.id);
                const error = e instanceof Error ? e : new Error(String(e));
                if (this.overviewMs === null && this.resident.size === 0) this.o.onOverview(error);
                else this.o.onTileError(error);
                this.schedule();
            });
    }

    // --- actors ------------------------------------------------------------------ //

    private add(tile: Tile, surfaces: TileSurface[]): void {
        const parts = surfaces.map((surface) => this.makePart(tile, surface));
        const resident: Resident = {
            id: tile.id,
            tile,
            parts,
            bytes: 0,
            used: this.tick,
            numPoints: surfaces.reduce((n, s) => n + s.positions.length / 3, 0),
            numTriangles: surfaces.reduce((n, s) => n + s.indices.length / 3, 0),
        };
        resident.bytes = this.bytesOf(resident);
        this.resident.set(tile.id, resident);
        if (this.overviewMs !== null) return;

        // The first tile: the fields are the same in every one.
        const seen = new Set<string>();
        const describe = (location: 'point' | 'cell', fields: TileField[]) =>
            fields.flatMap((f) => {
                if (seen.has(`${location}:${f.name}`)) return [];
                seen.add(`${location}:${f.name}`);
                return listComponents(location, f.name, f.components);
            });
        this.fields = [
            ...surfaces.flatMap((s) => describe('point', s.pointFields)),
            ...surfaces.flatMap((s) => describe('cell', s.featureFields)),
        ];
        this.update();
        this.overviewMs = performance.now() - this.openedAt;
        this.o.onOverview(null);
        this.publish(this.requests.size);
    }

    private makePart(tile: Tile, surface: TileSurface): Part {
        const { positions, normals, indices, pointFields } = surface;
        const polydata = vtkPolyData.newInstance();
        polydata.getPoints().setData(positions, 3);
        const n = indices.length / 3;
        const values = positions.length / 3 > 65535 ? new Uint32Array(n * 4) : new Uint16Array(n * 4);
        for (let t = 0; t < n; t++) {
            values[t * 4] = 3;
            values[t * 4 + 1] = indices[t * 3];
            values[t * 4 + 2] = indices[t * 3 + 1];
            values[t * 4 + 3] = indices[t * 3 + 2];
        }
        polydata.setPolys(vtkCellArray.newInstance({ values }));
        const pd = polydata.getPointData();
        if (normals) pd.setNormals(vtkDataArray.newInstance({ name: 'viewer:normals', values: normals, numberOfComponents: 3 }));
        for (const f of pointFields) {
            pd.addArray(vtkDataArray.newInstance({ name: f.name, values: f.values, numberOfComponents: f.components }));
        }

        const mapper = vtkMapper.newInstance({ useLookupTableScalarRange: true, scalarVisibility: false });
        mapper.setInputData(polydata);
        const actor = vtkActor.newInstance({ mapper });
        actor.setProperty(this.o.renderer.surfaceProperty);
        actor.setVisibility(false);
        const matrix = multiply(tile.matrix, surface.matrix);
        setUserMatrix(actor, matrix);
        this.shareRanges(polydata, matrix);
        this.o.renderer.makeClippable(mapper);
        this.o.renderer.scene.addActor(actor);
        const part: Part = { surface, polydata, mapper, actor, edges: null, matrix };
        this.colour(part);
        return part;
    }

    /** Tiles placed alike are uploaded with the ranges of the first of them, so that they meet without pinholes. */
    private shareRanges(polydata: vtkPolyData, matrix: Float64Array): void {
        const key = matrix.join();
        let ranges = this.ranges.get(key);
        if (!ranges) {
            const [x0, x1, y0, y1, z0, z1] = polydata.getBounds();
            ranges = [[x0, x1], [y0, y1], [z0, z1]];
            this.ranges.set(key, ranges);
        }
        uploadWithRanges(polydata, ranges);
    }

    private place(id: number, visible: boolean): void {
        for (const part of this.resident.get(id)?.parts ?? []) {
            part.actor.setVisibility(visible);
            this.placeEdges(part, visible);
        }
    }

    /** Edges are a second actor over the same polydata, made when first wanted. */
    private placeEdges(part: Part, visible: boolean): void {
        if (!this.showEdges) {
            if (!part.edges) return;
            this.o.renderer.forgetClippable(part.edges.mapper);
            this.o.renderer.scene.removeActor(part.edges.actor);
            part.edges.actor.delete();
            part.edges.mapper.delete();
            part.edges = null;
            return;
        }
        if (!part.edges && visible) {
            const mapper = this.o.renderer.newEdgeMapper();
            mapper.setInputData(part.polydata);
            const actor = vtkActor.newInstance({ mapper });
            actor.setProperty(this.o.renderer.edgeProperty);
            setUserMatrix(actor, part.matrix);
            actor.setPickable(false);
            this.o.renderer.makeClippable(mapper);
            this.o.renderer.scene.addActor(actor);
            part.edges = { mapper, actor };
        }
        part.edges?.actor.setVisibility(visible);
    }

    private drop(r: Resident): void {
        for (const part of r.parts) {
            const { renderer } = this.o;
            for (const { mapper, actor } of part.edges ? [part, part.edges] : [part]) {
                renderer.forgetClippable(mapper);
                renderer.scene.removeActor(actor);
                actor.delete();
                mapper.delete();
            }
            part.polydata.delete();
        }
        this.resident.delete(r.id);
        this.drawn.delete(r.id);
    }

    private bytesOf(r: Resident): number {
        return r.parts.reduce((n, p) => n + surfaceBytes(p.surface, this.showEdges), 0);
    }

    // --- colour ------------------------------------------------------------------ //

    private *loadedFields(entry: ArrayEntry): Generator<TileField> {
        for (const r of this.resident.values()) {
            for (const { surface } of r.parts) {
                const fields = entry.location === 'point' ? surface.pointFields : surface.featureFields;
                const field = fields.find((f) => f.name === entry.name);
                if (field) yield field;
            }
        }
    }

    /**
     * Colour one part. A cell field becomes a per-vertex array: the vertices are
     * already split where the features change, so each triangle is flat in it and
     * the vertices stay shared, which per-cell colouring in vtk.js would undo.
     */
    private colour(part: Part): void {
        const { polydata, mapper, surface } = part;
        const pd = polydata.getPointData();
        pd.removeArray(CELL_ARRAY);
        const coloring = this.coloring;
        const fields = coloring?.entry.location === 'cell' ? surface.featureFields : surface.pointFields;
        const field = coloring ? fields.find((f) => f.name === coloring.entry.name) : undefined;
        if (!coloring || !field) {
            mapper.setScalarVisibility(false);
            mapper.modified();
            return;
        }
        let entry = coloring.entry;
        if (entry.location === 'cell' && surface.featureIds) {
            const ids = surface.featureIds;
            const values = new Float32Array(ids.length);
            for (let i = 0; i < ids.length; i++) {
                const v = component(field, ids[i], entry.component);
                values[i] = coloring.index ? (coloring.index.get(v) ?? Number.NaN) : v;
            }
            pd.addArray(vtkDataArray.newInstance({ name: CELL_ARRAY, values, numberOfComponents: 1 }));
            entry = { location: 'point', name: CELL_ARRAY, component: entry.component, label: '' };
        }
        mapper.setLookupTable(coloring.lut);
        configureScalarMapper(mapper, coloring.lut, entry);
        mapper.modified();
    }

    // --- report ------------------------------------------------------------------- //

    private publish(pending: number): void {
        this.pending = pending;
        let points = 0;
        let triangles = 0;
        for (const id of this.drawn) {
            const r = this.resident.get(id);
            points += r?.numPoints ?? 0;
            triangles += r?.numTriangles ?? 0;
        }
        this.o.onState({
            total: this.o.tileset.numTiles,
            levels: this.o.tileset.numLevels,
            drawn: this.drawn.size,
            drawnTiles: [...this.drawn].map((id) => this.resident.get(id)?.tile.uri ?? ''),
            deepest: Math.max(-1, ...[...this.drawn].map((id) => this.resident.get(id)?.tile.depth ?? -1)),
            resident: this.resident.size,
            bytes: [...this.resident.values()].reduce((n, r) => n + r.bytes, 0),
            budget: this.budget,
            pending,
            settled: pending === 0 && this.requests.size === 0 && this.frame === 0,
            fetches: this.fetches,
            failed: this.failed.size,
            points,
            triangles,
            overviewMs: this.overviewMs,
        });
    }
}

/** One value of a tuple, or its magnitude for component -1 of a vector. */
function component(field: TileField, index: number, c: number): number {
    const n = field.components;
    if (n === 1) return Number(field.values[index]);
    if (c >= 0) return Number(field.values[index * n + c]);
    let sum = 0;
    for (let k = 0; k < n; k++) sum += Number(field.values[index * n + k]) ** 2;
    return Math.sqrt(sum);
}
