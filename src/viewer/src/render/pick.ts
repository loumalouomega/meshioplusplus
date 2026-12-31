/**
 * Click-to-inspect: what is this cell, and what are its values?
 *
 * `vtkCellPicker` rather than `vtkHardwareSelector`: the latter has no `.d.ts`,
 * needs an extra render pass plus a `readPixels` GPU stall, and is fragile on
 * the software renderer CI runs on. `CellPicker` is a CPU ray/cell
 * intersection over the polydata — a few milliseconds for a boundary surface
 * of a few hundred thousand triangles, which is fine for something that fires
 * once per click.
 *
 * Two guards instead of an acceleration structure, which would be premature
 * for a once-per-click interaction: pick **only on click, never on move**, and
 * refuse above {@link MAX_PICKABLE_CELLS}.
 */
import vtkActor from '@kitware/vtk.js/Rendering/Core/Actor';
import vtkCellArray from '@kitware/vtk.js/Common/Core/CellArray';
import vtkCellPicker from '@kitware/vtk.js/Rendering/Core/CellPicker';
import vtkDataArray from '@kitware/vtk.js/Common/Core/DataArray';
import vtkMapper from '@kitware/vtk.js/Rendering/Core/Mapper';
import vtkPolyData from '@kitware/vtk.js/Common/DataModel/PolyData';

import type { PickInfo, PickValue, Vector3 } from '../types';
import { Representation, type Renderer } from './renderer';

/** Above this, inspecting is disabled rather than made slow. */
export const MAX_PICKABLE_CELLS = 2_000_000;

/** The provenance array `convertSurfaceOps(keepProvenance: true)` leaves behind. */
const PARENT_ARRAY = 'surface:parent_cell';

/** High-contrast against every shipped colormap. */
const HIGHLIGHT_COLOR: Vector3 = [1.0, 0.85, 0.1];

export class Picker {
    private readonly renderer: Renderer;
    private readonly picker = vtkCellPicker.newInstance();
    private readonly highlightMapper = vtkMapper.newInstance({ scalarVisibility: false });
    private readonly highlightActor: vtkActor;

    constructor(renderer: Renderer) {
        this.renderer = renderer;
        this.highlightActor = vtkActor.newInstance({ mapper: this.highlightMapper });
        const prop = this.highlightActor.getProperty();
        prop.setRepresentation(Representation.WIREFRAME);
        prop.setColor(...HIGHLIGHT_COLOR);
        prop.setLineWidth(3);
        // The highlight lies exactly on the surface it outlines; without an
        // offset toward the viewer it z-fights into a dashed mess.
        renderer.makeClippable(this.highlightMapper);
        this.highlightMapper.setResolveCoincidentTopologyToPolygonOffset();
        this.highlightMapper.setRelativeCoincidentTopologyLineOffsetParameters(-8, -8);
        this.highlightActor.setVisibility(false);
        renderer.scene.addActor(this.highlightActor);
    }

    /** Whether this mesh is small enough to inspect. */
    canPick(): boolean {
        if (this.renderer.tileScene) return true;
        const data = this.renderer.data;
        return !!data && data.getNumberOfCells() <= MAX_PICKABLE_CELLS;
    }

    clear(): void {
        this.highlightActor.setVisibility(false);
        this.renderer.render();
    }

    /**
     * Pick at a canvas position.
     *
     * @param x canvas-relative x, in CSS pixels
     * @param y canvas-relative y, in CSS pixels (browser convention, y-down)
     * @param height canvas height in CSS pixels, for the y flip
     */
    pickAt(x: number, y: number, height: number): PickInfo | null {
        if (this.renderer.tileScene) return this.pickTile(x, y, height);
        const polydata = this.renderer.data;
        if (!polydata || !this.canPick()) return null;

        this.castAt(x, y, height);
        if (this.picker.getActors().length === 0 || this.hitIsClipped()) {
            this.clear();
            return null;
        }

        // The picker reports an id on what is drawn, which is a subset of the
        // surface while cells are hidden.
        const cellId = this.renderer.toOriginalCell(this.picker.getCellId());
        if (cellId < 0 || cellId >= polydata.getNumberOfCells()) {
            this.clear();
            return null;
        }

        const position = this.picker.getMapperPosition();
        const pointIds = cellPointIds(polydata, cellId);
        const pointId = nearestPoint(polydata, pointIds, position);

        this.highlight(polydata, pointIds);

        return {
            cellId,
            cellType: cellTypeName(polydata, cellId),
            pointId,
            position: pointCoordinates(polydata, pointId),
            hit: [position[0], position[1], position[2]],
            parentCell: parentCellOf(polydata, cellId),
            cellValues: valuesAt(polydata.getCellData(), cellId),
            pointValues: valuesAt(polydata.getPointData(), pointId),
        };
    }

    /** As {@link pickAt}, on whichever tile is drawn there. */
    private pickTile(x: number, y: number, height: number): PickInfo | null {
        // The outline of the last pick would otherwise be hit first.
        this.highlightActor.setVisibility(false);
        this.castAt(x, y, height);
        const actor = this.picker.getActors()[0];
        const local = this.picker.getMapperPosition();
        const found =
            actor && !this.hitIsClipped()
                ? this.renderer.tileScene?.describePick(actor, this.picker.getCellId(), [local[0], local[1], local[2]])
                : null;
        if (!found) {
            this.clear();
            return null;
        }
        this.outline(Float64Array.from(found.corners.flat()));
        return found.info;
    }

    /**
     * The surface cell under a canvas position, without inspecting it or
     * drawing the inspect highlight. Used by the selection tool.
     */
    cellAt(x: number, y: number, height: number): number | null {
        const polydata = this.renderer.data;
        if (!polydata) return null;
        this.castAt(x, y, height);
        if (this.picker.getActors().length === 0 || this.hitIsClipped()) return null;
        const id = this.renderer.toOriginalCell(this.picker.getCellId());
        return id >= 0 && id < polydata.getNumberOfCells() ? id : null;
    }

    /**
     * Run the picker. vtk.js's display space is y-up where the browser's is
     * y-down, and counts device pixels, of which a HiDPI screen has several to
     * a CSS pixel.
     */
    private castAt(x: number, y: number, height: number): void {
        const scale = this.renderer.view.getSize()[1] / height;
        this.picker.pick([x * scale, (height - y) * scale, 0], this.renderer.scene);
    }

    /** The picker ignores clipping planes, so a hit on the clipped-away side is refused here. */
    private hitIsClipped(): boolean {
        const p = this.picker.getPickPosition();
        return this.renderer.isClipped([p[0], p[1], p[2]]);
    }

    /** Outline just the picked cell, as its own tiny polydata. */
    private highlight(polydata: vtkPolyData, pointIds: number[]): void {
        const source = polydata.getPoints().getData();
        const points = new Float64Array(pointIds.length * 3);
        pointIds.forEach((id, i) => {
            points[i * 3] = source[id * 3];
            points[i * 3 + 1] = source[id * 3 + 1];
            points[i * 3 + 2] = source[id * 3 + 2];
        });

        this.outline(points);
    }

    private outline(points: Float64Array): void {
        const n = points.length / 3;
        const cell = new Uint32Array(n + 1);
        cell[0] = n;
        for (let i = 0; i < n; i++) cell[i + 1] = i;

        const outline = vtkPolyData.newInstance();
        outline.getPoints().setData(points, 3);
        outline.setPolys(vtkCellArray.newInstance({ values: cell }));

        this.highlightMapper.setInputData(outline);
        this.highlightActor.setVisibility(true);
        this.renderer.render();
    }
}

// --- polydata helpers ----------------------------------------------------- //

function cellPointIds(polydata: vtkPolyData, cellId: number): number[] {
    const info = polydata.getCellPoints(cellId) as {
        cellPointIds?: ArrayLike<number>;
    } | null;
    return info?.cellPointIds ? Array.from(info.cellPointIds) : [];
}

/**
 * The cell's vertex closest to where the ray actually hit.
 *
 * `CellPicker` declares no point getter, so rather than reach for an
 * undeclared one this computes it from the connectivity — deterministic, and
 * it cannot break when vtk.js changes what it does or does not expose.
 */
function nearestPoint(
    polydata: vtkPolyData,
    pointIds: number[],
    position: Vector3
): number {
    const coords = polydata.getPoints().getData();
    let best = pointIds[0] ?? -1;
    let bestDistance = Infinity;
    for (const id of pointIds) {
        const dx = coords[id * 3] - position[0];
        const dy = coords[id * 3 + 1] - position[1];
        const dz = coords[id * 3 + 2] - position[2];
        const d = dx * dx + dy * dy + dz * dz;
        if (d < bestDistance) {
            bestDistance = d;
            best = id;
        }
    }
    return best;
}

function pointCoordinates(polydata: vtkPolyData, pointId: number): Vector3 {
    if (pointId < 0) return [0, 0, 0];
    const c = polydata.getPoints().getData();
    return [c[pointId * 3], c[pointId * 3 + 1], c[pointId * 3 + 2]];
}

/** meshio++ cell-type name for a polydata cell, by its vertex count. */
function cellTypeName(polydata: vtkPolyData, cellId: number): string {
    const n = cellPointIds(polydata, cellId).length;
    if (n === 3) return 'triangle';
    if (n === 4) return 'quad';
    if (n === 2) return 'line';
    if (n === 1) return 'vertex';
    return `polygon${n}`;
}

/**
 * The original cell this facet came from, if that is still meaningful.
 *
 * Only when the operation pipeline is empty: `surface:parent_cell` names a cell
 * of whatever mesh the boundary was extracted from, so after a refine or a
 * section it refers to the *post-operation* mesh rather than the file. Chaining
 * the ids through every operation is possible but genuinely hard for marginal
 * value, so the UI says which it means instead of pretending.
 */
function parentCellOf(polydata: vtkPolyData, cellId: number): number | null {
    const array = polydata.getCellData().getArrayByName(PARENT_ARRAY);
    if (!array) return null;
    const value = array.getData()[cellId];
    return Number.isFinite(value) ? Number(value) : null;
}

/** Every array's value at one element, all components. */
function valuesAt(
    attributes: {
        getNumberOfArrays(): number;
        // vtk.js types this Nullable, and it really can be null for a sparse
        // attribute slot -- hence the guard in the loop.
        getArrayByIndex(i: number): vtkDataArray | null;
    },
    index: number
): PickValue[] {
    if (index < 0) return [];
    const out: PickValue[] = [];
    for (let i = 0; i < attributes.getNumberOfArrays(); i++) {
        const array = attributes.getArrayByIndex(i);
        if (!array) continue;
        const name = array.getName();
        // Provenance is reported on its own row, not as a data array.
        if (name === PARENT_ARRAY) continue;
        const n = array.getNumberOfComponents();
        const data = array.getData();
        const components: number[] = [];
        for (let c = 0; c < n; c++) components.push(Number(data[index * n + c]));
        out.push({ name, components });
    }
    return out;
}
