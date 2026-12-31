/**
 * The Jupyter widget: `render({ model, el })` for anywidget.
 *
 * The scene and the picker are the viewer's own; the page around them is not
 * here, because a notebook can hold several widgets and the page is one document
 * of fixed ids. What the page's controls do, Python does through the model:
 *
 *   Python to browser   vtp, color_key, colormap, edges, clip_plane, height
 *   browser to Python   picked
 *   both ways           camera, selection
 *
 * A click picks a cell, Shift+click adds it to the selection or takes it out,
 * and a click beside the mesh clears the pick. Cells and points are named by
 * their index in the *mesh*, which Python records on the surface as
 * `surface:parent_cell` and `surface:parent_point`.
 */
import type vtkDataArray from '@kitware/vtk.js/Common/Core/DataArray';

import { cssGradient, formatValue } from './render/colormaps';
import { type CameraState, isCameraState } from './render/camera';
import { Picker } from './render/pick';
import { type ClipSpec, Renderer } from './render/renderer';
import { SelectionOverlay } from './selection/overlay';
import type { PickInfo, PickValue } from './types';
import { SCENE_THEMES, resolveTheme } from './ui/theme';

/** The part of an anywidget model used here. */
export interface WidgetModel {
    get(name: string): unknown;
    set(name: string, value: unknown): void;
    save_changes(): void;
    on(event: string, listener: () => void): void;
    off(event: string, listener: () => void): void;
}

/** What `picked` holds in Python. */
export interface WidgetPick {
    cell: number;
    cell_type: string;
    point: number;
    position: number[];
    cell_data: Record<string, number[]>;
    point_data: Record<string, number[]>;
}

/** Not every move of the mouse is worth a message to the kernel. */
const CAMERA_DELAY_MS = 200;
/** A press that moved further than this many pixels turned the camera. */
const CLICK_SLOP = 4;
const SELECTION_ID = 0;

const LEGEND_STYLE =
    'position:absolute;right:10px;top:10px;padding:6px 8px;border-radius:4px;' +
    'background:rgba(20,20,20,.65);color:#eee;font:12px/1.35 sans-serif;pointer-events:none';

function bytesOf(value: unknown): ArrayBuffer | null {
    if (value instanceof ArrayBuffer) return value.byteLength ? value : null;
    if (!ArrayBuffer.isView(value) || value.byteLength === 0) return null;
    // A view into the comm's message: the reader wants a buffer of its own.
    return new Uint8Array(value.buffer, value.byteOffset, value.byteLength).slice().buffer;
}

function dataOf(values: PickValue[]): Record<string, number[]> {
    return Object.fromEntries(
        values.filter((v) => !v.name.startsWith('surface:')).map((v) => [v.name, v.components])
    );
}

function render({ model, el }: { model: WidgetModel; el: HTMLElement }): () => void {
    const host = document.createElement('div');
    host.className = 'meshioplusplus-widget';
    host.style.cssText = 'position:relative;width:100%;overflow:hidden';
    const legend = document.createElement('div');
    legend.style.cssText = LEGEND_STYLE;
    legend.hidden = true;
    const setHeight = () => {
        host.style.height = `${Number(model.get('height')) || 480}px`;
    };
    setHeight();
    host.append(legend);
    el.append(host);

    const renderer = new Renderer(host);
    const scheme = window.matchMedia('(prefers-color-scheme: dark)');
    const scene = SCENE_THEMES[resolveTheme('auto', scheme.matches)];
    renderer.setSceneTheme(scene.background, scene.body);
    const picker = new Picker(renderer);
    const overlay = new SelectionOverlay(renderer);

    const parentsOf = (location: 'cell' | 'point'): ArrayLike<number> | null => {
        const data = renderer.data;
        if (!data) return null;
        const attributes = location === 'cell' ? data.getCellData() : data.getPointData();
        const array = attributes.getArrayByName(`surface:parent_${location}`) as vtkDataArray | null;
        return array ? (array.getData() as ArrayLike<number>) : null;
    };

    // --- Python to browser ------------------------------------------------ //

    const showColors = () => {
        const key = String(model.get('color_key') ?? '');
        const range = renderer.setColorBy(key);
        legend.hidden = !range;
        if (!range) return;
        const bar = document.createElement('div');
        bar.style.cssText = `width:140px;height:10px;margin:3px 0;background:${cssGradient(renderer.colormap, 'to right')}`;
        const ends = document.createElement('div');
        ends.style.cssText = 'display:flex;justify-content:space-between';
        for (const value of [range.min, range.max]) {
            const end = document.createElement('span');
            end.textContent = formatValue(value);
            ends.append(end);
        }
        const title = document.createElement('div');
        title.textContent = key.split(':').slice(1, -1).join(':');
        legend.replaceChildren(title, bar, ends);
    };
    const showColormap = () => {
        renderer.setColormap(String(model.get('colormap')));
        showColors();
    };
    const showEdges = () => renderer.setEdgeVisibility(Boolean(model.get('edges')));
    const showClip = () => renderer.setClip((model.get('clip_plane') as ClipSpec | null) ?? null);
    const showSelection = () => {
        const parents = parentsOf('cell');
        const wanted = new Set(model.get('selection') as number[]);
        const mask =
            parents && wanted.size
                ? Uint8Array.from(parents, (cell) => (wanted.has(Number(cell)) ? 1 : 0))
                : null;
        overlay.set(SELECTION_ID, scene.palette[1], mask, null);
    };

    let sentCamera = '';
    const showCamera = () => {
        const camera = model.get('camera');
        // An echo of what this view sent moves nothing.
        if (JSON.stringify(camera) === sentCamera) return;
        if (isCameraState(camera)) renderer.setCameraState(camera);
        else if (renderer.data) renderer.resetCamera();
    };
    const showMesh = () => {
        const bytes = bytesOf(model.get('vtp'));
        if (!bytes) return;
        const camera: CameraState | null = renderer.data ? renderer.getCameraState() : null;
        renderer.load(bytes);
        picker.clear();
        showColors();
        showClip();
        showSelection();
        // A new time step keeps the view; the first mesh takes Python's, if any.
        if (camera) renderer.setCameraState(camera);
        else showCamera();
    };

    // --- browser to Python ------------------------------------------------ //

    let cameraTimer: ReturnType<typeof setTimeout> | undefined;
    const sendCamera = () => {
        clearTimeout(cameraTimer);
        cameraTimer = setTimeout(() => {
            if (!renderer.data) return;
            const state = renderer.getCameraState();
            const text = JSON.stringify(state);
            if (text === sentCamera || text === JSON.stringify(model.get('camera'))) return;
            sentCamera = text;
            model.set('camera', state);
            model.save_changes();
        }, CAMERA_DELAY_MS);
    };

    const pickOf = (info: PickInfo): WidgetPick => ({
        cell: info.parentCell ?? info.cellId,
        cell_type: info.cellType,
        point: Number(parentsOf('point')?.[info.pointId] ?? info.pointId),
        position: [...info.hit],
        cell_data: dataOf(info.cellValues),
        point_data: dataOf(info.pointValues),
    });

    let pressed: [number, number] | null = null;
    const onDown = (event: PointerEvent) => {
        pressed = [event.clientX, event.clientY];
    };
    const onClick = (event: MouseEvent) => {
        const canvas = renderer.view.getCanvas();
        if (!canvas || !pressed || !picker.canPick()) return;
        if (Math.hypot(event.clientX - pressed[0], event.clientY - pressed[1]) > CLICK_SLOP) return;
        const rect = canvas.getBoundingClientRect();
        const at = [event.clientX - rect.left, event.clientY - rect.top, rect.height] as const;
        if (event.shiftKey) {
            const cell = picker.cellAt(...at);
            if (cell === null) return;
            const id = Number(parentsOf('cell')?.[cell] ?? cell);
            const kept = (model.get('selection') as number[]).filter((c) => c !== id);
            const before = (model.get('selection') as number[]).length;
            model.set('selection', kept.length === before ? [...kept, id] : kept);
            showSelection();
        } else {
            const info = picker.pickAt(...at);
            model.set('picked', info && pickOf(info));
        }
        model.save_changes();
    };

    // Capture: vtk.js's interactor takes the pointer on this same element.
    host.addEventListener('pointerdown', onDown, true);
    host.addEventListener('click', onClick);
    const stopCamera = renderer.onCameraChanged(sendCamera);

    const listeners: [string, () => void][] = [
        ['change:vtp', showMesh],
        ['change:color_key', showColors],
        ['change:colormap', showColormap],
        ['change:edges', showEdges],
        ['change:clip_plane', showClip],
        ['change:selection', showSelection],
        ['change:camera', showCamera],
        ['change:height', setHeight],
    ];
    for (const [event, listener] of listeners) model.on(event, listener);

    showColormap();
    showEdges();
    showMesh();
    const resizes = new ResizeObserver(() => renderer.resize());
    resizes.observe(host);

    return () => {
        clearTimeout(cameraTimer);
        resizes.disconnect();
        stopCamera();
        for (const [event, listener] of listeners) model.off(event, listener);
        overlay.clear();
        renderer.dispose();
        host.remove();
    };
}

export default { render };
