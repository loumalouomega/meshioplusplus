/**
 * 3D Tiles: opening a tileset, its panel, and what the rest of the page shows
 * while one is open.
 *
 * Only the web build has it: the offline page carries its mesh inside itself.
 * Imported on demand, so the page costs nothing extra until a tileset is opened,
 * and it needs neither the worker nor WebAssembly.
 */
import type { Legend } from '../render/legend';
import type { Renderer } from '../render/renderer';
import { SOLID_COLOR, colorKey } from '../render/scalars';
import { TileLayer } from '../tiles/layer';
import { type TileSource, parseTileset } from '../tiles/tileset';
import type { ArrayEntry, TilesState, Vector3 } from '../types';
import { $, show } from '../ui/dom';

export interface TilesOptions {
    renderer: Renderer;
    legend: Legend;
    palette: () => Vector3[];
    /** Loading, ready or failed, with a message for the page. */
    setStatus: (status: 'loading' | 'ready' | 'error', message?: string) => void;
    /** The mesh on screen goes away; clear what described it. */
    onOpen: () => void;
    /** The overview is on screen: `arrays` can be coloured by. */
    onReady: (name: string, arrays: ArrayEntry[]) => void;
    onState: (state: TilesState | null) => void;
}

export interface TilesController {
    readonly active: boolean;
    open(source: TileSource): Promise<void>;
    close(): void;
    /** Whether an action works without the whole surface in memory. */
    allows(actionId: string): boolean;
    /** Colour by an enumeration field (region names); false when `key` is not one. */
    applyCategories(key: string): boolean;
}

/** The actions left on while a tileset is open. */
const ALLOWED =
    /^(file\.(open|tiles|screenshot)|view\.(fit|edges|wireframe|inspect|sidebar|projection|measure(\.stop)?|camera\..+)|help\..+)$/;

const n = (v: number) => v.toLocaleString('en-US');
const tiles = (v: number) => `${n(v)} ${v === 1 ? 'tile' : 'tiles'}`;
const mb = (v: number) => `${(v / 1048576).toFixed(0)} MB`;

export function initTiles(o: TilesOptions): TilesController {
    let layer: TileLayer | null = null;
    /** Counts openings, so a slow one cannot replace a later one. */
    let epoch = 0;

    const detail = $<HTMLSelectElement>('tiles-detail');
    detail.addEventListener('change', () => layer?.setMaxError(Number(detail.value)));

    function showRows(id: string, rows: [string, string][]): void {
        $(id).replaceChildren(
            ...rows.flatMap(([key, value]) => {
                const dt = document.createElement('dt');
                dt.textContent = key;
                const dd = document.createElement('dd');
                dd.textContent = value;
                return [dt, dd];
            })
        );
    }

    function publish(state: TilesState): void {
        o.onState(state);
        showRows('tiles-info', [
            ['On screen', `${tiles(state.drawn)}, ${n(state.triangles)} triangles`],
            ['In memory', `${n(state.resident)} of ${tiles(state.total)}`],
            ['Memory', `${mb(state.bytes)} of ${mb(state.budget)}`],
            ['Loading', state.pending ? tiles(state.pending) : 'nothing'],
        ]);
    }

    function close(): void {
        epoch++;
        document.body.classList.remove('tiles-mode');
        show($('tiles-section'), false);
        o.onState(null);
        if (!layer) return;
        const old = layer;
        layer = null;
        o.renderer.showTiles(null);
        old.dispose();
    }

    async function open(source: TileSource): Promise<void> {
        close();
        const mine = epoch;
        o.setStatus('loading', `opening ${source.name}…`);
        try {
            const bytes = await source.read('tileset.json');
            if (mine !== epoch) return;
            const tileset = parseTileset(JSON.parse(new TextDecoder().decode(bytes)));
            o.onOpen();
            document.body.classList.add('tiles-mode');
            show($('tiles-section'));

            await new Promise<void>((resolve, reject) => {
                const next = new TileLayer({
                    renderer: o.renderer,
                    source,
                    tileset,
                    onState: (state) => {
                        if (mine === epoch) publish(state);
                    },
                    onOverview: (error) => (error ? reject(error) : resolve()),
                    onTileError: (error) => o.setStatus('ready', `a tile could not be shown: ${error.message}`),
                });
                next.setMaxError(Number(detail.value));
                layer = next;
                o.renderer.showTiles(next);
                o.renderer.resetCamera();
            });
            if (mine !== epoch || !layer) return;
            const rows: [string, string][] = [['File', source.name], ['Format', '3D Tiles']];
            if (tileset.triangles !== null) rows.push(['Triangles', n(tileset.triangles)]);
            rows.push(['Tiles', `${n(tileset.numTiles)} on ${n(tileset.numLevels)} ${tileset.numLevels === 1 ? 'level' : 'levels'}`]);
            const names = [...new Set(layer.arrays().map((a) => a.name))];
            if (names.length) rows.push(['Data arrays', names.join(', ')]);
            if (tileset.generator) rows.push(['Written by', tileset.generator.replace(/^Written by /, '')]);
            showRows('info', rows);
            show($('info-section'));
            o.onReady(source.name, layer.arrays());
            o.setStatus('ready');
        } catch (e) {
            if (mine !== epoch) return;
            close();
            o.setStatus('error', `could not open ${source.name}: ${(e as Error).message}`);
        }
    }

    return {
        get active() {
            return layer !== null;
        },
        open,
        close,
        allows: (actionId) => ALLOWED.test(actionId),
        applyCategories(key: string): boolean {
            if (!layer || key === SOLID_COLOR) return false;
            const entry = layer.arrays().find((a) => colorKey(a) === key);
            const labels = entry ? layer.labelsOf(entry) : null;
            if (!entry || !labels) return false;
            const palette = o.palette();
            const items = labels.map((l, i) => ({ ...l, color: palette[i % palette.length] }));
            o.renderer.setTileCategories(entry, items.map((i) => i.value), items.map((i) => i.color));
            o.legend.showCategories(entry.label, items);
            return true;
        },
    };
}
