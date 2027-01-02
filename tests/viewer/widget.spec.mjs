/**
 * The Jupyter widget's module, driven as anywidget drives it but with a plain
 * object for the model: no kernel and no notebook. tests/python/test_widget.py
 * covers the Python half, with the same trait names.
 *
 * Runs on the committed build, which tools/check_viewer_page.py holds to the
 * sources; WIDGET_MODULE names another one.
 */
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';

import { expect, test } from '@playwright/test';

const MODULE =
    process.env.WIDGET_MODULE ??
    fileURLToPath(
        new URL('../../src/python/meshioplusplus/_viewer_assets/widget.js', import.meta.url)
    );

const array = (type, name, components, values) =>
    `<DataArray type="${type}" Name="${name}" NumberOfComponents="${components}" format="ascii">${values}</DataArray>`;

/**
 * Two unit squares side by side in the plane z = 0, facing the camera set below.
 * Their numbers in "the mesh" are 7 and 4, the points' ten times their own.
 */
const SQUARES = `<?xml version="1.0"?>
<VTKFile type="PolyData" version="1.0" byte_order="LittleEndian" header_type="UInt32">
<PolyData><Piece NumberOfPoints="6" NumberOfVerts="0" NumberOfLines="0" NumberOfStrips="0" NumberOfPolys="2">
<PointData>${array('Float64', 'height', 1, '0 1 2 0 1 2')}
${array('Float64', 'surface:parent_point', 1, '0 10 20 30 40 50')}</PointData>
<CellData>${array('Float64', 'tag', 1, '1.5 2.5')}
${array('Float64', 'surface:parent_cell', 1, '7 4')}</CellData>
<Points>${array('Float64', 'Points', 3, '0 0 0 1 0 0 2 0 0 0 1 0 1 1 0 2 1 0')}</Points>
<Polys>${array('Int32', 'connectivity', 1, '0 1 4 3 1 2 5 4')}${array('Int32', 'offsets', 1, '4 8')}</Polys>
</Piece></PolyData></VTKFile>`;

const CAMERA = {
    position: [1, 0.5, 5],
    focalPoint: [1, 0.5, 0],
    viewUp: [0, 1, 0],
    parallel: true,
    parallelScale: 1,
};

async function open(page, traits = {}) {
    const errors = [];
    page.on('pageerror', (e) => errors.push(e.message));
    await page.route('http://widget.test/**', (route) => {
        const js = route.request().url().endsWith('/widget.js');
        return route.fulfill({
            contentType: js ? 'text/javascript' : 'text/html',
            body: js ? readFileSync(MODULE) : '<body style="margin:0"><div id="cell"></div>',
        });
    });
    await page.goto('http://widget.test/');
    await page.evaluate(
        async ({ vtp, traits }) => {
            const listeners = new Map();
            const state = {
                vtp: new DataView(new TextEncoder().encode(vtp).buffer),
                color_key: '',
                colormap: 'Cool to Warm',
                edges: false,
                height: 400,
                camera: null,
                picked: null,
                selection: [],
                clip_plane: null,
                ...traits,
            };
            const fire = (name) => {
                for (const f of listeners.get(`change:${name}`) ?? []) f();
            };
            window.model = {
                saves: 0,
                state,
                get: (name) => state[name],
                set: (name, value) => {
                    state[name] = value;
                    fire(name);
                },
                save_changes() {
                    this.saves++;
                },
                on: (event, f) =>
                    listeners.set(event, [...(listeners.get(event) ?? []), f]),
                off: (event, f) =>
                    listeners.set(event, (listeners.get(event) ?? []).filter((g) => g !== f)),
                count: () => [...listeners.values()].flat().length,
            };
            const widget = (await import('http://widget.test/widget.js')).default;
            window.dispose = widget.render({ model, el: document.getElementById('cell') });
        },
        { vtp: SQUARES, traits }
    );
    return errors;
}

const state = (page, name) => page.evaluate((n) => window.model.state[n], name);

/** Click a point of the plane z = 0, which CAMERA shows one unit to 200 pixels. */
async function clickAt(page, x, y, options = {}) {
    const box = await page.locator('canvas').boundingBox();
    await page.locator('canvas').click({
        position: { x: box.width / 2 + (x - 1) * 200, y: 200 - (y - 0.5) * 200 },
        ...options,
    });
}

/** The colour of a pixel of the drawn scene, from a screenshot of it. */
async function pixelAt(page, x, y) {
    const box = await page.locator('canvas').boundingBox();
    const shot = await page.screenshot({
        clip: {
            x: Math.round(box.x + box.width / 2 + (x - 1) * 200),
            y: Math.round(box.y + 200 - (y - 0.5) * 200),
            width: 1,
            height: 1,
        },
    });
    return page.evaluate(async (data) => {
        const image = await createImageBitmap(await (await fetch(data)).blob());
        const canvas = new OffscreenCanvas(1, 1);
        canvas.getContext('2d').drawImage(image, 0, 0);
        return [...canvas.getContext('2d').getImageData(0, 0, 1, 1).data].slice(0, 3);
    }, `data:image/png;base64,${shot.toString('base64')}`);
}

test('a click reports the cell by its number in the mesh', async ({ page }) => {
    const errors = await open(page, { camera: CAMERA });
    await clickAt(page, 1.9, 0.9);
    await expect.poll(() => state(page, 'picked')).not.toBeNull();
    const picked = await state(page, 'picked');
    expect(picked).toMatchObject({
        cell: 4,
        cell_type: 'quad',
        point: 50,
        cell_data: { tag: [2.5] },
        point_data: { height: [2] },
    });
    expect(picked.position[0]).toBeCloseTo(1.9, 1);
    expect(picked.position[1]).toBeCloseTo(0.9, 1);
    expect(await page.evaluate(() => window.model.saves)).toBeGreaterThan(0);

    // Beside the mesh: nothing is picked.
    await clickAt(page, 1, 1.3);
    await expect.poll(() => state(page, 'picked')).toBeNull();
    expect(errors).toEqual([]);
});

test('Shift+click edits the selection, and Python can set it', async ({ page }) => {
    const errors = await open(page, { camera: CAMERA });
    await clickAt(page, 0.5, 0.5, { modifiers: ['Shift'] });
    await expect.poll(() => state(page, 'selection')).toEqual([7]);
    await clickAt(page, 1.5, 0.5, { modifiers: ['Shift'] });
    await expect.poll(() => state(page, 'selection')).toEqual([7, 4]);
    await clickAt(page, 0.5, 0.5, { modifiers: ['Shift'] });
    await expect.poll(() => state(page, 'selection')).toEqual([4]);
    expect(await state(page, 'picked')).toBeNull();

    await page.mouse.move(0, 0);
    const [left, right] = [await pixelAt(page, 0.5, 0.5), await pixelAt(page, 1.5, 0.5)];
    expect(left).not.toEqual(right);
    await page.evaluate(() => window.model.set('selection', []));
    await expect.poll(() => pixelAt(page, 1.5, 0.5)).toEqual(left);
    expect(errors).toEqual([]);
});

test('colours, clip and edges follow the model', async ({ page }) => {
    const errors = await open(page, { camera: CAMERA });
    const plain = await pixelAt(page, 0.5, 0.5);
    await page.evaluate(() => window.model.set('color_key', 'cell:tag:-1'));
    const [low, high] = [await pixelAt(page, 0.5, 0.5), await pixelAt(page, 1.5, 0.5)];
    // Cool to warm: blue for the smaller tag, red for the larger.
    expect(low[2]).toBeGreaterThan(low[0]);
    expect(high[0]).toBeGreaterThan(high[2]);
    await expect(page.getByText('tag', { exact: true })).toBeVisible();

    await page.evaluate(() => window.model.set('color_key', ''));
    expect(await pixelAt(page, 0.5, 0.5)).toEqual(plain);
    await expect(page.getByText('tag', { exact: true })).toBeHidden();

    // `flip` keeps what lies above the plane.
    await page.evaluate(() => window.model.set('clip_plane', { axis: 0, t: 0.5, flip: true }));
    expect(await pixelAt(page, 0.5, 0.5)).not.toEqual(plain);
    expect(await pixelAt(page, 1.5, 0.5)).toEqual(plain);
    expect(errors).toEqual([]);
});

test('turning the view reports the camera, and a new surface keeps it', async ({ page }) => {
    const errors = await open(page);
    const box = await page.locator('canvas').boundingBox();
    await page.mouse.move(box.x + 200, 200);
    await page.mouse.down();
    await page.mouse.move(box.x + 300, 260, { steps: 4 });
    await page.mouse.up();
    await expect.poll(() => state(page, 'camera')).not.toBeNull();
    // Let the last report through; a drag is no click.
    await page.waitForTimeout(400);
    expect(await state(page, 'picked')).toBeNull();
    const turned = await state(page, 'camera');

    await page.evaluate(() => {
        const bytes = new Uint8Array(window.model.state.vtp.buffer).slice();
        window.model.set('vtp', new DataView(bytes.buffer));
    });
    await page.waitForTimeout(400);
    expect(await state(page, 'camera')).toEqual(turned);

    await page.evaluate((camera) => window.model.set('camera', camera), CAMERA);
    await clickAt(page, 0.1, 0.1);
    await expect.poll(async () => (await state(page, 'picked'))?.cell).toBe(7);
    expect(errors).toEqual([]);
});

test('closing the view leaves nothing behind', async ({ page }) => {
    const errors = await open(page);
    await expect(page.locator('canvas')).toHaveCount(1);
    await page.evaluate(() => window.dispose());
    await expect(page.locator('#cell > *')).toHaveCount(0);
    expect(await page.evaluate(() => window.model.count())).toBe(0);
    await page.setViewportSize({ width: 500, height: 500 });
    expect(errors).toEqual([]);
});

test.describe('on a HiDPI screen', () => {
    test.use({ deviceScaleFactor: 2 });

    test('a click hits what is under it', async ({ page }) => {
        const errors = await open(page, { camera: CAMERA });
        await clickAt(page, 1.9, 0.9);
        await expect.poll(async () => (await state(page, 'picked'))?.cell).toBe(4);
        await clickAt(page, 0.1, 0.1);
        await expect.poll(async () => (await state(page, 'picked'))?.cell).toBe(7);
        await clickAt(page, 1.9, 0.1, { modifiers: ['Shift'] });
        await expect.poll(() => state(page, 'selection')).toEqual([4]);
        expect(errors).toEqual([]);
    });
});
