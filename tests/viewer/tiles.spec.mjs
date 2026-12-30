/**
 * 3D Tiles streaming: the overview, refinement on zoom, the memory budget,
 * recolouring, picking, folders, and leaving the mode again.
 *
 * The tileset is the committed sample (`tools/gen_viewer_tileset.py`): three
 * levels, so refinement is real. Assertions go through `__viewerState.tiles`,
 * except for one that compares pixels to be sure that something is drawn.
 */
import path from 'node:path';
import { fileURLToPath } from 'node:url';

import { expect, test } from '@playwright/test';

test.use({ serviceWorkers: 'block' });

const SAMPLE = fileURLToPath(new URL('../../src/viewer/public/samples/terrain', import.meta.url));

const tiles = (page) => page.evaluate(() => window.__viewerState.tiles);
const status = (page) => page.evaluate(() => window.__viewerState.status);
const settled = (page) => expect.poll(async () => (await tiles(page))?.settled ?? false).toBe(true);

async function openSample(page) {
    await page.goto('./?tileset=samples/terrain/tileset.json');
    await expect.poll(() => status(page)).toBe('ready');
    await settled(page);
}

/** Zoom in on the middle of the view until nothing coarser than `level` is on screen there. */
async function zoomIn(page, steps = 12) {
    const box = await page.locator('#render').boundingBox();
    await page.mouse.move(box.x + box.width / 2, box.y + box.height / 2);
    for (let i = 0; i < steps; i++) {
        await page.mouse.wheel(0, -200);
        await page.waitForTimeout(30);
    }
    await settled(page);
}

test('a tileset opens from its address, overview first, without waiting for WebAssembly', async ({ page }) => {
    // Hold the module back: the overview must not need it.
    let release = () => {};
    const held = new Promise((resolve) => (release = resolve));
    await page.route('**/*.wasm', async (route) => {
        await held;
        await route.continue();
    });
    const asked = [];
    page.on('request', (request) => request.url().endsWith('.glb') && asked.push(request.url()));
    await openSample(page);
    const t = await tiles(page);
    // The overview comes alone; what is below it is only asked for once it is there.
    expect(asked[0]).toContain('tiles/0/0_0_0.glb');
    expect(asked.length).toBe(t.fetches);
    expect(t.total).toBe(29);
    expect(t.levels).toBe(3);
    expect(t.overviewMs).toBeGreaterThan(0);
    expect(await page.evaluate(() => window.__viewerState.name)).toBe('terrain');
    await expect(page.locator('#info')).toContainText('4,608');
    release();
});

test('zooming in refines what is in view, and zooming out needs nothing new', async ({ page }) => {
    // Choose the coarse setting before any tile arrives: at the default one a fast
    // machine can have asked for all of them, and then zooming in has nothing new to ask for.
    let release = () => {};
    const held = new Promise((resolve) => (release = resolve));
    await page.route('**/*.glb', async (route) => {
        await held;
        await route.continue();
    });
    await page.goto('./?tileset=samples/terrain/tileset.json');
    await page.selectOption('#tiles-detail', '16');
    release();
    await expect.poll(() => status(page)).toBe('ready');
    await settled(page);
    const before = await tiles(page);
    expect(before.fetches).toBeLessThan(before.total);

    await page.selectOption('#tiles-detail', '1');
    await zoomIn(page);
    const near = await tiles(page);
    expect(near.deepest).toBe(2);
    expect(near.fetches).toBeGreaterThan(before.fetches);
    expect(near.failed).toBe(0);

    await page.selectOption('#tiles-detail', '16');
    await page.click('#tool-reset');
    await settled(page);
    const back = await tiles(page);
    expect(back.drawnTiles).toEqual(before.drawnTiles);
    expect(back.fetches).toBe(near.fetches);
    expect(back.bytes).toBeLessThanOrEqual(back.budget);
});

test('tiles are drawn with one transform, so that no pinholes open between them', async ({ page }) => {
    // vtk.js moves the points of each buffer by an offset of its own, unless told otherwise.
    // A shared vertex would then round differently in two tiles. See `uploadWithRanges`.
    await page.addInitScript(() => {
        window.__drawn = [];
        const proto = WebGL2RenderingContext.prototype;
        const names = new WeakMap();
        let current = '';
        const { getUniformLocation, uniformMatrix4fv, drawElements } = proto;
        proto.getUniformLocation = function (program, name) {
            const location = getUniformLocation.call(this, program, name);
            if (location) names.set(location, name);
            return location;
        };
        proto.uniformMatrix4fv = function (location, transpose, value, ...rest) {
            if (names.get(location) === 'MCPCMatrix') current = Array.from(value).join();
            return uniformMatrix4fv.call(this, location, transpose, value, ...rest);
        };
        proto.drawElements = function (mode, count, ...rest) {
            if (count > 300) window.__drawn.push(current);
            return drawElements.call(this, mode, count, ...rest);
        };
    });
    await openSample(page);
    await page.selectOption('#tiles-detail', '1');
    await settled(page);
    // The same view once more, with everything loaded.
    await page.evaluate(() => (window.__drawn = []));
    await page.locator('#view-light summary').click();
    await page.check('#light-cull');
    await expect.poll(() => page.evaluate(() => window.__drawn.length)).toBeGreaterThan(3);
    expect(await page.evaluate(() => new Set(window.__drawn).size)).toBe(1);
});

test('changing the field, the map and the range fetches nothing', async ({ page }) => {
    await openSample(page);
    const { fetches } = await tiles(page);
    const shot = () => page.locator('#render').screenshot();
    const plain = await shot();

    await page.selectOption('#color-by', 'point:height (m):-1');
    await expect(page.locator('#legend .legend-title')).toHaveText('height (m)');
    // The range is that of the full mesh, whatever is loaded.
    const max = Number(await page.locator('#legend .legend-max').inputValue());
    expect(max).toBeGreaterThan(290);
    expect(max).toBeLessThan(340);
    const coloured = await shot();
    expect(coloured.equals(plain)).toBe(false);

    await page.selectOption('#colormap', { index: 3 });
    await page.selectOption('#color-bands', '5');
    await page.selectOption('#color-by', 'cell:region:-1');
    await expect(page.locator('#legend .legend-cats')).toContainText('summit');
    const regions = await shot();
    expect(regions.equals(coloured)).toBe(false);

    await page.locator('#view-clip summary').click();
    await page.check('#clip-on');
    expect((await shot()).equals(regions)).toBe(false);
    expect((await tiles(page)).fetches).toBe(fetches);
});

test('inspecting reports the values under the pointer in the source coordinates', async ({ page }) => {
    await openSample(page);
    await page.selectOption('#tiles-detail', '1');
    await settled(page);
    await page.locator('#view-buttons [data-view="top"]').click();
    await settled(page);
    await page.click('#tool-inspect');
    const box = await page.locator('#render').boundingBox();
    await page.mouse.click(box.x + box.width / 2 + 40, box.y + box.height / 2 - 40);
    await expect.poll(() => page.evaluate(() => window.__viewerState.picked !== null)).toBe(true);
    const picked = await page.evaluate(() => window.__viewerState.picked);
    expect(picked.tile.name).toMatch(/^tiles\/\d\/\d_\d_\d\.glb$/);
    expect(Math.abs(picked.position[0])).toBeLessThan(1000);
    expect(picked.position[0]).toBeGreaterThan(0);
    expect(picked.position[1]).toBeGreaterThan(0);
    const height = picked.pointValues.find((v) => v.name === 'height (m)');
    expect(height.components[0]).toBeCloseTo(picked.position[2], 1);
    expect(picked.cellValues[0].name).toMatch(/^region: (lowland|slope|summit)$/);
});

test('a folder opens without a server, and a mesh opens over it again', async ({ page }) => {
    await page.goto('./');
    await expect.poll(() => status(page)).toBe('idle');
    await page.locator('#tiles-folder').setInputFiles(SAMPLE);
    await expect.poll(async () => (await tiles(page))?.drawn ?? 0).toBeGreaterThan(0);
    await settled(page);
    await expect(page.locator('#tiles-section')).toBeVisible();
    // Tools that need the whole surface are off, by mouse and by key.
    for (const id of ['ops-section', 'convert-section', 'selection-section', 'groups-section', 'stats-section', 'features-section', 'tool-select', 'tool-table', 'tool-fit']) {
        await expect(page.locator(`#${id}`)).toBeHidden();
    }
    await page.locator('#render').click({ position: { x: 5, y: 5 } });
    await page.keyboard.press('s');
    expect(await page.evaluate(() => window.__viewerState.selection.tool)).toBe('off');
    await page.keyboard.press('t');
    await expect(page.locator('#table-panel')).toBeHidden();

    await page.getByRole('button', { name: 'Cube (surface)' }).click();
    await expect.poll(() => tiles(page)).toBe(null);
    await expect.poll(() => status(page)).toBe('ready');
    expect(await page.evaluate(() => window.__viewerState.numCells)).toBe(6);
    await expect(page.locator('#tiles-section')).toBeHidden();
    await expect(page.locator('#ops-section')).toBeVisible();
    await expect(page.locator('#tool-select')).toBeVisible();
});

test('a missing tile leaves its parent on screen and says so', async ({ page }) => {
    let gone = '';
    await page.route('**/terrain/tiles/1/*.glb', async (route) => {
        const name = path.basename(new URL(route.request().url()).pathname);
        gone ||= name;
        if (name === gone) await route.fulfill({ status: 404, body: '' });
        else await route.continue();
    });
    await page.goto('./?tileset=samples/terrain/tileset.json');
    await expect.poll(() => status(page)).toBe('ready');
    await page.selectOption('#tiles-detail', '1');
    await expect.poll(async () => (await tiles(page)).failed).toBe(1);
    await settled(page);
    expect((await tiles(page)).drawnTiles).toEqual(['tiles/0/0_0_0.glb']);
    await expect(page.locator('#status')).toContainText('404');
});

test('what is not a tileset is reported', async ({ page }) => {
    await page.route((url) => url.pathname.endsWith('/nothing/tileset.json'), (route) => route.fulfill({ status: 404 }));
    await page.goto('./?tileset=samples/nothing/tileset.json');
    await expect.poll(() => status(page)).toBe('error');
    await expect(page.locator('#status')).toContainText('404');
    await page.route(
        (url) => url.pathname.endsWith('/terrain/tileset.json'),
        (route) => route.fulfill({ json: { asset: { version: '1.1' }, root: { geometricError: 1, boundingVolume: { region: [0, 0, 1, 1, 0, 1] } } } }),
    );
    await page.goto('./?tileset=samples/terrain/tileset.json');
    await expect.poll(() => status(page)).toBe('error');
    await expect(page.locator('#status')).toContainText('region');
});
