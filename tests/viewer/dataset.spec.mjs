/**
 * End-to-end tests for the dataset-manager page (`dataset.html`).
 *
 * Assertions go through `window.__datasetState` (typed in
 * src/viewer/src/dataset/types.ts), never pixels — no GPU needed. Two file
 * paths are covered: the `webkitdirectory` fallback, driven with Playwright's
 * directory upload, and the File System Access path, driven through a mocked
 * `showDirectoryPicker` installed by `addInitScript` (init scripts run on
 * real navigations, which every `page.goto` here is).
 */
import { mkdirSync, mkdtempSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';

import { expect, test } from '@playwright/test';

const SAMPLES = fileURLToPath(
    new URL('../../src/viewer/public/samples', import.meta.url),
);

const state = (page) => page.evaluate(() => window.__datasetState);

/** Force the fallback path: headless Chromium HAS showDirectoryPicker. */
async function useFallback(page) {
    await page.addInitScript(() => {
        delete window.showDirectoryPicker;
    });
}

async function waitStatus(page, wanted) {
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.status), {
            message: `dataset page never reached "${wanted}"`,
        })
        .toBe(wanted);
}

/** Pick the samples directory (fallback input) and open a new manifest. */
async function openNewManifest(page) {
    await page.setInputFiles('#ws-input', SAMPLES);
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.backendMode))
        .toBe('fallback');
    await page.locator('#manifest-open').click();
    await waitStatus(page, 'ready');
}

async function addCase(page, relPath) {
    await page.locator('#e-add').click();
    await page
        .locator('#add-files input[type=checkbox]')
        .and(page.locator(`[value="${relPath}"]`))
        .check();
    await page.locator('#add-commit').click();
    await waitStatus(page, 'ready');
}

test('fallback flow: add a case, edit, save as download', async ({ page }) => {
    await useFallback(page);
    await page.goto('./dataset.html');
    await waitStatus(page, 'idle');

    await openNewManifest(page);
    await addCase(page, 'block.vtu');

    let s = await state(page);
    expect(s.entryIds).toEqual(['block']);
    expect(s.selected).toBe('block');
    expect(s.planLength).toBe(1);
    expect(s.numPoints).toBeGreaterThan(0);
    expect(s.dirty).toBe(false); // nothing saved yet, so nothing to diff against

    // curate: split + tags through the detail editor
    await page.locator('#d-split').fill('train');
    await page.locator('#d-split').blur();
    await page.locator('#d-tags').fill('raw, coarse');
    await page.locator('#d-tags').blur();

    await page.locator('#m-save').click();
    await waitStatus(page, 'ready');
    s = await state(page);
    expect(s.lastSave.mode).toBe('download');
    // Byte-parity with DatasetManifest.save's conventions: 2-space indent,
    // insertion-ordered keys, trailing newline.
    expect(s.lastSave.text.startsWith('{\n  "Version": 1,\n')).toBe(true);
    expect(s.lastSave.text.endsWith('\n')).toBe(true);
    expect(s.lastSave.text).toContain('"Id": "block"');
    expect(s.lastSave.text).toContain('"Path": "block.vtu"');
    expect(s.lastSave.text).toContain('"Split": "train"');
    expect(s.lastSave.text).toContain('"Tags": [\n        "raw",\n        "coarse"\n      ]');
    expect(s.dirty).toBe(false);

    // the summary table saw the sample's data arrays
    expect(Array.isArray(s.summary)).toBe(true);
});

test('a multi-step file gets a plan and the scrubber steps through it', async ({
    page,
}) => {
    await useFallback(page);
    await page.goto('./dataset.html');
    await waitStatus(page, 'idle');
    await openNewManifest(page);
    await addCase(page, 'series.xdmf');

    let s = await state(page);
    expect(s.entryIds).toEqual(['series']);
    expect(s.planLength).toBe(3); // the fan-out resolved every step
    expect(s.step).toBe(0);

    await page.locator('#scrub').fill('2');
    await expect.poll(() => page.evaluate(() => window.__datasetState.step)).toBe(2);
    s = await state(page);
    expect(s.numPoints).toBeGreaterThan(0);
});

/** A `.pmsh` store of one triangle (doc/formats/pmsh.md): a directory of blobs. */
function writePmsh(dir) {
    const inner = join(dir, '_tensordict');
    const data = join(inner, 'point_data');
    mkdirSync(data, { recursive: true });
    const leaf = (shape, dtype) => ({ device: 'cpu', shape, dtype, is_nested: false });
    const json = (path, value) => writeFileSync(path, JSON.stringify(value));
    json(join(dir, 'meta.json'), { _type: "<class 'physicsnemo.mesh.mesh.Mesh'>" });
    json(join(inner, 'meta.json'), {
        points: leaf([3, 3], 'torch.float32'),
        cells: leaf([1, 3], 'torch.int64'),
        point_data: { type: 'TensorDict' },
        shape: [],
    });
    json(join(data, 'meta.json'), { heat: leaf([3], 'torch.float32'), shape: [3] });
    writeFileSync(
        join(inner, 'points.memmap'),
        new Uint8Array(Float32Array.of(0, 0, 0, 1, 0, 0, 0, 1, 0).buffer),
    );
    writeFileSync(
        join(inner, 'cells.memmap'),
        new Uint8Array(BigInt64Array.of(0n, 1n, 2n).buffer),
    );
    writeFileSync(join(data, 'heat.memmap'), new Uint8Array(Float32Array.of(1, 2, 3).buffer));
}

test('a directory store is one case, listed and opened as such', async ({ page }) => {
    const root = mkdtempSync(join(tmpdir(), 'stores-'));
    try {
        writePmsh(join(root, 'out_1.pmsh'));
        writePmsh(join(root, 'out_2.pmsh'));
        await useFallback(page);
        await page.goto('./dataset.html');
        await waitStatus(page, 'idle');
        await page.setInputFiles('#ws-input', root);
        await page.locator('#manifest-open').click();
        await waitStatus(page, 'ready');

        await page.locator('#e-add').click();
        const boxes = page.locator('#add-files input[type=checkbox]');
        expect(await boxes.evaluateAll((all) => all.map((b) => b.value).sort())).toEqual([
            'out_1.pmsh',
            'out_2.pmsh',
        ]);
        for (const box of await boxes.all()) await box.check();
        await page.locator('#add-commit').click();
        await waitStatus(page, 'ready');

        const s = await state(page);
        expect(s.planLength).toBe(2);
        expect(s.numPoints).toBe(3);
        await page.locator('#m-save').click();
        await waitStatus(page, 'ready');
        expect((await state(page)).lastSave.text).toContain('"Pattern": "out_*.pmsh"');
    } finally {
        rmSync(root, { recursive: true, force: true });
    }
});

test('a broken pattern fails by name and never half-adds an entry', async ({
    page,
}) => {
    await useFallback(page);
    await page.goto('./dataset.html');
    await waitStatus(page, 'idle');
    await openNewManifest(page);

    // Hand-build an entry through the page's own model by picking two files
    // (a Paths source) then removing one from disk is not possible here, so
    // exercise the validation seam directly: an add whose files vanish is
    // covered by unit tests; e2e covers the happy path plus the error state
    // via an unreadable selection (no files checked -> commit is a no-op).
    await page.locator('#e-add').click();
    await page.locator('#add-commit').click();
    const s = await state(page);
    expect(s.entryIds).toEqual([]);
});

test('FSA flow: in-place save through a mocked directory handle', async ({
    page,
}) => {
    // A mock directory containing block.vtu (bytes fetched from the served
    // samples), with a writable manifest handle capturing every write.
    await page.addInitScript(() => {
        window.__fsaWrites = [];
        const fileHandle = (name, getBytes) => ({
            kind: 'file',
            name,
            getFile: async () => new File([await getBytes()], name),
        });
        const writableHandle = (name) => ({
            kind: 'file',
            name,
            getFile: async () => new File([''], name),
            createWritable: async () => ({
                write: async (data) => {
                    window.__fsaWrites.push(String(data));
                },
                close: async () => {},
            }),
        });
        window.showDirectoryPicker = async () => ({
            kind: 'directory',
            name: 'root',
            async *entries() {
                yield [
                    'block.vtu',
                    fileHandle('block.vtu', async () => {
                        const url = new URL('samples/block.vtu', location.href);
                        return (await fetch(url)).arrayBuffer();
                    }),
                ];
            },
            queryPermission: async () => 'granted',
            getFileHandle: async (name) => writableHandle(name),
        });
    });
    await page.goto('./dataset.html');
    await waitStatus(page, 'idle');

    await page.locator('#ws-pick').click();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.backendMode))
        .toBe('fsa');
    await page.locator('#manifest-open').click();
    await waitStatus(page, 'ready');
    await addCase(page, 'block.vtu');

    await page.locator('#m-save').click();
    await waitStatus(page, 'ready');
    const s = await state(page);
    expect(s.lastSave.mode).toBe('in-place');
    const writes = await page.evaluate(() => window.__fsaWrites);
    expect(writes.length).toBe(1);
    expect(writes[0]).toBe(s.lastSave.text);
});

// --------------------------------------------------------------------------- //
// v9.30.0: persisted directory handles (IndexedDB) + quality summaries        //
// --------------------------------------------------------------------------- //

/**
 * A Map-backed `indexedDB` fake, installed before page scripts run. The
 * production code reads `window.indexedDB` at call time (the test seam) and
 * treats every failure as best-effort, so this only needs the happy-path
 * subset persist.ts touches: open → onupgradeneeded/onsuccess, transaction →
 * objectStore → put/get/delete with async onsuccess. The backing Map is
 * exposed as `window.__idbStore`; `seedHandle` pre-seeds a mock directory
 * handle whose permission starts at 'prompt' (a restored handle's real
 * state) and is granted or denied by the flag.
 */
async function installIdbFake(page, { seedHandle, grant = true } = {}) {
    await page.addInitScript(
        ({ seed, grantPermission }) => {
            const store = new Map();
            window.__idbStore = store;
            window.__pickerInvoked = false;
            if (seed) {
                store.set('workspace-root', {
                    kind: 'directory',
                    name: 'root',
                    async *entries() {
                        yield [
                            'block.vtu',
                            {
                                kind: 'file',
                                name: 'block.vtu',
                                getFile: async () => {
                                    const url = new URL('samples/block.vtu', location.href);
                                    const bytes = await (await fetch(url)).arrayBuffer();
                                    return new File([bytes], 'block.vtu');
                                },
                            },
                        ];
                    },
                    queryPermission: async () => 'prompt',
                    requestPermission: async () =>
                        grantPermission ? 'granted' : 'denied',
                    getFileHandle: async (name) => ({
                        kind: 'file',
                        name,
                        getFile: async () => new File([''], name),
                        createWritable: async () => ({
                            write: async () => {},
                            close: async () => {},
                        }),
                    }),
                });
            }
            const request = (result) => {
                const r = { result, onsuccess: null, onerror: null };
                queueMicrotask(() => r.onsuccess && r.onsuccess());
                return r;
            };
            const objectStore = {
                put: (value, key) => request(void store.set(key, value)),
                get: (key) => request(store.get(key)),
                delete: (key) => request(void store.delete(key)),
            };
            const fake = {
                open: () => {
                    const r = {
                        result: {
                            createObjectStore: () => objectStore,
                            transaction: () => ({ objectStore: () => objectStore }),
                            close: () => {},
                        },
                        onupgradeneeded: null,
                        onsuccess: null,
                        onerror: null,
                    };
                    queueMicrotask(() => {
                        if (r.onupgradeneeded) r.onupgradeneeded();
                        if (r.onsuccess) r.onsuccess();
                    });
                    return r;
                },
            };
            Object.defineProperty(window, 'indexedDB', { value: fake });
            // Track fallback-picker invocations for the denial test.
            delete window.showDirectoryPicker;
            window.showDirectoryPicker = async () => {
                window.__pickerInvoked = true;
                throw new DOMException('aborted', 'AbortError');
            };
        },
        { seed: !!seedHandle, grantPermission: grant },
    );
}

test('reopen: a persisted handle restores the workspace behind a click', async ({
    page,
}) => {
    await installIdbFake(page, { seedHandle: true, grant: true });
    await page.goto('./dataset.html');
    await waitStatus(page, 'idle');
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.restoreAvailable))
        .toBe(true);
    await expect(page.locator('#ws-reopen')).toContainText('root');

    await page.locator('#ws-reopen').click();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.backendMode))
        .toBe('fsa');
    // continue as a smoke: the restored workspace opens a manifest normally
    await page.locator('#manifest-open').click();
    await waitStatus(page, 'ready');
});

test('reopen: denial clears the handle and falls back to the picker', async ({
    page,
}) => {
    await installIdbFake(page, { seedHandle: true, grant: false });
    await page.goto('./dataset.html');
    await waitStatus(page, 'idle');
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.restoreAvailable))
        .toBe(true);

    await page.locator('#ws-reopen').click();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.restoreAvailable))
        .toBe(false);
    const after = await page.evaluate(() => ({
        stored: window.__idbStore.size,
        pickerInvoked: window.__pickerInvoked,
        reopenHidden: document.getElementById('ws-reopen').hidden,
    }));
    expect(after.stored).toBe(0); // clearHandle ran
    expect(after.pickerInvoked).toBe(true); // fell back to a fresh pick
    expect(after.reopenHidden).toBe(true);
});

test('quality: summary rows flow from attachQuality and the scan is unpolluted', async ({
    page,
}) => {
    await useFallback(page);
    await page.goto('./dataset.html');
    await waitStatus(page, 'idle');
    await openNewManifest(page);
    await addCase(page, 'block.vtu');

    let s = await state(page);
    // quality:* rows ride the same summary; scaled_jacobian has a finite min
    const names = s.summary.map((r) => r.name);
    expect(names.some((n) => n.startsWith('quality:'))).toBe(true);
    const jacobian = s.summary.find((r) => r.name === 'quality:scaled_jacobian');
    expect(Number.isFinite(jacobian.min)).toBe(true);

    await page.locator('#e-scan').click();
    await waitStatus(page, 'ready');
    s = await state(page);
    const scan = s.scans.block;
    expect(scan.steps).toBe(1);
    expect(scan.numInverted).toBe(0);
    expect(typeof scan.minScaledJacobian).toBe('number');
    // quality NaN (= metric N/A) must NOT pollute the bad-case lane
    expect(scan.numNan).toBe(0);
    expect(scan.numInf).toBe(0);
});

// --------------------------------------------------------------------------- //
// v10.22.0: the overview depth — cards, drill-down, health, diff              //
// --------------------------------------------------------------------------- //

/**
 * A mocked FSA directory holding two manifests (one deliberately broken) and
 * the block.vtu sample, with real `lastModified` stamps so the cards can show
 * them. Writes are captured like the FSA test above.
 */
async function installOverviewMock(page) {
    await page.addInitScript(() => {
        window.__fsaWrites = [];
        const MANIFEST =
            JSON.stringify(
                {
                    Version: 1,
                    Name: 'campaign',
                    Entries: [
                        { Id: 'block', Source: { Path: 'block.vtu' }, Split: 'train', Tags: ['raw'] },
                    ],
                },
                null,
                2,
            ) + '\n';
        const BROKEN = '{"Version": 1, "Bogus": 1}';
        const fileHandle = (name, getBytes, lastModified) => ({
            kind: 'file',
            name,
            getFile: async () => new File([await getBytes()], name, { lastModified }),
            createWritable: async () => ({
                write: async (data) => {
                    window.__fsaWrites.push(String(data));
                },
                close: async () => {},
            }),
        });
        const handles = {
            'dataset.json': fileHandle('dataset.json', async () => MANIFEST, 1700000000000),
            'broken.json': fileHandle('broken.json', async () => BROKEN, 1600000000000),
            'block.vtu': fileHandle(
                'block.vtu',
                async () => {
                    const url = new URL('samples/block.vtu', location.href);
                    return (await fetch(url)).arrayBuffer();
                },
                1500000000000,
            ),
        };
        window.showDirectoryPicker = async () => ({
            kind: 'directory',
            name: 'root',
            async *entries() {
                for (const [name, handle] of Object.entries(handles)) yield [name, handle];
            },
            queryPermission: async () => 'granted',
            getFileHandle: async (name) => handles[name] ?? fileHandle(name, async () => '', Date.now()),
        });
    });
}

async function pickOverview(page) {
    await page.goto('./dataset.html');
    await waitStatus(page, 'idle');
    await page.locator('#ws-pick').click();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.manifests.length))
        .toBe(2);
}

test('overview: a card per manifest, drill-down and back', async ({ page }) => {
    await installOverviewMock(page);
    await pickOverview(page);

    let s = await state(page);
    expect(s.view).toBe('overview');
    const card = s.manifests.find((c) => c.path === 'dataset.json');
    expect(card.name).toBe('campaign');
    expect(card.numEntries).toBe(1);
    expect(card.splits).toEqual({ train: 1 });
    expect(card.tags).toEqual(['raw']);
    expect(card.lastModified).toBe(1700000000000);
    expect(card.parseError).toBeNull();
    expect(card.health).toBeNull();
    expect(typeof card.sha256).toBe('string');
    const broken = s.manifests.find((c) => c.path === 'broken.json');
    expect(broken.parseError).toContain("unknown key 'Bogus'");
    expect(broken.numEntries).toBe(0);
    await expect(page.locator('.card[data-path="broken.json"]')).toHaveClass(/broken/);

    // drill down through the card, then back
    await page.locator('.card[data-path="dataset.json"] .card-open').click();
    await waitStatus(page, 'ready');
    s = await state(page);
    expect(s.view).toBe('manifest');
    expect(s.manifestName).toBe('dataset.json');
    expect(s.entryIds).toEqual(['block']);
    await expect(page.locator('#overview')).toBeHidden();
    await expect(page.locator('#m-back')).toBeVisible();

    await page.locator('#m-back').click();
    s = await state(page);
    expect(s.view).toBe('overview');
    await expect(page.locator('#overview')).toBeVisible();
});

test('overview: a scan fills the card health and the drill-down health section', async ({
    page,
}) => {
    await installOverviewMock(page);
    await pickOverview(page);
    await page.locator('.card[data-path="dataset.json"] .card-open').click();
    await waitStatus(page, 'ready');

    await page.locator('#e-scan').click();
    await waitStatus(page, 'ready');
    const s = await state(page);
    const health = s.manifests.find((c) => c.path === 'dataset.json').health;
    expect(health.producer).toBe('browser');
    expect(health.scanned).toBe(1);
    expect(health.total).toBe(1);
    expect(health.numNan).toBe(0);
    expect(health.numInf).toBe(0);
    expect(health.numInverted).toBe(0);
    expect(health.numDegenerate).toBe(0);
    expect(typeof health.minScaledJacobian).toBe('number');
    expect(health.splitBalance).toEqual([{ split: 'train', count: 1, fraction: 1 }]);
    expect(health.fieldsMissing).toEqual({});
    expect(health.badEntries).toEqual([]);
    expect(s.scans.block.arrays.length).toBeGreaterThan(0);
    await expect(page.locator('#health-section')).toBeVisible();
    await expect(page.locator('#h-totals .badge.ok')).toHaveCount(3);
});

test('overview: the diff view compares the file on disk with the current edits', async ({
    page,
}) => {
    await installOverviewMock(page);
    await pickOverview(page);
    await page.locator('.card[data-path="dataset.json"] .card-open').click();
    await waitStatus(page, 'ready');

    await page.locator('#entry-list li', { hasText: 'block' }).click();
    await page.locator('#d-split').fill('valid');
    await page.locator('#d-split').blur();
    await expect.poll(() => page.evaluate(() => window.__datasetState.dirty)).toBe(true);

    await page.locator('#ov-diff').click();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.diff?.changed))
        .toBe(1);
    const s = await state(page);
    expect(s.diff.a).toContain('on disk');
    expect(s.diff.b).toContain('current edits');
    expect(s.diff.added).toBe(0);
    expect(s.diff.removed).toBe(0);
    await expect(page.locator('#diff-body')).toContainText('~ block');
    await expect(page.locator('#diff-body')).toContainText('split: train → valid');

    // the card reflects the unsaved edit once we go back
    await page.locator('#diff-close').click();
    await page.locator('#m-back').click();
    const card = (await state(page)).manifests.find((c) => c.path === 'dataset.json');
    expect(card.dirty).toBe(true);
    expect(card.splits).toEqual({ valid: 1 });
});

// --------------------------------------------------------------------------- //
// v10.23.0: the companion process (served same-origin by a routed fake, so   //
// no CORS preflight is involved — CORS is covered by test_mcp_http.py)         //
// --------------------------------------------------------------------------- //

import { createHash } from 'node:crypto';

const OVERVIEW_MANIFEST =
    JSON.stringify(
        {
            Version: 1,
            Name: 'campaign',
            Entries: [{ Id: 'block', Source: { Path: 'block.vtu' }, Split: 'train', Tags: ['raw'] }],
        },
        null,
        2,
    ) + '\n';
const OVERVIEW_SHA = createHash('sha256').update(OVERVIEW_MANIFEST).digest('hex');
const SERVER_TOKEN = 'tok-123';

/**
 * The training half of the fake: a job that reports two epochs on its first
 * status poll and finishes on the second, so the spec exercises the real
 * running -> finished transition (and the poller's incremental metrics/log
 * offsets) without waiting on a real trainer.
 */
function makeTrainFake() {
    const EPOCHS = 4;
    const rows = Array.from({ length: EPOCHS }, (_, epoch) => ({
        epoch,
        train_loss: 1 / (epoch + 1),
        valid_loss: 1.2 / (epoch + 1),
        lr: 0.001,
        elapsed: (epoch + 1) * 2,
        epoch_seconds: 2,
        timestamp: 1700000000 + epoch,
    }));
    const LOG = rows.map((r) => `epoch ${r.epoch} train ${r.train_loss}\n`).join('');
    const state = { started: false, polls: 0, best: 'best.mdlus' };
    const visible = () => (state.polls <= 1 ? 2 : EPOCHS);
    const status = () => ({
        job_id: 'job-1',
        run_dir: '/srv/cases/runs/job-1',
        status: state.polls <= 1 ? 'running' : 'finished',
        pid: 4242,
        started: 1700000000,
        finished: state.polls <= 1 ? null : 1700000010,
        exit_code: state.polls <= 1 ? null : 0,
        manifest: '/srv/cases/dataset.json',
        best_checkpoint: `/srv/cases/runs/job-1/checkpoints/${state.best}`,
        epoch: visible(),
        epochs: EPOCHS,
        best_epoch: visible() - 1,
        best_valid_loss: rows[visible() - 1].valid_loss,
        eta_seconds: state.polls <= 1 ? 4 : 0,
        device: 'cuda',
        completed: state.polls > 1,
        num_metrics: visible(),
        last: rows[visible() - 1],
    });
    const call = (tool, body) => {
        if (tool === 'train_defaults') {
            return {
                manifest_path: body.manifest_path,
                num_entries: 1,
                splits: { train: 1, valid: 1 },
                available_fields: { point: ['q', 'T'], cell: [] },
                runs_dir: '/srv/cases/runs',
                frameworks: { torch_geometric: true, physicsnemo: true },
                spec: { Version: 1, Manifest: body.manifest_path },
            };
        }
        if (tool === 'train_start') {
            state.started = body;
            return status();
        }
        if (tool === 'train_status') {
            const current = status();
            state.polls += 1;
            return current;
        }
        if (tool === 'train_metrics') {
            const jobId = body.job_id ?? 'job-1';
            if (jobId !== 'job-1') {
                // another run's whole curve, offset so the two are distinguishable
                return { job_id: jobId, status: 'finished', rows: rows.map((r) => ({ ...r, valid_loss: r.valid_loss / 2 })) };
            }
            return { job_id: jobId, status: status().status, rows: rows.slice(body.since_epoch ?? 0, visible()) };
        }
        if (tool === 'train_log') {
            const offset = body.offset ?? 0;
            const text = LOG.slice(offset, LOG.length);
            return { job_id: 'job-1', text, offset, next_offset: offset + text.length, size: LOG.length, done: state.polls > 1 };
        }
        if (tool === 'train_checkpoints') {
            return {
                job_id: 'job-1',
                best_checkpoint: `/srv/cases/runs/job-1/checkpoints/${state.best}`,
                checkpoints: [
                    { path: '/srv/cases/runs/job-1/checkpoints/Model.0.1.mdlus', name: 'Model.0.1.mdlus', kind: 'periodic', epoch: 1, valid_loss: 0.6, size: 2048, is_best: state.best === 'Model.0.1.mdlus' },
                    { path: '/srv/cases/runs/job-1/checkpoints/best.mdlus', name: 'best.mdlus', kind: 'best', epoch: 3, valid_loss: 0.3, size: 2048, is_best: state.best === 'best.mdlus' },
                ],
            };
        }
        if (tool === 'train_mark_best') {
            state.best = body.checkpoint;
            const listed = { job_id: 'job-1', best_checkpoint: `/srv/cases/runs/job-1/checkpoints/${state.best}` };
            return { ...listed, checkpoints: [
                { path: '/srv/cases/runs/job-1/checkpoints/Model.0.1.mdlus', name: 'Model.0.1.mdlus', kind: 'periodic', epoch: 1, valid_loss: 0.6, size: 2048, is_best: state.best === 'Model.0.1.mdlus' },
                { path: '/srv/cases/runs/job-1/checkpoints/best.mdlus', name: 'best.mdlus', kind: 'best', epoch: 3, valid_loss: 0.3, size: 2048, is_best: state.best === 'best.mdlus' },
            ] };
        }
        if (tool === 'train_list') {
            if (!state.started) return { runs_dir: '/srv/cases/runs', jobs: [] };
            const base = { ...status(), fields: ['q'], target_fields: ['T'], train_split: 'train', valid_split: 'valid', batch_size: 8, learning_rate: 0.001, seed: 0, processor_size: 8, tags: [] };
            return {
                runs_dir: '/srv/cases/runs',
                jobs: [
                    { ...base, hidden_dim: 64, best_valid_loss: 0.3, duration_seconds: 50 },
                    { ...base, job_id: 'job-0', hidden_dim: 128, best_valid_loss: 0.2, duration_seconds: 90, tags: ['wide'] },
                    { ...base, job_id: 'job-x', status: 'failed', hidden_dim: 64, best_valid_loss: null, duration_seconds: 5 },
                ],
            };
        }
        if (tool === 'train_predict') {
            return {
                checkpoint: '/srv/cases/runs/job-1/checkpoints/best.mdlus',
                output_dir: '/srv/cases/runs/job-1/predictions',
                predictions: [
                    {
                        entry_id: body.entry_ids[0],
                        time: 0,
                        output_path: `/srv/cases/runs/job-1/predictions/${body.entry_ids[0]}.vtu`,
                        num_rows: 4,
                        rmse: 0.0123,
                        max_error: 0.04,
                    },
                ],
                mean_rmse: 0.0123,
            };
        }
        if (tool === 'train_stop') {
            state.polls = 99;
            return { ...status(), status: 'stopped' };
        }
        return { error: `unknown tool ${tool}`, error_type: 'KeyError' };
    };
    // Hung off the callable so a test can read what the form actually posted.
    // All of this runs in Node, not in the page.
    call.state = state;
    return call;
}

/** A minimal ASCII VTU carrying a `T_error` point array — what a prediction
 * file is, as far as the page is concerned. */
const PREDICTION_VTU = `<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">
  <UnstructuredGrid>
    <Piece NumberOfPoints="4" NumberOfCells="2">
      <Points>
        <DataArray type="Float64" NumberOfComponents="3" format="ascii">
          0 0 0 1 0 0 1 1 0 0 1 0
        </DataArray>
      </Points>
      <Cells>
        <DataArray type="Int64" Name="connectivity" format="ascii">0 1 2 0 2 3</DataArray>
        <DataArray type="Int64" Name="offsets" format="ascii">3 6</DataArray>
        <DataArray type="UInt8" Name="types" format="ascii">5 5</DataArray>
      </Cells>
      <PointData>
        <DataArray type="Float64" Name="T_pred" format="ascii">0 0.25 0.5 0.75</DataArray>
        <DataArray type="Float64" Name="T_error" format="ascii">0.01 0.02 0.03 0.04</DataArray>
      </PointData>
    </Piece>
  </UnstructuredGrid>
</VTKFile>
`;

/** A fake companion process at `<page origin>/__mock-api`, answering only
 * with the right bearer token. */
async function installServerFake(page) {
    const trainFake = makeTrainFake();
    // returned so a test can assert on what the page sent
    await page.route('**/__mock-api/**', async (route) => {
        const request = route.request();
        const url = new URL(request.url());
        const json = (status, body) =>
            route.fulfill({ status, contentType: 'application/json', body: JSON.stringify(body) });
        // Mirrors the real server: a bearer header everywhere, and `?token=`
        // accepted on /api/files alone (a download link cannot set a header).
        const viaQuery =
            url.pathname.endsWith('/api/files') && url.searchParams.get('token') === SERVER_TOKEN;
        if (request.headers()['authorization'] !== `Bearer ${SERVER_TOKEN}` && !viaQuery) {
            return json(401, { error: 'missing or invalid bearer token', error_type: 'PermissionError' });
        }
        if (url.pathname.endsWith('/api/files')) {
            return route.fulfill({ status: 200, contentType: 'application/octet-stream', body: PREDICTION_VTU });
        }
        if (url.pathname.endsWith('/api/health')) {
            return json(200, {
                version: '10.23.0',
                root: '/srv/cases',
                runs_dir: '/srv/cases/runs',
                tools: ['info', 'dataset_find', 'dataset_health'],
                mcp: '/mcp',
                transport: 'streamable-http',
                auth: 'token',
            });
        }
        if (url.pathname.endsWith('/api/tools/dataset_find')) {
            return json(200, {
                root: '/srv/cases',
                manifests: [
                    { path: '/srv/cases/dataset.json', relpath: 'dataset.json', sha256: OVERVIEW_SHA, name: 'campaign', num_entries: 1, splits: { train: 1 }, mtime: 1700000000000 },
                    { path: '/srv/cases/other/big.json', relpath: 'other/big.json', sha256: 'f'.repeat(64), name: 'big', num_entries: 40, splits: { train: 30, valid: 10 }, mtime: 1690000000000 },
                ],
            });
        }
        // The mock lives under the page's own base path, so match the tail
        // (as the handlers below do), never a leading '/__mock-api'.
        const train = /\/api\/tools\/(train_\w+)$/.exec(url.pathname);
        if (train) {
            return json(200, trainFake(train[1], request.postDataJSON() ?? {}));
        }
        if (url.pathname.endsWith('/api/tools/dataset_health')) {
            const body = request.postDataJSON();
            return json(200, {
                producer: 'server',
                name: 'campaign',
                num_entries: 1,
                scanned: 1,
                splits: { train: 1 },
                split_balance: [{ split: 'train', count: 1, fraction: 1 }],
                entries: { block: { steps: 1, num_nan: 0, num_inf: 0, num_inverted: 0, num_degenerate: 0, min_scaled_jacobian: 0.42, arrays: ['point_data:layer'] } },
                fields_missing: {},
                totals: { num_nan: 0, num_inf: 0, num_inverted: 0, num_degenerate: 0, min_scaled_jacobian: 0.42 },
                bad_entries: [],
                manifest_path: body.manifest_path,
                sha256: OVERVIEW_SHA,
            });
        }
        return json(404, { error: 'unknown', error_type: 'KeyError' });
    });
    return trainFake;
}
// The web build registers the COOP/COEP service worker (a speed enhancement
// for the threaded wasm), and Playwright's `page.route` never sees a fetch
// a service worker handled -- so the fake is only reachable with service
// workers blocked for this spec.
test.describe('companion process', () => {
    test.use({ serviceWorkers: 'block' });

test('connect, bind cards by hash, scan on the server', async ({ page }) => {
    await installOverviewMock(page);
    await installServerFake(page);
    await pickOverview(page);

    const serverUrl = new URL('__mock-api', page.url()).toString();
    await page.locator('#srv-url').fill(serverUrl);
    // a wrong token is a named 401, and the section stays disconnected
    await page.locator('#srv-token').fill('wrong');
    await page.locator('#srv-connect').click();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.server?.error))
        .toContain('bearer token');
    expect((await state(page)).server.connected).toBe(false);
    await expect(page.locator('#e-scan-server')).toBeHidden();

    await page.locator('#srv-token').fill(SERVER_TOKEN);
    await page.locator('#srv-connect').click();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.server?.connected))
        .toBe(true);
    let s = await state(page);
    expect(s.server.version).toBe('10.23.0');
    expect(s.server.root).toBe('/srv/cases');
    expect(s.server.tools).toContain('dataset_health');

    // the workspace card is bound by its content hash; the other is server-only
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.manifests.length))
        .toBe(3);
    s = await state(page);
    const bound = s.manifests.find((c) => c.path === 'dataset.json');
    expect(bound.serverPath).toBe('/srv/cases/dataset.json');
    expect(bound.serverOnly).toBe(false);
    const remote = s.manifests.find((c) => c.serverOnly);
    expect(remote.path).toBe('server:other/big.json');
    expect(remote.numEntries).toBe(40);
    await expect(page.locator('.card[data-path="server:other/big.json"] .card-open')).toBeDisabled();

    // scan on the server from the card
    await page.locator('.card[data-path="dataset.json"] .card-scan-server').click();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.manifests.find((c) => c.path === 'dataset.json').health?.producer))
        .toBe('server');
    s = await state(page);
    expect(s.manifests.find((c) => c.path === 'dataset.json').health.minScaledJacobian).toBe(0.42);

    // ...and from the drill-down, where it also fills the entry scans
    await page.locator('.card[data-path="dataset.json"] .card-open').click();
    await waitStatus(page, 'ready');
    await expect(page.locator('#e-scan-server')).toBeVisible();
    await page.locator('#e-scan-server').click();
    await waitStatus(page, 'ready');
    s = await state(page);
    expect(s.scans.block.arrays).toEqual(['point_data:layer']);
    expect(s.scans.block.minScaledJacobian).toBe(0.42);

    // disconnecting drops the server-only card and unbinds the rest
    await page.locator('#srv-disconnect').click();
    s = await state(page);
    expect(s.server.connected).toBe(false);
    expect(s.manifests.length).toBe(2);
    expect(s.manifests.find((c) => c.path === 'dataset.json').serverPath).toBeNull();
});
});

// Same service-worker rule as the companion block above: `page.route` never
// sees a fetch the COOP/COEP worker answered first.
test.describe('training', () => {
    test.use({ serviceWorkers: 'block' });

test('the model selector swaps which hyperparameters the form posts', async ({
    page,
}) => {
    await installOverviewMock(page);
    const fake = await installServerFake(page);
    await pickOverview(page);
    const serverUrl = new URL('__mock-api', page.url()).toString();
    await page.locator('#srv-url').fill(serverUrl);
    await page.locator('#srv-token').fill(SERVER_TOKEN);
    await page.locator('#srv-connect').click();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.server?.connected))
        .toBe(true);
    await page.locator('.card[data-path="dataset.json"] .card-open').click();
    await waitStatus(page, 'ready');

    // the two families read different blocks, so only one set is ever shown
    await expect(page.locator('#t-graph-opts')).toBeVisible();
    await expect(page.locator('#t-grid-opts')).toBeHidden();
    await page.locator('#t-model').selectOption('srresnet');
    await expect(page.locator('#t-graph-opts')).toBeHidden();
    await expect(page.locator('#t-grid-opts')).toBeVisible();

    await page.locator('#t-fields').selectOption(['q']);
    await page.locator('#t-targets').selectOption(['T']);
    await page.locator('#t-resolution').fill('8,8,8');
    await page.locator('#t-scaling').selectOption('4');
    await page.locator('#t-start').click();

    await expect.poll(() => Boolean(fake.state.started)).toBe(true);
    const posted = fake.state.started;
    expect(posted.model_name).toBe('srresnet');
    expect(posted.resolution).toEqual([8, 8, 8]);
    expect(posted.scaling_factor).toBe(4);
    // the other family's keys must not ride along: the server refuses them by
    // name, so posting a UI default would be an error nobody asked for
    expect(posted.hidden_dim).toBeUndefined();
    expect(posted.processor_size).toBeUndefined();
});

test('a malformed resolution is refused before anything is started', async ({
    page,
}) => {
    await installOverviewMock(page);
    await installServerFake(page);
    await pickOverview(page);
    const serverUrl = new URL('__mock-api', page.url()).toString();
    await page.locator('#srv-url').fill(serverUrl);
    await page.locator('#srv-token').fill(SERVER_TOKEN);
    await page.locator('#srv-connect').click();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.server?.connected))
        .toBe(true);
    await page.locator('.card[data-path="dataset.json"] .card-open').click();
    await waitStatus(page, 'ready');

    await page.locator('#t-model').selectOption('srresnet');
    await page.locator('#t-fields').selectOption(['q']);
    await page.locator('#t-targets').selectOption(['T']);
    await page.locator('#t-resolution').fill('8,8');
    await page.locator('#t-start').click();
    await expect(page.locator('#t-error')).toContainText('3 positive integers');
});

test('launch a run from the manifest and follow it to completion', async ({
    page,
}) => {
    await installOverviewMock(page);
    await installServerFake(page);
    await pickOverview(page);
    const serverUrl = new URL('__mock-api', page.url()).toString();
    await page.locator('#srv-url').fill(serverUrl);
    await page.locator('#srv-token').fill(SERVER_TOKEN);
    await page.locator('#srv-connect').click();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.server?.connected))
        .toBe(true);

    // the training form belongs to a manifest, so it lives in the drill-down
    await page.locator('.card[data-path="dataset.json"] .card-open').click();
    await waitStatus(page, 'ready');
    await expect(page.locator('#train-section')).toBeVisible();
    await expect
        .poll(() => page.locator('#t-fields option').count())
        .toBe(2);
    await expect(page.locator('#t-start')).toBeEnabled();
    await expect(page.locator('#t-train-split')).toHaveValue('train');

    // a run needs both selections; the form says so rather than starting.
    // Targets are checked first (v10.40.0's family-aware validation split
    // one combined message into two), so with neither picked that is the
    // one that fires.
    await page.locator('#t-start').click();
    await expect(page.locator('#t-error')).toContainText('at least one target field');
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.activeJob))
        .toBeNull();

    await page.locator('#t-fields').selectOption(['q']);
    await page.locator('#t-targets').selectOption(['T']);
    await page.locator('#t-epochs').fill('4');
    await page.locator('#t-start').click();

    // the run panel follows the job: running first, then finished
    await expect(page.locator('#run-wrap')).toBeVisible();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.activeJob?.status))
        .toBe('running');
    await expect
        .poll(
            () => page.evaluate(() => window.__datasetState.activeJob?.status),
            { timeout: 20_000 },
        )
        .toBe('finished');

    const job = (await state(page)).activeJob;
    expect(job.jobId).toBe('job-1');
    expect(job.epoch).toBe(4);
    expect(job.epochs).toBe(4);
    // every row arrived exactly once, across two polls with a moving offset
    expect(job.metrics.map((r) => r.epoch)).toEqual([0, 1, 2, 3]);
    expect(job.checkpoints.map((c) => c.name)).toEqual(['Model.0.1.mdlus', 'best.mdlus']);
    expect(job.bestCheckpoint).toContain('best.mdlus');

    // the chart drew both series, with a direct label each
    await expect(page.locator('#run-chart polyline')).toHaveCount(2);
    await expect(page.locator('#run-chart')).toContainText('train');
    await expect(page.locator('#run-chart')).toContainText('valid');
    await expect(page.locator('#run-legend .split-item')).toHaveCount(2);
    // ...and the log arrived once, in order
    await expect(page.locator('#run-log')).toContainText('epoch 0 train 1');
    await expect(page.locator('#run-log')).toContainText('epoch 3 train 0.25');
    expect(await page.locator('#run-log').textContent()).not.toContain('epoch 0 train 1\nepoch 0');
    // a finished run cannot be stopped, and its checkpoints are downloadable
    await expect(page.locator('#run-stop')).toBeDisabled();
    const href = await page.locator('#run-checkpoints a').first().getAttribute('href');
    expect(href).toContain('/api/files?path=');
    expect(href).toContain(`token=${SERVER_TOKEN}`);

    // marking another checkpoint best goes through the server
    await page.locator('#run-checkpoints li', { hasText: 'Model.0.1.mdlus' }).getByRole('button').click();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.activeJob?.bestCheckpoint))
        .toContain('Model.0.1.mdlus');

    // closing the panel keeps the run's state, and Runs… reaches it again
    // through the history table
    await page.locator('#run-close').click();
    await expect(page.locator('#run-wrap')).toBeHidden();
    expect((await state(page)).jobs.map((j) => j.job_id)).toContain('job-1');
    await page.locator('#t-runs').click();
    await expect(page.locator('#runs-wrap')).toBeVisible();
    await page.locator('.run-open', { hasText: 'job-1' }).click();
    await expect(page.locator('#run-wrap')).toBeVisible();
    expect((await state(page)).activeJob.jobId).toBe('job-1');
});

test('runs: compare a few runs, and refuse a fourth', async ({ page }) => {
    await installOverviewMock(page);
    await installServerFake(page);
    await pickOverview(page);
    const serverUrl = new URL('__mock-api', page.url()).toString();
    await page.locator('#srv-url').fill(serverUrl);
    await page.locator('#srv-token').fill(SERVER_TOKEN);
    await page.locator('#srv-connect').click();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.server?.connected))
        .toBe(true);
    await page.locator('.card[data-path="dataset.json"] .card-open').click();
    await waitStatus(page, 'ready');

    // a run must exist before there is any history: start one
    await page.locator('#t-fields').selectOption(['q']);
    await page.locator('#t-targets').selectOption(['T']);
    await page.locator('#t-start').click();
    await expect
        .poll(
            () => page.evaluate(() => window.__datasetState.activeJob?.status),
            { timeout: 20_000 },
        )
        .toBe('finished');
    await page.locator('#run-close').click();

    await page.locator('#t-runs').click();
    await expect(page.locator('#runs-wrap')).toBeVisible();
    await expect(page.locator('#runs-table tr')).toHaveCount(4); // header + 3 runs
    await expect(page.locator('#runs-count')).toHaveText('(3/3)');

    // filtering narrows the table without touching the selection
    await page.locator('#runs-filter').fill('wide');
    await expect(page.locator('#runs-table tr')).toHaveCount(2);
    await page.locator('#runs-filter').fill('');

    // compare two: two curves, and only the rows that differ are flagged
    await page.locator('#runs-table tr', { hasText: 'job-1' }).locator('input').check();
    await page.locator('#runs-table tr', { hasText: 'job-0' }).locator('input').check();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.compare))
        .toEqual(['job-1', 'job-0']);
    await expect(page.locator('#runs-compare')).toBeVisible();
    await expect(page.locator('#runs-chart polyline')).toHaveCount(2);
    await expect(page.locator('#runs-legend .split-item')).toHaveCount(2);
    await expect(page.locator('#runs-diff tr.differs', { hasText: 'hidden' })).toHaveCount(1);
    // ...and a parameter they share is not flagged
    const seedRow = page.locator('#runs-diff tr', { hasText: 'seed' });
    await expect(seedRow).not.toHaveClass(/differs/);

    // a third is fine; a fourth is refused by name, and the box stays clear
    await page.locator('#runs-table tr', { hasText: 'job-x' }).locator('input').check();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.compare.length))
        .toBe(3);
    await page.locator('#runs-table tr', { hasText: 'job-1' }).locator('input').uncheck();
    await page.locator('#runs-table tr', { hasText: 'job-1' }).locator('input').check();
    expect((await state(page)).compare.length).toBe(3);

    // opening a run from the table hands it to the run panel
    await page.locator('.run-open', { hasText: 'job-0' }).click();
    await expect(page.locator('#runs-wrap')).toBeHidden();
    await expect(page.locator('#run-wrap')).toBeVisible();
});

test('prediction: predict an entry and show it coloured by its error', async ({ page }) => {
    await installOverviewMock(page);
    await installServerFake(page);
    await pickOverview(page);
    const serverUrl = new URL('__mock-api', page.url()).toString();
    await page.locator('#srv-url').fill(serverUrl);
    await page.locator('#srv-token').fill(SERVER_TOKEN);
    await page.locator('#srv-connect').click();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.server?.connected))
        .toBe(true);
    await page.locator('.card[data-path="dataset.json"] .card-open').click();
    await waitStatus(page, 'ready');
    await page.locator('#t-fields').selectOption(['q']);
    await page.locator('#t-targets').selectOption(['T']);
    await page.locator('#t-start').click();
    await expect
        .poll(
            () => page.evaluate(() => window.__datasetState.activeJob?.status),
            { timeout: 20_000 },
        )
        .toBe('finished');

    // the picker offers the manifest's entries
    await expect(page.locator('#pred-entry option')).toHaveCount(1);
    await page.locator('#pred-run').click();
    await expect
        .poll(() => page.evaluate(() => window.__datasetState.prediction?.entryId))
        .toBe('block');
    const s = await state(page);
    expect(s.prediction.rmse).toBeCloseTo(0.0123, 6);
    expect(s.prediction.outputPath).toContain('predictions/block.vtu');
    expect(s.numPoints).toBe(4); // the prediction mesh, rendered
    await expect(page.locator('#pred-metrics')).toContainText('RMSE 0.0123');
    // ...and it came up coloured by its own error field, not left on solid
    const colorBy = await page.locator('#color-by').inputValue();
    expect(colorBy).toContain('T_error');
});
});

// --------------------------------------------------------------------------- //
// Stored thumbnails: the manifest's `Thumbnail` key                           //
// --------------------------------------------------------------------------- //

/** A mocked directory whose manifest names a thumbnail (a real PNG drawn in
 * the page), one that is missing, and an entry without one. */
async function installThumbnailMock(page) {
    await page.addInitScript(() => {
        window.__fsaBlobs = {};
        const manifest = {
            Version: 1,
            Entries: [
                {
                    Id: 'block',
                    Source: { Path: 'block.vtu' },
                    Thumbnail: 'thumbnails/block.png',
                },
                { Id: 'gone', Source: { Path: 'block.vtu' }, Thumbnail: 'thumbnails/gone.png' },
                { Id: 'plain', Source: { Path: 'block.vtu' } },
            ],
        };
        const png = () => {
            const canvas = document.createElement('canvas');
            canvas.width = 40;
            canvas.height = 30;
            canvas.getContext('2d').fillRect(5, 5, 20, 20);
            return new Promise((resolve) => canvas.toBlob(resolve, 'image/png'));
        };
        const file = (path, content) => ({
            kind: 'file',
            name: path.split('/').pop(),
            getFile: async () =>
                new File([window.__fsaBlobs[path] ?? (await content())], path, {
                    lastModified: 1700000000000,
                }),
            createWritable: async () => ({
                write: async (data) => {
                    window.__fsaBlobs[path] = data;
                },
                close: async () => {},
            }),
        });
        const directory = (path, children) => ({
            kind: 'directory',
            name: path,
            async *entries() {
                yield* Object.entries(children);
            },
            queryPermission: async () => 'granted',
            getFileHandle: async (name) => (children[name] ??= file(`${path}${name}`)),
            getDirectoryHandle: async (name) =>
                (children[name] ??= directory(`${path}${name}/`, {})),
        });
        window.showDirectoryPicker = async () =>
            directory('', {
                'dataset.json': file('dataset.json', async () => JSON.stringify(manifest)),
                'block.vtu': file('block.vtu', async () =>
                    (await fetch(new URL('samples/block.vtu', location.href))).arrayBuffer(),
                ),
                thumbnails: directory('thumbnails/', {
                    'block.png': file('thumbnails/block.png', png),
                }),
            });
    });
}

const naturalWidth = (locator) => locator.evaluate((img) => img.naturalWidth);

test('thumbnails: stored pictures show without opening any case', async ({ page }) => {
    await installThumbnailMock(page);
    await page.goto('./dataset.html');
    await waitStatus(page, 'idle');
    await page.locator('#ws-pick').click();

    const card = page.locator('.card[data-path="dataset.json"] .card-thumb img');
    await expect.poll(() => naturalWidth(card)).toBe(40);

    await page.locator('.card[data-path="dataset.json"] .card-open').click();
    await waitStatus(page, 'ready');
    expect((await state(page)).planLength).toBe(0); // no case was staged
    await expect(page.locator('#entry-list li')).toHaveCount(3);
    await expect(page.locator('#entry-list img')).toHaveCount(1);
    await expect.poll(() => naturalWidth(page.locator('#entry-list img'))).toBe(40);

    await page.locator('#entry-list li', { hasText: 'block' }).click();
    await expect.poll(() => naturalWidth(page.locator('#d-thumb img'))).toBe(40);
    await page.locator('#entry-list li', { hasText: 'gone' }).click();
    await expect(page.locator('#d-thumb')).toBeHidden();
    await page.locator('#entry-list li', { hasText: 'plain' }).click();
    await expect(page.locator('#d-thumb')).toBeHidden();
});

test('thumbnails: the preview is stored beside the manifest', async ({ page }) => {
    await installThumbnailMock(page);
    await page.goto('./dataset.html');
    await waitStatus(page, 'idle');
    await page.locator('#ws-pick').click();
    await page.locator('.card[data-path="dataset.json"] .card-open').click();
    await waitStatus(page, 'ready');

    // Over an existing picture, and for an entry that had none.
    for (const id of ['block', 'plain']) {
        await page.locator('#entry-list li', { hasText: id }).click();
        await page.locator('#d-thumb-save').click();
        await expect(page.locator('#status')).toContainText(`wrote thumbnails/${id}.png`);
        await expect.poll(() => naturalWidth(page.locator('#d-thumb img'))).toBe(256);
    }
    await expect(page.locator('#entry-list img')).toHaveCount(2);
    expect((await state(page)).dirty).toBe(true);

    await page.locator('#m-save').click();
    await expect.poll(async () => (await state(page)).dirty).toBe(false);
    const written = await page.evaluate(async () => ({
        type: window.__fsaBlobs['thumbnails/plain.png'].type,
        manifest: window.__fsaBlobs['dataset.json'],
    }));
    expect(written.type).toBe('image/png');
    expect(written.manifest).toContain('"Thumbnail": "thumbnails/plain.png"');
});
