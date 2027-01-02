/** A store directory is one sample of a workspace (doc/datasets.md). */
import assert from 'node:assert/strict';
import { test } from 'node:test';

import { sampleFiles, sampleOf } from '../../../src/viewer/src/dataset/stores.ts';
import { suggestSource } from '../../../src/viewer/src/dataset/suggest.ts';

test('a file in a store belongs to the store', () => {
    assert.equal(sampleOf('runs/a.pmsh/_tensordict/points.memmap'), 'runs/a.pmsh');
    assert.equal(sampleOf('b.zarr/points/c/0/0'), 'b.zarr');
    assert.equal(sampleOf('f.BP/md.idx'), 'f.BP');
    assert.equal(sampleOf('a.zarr/x.pmsh/meta.json'), 'a.zarr'); // the outermost
});

test('anything else is its own sample', () => {
    assert.equal(sampleOf('a.vtu'), 'a.vtu');
    assert.equal(sampleOf('a.zarr'), 'a.zarr'); // a file of that name
    assert.equal(sampleOf('zarr/a.vtu'), 'zarr/a.vtu');
    assert.equal(sampleOf('.zarrs/a.vtu'), '.zarrs/a.vtu');
});

test('stores are grouped, listed once and suggested as a pattern', () => {
    const files = [
        'out_1.pmsh/meta.json',
        'out_1.pmsh/_tensordict/meta.json',
        'notes.txt',
        'out_2.pmsh/meta.json',
    ];
    const samples = sampleFiles(files);
    assert.deepEqual([...samples.keys()], ['out_1.pmsh', 'notes.txt', 'out_2.pmsh']);
    assert.deepEqual(samples.get('out_1.pmsh'), files.slice(0, 2));
    assert.deepEqual(suggestSource(['out_1.pmsh', 'out_2.pmsh'], [...samples.keys()]), {
        Pattern: 'out_*.pmsh',
    });
});
