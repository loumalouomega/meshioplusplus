/** Where a stored thumbnail is found: in the picked directory, else on the
 * companion process, else nowhere (`src/viewer/src/dataset/thumbs.ts`). */
import assert from 'node:assert/strict';
import { test } from 'node:test';

import {
    serverPathOf,
    thumbnailPathOf,
    ThumbnailUrls,
    workspacePathOf,
} from '../../../src/viewer/src/dataset/thumbs.ts';

test('workspacePathOf keeps a path inside the picked directory', () => {
    assert.equal(workspacePathOf('thumbnails/a.png'), 'thumbnails/a.png');
    assert.equal(workspacePathOf('./pics/../thumbnails//a.png'), 'thumbnails/a.png');
    for (const outside of ['../a.png', 'x/../../a.png', '/a.png', 'C:/a.png', 'C:\\a.png', '.']) {
        assert.equal(workspacePathOf(outside), null, outside);
    }
});

test('serverPathOf resolves against the manifest, on either system', () => {
    assert.equal(serverPathOf('t/a.png', '/data/set/dataset.json'), '/data/set/t/a.png');
    assert.equal(serverPathOf('t/a.png', 'C:\\data\\dataset.json'), 'C:\\data\\t/a.png');
    assert.equal(serverPathOf('t/a.png', 'dataset.json'), 't/a.png');
    assert.equal(serverPathOf('/pics/a.png', '/data/dataset.json'), '/pics/a.png');
});

test('thumbnailPathOf names the file render_thumbnail would write', () => {
    assert.equal(thumbnailPathOf('case_1'), 'thumbnails/case_1.png');
    assert.equal(thumbnailPathOf('a/b'), 'thumbnails/a/b.png');
    assert.equal(workspacePathOf(thumbnailPathOf('../../x')), 'thumbnails/_/_/x.png');
});

test('ThumbnailUrls prefers the picked directory and makes each URL once', async () => {
    let reads = 0;
    let gone = false;
    let connected = false;
    const urls = new ThumbnailUrls({
        files: () => [
            {
                relPath: 't/a.png',
                blob: async () => {
                    reads += 1;
                    if (gone) throw new Error('moved');
                    return new Blob(['a']);
                },
            },
        ],
        fileUrl: (path) => (connected ? `http://server/${path}` : null),
    });
    const first = await urls.resolve('t/a.png', '/d/m.json');
    assert.match(first, /^blob:/);
    assert.equal(await urls.resolve('./t/a.png', null), first);
    assert.equal(reads, 1);

    assert.equal(await urls.resolve(null, '/d/m.json'), null);
    assert.equal(await urls.resolve('t/b.png', '/d/m.json'), null);
    connected = true;
    assert.equal(await urls.resolve('t/b.png', '/d/m.json'), 'http://server//d/t/b.png');
    assert.equal(await urls.resolve('t/b.png', null), null); // not on the server

    gone = true;
    assert.equal(await urls.resolve('t/a.png', null), first); // still held
    urls.clear();
    assert.equal(await urls.resolve('t/a.png', '/d/m.json'), 'http://server//d/t/a.png');
    gone = false;
    assert.match(await urls.resolve('t/a.png', null), /^blob:/); // a failure is not kept
});
