/**
 * Write what a committed build was made from into the build itself: the SHA-256
 * of each viewer source in the bundle's module graph, and the version of each
 * npm package in it. The embedded page and the notebook widget are committed for
 * the Python wheel, and tools/check_viewer_page.py compares this list with the
 * tree, without npm, so a change to a source cannot leave them behind. Hashes
 * are over LF line endings, so a Windows checkout agrees.
 */
import { createHash } from 'node:crypto';
import { existsSync, readFileSync } from 'node:fs';
import { posix, relative, sep } from 'node:path';
import { fileURLToPath } from 'node:url';

const ROOT = fileURLToPath(new URL('..', import.meta.url));

/** The part both builds share; `entries` are the files no module graph names. */
function collector(entries) {
    const files = new Set(entries);
    const packages = new Map();
    const addFile = (path) => {
        files.add(path);
        if (!path.endsWith('.css')) return;
        // Vite inlines a style sheet's `@import`s, which are no modules.
        for (const [, target] of readFileSync(ROOT + path, 'utf8').matchAll(
            /^@import '(\.[^']+)'/gm
        )) {
            addFile(posix.join(posix.dirname(path), target));
        }
    };
    const addModule = (id) => {
        const path = relative(ROOT, id.split('?')[0]).split(sep).join('/');
        // Vite's own virtual modules (`\0...`, `__vite-browser-external`)
        // are no files.
        if (path.startsWith('..') || !existsSync(ROOT + path)) return;
        const at = path.lastIndexOf('node_modules/');
        if (at < 0) {
            addFile(path);
            return;
        }
        const name = path.slice(at + 'node_modules/'.length).match(/^(@[^/]+\/)?[^/]+/)[0];
        const home = path.slice(0, at + 'node_modules/'.length + name.length);
        const manifest = JSON.parse(readFileSync(`${ROOT}${home}/package.json`, 'utf8'));
        packages.set(home, manifest.version);
    };
    const hash = (file) =>
        createHash('sha256')
            .update(readFileSync(ROOT + file, 'utf8').replaceAll('\r\n', '\n'))
            .digest('hex');
    const stamp = () =>
        JSON.stringify({
            files: Object.fromEntries([...files].sort().map((f) => [f, hash(f)])),
            packages: Object.fromEntries([...packages].sort()),
        });
    return { addModule, stamp };
}

/** For an HTML build: a `<script type="application/json" id="viewer-built-from">`. */
export function stampPage() {
    const built = collector(['index.html', 'vite.config.mjs', 'tools/stamp-sources.mjs']);
    return {
        name: 'meshioplusplus:stamp-page',
        buildEnd() {
            for (const id of this.getModuleIds()) built.addModule(id);
        },
        transformIndexHtml: {
            order: 'post',
            handler: () => [
                {
                    tag: 'script',
                    attrs: { type: 'application/json', id: 'viewer-built-from' },
                    children: built.stamp(),
                    injectTo: 'head',
                },
            ],
        },
    };
}

/** For a library build: a `/*! viewer-built-from {...} *\/` comment on the first line. */
export function stampModule() {
    const built = collector(['vite.widget.config.mjs', 'tools/stamp-sources.mjs']);
    return {
        name: 'meshioplusplus:stamp-module',
        enforce: 'post',
        buildEnd() {
            for (const id of this.getModuleIds()) built.addModule(id);
        },
        generateBundle(_options, bundle) {
            for (const chunk of Object.values(bundle)) {
                if (chunk.type !== 'chunk') continue;
                chunk.code = `/*! viewer-built-from ${built.stamp()} */\n${chunk.code}`;
            }
        },
    };
}
