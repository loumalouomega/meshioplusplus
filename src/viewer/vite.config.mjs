import { createHash } from 'node:crypto';
import { existsSync, readFileSync } from 'node:fs';
import { createRequire } from 'node:module';
import { posix, relative, sep } from 'node:path';
import { fileURLToPath } from 'node:url';

import { defineConfig } from 'vite';
import { viteSingleFile } from 'vite-plugin-singlefile';

/** Wrapper functions the viewer calls; see src/wasm/src/index.mjs. */
const REQUIRED_WASM_API = [
    'readMesh',
    'readMetadata',
    'convert',
    'convertSurface',
    'convertSurfaceOps',
    'surfaceBuffersOps',
    'sniffFormat',
    'availableFormats',
    'meshBackend',
    // The dataset-manager page (dataset.html): plan resolution, multi-step
    // fan-out for the scrubber, and per-array summaries (quality included).
    'sequenceEntries',
    'timeseriesToSequence',
    'readMeshSelective',
    'dataInfo',
    'attachQuality',
];

const REFRESH_INSTRUCTIONS =
    'Rebuild the package and refresh the copy:\n' +
    '  source /path/to/emsdk/emsdk_env.sh\n' +
    '  ./build/configure-wasm.sh --build        # from the repository root\n' +
    '  cd viewer && rm -rf node_modules/@meshioplusplus && npm install\n' +
    "(plain `npm install` is not enough -- npm sees no dependency change and skips the copy)";

/**
 * Fail the build if the installed meshio++ package is not the one in src/wasm/.
 *
 * npm *copies* a `file:` dependency rather than symlinking it, and worse, a
 * later `npm install` will not refresh that copy: nothing in package.json
 * changed, so npm skips it. A viewer built after a `src/wasm/` rebuild therefore
 * bundles the *previous* module and misbehaves in ways that look like viewer
 * bugs -- a missing binding surfaces as "m.convertSurface is not a function",
 * and a changed binding surfaces as nothing at all.
 *
 * Comparing the wrapper's exports catches the first; comparing the binary
 * catches the second, which is the one that cost real debugging time.
 */
function checkWasmPackage() {
    return {
        name: 'meshioplusplus:check-wasm-package',
        async buildStart() {
            const fs = await import('node:fs/promises');
            const require = createRequire(import.meta.url);

            let wrapper;
            try {
                wrapper = require.resolve('@meshioplusplus/wasm/src/index.mjs');
            } catch {
                this.error(
                    '@meshioplusplus/wasm is not installed. Run `npm install` in viewer/.'
                );
            }

            const source = await fs.readFile(wrapper, 'utf8');
            const missing = REQUIRED_WASM_API.filter((name) => !source.includes(`${name}:`));
            if (missing.length) {
                this.error(
                    `the installed @meshioplusplus/wasm does not forward: ` +
                        `${missing.join(', ')}.\n${REFRESH_INSTRUCTIONS}`
                );
            }

            // Both artifacts must be present and current: the sequential
            // meshioplusplus_wasm and the threaded meshioplusplus_wasm_mt (the
            // loader auto-selects between them, and the worker imports both).
            // Local development without an Emscripten toolchain: the package was
            // installed from npm (`npm install --no-save @meshioplusplus/wasm`),
            // so there is no ../wasm/dist to compare against. The API-name check
            // above still runs. Never set this in CI.
            if (process.env.VIEWER_WASM_FROM_NPM) return;

            for (const binary of [
                'dist/meshioplusplus_wasm.wasm',
                'dist/meshioplusplus_wasm_mt.wasm',
            ]) {
                const installed = fileURLToPath(
                    new URL(`./node_modules/@meshioplusplus/wasm/${binary}`, import.meta.url)
                );
                const built = fileURLToPath(new URL(`../wasm/${binary}`, import.meta.url));
                const [a, b] = await Promise.all([
                    fs.readFile(installed).catch(() => null),
                    fs.readFile(built).catch(() => null),
                ]);
                if (!b) {
                    this.error(
                        `${built} does not exist -- src/wasm/dist/ is gitignored, so the package ` +
                            `must be built before the viewer (build both variants; do not pass ` +
                            `--seq-only).\n${REFRESH_INSTRUCTIONS}`
                    );
                }
                if (!a || !a.equals(b)) {
                    this.error(
                        `the installed @meshioplusplus/wasm ${binary} differs from the one in ` +
                            `src/wasm/dist/.\n${REFRESH_INSTRUCTIONS}`
                    );
                }
            }
        },
    };
}

// Two builds from one source tree.
//
//   build:web    the public demo, deployed under /meshioplusplus/viewer/. Reads
//                any format via the meshio++ WASM package in a worker.
//   build:embed  a single self-contained HTML file shipped inside the Python
//                wheel and used by `meshioplusplus.view(backend="browser")`.
//                There, Python has the real C++ core and has already written
//                the VTP, so the browser only has to render: the WASM worker is
//                behind a `__VIEWER_EMBEDDED__` guard and Rollup drops it,
//                along with the ~2 MB .wasm binary. Being a single file is also
//                what makes it work over file:// with no local HTTP server.
const embedded = !!process.env.VITE_VIEWER_EMBEDDED;

/**
 * Inject the COOP/COEP service worker (public/coi-serviceworker.js) into the
 * web build's index.html only. It makes GitHub Pages cross-origin isolated so
 * the worker can load the THREADED wasm artifact; without it the loader
 * auto-falls-back to the sequential one, so this is a speed enhancement, never
 * a correctness requirement. It must NOT reach the embed build: that build is a
 * single self-contained file with no wasm and no `public/`, and an external
 * <script src> would break the one-file guarantee. The tag is injected here
 * rather than written into index.html precisely so the embed build never sees
 * it. The relative src resolves against the document URL (i.e. under `base`),
 * so the service worker's scope covers the whole viewer on Pages.
 */
function injectCoiServiceWorker() {
    return {
        name: 'meshioplusplus:coi-serviceworker',
        transformIndexHtml() {
            if (embedded) return;
            return [
                {
                    tag: 'script',
                    attrs: { src: 'coi-serviceworker.js' },
                    injectTo: 'head-prepend',
                },
            ];
        },
    };
}

/**
 * Write what the embedded page was built from into the page itself: the SHA-256
 * of each viewer source in the bundle's module graph, and the version of each
 * npm package in it. The built page is committed for the Python wheel, and
 * tools/check_viewer_page.py compares this list with the tree, without npm, so
 * a change to a source cannot leave the committed page behind. Hashes are over
 * LF line endings, so a Windows checkout agrees.
 */
function stampSources() {
    const root = fileURLToPath(new URL('.', import.meta.url));
    const files = new Set(['index.html', 'vite.config.mjs']);
    const packages = new Map();
    const addFile = (path) => {
        files.add(path);
        if (!path.endsWith('.css')) return;
        // Vite inlines a style sheet's `@import`s, which are no modules.
        for (const [, target] of readFileSync(root + path, 'utf8').matchAll(
            /^@import '(\.[^']+)'/gm
        )) {
            addFile(posix.join(posix.dirname(path), target));
        }
    };
    return {
        name: 'meshioplusplus:stamp-sources',
        buildEnd() {
            for (const id of this.getModuleIds()) {
                const path = relative(root, id.split('?')[0]).split(sep).join('/');
                // Vite's own virtual modules (`\0...`, `__vite-browser-external`)
                // are no files.
                if (path.startsWith('..') || !existsSync(root + path)) continue;
                const at = path.lastIndexOf('node_modules/');
                if (at < 0) {
                    addFile(path);
                    continue;
                }
                const name = path
                    .slice(at + 'node_modules/'.length)
                    .match(/^(@[^/]+\/)?[^/]+/)[0];
                const home = path.slice(0, at + 'node_modules/'.length + name.length);
                const manifest = JSON.parse(readFileSync(`${root}${home}/package.json`, 'utf8'));
                packages.set(home, manifest.version);
            }
        },
        transformIndexHtml: {
            order: 'post',
            handler() {
                const hash = (file) =>
                    createHash('sha256')
                        .update(readFileSync(root + file, 'utf8').replaceAll('\r\n', '\n'))
                        .digest('hex');
                const built = {
                    files: Object.fromEntries([...files].sort().map((f) => [f, hash(f)])),
                    packages: Object.fromEntries([...packages].sort()),
                };
                return [
                    {
                        tag: 'script',
                        attrs: { type: 'application/json', id: 'viewer-built-from' },
                        children: JSON.stringify(built),
                        injectTo: 'head',
                    },
                ];
            },
        },
    };
}

export default defineConfig({
    base: process.env.VITE_BASE ?? '/meshioplusplus/viewer/',
    plugins: embedded
        ? [stampSources(), viteSingleFile({ removeViteModuleLoader: true })]
        : [checkWasmPackage(), injectCoiServiceWorker()],
    define: { __VIEWER_EMBEDDED__: JSON.stringify(embedded) },
    resolve: {
        alias: {
            // xmlbuilder2 (pulled in by vtk.js 38) extends Node's EventEmitter.
            // Vite externalises `events` for the browser, so the base class is
            // undefined and the whole bundle fails at load. The npm `events`
            // package is the browser implementation.
            events: 'events',
            ...(embedded
            ? {
                  // Replace the WASM client with a stub so the worker chunk is
                  // never emitted. Dead-code elimination is not enough here:
                  // Vite's worker plugin emits the `new Worker(new URL(...))`
                  // chunk when it *transforms* the module, reachable or not,
                  // which shipped a 5.6 MB worker beside a page that could
                  // never call it.
                  // The key must match the import specifier in main.ts
                  // *exactly* -- Vite aliases are literal string matches, and
                  // a trailing `.ts` here silently matches nothing, which puts
                  // the whole 5.7 MB worker back into the single-file build.
                  './worker/client': fileURLToPath(
                      new URL('./src/worker/client.embedded.ts', import.meta.url)
                  ),
              }
            : {}),
        },
    },
    // The embedded build must be exactly one file; the samples belong to the
    // public demo only.
    publicDir: embedded ? false : 'public',
    // The meshio++ package is a `file:../wasm` dependency, so npm symlinks it
    // and the dev server has to be allowed to read outside the project root.
    server: { fs: { allow: ['..'] } },
    worker: { format: 'es' },
    build: {
        target: 'es2022',
        // The embed build must inline every asset; nothing may be fetched.
        assetsInlineLimit: embedded ? 100_000_000 : 4096,
        chunkSizeWarningLimit: 4096,
        // The web build ships two pages: the viewer and the dataset manager.
        // The embed build keeps its single implicit entry — viteSingleFile
        // guarantees exactly one output file, and CI asserts it stays one.
        rollupOptions: embedded
            ? {}
            : {
                  input: {
                      index: fileURLToPath(new URL('./index.html', import.meta.url)),
                      dataset: fileURLToPath(new URL('./dataset.html', import.meta.url)),
                  },
              },
    },
});
