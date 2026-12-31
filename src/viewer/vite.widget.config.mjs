import { defineConfig } from 'vite';

import { stampModule } from './tools/stamp-sources.mjs';

/**
 * build:widget: the Jupyter widget of `meshioplusplus.MeshWidget`, one ES module
 * exporting `render({ model, el })` as anywidget loads it. Python has written the
 * surface, so like the embedded page it carries no worker and no WebAssembly.
 */
export default defineConfig({
    plugins: [stampModule()],
    define: { 'process.env.NODE_ENV': JSON.stringify('production') },
    publicDir: false,
    resolve: { alias: { events: 'events' } },
    build: {
        target: 'es2022',
        chunkSizeWarningLimit: 4096,
        lib: { entry: 'src/widget.ts', formats: ['es'], fileName: () => 'widget.js' },
        rollupOptions: { output: { codeSplitting: false, minify: true } },
    },
});
