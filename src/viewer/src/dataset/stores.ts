/**
 * Meshes that are a directory: PhysicsNeMo's `.pmsh` and `.zarr`, and a DOLFINx
 * `.bp`. A workspace lists files, so a store shows up as the many files under it;
 * a manifest names the directory (doc/datasets.md), as the sequence globs of the
 * core and of Python do (`DIRECTORY_FORMAT_SUFFIXES` in `_sequence.py`).
 */

const STORE_SUFFIX = /\.(pmsh|zarr|bp)$/i;

/** The sample a workspace file belongs to: the outermost store directory it is
 * in, or the file itself. */
export function sampleOf(relPath: string): string {
    let end = relPath.indexOf('/');
    while (end >= 0) {
        const dir = relPath.slice(0, end);
        if (STORE_SUFFIX.test(dir)) return dir;
        end = relPath.indexOf('/', end + 1);
    }
    return relPath;
}

/** Every sample of a workspace, in the order its files are listed, each with the
 * files it is made of. */
export function sampleFiles(relPaths: string[]): Map<string, string[]> {
    const out = new Map<string, string[]>();
    for (const relPath of relPaths) {
        const sample = sampleOf(relPath);
        const files = out.get(sample);
        if (files) files.push(relPath);
        else out.set(sample, [relPath]);
    }
    return out;
}
