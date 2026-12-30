/**
 * Pictures of cases, of two kinds:
 *
 * - a **capture** of the current preview, taken through the same
 *   `captureNextImage` path the viewer's screenshot uses (reading the canvas
 *   directly yields a black image once the frame is presented) and scaled
 *   down. A card's own is a JPEG data URL that lives for the session; "Save
 *   preview as thumbnail" writes one as a PNG and records it in the manifest;
 * - the **stored** one an entry's `Thumbnail` key names (`render_thumbnail`
 *   in Python writes the same), found by `ThumbnailUrls`.
 */

import type { WorkspaceFile } from './fs';
import type { Renderer } from '../render/renderer';
import { capturePng } from '../render/screenshot';

export const THUMB_WIDTH = 192;
export const THUMB_HEIGHT = 128;
const STORED_WIDTH = 256;
const STORED_HEIGHT = 192;

function loadImage(url: string): Promise<HTMLImageElement> {
    return new Promise((resolve, reject) => {
        const img = new Image();
        img.onload = () => resolve(img);
        img.onerror = () => reject(new Error('meshio++: thumbnail image failed to load'));
        img.src = url;
    });
}

/** The current view, cover-fit and centre-cropped to `width`x`height`. */
async function captureCanvas(
    renderer: Renderer,
    width: number,
    height: number,
): Promise<HTMLCanvasElement> {
    const img = await loadImage(await capturePng(renderer));
    const canvas = document.createElement('canvas');
    canvas.width = width;
    canvas.height = height;
    const ctx = canvas.getContext('2d');
    if (!ctx) throw new Error('meshio++: no 2D canvas for the thumbnail');
    const scale = Math.max(width / img.width, height / img.height);
    const w = img.width * scale;
    const h = img.height * scale;
    ctx.drawImage(img, (width - w) / 2, (height - h) / 2, w, h);
    return canvas;
}

/** Capture the current view as a `THUMB_WIDTH`x`THUMB_HEIGHT` JPEG data URL. */
export async function captureThumbnail(renderer: Renderer): Promise<string> {
    const canvas = await captureCanvas(renderer, THUMB_WIDTH, THUMB_HEIGHT);
    return canvas.toDataURL('image/jpeg', 0.8);
}

/** Capture the current view as the PNG `render_thumbnail` would write (its
 * default size), to store beside the manifest. */
export async function captureThumbnailPng(renderer: Renderer): Promise<Blob> {
    const canvas = await captureCanvas(renderer, STORED_WIDTH, STORED_HEIGHT);
    return new Promise((resolve, reject) => {
        canvas.toBlob(
            (blob) =>
                blob ? resolve(blob) : reject(new Error('meshio++: could not encode the thumbnail')),
            'image/png',
        );
    });
}

/** Where a new thumbnail of entry `id` goes: `thumbnails/<id>.png` beside the
 * manifest, as `render_thumbnail` names it. */
export function thumbnailPathOf(id: string): string {
    const parts = id.split('/').map((p) => (p === '' || p === '.' || p === '..' ? '_' : p));
    return `thumbnails/${parts.join('/')}.png`;
}

function isAbsolute(path: string): boolean {
    return /^(?:[\\/]|[A-Za-z]:)/.test(path);
}

/** A manifest's `Thumbnail` as a path under the picked directory, or null when
 * it leaves it. The manifest lies at its root, so nothing is prepended. */
export function workspacePathOf(path: string): string | null {
    if (isAbsolute(path)) return null;
    const out: string[] = [];
    for (const part of path.split('/')) {
        if (part === '' || part === '.') continue;
        if (part !== '..') out.push(part);
        else if (out.pop() === undefined) return null;
    }
    return out.length ? out.join('/') : null;
}

/** The same `Thumbnail` as a path on the companion process, which knows the
 * manifest as `manifestPath`. */
export function serverPathOf(path: string, manifestPath: string): string {
    if (isAbsolute(path)) return path;
    const cut = Math.max(manifestPath.lastIndexOf('/'), manifestPath.lastIndexOf('\\'));
    return manifestPath.slice(0, cut + 1) + path;
}

/** What `ThumbnailUrls` looks in; read at each call, since both change. */
export interface ThumbnailSources {
    files(): WorkspaceFile[];
    /** A download URL on the companion process, or null when not connected. */
    fileUrl(path: string): string | null;
}

/**
 * URLs of stored thumbnails: a Blob URL when the picked directory has the
 * file, else the companion process's download URL when it holds the same
 * manifest, else null (a missing picture is just a missing picture). Blob URLs
 * are made once per file and live until `clear`, so a list can be drawn again
 * without making new ones.
 */
export class ThumbnailUrls {
    private readonly blobs = new Map<string, Promise<string>>();

    constructor(private readonly sources: ThumbnailSources) {}

    async resolve(path: string | null, serverManifest: string | null): Promise<string | null> {
        if (!path) return null;
        const local = workspacePathOf(path);
        if (local !== null) {
            const known = this.blobs.get(local);
            if (known) return known;
            const file = this.sources.files().find((f) => f.relPath === local);
            if (file) {
                const url = file.blob().then((blob) => URL.createObjectURL(blob));
                this.blobs.set(local, url);
                try {
                    return await url;
                } catch {
                    this.blobs.delete(local); // moved or deleted since the pick
                }
            }
        }
        return serverManifest ? this.sources.fileUrl(serverPathOf(path, serverManifest)) : null;
    }

    /** Forget one file (it was written again), or every file. */
    clear(path?: string): void {
        for (const key of path === undefined ? [...this.blobs.keys()] : [path]) {
            void this.blobs.get(key)?.then(URL.revokeObjectURL, () => undefined);
            this.blobs.delete(key);
        }
    }
}

/** An `<img>` for a stored thumbnail, removed again if it does not load. */
export function thumbnailImage(url: string, onMissing?: () => void): HTMLImageElement {
    const img = document.createElement('img');
    img.alt = '';
    img.loading = 'lazy';
    // The page can be cross-origin isolated, where a picture from the
    // companion process only loads as a CORS request.
    if (url.startsWith('http')) img.crossOrigin = 'anonymous';
    img.addEventListener('error', () => {
        img.remove();
        onMissing?.();
    });
    img.src = url;
    return img;
}
