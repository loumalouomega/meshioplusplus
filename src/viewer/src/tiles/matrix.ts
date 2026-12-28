/** 4x4 matrices as glTF and 3D Tiles store them: column-major, in double precision. */
import type { Vector3 } from '../types';

export type Matrix4 = Float64Array;

export function identity(): Matrix4 {
    return Float64Array.of(1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1);
}

/** `a * b`: apply `b` first. */
export function multiply(a: ArrayLike<number>, b: ArrayLike<number>): Matrix4 {
    const out = new Float64Array(16);
    for (let c = 0; c < 4; c++) {
        for (let r = 0; r < 4; r++) {
            let s = 0;
            for (let k = 0; k < 4; k++) s += a[k * 4 + r] * b[c * 4 + k];
            out[c * 4 + r] = s;
        }
    }
    return out;
}

export function transformPoint(m: ArrayLike<number>, p: ArrayLike<number>): Vector3 {
    return [
        m[0] * p[0] + m[4] * p[1] + m[8] * p[2] + m[12],
        m[1] * p[0] + m[5] * p[1] + m[9] * p[2] + m[13],
        m[2] * p[0] + m[6] * p[1] + m[10] * p[2] + m[14],
    ];
}

/** A glTF node's translation, rotation (x, y, z, w) and scale. */
export function compose(t: ArrayLike<number>, q: ArrayLike<number>, s: ArrayLike<number>): Matrix4 {
    const [x, y, z, w] = [q[0], q[1], q[2], q[3]];
    return Float64Array.of(
        (1 - 2 * (y * y + z * z)) * s[0],
        2 * (x * y + z * w) * s[0],
        2 * (x * z - y * w) * s[0],
        0,
        2 * (x * y - z * w) * s[1],
        (1 - 2 * (x * x + z * z)) * s[1],
        2 * (y * z + x * w) * s[1],
        0,
        2 * (x * z + y * w) * s[2],
        2 * (y * z - x * w) * s[2],
        (1 - 2 * (x * x + y * y)) * s[2],
        0,
        t[0],
        t[1],
        t[2],
        1
    );
}

/** The largest factor by which `m` stretches a length. */
export function maxScale(m: ArrayLike<number>): number {
    return Math.max(
        Math.hypot(m[0], m[1], m[2]),
        Math.hypot(m[4], m[5], m[6]),
        Math.hypot(m[8], m[9], m[10])
    );
}

/** Round entries within 1e-12 of 0, 1 or -1, which products of quarter turns only miss by rounding. */
export function snap(m: Matrix4): Matrix4 {
    return m.map((v) => (Math.abs(v - Math.round(v)) < 1e-12 && Math.abs(v) < 1.5 ? Math.round(v) + 0 : v));
}
