/**
 * A tile's content: a binary glTF 2.0 file, read onto typed arrays.
 *
 * Free of vtk.js and small on purpose: a tile must be ready a few milliseconds
 * after its bytes arrive. It reads what a triangle surface needs (positions,
 * normals, indices, the node transforms) plus the fields `EXT_mesh_features` and
 * `EXT_structural_metadata` carry. Meshopt-compressed views are decoded; Draco
 * needs a decoder this page does not ship, so it is refused by name.
 *
 * Everything in the file is untrusted: each index is checked before it is used.
 */
import { MeshoptDecoder } from 'meshoptimizer/decoder';
import { type Matrix4, compose, identity, multiply, snap } from './matrix';

/** Values of one field: `values.length / components` tuples. */
export interface TileField {
    /** The field's own name (the attribute or property name is a sanitised form of it). */
    name: string;
    components: number;
    values: Float32Array | Float64Array | Int32Array | Uint32Array | Int16Array | Uint16Array | Int8Array | Uint8Array;
    /** For an enumeration: the label of each value. */
    labels?: Map<number, string>;
}

export interface TileSurface {
    /** Content coordinates (see {@link TileSurface.matrix}). */
    positions: Float32Array;
    normals: Float32Array | null;
    /** Three per triangle. */
    indices: Uint32Array | Uint16Array;
    pointFields: TileField[];
    /** The feature of each vertex, or null. */
    featureIds: Uint32Array | null;
    /** One tuple per feature. */
    featureFields: TileField[];
    /** Content to tile coordinates (Z up): the node transform and glTF's Y-up convention. */
    matrix: Matrix4;
}

type Json = Record<string, unknown>;

const COMPONENTS: Record<number, { bytes: number; make: (b: ArrayBuffer, o: number, n: number) => TileField['values']; max: number }> = {
    5120: { bytes: 1, make: (b, o, n) => new Int8Array(b, o, n), max: 127 },
    5121: { bytes: 1, make: (b, o, n) => new Uint8Array(b, o, n), max: 255 },
    5122: { bytes: 2, make: (b, o, n) => new Int16Array(b, o, n), max: 32767 },
    5123: { bytes: 2, make: (b, o, n) => new Uint16Array(b, o, n), max: 65535 },
    5125: { bytes: 4, make: (b, o, n) => new Uint32Array(b, o, n), max: 4294967295 },
    5126: { bytes: 4, make: (b, o, n) => new Float32Array(b, o, n), max: 1 },
};
const TUPLE: Record<string, number> = { SCALAR: 1, VEC2: 2, VEC3: 3, VEC4: 4 };
/** `componentType` of a property table column. 64-bit integers are left out: a colour cannot use them. */
const COLUMN: Record<string, number> = {
    INT8: 5120,
    UINT8: 5121,
    INT16: 5122,
    UINT16: 5123,
    INT32: -5125,
    UINT32: 5125,
    FLOAT32: 5126,
    FLOAT64: -5126,
};
/** Required extensions whose content this parser reads (or may ignore without drawing it wrong). */
const SUPPORTED = new Set(['KHR_mesh_quantization', 'EXT_mesh_features', 'EXT_structural_metadata', 'KHR_materials_unlit']);
/** The ratified extension and the vendor one it grew from; their members are the same. */
const MESHOPT = ['KHR_meshopt_compression', 'EXT_meshopt_compression'];

/** Resolves once {@link parseTile} can decode compressed tiles. */
export const decoderReady: Promise<void> = MeshoptDecoder.supported ? MeshoptDecoder.ready : Promise.resolve();

/** glTF is Y-up; 3D Tiles puts its content into a Z-up frame. */
const Y_UP_TO_Z_UP = Float64Array.of(1, 0, 0, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 0, 0, 1);

function isObject(v: unknown): v is Json {
    return typeof v === 'object' && v !== null && !Array.isArray(v);
}
function list(v: unknown): Json[] {
    return Array.isArray(v) ? v.map((x) => (isObject(x) ? x : {})) : [];
}
function count(v: unknown, what: string): number {
    if (typeof v !== 'number' || !Number.isInteger(v) || v < 0) throw new Error(`glTF: ${what} is not an index or a count`);
    return v;
}
function entry(items: Json[], index: unknown, what: string): Json {
    const i = count(index, what);
    if (i >= items.length) throw new Error(`glTF: ${what} ${i} does not exist`);
    return items[i];
}
function numbers(v: unknown, n: number, fallback: number[]): number[] {
    return Array.isArray(v) && v.length === n && v.every((x) => typeof x === 'number' && Number.isFinite(x)) ? v : fallback;
}

/** Split a GLB container into its JSON and binary chunks. */
export function readGlb(bytes: ArrayBuffer): { json: Json; binOffset: number; binLength: number } {
    const view = new DataView(bytes);
    if (bytes.byteLength < 20 || view.getUint32(0, true) !== 0x46546c67) throw new Error('not a binary glTF file');
    if (view.getUint32(4, true) !== 2) throw new Error(`glTF version ${view.getUint32(4, true)} is not supported`);
    let json: Json | null = null;
    let binOffset = 0;
    let binLength = 0;
    const end = Math.min(view.getUint32(8, true), bytes.byteLength);
    for (let at = 12; at + 8 <= end; ) {
        const length = view.getUint32(at, true);
        const type = view.getUint32(at + 4, true);
        const start = at + 8;
        if (start + length > end) throw new Error('truncated binary glTF file');
        if (type === 0x4e4f534a && !json) {
            const parsed: unknown = JSON.parse(new TextDecoder().decode(new Uint8Array(bytes, start, length)));
            if (isObject(parsed)) json = parsed;
        } else if (type === 0x004e4942 && !binLength) {
            binOffset = start;
            binLength = length;
        }
        at = start + length;
    }
    if (!json) throw new Error('glTF: no JSON chunk');
    return { json, binOffset, binLength };
}

class Reader {
    private readonly accessors: Json[];
    private readonly views: Json[];
    private readonly decoded = new Map<Json, ArrayBuffer>();

    constructor(
        private readonly bytes: ArrayBuffer,
        private readonly binOffset: number,
        private readonly binLength: number,
        json: Json
    ) {
        this.accessors = list(json.accessors);
        this.views = list(json.bufferViews);
        if (list(json.buffers).some((b) => typeof b.uri === 'string')) {
            throw new Error('glTF: external buffers are not supported');
        }
    }

    /** The bytes of a buffer view, checked against the binary chunk. */
    private view(index: unknown): { bytes: ArrayBuffer; start: number; length: number; stride: number } {
        const v = entry(this.views, index, 'bufferView');
        const extensions = isObject(v.extensions) ? v.extensions : {};
        const packed = MESHOPT.map((name) => extensions[name]).find(isObject);
        if (packed) {
            const bytes = this.decoded.get(v) ?? this.decode(packed);
            this.decoded.set(v, bytes);
            return { bytes, start: 0, length: bytes.byteLength, stride: count(v.byteStride ?? 0, 'bufferView.byteStride') };
        }
        if (count(v.buffer ?? 0, 'bufferView.buffer') !== 0) throw new Error('glTF: only the embedded buffer is supported');
        const offset = count(v.byteOffset ?? 0, 'bufferView.byteOffset');
        const length = count(v.byteLength, 'bufferView.byteLength');
        if (offset + length > this.binLength) throw new Error('glTF: a bufferView leaves the buffer');
        return { bytes: this.bytes, start: this.binOffset + offset, length, stride: count(v.byteStride ?? 0, 'bufferView.byteStride') };
    }

    /** The bytes of a meshopt-compressed view. */
    private decode(ext: Json): ArrayBuffer {
        if (count(ext.buffer ?? 0, 'meshopt buffer') !== 0) throw new Error('glTF: only the embedded buffer is supported');
        const offset = count(ext.byteOffset ?? 0, 'meshopt byteOffset');
        const length = count(ext.byteLength, 'meshopt byteLength');
        const stride = count(ext.byteStride, 'meshopt byteStride');
        const n = count(ext.count, 'meshopt count');
        const mode = String(ext.mode);
        const filter = String(ext.filter ?? 'NONE');
        if (offset + length > this.binLength) throw new Error('glTF: a meshopt view leaves the buffer');
        const attributes = mode === 'ATTRIBUTES';
        const strideFits = attributes ? stride > 0 && stride <= 256 && stride % 4 === 0 : stride === 2 || stride === 4;
        // The densest stream is a run of equal vertices, two bits for 256 bytes.
        if (!strideFits || n * stride > (length + 1) * 1024) throw new Error('glTF: a meshopt view has a count or stride out of range');
        if (!attributes && mode !== 'TRIANGLES' && mode !== 'INDICES') throw new Error(`glTF: unknown meshopt mode ${mode}`);
        if (mode === 'TRIANGLES' && n % 3 !== 0) throw new Error('glTF: a meshopt triangle count is not a multiple of 3');
        const small = stride === 4 || stride === 8;
        const filterFits =
            filter === 'NONE' ||
            (attributes &&
                (filter === 'EXPONENTIAL' || (filter === 'QUATERNION' && stride === 8) || ((filter === 'OCTAHEDRAL' || filter === 'COLOR') && small)));
        if (!filterFits) throw new Error(`glTF: meshopt filter ${filter} does not fit its view`);
        if (!MeshoptDecoder.supported) throw new Error('glTF: meshopt compression needs WebAssembly');
        const out = new Uint8Array(n * stride);
        MeshoptDecoder.decodeGltfBuffer(out, n, stride, new Uint8Array(this.bytes, this.binOffset + offset, length), mode, filter);
        return out.buffer;
    }

    /**
     * An accessor's values, copied out so the file's bytes can be freed.
     * Normalised integers become floats.
     */
    accessor(index: unknown): { values: TileField['values']; components: number } {
        const a = entry(this.accessors, index, 'accessor');
        const type = COMPONENTS[Number(a.componentType)];
        const components = TUPLE[String(a.type)];
        if (!type || !components) throw new Error(`glTF: accessor type ${String(a.type)}/${String(a.componentType)} is not supported`);
        if (a.sparse !== undefined) throw new Error('glTF: sparse accessors are not supported');
        const n = count(a.count, 'accessor.count') * components;
        let values: TileField['values'];
        if (a.bufferView === undefined) {
            values = type.make(new ArrayBuffer(n * type.bytes), 0, n);
        } else {
            const v = this.view(a.bufferView);
            const offset = count(a.byteOffset ?? 0, 'accessor.byteOffset');
            const element = components * type.bytes;
            const stride = v.stride || element;
            const tuples = n / components;
            if (tuples > 0 && offset + (tuples - 1) * stride + element > v.length) {
                throw new Error('glTF: an accessor leaves its bufferView');
            }
            const packed = new Uint8Array(n * type.bytes);
            const source = new Uint8Array(v.bytes, v.start + offset, tuples > 0 ? (tuples - 1) * stride + element : 0);
            if (stride === element) packed.set(source);
            else for (let t = 0; t < tuples; t++) packed.set(source.subarray(t * stride, t * stride + element), t * element);
            values = type.make(packed.buffer, 0, n);
        }
        if (a.normalized === true && type.max > 1) values = Float32Array.from(values, (x) => Math.max(-1, x / type.max));
        return { values, components };
    }

    /** One column of a property table. */
    column(viewIndex: unknown, componentType: string, n: number): TileField['values'] | null {
        const code = COLUMN[componentType];
        if (!code) return null;
        const v = this.view(viewIndex);
        const bytes = componentType === 'FLOAT64' ? 8 : COMPONENTS[Math.abs(code)].bytes;
        if (n * bytes > v.length) throw new Error('glTF: a property table column is too short');
        const copy = v.bytes.slice(v.start, v.start + n * bytes);
        if (componentType === 'FLOAT64') return new Float64Array(copy);
        if (componentType === 'INT32') return new Int32Array(copy);
        return COMPONENTS[code].make(copy, 0, n);
    }
}

/** The labels of an enumeration in an `EXT_structural_metadata` schema. */
export function enumLabels(schema: Json | null, name: unknown): Map<number, string> | undefined {
    const enums = schema && isObject(schema.enums) ? schema.enums : {};
    const def = typeof name === 'string' ? enums[name] : undefined;
    if (!isObject(def)) return undefined;
    return new Map(list(def.values).map((v) => [Number(v.value), String(v.name)]));
}

/** Read the triangles and fields of a `.glb` tile. Await {@link decoderReady} first. */
export function parseTile(bytes: ArrayBuffer): TileSurface[] {
    const { json, binOffset, binLength } = readGlb(bytes);
    const required = Array.isArray(json.extensionsRequired) ? json.extensionsRequired.map(String) : [];
    const unsupported = required.filter((e) => !SUPPORTED.has(e) && !MESHOPT.includes(e));
    if (unsupported.length) throw new Error(`glTF: ${unsupported.join(', ')} is not supported`);

    const reader = new Reader(bytes, binOffset, binLength, json);
    const extensions = isObject(json.extensions) ? json.extensions : {};
    const metadata = isObject(extensions.EXT_structural_metadata) ? extensions.EXT_structural_metadata : {};
    const schema = isObject(metadata.schema) ? metadata.schema : null;
    const classes = schema && isObject(schema.classes) ? schema.classes : {};
    const propertiesOf = (name: unknown): Json => {
        const c = typeof name === 'string' ? classes[name] : undefined;
        return isObject(c) && isObject(c.properties) ? c.properties : {};
    };
    const tables = list(metadata.propertyTables);
    const attributeSets = list(metadata.propertyAttributes);

    const featureFields = (tableIndex: unknown): TileField[] => {
        if (tableIndex === undefined) return [];
        const table = entry(tables, tableIndex, 'property table');
        const n = count(table.count, 'propertyTable.count');
        const defs = propertiesOf(table.class);
        const out: TileField[] = [];
        for (const [id, column] of Object.entries(isObject(table.properties) ? table.properties : {})) {
            const def = isObject(defs[id]) ? defs[id] : {};
            const isEnum = def.type === 'ENUM';
            const components = isEnum ? 1 : TUPLE[String(def.type)];
            // Strings, booleans, matrices and arrays have no colour.
            if (!components || def.array === true || !isObject(column)) continue;
            const labels = isEnum ? enumLabels(schema, def.enumType) : undefined;
            const enums = schema && isObject(schema.enums) ? schema.enums : {};
            const enumDef = isEnum ? enums[String(def.enumType)] : undefined;
            const type = isEnum ? String((isObject(enumDef) && enumDef.valueType) || 'UINT16') : String(def.componentType);
            const values = reader.column(column.values, type, n * components);
            if (values) out.push({ name: typeof def.name === 'string' ? def.name : id, components, values, labels });
        }
        return out;
    };

    const primitives = (mesh: Json, matrix: Matrix4): TileSurface[] => {
        const out: TileSurface[] = [];
        for (const p of list(mesh.primitives)) {
            if ((p.mode ?? 4) !== 4) continue;
            const attributes = isObject(p.attributes) ? p.attributes : {};
            const ext = isObject(p.extensions) ? p.extensions : {};
            const position = reader.accessor(attributes.POSITION);
            if (position.components !== 3) throw new Error('glTF: POSITION is not a 3-vector');
            const positions = position.values instanceof Float32Array ? position.values : Float32Array.from(position.values);
            const numPoints = positions.length / 3;

            let indices: Uint32Array | Uint16Array;
            if (p.indices === undefined) {
                indices = Uint32Array.from({ length: numPoints }, (_, i) => i);
            } else {
                const raw = reader.accessor(p.indices).values;
                indices = raw instanceof Uint16Array || raw instanceof Uint32Array ? raw : Uint32Array.from(raw);
            }
            if (indices.length % 3 !== 0) throw new Error('glTF: the index count is not a multiple of 3');
            for (let i = 0; i < indices.length; i++) {
                if (indices[i] >= numPoints) throw new Error('glTF: an index leaves the vertices');
            }

            const perVertex = (index: unknown) => {
                const a = reader.accessor(index);
                if (a.values.length !== numPoints * a.components) throw new Error('glTF: the attributes differ in length');
                return a;
            };
            let normals: Float32Array | null = null;
            if (attributes.NORMAL !== undefined) {
                const a = perVertex(attributes.NORMAL);
                if (a.components === 3) normals = a.values instanceof Float32Array ? a.values : Float32Array.from(a.values);
            }

            // Metadata gives an attribute its full name; without it the attribute's own is the best there is.
            const names = new Map<string, string>();
            const meta = isObject(ext.EXT_structural_metadata) ? ext.EXT_structural_metadata : {};
            for (const i of Array.isArray(meta.propertyAttributes) ? meta.propertyAttributes : []) {
                const set = entry(attributeSets, i, 'property attribute');
                const defs = propertiesOf(set.class);
                for (const [id, prop] of Object.entries(isObject(set.properties) ? set.properties : {})) {
                    const def = isObject(defs[id]) ? defs[id] : {};
                    if (isObject(prop)) names.set(String(prop.attribute), typeof def.name === 'string' ? def.name : id);
                }
            }
            const pointFields: TileField[] = [];
            for (const key of Object.keys(attributes)) {
                if (!key.startsWith('_') || key.startsWith('_FEATURE_ID_')) continue;
                const a = perVertex(attributes[key]);
                pointFields.push({ name: names.get(key) ?? key.slice(1), components: a.components, values: a.values });
            }

            const features = isObject(ext.EXT_mesh_features) ? list(ext.EXT_mesh_features.featureIds) : [];
            const feature = features.find((f) => typeof f.attribute === 'number' && f.propertyTable !== undefined);
            let featureIds: Uint32Array | null = null;
            let columns: TileField[] = [];
            if (feature) {
                featureIds = Uint32Array.from(perVertex(attributes[`_FEATURE_ID_${String(feature.attribute)}`]).values);
                columns = featureFields(feature.propertyTable);
                const n = count(feature.featureCount, 'featureCount');
                if (featureIds.some((id) => id >= n) || columns.some((c) => c.values.length < n * c.components)) {
                    throw new Error('glTF: a feature id leaves its property table');
                }
            }
            out.push({ positions, normals, indices, pointFields, featureIds, featureFields: columns, matrix });
        }
        return out;
    };

    const nodes = list(json.nodes);
    const meshes = list(json.meshes);
    const out: TileSurface[] = [];
    const visit = (index: unknown, parent: Matrix4, depth: number): void => {
        // A valid node graph is a tree; a cycle would recurse for ever.
        if (depth > nodes.length) throw new Error('glTF: the node graph has a cycle');
        const node = entry(nodes, index, 'node');
        const local = Array.isArray(node.matrix)
            ? Float64Array.from(numbers(node.matrix, 16, Array.from(identity())))
            : compose(numbers(node.translation, 3, [0, 0, 0]), numbers(node.rotation, 4, [0, 0, 0, 1]), numbers(node.scale, 3, [1, 1, 1]));
        const matrix = multiply(parent, local);
        if (node.mesh !== undefined) out.push(...primitives(entry(meshes, node.mesh, 'mesh'), snap(matrix)));
        for (const child of Array.isArray(node.children) ? node.children : []) visit(child, matrix, depth + 1);
    };
    const scene = entry(list(json.scenes), json.scene ?? 0, 'scene');
    for (const root of Array.isArray(scene.nodes) ? scene.nodes : []) visit(root, Y_UP_TO_Z_UP, 0);
    return out;
}
