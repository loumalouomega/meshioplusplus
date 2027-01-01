// Ambient declarations for @meshioplusplus/wasm's hand-written wrapper
// (src/index.mjs). Mirrors the JS-facing mesh object shape produced/consumed
// by bindings/wasm/js_bindings.cpp's meshToVal/valToMesh (see doc/wasm.md for
// the full format-support table and known v1 limitations).

/**
 * A rectangular (uniform node count) group of cells, all the same meshio++
 * cell type.
 */
/**
 * What is wrong with a surface, in numbers rather than a bare flag -- the four
 * counts `surfaceWatertightCheck`, `computeCurvature`, `repair` and
 * `shrinkwrap` all report.
 */
export interface SurfaceQualityInfo {
  boundaryEdges: number;
  nonManifoldEdges: number;
  inconsistentPairs: number;
  degenerateTriangles: number;
  watertight: boolean;
}

/** Names one region: its name plus, optionally, its kind, dimension and tag. */
/** What `offsetSurface`, `thicken` and `hollow` did (roadmap 7.8.4). */
export interface OffsetSurfaceResult {
  mesh: Mesh;
  numNotVisible: number;
  numClamped: number;
  numFolded: number;
  numRimQuads: number;
  maxMove: number;
  warnings: string[];
}

export interface RegionSelector {
  name: string;
  kind?: 'point' | 'cell' | 'side';
  dim?: number;
  tag?: number;
}

/** One `editRegions` edit. */
export interface RegionEdit {
  op: 'union' | 'intersection' | 'difference' | 'rename' | 'retag' | 'delete';
  inputs: Array<string | RegionSelector>;
  output?: string;
  dim?: number;
  tag?: number;
  keepInputs?: boolean;
}

/** `agglomerate`'s options (see doc/agglomerate.md). */
export interface AgglomerateOptions {
  mergeCoplanarFaces?: boolean;
  coplanarAngle?: number;
  minSphericity?: number;
}

/** `tetToPoly`'s options (see doc/tet_poly.md). */
export interface TetToPolyOptions {
  featureAngle?: number;
  pointDataToCellData?: boolean;
  recordVertexIds?: boolean;
  /** `'median'` (default) or `'voronoi'`: Voronoi cells clipped by the skin. */
  dual?: 'median' | 'voronoi';
  /** `'voronoi'` only: collapse edges shorter than this share of the median edge. */
  collapseEdges?: number;
}

/** `resampleSequence`'s options: the settings document's `Resample` object. */
export interface ResampleOptions {
  Times?: number[] | { Start: number; Stop: number; Step: number };
  TimesFrom?: string;
  Method?: 'linear' | 'nearest' | 'previous';
  Extrapolate?: 'error' | 'clamp';
  BlendPoints?: boolean;
}

/**
 * A `point_data`/`cell_data`/`field_data` array's JS type: it carries its
 * source dtype crossing the WASM boundary instead of always widening to
 * `Float64Array` (roadmap §1 "WASM parity": dtype carry). `BigInt64Array`/
 * `BigUint64Array` elements are JS `bigint`, not `number` -- see
 * {@link XdmfTimeSeriesWriter.writeDataArrays} if you need to feed one to an
 * API that still expects `number`s.
 */
export type DataArray =
  | Float32Array
  | Float64Array
  | Int8Array
  | Int16Array
  | Int32Array
  | BigInt64Array
  | Uint8Array
  | Uint16Array
  | Uint32Array
  | BigUint64Array;

/**
 * The index maps an op that prunes/renumbers points and cells returns when
 * called with `returnMaps: true`, alongside its `mesh`: `pointMap` is input
 * point index -> output point index (-1 if pruned), `cellMaps` is one array
 * per **input** cell block, input cell -> output index within the
 * corresponding output block (-1 if dropped). See doc/wasm.md's "Index maps"
 * section for the per-op semantics (e.g. what a collapsed/welded point's
 * -1-or-survivor value means).
 */
export interface PointCellMaps {
  pointMap: Int32Array;
  cellMaps: Int32Array[];
}

export interface RectangularCellBlock {
  /** meshio++ cell type name, e.g. "triangle", "tetra10", "hexahedron". */
  type: string;
  /** Flat, row-major connectivity: length === numCells * nodesPerCell. */
  data: Int32Array;
  nodesPerCell: number;
}

/**
 * A 1-level ragged (jagged polygon) group of cells: rows of varying node
 * count, so there is no single `nodesPerCell`. Two flat CSR arrays instead
 * of a nested array of arrays, which embind has no efficient representation
 * for: `data` is every row's node ids concatenated, and `rowOffsets` is each
 * cell's start index into `data` (length numCells + 1, so cell `c`'s row is
 * `data.slice(rowOffsets[c], rowOffsets[c + 1])`).
 */
export interface PolygonCellBlock {
  type: 'polygon' | 'polygon2';
  data: Int32Array;
  rowOffsets: Int32Array;
}

/**
 * A 2-level ragged (polyhedron) group of cells: each cell is a list of
 * faces, each face a list of node ids. Three flat CSR arrays: `data` is
 * every face's node ids concatenated; `faceOffsets` is each face's start
 * index into `data` (length totalFaces + 1); `cellOffsets` is each cell's
 * start index into the face list (length numCells + 1, so cell `c`'s faces
 * are `faceOffsets[cellOffsets[c]] .. faceOffsets[cellOffsets[c + 1]]`).
 *
 * `writeMesh` accepts a polyhedron block for the formats that can hold one
 * (`vtu`, `ensight` nfaced, `cgns` NFACE_n, `med` POE, `openfoam`); a format
 * that cannot (legacy `vtk`, `vtp`, ...) throws naming the format. The shape
 * also crosses the JS boundary unchanged through operations such as
 * {@link MeshioPlusPlusModule.clean}.
 */
export interface PolyhedronCellBlock {
  type: string;
  data: Int32Array;
  faceOffsets: Int32Array;
  cellOffsets: Int32Array;
}

/** A single homogeneous group of cells, all the same meshio++ cell type. */
export type CellBlock = RectangularCellBlock | PolygonCellBlock | PolyhedronCellBlock;

/**
 * A mesh as exchanged with the WASM boundary: every array is copied (there
 * is no zero-copy path across the JS/WASM memory boundary, unlike the
 * Python bindings' numpy views) and cell connectivity is always Int32Array
 * (down-cast from the C++ core's Int64, which is safe for any mesh size a
 * browser can reasonably hold).
 */
export interface Mesh {
  /** Flat, row-major point coordinates: length === numPoints * dim. */
  points: Float64Array;
  /** 2 or 3. */
  dim: number;
  cells: CellBlock[];
  /**
   * name -> flat, row-major per-point data. A multi-component (vector/tensor)
   * array is stored interleaved, `numPoints * components` long, with its width
   * declared in {@link Mesh.point_data_components}. Each array's JS type is
   * its source dtype (see {@link DataArray}), not always `Float64Array`.
   */
  point_data?: Record<string, DataArray>;
  /**
   * Per-entity width of any `point_data` array that is not a scalar, since a
   * flat typed array carries no shape. A name absent here has one component.
   * Read back from `readMesh` for multi-component arrays only, so a
   * scalar-only mesh gets an empty object.
   */
  point_data_components?: Record<string, number>;
  /**
   * name -> one flat array per cell block, same order as `cells`. Every
   * block of one named array shares the same {@link DataArray} class --
   * `writeMesh`/`convert`-side callers that mix classes across blocks of the
   * same name get a thrown Error naming the array.
   */
  cell_data?: Record<string, DataArray[]>;
  /**
   * Per-entity width of any `cell_data` array that is not a scalar. One value
   * per *array*, not per block: every block of a named cell_data array must
   * agree on its component count.
   */
  cell_data_components?: Record<string, number>;
  /** name -> scalar/small metadata arrays (e.g. material ids). */
  field_data?: Record<string, DataArray>;
  /** Per-entity width of any `field_data` array that is not a scalar. */
  field_data_components?: Record<string, number>;
  /** Named groups of points / cells / cell facets (see {@link Region}). */
  regions?: Region[];
  /** `Begin Properties` blocks -- Kratos material data (currently MDPA only). See {@link PropertySet}. */
  propertySets?: PropertySet[];
  /**
   * Format-specific side-channel metadata a generic `Mesh` cannot represent,
   * attached by `readMeshSelective(path, {info: true})`. Present only for
   * formats with one (openfoam/med/mdpa/ansysinp/unv/gmsh/exodus/mfem); absent
   * otherwise, even when `info: true` was requested. Its own `format` field
   * is what `writeMesh` checks before reusing it on a write with no explicit
   * `options.info`. See doc/wasm.md's "Side channel (info)" section.
   */
  info?: MeshInfo;
}

/** The union of every format's side-channel `info` shape. Discriminate on `format`. */
export type MeshInfo =
  | OpenFoamInfo
  | MedInfo
  | MdpaInfo
  | AnsysInfo
  | UnvInfo
  | GmshInfo
  | ExodusInfo
  | MfemInfo
  | CadJsonInfo;

/** OpenFOAM's side channel: `readMeshSelective`'s cell_tags/patch-type map, reshaped per patch. */
export interface OpenFoamInfo {
  format: 'openfoam';
  patches: Array<{
    /** The negative, MED-style family id `cell_tags` uses for this patch. */
    familyId: number;
    /** Names this family id is known by (usually one; more than one on a collision). */
    names: string[];
    /** The patch `type` (`patch`/`wall`/`symmetry`/...), when known. */
    type?: string;
  }>;
}

/** MED's side channel: family/group names, units, and per-field step/time metadata. */
export interface MedInfo {
  format: 'med';
  /** Point family id -> subset name(s), as `point_tags`/`cell_tags` key them. */
  pointTags: Record<string, string[]>;
  cellTags: Record<string, string[]>;
  meshName: string;
  description: string;
  unitTime: string;
  unitCoords: string;
  /** Family id -> its `FAM_<id>...` group link name. */
  pointTagGroups: Record<string, string>;
  cellTagGroups: Record<string, string>;
  /** Lenient-mode only: constructs this read could not represent, verbatim. */
  skippedConstructs: string[];
  /** Lenient-mode only: field name -> `[UNI, UNT]` unit strings. */
  fieldUnits: Record<string, [string, string]>;
  /** Lenient-mode only: field name -> `{ndt, nor, pdt}` (MED's own step/order/time triple). */
  stepMeta: Record<string, { ndt: number; nor: number; pdt: number }>;
  /** Field name -> every step's time value (always filled, not lenient-only). */
  fieldTimeValues: Record<string, number[]>;
}

/**
 * MDPA's side channel: per-block entity names and every block the mesh cannot
 * hold. Properties ride on `mesh.propertySets` instead (see {@link PropertySet}),
 * not here. Point references (`geometries[].conn`, `meshBlocks[].nodes`) are
 * 0-based point rows; entity and table ids are the file's own.
 */
export interface MdpaInfo {
  format: 'mdpa';
  /** One entry per cell block, mesh block order. */
  entityNames: Array<{ name: string; isCondition: boolean }>;
  /** Lenient-mode only: constructs this read could not represent, verbatim. */
  skippedConstructs: string[];
  /** The non-numeric `ModelPartData` entries (`text` set); numeric ones are `fieldData`. */
  modelPartData?: PropertyValue[];
  /** Top-level `Begin Table` blocks: `key` holds the header arguments (`"1 TIME VALUE"`). */
  tables?: PropertyValue[];
  /** `Begin Geometries` runs: `conn` is flat row-major `(n, nodes per geometry)`. */
  geometries?: Array<{ name: string; type: string; conn: Float64Array; ids: number[] }>;
  /** `Begin Mesh <id>` blocks. */
  meshBlocks?: Array<{
    id: number;
    data: PropertyValue[];
    nodes: number[];
    elementIds: number[];
    conditionIds: number[];
  }>;
  /** Data and membership, by hierarchical part name; ids stay raw and are not remapped by operations. */
  subModelParts?: Array<{
    name: string;
    data: PropertyValue[];
    tables: number[];
    geometryIds?: number[];
    constraintIds?: number[];
  }>;
  /** Every other top-level block (`Constraints`, ...), kept verbatim. */
  rawBlocks?: Array<{ header: string; body: string; end: string }>;
}

/**
 * The shared shape of Ansys (`.cdb`/`.inp`, MAPDL) and UNV's side channel:
 * named point/cell sets the generic {@link Region} shape does not carry.
 */
export interface AnsysUnvInfoShape {
  /** Set name -> 0-based point/node indices. */
  pointSets: Record<string, number[]>;
  /** Set name -> one array of 0-based local indices per cell block. */
  cellSets: Record<string, number[][]>;
}

export interface AnsysInfo extends AnsysUnvInfoShape {
  format: 'ansysinp';
}

export interface UnvInfo extends AnsysUnvInfoShape {
  format: 'unv';
}

/** Gmsh's side channel: `$Entities` bounding-entity tags, one array per cell block. */
export interface GmshInfo {
  format: 'gmsh';
  boundingEntities: number[][];
  /** Entity tags are raw ids; nodePairs is flattened (N,2), 0-based point rows.
   * Ordering/duplicates survive I/O; mesh operations do not remap these rows. */
  periodic?: { entity: number[]; affine: number[]; nodePairs: BigInt64Array | number[] }[];
}

/** One NURBS curve of a B-rep: a trimming curve in a face's (u, v), or an edge's 3-D curve. */
export interface BrepCurve {
  degree: number;
  /** The full knot vector (`n + degree + 1` knots). */
  knots: number[];
  /** Whether the file wrote Kratos's reduced form (without the outer knots). */
  reducedKnots: boolean;
  rational: boolean;
  /** (points, 3) control points; a trimming curve's are (u, v, 0). */
  controlPoints: Float64Array;
  weights: Float64Array;
  /** The control points' ids (Kratos node ids), empty when the file gives none. */
  ids: BigInt64Array | number[];
  /** `[t0, t1]`, or empty. */
  activeRange: number[];
  /** Members not modelled, as compact JSON object text. */
  extra: string;
}

/** A trimming curve of a loop, or an embedded edge of a face. */
export interface BrepTrim {
  /** -1 when the file gives none. */
  trimIndex: number;
  direction: boolean;
  curve: BrepCurve;
  extra: string;
}

/** A topology entry: the face (and trim) an edge or vertex lies on. */
export interface BrepRef {
  /** -1 when the entity is named instead. */
  id: number;
  name: string;
  /** -1 when absent. */
  trimIndex: number;
  /** 1 true, 0 false, -1 absent. */
  relativeDirection: number;
  localCoordinates: number[];
  extra: string;
}

/**
 * Kratos CAD JSON's side channel: the NURBS boundary representation (C++
 * `BrepInfo`) the mesh was sampled from -- trimmed faces, their loops, edges
 * and vertices, as Kratos's `CadJsonInput` reads them. Every index is 0-based;
 * ids are -1 where an entity is named by `name` instead. `writeMesh` writes it
 * back as CAD JSON.
 */
/** Options of `meshCadSurface` (doc/mesh_cad.md). */
export interface MeshCadSurfaceOptions {
  /** The target edge length (required, > 0). */
  targetSize: number;
  /** Sagitta cap of the boundary segments; 0 (default) is off. */
  maxChordalDeviation?: number;
  /** At least this many points inside every edge (default 0). */
  minPointsPerEdge?: number;
  /** Geometric tolerance; 0 (default) is 1e-7 of the control nets' diagonal. */
  tolerance?: number;
  /** `cad:face` cell data and a `face:<k>` cell region per face (default true). */
  recordFaceIds?: boolean;
  /** A line block of the edges with `cad:edge` (default true). */
  edges?: boolean;
  /** Pair trims no edge names by their images (default true). */
  matchUnreferencedTrims?: boolean;
  /** Throw when any face cannot be meshed (default false). */
  strict?: boolean;
  /** The most points in the result (default 50000000). */
  maxPoints?: number;
  /**
   * Refine until every triangle's smallest angle on the surface is at least
   * this (degrees, under 60); 0 (default) keeps the unrefined mesh.
   */
  minAngle?: number;
  /** Passes of guarded smoothing (default 0). */
  smoothIterations?: number;
  /** How smoothing moves a point (default 'laplacian'). */
  smoothMethod?: 'laplacian' | 'odt';
  /**
   * 1 (default) linear triangles; 2 or 3 curved `triangle6` or `triangle10`
   * elements (and `line3` or `line4` edges) whose nodes lie on the surfaces
   * and edges.
   */
  order?: 1 | 2 | 3;
  /**
   * The size's largest growth, `|grad h| <= grading - 1`; 0 (default) is 1.5.
   * Acts only with `curvatureDeviation` or `cellsAcrossGaps` on.
   */
  grading?: number;
  /** Size each region so a chord sits at most this far from the surface; 0 (default) is off. */
  curvatureDeviation?: number;
  /**
   * Size each region so at least this many elements span its local feature
   * size (a wall's thickness, a slot's width); 0 (default) is off.
   */
  cellsAcrossGaps?: number;
  /** Rings of points seeded around each pole (0 to 8; default 0 keeps the fan). */
  poleRings?: number;
  /**
   * Sizes given per face, `{faceIndex: size}` (0-based indices into the
   * B-rep's faces): every point of the face is at most that size (v17.19.0).
   */
  faceSizes?: Record<number, number>;
  /** The same per edge (0-based indices into the B-rep's edges). */
  edgeSizes?: Record<number, number>;
  /**
   * A mesh whose one-component point data `backgroundArray` is the size at
   * its points, read at its nearest surface point.
   */
  background?: Mesh;
  /** The name of that point data array (default 'size'). */
  backgroundArray?: string;
  /** 'mean' (default) meshes each face in its mean metric; 'varying' follows its metric. */
  metric?: 'mean' | 'varying';
  /** Sample chains of short edges meeting smoothly as one (default false). */
  virtualEdges?: boolean;
  /**
   * Mesh a face whose metric's condition number over its coarse mesh passes
   * this in a flattening of that mesh (v17.20.0); 0 (default) is off,
   * otherwise above 1; at order 2 or 3 the curved nodes sit at the
   * flattening's coordinates.
   */
  reparamConditionNumber?: number;
  /** Accept the gaps the model itself declares in its edges' extras (default true since v19.0.0). */
  modelTolerances?: boolean;
  /** Mesh a sliver face with the neighbour it meets tangentially, at any order (default true since v19.0.0). */
  virtualFaces?: boolean;
  /**
   * Lop acute corners (Pav and Walkington 2005) in place of concentric
   * shells (v17.20.0; default false); only with refinement.
   */
  lopCorners?: boolean;
  /**
   * A mesh whose 9-component point data `metricArray` is a field's Hessian
   * (or whose 1-component one is the field, its Hessian then taken): an
   * anisotropic metric from it, with the target interpolation error
   * `metricError`, sizes the triangles in every direction (roadmap 6.10.2),
   * at any order; `minMetricAngle` reports the least angle in the metric.
   */
  metricBackground?: Mesh;
  /** The name of that Hessian array (e.g. 'f:hessian'), or of the field. */
  metricArray?: string;
  /** The target interpolation error (positive). */
  metricError?: number;
  /**
   * With `order` 2 or 3, move a face's own high-order nodes on the surface
   * (quads' too) to untangle a folded curved element before it is
   * straightened (roadmap 6.6.3; default false).
   */
  untangle?: boolean;
  /**
   * 'none' (the default), 'dominant' (pairs of triangles recombined into
   * quads where they make a good one) or 'all' (the quad-dominant mesh of
   * twice the size split into quads only; no `virtualEdges`); order 2 or 3
   * writes quad9 or quad16 (6.8).
   */
  quads?: 'none' | 'dominant' | 'all';
  /**
   * How triangles pair into quads: 'matching' (the default, a maximum
   * matching of greatest total quality, Blossom-quad) or 'greedy' (best pair
   * first) (6.8.1).
   */
  quadPairs?: 'matching' | 'greedy';
}

/** A corner lopped (`lopCorners`, v17.20.0), 0-based face and point. */
export interface MeshCadLoppedCorner {
  face: number;
  point: number;
  /** Its smallest acute wedge in the face's plane (degrees). */
  angleDeg: number;
  /** The distance to the face's nearest other corner. */
  lfs0: number;
  /** Its ball's radius at the end. */
  lopRadius: number;
  /** The most any boundary piece of the face turns (degrees). */
  turningDeg: number;
  /** Corollary 3's bound for that turning on a planar face; 0 on a curved one. */
  statedBoundDeg: number;
  /** The triangles under `minAngle` left in its ball, and their smallest angle. */
  numForced: number;
  minForcedDeg: number;
  /** Every one of them within twice the radius (Lemma 7). */
  withinTwoRadii: boolean;
  /** The bound holds; otherwise `reason` says why not. */
  guaranteed: boolean;
  reason: string;
}

/** A face over `reparamConditionNumber` (v17.20.0). */
export interface MeshCadReparamFace {
  face: number;
  conditionNumber: number;
  /** The same in its flattening's plane (0 when none was built). */
  conditionNumberDisc: number;
  taken: boolean;
  method: 'conformal' | 'mean_value' | 'annulus' | 'none';
  /** Why not taken. */
  reason: string;
}

/** A sliver face found and what became of it (v17.20.0). */
export interface MeshCadMergedFace {
  sliver: number;
  /** The face it is meshed with; -1 for none. */
  host: number;
  width: number;
  edges: number[];
  merged: boolean;
  reason: string;
}

/** Where a declared tolerance accepted a gap (v17.20.0). */
export interface MeshCadToleranceUse {
  edge: number;
  declared: number;
  gap: number;
  where: 'closed_start' | 'corner' | 'projection';
}

/** A corner that keeps triangles under `minAngle`: under 60 degrees, or a pole. */
export interface MeshCadCorner {
  face: number;
  /** The mesh point at it. */
  point: number;
  u: number;
  v: number;
  x: [number, number, number];
  /** In the face's plane; 0 at a pole. */
  angleDeg: number;
  /** The smallest angle of the triangles it forces. */
  minForcedDeg: number;
  /** A pole's reach on the surface; 0 for a small angle. */
  reach: number;
  pole: boolean;
}

/** Options of `boundaryLayer` (doc/boundary_layer.md). */
export interface BoundaryLayerOptions {
  /** The first layer's thickness (required, positive). */
  firstHeight: number;
  /** How many layers, 1 to 1000 (default 3). */
  numLayers?: number;
  /** Each layer's thickness over the one before, 1 to 10 (default 1.2). */
  growth?: number;
  /** Grow against the faces' normals (default false). */
  reverse?: boolean;
  /** Of the distance a point's ray hits, in (0, 1] (default 0.45). */
  collisionFraction?: number;
  /** Passes smoothing that share over neighbours (default 5). */
  smoothIterations?: number;
  /** Halvings of a point's layers before they collapse (default 6). */
  maxShrink?: number;
  /**
   * How a point whose cells fold gives way: `"points"` (default) halves its
   * layers and then collapses it; `"layers"` drops its top layer, so it grows
   * fewer layers at their full thickness.
   */
  collapse?: 'points' | 'layers';
  /** Laplacian passes over the growth directions, 0 to 1000 (default 0). */
  normalSmoothIterations?: number;
  /** Test the last layer's faces against each other and the surface (default true). */
  frontCheck?: boolean;
}

/** What `boundaryLayer` returns. */
export interface BoundaryLayerResult {
  mesh: Mesh;
  numCells: number;
  numWedges: number;
  numHexahedra: number;
  numPyramids: number;
  numTetrahedra: number;
  numShrunk: number;
  numCollapsed: number;
  numNotVisible: number;
  /** With `collapse: "layers"`, the points that grow fewer layers than asked. */
  numFewerLayers: number;
  /** Last-layer face pairs the front test found crossing or touching. */
  numFrontCrossings: number;
  minScaledJacobian: number;
  minThickness: number;
  maxThickness: number;
  capClosed: boolean;
  warnings: string[];
}

/** Options of `extrude` (doc/extrude.md). */
export interface ExtrudeOptions {
  /** The whole displacement of the last level (default `[0, 0, 1]`). */
  direction?: number[];
  /** Layers, 1 or more (default 1); with `offsets`, 1 or their count. */
  numLayers?: number;
  /** Each layer's thickness over the one below's (default 1, uniform). */
  ratio?: number;
  /** Explicit level fractions, increasing, positive, the last 1. */
  offsets?: number[];
  /** Attach Int32 `extrude:layer` cell data (default false). */
  recordLayers?: boolean;
  /** Refuse more profile cells times layers (default 20000000). */
  maxCells?: number;
}

/** Options of `revolve` (doc/extrude.md). */
export interface RevolveOptions {
  /** The axis direction (default `[0, 1, 0]`). */
  axis?: number[];
  /** A point of the axis (default the origin). */
  axisPoint?: number[];
  /** Degrees, 0 < |angle| <= 360, right-hand rule (default 360, a full turn). */
  angle?: number;
  /** Steps of the turn (default 16; at least 3 for a full turn). */
  numLayers?: number;
  /** On the axis: a fraction of the bounding-box diagonal (default 1e-9). */
  tolerance?: number;
  /** Attach Int32 `revolve:layer` cell data (default false). */
  recordLayers?: boolean;
  /** Refuse more profile cells times layers (default 20000000). */
  maxCells?: number;
}

/** What `extrude` and `revolve` return. */
export interface SweepResult {
  mesh: Mesh;
  numCells: number;
  numHexahedra: number;
  numWedges: number;
  numPyramids: number;
  numTetrahedra: number;
  /** A swept curve's quads. */
  numQuads: number;
  /** A swept curve's triangles, where an end is on the axis. */
  numTriangles: number;
  /** Profile cells turned to face the sweep. */
  numFlipped: number;
  /** `revolve` only: profile points on the axis. */
  numOnAxis?: number;
  /** `revolve` only: a full turn, closed on itself. */
  full?: boolean;
  /** The least scaled Jacobian of a volume cell; 0 for a swept curve. */
  minScaledJacobian: number;
  warnings: string[];
}

/** Options of `mirror` (doc/mirror.md). */
export interface MirrorOptions {
  /** A point of the plane (default the origin). */
  origin?: number[];
  /** The plane's normal (default `[1, 0, 0]`). */
  normal?: number[];
  /** The input followed by its image (default false). */
  keepOriginal?: boolean;
  /** With `keepOriginal`, share the points on the plane (default true). */
  weld?: boolean;
  /** On the plane: a fraction of the bounding-box diagonal (default 1e-9). */
  tolerance?: number;
  /** Reflect float vector and tensor data on the copies (default false). */
  reflectVectorData?: boolean;
}

/** What `mirror` returns. */
export interface MirrorResult {
  mesh: Mesh;
  numFlippedCells: number;
  numPointsOnPlane: number;
  numDroppedCells: number;
  numDroppedSides: number;
  warnings: string[];
}

/** The parameters every MMG operation shares (the C API's `mio_mmg_params`). */
export interface MmgParameters {
  hmin?: number;
  hmax?: number;
  hausd?: number;
  hgrad?: number;
  hgradreq?: number;
  angleDetection?: number;
  optim?: boolean;
  noInsert?: boolean;
  noSwap?: boolean;
  noMove?: boolean;
  noSurf?: boolean;
  nreg?: boolean;
  opnbdy?: boolean;
  mem?: number;
  verbose?: number;
  /** Point ids MMG must keep. */
  frozen?: number[];
  /** Region names whose entities MMG must keep. */
  required?: string[];
  /** Per-region sizes. */
  local?: { region: string; hmin?: number; hmax?: number; hausd?: number }[];
}

/** Options of `adapt`. */
export interface AdaptOptions extends MmgParameters {
  hsiz?: number;
  size?: string;
  metric?: string;
}

/** Options of `discretizeLevelset`. */
export interface DiscretizeLevelsetOptions extends MmgParameters {
  levelSet?: string;
  isovalue?: number;
  removeSmallComponents?: number;
  materials?: { ref: number; split?: boolean; refInside?: number; refOutside?: number }[];
}

/** Options of `meshDomain`. */
export interface MeshDomainOptions extends MmgParameters {
  hsiz?: number;
  size?: string;
  /** A point inside each hole, flattened (x, y[, z]) per hole. */
  holes?: number[];
}

/** Options of `move`. */
export interface MoveOptions extends MmgParameters {
  displacement?: string;
  moving?: string[];
  lagrangian?: number;
}

/** Options of `metricFromHessian`. */
export interface MetricFromHessianOptions {
  hessian?: string;
  error?: number;
  hmin?: number;
  hmax?: number;
  output?: string;
}

/** What an MMG operation returns. */
export interface MmgResult {
  mesh: Mesh;
  report: {
    status: 'success' | 'lowFailure';
    library: string;
    numPointsIn: number;
    numPointsOut: number;
    numElementsIn: number;
    numElementsOut: number;
    quality: { min: number; max: number; mean: number; count: number };
    warnings: string[];
  };
}

/** Options of `selectRegion` (doc/select.md). At least one criterion is required. */
export interface SelectRegionOptions {
  /** What the region groups (default 'cell'); 'side' names (cell, local facet) pairs. */
  kind?: 'cell' | 'point' | 'side';
  /** The region's integer tag (default -1, none). */
  tag?: number;
  /** How a cell or side reduces its nodes for box, plane and sphere (default 'all'). */
  mode?: 'all' | 'any' | 'centroid';
  /** Side regions consider only facets owned by one cell (default true). */
  boundaryOnly?: boolean;
  /** [xmin, ymin, zmin, xmax, ymax, zmax]. */
  box?: number[];
  /** [px, py, pz, nx, ny, nz]: inside is (p - point) . normal >= 0. */
  plane?: number[];
  /** [cx, cy, cz, r], the closed ball. */
  sphere?: number[];
  /** [array, op, value] on point data (points) or cell data (cells, sides). */
  where?: [string, string, number];
  /** [metric, op, value] on a computeQuality metric; cells and sides only. */
  quality?: [string, string, number];
  /** The k-th node-connected component (0-based, split's piece order). */
  component?: number;
  /** [x, y, z]: grow a patch from the facet nearest it. */
  seed?: number[];
  /** The largest dihedral angle, in degrees, the growth crosses (default 30). */
  featureAngle?: number;
  /** The largest angle, in degrees, to the seed's normal (default 0, off). */
  normalTolerance?: number;
}

/** What `selectRegion` returns. */
export interface SelectRegionResult {
  /** The input plus the region. */
  mesh: Mesh;
  numCandidates: number;
  numSelected: number;
  /** Facets of the grown patch, or -1 without a seed. */
  numGrown: number;
  /** Node-connected components, or -1 without that criterion. */
  numComponents: number;
}

/** Options of `findIntersections` (doc/find_intersections.md). */
export interface FindIntersectionsOptions {
  /** A second surface: report where the two meet instead of self-intersections. */
  other?: Mesh;
  /** Restrict the mesh to this named cell region. */
  region?: string;
  /** Restrict `other` to this named cell region. */
  regionOther?: string;
  /** Build the line mesh of the intersection segments (default true). */
  segments?: boolean;
  /** Keep at most this many pairs (default 0: all); the counts still cover every pair. */
  maxPairs?: number;
}

/** What `findIntersections` returns. */
export interface FindIntersectionsResult {
  /** The mesh with the `intersections:count` cell data. */
  mesh: Mesh;
  /** `other` with its counts, or null. */
  other: Mesh | null;
  /** The intersection segments as a line mesh, or null. */
  segments: Mesh | null;
  /** (cell of mesh, cell of other) global cell ids, two per pair. */
  pairs: Int32Array;
  numPairs: number;
  numTrianglePairs: number;
  numCoplanar: number;
  numSegments: number;
  numCellsA: number;
  numCellsB: number;
  truncated: boolean;
  clean: boolean;
  warnings: string[];
}

/** Options of `thickness` (doc/thickness.md). */
export interface ThicknessOptions {
  /** The surface to reach (default: the mesh itself). */
  other?: Mesh;
  /** "inward" (thickness), "outward" (clearance) or "auto" (default). */
  direction?: 'auto' | 'inward' | 'outward';
  /** The longest ray (default 0: the bounding-box diagonal). */
  maxDistance?: number;
  /** Count the hits below it (default 0: none). */
  threshold?: number;
  /** Measure only this named cell region. */
  region?: string;
  /** Reach only this named cell region of the target. */
  regionOther?: string;
  /** `'ray'` (default), `'sphere'` or `'cone'` (roadmap 7.5.1). */
  method?: 'ray' | 'sphere' | 'cone';
  /** The cone's half-angle in degrees and its rays. */
  coneAngle?: number;
  coneRays?: number;
  /** Rays both ways, either face of a triangle counting (roadmap 7.5.2). */
  twoSided?: boolean;
  /** Step over triangles more edge-on to the ray than this, degrees. */
  maxNormalDeviation?: number;
}

/** What `thickness` returns. */
export interface ThicknessResult {
  /** The mesh with `thickness:distance` (NaN for a miss) and `thickness:hit_cell`. */
  mesh: Mesh;
  direction: 'inward' | 'outward';
  numCells: number;
  numHit: number;
  numMissed: number;
  numBelow: number;
  min: number;
  max: number;
  mean: number;
  /** The global cell of the least distance, -1 when nothing was hit. */
  minCell: number;
  minPoint: Float64Array;
  maxDistance: number;
  warnings: string[];
  /** The method used, and the 2nd and 95th percentiles of the hits. */
  method: string;
  p2: number;
  p95: number;
}

/** Options of `deviation` (doc/deviation.md): a `reference` or a `primitive`. */
export interface DeviationOptions {
  /** The reference surface. */
  reference?: Mesh;
  /** A fitted primitive instead: its type and ten `fit:patch_params` entries. */
  primitive?: {
    type: 'plane' | 'sphere' | 'cylinder' | 'cone' | 'torus';
    params: number[];
  };
  /** Report the share within +-tolerance (default 0: none). */
  tolerance?: number;
  /** Histogram bins (default 20). */
  bins?: number;
  /** `[lo, hi]` of the histogram (default: +-max|d|). */
  range?: [number, number];
  /** The far-side rule's angle in degrees (default 90; 180 turns it off). */
  maxNormalAngle?: number;
  /** Measure against only this named cell region of the reference. */
  referenceRegion?: string;
  /** Register the scan to the reference first (roadmap 7.4.1). */
  register?: boolean;
}

/** What `deviation` returns. */
export interface DeviationResult {
  /** The scan with the `deviation:distance` point data (NaN where unmeasured). */
  mesh: Mesh;
  numPoints: number;
  numMeasured: number;
  min: number;
  max: number;
  mean: number;
  rms: number;
  /** Population standard deviation about the mean. */
  sigma: number;
  percentiles: { p1: number; p5: number; p50: number; p95: number; p99: number };
  /** `bins + 1` edges. */
  histogramEdges: Float64Array;
  /** `bins` counts. */
  histogramCounts: Float64Array;
  numOutsideRange: number;
  /** The share within +-tolerance (NaN without one). */
  shareWithin: number;
  /** The 95th percentile of |d|, rounded up to two significant figures. */
  suggestedRange: number;
  numWithoutNormal: number;
  warnings: string[];
  /** With `register`: the registration applied (16 numbers, row-major). */
  registered: boolean;
  matrix: number[];
  registrationRms: number;
}

/** Options of `deviationRegions` (doc/deviation.md). */
export interface DeviationRegionsOptions {
  /** Cells beyond +-tolerance are excess or missing material (required, > 0). */
  tolerance: number;
  /** The signed deviation point data (default `deviation:distance`). */
  field?: string;
  /** Region names are `<prefix>excess_<k>` and `<prefix>missing_<k>` (default `deviation:`). */
  prefix?: string;
  /** Drop regions smaller than this area (default 0). */
  minArea?: number;
}

/** One region `deviationRegions` found. */
export interface DeviationRegion {
  name: string;
  /** +1 excess, -1 missing material. */
  sign: number;
  numCells: number;
  area: number;
  extreme: number;
  mean: number;
  /** The signed volume estimate, the sum of d * area. */
  volume: number;
  centroid: Float64Array;
  /** lo x, y, z, hi x, y, z. */
  bounds: Float64Array;
}

/** What `deviationRegions` returns. */
export interface DeviationRegionsResult {
  /** The mesh with one cell region per region and `deviation:region`. */
  mesh: Mesh;
  /** Largest |volume| first. */
  regions: DeviationRegion[];
  numExcess: number;
  numMissing: number;
  numDropped: number;
  warnings: string[];
}

/** Options of `exaggerate` (doc/deviation.md). */
export interface ExaggerateOptions {
  /** The signed deviation point data (default `deviation:distance`). */
  field?: string;
  /** Displacement per unit deviation (default 10). */
  scale?: number;
  /** Clamp the deviation first (default 0: the suggested colour range). */
  clamp?: number;
  /** Smoothing radius over the bounding-box diagonal (default 0.01). */
  smoothFraction?: number;
}

/** What `exaggerate` returns. */
export interface ExaggerateResult {
  mesh: Mesh;
  clamp: number;
  radius: number;
  numMoved: number;
  warnings: string[];
}

/** Options of `colorize` (doc/colorize.md). */
export interface ColorizeOptions {
  /** The point or cell data to colour by (required). */
  field: string;
  /** A colormap name (default `viridis`). */
  cmap?: string;
  /** The range (default: the field's min and max). */
  vmin?: number;
  vmax?: number;
  /** With the automatic range, +-max|v|. */
  symmetric?: boolean;
  /** Bands at fixed steps (default 0: continuous). */
  steps?: number;
  /** `#rrggbb` for a non-finite value (default `#808080`). */
  nanColor?: string;
  /** Colour by this 0-based component (default -1: the magnitude). */
  component?: number;
}

/** What `colorize` returns. */
export interface ColorizeResult {
  /** The mesh with UInt8 `red`, `green` and `blue` data. */
  mesh: Mesh;
  vmin: number;
  vmax: number;
  location: 'point' | 'cell';
}

/** Options of `tetrahedralize` (doc/tetrahedralize.md). */
export interface TetrahedralizeOptions {
  /**
   * `"auto"` (default: Netgen when built in, else `"octree"`), `"netgen"`
   * (the surface kept; no WebAssembly build carries it) or `"octree"` (the
   * native isosurface stuffing, the boundary fitted).
   */
  /** The external `tetgen` and `gmsh` meshers of the native builds never run in
   * WebAssembly: another name is refused, naming the backends this build has. */
  backend?: 'auto' | 'netgen' | 'octree';
  /** The largest edge asked of the tetrahedra (0, the default, is none). */
  maxSize?: number;
  /** The largest volume asked of a tetrahedron (0, the default, is none). */
  maxVolume?: number;
  /** How fast the size grows away from the surface, in [0, 1] (default 0.3). */
  grading?: number;
  /** Passes of the backend's volume optimisation, 0 to 100 (default 3). */
  optimizeSteps?: number;
  /** Refuse a result of more tetrahedra (default 50000000). */
  maxCells?: number;
  /** The cell data naming each triangle's CAD face (default "cad:face"). */
  faceArray?: string;
  /** Run optimize_volume on each region after the backend, the boundary and the
   * points kept (default false). */
  postOptimize?: boolean;
  /** Refuse a result whose boundary triangles had to be divided (default false). */
  strictBoundary?: boolean;
  /** Mend a surface that crosses itself first, rather than refuse it (default false). */
  resolveIntersections?: boolean;
  /** Put points on the surface's edges where that clears a flat tetrahedron, with
   * the "native" backend only (default false). */
  splitSurface?: boolean;
}

/** What `tetrahedralize` returns. */
export interface TetrahedralizeResult {
  mesh: Mesh;
  numTetrahedra: number;
  /** Every point of the result. */
  numPoints: number;
  /** Of those, inside the surface. */
  numNewPoints: number;
  /** Enclosed regions, one per shell. */
  numRegions: number;
  numBoundaryTriangles: number;
  /** Every surface triangle and its points kept exactly. */
  boundaryPreserved: boolean;
  /** Points the mesher had to add on the boundary. */
  numBoundaryPointsAdded: number;
  /** Whether `resolveIntersections` changed the surface. */
  surfaceChanged: boolean;
  numIntersectionsResolved: number;
  surfaceDeviation: number;
  /** Tetrahedra with a dihedral angle under 1 degree, and those the surface forces. */
  numFlatTetrahedra: number;
  numForcedFlatTetrahedra: number;
  /** Whether boundary triangles were divided (their union is unchanged). */
  boundarySubdivided: boolean;
  hausdorffToSurface: number;
  minDihedralDeg: number;
  maxDihedralDeg: number;
  volume: number;
  /** The backend that ran. */
  backend: string;
  warnings: string[];
}

/** Options of `splitNonManifold` (doc/split_non_manifold.md). */
export interface SplitNonManifoldOptions {
  /** Split the points whose faces form several fans (default true). */
  vertices?: boolean;
  /** Split the edges used by more than two faces (default true). */
  edges?: boolean;
  /** Attach repair:parent_cell and repair:source_point (default false). */
  recordParentIds?: boolean;
}

/** Options of `fillHoles` (doc/fill_holes.md). */
export interface FillHolesOptions {
  /** The most edges a hole may have to be closed; 0 for no limit (default 100). */
  maxHoleEdges?: number;
  /** The longest bounding-box diagonal of a hole to close; 0 for no limit (default 0.1). */
  maxHoleSize?: number;
  /** Max_hole_size is a fraction of the mesh's bounding-box diagonal (default true). */
  relative?: boolean;
  /** How a hole is filled: fan, flat or curved (default 'curved'). */
  fillStyle?: 'fan' | 'flat' | 'curved';
  /** Refine the patch to the density of the rim (default true). */
  refine?: boolean;
  /** The higher, the finer the patch (default sqrt(2)). */
  density?: number;
  /** Regions whose holes stay open: side regions, cell regions of lines or point regions (default none). */
  keepBoundaries?: string[];
  /** The floating-point data of the new cells; NaN when not given (default NaN). */
  fillValue?: number;
  /** The cell region the new cells join (default none). */
  regionForNewCells?: string;
  /** Attach repair:parent_cell and repair:source_point (default false). */
  recordParentIds?: boolean;
}

/** Options of `fixCellOrientation` (doc/fix_cell_orientation.md). */
export interface FixCellOrientationOptions {
  /** The cell types to look at; all when not given (default none). */
  types?: string[];
}

/** Options of `stitch` (doc/stitch.md). */
export interface StitchOptions {
  /** How far apart two points may be to be joined (default 1e-06). */
  tolerance?: number;
  /** Tolerance is a fraction of the bounding-box diagonal (default true). */
  relative?: boolean;
  /** Cut edges where a boundary point lies on them (default true). */
  tJunctions?: boolean;
  /** Join only edges of one connected component (default false). */
  onlyWithinComponent?: boolean;
  /** Attach repair:parent_cell and repair:source_point (default false). */
  recordParentIds?: boolean;
}

/** Options of `removeDegenerateFaces` (doc/remove_degenerate_faces.md). */
export interface RemoveDegenerateFacesOptions {
  /** A triangle whose shortest edge is below this fraction of its longest is a needle (default 0.01). */
  needleRatio?: number;
  /** A triangle with an angle of at least this, in degrees, is a cap (default 177). */
  capAngle?: number;
  /** Rounds at most (default 10). */
  maxIterations?: number;
  /** Keep the boundary where it is (default true). */
  preserveBoundary?: boolean;
  /** Keep the edges where the faces meet at more than feature_angle (default true). */
  preserveFeatures?: boolean;
  /** The angle of a feature edge, in degrees (default 30). */
  featureAngle?: number;
  /** Attach repair:parent_cell and repair:source_point (default false). */
  recordParentIds?: boolean;
}

/** Options of `resolveSelfIntersections` (doc/resolve_self_intersections.md). */
export interface ResolveSelfIntersectionsOptions {
  /** Rings of faces to remove round the intersecting ones (default 1). */
  ring?: number;
  /** Rounds at most (default 10). */
  maxIterations?: number;
  /** The most edges a hole may have to be closed; 0 for no limit (default 100). */
  maxHoleEdges?: number;
  /** The floating-point data of the new cells; NaN when not given (default NaN). */
  fillValue?: number;
  /** The cell region the new cells join (default none). */
  regionForNewCells?: string;
  /** Attach repair:parent_cell and repair:source_point (default false). */
  recordParentIds?: boolean;
}

/** Options of `wrap` (doc/wrap.md). */
export interface WrapOptions {
  /** The size of the lattice cells at the input (default 0.01). */
  cellSize?: number;
  /** Everything within this distance of the input counts as inside (default 0). */
  offset?: number;
  /** Cell_size and offset are fractions of the bounding-box diagonal (default true). */
  relative?: boolean;
  /** The winding number that counts as inside, between 0 and 1 (default 0.5). */
  isovalue?: number;
  /** Move the points onto the input where it is near (not with an offset) (default true). */
  project?: boolean;
  /** The most lattice cells to make (default 20000000). */
  maxCells?: number;
  /** Put points on the edges and corners of the input (default false). */
  sharpEdges?: boolean;
  /** The least angle between two faces that makes the edge between them sharp, in degrees (default 30). */
  featureAngle?: number;
  /** Fill the gaps up to this width without making the rest thicker; 0 for none; in the units of cell_size (default 0). */
  closeGaps?: number;
  /** Give the new cells and points the data and the cell regions of the nearest input (default false). */
  transferData?: boolean;
  /** Rebuild only the places with defects and keep every other cell (default false). */
  local?: boolean;
  /** With local: rings of cells round a defect to rebuild as well (default 1). */
  rings?: number;
  /** With local: the longest bounding-box diagonal of a hole to close, in the units of cell_size; 0 for no limit (default 0.1). */
  maxHoleSize?: number;
  /** With local: regions whose holes stay open: side regions, cell regions of lines or point regions (default none). */
  keepBoundaries?: string[];
}

/** Options of `repairLadder` (doc/repair.md). */
export interface RepairLadderOptions {
  /** The steps of a round, in order: clean, split_non_manifold, orient, stitch, fill_holes, orient_outward, remove_degenerate_faces, resolve_self_intersections, remove_islands, remove_orphans; the default ones when not given (default none). */
  steps?: string[];
  /** Rounds at most (default 3). */
  maxRounds?: number;
  /** The distance within which points are joined (default 1e-09). */
  weldTolerance?: number;
  /** Weld_tolerance is a fraction of the bounding-box diagonal (default true). */
  relative?: boolean;
  /** Count self-intersections in the diagnoses (default true). */
  checkIntersections?: boolean;
  /** Add that step to the default ones (default false). */
  resolveSelfIntersections?: boolean;
  /** Add that step to the default ones (default false). */
  removeIslands?: boolean;
  /** Stitch's tolerance, as a fraction of the bounding-box diagonal (default 1e-06). */
  stitchTolerance?: number;
  /** The most edges a hole may have to be closed; 0 for no limit (default 100). */
  maxHoleEdges?: number;
  /** The largest hole to close, as a fraction of the mesh's bounding-box diagonal; 0 for no limit (default 0.1). */
  maxHoleSize?: number;
  /** How a hole is filled: fan, flat or curved (default 'curved'). */
  fillStyle?: 'fan' | 'flat' | 'curved';
  /** Regions whose holes stay open: side regions, cell regions of lines or point regions (default none). */
  keepBoundaries?: string[];
  /** A triangle whose shortest edge is below this fraction of its longest is a needle (default 0.01). */
  needleRatio?: number;
  /** A triangle with an angle of at least this, in degrees, is a cap (default 177). */
  capAngle?: number;
  /** The angle of an edge that remove_degenerate_faces keeps, in degrees (default 30). */
  featureAngle?: number;
  /** Rings of faces that resolve_self_intersections removes (default 1). */
  ring?: number;
  /** Remove_islands drops the components below this fraction of the mesh's bounding-box diagonal (default 0.01). */
  minIslandDiagonal?: number;
  /** The floating-point data of the new cells; NaN when not given (default NaN). */
  fillValue?: number;
  /** The cell region the new cells join (default none). */
  regionForNewCells?: string;
  /** Attach repair:parent_cell and repair:source_point (default false). */
  recordParentIds?: boolean;
  /** What to do when the rounds leave defects: none, local (wrap the places that have some) or full (wrap the whole surface) (default 'none'). */
  fallback?: 'none' | 'local' | 'full';
  /** The lattice cells of the fallback, as a fraction of the bounding-box diagonal (default 0.01). */
  fallbackCellSize?: number;
  /** Put points on the edges and corners of the input in the fallback (default false). */
  fallbackSharpEdges?: boolean;
}

/** The report of a repair operation: its counts, under their snake_case names, and these. */
export interface RepairStepReport {
  /** The operation left some of what it is there to mend. */
  defects_remain: boolean;
  /** Ids by kind; edges and pairs hold two ids each. */
  examples: Record<string, number[] | number[][]>;
  skipped: { what: string; reason: string }[];
  warnings: string[];
  [count: string]: unknown;
}

/** The report of `repairLadder`. */
export interface RepairLadderReport {
  before: DiagnoseReport;
  after: DiagnoseReport;
  steps: { round: number; step: string; report: RepairStepReport }[];
  rounds: number;
  /** `after.verdict` is `"clean"`. */
  fully_repaired: boolean;
}

/** Options of `diagnose` (doc/diagnose.md). */
export interface DiagnoseOptions {
  /** The length below which two things coincide (default 1e-9). */
  tolerance?: number;
  /** `tolerance` is a fraction of the bounding-box diagonal (default true). */
  relative?: boolean;
  /** Count self-intersections, the slowest check (default true). */
  checkIntersections?: boolean;
  /** Add the quality summary (default true). */
  quality?: boolean;
  /** A triangle whose shortest edge is below this fraction of its longest is a needle (default 0.01). */
  needleRatio?: number;
  /** A triangle with an angle above this, in degrees, is a cap (default 177). */
  capAngle?: number;
  /** Entries kept in each list (default 100). */
  maxListed?: number;
}

/** What `diagnose` returns: the JSON report of every binding, with its snake_case keys. */
export interface DiagnoseReport {
  /** The counts for the 2-D cells; `null` without any. */
  surface: Record<string, number | boolean | number[] | null> | null;
  /** The counts for the volume cells; `null` without any. */
  volume: Record<string, number | Record<string, number | null>> | null;
  /** The quality summary; `null` when turned off. */
  quality: Record<string, unknown> | null;
  /** No defect, defects meshio++ can fix, or others. */
  verdict: "clean" | "repairable" | "defective";
  /** The ids of the offenders, by kind; edges and pairs hold two ids each. */
  examples: Record<string, number[] | [number, number][]>;
  /** The checks that did not run. */
  skipped: { what: string; reason: string }[];
  warnings: string[];
}

/** Options of `checkTetrahedra` (doc/check_tetrahedra.md). */
export interface TetrahedraCheckOptions {
  /** A volume under this fraction of the longest edge cubed (plus the effect of the
   *  written coordinates' precision) counts as zero (default 1e-6). */
  zeroVolumeFactor?: number;
}

/** What `checkTetrahedra` returns. */
export interface TetrahedraCheckResult {
  /** `tetra` and `tetra10` cells examined. */
  numTetrahedra: number;
  /** Volume below minus the tolerance. */
  numInverted: number;
  /** Volume within the tolerance. */
  numDegenerate: number;
  /** Pairs of tetrahedra sharing a face whose opposite nodes lie on the same side of it. */
  numOverlaps: number;
  /** Smallest signed volume (0 without tetrahedra). */
  minVolume: number;
  /** Largest signed volume (0 without tetrahedra). */
  maxVolume: number;
  /** No inverted or degenerate tetrahedron and no overlap. */
  valid: boolean;
  /** What the check could not examine. */
  warnings: string[];
}

/** Options of `checkConformity` (doc/check_conformity.md). */
export interface ConformityOptions {
  /** Distances at or below this fraction of the examined facets' bounding-box
   *  diagonal count as zero (default 1e-9). */
  tolerance?: number;
  /** Attach the `conformity:hanging` point data (default true). */
  attachFlags?: boolean;
}

/** What `checkConformity` returns. */
export interface ConformityResult {
  /** The input, unchanged but for `conformity:hanging` (1 hanging node, 2 T-junction). */
  mesh: Mesh;
  /** 3 for volume cells, 2 for 2-D cells, 0 when nothing was examined. */
  dimension: number;
  /** Points on a volume cell's face or edge that the cell does not use. */
  numHangingNodes: number;
  /** Points on a 2-D cell's edge that the cell does not use. */
  numTJunctions: number;
  /** Pairs of unmatched facets in one plane that overlap over a positive area. */
  numPartialOverlaps: number;
  /** Pairs of coincident unmatched facets with different point ids. */
  numUnweldedFacets: number;
  numBoundaryFacets: number;
  numNonManifoldFacets: number;
  /** None of the four defects above. */
  conforming: boolean;
  /** The `findInterface` mode that suits the mesh. */
  interfaceMode: 'conforming' | 'weld' | 'proximity';
  warnings: string[];
}

/** Options of `errorSize` (doc/error.md). */
export interface ErrorSizeOptions {
  /** The target global error, in the indicator's norm (positive; required). */
  targetError: number;
  /** The one-component cell data indicator (default "error:zz"). */
  errorArray?: string;
  /** The indicator's rate in the cell size (default 1, for linear elements). */
  order?: number;
  /** The least size written (0, the default, is no bound). */
  minSize?: number;
  /** The greatest size written (0, the default, is no bound). */
  maxSize?: number;
  /** The point data array written (default "size"). */
  output?: string;
  /** Replace an existing array of that name (default false). */
  overwrite?: boolean;
}

/** What `errorSize` returns. */
export interface ErrorSizeResult {
  mesh: Mesh;
  /** Cells evaluated. */
  numCells: number;
  /** Cells whose indicator or size is not finite. */
  numSkipped: number;
  /** Cell sizes the bounds clamped. */
  numClamped: number;
  /** The least and greatest point size written. */
  minSize: number;
  maxSize: number;
}

/** Options of `projectToCad` (doc/project_to_cad.md). */
export interface ProjectToCadOptions {
  /** The cell data naming each triangle's or quad's CAD face (default "cad:face"). */
  faceArray?: string;
  /** The cell data naming each line's CAD edge (default "cad:edge"). */
  edgeArray?: string;
  /** A point farther than this stays (0, the default, is no limit). */
  maxDistance?: number;
  /** Samples per knot span when testing a face's trims (default 16). */
  trimSamples?: number;
}

/** What `projectToCad` returns. */
export interface ProjectToCadResult {
  mesh: Mesh;
  numProjected: number;
  numOnEdges: number;
  /** Of those on edges, the points put onto the edge's own 3-D curve. */
  numOnCurves: number;
  numCorners: number;
  numAmbiguous: number;
  numTooFar: number;
  numFailed: number;
  numOutsideTrim: number;
  maxMove: number;
  /** The points (0-based) projected outside their face's trims, ascending. */
  outsideTrim: number[];
  warnings: string[];
}

/** One face's outcome in `meshCadSurface`'s report. */
export interface MeshCadFaceRecord {
  face: number;
  id: number;
  status:
    | 'ok'
    | 'empty'
    | 'open_loop'
    | 'self_intersecting'
    | 'degenerate'
    | 'projection_failed'
    | 'budget_exceeded'
    | 'unsupported'
    | 'other';
  reason: string;
  numTriangles: number;
  numInteriorPoints: number;
  numDegenerateDropped: number;
  minAngleDeg: number;
  maxAngleDeg: number;
  minEdge: number;
  maxEdge: number;
  numRefinementPoints: number;
  numSmoothed: number;
  /** Its sharpest corner under 60 degrees; 180 for none. */
  minInputAngleDeg: number;
  belowBound: boolean;
  /** The smallest angle of its triangles no corner forces. */
  boundDeg: number;
  corners: MeshCadCorner[];
  /** The edges finer than its given size allows (v17.19.0). */
  limitedByEdges: number[];
}

/** What `meshCadSurface` returns. */
export interface MeshCadSurfaceResult {
  mesh: Mesh;
  numPoints: number;
  numTriangles: number;
  numEdgeSegments: number;
  numFaces: number;
  numFailed: number;
  numEdges: number;
  numOpenEdges: number;
  numNonManifoldEdges: number;
  numMisorientedEdges: number;
  numDegenerateDropped: number;
  tolerance: number;
  minAngleDeg: number;
  maxAngleDeg: number;
  minEdge: number;
  maxEdge: number;
  maxEdgeGap: number;
  faces: MeshCadFaceRecord[];
  warnings: string[];
  numRefinementPoints: number;
  numFacesBelowBound: number;
  numSmoothed: number;
  /** Curved elements whose Jacobian was not positive everywhere, kept straight-sided. */
  numCurvedStraightened: number;
  /** Every angle of every triangle on the surface, in 18 bins of 10 degrees. */
  angleHistogram: number[];
  /** Each virtual edge's chain of edge indices (v17.19.0). */
  virtualEdges: number[][];
  /** The faces over `reparamConditionNumber` (v17.20.0). */
  reparametrised: MeshCadReparamFace[];
  /** The sliver faces found (v17.20.0). */
  mergedFaces: MeshCadMergedFace[];
  /** Where declared tolerances accepted gaps (v17.20.0). */
  toleranceUses: MeshCadToleranceUse[];
  /** The corners lopped (v17.20.0). */
  loppedCorners: MeshCadLoppedCorner[];
  /** Curved elements kept curved by untangling (6.6.3). */
  numUntangled: number;
  /** Quads, the triangles left beside them, and the least scaled Jacobian of a quad (6.8). */
  numQuads: number;
  numLeftoverTriangles: number;
  minQuadScaledJacobian: number;
  /**
   * With a `metricBackground`, the least corner angle of a cell in the metric
   * at its centroid, in degrees (the measure refinement judges by); 0 without.
   */
  minMetricAngle: number;
}

/** Sampling options of `igaRefine` / `igaSample`. */
export interface IgaOptions {
  /** Cells per knot span and direction of the sampling; 0 is automatic. */
  sampleSubdivisions?: number;
  /** B-rep: points per knot span a trimming curve is sampled at (2..4096). */
  trimSamples?: number;
  /** B-rep: sample the edges that have a 3-D curve. */
  edges?: boolean;
  /** B-rep: keep only the cells inside the trimming loops. */
  trim?: boolean;
}

/**
 * A B-rep in CAD JSON's shape: what a `cad_json` file holds, what `fitCad`
 * returns as `info`, and -- in the full artifact -- what reading a `step` or
 * `iges` file with `{info: true}` returns (still `format: 'cad_json'`, so
 * `writeMesh(path, mesh, 'cad_json', {info})` and the `iga*` operations take
 * it unchanged).
 */
export interface CadJsonInfo {
  format: 'cad_json';
  /** The face surfaces: two degrees, two full knot vectors, (points, 3) control net (u fastest). */
  patches: { degrees: number[]; knots: number[][]; controlPoints: Float64Array; weights: Float64Array }[];
  breps: { id: number; name: string; faces: number[]; edges: number[]; vertices: number[]; extra: string }[];
  faces: {
    id: number;
    name: string;
    /** Index into `patches`. */
    patch: number;
    swappedNormal: boolean;
    trimmed: boolean;
    rational: boolean;
    reducedKnots: boolean;
    controlPointIds: BigInt64Array | number[];
    loops: { type: string; trims: BrepTrim[]; extra: string }[];
    embeddedEdges: BrepTrim[];
    surfaceExtra: string;
    extra: string;
  }[];
  edges: { id: number; name: string; curve: BrepCurve | null; topology: BrepRef[]; extra: string }[];
  vertices: { id: number; name: string; topology: BrepRef[]; extra: string }[];
  /** The file's other top-level members (Kratos: tolerances, version_number). */
  extra: string;
}

/**
 * MFEM's side channel (v16.40.0): the NURBS patches an `MFEM NURBS mesh` was
 * sampled from (C++ `NurbsInfo`). Arrays are flat, their widths given beside
 * them; every index is 0-based. `writeMesh` writes the patches back as an
 * `MFEM NURBS mesh` while the mesh still is their sampling (it refuses a mesh
 * moved or edited since). A mesh that is not NURBS has no patches.
 */
export interface MfemInfo {
  format: 'mfem';
  patches: {
    /** Degree per parametric direction. */
    degrees: number[];
    /** One knot vector per parametric direction. */
    knots: number[][];
    /** Components of each control point. */
    spaceDim: number;
    /** (points, spaceDim) Cartesian control points, direction 0 fastest. */
    controlPoints: Float64Array;
    /** One weight per control point. */
    weights: Float64Array;
    /** Per field (see `fieldNames`): (points, fieldComponents[k]) control values. */
    fields: Float64Array[];
  }[];
  /** The point-data name of each field the patches carry. */
  fieldNames: string[];
  /** Components of each field. */
  fieldComponents: number[];
  /** The file's patch topology, or null when the source states none. */
  topology: {
    dimension: number;
    numVertices: number;
    /** (patches, 2^dimension) corner vertices. */
    patchVertices: BigInt64Array | number[];
    patchAttributes: BigInt64Array | number[];
    /** (boundary patches, 2^(dimension-1)) corner vertices. */
    boundaryVertices: BigInt64Array | number[];
    boundaryAttributes: BigInt64Array | number[];
    /** (edges, 3): knot vector, vertex, vertex. */
    edges: BigInt64Array | number[];
  } | null;
  /** The patch of each element cell (the first block). */
  cellPatch: BigInt64Array | number[];
  /** (element cells, 3): each one's knot span per direction. */
  cellSpan: BigInt64Array | number[];
  /** The boundary patch of each boundary cell. */
  boundaryCellPatch: BigInt64Array | number[];
}

/** One Exodus assembly: a named group of blocks, sets or other assemblies. */
export interface ExodusAssembly {
  name: string;
  id: number;
  /** What the members are: 1 element blocks, 2 node sets, 3 side sets, 16 assemblies. */
  type: number;
  /** The members' names (region names, or an assembly's). */
  members: string[];
}

/** Exodus's side channel: info and QA records, assemblies. */
export interface ExodusInfo {
  format: 'exodus';
  infoRecords: string[];
  /** One `[code name, version, date, time]` per producing code. */
  qaRecords: string[][];
  assemblies: ExodusAssembly[];
}

/**
 * One `Begin Properties <id>` block: an id plus its entries, in file order.
 * Carried on the {@link Mesh} object itself (like {@link Region}), keyed by
 * id rather than entity index, so operations that renumber cells/points
 * cannot invalidate them. Shape-preserving operations (`clean`, `smooth`,
 * `transform`, `attachQuality`, the `data*` ops) carry them through;
 * restructuring and multi-input ones (`merge`, `cropBbox`/`cropPlane`/
 * `cropPredicate`, `split`, `partition`, `diff`) do not.
 */
export interface PropertySet {
  id: number;
  values: PropertyValue[];
}

/**
 * One `KEY value` entry of a properties block. Exactly one of `values` and
 * `text` carries the value: a plain number is a one-element `values`; an
 * inline `Begin Table` is an `(n, k)` `values` (flat, row-major -- `k` given
 * by `components` when `k > 1`) with `isTable` set and `key` holding the
 * table header's arguments verbatim; anything else (a constitutive-law name,
 * a bracketed vector/matrix) is kept verbatim in `text`, which is what makes
 * an unrecognized value lossless.
 */
export interface PropertyValue {
  key: string;
  values: Float64Array;
  /** Per-entity width of `values` when `isTable` and `k > 1`. Absent means 1. */
  components?: number;
  /** The value verbatim, when it is not numeric (`values` is then empty). */
  text: string;
  isTable: boolean;
}

/**
 * A named group of mesh entities: a gmsh physical group, an Abaqus
 * `*NSET`/`*ELSET`/`*SURFACE`, an Exodus block or set, a MED family, a Kratos
 * SubModelPart. Regions travel on the {@link Mesh} object itself rather than
 * through a function of their own, so `readMesh` / `writeMesh` / `convert`
 * carry them with no extra call. See doc/regions.md.
 */
export interface Region {
  name: string;
  /**
   * What `entries` indexes:
   *  - `"point"` — point indices, one value per entry.
   *  - `"cell"`  — **global** cell indices, block-major (block 0's cells first,
   *    then block 1's, ...), one value per entry.
   *  - `"side"`  — `(global cell index, local facet index)` pairs, so `entries`
   *    holds two values per entry. Facets are numbered as meshio++ numbers the
   *    faces of a 3-D cell and the edges of a 2-D one.
   */
  kind: 'point' | 'cell' | 'side';
  /** Topological dimension the group was declared for, or -1 if unspecified. */
  dim: number;
  /** Format-native integer id (gmsh physical tag, MED family id), or -1. */
  tag: number;
  /** Flat entries, ascending and de-duplicated. */
  entries: Int32Array;
}

/**
 * One region's shape, without its entries -- the `readMetadata` counterpart of
 * {@link Region}. Cheap to enumerate (build a SubModelPart tree, say) without
 * the cost of loading every entry.
 */
export interface RegionSummary {
  name: string;
  kind: 'point' | 'cell' | 'side';
  /** Topological dimension the group was declared for, or -1 if unspecified. */
  dim: number;
  /** Format-native integer id (gmsh physical tag, MED family id), or -1. */
  tag: number;
  /** Number of grouped entities (not the entries themselves). */
  numEntries: number;
}

/**
 * Parameterized-write options for `writeMesh`/`convert`, all optional --
 * unset/empty reproduces the exact write from before v11.2.0. There is
 * deliberately no gzip level or VTK 4.2/5.1 selector: neither exists as a
 * `WriteOptions` field on the C++ side (gzip level 4 is a fixed registry
 * default; `vtk42`/`vtk51` are separate format keys, not a `vtk` option).
 */
/** A built-in colormap (shared with the SVG and TikZ writers). */
export type ColormapBase = "viridis" | "coolwarm" | "turbo" | "magma" | "inferno" | "plasma" | "grey" | "synthwave";
/** A built-in colormap or its reversed `_r` variant. */
export type ColormapName = ColormapBase | `${ColormapBase}_r`;

/** A colour: `0xRRGGBBAA` as a number (alpha 0 is transparent), or `[r, g, b, a?]` in 0-255. */
export type RenderColor = number | [number, number, number] | [number, number, number, number];

/**
 * Options of the software rasterizer (`render`, `renderText`, `renderPng`); every
 * field is optional and an unknown key is an error. See doc/tui.md.
 */
export interface RenderOptions {
  width?: number;
  height?: number;
  pixelAspect?: number;
  /** 1, 2 or 4 samples per pixel along each axis. */
  supersample?: number;
  azimuth?: number;
  elevation?: number;
  roll?: number;
  /** `"iso"`, `"+x"`, `"-x"`, `"+y"`, `"-y"`, `"+z"` or `"-z"`: the side the camera sits on. */
  view?: string;
  projection?: "orthographic" | "perspective";
  fov?: number;
  zoom?: number;
  pan?: [number, number];
  shading?: "none" | "flat" | "smooth";
  twoSided?: boolean;
  ambient?: number;
  lightDir?: [number, number, number];
  splitAngle?: number;
  edges?: "none" | "all" | "feature";
  featureAngle?: number;
  edgeColor?: RenderColor;
  fillColor?: RenderColor;
  lineColor?: RenderColor;
  background?: RenderColor;
  pointRadius?: number;
  colorBy?: string;
  component?: number;
  cmap?: ColormapName;
  vmin?: number;
  vmax?: number;
  nanColor?: RenderColor;
  colorbar?: boolean;
  axes?: boolean;
  scaleBar?: boolean;
  /** `"mises"`, `"hydrostatic"` or `"principal"` reduction of the `colorBy` tensor array. */
  reduce?: "mises" | "hydrostatic" | "principal";
  /** A `dataCalc` expression to colour by instead of `colorBy`. */
  expr?: string;
  /** Percentiles bounding the automatic range; `null` leaves an end alone. */
  clip?: [number | null, number | null];
  symmetric?: boolean;
  scale?: "linear" | "log" | "symlog";
  scaleThreshold?: number;
  categorical?: boolean;
  colorRegions?: boolean;
  categoryEdges?: boolean;
  isolines?: number;
  isoLevels?: number[];
  isoColor?: RenderColor;
  vectors?: string;
  vectorCount?: number;
  vectorLength?: number;
  vectorColor?: RenderColor;
  warp?: string;
  warpScale?: number;
  warpOutline?: boolean;
  outlineColor?: RenderColor;
  diagnostic?: "none" | "quality" | "inverted" | "degenerate" | "orientation" | "free_edges" | "edge_length";
  qualityMetric?: string;
  /**
   * One or two cut-away planes that clip the geometry away: each is six numbers,
   * a point and then the normal of the side kept (`[0.5, 0, 0, 1, 0, 0]` keeps `x >= 0.5`).
   * The back faces then in view, the inside of the cut, are drawn in `cutawayTint`.
   */
  cutaway?: number[] | number[][];
  cutawayTint?: RenderColor;
  /** A vector point array to follow with streamlines, drawn over the mesh's own cells. */
  streamlines?: string;
  /** About this many seeds (default 40). */
  streamSeeds?: number;
  /** The longest a line grows each way from its seed, in model diagonals (default 0.5). */
  streamLength?: number;
  streamColor?: RenderColor;
}

/** Options of `renderText`: the cell encodings only (the graphics protocols are CLI features). */
export interface RenderTextOptions {
  encoding?: "halfblock" | "quadrant" | "sextant" | "braille" | "ascii";
  colorDepth?: "truecolor" | "256" | "16" | "mono";
  format?: "ansi" | "plain" | "html";
  cols?: number;
  rows?: number;
  cellAspect?: number;
  notes?: boolean;
}

/** A rendered image. */
export interface RenderedFrame {
  width: number;
  height: number;
  /** RGBA, rows top to bottom, straight alpha: `new ImageData(frame.rgba, frame.width, frame.height)`. */
  rgba: Uint8ClampedArray;
  /** The input cell (global, block-major) drawn at each pixel; -1 for none. */
  cellIds: Float64Array;
  /** The mapped `[vmin, vmax]`, or `null` when no field is mapped. */
  range: [number, number] | null;
  /** The colour range, ticks and keys, as text. */
  notes: string[];
}

/** glTF writer parameters. Components are 0-based; omitted selects magnitude. */
export interface GltfWriteOptions {
  colorBy?: string;
  cmap?: ColormapName;
  component?: number;
  vmin?: number;
  vmax?: number;
  splitAngle?: number;
  upAxis?: "auto" | "x" | "y" | "z";
  scale?: number;
  container?: "auto" | "glb" | "gltf";
  normalWeight?: "angle" | "area";
  normals?: boolean;
  fields?: boolean;
  recenter?: boolean;
  byRegion?: boolean;
  unlit?: boolean;
  nanColor?: string;
  /** `meshopt` is the lossless EXT_meshopt_compression; only the full build has it. */
  compression?: "none" | "meshopt";
}

export interface MeshWriteOptions {
  /** ASCII vs binary. Errors for a format with only one variant. */
  encoding?: "ascii" | "binary";
  /** VTK block codec, or `lzf` for PCD binary_compressed (not ASCII). */
  codec?: "none" | "zlib" | "lz4" | "zstd" | "lzf";
  /** `printf`-style float format for ASCII writers that take one (e.g. `".16e"`, the default). */
  floatFormat?: string;
  /** Store a polyhedron face shared by two cells once (`vtu` and `vtkhdf`). */
  shareFaces?: boolean;
}

/**
 * `writeMesh`'s own options: `MeshWriteOptions` plus `info`, a format's
 * side-channel metadata to write (see {@link MeshInfo}) -- wins over a
 * `mesh.info` whose own `format` matches this write's. Given for a format
 * with no side-channel writer (openfoam/mdpa/ansysinp/unv/gmsh/med/mfem/
 * cad_json/exodus are the writable ones) throws naming it.
 */
export interface MeshWriteOptionsWithInfo extends MeshWriteOptions {
  info?: MeshInfo;
}

export interface ConvertOptions extends MeshWriteOptions {
  /** Explicit input format key, or omit to infer from inPath's extension. */
  inFormat?: string;
  /** Explicit output format key, or omit to infer from outPath's extension. */
  outFormat?: string;
}

/** One cell block's shape, as reported by {@link MeshioPlusPlusModule.readMetadata}. */
export interface MeshMetadataCellBlock {
  /** meshio++ cell type name, e.g. `"triangle"`, `"tetra10"`. */
  type: string;
  numCells: number;
  /** 0 for a ragged block, whose rows have no single node count. */
  nodesPerCell: number;
  ragged: boolean;
}

/**
 * A file's shape without its heavy arrays -- the result of `readMetadata`.
 *
 * `bboxMin`/`bboxMax` are **omitted** rather than null when no bounding box was
 * computed, so "not computed" cannot be misread as a box at the origin.
 */
export interface MeshMetadata {
  numPoints: number;
  pointDim: number;
  /** Total across every block. */
  numCells: number;
  cellBlocks: MeshMetadataCellBlock[];
  pointDataNames: string[];
  cellDataNames: string[];
  fieldDataNames: string[];
  /** The format that was actually used, whether given or inferred/sniffed. */
  format: string;
  /**
   * True when the format has no header-only path and the file had to be read
   * whole. The summary is still correct, just not cheap.
   */
  fellBackToFullRead: boolean;
  /**
   * The file's recorded time-series values, empty for a format with no time
   * concept. This is the count `readMeshSelective`'s `timeStep` may name, so it
   * is what makes a step request checkable before issuing it.
   */
  timeValues: number[];
  /**
   * The file's named regions, without their entries. Always present -- empty
   * on a native metadata path (VTU/VTP/XDMF/Gmsh 4.1 today), since none of
   * those formats currently map regions at all, so this is never a wrong
   * answer, only cheap where a full read already happened anyway (every
   * fallback path, and Exodus, which always falls back).
   */
  regions: RegionSummary[];
  bboxMin?: number[];
  bboxMax?: number[];
}

/**
 * One operation in a {@link MeshioPlusPlusModule.convertSurfaceOps} pipeline.
 *
 * Parameters are optional and fall back to the same defaults the Python API
 * uses; only `op` is required.
 */
export type OpSpec =
  | { op: 'quality' }
  | {
      op: 'clean';
      weld?: boolean;
      atol?: number;
      removeOrphans?: boolean;
      dropDegenerate?: boolean;
      dropDuplicateCells?: boolean;
    }
  | {
      op: 'smooth';
      method?: SmoothMethod;
      iterations?: number;
      /** Negative means "this method's own default" (0.5 Laplacian, 0.33 Taubin). */
      lambda?: number;
      mu?: number;
      fixBoundary?: boolean;
    }
  | {
      op: 'refine';
      levels?: number;
      /** Global (block-major) indices of the cells to refine. */
      cells?: number[];
      /** Name of a cell or point region to refine. */
      region?: string;
      /**
       * Scalar `cell_data` array to threshold, with `compare` and `value`. The
       * comparison is spelled `compare` rather than `op` because `op` is this
       * union's own discriminant.
       */
      array?: string;
      compare?: RefineCompare;
      value?: number;
      closure?: RefineClosure;
      recordLevels?: boolean;
      /**
       * Attach `refine:cell_id`/`refine:parent_id` -- the persistent
       * parent/child hierarchy a multigrid caller resolves across the
       * sequence of meshes it keeps. Also forces `refine:entity` to be
       * attached even when the closure leaves no hanging node.
       */
      recordHierarchy?: boolean;
    }
  | {
      /**
       * QEM surface decimation. With no criterion given the pipeline chip
       * defaults to `ratio: 0.5`.
       */
      op: 'decimate';
      /** Fraction of the (triangulated) faces to KEEP, in (0, 1]. */
      ratio?: number;
      targetFaces?: number;
      maxError?: number;
      placement?: DecimatePlacement;
      preserveBoundary?: boolean;
      preserveFeatures?: boolean;
      featureAngle?: number;
    }
  | {
      /** Attaches the assignment as `partition:part` cell data. */
      op: 'partition';
      nparts?: number;
      method?: PartitionMethod;
    }
  | {
      /**
       * The planar cross-section through the mesh (slice), in **world**
       * coordinates: the volume is replaced by the surface where the plane
       * intersects it, one dimension lower — a genuine, flat, correctly-coloured
       * section. `mode` is accepted for backward compatibility but ignored (a
       * cross-section has no "keep side").
       */
      op: 'section';
      point: number[];
      normal: number[];
      mode?: CropMode;
    }
  | {
      /**
       * The level set of a scalar `point_data` field (isosurface) — section's
       * data-driven sibling, and like it a surface one dimension lower.
       * `component` is negative for the row magnitude.
       */
      op: 'isosurface';
      array: string;
      isovalue: number;
      component?: number;
    }
  | {
      /**
       * The gradient, divergence or curl of a `point_data` field. A pure data
       * step: geometry is untouched and one new array is attached.
       */
      op: 'gradient';
      array: string;
      operator?: GradientOperator;
      method?: GradientMethod;
      location?: 'point' | 'cell';
      output?: string;
      component?: number;
    }
  | {
      /**
       * The Hessian (second derivative) of a scalar `point_data` field --
       * `gradient`'s companion one order further, for curvature-based
       * adaptive refinement. A pure data step: geometry is untouched and
       * one new (n,9) array is attached.
       */
      op: 'hessian';
      array: string;
      method?: GradientMethod;
      location?: 'point' | 'cell';
      output?: string;
    }
  | {
      /**
       * The ZZ recovery-based error indicator of a `point_data` field, plus
       * optional marking. A pure data step: geometry is untouched and the
       * indicator (and, when `marking` is not `"none"`, the marking) array
       * is attached.
       */
      op: 'estimateError';
      array: string;
      method?: ErrorMethod;
      marking?: ErrorMarking;
      markingValue?: number;
      output?: string;
      marked?: string;
    }
  | {
      /**
       * A regular grid around the mesh. One of the two steps that replace their
       * input's geometry rather than transforming it: what comes out is a
       * lattice, not the mesh that went in. Give exactly one of `resolution` and
       * `cellSize`.
       */
      op: 'voxelize';
      resolution?: number[];
      cellSize?: number;
      bounds?: number[];
      padding?: number;
      paddingRelative?: number;
      fill?: VoxelFill;
      attachOccupancy?: boolean;
      maxCells?: number;
      sign?: SdfSign;
      plane?: PlanarPlane;
    }
  | {
      /**
       * An octree (quadtree for a planar `line` skin) around the mesh: leaves
       * are fine only where the skin is. Like `voxelize` it replaces the
       * geometry; the result carries `octree:level`/`octree:cut` cell data and
       * `octree:hanging` point data.
       */
      op: 'octree';
      rootCells?: number[];
      minLevel?: number;
      maxLevel?: number;
      bounds?: number[];
      padding?: number;
      paddingRelative?: number;
      dimension?: number;
      sampleDistance?: number;
      balance?: OctreeBalance;
      fill?: VoxelFill;
      attachDistance?: boolean;
      evenOdd?: boolean;
      maxCells?: number;
      sign?: SdfSign;
      transition?: OctreeTransition;
      snap?: boolean;
      surfaceLevel?: number;
      curvatureThreshold?: number;
      featureAngle?: number;
      sizeArray?: string;
      plane?: PlanarPlane;
    }
  | ({
      /**
       * A volume mesh of the skin's inside on a balanced octree (the core
       * `OctreeMesh` step). Like `voxelize` it replaces the geometry; the
       * step report carries `numLeaves`, `numCells`, `numInside`,
       * `numSurrogateFaces`, `numHanging`, `numInverted`, `minDihedral` and
       * `minScaledJacobian`. See {@link MeshioPlusPlusModule.octreeMesh}.
       */
      op: 'octreeMesh';
    } & OctreeMeshOptions)
  | {
      /**
       * A signed distance field: a grid over the mesh's surface, filled. Like
       * `voxelize` it replaces the geometry — what comes out is the grid,
       * carrying `sdf:distance`. `structure: 'octree'` refines only near the
       * surface and sizes itself from `rootResolution`/`maxDepth`, so passing
       * `resolution` or `cellSize` with it is an error; its output is
       * 1-irregular (it has hanging nodes).
       */
      op: 'computeSdf';
      structure?: SdfStructure;
      resolution?: number[];
      cellSize?: number;
      bounds?: number[];
      padding?: number;
      paddingRelative?: number;
      rootResolution?: number;
      maxDepth?: number;
      bandCells?: number;
      recordLevels?: boolean;
      maxCells?: number;
      sign?: SdfSign;
      location?: SdfLocation;
      band?: number;
    }
  | {
      /**
       * Fit primitives to the segment patches, or (with `seeds`, x, y, z
       * triples) one feature grown from the facets nearest the seeds, written
       * as patch 0 and the cell region `fit:feature` (the `FitPrimitives`
       * pipeline step; roadmap 7.1.1).
       */
      op: 'fitPrimitives';
      patchData?: string;
      tolerance?: number;
      relative?: boolean;
      minInlierFraction?: number;
      types?: string[];
      maxIterations?: number;
      region?: string;
      seeds?: number[];
      featureAngle?: number;
      rimAngle?: number;
      outputRegion?: string;
      usedPoints?: string;
      criterion?: string;
    }
  | {
      /**
       * Elements, dimensions and GD&T tolerances by a JSON spec (the text, or
       * a path); the mesh gains its element table (the `Measure` step;
       * roadmap 7.2).
       */
      op: 'measure';
      spec: string;
      require?: boolean;
    }
  | {
      /**
       * The signed distance of every point from a reference: a `reference`
       * file (its fitted `patch`, or its surface), or a measured `element` of
       * the reference's table or the mesh's own; writes `deviation:distance`
       * (the `Deviation` step; roadmap 7.4).
       */
      op: 'deviation';
      reference?: string;
      patch?: number;
      element?: string;
      tolerance?: number;
      minShare?: number;
      require?: boolean;
      bins?: number;
      maxNormalAngle?: number;
      referenceRegion?: string;
      register?: boolean;
    }
  | {
      /** Wall thickness per cell, `thickness:distance` (the `Thickness` step; roadmap 7.5). */
      op: 'thickness';
      method?: 'ray' | 'sphere' | 'cone';
      direction?: 'auto' | 'inward' | 'outward';
      maxDistance?: number;
      min?: number;
      region?: string;
      coneAngle?: number;
      coneRays?: number;
      twoSided?: boolean;
      maxNormalDeviation?: number;
    };

/** Per-operation counters and caveats from a pipeline run. */
export interface OpReport {
  steps: ({ op: OpSpec['op'] } & Record<string, number | string>)[];
  warnings: string[];
}

/** One named point- or cell-data array of a {@link SurfaceBuffers}. */
export interface SurfaceArray {
  name: string;
  /**
   * `components` values per point or cell, in the array's own dtype, except
   * that a 64-bit integer array arrives as `Int32Array`/`Uint32Array` when
   * every value fits and as `Float64Array` when one does not: never a
   * `BigInt64Array`, which vtk.js cannot hold.
   */
  values: Exclude<DataArray, BigInt64Array | BigUint64Array>;
  /** Values per tuple: a vector has 3, a 3x3 tensor 9, a scalar 1. */
  components: number;
}

/**
 * A renderable surface as the arrays a vtk.js `vtkPolyData` is built from,
 * numbered exactly as the VTP file of the same surface would be.
 */
export interface SurfaceBuffers {
  /** x, y, z per point (2-D meshes padded with z = 0). */
  points: Float32Array | Float64Array;
  /** VTK legacy cell layout, `[n, id0, …, idn-1, n, …]`, per PolyData section. */
  verts: Uint32Array;
  lines: Uint32Array;
  polys: Uint32Array;
  /** Sorted by name. */
  pointData: SurfaceArray[];
  /** Sorted by name; values in Verts, then Lines, then Polys order. */
  cellData: SurfaceArray[];
}

/** `gradient`'s differential operator. See doc/gradient.md. */
export type GradientOperator =
  | 'gradient'
  | 'divergence'
  | 'curl'
  | 'vorticity_magnitude'
  | 'q_criterion'
  | 'lambda2'
  | 'strain_rate'
  | 'green_lagrange'
  | 'helicity';

/** Which cells `voxelize` keeps. See doc/voxelize.md. */
export type VoxelFill = 'all' | 'surface' | 'inside';

/** How strictly `octree` keeps neighbouring leaves the same size. See doc/octree.md. */
export type OctreeBalance = 'none' | 'face' | 'full';

/** What `octree` emits where a fine leaf meets a coarse one. See doc/octree.md. */
export type OctreeTransition = 'hanging' | 'polyhedra' | 'templates';

/** What `octreeMesh` produces. See doc/octree_mesh.md. */
export type OctreeMeshOutput = 'tet' | 'castellated' | 'hex';

/** How a tetrahedral `octreeMesh` output conforms to the skin. */
export type OctreeMeshConformity = 'stuffing' | 'cleaving';

/** How `octreeMesh`'s size field may vary along the skin. */
export type OctreeMeshSkinGrading = 'graded' | 'uniform';

/** How a hexahedral `octreeMesh` output grades: one grid at the skin's size, or the octree's own grading through dual transition schemes. */
export type OctreeMeshHexGrading = 'uniform' | 'graded';

/** The octree balance of a graded hexahedral `octreeMesh` output. */
export type OctreeMeshHexBalance = 'strong' | 'weak';

/** Which leaves a castellated `octreeMesh` output keeps. */
export type OctreeMeshFill = 'inside' | 'all' | 'cover';

/** The plane of a 2-D skin. */
export type PlanarPlane = 'auto' | 'xy' | 'xz' | 'yz';

/** How a signed distance decides which side of the surface a point is on. */
export type SdfSign = 'unsigned' | 'pseudonormal' | 'winding-number';

/** Where a distance is evaluated on a mesh. */
export type SdfLocation = 'corner' | 'center';

/** What to do about a surface that is not watertight. */
export type SdfWatertightCheck = 'off' | 'warn' | 'error';

/** `gradient`'s reconstruction method. See doc/gradient.md. */
export type GradientMethod = 'green-gauss' | 'least-squares';

/**
 * `estimateError`'s recovery: `"zz"` averages the cells' gradients, `"spr"` fits a
 * quadratic to the field over each point's patch of cells.
 */
export type ErrorMethod = 'zz' | 'spr';

/** `estimateError`'s marking policy. See doc/error.md. */
export type ErrorMarking = 'none' | 'absolute' | 'fraction' | 'dorfler';

/** `remesh`'s clustering objective. See doc/remesh.md. */
export type RemeshMetric = 'isotropic' | 'quadric' | 'anisotropic';

/** One data array's location: `point_data`, `cell_data`, or `field_data`. */
export type DataLocation = 'point' | 'cell' | 'field';

/** `data_condition`'s transform. See doc/data_condition.md. */
export type ConditionMode = 'clamp' | 'normalize' | 'standardize';

/** `data_condition`'s scope: independent components, or by row magnitude. */
export type ConditionScope = 'component' | 'magnitude';

/** Weighting for `dataCellToPoint`. See doc/data_average.md. */
export type CellPointWeight = 'uniform' | 'measure';

/** What reaches the output for non-finite (NaN/inf) values. They are always
 *  excluded from reductions regardless of this setting. */
export type NanPolicy = 'ignore' | 'replace' | 'fail';

/** `tensorInvariants`' selectable outputs. See doc/tensor_invariants.md. */
export type TensorInvariantOutput =
  | 'mises'
  | 'principal'
  | 'hydrostatic'
  | 'deviatoric'
  | 'trace'
  | 'determinant'
  | 'invariants'
  | 'inverse'
  | 'eigenvectors';

/** Cell-keeping rule for the crop operations: every node inside, or any. */
export type CropMode = 'all' | 'any';

/** Comparison for `cropPredicate` — the same vocabulary `refine`'s selector uses. */
export type CropCompare = '<' | '<=' | '>' | '>=' | '==' | '!=';

/** What `computeSdf` generates to carry the field. */
export type SdfStructure = 'voxel' | 'octree';

/** Partitioning criterion for `split`. */
export type SplitBy = 'type' | 'component' | 'region' | 'tag';

/** Node-renumbering method for `reorder`. */
export type ReorderMethod = 'rcm' | 'morton' | 'hilbert';

/** How `merge` reconciles data arrays that are not present in every input. */
export type MergeDataPolicy = 'intersection' | 'fill';

/** Element-representation conversion performed by `convertCells`. */
export type ConvertCellsMode = 'linearize' | 'simplexify' | 'elevate';

/** Smoothing operator applied by `smooth`. `'taubin'` is shrink-free.
 *  `'odt'` (optimal-Delaunay-triangulation smoothing) is tet-only and
 *  moves each free interior vertex toward the volume-weighted average of
 *  its incident tets' circumcenters. See doc/smooth.md. */
export type SmoothMethod = 'laplacian' | 'taubin' | 'odt';

/**
 * How `refine` resolves the hanging nodes a partial refinement leaves behind.
 * `'redgreen'` promotes an affected cell's split-edge mask to the smallest
 * admissible superset, keeping the extra refinement local. `'propagate'`
 * promotes it straight to a full split: always conforming and defined for every
 * cell type, but it converges to uniform refinement of the whole edge-connected
 * component.
 */
export type RefineClosure = 'redgreen' | 'green' | 'propagate' | 'red' | 'balanced' | '2:1';

/** The comparison a `refine` predicate selector applies. */
export type RefineCompare = '<' | '<=' | '>' | '>=' | '==' | '!=';

/**
 * Which cells `refine` should split. At most ONE of `cells`, `region` and
 * `array` may be given; with none, every cell is refined.
 */
export interface RefineOptions {
  /** Global (block-major) indices of the cells to refine. */
  cells?: number[];
  /**
   * Name of a region to refine. A cell region selects its own cells, a point
   * region every cell with any node in it; a side region is an error.
   */
  region?: string;
  /** Name of a scalar `cell_data` array to threshold. */
  array?: string;
  /** The predicate's comparison (default `'<'`). */
  compare?: RefineCompare;
  /** The predicate's right-hand side. A non-finite cell value never matches. */
  value?: number;
  /** How to resolve hanging nodes (default `'redgreen'`). */
  closure?: RefineClosure;
  /** Attach the `refine:level` `cell_data` array. */
  recordLevels?: boolean;
  /**
   * Attach the `refine:cell_id`/`refine:parent_id` `cell_data` arrays -- the
   * persistent parent/child hierarchy a multigrid caller resolves across the
   * sequence of meshes it keeps ("a link between two meshes, not a tree
   * inside one"): an unsplit cell keeps its id and is its own parent; a
   * split cell's children each get a fresh id and carry the parent's id. An
   * input already carrying `refine:cell_id` is updated whatever this says.
   * Also forces `refine:entity` to be attached even when the closure leaves
   * no hanging node, since it already records the coarse corners each new
   * fine node is the mean of -- the multigrid prolongation weights, which
   * `'redgreen'`/`'propagate'` would otherwise never expose.
   */
  recordHierarchy?: boolean;
}

/** Where `decimate` places the surviving vertex of a collapsed edge. */
export type DecimatePlacement = 'optimal' | 'midpoint' | 'endpoint';

/** How `interpolate` draws a target sample's value from the source.
 *  `'barycentric'` simplexifies the source first (simplex-linear on quad/hex
 *  sources; triangles evaluated in the xy-plane) and is exact on a linear
 *  field; `'nearest'` copies the nearest source point's value bit-for-bit. */
export type InterpolateMethod = 'nearest' | 'barycentric';

/** What `interpolate` does when a transferred name already exists on the
 *  target: throw, replace, or write to `name + '_interp'`. */
export type InterpolateOnConflict = 'error' | 'overwrite' | 'suffix';

/** What `conservativeInterpolate` does when a transferred name already
 *  exists on the target: throw, replace, or write to `name + '_interp'`. */
export type ConservativeInterpolateOnConflict = 'error' | 'overwrite' | 'suffix';

/** Partitioning backend: SFC is always available; KaHIP is linked only in
 *  the full artifact, so `'kahip'` throws there outside it and `'auto'`
 *  resolves to SFC. */
export type PartitionMethod = 'sfc' | 'kahip' | 'auto' | 'metis' | 'scotch' | (string & {});

/** KaHIP preconfiguration (ignored by the SFC method). */
export type PartitionMode = 'fast' | 'eco' | 'strong';

/** Read-only per-array summary returned by `dataInfo`. See doc/data_info.md. */
export interface DataArrayInfo {
  location: 'point_data' | 'cell_data' | 'field_data';
  name: string;
  /** numpy-style dtype string, e.g. "f8", "i4". */
  dtype: string;
  shape: number[];
  /** cell_data: number of cell blocks; 1 otherwise. */
  numBlocks: number;
  numEntries: number;
  numComponents: number;
  numValues: number;
  /** Over finite values only; NaN when there are none. */
  min: number;
  max: number;
  mean: number;
  minPerComponent: number[];
  maxPerComponent: number[];
  meanPerComponent: number[];
  numNan: number;
  numInf: number;
  numFinite: number;
  /** cell_data whose blocks disagree in component count. */
  inconsistentBlocks: boolean;
}

/** Cell-measure-weighted reduction of one array over one set of cells (the
 *  whole mesh, or one named Cell region) -- see `dataIntegrate`. */
export interface FieldIntegralRegion {
  /** The region's name; absent on the whole-mesh `domain` entry. */
  name?: string;
  /** Cells with a computable measure. */
  numCells: number;
  /** Cells excluded: unmeasurable geometry (ragged, unsupported type, or
   *  degenerate). */
  numSkipped: number;
  /** `sum(value * |measure|)` over cells finite in component k. */
  totalPerComponent: number[];
  /** `totalPerComponent[k] / domainMeasurePerComponent[k]`, or NaN when that
   *  denominator is zero. */
  meanPerComponent: number[];
  /** `sum(|measure|)` over cells finite in component k. */
  domainMeasurePerComponent: number[];
  /** Measurable cells excluded from component k because its value was
   *  non-finite there. */
  numNanPerComponent: number[];
}

/** One array's field integral, returned by `dataIntegrate` --
 *  `gradient`'s integration counterpart. See doc/field_integration.md. */
export interface FieldIntegralArray {
  name: string;
  numComponents: number;
  /** The whole-mesh reduction. */
  domain: FieldIntegralRegion;
  /** One independent entry per named Cell region present on the mesh -- a
   *  cell in two regions contributes fully to both, one in none contributes
   *  to neither. */
  regions: FieldIntegralRegion[];
}

/** Heavy-data layout of a transient XDMF series. */
export type XdmfDataFormat = 'HDF' | 'XML' | 'Binary';

/**
 * A transient (time-series) XDMF writer: one static grid, then one `<Grid>`
 * per time step inside a temporal collection. Created by
 * {@link MeshioPlusPlusModule.createXdmfTimeSeriesWriter}.
 *
 * ## Why this one is a handle and not a function
 *
 * Every other binding in this package is a **stateless function** over a plain
 * mesh object: hand it values, get values back. A series cannot be that,
 * because its whole point is that the mesh is written **once** and each solve
 * appends a cheap step -- and because the `.xdmf` light data can only be
 * written when the collection is complete, since the collection element has to
 * enclose every step. So the object has to survive between calls.
 *
 * The raw embind surface for it is an **opaque integer handle plus free
 * functions** (`xdmfSeriesCreate`/`...WritePointsCells`/`...WriteData`/
 * `...Finalize`/`...NumSteps`/`...Finalized`/`...Free`), deliberately **not**
 * an embind `class_`, and this object is the wrapper's ergonomic face of it.
 * The reasons, in order of weight:
 *
 * 1. `@meshioplusplus/wasm` never hands JS a live C++ object -- `NDArray`,
 *    `CellBlock` and `Mesh` are all internal, and JS only ever sees plain
 *    objects of typed arrays. An embind `class_` instance would be the one
 *    exception, and would come with an Emscripten-specific `.delete()` that
 *    has no counterpart anywhere else in this API.
 * 2. Free functions all go through the same C++ error wrapper, so a
 *    `WriteError` arrives as a readable JS `Error`; a bound *member* function
 *    surfaces as a bare, message-less `WebAssembly.Exception`.
 * 3. It matches the C API (`mio_xdmf_series*`), so the two flat bindings
 *    describe the same object the same way.
 *
 * The handle is an index into a module-local table, not a raw pointer: a
 * stale or forged handle throws an `Error` instead of corrupting linear
 * memory.
 *
 * ## Getting the files out of MEMFS
 *
 * Nothing is on the virtual filesystem until `finalize()`/`close()` runs, and
 * **`'HDF'` produces TWO files**: the `.xdmf` at the path you gave, plus its
 * sibling heavy-data file `<path minus extension>.h5`. Copy both out, and read
 * them back together -- an `.xdmf` without its `.h5` is unreadable.
 *
 * ```js
 * const w = m.createXdmfTimeSeriesWriter('/series.xdmf');  // 'HDF' by default
 * w.writePointsCells(mesh);
 * for (let k = 0; k < 3; ++k) w.writeData(k * 0.5, stepMesh(k));
 * w.close();                                    // the .xdmf appears here
 * const xdmf = m.FS.readFile('/series.xdmf');   // Uint8Array
 * const h5   = m.FS.readFile('/series.h5');     // the companion -- do not skip
 * ```
 *
 * `'XML'` writes one self-contained file and needs no companion; `'Binary'`
 * writes the `.xdmf` plus one `<path minus extension><n>.bin` per array.
 */
/** Fixed Exodus geometry, sets and attributes; step fields have a stable schema.
 * Available in netCDF-enabled builds, including the shipped WASM artifacts. */
export interface ExodusTimeSeriesWriter {
  writePointsCells(mesh: Mesh): void;
  writeData(time: number, mesh: Mesh): void;
  flush(): void;
  finalize(): void;
  numSteps(): number;
  finalized(): boolean;
  close(): void;
}

export interface XdmfTimeSeriesWriter {
  /**
    * Write the static grid -- points, cell blocks and fixed regions shared by every step.
   * Only geometry and connectivity are used; any data on `mesh` is ignored,
   * because in a series data belongs to a step. Call exactly once, before the
   * first `writeData`.
   * @throws {Error} if called twice, on points of dimension > 3, or on a cell
   *   type with no XDMF spelling.
   */
  writePointsCells(mesh: Mesh): void;

  /**
   * Append one time step's `point_data` and `cell_data`. The mesh's geometry
   * is ignored, so a solver can pass the same object it updates in place --
   * but its cell-block structure must match the one given to
   * `writePointsCells`, since cell data is concatenated across blocks.
   * @param time emitted as the step's `<Time Value=...>`.
   * @throws {Error} if `writePointsCells` has not run, or after `finalize()`.
   */
  writeData(time: number, mesh: Mesh): void;

  /**
   * Append one step from raw arrays instead of a mesh -- the granularity a
   * solver has once `writePointsCells` has fixed the geometry. Arrays are
   * emitted in key order; `components` gives the per-entity width of any array
   * that is not a scalar, since a flat typed array carries no shape. A
   * `BigInt64Array`/`BigUint64Array` value (e.g. taken from a mesh's
   * `cell_data` unchanged) is widened to `number`s internally -- the XDMF
   * data path is double-precision regardless of the source dtype.
   * @throws {Error} if an array's length does not match the static grid.
   */
  writeDataArrays(
    time: number,
    pointData: Record<string, DataArray | number[]>,
    cellData?: Record<string, DataArray | number[]>,
    components?: Record<string, number>
  ): void;

  /**
   * Write the `.xdmf` as it currently stands, without finalizing, so a run that
   * is killed or still going leaves a readable file covering every flushed
   * step. Safe to call repeatedly; a no-op once finalized.
   * @throws {Error} if the `.xdmf` cannot be written.
   */
  flush(): void;

  /**
   * Write the `.xdmf` light data and close the heavy-data container. This is
   * when the files appear in MEMFS. Idempotent.
   * @throws {Error} if the `.xdmf` cannot be written.
   */
  finalize(): void;

  /** How many steps have been written so far. */
  numSteps(): number;

  /** Whether `finalize()` has already run. */
  finalized(): boolean;

  /**
   * Finalize (if not already) and release the handle. Safe to call twice and
   * safe to call from a `finally` block. After this the writer is unusable and
   * every other method throws.
   */
  close(): void;
}

/** One entry of a sequence plan: one step of one file. See {@link MeshioPlusPlusModule.sequenceEntries} and {@link SequenceReader}. */
export interface SequenceEntry {
  path: string;
  step: number;
  time: number;
  timeSource: 'explicit' | 'file' | 'filename' | 'index';
}

/**
 * A stateful sequence reader, opened by {@link MeshioPlusPlusModule.openSequence}.
 * Plans the sequence once (no heavy data read) and reads one step's mesh at a
 * time -- at most one mesh alive, whatever the step count. See
 * `doc/sequences.md`.
 */
export interface SequenceReader {
  /** How many entries this sequence has. */
  count: number;
  path(i: number): string;
  step(i: number): number;
  time(i: number): number;
  timeSource(i: number): 'explicit' | 'file' | 'filename' | 'index';
  entry(i: number): SequenceEntry;
  entries(): SequenceEntry[];
  /**
   * Read entry `i`'s mesh. `pointsOnly`/`arrays`/`lenient` are `readMeshSelective`'s.
   * @throws {Error} if `i` is out of `[0, count)`.
   */
  read(
    i: number,
    options?: { pointsOnly?: boolean; arrays?: string[] | null; lenient?: boolean },
  ): Mesh;
  /** Release the handle. Safe to call twice; after this every other method throws. */
  close(): void;
}

/**
 * The instantiated module returned by `loadMeshioPlusPlus()`. `FS` is
 * Emscripten's virtual filesystem (MEMFS by default) -- write the bytes of a
 * mesh file there before calling `readMesh`, and read them back out after
 * `writeMesh`/`convert`. See https://emscripten.org/docs/api_reference/Filesystem-API.html
 */
/** One set of cells' mass properties (the whole selection, or a cell region). */
export interface MassPropertiesEntry {
  /** The region's name; empty for the total. */
  name: string;
  numCells: number;
  /** Volume, or area for a shell. */
  measure: number;
  mass: number;
  /** Centre of mass. */
  centre: Float64Array;
  /** `xx yy zz xy yz zx`, about the chosen point. */
  inertia: Float64Array;
  /** Ascending. */
  principalMoments: Float64Array;
  /** A row-major 3x3; column k is the axis of moment k. */
  principalAxes: Float64Array;
  gyrationRadii: Float64Array;
}

export interface MeshioPlusPlusModule {
  FS: {
    writeFile(path: string, data: string | ArrayBufferView, opts?: object): void;
    readFile(path: string, opts?: { encoding?: 'binary' | 'utf8' }): Uint8Array | string;
    unlink(path: string): void;
    mkdir(path: string): void;
    [key: string]: unknown;
  };

  /**
   * Read a mesh file from the virtual filesystem.
   * @param path virtual FS path.
   * @param format explicit format key (see doc/wasm.md's table), or omit to
   *   infer from `path`'s extension. `.msh` defaults to gmsh, `.inp` to
   *   abaqus -- pass `format` explicitly to select ansys/freefem/ansysinp.
   * @throws {Error} on an unknown/unsupported format or a malformed file.
   */
  readMesh(path: string, format?: string): Mesh;
  /** MED named meshes require an HDF5-enabled build. Profiles expand with NaN fill. */
  medMeshNames(path: string): string[];
  readMedNamed(path: string, name: string, options?: { timeStep?: number; lenient?: boolean }): Mesh;
  readOpenfoamCloud(path: string, cloud: string, options?: { timeStep?: number; lenient?: boolean }): Mesh;
  writeMedMulti(path: string, meshes: Mesh[], names: string[], options?: { version?: string }): void;

  /**
   * Read only part of a file: geometry alone, or a named subset of data arrays.
   *
   * `arrays` omitted/null reads every array; `arrays: []` reads none. Readers
   * with a native selective path (vtu/vtp/xdmf/gmsh) skip the unwanted arrays
   * outright; the rest are read whole and filtered, so the result is identical
   * either way and only the cost differs.
   *
   * `timeStep` selects a step of a multi-step file: 0 (the default) is the
   * first, preserving the historical behaviour; negative counts from the end.
   * Out of range throws naming the available count rather than clamping.
   * Honoured by formats carrying a time series (currently exodus); see
   * `readMetadata(...).timeValues` for how many there are.
   *
   * `lenient` downgrades "this reader cannot represent construct X" errors to a
   * warning plus a skip -- currently mdpa's `Table`, `Geometries`, `Mesh` and
   * `Constraints` blocks. It is *not* "ignore all errors": a malformed file, a
   * truncated block or a bad node reference still throws, because continuing
   * past those would return a mesh that is quietly wrong.
   *
   * `info: true` attaches the format's side channel as the result's `.info`
   * (see {@link MeshInfo}) for the formats that have one
   * (openfoam/med/mdpa/ansysinp/unv/gmsh/exodus); silently has no effect for
   * any other format, so a caller can always pass it and check `.info`
   * itself. `pointsOnly`/`arrays` reach the read only for the formats whose
   * info-bearing reader takes selective-read options (med/mdpa/gmsh/exodus).
   *
   * `piece` keeps one partition or composite block of a partitioned file
   * (VTKHDF), or one base of a CGNS file: `0` is the first, negative counts from the end. `null` (the
   * default) merges every piece into one mesh with one `cell` region per piece.
   *
   * `dropGhosts: true` removes the ghost cells (halo) of a partitioned `.pvtu`,
   * `.pvtp` or `.pvd` -- every cell with a `vtkGhostType` bit set, and the points
   * only they used. `false` (the default) keeps them. Every other reader ignores it.
   *
   * `cadRead` (STEP and IGES, the full artifact only) sets how the shape is
   * read: the triangulation's `deflection` (a length, at most 0 automatic) and
   * `angularDeflection` (radians, default 0.5), and `heal: true`, which heals
   * the shape before it is extracted (`ShapeFix_Shape`, then sewing at
   * `sewTolerance`, at most 0 automatic; a positive `sewTolerance` sews without
   * `heal`). The heal report is the `heal` member of `JSON.parse` of the B-rep
   * side channel's file-level `extra` (with `info: true`). STEP also takes
   * `geometry`: `'brep'`, `'tessellated'` (the triangles an AP242 file stores,
   * which every artifact reads) or `'auto'`, the default.
   *
   * @throws {Error} on an out-of-range `timeStep` or `piece`.
   */
  readMeshSelective(
    path: string,
    options?: {
      format?: string;
      pointsOnly?: boolean;
      arrays?: string[] | null;
      timeStep?: number;
      lenient?: boolean;
      piece?: number | null;
      dropGhosts?: boolean;
      info?: boolean;
      cadRead?: {
        deflection?: number;
        angularDeflection?: number;
        heal?: boolean;
        sewTolerance?: number;
        geometry?: 'auto' | 'brep' | 'tessellated';
      } | null;
    }
  ): Mesh;

  /**
   * Summarize a mesh file without loading its heavy arrays.
   *
   * `bboxMin`/`bboxMax` are present only when a bounding box was computed --
   * omitted rather than null, so "not computed" cannot read as a box at the
   * origin. `fellBackToFullRead` is true when the format has no header-only
   * path: the summary is still correct, just not cheap.
   */
  readMetadata(path: string, format?: string): MeshMetadata;

  /** Whether `format` has a native selective-read path. */
  readerSupportsOptions(format: string): boolean;

  /**
   * Write a mesh to the virtual filesystem. See {@link MeshWriteOptionsWithInfo.info}
   * for writing a format's side channel.
   * @returns every virtual-FS path this write touched (new or changed),
   *   sorted -- more than one for a multi-file writer (`.xdmf` + its `.h5`
   *   companion, an OpenFOAM `polyMesh` directory's files, ...).
   * @throws {Error} on an unknown/write-unsupported format, an `options`
   *   field the format cannot honour, `info` given for a format with no
   *   side-channel writer, or malformed input (e.g. a points/connectivity
   *   array length not divisible by its declared dim/nodesPerCell).
   */
  writeMesh(
    path: string, mesh: Mesh, format?: string, options?: MeshWriteOptionsWithInfo
  ): string[];
  /** Export a parameterized glTF surface and return every written MEMFS path. */
  writeGltf(path: string, mesh: Mesh, options?: GltfWriteOptions): string[];

  /**
   * Read `inPath` and write it to `outPath` directly (no intermediate JS
   * mesh object). Mirrors the CLI's `convert` subcommand.
   * @returns every virtual-FS path the write touched (new or changed), sorted.
   */
  convert(inPath: string, outPath: string, options?: ConvertOptions): string[];

  /**
   * Like {@link convert}, but writes a *renderable surface*: a mesh with
   * skinnable 3D cells becomes its boundary, anything else passes through, and
   * the result is linearized (a triangle renderer has no concept of a mid-side
   * node, so `triangle6` connectivity drawn verbatim is visible garbage).
   *
   * Prefer this over `readMesh` -> `extractSkin` -> `writeMesh` for anything
   * headed to a renderer. It never materializes a JS {@link Mesh}, so the
   * mesh is not copied across the boundary and back.
   */
  convertSurface(inPath: string, outPath: string, options?: ConvertOptions): void;

  /**
   * Like {@link convertSurface}, but applies a pipeline of mesh operations
   * first — all inside C++.
   *
   * Chaining the individual operation bindings (`smooth`, `clean`, …) would
   * copy the mesh into a JS {@link Mesh} and back on every step; here nothing
   * crosses the boundary until the result is written.
   *
   * An **empty** pipeline is exactly {@link convertSurface}. That is
   * deliberate: one call serves both the plain and the post-operation display,
   * so they cannot drift, and undo becomes a replay of a shortened pipeline
   * rather than a set of inverse operations.
   *
   * Operations run on the **full-dimensional** mesh, before the boundary is
   * extracted — smoothing a solid is not the same as smoothing its skin.
   *
   * @throws {Error} on an unknown operation name or an unreadable file.
   */
  convertSurfaceOps(
    inPath: string,
    outPath: string,
    ops?: OpSpec[],
    options?: ConvertOptions & {
      /**
       * Keep the `surface:parent_cell` provenance array in the output. A
       * picker needs it; a colour-by menu must filter it out.
       */
      keepProvenance?: boolean;
      /**
       * Whether a `.vtp` output is zlib-compressed (the default, `true`).
       * `false` writes it as uncompressed base64 (still binary, never
       * ASCII). Other output formats ignore it. A VTK reader that assumes an
       * 8-byte header for 8-byte types cannot read the result: the file
       * carries a 4-byte header unless an array could pass 4 GiB, and
       * vtk.js, which the browser viewer uses, throws a RangeError on it.
       * Leave this at the default for anything that renders with vtk.js.
       */
      compressVtp?: boolean;
    }
  ): OpReport;

  /**
   * {@link convertSurfaceOps} without the file: the same pipeline and surface,
   * returned as typed arrays ready for a vtk.js `vtkPolyData` instead of being
   * written, base64-encoded and compressed for a VTP reader to undo. The
   * browser viewer renders through this.
   *
   * Cells are numbered as the VTP file of the surface numbers them (Verts,
   * Lines, then Polys, each in block order), so `surface:parent_cell` and a
   * picked cell id mean the same in both.
   *
   * @throws {Error} on an unknown operation name, an unreadable file, or a
   *   surface PolyData cannot hold (a polyhedron block left by an operation).
   */
  surfaceBuffersOps(
    inPath: string,
    ops?: OpSpec[],
    options?: {
      inFormat?: string;
      /** Keep `surface:parent_cell` (the picker needs it). */
      keepProvenance?: boolean;
    }
  ): OpReport & { surface: SurfaceBuffers };

  /**
   * Run a whole settings pipeline: read `Input.Path`, apply `Operations` in
   * order, write `Output.Path` — the `settings.json` engine (see
   * `doc/pipeline.md`), against MEMFS paths.
   *
   * `settings` may be the parsed settings object, the JSON text itself, or a
   * MEMFS path ending in `.json`. The vocabulary is the canonical PascalCase
   * one (`{Op: "ConvertCells", Mode: "simplexify"}`), unlike
   * {@link convertSurfaceOps}' pre-existing camelCase op specs — the two
   * dispatch through the same core engine, differing only in spelling. The
   * returned report's counter keys are PascalCase too.
   * Version 2 adds per-step `Inputs` for Merge/Interpolate/UndoGreen and
   * terminal Split/Partition with `Output.Pattern` (`{key}`/`{part}`).
   * Auxiliary inputs and generated outputs are MEMFS paths. Version 1 and
   * label-only Partition remain unchanged; spatial v2 steps are not a
   * transient sequence schema.
   *
   * Unlike {@link convertSurfaceOps} there is no surface-extraction tail:
   * what the pipeline produces is what is written.
   *
   * @throws {Error} on an unknown op or key (strict — never silently
   * ignored), an unreadable input, or an Output option the format cannot
   * honour.
   */
  runPipeline(settings: object | string): { steps: Array<Record<string, number | string>>; warnings: string[] };

  /**
   * One entry of a {@link MeshioPlusPlus.sequenceEntries} plan.
   */
  // (declared inline below rather than as a named export, matching the rest of
  // this file's plain-object style.)

  /**
   * The ordered plan for a **sequence** — a set of MEMFS files, or the steps
   * inside one multi-step file, treated as one transient dataset.
   *
   * `source` is a glob pattern (**`*` and `?` only** — no `**`, no `[set]`,
   * and the directory part is taken literally) or an array of paths, whose
   * order is yours and is kept unless `options.sort`.
   *
   * Ordering is **natural-numeric**, so `out_9.vtu` precedes `out_10.vtu`; a
   * plain sort gets that backwards. Each entry's `timeSource` reports where
   * its time came from, because "the file said 0.25" and "nothing said
   * anything, so this is position 3" are different facts.
   *
   * Reads no heavy data. See `doc/sequences.md`.
   */
  sequenceEntries(
    source: string | string[],
    options?: {
      format?: string;
      times?: number[];
      timeFrom?: 'auto' | 'file' | 'filename' | 'index';
      sort?: boolean;
    },
  ): SequenceEntry[];

  /**
   * Open a **stateful** sequence reader: plans the sequence once (`source`/
   * `options` exactly as {@link sequenceEntries}), then lets you read one
   * step's mesh at a time via {@link SequenceReader.read} without holding
   * more than one mesh alive -- the lazy-read counterpart to
   * `sequenceEntries` + `readMesh` in a loop.
   */
  openSequence(
    source: string | string[],
    options?: {
      format?: string;
      times?: number[];
      timeFrom?: 'auto' | 'file' | 'filename' | 'index';
      sort?: boolean;
    },
  ): SequenceReader;

  /**
   * **Fan-in**: write every step of `source` into one multi-step file.
   *
   * Streams — at most one mesh is alive at a time, whatever the step count,
   * which is what makes a long dataset viable in a browser tab. A format that
   * cannot hold a series throws naming itself and pointing at `{step}`, never
   * a silent truncation to the first step (XDMF is the one that can today).
   *
   * @returns the number of steps written.
   */
  /**
   * Resample `source` onto new times and write it to `outPath`: one file per
   * target time when it carries `{step}`/`{index}`, else one series file.
   * `resample` is the settings document's `Resample` object. At most two
   * source meshes are alive at once. See doc/sequences.md.
   *
   * @returns the number of target times written.
   */
  resampleSequence(
    source: string | string[],
    outPath: string,
    resample: ResampleOptions,
    outFormat?: string,
    options?: {
      format?: string;
      times?: number[];
      timeFrom?: 'auto' | 'file' | 'filename' | 'index';
      sort?: boolean;
    },
  ): number;

  /**
   * `a` with every floating-point data array replaced by `(1 - w) a + w b`
   * (integer data from the nearer step); both steps must share a topology.
   * `blendPoints` blends the coordinates too.
   */
  blendSteps(a: Mesh, b: Mesh, w: number, blendPoints?: boolean): Mesh;

  sequenceToTimeseries(
    source: string | string[],
    outPath: string,
    outFormat?: string,
    options?: {
      format?: string;
      times?: number[];
      timeFrom?: 'auto' | 'file' | 'filename' | 'index';
      sort?: boolean;
    },
  ): number;

  /**
   * **Fan-out**: write each step of the multi-step file `inPath` to
   * `outPattern`, which must contain `{step}` or `{index}`. Streams likewise.
   *
   * `{index}` is the plain index; `{step}` is zero-padded to at least four
   * digits, so a 12-step run writes `out_0000 … out_0011`.
   *
   * @returns the MEMFS paths written, so they can be read straight back with
   *   `Module.FS.readFile`.
   */
  timeseriesToSequence(
    inPath: string,
    outPattern: string,
    inFormat?: string,
    outFormat?: string,
  ): string[];

  /** The shared cell-type -> node-count table (e.g. `{triangle: 3, tetra: 4, ...}`). */
  numNodesPerCell(): Record<string, number>;

  /** The shared cell-type -> topological-dimension table (0-3). */
  topologicalDimension(): Record<string, number>;

  /** The mesh backend this build was compiled with ("meshio"/"native"/"kratos"). */
  meshBackend(): string;

  /**
   * The parallel backend this artifact was compiled with: "seq" for the
   * sequential `meshioplusplus_wasm`, "openmp" for the threaded
   * `meshioplusplus_wasm_mt` -- i.e. which of the two variants loaded.
   */
  parallelBackend(): string;

  /**
   * Whether the optional cgnslib (CGNS MLL) backend is linked in.
   *
   * CGNS works either way; this reports whether ADF-backed containers and the
   * CGNS 3.x `NGON_n` section layout are reachable.
   */
  hasCgnslib(): boolean;

  /**
   * Whether OpenCASCADE is linked in, so `step` and `iges` read and `fitCad`
   * has its OpenCASCADE backend: true in the full artifact (`{full: true}`),
   * false in the lean one (where `fitCad` runs the native backend).
   */
  hasOcct(): boolean;

  /**
   * Whether `tetrahedralize`'s Netgen backend is linked in: true in the full
   * artifact, false in the lean one (the octree backend always is).
   */
  hasNetgen(): boolean;

  /**
   * Whether the MMG backend (`adapt`, `discretizeLevelset`, `meshDomain`,
   * `move`) is linked in: true in the full artifact (`{full: true}`, MMG 5.8
   * linked statically, LGPL-3.0), false in the lean one, where those
   * operations throw by name.
   */
  hasMmg(): boolean;

  /**
   * Whether MMG has ELAS, the linear-elasticity library `move` needs: false
   * in both artifacts (ELAS is GPL-3.0), so `move` throws by name.
   */
  hasMmgElas(): boolean;

  /**
   * Remesh a simplicial mesh with MMG to a constant size (`hsiz`), a
   * one-component `point_data` size (`size`) or a `point_data` metric
   * (`metric`), within `hmin`/`hmax`/`hausd` (doc/mmg.md). The full artifact
   * only.
   * @throws {Error} naming MMG and `{full: true}` in the lean artifact.
   */
  adapt(mesh: Mesh, options?: AdaptOptions): MmgResult;

  /**
   * Insert the `isovalue` set of a `point_data` level set as a conforming
   * interface, splitting `materials` into inside and outside references
   * (doc/mmg.md). The full artifact only.
   */
  discretizeLevelset(mesh: Mesh, options?: DiscretizeLevelsetOptions): MmgResult;

  /**
   * Mesh a planar domain from its boundary lines with mmg2d, `holes` naming a
   * point inside each hole (doc/mmg.md). The full artifact only.
   */
  meshDomain(
    boundary: Mesh,
    options?: MeshDomainOptions,
  ): MmgResult & { numSubdomains: number; numHoles: number };

  /**
   * Move a mesh by a `point_data` displacement (doc/mmg.md). Needs MMG with
   * ELAS, which neither artifact has: it always throws by name.
   */
  move(mesh: Mesh, options?: MoveOptions): MmgResult;

  /**
   * A `point_data` metric from a `point_data` Hessian and a target error, for
   * `adapt`'s `metric` (doc/mmg.md). Needs no MMG: both artifacts.
   */
  metricFromHessian(mesh: Mesh, options?: MetricFromHessianOptions): Mesh;

  /**
   * Whether the KaHIP kaffpa partitioner is linked in, so `partition` with
   * `method: 'kahip'` runs: true in the full artifact (`{full: true}`),
   * false in the lean one.
   */
  hasKahip(): boolean;

  /** Whether the VTK XML zstd block codec is linked in (the full artifact). */
  hasZstd(): boolean;

  /** Whether the VTK XML lz4 block codec is linked in (the full artifact). */
  hasLz4(): boolean;

  /** Whether meshopt-compressed glTF is read and written (the full artifact). */
  hasMeshopt(): boolean;

  /** Whether Draco-compressed glTF is read (the full artifact). */
  hasDraco(): boolean;

  /** Whether bzip2 is linked in, for libMesh `.xda.bz2`/`.xdr.bz2` (the full artifact). */
  hasBzip2(): boolean;

  /**
   * Which artifact loaded: `'lean'` (`meshioplusplus_wasm[_mt]`, MIT) or
   * `'full'` (`meshioplusplus_wasm_full[_mt]`, with OpenCASCADE, zstd, lz4 and
   * bzip2; mixed licence, see the package's THIRD_PARTY_NOTICES.md).
   */
  buildFlavour(): 'lean' | 'full';

  /**
   * The format names this build can actually read and write, both sorted.
   *
   * Prefer this over a hardcoded table when building a file-picker filter or a
   * "convert to" menu: the two lists genuinely differ (`gmsh22` is
   * write-only), and the set depends on how
   * the artifact was built -- an official build carries the HDF5/netCDF-backed
   * formats, one built with `--without-hdf5` does not, and `step` and `iges`
   * are readers only in the full artifact.
   */
  availableFormats(): { readers: string[]; writers: string[] };

  /**
   * Mesh operations: computations ON a mesh (not file formats). The index maps
   * the C++ core returns for `cropBbox`/`cropPlane`/`split`/`convertCells` are
   * not carried across the JS boundary -- use the `recordIds`/`recordParentIds`
   * flags to get the same provenance as data arrays instead.
   */

  /** Extract the boundary of a mesh (faces of a volume, edges of a surface). */
  extractSurface(mesh: Mesh, recordParentIds?: boolean): Mesh;

  /** Extract the skin of a volume mesh (the volume-only special case). */
  extractSkin(mesh: Mesh, linearize?: boolean): Mesh;

  /** Return a clone with the quality metrics attached as `quality:*` cell_data. */
  attachQuality(mesh: Mesh): Mesh;

  /** Guess a file's format from its leading bytes, or `""` if ambiguous. */
  sniffFormat(path: string): string;

  /**
   * Every format a file could be, ranked: `certain` (a content signature matched),
   * `likely` (the extension names it and its metadata reads), `guess` (the
   * extension alone). Empty when nothing matches.
   */
  detect(path: string): { format: string; confidence: string; reason: string }[];

  /** Renumber nodes/cells to reduce bandwidth or improve locality. */
  reorder(mesh: Mesh, method?: ReorderMethod): { mesh: Mesh; nodePermutation: Int32Array; cellPermutations: Int32Array[] };

  /** Connectivity bandwidth: max over cells of (max node index - min node index). */
  computeBandwidth(mesh: Mesh): number;

  /** Structured comparison of two meshes. */
  diff(a: Mesh, b: Mesh, atol?: number, rtol?: number, unordered?: boolean): object;

  /** Whether two meshes are equal within tolerance. */
  meshesEqual(a: Mesh, b: Mesh, atol?: number, rtol?: number, unordered?: boolean): boolean;

  /**
   * Combine several meshes into one, optionally welding coincident points.
   * With `returnMaps: true`, also returns `pointMaps`/`cellMaps`: one array
   * per INPUT MESH (not per input block, unlike every other op's maps), each
   * input's local point/cell index -> the output index (cellMaps: -1 if
   * dropped as a duplicate).
   */
  merge(
    meshes: Mesh[],
    weld?: boolean,
    atol?: number,
    sourceTag?: boolean,
    dataPolicy?: MergeDataPolicy,
    dropDuplicateCells?: boolean,
    returnMaps?: false,
  ): Mesh;
  merge(
    meshes: Mesh[],
    weld?: boolean,
    atol?: number,
    sourceTag?: boolean,
    dataPolicy?: MergeDataPolicy,
    dropDuplicateCells?: boolean,
    returnMaps?: true,
  ): { mesh: Mesh; pointMaps: Int32Array[]; cellMaps: Int32Array[] };

  /** Merge the pieces of a decomposition back into one mesh (roadmap 10.4):
   * each piece's halo (`partition:ghost` > 0, or vtkGhostType's DUPLICATECELL
   * bit) is dropped unless `dropGhosts` is false, and the owned cells are merged
   * by `global:node_id` / `global:cell_id`, or by the pieces'
   * `partition:original_*` ids. The result carries `partition:part`. */
  mergePartitions(
    pieces: Mesh[],
    dropGhosts?: boolean,
  ): { mesh: Mesh; numPieces: number; numGhostCells: number };

  /** Apply a row-major 4x4 affine transform to the point coordinates. */
  transform(mesh: Mesh, matrix: number[], rotateVectorData?: boolean): Mesh;

  /** Weld / prune / de-duplicate in one pass. With `returnMaps: true`, the
   * result also carries `pointMap`/`cellMaps` (see {@link PointCellMaps}). */
  clean(
    mesh: Mesh,
    weld?: boolean,
    atol?: number,
    removeOrphans?: boolean,
    dropDegenerate?: boolean,
    dropDuplicateCells?: boolean,
    returnMaps?: boolean,
    /** Above 0, weld within this fraction of the bounding-box diagonal instead of `atol`. */
    rtol?: number,
    /** Drop cells of at most this area or volume; negative for the built-in threshold. */
    degenerateArea?: number,
    /** The floating-point data of a welded point: the first point's, or the mean. */
    pointDataMerge?: 'first' | 'mean',
  ): {
    mesh: Mesh;
    pointsWelded: number;
    pointsRemovedOrphan: number;
    cellsDroppedDegenerate: number;
    cellsDroppedDuplicate: number;
    /** The distance the weld used; 0 without one. */
    weldTolerance: number;
    pointMap?: Int32Array;
    cellMaps?: Int32Array[];
  };

  /**
   * Relax point coordinates toward their edge-neighbour centroids, leaving
   * connectivity and every data array untouched. `"taubin"` (the default)
   * alternates a `+lambda` and a `-mu` pass per iteration and is shrink-free;
   * `"laplacian"` is stronger per pass but contracts the mesh. A **negative**
   * `lambda` means "this method's own default" (0.5 Laplacian, 0.33 Taubin).
   * Boundary and feature nodes are pinned by default, and `guardInversion`
   * rejects any move that would flip an incident cell. `frozen` is an
   * optional array of 0-based point ids to pin outright, unioned with any
   * boundary/feature pins.
   * @throws {Error} on an unknown `method`, a non-negative `lambda` outside
   *   `(0, 1)`, a `"taubin"` `mu` that does not satisfy `mu < -lambda < 0`, or
   *   a `frozen` id outside `[0, numPoints)`.
   */
  smooth(
    mesh: Mesh,
    method?: SmoothMethod,
    iterations?: number,
    lambda?: number,
    mu?: number,
    fixBoundary?: boolean,
    preserveFeatures?: boolean,
    featureAngle?: number,
    guardInversion?: boolean,
    frozen?: number[] | Int32Array | null,
  ): { mesh: Mesh; numNodesMoved: number; maxDisplacement: number; numSkippedInversion: number };

  /**
   * Sample data arrays from `source` onto `target` (cross-mesh field
   * transfer). Returns a copy of the target — geometry, connectivity and its
   * own data preserved exactly — with the requested source arrays sampled onto
   * it: source point_data at the target's points, source cell_data at the
   * target's cell centroids (always by nearest source-cell centroid, whatever
   * the method). An empty `arrays` transfers every source point_data array;
   * cell_data transfers only when named. Under `'barycentric'` a target point
   * outside the source domain receives `defaultValue` unless `extrapolate`.
   * @throws {Error} on an unknown method/onConflict, an unknown array name, a
   *   name collision under `'error'`, or a barycentric source with no
   *   triangle/tetrahedron cells after simplexification.
   */
  interpolate(
    source: Mesh,
    target: Mesh,
    method?: InterpolateMethod,
    arrays?: string[],
    extrapolate?: boolean,
    defaultValue?: number,
    onConflict?: InterpolateOnConflict,
  ): Mesh;

  /**
   * Mass-preserving cross-mesh field transfer: an exact overlap-measure
   * weighted remap, so that over the region the two meshes share,
   * sum(target value * target measure) equals sum(source value * source
   * measure) — the property `interpolate`'s `'barycentric'` mode does not
   * have. Both meshes are simplexified first (accepting ragged/polyhedron
   * blocks for free, unlike a restricted cell-type scope). Unlike
   * `interpolate`, an empty `arrays` transfers every source point_data AND
   * cell_data array — there is one algorithm regardless of location. Output
   * arrays are always Float64.
   * @throws {Error} on an unknown onConflict, an unknown array name, a name
   *   collision under `'error'`, mismatched maximum topological dimensions
   *   between the two meshes, or no triangle/tetrahedron cells on either
   *   side after simplexification.
   */
  conservativeInterpolate(
    source: Mesh,
    target: Mesh,
    arrays?: string[],
    defaultValue?: number,
    onConflict?: ConservativeInterpolateOnConflict,
  ): Mesh;

  /**
   * Green-element undo: restore `fine`'s transitional (closure-only) cells
   * back to their original parent, read verbatim from `coarse` — a lookup,
   * not a reconstruction, since `refine` never renumbers or prunes points.
   * `fine` must carry `refine:cell_id`/`refine:parent_id`/`refine:level`
   * (i.e. must come from `refine(coarse, ..., {recordHierarchy: true,
   * recordLevels: true})`); `coarse` must be the mesh that call was run on.
   * The six reserved `refine:*` arrays are dropped from the output. Only a
   * single-pass (`levels=1`) hierarchy is supported.
   * @throws {Error} when `fine` lacks the required hierarchy arrays, when a
   *   `refine:parent_id` value does not resolve against `coarse`'s id space,
   *   or when a sibling group's level matches neither the red nor the green
   *   relationship to its coarse parent's own level.
   */
  undoGreen(
    coarse: Mesh,
    fine: Mesh,
  ): { mesh: Mesh; numGroupsUndone: number; numCellsRemoved: number };

  /** Subset a mesh to an axis-aligned bounding box. With `returnMaps: true`,
   * returns `{mesh, pointMap, cellMaps}` (see {@link PointCellMaps}) instead
   * of a bare mesh. */
  cropBbox(
    mesh: Mesh, lo: number[], hi: number[], mode?: CropMode, recordIds?: boolean,
    returnMaps?: false,
  ): Mesh;
  cropBbox(
    mesh: Mesh, lo: number[], hi: number[], mode?: CropMode, recordIds?: boolean,
    returnMaps?: true,
  ): { mesh: Mesh } & PointCellMaps;

  /** Subset a mesh to the half-space `(p - point) . normal >= 0`. With
   * `returnMaps: true`, returns `{mesh, pointMap, cellMaps}` instead of a
   * bare mesh. */
  cropPlane(
    mesh: Mesh,
    point: number[],
    normal: number[],
    mode?: CropMode,
    recordIds?: boolean,
    returnMaps?: false,
  ): Mesh;
  cropPlane(
    mesh: Mesh,
    point: number[],
    normal: number[],
    mode?: CropMode,
    recordIds?: boolean,
    returnMaps?: true,
  ): { mesh: Mesh } & PointCellMaps;

  /**
   * Subset a mesh to the cells whose value in a scalar `cell_data` array
   * satisfies a comparison.
   *
   * Deliberately general rather than inside/outside-a-surface specific:
   * inside/outside composes as `distanceToSurface(m, skin, 'pseudonormal',
   * 'center')` then `cropPredicate(field.mesh, 'sdf:distance', '<', 0)`, and the
   * same one mode also crops by `quality:*`, by a material id, or by anything
   * `dataCalc` can produce.
   *
   * There is **no `mode`**: `cropBbox`/`cropPlane` test *points* and then need
   * an all/any rule, whereas a `cell_data` predicate is already one value per
   * cell and has nothing to reduce.
   *
   * **A non-finite cell value never matches**, whatever the comparison —
   * `attachQuality` reports NaN where a metric does not apply.
   * @throws {Error} when `array` is not a scalar `cell_data` array covering
   *   every block, or the comparison is not one of `<`, `<=`, `>`, `>=`, `==`,
   *   `!=`.
   *
   * With `returnMaps: true`, returns `{mesh, pointMap, cellMaps}` instead of
   * a bare mesh.
   */
  cropPredicate(
    mesh: Mesh,
    array: string,
    compare?: CropCompare,
    value?: number,
    recordIds?: boolean,
    returnMaps?: false,
  ): Mesh;
  cropPredicate(
    mesh: Mesh,
    array: string,
    compare?: CropCompare,
    value?: number,
    recordIds?: boolean,
    returnMaps?: true,
  ): { mesh: Mesh } & PointCellMaps;

  /**
   * Planar cross-section of a mesh (marching tetrahedra on a simplexified
   * input): a volume mesh yields a triangle/quad surface, a 2D surface mesh a
   * line mesh. Crossing points on shared edges are deduped so the section is
   * watertight; each section cell inherits its parent's cell_data.
   */
  slice(
    mesh: Mesh,
    origin: number[],
    normal: number[],
    recordParentIds?: boolean,
    /** `chain` walks a surface's line section into polylines (roadmap 7.6.1). */
    options?: { chain?: boolean; minLength?: number },
  ): Mesh;

  /**
   * Cut a surface by the plane through `origin` normal to `normal`, keep the
   * side below it (or above, `keepBelow: false`) and cap the cut's closed
   * loops (roadmap 7.8.3).
   */
  clip(
    mesh: Mesh,
    origin: ArrayLike<number>,
    normal: ArrayLike<number>,
    options?: { keepBelow?: boolean; cap?: boolean },
  ): {
    mesh: Mesh;
    numKept: number;
    numSplit: number;
    numCapTriangles: number;
    numLoops: number;
    numOpenChains: number;
    warnings: string[];
  };

  /**
   * Build a `fit_curves` sketch into a solid by features in text form
   * (`'extrude:10;fillet:0.5'`) through a CAD provider (roadmap 7.7.4); the
   * full artifact carries OpenCASCADE, the lean one throws naming it.
   */
  profileSolid(
    sketch: Mesh,
    features: string,
    options?: { stepPath?: string; scan?: Mesh; provider?: string; deflection?: number },
  ): {
    mesh: Mesh;
    volume: number;
    area: number;
    numFaces: number;
    valid: boolean;
    provider: string;
    warnings: string[];
  };

  /**
   * Fit related primitives of a fitted skin together under control (roadmap
   * 7.7.3); relations are `[patchA, patchB, 'coaxial' | 'parallel' |
   * 'perpendicular' | 'equal_radius']`.
   */
  constrainPrimitives(
    mesh: Mesh,
    options?: {
      faceTolerance?: number;
      angleTolerance?: number;
      distanceTolerance?: number;
      minFraction?: number;
      force?: Array<[number, number, string]>;
      forbid?: Array<[number, number, string]>;
    },
  ): {
    mesh: Mesh;
    numConstrained: number;
    numGroups: number;
    faceTolerance: number;
    relations: Array<{
      patchA: number;
      patchB: number;
      relation: string;
      angleDeg: number;
      distance: number;
      forced: boolean;
    }>;
    unmet: Array<[number, number, string]>;
  };

  /**
   * The holes of a fitted skin and the grids and bolt circles they make
   * (roadmap 17.5). `solid` is the skin's `fitCad` mesh; `tolerance` 0 takes
   * three times the largest patch tolerance; `angleTolerance` is in degrees.
   * See doc/recognize_holes.md.
   */
  recognizeHoles(
    skin: Mesh,
    options?: { solid?: Mesh; tolerance?: number; angleTolerance?: number; units?: string },
  ): {
    mesh: Mesh;
    holes: Array<{
      kind: 'unclassified' | 'through' | 'blind' | 'counterbore';
      reason: string;
      through: boolean;
      axis: number[];
      centre: number[];
      diameter: number;
      depth: number;
      steps: Array<{ diameter: number; depth: number }>;
      residual: number;
      support: 'unknown' | 'measured' | 'partial' | 'inferred';
      pattern: number;
      patches: number[];
      faces: number[];
    }>;
    patterns: Array<{
      model: 'grid' | 'circle' | 'ambiguous';
      axis: number[];
      diameter: number;
      depth: number;
      residual: number;
      members: number[];
      missing: number[][];
      outliers: Array<{ hole: number; distance: number; site: number[] }>;
      grid: { count: number[]; pitch: number[]; origin: number[]; direction: number[] } | null;
      circle: { count: number; radius: number; centre: number[]; start: number[] } | null;
    }>;
    numClassified: number;
    numBosses: number;
    tolerance: number;
    units: string;
  };

  /** The scan's support of each face of a `fit_cad` solid (roadmap 7.7.1). */
  faceSupport(
    solid: Mesh,
    scan: Mesh,
    options?: { tolerance?: number; measuredShare?: number; inferredShare?: number; holeData?: string },
  ): {
    mesh: Mesh;
    numMeasured: number;
    numPartial: number;
    numInferred: number;
    shareWithin: number;
    tolerance: number;
    faceShare: number[];
  };

  /** Segment, fit and build a solid in rounds towards a target (roadmap 7.7.2). */
  fitCadIterate(
    scan: Mesh,
    options?: {
      stepPath?: string;
      partClass?: 'any' | 'analytic' | 'cast' | 'freeform';
      targetWithin?: number;
      targetExplained?: number;
      segmentTolerance?: number;
      fitTolerance?: number;
      maxRounds?: number;
      worstFaces?: number;
      refineFactor?: number;
      backend?: 'auto' | 'occt' | 'native';
    },
  ): {
    mesh: Mesh;
    rounds: Array<{
      shareWithin: number;
      explained: number;
      hausdorffMax: number;
      numFaces: number;
      numPatches: number;
    }>;
    bestRound: number;
    targetWithin: number;
    targetMet: boolean;
    stopReason: string;
    numMeasured: number;
    numInferred: number;
  };

  /**
   * Move each point of a triangle and quad surface along its offset direction
   * so every face's plane moves by `distance` (roadmap 7.8.4).
   */
  offsetSurface(
    mesh: Mesh,
    distance: number,
    options?: { smoothIterations?: number },
  ): OffsetSurfaceResult;

  /**
   * A closed shell `thickness` thick from a surface (roadmap 7.8.4): the two
   * offsets on `side` of the wall, the lower reversed, the rim joined by quads.
   */
  thicken(
    mesh: Mesh,
    thickness: number,
    options?: { side?: 'inward' | 'outward' | 'both'; smoothIterations?: number },
  ): OffsetSurfaceResult;

  /** A closed surface with an inner, reversed wall inside it (roadmap 7.8.4). */
  hollow(mesh: Mesh, wall: number, options?: { smoothIterations?: number }): OffsetSurfaceResult;

  /**
   * Reverse the winding of every cell, or of a cell region's (roadmap 7.8.2),
   * with no point moved; Side entries move with their cells.
   */
  flipNormals(mesh: Mesh, region?: string): { mesh: Mesh; numFlipped: number };

  /**
   * Remove a scan's crumbs (roadmap 7.8.1): the connected components (by
   * shared edges or points) whose diagonal, area or cell count is below a
   * threshold, relative to the whole mesh by default.
   */
  removeIslands(
    mesh: Mesh,
    options?: {
      connectivity?: 'edge' | 'point';
      minDiagonal?: number;
      minArea?: number;
      minCells?: number;
      relative?: boolean;
      dryRun?: boolean;
    },
  ): {
    mesh: Mesh;
    numComponents: number;
    numRemoved: number;
    numCellsRemoved: number;
    numPointsRemoved: number;
  };

  /**
   * Measure a mesh by a spec (an object or its JSON text): elements fitted
   * from regions, seeds or patches, constructed or literal; dimensions and
   * GD&T tolerances (roadmap 7.2, doc/measure.md). `report` is the parsed
   * JSON report; the mesh carries its element table.
   * @throws {Error} on a malformed spec or an element that cannot be built.
   */
  measure(
    mesh: Mesh,
    spec: object | string,
  ): { mesh: Mesh; report: any; numFail: number; warnings: string[] };

  /**
   * The 3-2-1 datum alignment of a measured mesh (roadmap 7.3.4): `primary`
   * sets Z, `secondary` X, `origin` (a point-like element or a third plane)
   * the origin. `matrix` is the row-major 4 x 4.
   */
  alignDatums(
    mesh: Mesh,
    primary: string,
    secondary: string,
    origin?: string,
  ): { mesh: Mesh; matrix: Float64Array };

  /**
   * A measured element as a fitted primitive's type (1 plane, 2 sphere, 3
   * cylinder, 4 cone) and ten parameters, a deviation reference (roadmap 7.4.2).
   */
  measureElementPrimitive(mesh: Mesh, name: string): { type: number; params: Float64Array };

  /**
   * Write the fitted primitives of `mesh` (`segment`, then `fitPrimitives`)
   * to a STEP file in the virtual file system as exact geometry: bounded
   * planes, balls, lidded cylinders, frusta and tori (roadmap 7.6.5).
   * @throws {Error} on a mesh with no fit table or an unknown patch.
   */
  writeStepElements(
    path: string,
    mesh: Mesh,
    options?: { patches?: ArrayLike<number>; segments?: number },
  ): {
    numPlanes: number;
    numSpheres: number;
    numCylinders: number;
    numCones: number;
    numTori: number;
    numSkipped: number;
    warnings: string[];
  };

  /**
   * The surface of a mesh (a volume's skin) as an OGC 3D Tiles 1.1 tileset:
   * `tileset.json` and a level-of-detail pyramid of `.glb` tiles, for viewers
   * that stream (roadmap 4.22). Nothing is written: `files` holds each file's
   * path relative to the tileset and its bytes, `tileset.json` first. `arrays`
   * picks the point and cell data to export (default: all). See doc/tile.md.
   * @throws {Error} on a bad option or a mesh with no surface.
   */
  tile(
    mesh: Mesh,
    options?: {
      maxTriangles?: number;
      maxDepth?: number;
      featureAngle?: number;
      scale?: number;
      upAxis?: 'z' | 'y' | 'x';
      fields?: boolean;
      normals?: boolean;
      arrays?: Iterable<string>;
      /** `meshopt` compresses the tiles, lossless; only the full build has it. */
      compression?: 'none' | 'meshopt';
    },
  ): {
    files: { path: string; bytes: Uint8Array }[];
    numTiles: number;
    numLeaves: number;
    numLevels: number;
    numTriangles: number;
    numTileTriangles: number;
    numRootTriangles: number;
    numOversized: number;
    numBytes: number;
    rootError: number;
    warnings: string[];
  };

  /**
   * The outline of a surface (or a volume mesh's skin) seen along `normal`,
   * with its holes: a chained line mesh `fitCurves` reads, offset by
   * `clearance` (> 0 grows it), or with `extrude` the closed surface of the
   * prism over it (roadmap 7.6.3). See doc/silhouette.md.
   * @throws {Error} on a bad option or a mesh with no surface cells.
   */
  silhouette(
    mesh: Mesh,
    options?: {
      normal?: ArrayLike<number>;
      clearance?: number;
      roundAngle?: number;
      arcSegments?: number;
      extrude?: boolean;
      region?: string;
      mergeTolerance?: number;
    },
  ): {
    mesh: Mesh;
    numLoops: number;
    numOuter: number;
    numHoles: number;
    numTriangles: number;
    area: number;
    perimeter: number;
    minHeight: number;
    maxHeight: number;
    warnings: string[];
  };

  /**
   * Lines, arcs and circles from the chains of a chained line mesh (roadmap
   * 7.6.2), each piece in its frame's 2-D coordinates; `frames` are row-major
   * 4x4 (columns e1, e2, normal, origin). See doc/fit_curves.md.
   * @throws {Error} on a mesh that is not a chained line mesh.
   */
  fitCurves(
    sections: Mesh,
    options?: {
      tolerance?: number;
      snapAngle?: number;
      normal?: ArrayLike<number>;
      minArcPoints?: number;
      minArcSweep?: number;
    },
  ): {
    mesh: Mesh;
    pieces: Array<{
      type: 'line' | 'arc' | 'circle';
      start: number[];
      end: number[];
      centre: number[];
      radius: number;
      sweep: number;
      residual: number;
      numPoints: number;
      chain: number;
      frame: number;
    }>;
    frames: Float64Array[];
    numLines: number;
    numArcs: number;
    numCircles: number;
    maxResidual: number;
    tolerance: number;
    warnings: string[];
  };

  /**
   * Chained sections of a surface at the parallel planes `n . x = offsets[k]`
   * (`n` the unit `direction`), merged into one line mesh with the
   * `section:offset`, `section:chain` and `section:closed` cell data (roadmap
   * 7.6.1).
   * @throws {Error} on a zero direction, no offsets or a volume mesh.
   */
  sections(
    mesh: Mesh,
    direction: number[],
    offsets: ArrayLike<number>,
    options?: { minLength?: number; recordParentIds?: boolean },
  ): Mesh;

  /**
   * Isosurfaces / contours: the level set of a scalar `point_data` field, one
   * dimension below the cut cells — slice's data-driven sibling, sharing its
   * marching-tetrahedra cutter, so contours are watertight and faces are wound
   * toward increasing field. Several isovalues land in the one returned mesh,
   * tagged per cell with `iso:value` (Float64) and `iso:index` (Int64, the
   * ordinal — the integer tag `split(…, "tag")` needs). `component` is negative
   * for the row magnitude, in which case the contoured value is approximate
   * rather than exactly the isovalue.
   * `method` `'dual'` puts one vertex in each hexahedron the surface crosses
   * instead, so sharp edges survive; `gradient` then names the point data of
   * the field's gradient (estimated from the field when empty).
   * @throws {Error} when `array` names a `cell_data` array (piecewise constant,
   *   so it has no level set — convert it with `dataCellToPoint` first) or no
   *   array at all.
   */
  isosurface(
    mesh: Mesh,
    array: string,
    isovalues: number | number[],
    component?: number,
    recordParentIds?: boolean,
    method?: 'tetra' | 'dual',
    gradient?: string,
  ): Mesh;

  /**
   * A regular hexahedron lattice from nothing — the only entry point here that
   * creates a mesh rather than transforming one. Points run x fastest, then y,
   * then z; every cell is a right parallelepiped.
   * @throws {Error} on a negative cell count, a non-positive spacing, or a grid
   *   above `maxCells`.
   */
  grid(dims: number[], origin?: number[] | null, spacing?: number[] | null,
       maxCells?: number): Mesh;

  /**
   * A regular 2-D grid of quads or triangles at `z = origin[2]`, points x
   * fastest. `split` (`'zigzag'`, `'up'`, `'down'`, `'center'`) lays out the
   * triangles; `order: 2` gives `quad8` / `triangle6` cells on the exact
   * geometry. Side regions `xmin`, `xmax`, `ymin`, `ymax`.
   * @throws {Error} on a bad count, size, cell type, split or order, or a mesh
   *   above `maxCells`.
   */
  rectangle(dims?: number[] | null, size?: number[] | null, origin?: number[] | null,
            cellType?: string, split?: string, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A regular 3-D grid of `'hexahedron'`, `'tetra'` (six Kuhn tetrahedra per
   * cell) or `'wedge'` cells. Side regions `xmin` ... `zmax`. */
  box(dims?: number[] | null, size?: number[] | null, origin?: number[] | null,
      cellType?: string, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A disk of `n x n` quads (squircle map) or `n` rings of triangles. Side
   * region `rim`. */
  disk(radius?: number, n?: number, center?: number[] | null, cellType?: string,
       order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A latitude / longitude sphere surface, oriented outward; `cellType: 'quad'`
   * gives quads between the rings and triangle caps. */
  uvSphere(radius?: number, nu?: number, nv?: number, center?: number[] | null,
           cellType?: string, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A sphere surface of `20 * 4^subdivisions` triangles, oriented outward. */
  icosaSphere(radius?: number, subdivisions?: number, center?: number[] | null,
              order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A solid cylinder along z, `'hexahedron'` or `'wedge'` cells. Side regions
   * `side`, `top`, `bottom`. */
  cylinder(radius?: number, height?: number, nxy?: number, nz?: number,
           center?: number[] | null, cellType?: string, order?: number,
           maxCells?: number, complete?: boolean): Mesh;

  /** The reference triangle `(0,0) (1,0) (0,1)`, scaled by `size` and refined into
   * `n * n` triangles in barycentric lattice order. Side regions `ymin`, `xmin`,
   * `hypotenuse`. */
  referenceTriangle(n?: number, size?: number[] | null, origin?: number[] | null,
                    order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A regular polygon fanned from its centre (`rings: 1`), or refined into
   * `rings` rings of triangles. Side region `rim`. */
  ngon(sides?: number, radius?: number, rings?: number, center?: number[] | null,
       order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** An annulus, or a sector of `angle` radians whose two end rays stay separate
   * node chains (the seam pair `periodic` links). Side regions `inner`, `outer`
   * and, for a sector, `start` and `end`. */
  annulus(innerRadius?: number, outerRadius?: number, ntheta?: number, nr?: number,
          angle?: number, center?: number[] | null, cellType?: string, order?: number,
          maxCells?: number, complete?: boolean): Mesh;

  /** The square of side `size` minus its fourth quadrant (`x > 0`, `y < 0`), the
   * re-entrant corner at `center`. Side regions `xmin`, `xmax`, `ymin`, `ymax`,
   * `notch_x`, `notch_y`. */
  lshape(n?: number, size?: number, center?: number[] | null, cellType?: string,
         order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A square plate of side `size` around a circular hole, in four quad blocks of
   * `nt x nr` cells. Side regions `hole`, `xmin`, `xmax`, `ymin`, `ymax`. */
  plateWithHole(radius?: number, size?: number, nt?: number, nr?: number,
                center?: number[] | null, cellType?: string, order?: number,
                maxCells?: number, complete?: boolean): Mesh;

  /** A tiling of pointy-top hexagons as one ragged `polygon` block. Side region
   * `boundary`. */
  honeycomb(dims?: number[] | null, edge?: number, origin?: number[] | null,
            maxCells?: number): Mesh;

  /** One cell of each requested meshio type in its reference coordinates, side
   * by side (every supported type when `types` is omitted); `pairs` gives two
   * cells sharing a facet, for linear types. */
  referenceCells(types?: string[] | null, pairs?: boolean): Mesh;

  /** A straight segment of `n` `line` cells from `start` to `end`. Point regions `start` and `end`. */
  line(n?: number, start?: number[] | null, end?: number[] | null, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A closed polyline of `n` `line` cells on a circle in the `z = center[2]` plane. */
  circle(radius?: number, n?: number, center?: number[] | null, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A helix of `n` `line` cells around the z axis, rising `pitch` per turn. Point regions `start` and `end`. */
  helix(radius?: number, pitch?: number, turns?: number, n?: number, center?: number[] | null, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** `n` points on a sphere on a Fibonacci lattice, as `vertex` cells. */
  spherePoints(n?: number, radius?: number, center?: number[] | null, maxCells?: number): Mesh;

  /** `n` points drawn uniformly in a box from splitmix64 seeded with `seed`, as `vertex` cells. */
  boxPoints(n?: number, size?: number[] | null, origin?: number[] | null, seed?: number, maxCells?: number): Mesh;

  /** A sphere surface from a regular tetrahedron split in four `subdivisions` times. */
  tetraSphere(radius?: number, subdivisions?: number, center?: number[] | null, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A sphere surface from a regular octahedron split in four `subdivisions` times. */
  octaSphere(radius?: number, subdivisions?: number, center?: number[] | null, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A sphere surface from a cube's six faces of `n x n` cells. */
  cubeSphere(radius?: number, n?: number, center?: number[] | null, cellType?: string, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A geodesic sphere of frequency `n` (`20 n^2` triangles). */
  geoSphere(radius?: number, n?: number, center?: number[] | null, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A torus around the z axis, periodic both ways and welded. */
  torus(majorRadius?: number, minorRadius?: number, nu?: number, nv?: number, center?: number[] | null, cellType?: string, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A Moebius band with `numTwists` half-twists (odd: non-orientable). Side region `boundary`. */
  moebius(radius?: number, width?: number, nu?: number, nv?: number, numTwists?: number, center?: number[] | null, cellType?: string, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** An open cylinder surface around the z axis. Side regions `bottom` and `top`. */
  tube(radius?: number, height?: number, ntheta?: number, nz?: number, center?: number[] | null, cellType?: string, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A closed cone surface with a sharp rim. Cell regions `side` and `base`. */
  cone(radius?: number, height?: number, ntheta?: number, nz?: number, center?: number[] | null, cellType?: string, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A cylinder of length `height` closed by two hemispheres. */
  capsule(radius?: number, height?: number, ntheta?: number, nz?: number, ncap?: number, center?: number[] | null, cellType?: string, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** The boundary of a box as a closed surface. Cell regions `xmin` ... `zmax`. */
  boxSurface(dims?: number[] | null, size?: number[] | null, origin?: number[] | null, cellType?: string, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A platonic solid's surface, one cell per face: `'tetrahedron'`, `'cube'`, `'octahedron'`, `'dodecahedron'` (a `polygon` block) or `'icosahedron'`. */
  platonic(name?: string, radius?: number, center?: number[] | null, maxCells?: number): Mesh;

  /** A ball by the seven-block butterfly, `n` cells from the centre to the surface. Side region `surface`. */
  ball(radius?: number, n?: number, center?: number[] | null, cellType?: string, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A thick spherical shell of hexahedra, `ratio` grading the layers. Side regions `inner` and `outer`. */
  sphericalShell(innerRadius?: number, outerRadius?: number, n?: number, nr?: number, ratio?: number, center?: number[] | null, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A thick-walled pipe of hexahedra. Side regions `inner`, `outer`, `bottom`, `top`. */
  pipe(innerRadius?: number, outerRadius?: number, height?: number, ntheta?: number, nr?: number, nz?: number, ratio?: number, center?: number[] | null, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** The cube of side `size` minus its positive octant. Side regions `xmin` ... `zmax`, `notch_x`, `notch_y`, `notch_z`. */
  fichera(n?: number, size?: number, center?: number[] | null, cellType?: string, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /** A solid torus of hexahedra, the squircle disk swept around the z axis. Side region `surface`. */
  solidTorus(majorRadius?: number, minorRadius?: number, n?: number, nu?: number, center?: number[] | null, order?: number, maxCells?: number, complete?: boolean): Mesh;

  /**
   * Build a regular grid around a mesh. Give exactly one of `resolution` and
   * `cellSize`; `fill` selects the whole bounding box, only the cells a triangle
   * passes through, or only the cells inside the surface. A zero third
   * `resolution` entry selects 2-D pixels around a planar skin in `plane`
   * (`'auto'` takes the axis of zero extent).
   * @throws {Error} when neither or both size options are given, on an unknown
   *   `fill`/`sign`/`plane`, or when the grid exceeds `maxCells`.
   */
  voxelize(
    mesh: Mesh,
    resolution?: number[] | null,
    cellSize?: number,
    bounds?: number[] | null,
    padding?: number,
    paddingRelative?: number,
    fill?: VoxelFill,
    sign?: SdfSign,
    attachOccupancy?: boolean,
    maxCells?: number,
    watertightCheck?: SdfWatertightCheck,
    plane?: PlanarPlane,
  ): {
    mesh: Mesh;
    dims: number[];
    origin: number[];
    spacing: number[];
    numOccupied: number;
  };

  /**
   * Build an octree (a quadtree for a planar `line` skin) around a mesh: leaves
   * are fine only where the skin is. `balance` keeps neighbours within 2:1;
   * `fill` is as for `voxelize`. Pass `null` for `rootCells`/`bounds` to take the
   * defaults.
   * @throws {Error} on an empty or oversized level range, an unknown
   *   `balance`/`fill`/`sign`, an open polyline with `fill: 'inside'`, or when
   *   the tree exceeds `maxCells`.
   */
  octree(
    mesh: Mesh,
    rootCells?: number[] | null,
    minLevel?: number,
    maxLevel?: number,
    bounds?: number[] | null,
    padding?: number,
    paddingRelative?: number,
    dimension?: number,
    sampleDistance?: number,
    balance?: OctreeBalance,
    fill?: VoxelFill,
    sign?: SdfSign,
    attachDistance?: boolean,
    evenOdd?: boolean,
    maxCells?: number,
    watertightCheck?: SdfWatertightCheck,
    transition?: OctreeTransition,
    snap?: boolean,
    surfaceLevel?: number,
    curvatureThreshold?: number,
    featureAngle?: number,
    sizeArray?: string,
    plane?: PlanarPlane,
  ): {
    mesh: Mesh;
    dimension: number;
    numLeaves: number;
    numHanging: number;
    finestLevel: number;
    origin: number[];
    rootSize: number;
    numSnapped: number;
    numRefused: number;
  };

  /**
   * Mesh the inside of a skin on a balanced octree (`octree_mesh`): conforming
   * graded tetrahedra fitted to the skin (`output: 'tet'`, the default),
   * castellated hexahedral leaves with surrogate-boundary tags
   * (`'castellated'`), or all-hexahedra by the octree dual (`'hex'`). The skin
   * is any `triangle`/`quad`/`polygon` surface, closed or slightly dirty:
   * inside and outside come from the fast generalised winding number. A
   * separate operation from {@link MeshioPlusPlusModule.octree}. Every key of
   * `options` is optional and defaults to `OctreeMeshOptions`. The output is
   * byte-identical across thread counts. See doc/octree_mesh.md.
   * @throws {Error} on an unknown key, a skin with no surface cells, sizes
   *   that are not positive or `minSize > maxSize`, a lattice too fine for the
   *   63-bit keys, more leaves than `maxCells` or output cells than `maxTets`,
   *   an unknown `sizeArray` or `surfaceRegion`, an unknown enum name, or an
   *   out-of-range option.
   */
  octreeMesh(mesh: Mesh, options?: OctreeMeshOptions): OctreeMeshResult;

  /** What is wrong with a surface, in numbers rather than a bare flag. */
  surfaceWatertightCheck(mesh: Mesh): {
    boundaryEdges: number;
    nonManifoldEdges: number;
    inconsistentPairs: number;
    degenerateTriangles: number;
    watertight: boolean;
  };

  /**
   * Signed distances from a flat `[x0,y0,z0, x1,y1,z1, …]` array of query points
   * to a surface. Negative is inside.
   * @throws {Error} when the array length is not a multiple of three, or the
   *   surface has no triangles.
   */
  sampleDistance(surface: Mesh, points: number[], sign?: SdfSign, band?: number,
                 watertightCheck?: SdfWatertightCheck): Float64Array;

  /**
   * Attach the signed distance from a query mesh's points (or cell centres) to a
   * surface, as `sdf:distance`.
   */
  distanceToSurface(
    query: Mesh,
    surface: Mesh,
    sign?: SdfSign,
    location?: SdfLocation,
    band?: number,
    recordInside?: boolean,
    watertightCheck?: SdfWatertightCheck,
  ): { mesh: Mesh; numBanded: number; quality: object };

  /**
   * Generate a grid over a surface and fill it with signed distances — the one
   * call that turns a surface into a field.
   *
   * `structure` is `'voxel'` (a dense lattice) or `'octree'` (refined near the
   * surface, and therefore **1-irregular**: it has hanging nodes, like
   * `refine`'s `'balanced'` closure). `resolution`/`cellSize` size a voxel grid
   * and are an **error** with `'octree'`, whose finest cell is
   * `rootResolution / 2 ** maxDepth` and is therefore already determined.
   *
   * `dims` reports the ROOT cell counts and `spacing` the FINEST cell size. The
   * mesh also carries the numeric `sdf:*` `field_data` header describing itself;
   * no file format persists arbitrary `field_data`, so write it as `.vti`, whose
   * `Origin`/`Spacing`/`WholeExtent` attributes are the same information.
   * @throws {Error} when neither or both size options are given for a voxel
   *   grid, when either is given for an octree, on a non-positive
   *   `rootResolution`/`bandCells`, or when the grid exceeds `maxCells`.
   */
  computeSdf(
    surface: Mesh,
    structure?: SdfStructure,
    resolution?: number[] | null,
    cellSize?: number,
    bounds?: number[] | null,
    padding?: number,
    paddingRelative?: number,
    rootResolution?: number,
    maxDepth?: number,
    bandCells?: number,
    recordLevels?: boolean,
    maxCells?: number,
    sign?: SdfSign,
    location?: SdfLocation,
    band?: number,
    watertightCheck?: SdfWatertightCheck,
  ): {
    mesh: Mesh;
    dims: number[];
    origin: number[];
    spacing: number[];
    maxDepth: number;
    numBanded: number;
    quality: object;
  };

  /**
   * Field differential operators: the gradient, divergence or curl of a
   * `point_data` field. `"green-gauss"` applies the divergence theorem over the
   * cell's own faces and is exact for a linear field on any cell;
   * `"least-squares"` fits over the node-sharing neighbours and falls back to
   * Green-Gauss on a degenerate neighbourhood (counted in `numFallback`).
   *
   * An `nc`-component input yields `3 * nc` gradient components, flat and
   * row-major as `[component][derivative]`, so a scalar gives `(n, 3)` and a
   * 3-vector `(n, 9)`; divergence gives 1 and curl always 3, both needing a 2-
   * or 3-component field, as do the quantities built from the gradient:
   * `vorticity_magnitude`, `q_criterion` and `lambda2` give 1 component, and
   * `strain_rate` and `green_lagrange` the six of a symmetric tensor
   * (`xx yy zz xy yz zx`); `helicity` is `u . curl u` with `u` the cell's
   * corner-mean value, one component. The width travels with the array in the returned
   * mesh's `point_data_components` / `cell_data_components` maps.
   *
   * `component` is negative for EVERY component — the opposite of
   * `isosurface`'s sentinel, where negative means the row magnitude. Cells that
   * cannot be differentiated yield NaN and are counted in `numSkipped`.
   * @throws {Error} when `array` names a `cell_data` array (piecewise constant,
   *   so it has no derivative — convert it with `dataCellToPoint` first), an
   *   unknown array, an unknown operator/method, an out-of-range component, or
   *   a component count the vector operators cannot use.
   */
  gradient(
    mesh: Mesh,
    array: string,
    operator?: GradientOperator,
    method?: GradientMethod,
    location?: 'point' | 'cell',
    output?: string,
    component?: number,
    overwrite?: boolean,
  ): { mesh: Mesh; numSkipped: number; numFallback: number };

  /**
   * The Hessian (second derivative) of a **scalar** `point_data` field --
   * `gradient`'s companion one order further, for curvature-based adaptive
   * refinement.
   *
   * A composition of TWO `gradient` calls, not a new numerical kernel: the
   * field is differentiated once (point location), then that `(n, 3)`
   * gradient is differentiated again with the default gradient operator,
   * producing `(n, 9)` -- the flattened row-major 3x3 Hessian, `H[i][j]` at
   * index `i*3+j`. `method` is forwarded to BOTH internal passes. The width
   * travels with the array in the returned mesh's `point_data_components` /
   * `cell_data_components` maps, exactly as `gradient`'s own output does.
   *
   * A field that is at most LINEAR has an exactly zero Hessian everywhere --
   * the one mesh-shape-independent guarantee. For a genuinely quadratic
   * field the composition is exact on a structured/symmetric mesh away from
   * its own boundary and a good, standard, but genuinely approximate
   * curvature estimate on an irregular mesh (see doc/hessian.md).
   *
   * A curvature-driven refinement indicator needs no new API: `norm(...)`
   * in `dataCalc` on the 9-component output is exactly its Frobenius norm,
   * ready for `refine`'s `where` selector.
   * @throws {Error} when `array` names a `cell_data` array (piecewise
   *   constant, so it has no derivative), an unknown array, or an array
   *   with more than one component (hessian is scalar-only).
   */
  hessian(
    mesh: Mesh,
    array: string,
    method?: GradientMethod,
    location?: 'point' | 'cell',
    output?: string,
    overwrite?: boolean,
  ): { mesh: Mesh; numSkipped: number; numFallback: number };

  /**
   * The Zienkiewicz-Zhu (ZZ) recovery-based error indicator of a `point_data`
   * field, plus optional marking. A composition of `gradient` (Green-Gauss,
   * cell location) with the measure-weighted point↔cell averaging round
   * trip: the indicator is `sqrt(|measure| * sum((recovered - raw)^2))` per
   * cell, attached as `output` (default `"error:zz"`, Float64). With `method`
   * `"spr"` the gradient comes from a quadratic fitted to the field over each
   * point's patch of cells, and the default output is `"error:spr"`.
   *
   * `marking` is `"none"` (default), `"absolute"`, `"fraction"`, or
   * `"dorfler"`; when not `"none"` a second Int64 0/1 array `marked`
   * (default `"error:marked"`) is attached too, so `refine`'s own `where`/
   * `--where` selector needs no change at all — the intended use is
   * `refine(mesh, {compare: '>', value: 0.5, array: 'error:marked'})`.
   * `markingValue`'s meaning depends on `marking`: an absolute indicator
   * threshold, a fraction in `(0, 1]` of cells, or the Doerfler bulk fraction
   * theta in `(0, 1]`.
   *
   * Cells that cannot be evaluated read NaN in the indicator array and 0
   * (never NaN) in the marking array, and are counted in `numSkipped`
   * (excluded from `globalError` and from `numMarked`).
   * @throws {Error} when `array` names a `cell_data` array (piecewise
   *   constant, so it has no derivative to recover), an unknown array, an
   *   unknown method/marking policy, or an out-of-range `markingValue` for
   *   `"fraction"`/`"dorfler"`.
   */
  estimateError(
    mesh: Mesh,
    array: string,
    method?: ErrorMethod,
    marking?: ErrorMarking,
    markingValue?: number,
    output?: string,
    marked?: string,
    overwrite?: boolean,
  ): { mesh: Mesh; globalError: number; numSkipped: number; numMarked: number };

  /**
   * A per-point size field from a per-cell error indicator (roadmap 6.10.2),
   * by the adaptive procedure of Zienkiewicz and Zhu (1987): with `N` cells
   * evaluated, a cell of diameter `h` whose indicator `errorArray` (what
   * `estimateError` writes) is `eta` asks
   * `h * (targetError / sqrt(N) / eta) ** (1 / order)`, clamped to
   * `[minSize, maxSize]` (0: no bound); a point takes the least of its
   * cells' (NaN where none is evaluated). The sizes are written as point data
   * `output`, what `meshCadSurface`'s `background` reads.
   * @throws {Error} on a missing or multi-component indicator, a target error
   *   or order that is not finite and positive, a negative bound,
   *   `minSize > maxSize`, an output-name collision without `overwrite`, or
   *   an unknown option.
   */
  errorSize(mesh: Mesh, options: ErrorSizeOptions): ErrorSizeResult;

  /**
   * Whether a mesh is conforming: hanging nodes, T-junctions, partly
   * overlapping and unwelded facets of its volume cells (else its 2-D cells).
   * See doc/check_conformity.md.
   * @throws {Error} on a negative or non-finite tolerance, or an unknown option.
   */
  checkConformity(mesh: Mesh, options?: ConformityOptions): ConformityResult;

  /**
   * Inverted, degenerate and overlapping tetrahedra of a mesh's `tetra` and `tetra10`
   * cells. The mesh is not changed. See doc/check_tetrahedra.md.
   * @throws {Error} on a negative or non-finite `zeroVolumeFactor`, or an unknown option.
   */
  checkTetrahedra(mesh: Mesh, options?: TetrahedraCheckOptions): TetrahedraCheckResult;

  /**
   * Cut a surface apart where it is not manifold. Edges used by more than two faces are cut so
   * that at most two faces share each, and points whose faces form several fans get one copy
   * per fan. No face is added or removed and nothing moves. See doc/split_non_manifold.md.
   * @throws {Error} on an option out of range or unknown.
   */
  splitNonManifold(mesh: Mesh, options?: SplitNonManifoldOptions): { mesh: Mesh; report: RepairStepReport };

  /**
   * Close the holes of a surface with patches. Each hole is closed by the triangulation of its
   * rim that bends least, refined to the density of the rim and faired, after Liepa (2003). See
   * doc/fill_holes.md.
   * @throws {Error} on an option out of range or unknown.
   */
  fillHoles(mesh: Mesh, options?: FillHolesOptions): { mesh: Mesh; report: RepairStepReport };

  /**
   * Turn the mirrored volume cells of a mesh right side out. A volume cell whose corners are
   * all inside out is renumbered. A cell with corners of both signs is tangled: it is left
   * alone and counted, for untangle. See doc/fix_cell_orientation.md.
   * @throws {Error} on an option out of range or unknown.
   */
  fixCellOrientation(mesh: Mesh, options?: FixCellOrientationOptions): { mesh: Mesh; report: RepairStepReport };

  /**
   * Join the boundary edges of a surface that lie on each other. Boundary edges that run
   * opposite ways between the same places within the tolerance are joined, the lower point
   * staying, and edges are cut where a boundary point lies on them (T-junctions). See
   * doc/stitch.md.
   * @throws {Error} on an option out of range or unknown.
   */
  stitch(mesh: Mesh, options?: StitchOptions): { mesh: Mesh; report: RepairStepReport };

  /**
   * Remove the needles and caps of a triangle surface. Needles are collapsed and caps are
   * flipped or cut away, where that keeps the surface manifold and turns no face over. See
   * doc/remove_degenerate_faces.md.
   * @throws {Error} on an option out of range or unknown.
   */
  removeDegenerateFaces(mesh: Mesh, options?: RemoveDegenerateFacesOptions): { mesh: Mesh; report: RepairStepReport };

  /**
   * Cut the self-intersections out of a surface and close the gaps. The faces that pass through
   * each other and the faces round them are removed and patched, in rounds, while that lowers
   * the number of intersecting pairs. This is no union of bodies: a component that would lose
   * more than half of its faces is left alone. See doc/resolve_self_intersections.md.
   * @throws {Error} on an option out of range or unknown.
   */
  resolveSelfIntersections(mesh: Mesh, options?: ResolveSelfIntersectionsOptions): { mesh: Mesh; report: RepairStepReport };

  /**
   * A new closed manifold surface round what a surface encloses. For surfaces past mending:
   * soups, overlapping bodies, large holes. The new surface follows the winding number of the
   * input, or a distance to it with an offset. It has no data and no regions of the input
   * unless transfer_data is set. With local, only the places with defects are rebuilt and every
   * other cell stays as it is. See doc/wrap.md.
   * @throws {Error} on an option out of range or unknown.
   */
  wrap(mesh: Mesh, options?: WrapOptions): { mesh: Mesh; report: RepairStepReport };

  /**
   * Repair a surface in rounds of steps, with a diagnosis before and after. The steps repeat
   * while diagnose counts fewer defects and at most max_rounds times; a round that makes things
   * worse is taken back. With a fallback, what the rounds leave is wrapped, and that is kept
   * when it has fewer defects. See doc/repair.md.
   * @throws {Error} on an option out of range or unknown.
   */
  repairLadder(mesh: Mesh, options?: RepairLadderOptions): { mesh: Mesh; report: RepairLadderReport };

  /**
   * Every defect of a mesh in one report: its 2-D cells as they are stored, its volume
   * cells, its quality and a verdict. The mesh is not changed. See doc/diagnose.md.
   * @throws {Error} on an option out of range or unknown, a cell naming a point the mesh
   * does not have, or a coordinate that is not finite.
   */
  diagnose(mesh: Mesh, options?: DiagnoseOptions): DiagnoseReport;

  /**
   * Remesh a surface by approximated centroidal Voronoi diagram (ACVD)
   * clustering: replace its triangulation with a new, near-uniformly-sized,
   * well-shaped one at `numClusters` vertices. Unlike every other
   * resolution-changing operation, the output has NEW points and NEW
   * connectivity with no correspondence to the input — `point_data`,
   * `cell_data` and named regions are dropped, `field_data` is carried.
   *
   * `metric` is `"isotropic"` (default; area-weighted centroidal distance,
   * fast, rounds sharp features), `"quadric"` (Garland-Heckbert quadric
   * error, preserves sharp edges/corners at extra cost per candidate move),
   * or `"anisotropic"` (clusters shaped by a local curvature tensor —
   * elongated along low-curvature directions, compact across sharp ones —
   * see `maxAnisotropy`). `subdivide` defaults to automatic (`-1`): the
   * smallest count of uniform `refine` passes reaching `subsampleRatio`
   * items per cluster, capped at `maxSubdivide`; `0` disables subdivision.
   * `gradation` is the curvature-gradation exponent `gamma` in the item
   * weight `area * kappa^gamma` (`0.0`, the default, disables gradation
   * entirely and reproduces plain area weighting). `preserveBoundary`
   * (default `true`) detects the input's open boundary (if any), seeds it
   * before the interior, and emits a `line` dual cell along boundary edges
   * whose endpoints land in different clusters — a no-op on a closed mesh.
   * `maxAnisotropy` (default `4.0`, a measured value) is, under
   * `metric = "anisotropic"`, the maximum ratio between the two in-plane
   * target edge lengths a curvature tensor may request; `1.0` recovers the
   * isotropic shape exactly. Must be at least `1.0`, and an error to set
   * away from the default under any other metric.
   * `numIsolatedClusters` and `numNonManifoldVertices` are two distinct
   * causes of non-manifold output (disconnected clusters vs. "bowtie"
   * vertices) that repair could not fully fix; check both rather than
   * assuming.
   * @throws {Error} on a cluster count below 4 or above the subdivided
   *   input's vertex count, or on any block outside the surface scope (3D
   *   volume cells, higher-order cells, ragged polygon/polyhedron blocks).
   */
  remesh(
    mesh: Mesh,
    numClusters: number,
    subdivide?: number,
    subsampleRatio?: number,
    maxSubdivide?: number,
    maxIterations?: number,
    maxRepairPasses?: number,
    metric?: RemeshMetric,
    gradation?: number,
    preserveBoundary?: boolean,
    maxAnisotropy?: number,
  ): {
    mesh: Mesh;
    numClusters: number;
    numIterations: number;
    subdivideApplied: number;
    numIsolatedClusters: number;
    numNonManifoldVertices: number;
  };

  /**
   * Retetrahedralize a volume mesh (or a closed surface) at a caller-chosen
   * resolution by isosurface stuffing — the volumetric sibling of `remesh`.
   * Unlike `remesh`, this accepts a VOLUME mesh directly (its boundary is
   * extracted internally) as well as a closed surface. Same
   * no-correspondence-with-the-input output contract as `remesh`: new
   * points, new connectivity, `point_data`/`cell_data`/named regions
   * dropped, `field_data` carried.
   *
   * Exactly one of `resolution`/`cellSize` must be given, sizing a body-
   * centered cubic (BCC) lattice. `method` `'stuffing'` (the default) fills
   * the cut cells from the paper's stencils, so every dihedral angle lies
   * between 10.7 and 164.8 degrees and the boundary is closed and manifold;
   * `'cut'` (the default before v24.0.0) warps the lattice and cuts it, where
   * `warpFraction` trades a chance of non-manifold boundary edges
   * (`numNonManifoldEdges`) for better boundary tetrahedra. See doc/remesh_volume.md.
   * @throws {Error} when neither or both of `resolution`/`cellSize` are
   *   set, on a non-positive resolution/cell size, on a negative
   *   `warpFraction`, when the root lattice would exceed `maxCells`, when
   *   the cut output would exceed `maxTets`, and on any input the boundary
   *   extraction itself refuses.
   */
  remeshVolume(
    mesh: Mesh,
    resolution?: number[] | null,
    cellSize?: number,
    bounds?: number[] | null,
    padding?: number,
    paddingRelative?: number,
    maxCells?: number,
    maxTets?: number,
    warpFraction?: number,
    sign?: SdfSign,
    watertightCheck?: SdfWatertightCheck,
    method?: 'cut' | 'stuffing',
  ): {
    mesh: Mesh;
    numTets: number;
    numVerticesWarped: number;
    numTetsRejected: number;
    numNonManifoldEdges: number;
    numWarpRefused: number;
    minDihedral: number;
    maxDihedral: number;
  };

  /**
   * ODT-remesh a tetrahedral mesh: raise its worst element quality by
   * relocating vertices AND changing connectivity. `objective`
   * `'worst'` (the default) raises the least dihedral angle and never lowers
   * it (guarded ODT relocation, 2-3 flips, edge and multi-face removal over
   * rings of up to `maxRingSize` tets, worst-cell smoothing), and works on the
   * cavities of cells under `improveBelow` degrees when `insertVertices` or
   * `reconnect` is set; `'energy'` is
   * the ODT energy with scaled-Jacobian flips.
   * The genuine "ODT remeshing" sibling of `remeshVolume` (which generates a
   * fresh lattice mesh) and of `smooth` method `"odt"` (which only moves
   * points on fixed connectivity). Tet-only. The point set is invariant, so
   * point_data/field_data and Point regions carry; cell_data + Cell/Side
   * regions are dropped. With `preserveBoundary` the boundary surface is
   * exactly preserved. See doc/optimize_volume.md.
   * @throws {Error} when the mesh contains a non-`tetra` block or no tetra.
   */
  optimizeVolume(
    mesh: Mesh,
    maxIterations?: number,
    relocate?: boolean,
    flip?: boolean,
    preserveBoundary?: boolean,
    minImprovement?: number,
    objective?: 'worst' | 'energy',
    maxRingSize?: number,
    insertVertices?: boolean,
    reconnect?: boolean,
    improveBelow?: number,
  ): {
    mesh: Mesh;
    numFlips: number;
    num23Flips: number;
    num32Flips: number;
    numEdgeRemovals: number;
    numMultiFaceRemovals: number;
    numVerticesMoved: number;
    numWorstSmoothed: number;
    numTets: number;
    minQualityBefore: number;
    minQualityAfter: number;
    minDihedralBefore: number;
    minDihedralAfter: number;
    numInserted: number;
    numReconnected: number;
  };

  /**
   * Per-vertex mean (H) and Gaussian (K) curvature of a surface mesh -- the
   * signed distance's natural companion as a node feature. K is the angle
   * defect, H the cotangent Laplace-Beltrami operator. Writes
   * `curvature:mean`/`curvature:gaussian` point data, optionally
   * `curvature:area` and `curvature:principal`. `totalAngleDefect` is the
   * Gauss-Bonnet oracle: `2*pi*chi` exactly for a CLOSED surface (`4*pi` for
   * anything sphere-like), whatever the tessellation and whichever
   * `dualArea`. H's sign is orientation-dependent and K's is not, so check
   * `quality.inconsistentPairs` before trusting a sign. Never repairs its
   * input. See doc/curvature.md.
   * @throws {Error} on a non-surface input or an unknown region.
   */
  computeCurvature(
    mesh: Mesh,
    mean?: boolean,
    gaussian?: boolean,
    dualArea?: 'mixed-voronoi' | 'barycentric',
    includeBoundary?: boolean,
    recordArea?: boolean,
    recordPrincipal?: boolean,
    region?: string,
  ): {
    mesh: Mesh;
    numBoundary: number;
    numIsolated: number;
    numDegenerate: number;
    totalAngleDefect: number;
    quality: {
      boundaryEdges: number;
      nonManifoldEdges: number;
      inconsistentPairs: number;
      degenerateTriangles: number;
      watertight: boolean;
    };
  };

  /**
   * Point and cell normals of a surface mesh, optionally splitting vertices at
   * creases so every point carries exactly one normal. Writes `normals` as
   * point data `(n, 3)` and, with `cellNormals`, as cell data. A negative
   * `splitAngle` (the default) gives one smooth normal per point; a value in
   * `[0, 180]` duplicates points wherever the surface creases by more than that
   * many degrees, appending the copies after the original points (cells keep
   * their numbering). `weight` is `'angle'` or `'area'`. Never reorients: check
   * `quality.inconsistentPairs`. A volume block is refused naming
   * `extractSurface`, a higher-order one naming `convertCells`. See
   * doc/normals.md.
   * @throws {Error} on a non-surface input, an unknown region or weight, or a
   *   split angle above 180.
   */
  computeNormals(
    mesh: Mesh,
    pointNormals?: boolean,
    cellNormals?: boolean,
    weight?: 'angle' | 'area',
    splitAngle?: number,
    recordParentIds?: boolean,
    region?: string,
  ): {
    mesh: Mesh;
    numIsolated: number;
    numUndefined: number;
    numDegenerate: number;
    numSplitPoints: number;
    numAddedPoints: number;
    quality: SurfaceQualityInfo;
  };

  /**
   * Quality gate: score every cell and test the `require` thresholds (text
   * such as `'scaled_jacobian >= 0.2; aspect_ratio <= 5 @ 1%'`) plus the
   * inverted and degenerate cell counts (`maxInverted`/`maxDegenerate`,
   * default 0, negative disables). `summary` is the text both CLIs print. See
   * doc/mesh_quality.md.
   * @throws {Error} on a malformed specification or an unknown metric.
   */
  checkQuality(
    mesh: Mesh,
    require?: string,
    maxInverted?: number,
    maxDegenerate?: number,
  ): {
    passed: boolean;
    numCells: number;
    numInverted: number;
    numDegenerate: number;
    checks: Array<{
      name: string;
      metric: string;
      min: number;
      max: number;
      maxFraction: number;
      evaluated: number;
      violations: number;
      fraction: number;
      worst: number;
      worstCell: number;
      passed: boolean;
    }>;
    summary: string;
  };

  /**
   * The sharp, open, non-manifold and inconsistently wound edges of a surface
   * (or of a volume mesh's skin) as a mesh of `line` cells over the input's
   * points, with cell data `feature:kind` (1 feature, 2 boundary,
   * 3 non-manifold, 4 inconsistent) and `feature:angle` (degrees). The counts
   * cover the whole surface, selected or not. See doc/feature_edges.md.
   * @throws {Error} on an angle outside [0, 180] or an unknown region.
   */
  /**
   * Render a mesh into an RGBA frame with a deterministic software rasterizer: no
   * WebGL, so it works in a Node script or a server-side preview. Volume cells
   * are drawn through their boundary skin. See doc/tui.md.
   * @throws {Error} on an unknown option, an invalid value or an unknown array.
   */
  render(mesh: Mesh, options?: RenderOptions): RenderedFrame;
  /**
   * Render a mesh as terminal-cell text sized `cols` x `rows` (default 80 x 24).
   * The Kitty, iTerm2 and Sixel encodings are not exported here.
   */
  renderText(mesh: Mesh, options?: RenderOptions, text?: RenderTextOptions): string;
  /** Render a mesh and encode it as an RGBA PNG; `compress` 0 stores it uncompressed (default). */
  renderPng(mesh: Mesh, options?: RenderOptions, compress?: number): Uint8Array;
  featureEdges(
    mesh: Mesh,
    featureAngle?: number,
    feature?: boolean,
    boundary?: boolean,
    nonManifold?: boolean,
    inconsistent?: boolean,
    region?: string,
  ): {
    mesh: Mesh;
    numFeature: number;
    numBoundary: number;
    numNonManifold: number;
    numInconsistent: number;
  };

  /**
   * Split a surface into smooth patches by region growing, bounded by its
   * feature edges. The mesh comes back unchanged plus cell data
   * `segment:patch` (-1 off the surface), field data `segment:adjacency`
   * (rows `[a, b, sharedEdges]`) and one cell region per patch,
   * `<prefix>:<k>`. `method: 'primitive'` (v17.9.0) ends a patch where the
   * surface its facets lie on changes, at `tolerance` (relative to the
   * diagonal), so a fillet comes apart from its tangent planes. See
   * doc/segment.md.
   * @throws {Error} on an option out of range, an unknown region or a volume block.
   */
  segment(
    mesh: Mesh,
    featureAngle?: number,
    normalTolerance?: number,
    curvatureTolerance?: number,
    minPatchCells?: number,
    region?: string,
    prefix?: string,
    method?: 'angle' | 'primitive',
    tolerance?: number,
  ): {
    mesh: Mesh;
    numPatches: number;
    numMerged: number;
    numFeatureEdges: number;
    numBoundaryEdges: number;
    numNonManifoldEdges: number;
  };

  /**
   * Fit a plane, sphere, cylinder, cone or torus to each patch of a surface
   * (the first accepted in that order, or none). The mesh comes back unchanged
   * plus cell data `fit:type`, `fit:rms`, `fit:max` and per-patch field data
   * `fit:patch_*`; `patchData = ''` fits the whole surface. See
   * doc/fit_primitives.md.
   * @throws {Error} on a bad option, an unknown type or a missing label array.
   */
  fitPrimitives(
    mesh: Mesh,
    patchData?: string,
    tolerance?: number,
    relative?: boolean,
    minInlierFraction?: number,
    types?: Array<'plane' | 'sphere' | 'cylinder' | 'cone' | 'torus'>,
    maxIterations?: number,
    options?: {
      /** Fit this named cell region as one patch (roadmap 7.1.1). */
      region?: string;
      /** Grow and fit a feature from the facet nearest each point. */
      seeds?: Array<[number, number, number]>;
      /** Seed growth: edges sharper than this are not crossed (default 30). */
      featureAngle?: number;
      /** Seed growth: rim faces turning more from the fit are peeled (default 15). */
      rimAngle?: number;
      /** Seed growth: the cell region written (default `fit:feature`). */
      outputRegion?: string;
      /** Sigma trimming (roadmap 7.1.2; default `auto`). */
      usedPoints?: 'auto' | 'all' | '3sigma' | '2sigma' | '1sigma';
      /** Roadmap 7.1.4: the reference planes, spheres and cylinders are refitted under. */
      criterion?: 'least_squares' | 'minimum_zone' | 'min_circumscribed' | 'max_inscribed';
    },
  ): {
    mesh: Mesh;
    numPatches: number;
    numPlane: number;
    numSphere: number;
    numCylinder: number;
    numCone: number;
    numTorus: number;
    numUnfitted: number;
    numFeatureCells: number;
    warnings: string[];
  };

  /**
   * Build a CAD solid from the fitted patches of a closed skin (normally the
   * output of `segment` then `fitPrimitives`): planes, spheres, cylinders,
   * cones and tori, fillets and blends, threads and freeform B-spline faces,
   * sewn and checked by OpenCASCADE, optionally written as STEP to
   * `stepPath` on the virtual FS. The lean artifact (and `backend: 'native'`)
   * runs the kernel-free backend instead (v17.9.0): the fitted patches become
   * analytic STEP faces, the rest coplanar polygons, and `mesh` is the skin
   * itself. See doc/fit_cad.md.
   * @throws {Error} with `backend: 'occt'` in the lean artifact (naming
   *   `{full: true}`), on a bad option, or on a skin that is not closed.
   */
  fitCad(mesh: Mesh, options?: FitCadOptions): FitCadResult;

  /**
   * Refine the `segment:patch` labels of a surface (the output of `segment`)
   * by variational shape approximation (v17.11.0): patch boundaries move,
   * freeform patches are split by seeded RANSAC and neighbours one primitive
   * explains are merged, until a plane, sphere, cylinder, cone or torus
   * explains each patch within `tolerance` where one can. Points,
   * connectivity and block order are untouched; `segment:patch`, the patch
   * regions and the `fit:*` data are rewritten and `refine:*` field data
   * added. Needs no OpenCASCADE: both artifacts carry it. Deterministic for a
   * seed on every thread count.
   * @throws {Error} without `segment:patch`, on an unknown key or an option
   *   out of range (`ransacSeed` beyond 2^53 included), or on a volume block.
   */
  refinePatches(mesh: Mesh, options?: RefinePatchesOptions): RefinePatchesResult;

  /**
   * Refine every patch (every face surface of a B-rep) of a NURBS model
   * exactly: degree elevation by `elevate`, then knot insertion splitting each
   * knot span in `subdivisions` parts (a number, or one per direction; an
   * `mfem` model refines every direction alike). `info` is the side channel
   * of `readMeshSelective(path, {info: true})` for an MFEM NURBS mesh or a
   * CAD JSON file. Returns the refined model sampled (`sampleSubdivisions`
   * cells per span, 0 automatic) and the refined model, which `writeMesh`
   * writes back with the mesh. The geometry, the fields and a trimmed face's
   * trimming loops do not change. See doc/iga.md.
   * @throws {Error} on a bad option, a non-NURBS info or an inconsistent model.
   */
  igaRefine(
    info: MfemInfo | CadJsonInfo,
    options?: IgaOptions & {
      subdivisions?: number | number[];
      elevate?: number | number[];
    },
  ): { mesh: Mesh; info: MfemInfo | CadJsonInfo };

  /** Sample a NURBS model into Lagrange cells; see `igaRefine`. */
  igaSample(
    info: MfemInfo | CadJsonInfo,
    options?: IgaOptions,
  ): { mesh: Mesh; info: MfemInfo | CadJsonInfo };

  /**
   * The point of patch `patch` (0-based) of an MFEM NURBS model closest to
   * each query point (`points`: `spaceDim` numbers per point, flat), for a
   * curve or a surface, rational or not. A point beyond the patch's edge lands
   * on the edge; a volume and a B-rep are refused.
   */
  igaClosestPoint(
    info: MfemInfo,
    patch: number,
    points: ArrayLike<number>,
  ): {
    paramDim: number;
    spaceDim: number;
    params: Float64Array;
    points: Float64Array;
    distances: Float64Array;
  };

  /**
   * Remove knots from one patch of an MFEM NURBS model (The NURBS Book's
   * A5.8): interior knots of `direction` (0-based) go while the geometry and
   * the NURBS fields move by at most `tolerance` (0 removes only what is
   * exact up to rounding, which undoes a knot insertion). `knots` lists the
   * values to remove, one copy per entry (default: every copy of every
   * interior knot). The reduced model is sampled again; `report` lists, per
   * distinct knot value, the copies asked for and removed. A B-rep and a
   * model whose patch topology joins several patches are refused.
   */
  igaRemoveKnots(
    info: MfemInfo,
    options?: {
      direction?: number;
      knots?: ArrayLike<number>;
      tolerance?: number;
      patch?: number;
      sampleSubdivisions?: number;
    },
  ): {
    mesh: Mesh;
    info: MfemInfo;
    report: {
      knots: number[];
      requested: number[];
      removed: number[];
      numRemoved: number;
    };
  };

  /**
   * Bezier extraction of patch `patch` (0-based) of an MFEM NURBS model: every
   * interior knot raised to multiplicity p and the net cut at its knot spans
   * into one `VTK_BEZIER_CURVE`, `VTK_BEZIER_QUADRILATERAL` or
   * `VTK_BEZIER_HEXAHEDRON` cell per span product, (p+1)^d unshared points
   * each, with the cell data `HigherOrderDegrees`, `iga:patch` and `iga:span`
   * and, for a rational patch, the point data `RationalWeights`. A patch with
   * unequal degrees is refused (raise them with `igaRefine` first), as is a
   * B-rep.
   */
  igaBezierExtract(info: MfemInfo, patch?: number): Mesh;

  /**
   * Triangulate the faces of a B-rep (`readMeshSelective(path, {info:
   * true}).info` of a CAD JSON file, or STEP/IGES in the full artifact) into
   * one conforming surface mesh with edges of about `targetSize`, with no CAD
   * kernel: every edge is sampled once and shared by its faces. A face that
   * cannot be meshed is listed in `faces` with its status and reason, never
   * meshed wrong; `strict` throws instead. See doc/mesh_cad.md.
   * @throws {Error} on a bad option or an info object that is not a B-rep.
   */
  meshCadSurface(info: CadJsonInfo, options: MeshCadSurfaceOptions): MeshCadSurfaceResult;

  /**
   * Move every point of `mesh` onto the CAD face or edge its cells name
   * (`cad:face` on triangles and quads, `cad:edge` on lines, as
   * `meshCadSurface` writes them) of the B-rep `info` (roadmap 6.10.1): a
   * point on one edge's lines onto that edge, on two or more (a corner) onto
   * the lowest, a point whose cells name one face onto its surface (Newton
   * point inversion); a point on two faces and no edge stays. A projection
   * outside its face's trims is kept and listed in `outsideTrim`.
   * @throws {Error} on a mesh with no face cell data, an index out of range or
   * an info object that is not a B-rep.
   */
  projectToCad(mesh: Mesh, info: CadJsonInfo, options?: ProjectToCadOptions): ProjectToCadResult;

  /**
   * Grow prismatic boundary layers from a triangle and quad surface (roadmap
   * 6.9): wedges from triangles and hexahedra from quads along each point's
   * most normal normal, stopped before they collide, the points of a folding
   * cell shrunk and then collapsed into pyramids and tetrahedra; the wall and
   * the cap come out as faces with `boundary_layer:layer` cell data.
   * @throws {Error} on a bad option or a surface that is not triangles and
   * quads, manifold and consistently oriented.
   */
  boundaryLayer(mesh: Mesh, options: BoundaryLayerOptions): BoundaryLayerResult;

  /**
   * Sweep a surface's triangles and quads into wedges and hexahedra (or, with
   * no 2-D cells, its lines into quads) along a vector, in layers (roadmap
   * 3.1.2): the swept cells only, with side regions `bottom`, `top` and
   * `side`.
   * @throws {Error} on a bad option, a face or line parallel to the
   * direction, higher-order or volume cells, or an exceeded budget.
   */
  extrude(mesh: Mesh, options?: ExtrudeOptions): SweepResult;

  /**
   * Sweep a surface (or a curve) around an axis (roadmap 3.1.3); points on
   * the axis stay put and the cells around them collapse. Side regions
   * `start`, `end` (a partial turn) and `side`.
   * @throws {Error} on a bad option, a face that crosses the axis or turns
   * within its own plane, or an exceeded budget.
   */
  revolve(mesh: Mesh, options?: RevolveOptions): SweepResult;

  /**
   * Reflect a mesh across a plane, every cell right side out (roadmap
   * 3.2.5); with `keepOriginal` the input followed by its image.
   * @throws {Error} on a zero normal, a bad tolerance or a cell type with no
   * orientation flip.
   */
  mirror(mesh: Mesh, options?: MirrorOptions): MirrorResult;

  /**
   * Write one named region of points, cells or sides chosen by a box, plane,
   * sphere, data or quality threshold, component, or a patch grown from a seed
   * (doc/select.md); the mesh is otherwise unchanged.
   * @throws {Error} on an empty name, no criterion, an unknown array or metric.
   */
  selectRegion(mesh: Mesh, name: string, options?: SelectRegionOptions): SelectRegionResult;

  /**
   * Where a surface intersects itself, or (`options.other`) where two
   * surfaces interpenetrate or touch, by exact triangle-triangle tests
   * (roadmap 3.1.2).
   * @throws {Error} on a volume, polyhedron or higher-order block, or an unknown region.
   */
  findIntersections(mesh: Mesh, options?: FindIntersectionsOptions): FindIntersectionsResult;

  /**
   * Wall thickness or clearance per facet, by a ray from each cell's
   * centroid along its normal (roadmap 3.1.4).
   * @throws {Error} on a volume, polyhedron or higher-order block, an unknown
   * region or direction, or a negative distance.
   */
  thickness(mesh: Mesh, options?: ThicknessOptions): ThicknessResult;

  /**
   * Signed deviation of every scan point from a reference surface (positive
   * outside it) or a fitted primitive, and its statistics (roadmap 7.4).
   * @throws {Error} on a bad option, a volume or higher-order reference block,
   * or an unknown region or primitive type.
   */
  deviation(scan: Mesh, options?: DeviationOptions): DeviationResult;

  /**
   * The connected excess and missing-material regions beyond +-tolerance of
   * a measured surface, written as named cell regions (roadmap 7.4.3).
   * @throws {Error} on a bad option, a missing field or a volume block.
   */
  deviationRegions(mesh: Mesh, options: DeviationRegionsOptions): DeviationRegionsResult;

  /**
   * A copy of a measured surface with each point displaced along its normal
   * by a scaled, clamped, smoothed deviation (roadmap 7.4.4).
   * @throws {Error} on a missing field or a bad option.
   */
  exaggerate(mesh: Mesh, options?: ExaggerateOptions): ExaggerateResult;

  /**
   * Bake a field into UInt8 red, green and blue data through a colormap
   * (roadmap 7.4.4).
   * @throws {Error} on a missing field, an unknown colormap or a bad option.
   */
  colorize(mesh: Mesh, options: ColorizeOptions): ColorizeResult;
  bakeTexture(mesh: Mesh, options: { array: string; width?: number; height?: number; cmap?: string; vmin?: number; vmax?: number; component?: number }): { mesh: Mesh; image: Uint8ClampedArray; width: number; height: number; vmin: number; vmax: number; coveredPixels: number; warnings: string[] };

  /**
   * Fill a closed, manifold, consistently oriented triangle surface with
   * tetrahedra (roadmap 6.7). The full artifact carries Netgen
   * (`hasNetgen()` is true), so `"auto"` keeps the surface's triangles
   * there; the lean one does not, so `"auto"` is the native octree backend:
   * isosurface stuffing whose boundary is fitted to the surface within
   * `hausdorffToSurface` (`boundaryPreserved` false), with a warning saying so.
   * @throws {Error} for `backend: "netgen"` in the lean artifact, naming the full one;
   * on a bad option or an open, non-manifold or misoriented surface by name.
   */
  tetrahedralize(mesh: Mesh, options?: TetrahedralizeOptions): TetrahedralizeResult;

  /**
   * Evaluate patch `patch` (0-based; the face of a B-rep) at `params`, a flat
   * array with the parametric dimension's worth of numbers per point.
   * `derivatives: 1` adds the first derivatives (`(N, d, spaceDim)`) and the
   * unit normals of a surface in 3-D; `derivatives: 2` also the symmetric
   * second derivatives `secondDerivatives` (`(N, d, d, spaceDim)`); a B-rep
   * face also reports `inside`
   * (1 where its trimming loops contain the point).
   */
  igaEvaluate(
    info: MfemInfo | CadJsonInfo,
    patch: number,
    params: ArrayLike<number>,
    options?: { derivatives?: 0 | 1 | 2; trimSamples?: number },
  ): {
    spaceDim: number;
    points: Float64Array;
    fields: Float64Array[];
    fieldComponents: number[];
    derivatives?: Float64Array;
    normals?: Float64Array;
    secondDerivatives?: Float64Array;
    inside?: Uint8Array;
  };

  /**
   * Isoparametric tessellation of curved (quadratic) cells: every
   * `triangle6`, `quad8`, `quad9`, `tetra10` and `hexahedron27` cell is sampled
   * on a reference lattice and mapped through its own shape functions, curved
   * surface cells becoming one `triangle` block and curved volume cells one
   * `tetra` block; every other cell passes through unchanged. `levels` is
   * divisions per axis for `quad8`/`quad9`/`hexahedron27` and recursive splits
   * (`2^levels` divisions per edge) for `triangle6`/`tetra10`; `curved = false`
   * passes every cell through. The output carries `tessellate:source_point`
   * (point data, -1 for a new point), `tessellate:source_cell` and
   * `tessellate:sub_index` (cell data); `fields` interpolates point data and
   * copies cell data onto the children, and `recordStencil` adds
   * `tessellate:stencil`/`tessellate:weights` (`(P, 27)` point data). Facet
   * counts are over the output `tetra` block: `numFacetsWithBadCount` is 0
   * for a conforming tessellation. See doc/tessellation.md.
   * @throws {Error} on `levels` outside 0..20 or not an integer, or a point
   *   data array whose row count is not the number of points.
   */
  tessellate(
    mesh: Mesh,
    levels?: number,
    curved?: boolean,
    fields?: boolean,
    recordStencil?: boolean,
  ): {
    mesh: Mesh;
    numSourcePoints: number;
    numSourceCells: number;
    numCurvedSourceCells: number;
    numPassThroughSourceCells: number;
    numPoints: number;
    numCells: number;
    numBoundaryFacets: number;
    numInteriorFacets: number;
    numFacetsWithBadCount: number;
  };

  /**
   * The (sampled) Hausdorff distance between the surfaces of two meshes; a
   * volume mesh contributes its skin. `faceSamples = s > 0` also samples the
   * centroids of the `s*s` sub-triangles of every triangle (vertices alone
   * give a lower bound). See doc/hausdorff.md.
   * @throws {Error} when a mesh has no surface triangles.
   */
  hausdorffDistance(
    a: Mesh,
    b: Mesh,
    faceSamples?: number,
    regionA?: string,
    regionB?: string,
  ): {
    distance: number;
    aToB: number;
    bToA: number;
    meanAToB: number;
    rmsAToB: number;
    meanBToA: number;
    rmsBToA: number;
    numSamplesA: number;
    numSamplesB: number;
    worstPointA: Float64Array;
    worstPointB: Float64Array;
  };

  /**
   * Remove outliers from, and thin, a point cloud: up to four steps in this
   * order, each seeing the points the one before kept -- statistical outlier
   * removal (`statisticalK` neighbours, `stdRatio` standard deviations above
   * the mean), radius outlier removal (`radius`, `minNeighbors`), voxel thinning
   * (`voxelSize`: one real point per cube, the one nearest its mean) and
   * Poisson-disk thinning (`minDistance`, greedy in index order). A step is off
   * at 0 and at least one must be on. `pointMap` holds each output point's
   * 0-based input point. See doc/filter_points.md.
   * @throws {Error} on a negative or non-finite parameter, no step enabled, or a
   *   voxel size too small for the cloud's extent.
   */
  filterPoints(
    mesh: Mesh,
    options?: {
      statisticalK?: number;
      stdRatio?: number;
      radius?: number;
      minNeighbors?: number;
      voxelSize?: number;
      minDistance?: number;
      voxelMode?: "nearest" | "average";
    },
  ): {
    mesh: Mesh;
    pointMap: Int32Array;
    numRemoved: { statistical: number; radius: number; voxel: number; poisson: number };
    warnings: string[];
  };

  /**
   * An embedded Model Context Protocol server: the mesh operations as tools an
   * AI agent calls with JSON-RPC messages, on MEMFS paths. `handle` answers one
   * message (text, or the parsed object) as JSON text, or `null` for a
   * notification; what carries the messages is yours. `root` is a directory no
   * path may leave, `tools` the built-in tools to offer (all by default),
   * `cacheBytes` the meshes kept between calls (0 none, negative 512 MiB).
   * `addTool` offers a synchronous function of your own: it takes the call's
   * arguments and returns a JSON-serializable result, and what it throws is the
   * tool's error. Call `free()` when done. See doc/mcp.md.
   * @throws {Error} on an unknown tool, a root that is not a directory, or a
   *   tool name already taken.
   */
  createMcpServer(options?: {
    root?: string;
    tools?: string[];
    cacheBytes?: number;
    name?: string;
    version?: string;
    instructions?: string;
  }): {
    handle(message: string | object): string | null;
    addTool(
      name: string,
      description: string,
      schema: object | null,
      run: (args: Record<string, unknown>) => unknown,
    ): void;
    free(): void;
  };

  /**
   * A reusable surface query handle (roadmap 9.3.2): the surface's triangle
   * soup and hierarchies built once, queried many times. Call `free()` when
   * done. See doc/ray_queries.md.
   */
  createSurfaceQuery(mesh: Mesh, region?: string): {
    numTriangles: number;
    castRays(
      origins: Float64Array | number[],
      directions: Float64Array | number[],
      maxDistance?: number,
      allHits?: boolean,
    ): {
      hit: Int32Array;
      distance: Float64Array;
      point: Float64Array;
      normal: Float64Array;
      cell: Int32Array;
      numHits: number;
      rayOffset?: Int32Array;
    };
    closestPoints(points: Float64Array | number[]): {
      point: Float64Array;
      distance: Float64Array;
      cell: Int32Array;
    };
    free(): void;
  };

  /**
   * Loop or Catmull-Clark subdivision with Hoppe crease and boundary rules
   * (roadmap 9.2). See doc/subdivide_surface.md.
   */
  subdivideSurface(
    mesh: Mesh,
    options?: {
      scheme?: "loop" | "catmull_clark";
      levels?: number;
      creaseAngle?: number;
      preserveBoundary?: boolean;
      interpolatePointData?: boolean;
      recordParentIds?: boolean;
    },
  ): { mesh: Mesh; numCreaseEdges: number; numBoundaryEdges: number; warnings: string[] };

  /**
   * Convert every declared field (`field_data["meshio:unit:<array>"]`) and the
   * points to a consistent unit system (roadmap 9.10.1). See doc/units.md.
   */
  convertUnits(
    mesh: Mesh,
    options?: { system?: "SI" | "mm-t-s" | "mm-kg-ms" | "cm-g-s" | "mm-g-ms"; strict?: boolean },
  ): { mesh: Mesh; numArraysConverted: number; warnings: string[] };

  /** The mesh with `array`'s physical unit declared from a unit name. */
  setFieldUnit(mesh: Mesh, array: string, unit: string): Mesh;

  /** `[scale_to_SI, m, kg, s, K, A, mol, cd]` of `array`, or null when undeclared. */
  fieldUnit(mesh: Mesh, array: string): number[] | null;

  /** The CRS the mesh records (`field_data["meshio:crs"]`), "" when none. */
  meshCrs(mesh: Mesh): string;

  /** The mesh with `crs` (`"EPSG:<code>"` or WKT2) recorded as its CRS. */
  setMeshCrs(mesh: Mesh, crs: string): Mesh;

  /**
   * A watertight surface boolean through the registered provider (roadmap
   * 9.1); throws when none is registered (`hasBooleanProvider()`). The
   * default artifact has none. See doc/mesh_boolean.md.
   */
  meshBoolean(
    a: Mesh,
    b: Mesh,
    options?: { op?: "union" | "difference" | "intersection"; backend?: string },
  ): { mesh: Mesh; backend: string; numTriangles: number };

  /** Whether a surface boolean provider is registered. */
  hasBooleanProvider(): boolean;

  /** The single-mesh `undoGreen` (roadmap 9.6.1), from the fine mesh's hierarchy. */
  undoGreenFine(fine: Mesh): { mesh: Mesh; numGroupsUndone: number; numCellsRemoved: number };

  /** The names of every registered graph partitioner, sorted. */
  graphPartitionerNames(): string[];

  /**
   * Select a fixed count of points from a point cloud or mesh (roadmap 9.9.2).
   */
  subsamplePoints(
    mesh: Mesh,
    options: {
      count: number;
      method?: "farthest" | "grid" | "random";
      seed?: number;
      start?: number;
      bounds?: number[];
      maxCells?: number;
      recordIds?: boolean;
    },
  ): {
    mesh: Mesh;
    pointMap: Int32Array;
    warnings: string[];
  };

  /**
   * The nearest surface hit of a batch of rays. `origins` is a flat
   * `[x, y, z, ...]` array; `directions` is one `[x, y, z]` for every ray or
   * one per ray (not necessarily unit vectors). Hits need `0 < t <= maxDistance`
   * (`0` for no limit); `region` restricts the surface to a cell region.
   * `cell` is the 0-based input cell hit, -1 on a miss; `distance`, `point`
   * and `normal` are `NaN` on a miss. See doc/ray_queries.md.
   * @throws {Error} on a zero direction, a volume mesh, an unknown region or a
   *   mesh with no surface cell.
   */
  castRays(
    mesh: Mesh,
    origins: Float64Array | number[],
    directions: Float64Array | number[],
    maxDistance?: number,
    region?: string,
    allHits?: boolean,
  ): {
    hit: Int32Array;
    distance: Float64Array;
    point: Float64Array;
    normal: Float64Array;
    cell: Int32Array;
    numHits: number;
    rayOffset?: Int32Array;
  };

  /**
   * The cell of `mesh` containing each point of the flat `[x, y, z, ...]`
   * array `points` (volume meshes and planar triangle meshes). `cell` is the
   * 0-based input cell (-1 outside), `nodes` four 0-based point ids per point
   * (-1 for none or padding) and `barycentric` four weights per point. See
   * doc/ray_queries.md.
   * @throws {Error} on a negative tolerance or a mesh with no tetrahedron or
   *   triangle after simplexification.
   */
  locatePoints(
    mesh: Mesh,
    points: Float64Array | number[],
    tolerance?: number,
  ): {
    cell: Int32Array;
    nodes: Int32Array;
    barycentric: Float64Array;
    numLocated: number;
  };

  /**
   * Mass, centre of mass and inertia of a body: the volume cells of `mesh`, the
   * body a closed triangle or polygon surface encloses, or (with
   * `thickness > 0`) a shell. `densityArray` names a scalar cell array of
   * per-cell densities; `region` restricts the total to a cell region;
   * `about` is `'centroid'` (default) or `'origin'`. See doc/mass_properties.md.
   * @throws {Error} on an open surface without a thickness, an unknown region
   *   or array, a non-finite density, or nothing to integrate.
   */
  massProperties(
    mesh: Mesh,
    density?: number,
    densityArray?: string,
    region?: string,
    thickness?: number,
    about?: 'centroid' | 'origin',
  ): {
    kind: 'solid' | 'shell';
    total: MassPropertiesEntry;
    regions: MassPropertiesEntry[];
    warnings: string[];
  };

  /**
   * Apply region edits, in order, to a copy of `mesh` (points, cells and data
   * untouched): `union`, `intersection`, `difference` (two or more inputs of
   * one kind, result named `output`), `rename`, `retag` (`tag`/`dim`) and
   * `delete`. An input names exactly one region; pin `kind`/`dim`/`tag` when a
   * name is shared. See doc/regions.md.
   * @throws {Error} on a missing or ambiguous region, mixed kinds, or a result
   *   that would replace an unrelated region.
   */
  editRegions(mesh: Mesh, edits: RegionEdit | RegionEdit[]): Mesh;

  /** Return conforming facets shared by Cell regions (or cell blocks when needed). */
  regionAdjacency(mesh: Mesh, regions?: Array<string | RegionSelector>): Mesh;

  /** Find conforming or proximity-matched facets; side entries are (cell, local facet). */
  findInterface(
    meshA: Mesh,
    regionA: string | RegionSelector,
    regionB: string | RegionSelector,
    options?: {
      meshB?: Mesh;
      mode?: "conforming" | "proximity";
      master?: "a" | "b";
      gapTolerance?: number;
      angleTolerance?: number;
      overlapTolerance?: number;
    },
  ): {
    mesh: Mesh;
    report: {
      numPairs: number;
      area: number;
      maxGap: number;
      unmatchedA: number;
      unmatchedB: number;
      sideA: Array<[number, number]>;
      sideB: Array<[number, number]>;
    };
  };

  /** Project a Point region onto Cell-region facets. */
  contactPairs(
    slaveMesh: Mesh,
    slavePoints: string | RegionSelector,
    masterCells: string | RegionSelector,
    options?: { masterMesh?: Mesh; tolerance?: number; requireComplete?: boolean },
  ): {
    slavePoint: Int32Array;
    masterCell: Int32Array;
    masterFacet: Int32Array;
    masterSubfacet: Int32Array;
    localCoordinates: Float64Array;
    closestPoint: Float64Array;
    gap: Float64Array;
    normal: Float64Array;
    unmatched: Int32Array;
  };

  /** Split a mesh along a Side region, optionally inserting cohesive cells. */
  splitInterface(
    mesh: Mesh,
    side: string | RegionSelector,
    options?: { addCohesive?: boolean },
  ): { mesh: Mesh; report: { numDuplicatedPoints: number; numCohesiveCells: number } };

  /**
   * The mesh's graph in compressed-sparse-row form (0-based): the neighbours
   * of vertex `i` are `indices[indptr[i] .. indptr[i + 1])`, ascending, each
   * undirected edge stored both ways. `kind` is `'node'` (nodes joined by a
   * cell edge, the default), `'clique'` (nodes sharing a cell: the FEM
   * sparsity pattern) or `'cell'` (cells sharing a facet, numbered
   * block-major). See doc/adjacency.md.
   * @throws {Error} on an unknown kind, or past 2^31 entries.
   */
  adjacency(
    mesh: Mesh,
    kind?: 'node' | 'clique' | 'cell',
  ): { indptr: Int32Array; indices: Int32Array };

  /**
   * The mesh's graph and `numLevels` coarsenings of it (default 3), the finest
   * first. `coarsening` is `'bistride'` (the default: every other breadth-first
   * level of each component), `'decimate'` (triangle meshes, to `ratio` of the
   * triangles) or `'agglomerate'` (groups of cells). See doc/proximity_graphs.md.
   * @throws {Error} on a level too small to connect, or past 2^31 entries.
   */
  multiscaleGraph(mesh: Mesh, options?: MultiscaleGraphOptions): MultiscaleGraph;

  /**
   * Writes the mesh's `kind` graph to `path` (in `FS`) as a METIS
   * (`'metis'`, `.graph`) or Scotch (`'scotch'`, `.grf`) graph file; the
   * format defaults to the extension's. See doc/adjacency.md.
   */
  writeGraph(
    mesh: Mesh,
    path: string,
    kind?: 'node' | 'clique' | 'cell',
    format?: 'metis' | 'scotch',
  ): { format: string; numVertices: number; numEdges: number; maxDegree: number };

  /**
   * The master node each node of the `slave` region maps onto under the
   * row-major 4x4 affine `matrix` (16 numbers), within `atol`. `slave` is
   * ascending and `master` aligned with it (0-based point ids). See
   * doc/periodic.md.
   * @throws {Error} on a master claimed twice or, with `requireComplete`, an
   *   unmatched slave node.
   */
  matchPeriodicNodes(
    mesh: Mesh,
    slave: string | RegionSelector,
    master: string | RegionSelector,
    matrix: ArrayLike<number>,
    atol?: number,
    requireComplete?: boolean,
  ): {
    slave: Int32Array;
    master: Int32Array;
    unmatched: Int32Array;
    numFixed: number;
    maxResidual: number;
  };

  /**
   * Surface repair beyond `clean`: weld (opt-in) -> triangulate -> split
   * bowties -> orient by the topological half-edge rule per connected
   * component -> fan-fill boundary loops of at most `maxHoleEdges` edges,
   * wound to agree with the surrounding surface -> orient closed components
   * outward. Lower-dimensional blocks ride along; fill triangles land in one
   * trailing `triangle` block. Non-manifold EDGES are counted, never split.
   * See doc/repair.md.
   * @throws {Error} on a volume or higher-order input (naming the fix).
   */
  repair(
    mesh: Mesh,
    fixOrientation?: boolean,
    orientOutward?: boolean,
    fillHoles?: boolean,
    splitNonManifold?: boolean,
    maxHoleEdges?: number,
    weldTolerance?: number,
    recordProvenance?: boolean,
    fillStyle?: 'fan' | 'flat' | 'curved',
    /** In place of the two orientation flags; 'outward' also turns a cavity's wall inward. */
    orient?: '' | 'none' | 'consistent' | 'outward',
    /** Leave holes above this fraction of the bounding-box diagonal open; 0 for no limit. */
    maxHoleSize?: number,
    /** Let 'flat' and 'curved' patches add points. */
    refine?: boolean,
  ): {
    mesh: Mesh;
    qualityBefore: SurfaceQualityInfo;
    qualityAfter: SurfaceQualityInfo;
    numFlipped: number;
    numComponents: number;
    largestComponent: number;
    numOrientedOutward: number;
    numUnorientable: number;
    numVerticesSplit: number;
    numHolesDetected: number;
    numHolesFilled: number;
    numHolesSkipped: number;
    numFacesAdded: number;
    numPointsAdded: number;
    pointsWelded: number;
  };

  /**
   * Project every (selected) point of `mesh` onto the surface of `target`:
   * `x' = x + w (p + offset n - x)`, one projection, no iteration. Every
   * point of the source moves whatever cells it carries; only the target must
   * be a surface. The offset goes along the hit FEATURE's pseudonormal (the
   * bisector at a crease), not the selected triangle's normal. `weights`
   * names a point-data array on the source. See doc/shrinkwrap.md.
   * @throws {Error} on an unusable target, region or weights array.
   */
  shrinkwrap(
    mesh: Mesh,
    target: Mesh,
    offset?: number,
    maxDistance?: number,
    weights?: string,
    targetRegion?: string,
    normalWeight?: 'angle' | 'area',
    recordDistance?: boolean,
    recordClosestCell?: boolean,
  ): {
    mesh: Mesh;
    quality: SurfaceQualityInfo;
    numProjected: number;
    numMissed: number;
    numSkipped: number;
    maxDisplacement: number;
  };

  /**
   * The metric toolbox: intersect the metric fields `arrays` (point data, 6
   * components in 3-D or 3 in 2-D), normalise to `targetVertices`, clamp to
   * `[hmin, hmax]` and grade, into point data `output`. See doc/metric.md.
   * @throws {Error} on a missing or misshapen field, or bad options.
   */
  /**
   * Remesh a tetrahedral mesh to a graded isotropic size field: collapse,
   * split, swap and smooth under a bound on how far the boundary moves,
   * keeping corners, ridges, materials, regions and boundary tags. Every edit
   * is guarded by exact orientation tests and a quality floor. Tet-only. See
   * doc/adapt_volume.md.
   * @throws {Error} on a non-tetra block, a tangled mesh or a bad option.
   */
  adaptVolume(
    mesh: Mesh,
    options?: {
      hmin?: number;
      hmax?: number;
      hgrad?: number;
      hausd?: number;
      hausdRelative?: boolean;
      sizeArray?: string;
      curvatureSizing?: boolean;
      featureAngle?: number;
      cornerAngle?: number;
      maxNormalDeviation?: number;
      preserveBoundary?: boolean;
      preserveFeatures?: boolean;
      qualityMetric?: 'min_dihedral' | 'mean_ratio' | 'amips';
      qualityMin?: number;
      maxIterations?: number;
      targetMinDihedral?: number;
      collapse?: boolean;
      split?: boolean;
      swap?: boolean;
      smooth?: boolean;
      boundarySizing?: 'input' | 'geometry';
      /** Insert a point inside the cavity of a cell under `improveBelow` (false). */
      insertVertices?: boolean;
      /** Re-tetrahedralize the cavity of such a cell without a point (false). */
      reconnect?: boolean;
      /** Degrees; 0 takes `targetMinDihedral`. */
      improveBelow?: number;
    },
  ): {
    mesh: Mesh;
    numTetsBefore: number;
    numTetsAfter: number;
    numPointsBefore: number;
    numPointsAfter: number;
    numCollapsed: number;
    numSplit: number;
    numSwapped: number;
    numSmoothed: number;
    numInserted: number;
    numReconnected: number;
    numRejectedByLink: number;
    numRejectedByInversion: number;
    numRejectedByQuality: number;
    numRejectedByLength: number;
    numRejectedByClass: number;
    numRejectedByHausdorff: number;
    numRejectedByNormal: number;
    minDihedralBefore: number;
    minDihedralAfter: number;
    maxDihedralBefore: number;
    maxDihedralAfter: number;
    meanQualityBefore: number;
    meanQualityAfter: number;
    maxBoundaryDeviation: number;
    hmin: number;
    hmax: number;
    hausd: number;
    volumeBefore: number;
    volumeAfter: number;
    numCorners: number;
    numRidgeVertices: number;
    numChains: number;
    numPatches: number;
    iterations: number;
    warnings: string[];
  };

  /**
   * Remesh a surface (triangles, quadrilaterals or polygons in, triangles out)
   * to a graded size field while staying within `hausd` of it: collapse, split,
   * swap and smooth, keeping corners, ridges, materials, regions and the rim.
   * See doc/adapt_surface.md.
   * @throws {Error} on a mesh without faces, an unknown key or a bad option.
   */
  adaptSurface(
    mesh: Mesh,
    options?: {
      hmin?: number;
      hmax?: number;
      hgrad?: number;
      hausd?: number;
      hausdRelative?: boolean;
      sizeArray?: string;
      sizing?: 'geometry' | 'input';
      minAngle?: number;
      featureAngle?: number;
      cornerAngle?: number;
      maxNormalDeviation?: number;
      preserveBoundary?: boolean;
      preserveFeatures?: boolean;
      maxIterations?: number;
      collapse?: boolean;
      split?: boolean;
      swap?: boolean;
      smooth?: boolean;
      /** Refuse edits whose triangles would meet others (default false). */
      avoidIntersections?: boolean;
    },
  ): {
    mesh: Mesh;
    numTrianglesBefore: number;
    numTrianglesAfter: number;
    numPointsBefore: number;
    numPointsAfter: number;
    numCollapsed: number;
    numSplit: number;
    numSwapped: number;
    numSmoothed: number;
    numRejectedByLink: number;
    numRejectedByInversion: number;
    numRejectedByQuality: number;
    numRejectedByLength: number;
    numRejectedByClass: number;
    numRejectedByHausdorff: number;
    numRejectedByNormal: number;
    numRejectedByIntersection: number;
    minAngleBefore: number;
    minAngleAfter: number;
    maxAngleBefore: number;
    maxAngleAfter: number;
    meanMinAngleBefore: number;
    meanMinAngleAfter: number;
    numBelowMinAngle: number;
    numBelowAtSharpCorners: number;
    maxDeviation: number;
    hmin: number;
    hmax: number;
    hausd: number;
    areaBefore: number;
    areaAfter: number;
    numCorners: number;
    numRidgeVertices: number;
    numChains: number;
    numPatches: number;
    iterations: number;
    warnings: string[];
  };

  prepareMetric(
    mesh: Mesh,
    options: {
      arrays: string[];
      output?: string;
      targetVertices?: number;
      norm?: number;
      hmin?: number;
      hmax?: number;
      gradation?: number;
      maxSweeps?: number;
    },
  ): { mesh: Mesh; complexityBefore: number; complexityAfter: number; numGraded: number; sweeps: number };

  /**
   * Recover the Hessian of a point field patch by patch and turn it into the
   * anisotropic metric that spends `target_vertices` where the interpolation error
   * is, ready for `adapt`. See doc/error_metric.md. @throws {Error} on a missing
   * array or a bad option.
   */
  errorMetric(
    mesh: Mesh,
    options: {
      /** the one-component point field */
      array: string;
      /** the vertex count to aim at */
      targetVertices: number;
      /** the L^p norm of the error (at least 1); 0 is infinity */
      norm?: number;
      /** the smallest size asked; 0 open */
      hmin?: number;
      /** the largest; 0 is the mesh's diagonal */
      hmax?: number;
      /** the largest growth per unit length (> 1); 0 skips */
      gradation?: number;
      /** the metric's point-data name */
      output?: string;
      /** replace an existing array of that name */
      overwrite?: boolean;
    },
  ): {
    mesh: Mesh;
    complexity: number;
    maxAnisotropy: number;
    numGraded: number;
    numUnrecovered: number;
  };

  /**
   * Bound the Jacobian determinant of every cell of orders 1 to 4 by its
   * Bernstein coefficients, splitting the cell until its sign is proved, and
   * attach the cell data `curved:bound`, `curved:sampled`, `curved:scaled` and
   * `curved:status`. See doc/untangle_curved.md. @throws {Error} on a bad
   * option or mesh.
   */
  checkCurvedJacobian(
    mesh: Mesh,
    options?: {
      /** attach the four curved:* cell data (default true) */
      attach?: boolean;
      /** close the gap between the two bounds of valid cells to a hundredth, instead of stopping at the proof (default false) */
      tighten?: boolean;
      /** parts a cell may be split into before it is left undecided (default 4096) */
      maxParts?: number;
    },
  ): {
    mesh: Mesh;
    numChecked: number;
    numValid: number;
    numInvalid: number;
    numUndecided: number;
    numSkipped: number;
    worstCell: number;
    minBound: number;
    minSampled: number;
    minScaled: number;
    warnings: string[];
  };

  /**
   * Move the nodes on the edges and faces and inside curved cells, then the
   * inner corners, by a moving log barrier until every cell's Jacobian
   * determinant is proved positive. See doc/untangle_curved.md. @throws {Error}
   * on a bad option or mesh.
   */
  untangleCurved(
    mesh: Mesh,
    options?: {
      /** keep the points on the mesh's boundary (default true) */
      fixBoundary?: boolean;
      /** 0-based ids of more points to keep */
      frozen?: ArrayLike<number>;
      /** move inner corners too, once the other nodes have settled (default true) */
      moveCorners?: boolean;
      /** the least Bernstein coefficient to reach, as a part of the straight cell's determinant; in [0, 1) (default 0.1) */
      target?: number;
      /** sweeps at most for each of the two rounds (default 100) */
      maxIterations?: number;
      /** rings of cells around one short of the target whose nodes move (default 1) */
      rings?: number;
    },
  ): {
    mesh: Mesh;
    numChecked: number;
    numSkipped: number;
    numInvalidBefore: number;
    numInvalidAfter: number;
    numMoved: number;
    iterations: number;
    minScaledBefore: number;
    minScaledAfter: number;
    maxDisplacement: number;
    warnings: string[];
  };

  /**
   * Carry a profile of triangles and quads (or of lines) along a rail in frames
   * that do not twist, into wedges and hexahedra (or quads). See
   * doc/sweep_path.md. `rail`: a mesh with one chain of line cells, or its
   * points. @throws {Error} on a bad option or mesh.
   */
  sweepPath(
    mesh: Mesh,
    rail: Mesh | ArrayLike<number>[],
    options?: {
      /** run the cubic spline through the rail's points instead of the polyline (default false) */
      smoothRail?: boolean;
      /** levels added inside every rail segment (default 0) */
      subdivisions?: number;
      /** the profile's scale at the rail's start (default 1) */
      scaleStart?: number;
      /** the profile's scale at the rail's end (default 1) */
      scaleEnd?: number;
      /** the profile's turn about the rail from start to end, in degrees (default 0) */
      twist?: number;
      /** join the rail's end to its start (default false) */
      closed?: boolean;
      /** close the ends of a swept closed loop of lines with triangles (default true) */
      capEnds?: boolean;
      /** the direction the profile's x axis starts out nearest to; zero picks an axis (default [0, 0, 0]) */
      up?: [number, number, number] | number[];
      /** the profile already stands at the rail's first point (default false) */
      inPlace?: boolean;
      /** return folded cells, counted, instead of refusing them (default false) */
      allowFolded?: boolean;
      /** attach sweep_path:layer cell data (default false) */
      recordLayers?: boolean;
      /** refuse more profile cells times layers; 0 or less has no limit (default 20000000) */
      maxCells?: number;
    },
  ): {
    mesh: Mesh;
    numLayers: number;
    numCells: number;
    numHexahedra: number;
    numWedges: number;
    numQuads: number;
    numCapTriangles: number;
    numFlipped: number;
    numFolded: number;
    length: number;
    holonomy: number;
    minScaledJacobian: number;
    warnings: string[];
  };

  /**
   * Join two or more sections of the same connectivity, node by node, into
   * wedges and hexahedra (or quads from curves). See doc/sweep_path.md. @throws
   * {Error} on a bad option or mesh.
   */
  loft(
    sections: Mesh[],
    options?: {
      /** layers between two consecutive sections (default 4) */
      subdivisionsPerSpan?: number;
      /** the curve through each node's places: "linear", "catmull-rom" or "bspline" (default 'catmull-rom') */
      interpolation?: 'linear' | 'catmull-rom' | 'bspline';
      /** join the last section to the first (default false) */
      closed?: boolean;
      /** close the ends of a swept closed loop of lines with triangles (default true) */
      capEnds?: boolean;
      /** return folded cells, counted, instead of refusing them (default false) */
      allowFolded?: boolean;
      /** attach loft:layer cell data (default false) */
      recordLayers?: boolean;
      /** refuse more section cells times layers; 0 or less has no limit (default 20000000) */
      maxCells?: number;
    },
  ): {
    mesh: Mesh;
    numLayers: number;
    numCells: number;
    numHexahedra: number;
    numWedges: number;
    numQuads: number;
    numCapTriangles: number;
    numFlipped: number;
    numFolded: number;
    length: number;
    minScaledJacobian: number;
    warnings: string[];
  };

  /**
   * Sweep the cells of the source cap to the target cap inside a skin whose
   * wall is layers of quads. See doc/sweep_hex.md. @throws {Error} on a bad
   * option or mesh.
   */
  sweepHex(
    mesh: Mesh,
    options?: {
      /** the cell region of the source cap (default 'source') */
      source?: string;
      /** the cell region of the target cap; empty when the target is open (default 'target') */
      target?: string;
      /** the cell region of the wall; empty takes every other surface cell (default '') */
      wall?: string;
      /** put the source's cells on the target even where its own match (default false) */
      copyTarget?: boolean;
      /** move the inner points when a cell comes out with a corner that is not positive (default true) */
      untangle?: boolean;
      /** attach sweep_hex:layer cell data (default false) */
      recordLayers?: boolean;
      /** refuse more cells than this; 0 or less has no limit (default 20000000) */
      maxCells?: number;
    },
  ): {
    mesh: Mesh;
    numLayers: number;
    numLoops: number;
    numHexahedra: number;
    numWedges: number;
    numNewPoints: number;
    numInvertedPlaced: number;
    numInverted: number;
    minScaledJacobian: number;
    targetCopied: boolean;
    warnings: string[];
  };

  /**
   * Remove doublets and flat boundary corners and lower the irregular points of
   * a quad surface by local moves, with creases, borders and regions held. See
   * doc/clean_quads.md. @throws {Error} on a bad option or mesh.
   */
  cleanQuads(
    mesh: Mesh,
    options?: {
      /** merge pairs of quads that share two edges (default true) */
      doublets?: boolean;
      /** fold away quads with a flat boundary corner (default true) */
      flatCorners?: boolean;
      /** collapse, open and swap to lower the valence defect (default true) */
      valence?: boolean;
      /** the dihedral angle, in degrees, above which an edge is a crease (default 30) */
      featureAngle?: number;
      /** a boundary corner of at least this many degrees is flat (default 165) */
      flatCornerAngle?: number;
      /** the least corner scaled Jacobian a move may leave, or the worst there before; in [0, 1) (default 0.2) */
      minQuality?: number;
      /** passes at most (default 20) */
      maxIterations?: number;
    },
  ): {
    mesh: Mesh;
    numDoublets: number;
    numFlatCorners: number;
    numCollapsed: number;
    numOpened: number;
    numSwapped: number;
    numDoubletsLeft: number;
    numIrregularBefore: number;
    numIrregularAfter: number;
    defectBefore: number;
    defectAfter: number;
    iterations: number;
    minQualityBefore: number;
    minQualityAfter: number;
    warnings: string[];
  };

  /**
   * Double the points of the skin of a set of hexahedra, shrink the set away
   * from it and fill the gap with one hexahedron per face, then optimise around
   * the sheet. See doc/pillow_hex.md. @throws {Error} on a bad option or mesh.
   */
  pillowHex(
    mesh: Mesh,
    options?: {
      /** a cell or side region to pillow; empty for the whole skin (default '') */
      region?: string;
      /** the sheet's thickness over the shortest edge at a point; in (0, 0.5) (default 0.3) */
      thickness?: number;
      /** rounds of optimisation; 0 leaves the points where they were put (default 3) */
      iterations?: number;
      /** edges from the sheet the optimisation reaches (default 4) */
      rings?: number;
      /** keep the points between cells of different cell regions or blocks (default true) */
      holdInterfaces?: boolean;
      /** attach pillow:layer cell data (default false) */
      recordLayer?: boolean;
    },
  ): {
    mesh: Mesh;
    numPillows: number;
    numNewPoints: number;
    numAdded: number;
    numMultiFaceBefore: number;
    numMultiFaceAfter: number;
    minScaledJacobianBefore: number;
    minScaledJacobianAfter: number;
    warnings: string[];
  };

  /**
   * Compute Q, lambda2, Delta, enstrophy, normalized helicity and the wall shear
   * stress of a velocity field from one gradient per cell, into `vortex:*` arrays.
   * See doc/vortex_criteria.md. @throws {Error} on a missing array or a bad option.
   */
  vortexCriteria(
    mesh: Mesh,
    options: {
      /** the 2- or 3-component point field */
      velocity: string;
      /** of q, lambda2, delta, enstrophy, helicity, wall_shear, all; none is every one but wall_shear */
      criteria?: string | string[];
      /** "green-gauss" or "least-squares" */
      method?: 'green-gauss' | 'least-squares';
      /** where the criteria go: "cell" or "point" */
      location?: 'point' | 'cell';
      /** the dynamic viscosity of the wall shear */
      viscosity?: number;
      /** the side regions that are walls; none is every outer facet */
      wallRegions?: string | string[];
      /** also return the walls as cells, with their own stress */
      wallFacets?: boolean;
      /** replace existing vortex:* arrays */
      overwrite?: boolean;
    },
  ): {
    mesh: Mesh;
    numSkipped: number;
    numFallback: number;
    numWallFacets: number;
    numWallSkipped: number;
    wallArea: number;
    wallForce: number[];
  };

  /**
   * Find the zeroes of a vector field, classify each by the eigenvalues of its
   * Jacobian and trace the separatrices of the saddles, as a mesh of vertices and
   * lines. See doc/vector_field_topology.md. @throws {Error} on a missing array or
   * a bad option.
   */
  vectorFieldTopology(
    mesh: Mesh,
    options: {
      /** the 2- or 3-component point field */
      array: string;
      /** the relative residual Newton stops at */
      tolerance?: number;
      /** Newton steps at most */
      maxIterations?: number;
      /** zeroes closer than this share of the diagonal are one */
      mergeTolerance?: number;
      /** the growth of a center, as a share of its rotation */
      centerTolerance?: number;
      /** where lines start off a saddle, as a share of the diagonal */
      offset?: number;
      /** the longest line, in diagonals */
      maxLength?: number;
      /** steps per line; 0 is 20000 */
      maxSteps?: number;
      /** trace the separatrices of the saddles */
      separatrices?: boolean;
    },
  ): {
    mesh: Mesh;
    numAttractingNodes: number;
    numRepellingNodes: number;
    numAttractingFoci: number;
    numRepellingFoci: number;
    numSaddles: number;
    numCenters: number;
    numDegenerate: number;
    numSeparatrices: number;
    numConnected: number;
    numSkipped: number;
  };

  /**
   * Split a vector field on triangles or tetrahedra into a gradient, a curl and a
   * harmonic part, orthogonal to each other, with the potential and the stream
   * function. See doc/dec_operators.md. @throws {Error} on a missing array or a bad
   * option.
   */
  helmholtzHodge(
    mesh: Mesh,
    options: {
      /** the vector field, or an edge form */
      array: string;
      /** "point", "cell", or "field" for one value per edge */
      location?: 'point' | 'cell' | 'field';
      /** "cotan", "circumcentric" or "barycentric" */
      star?: 'cotan' | 'circumcentric' | 'barycentric';
      /** the relative residual iterative solves stop at */
      tolerance?: number;
      /** replace existing output arrays */
      overwrite?: boolean;
    },
  ): {
    mesh: Mesh;
    energy: number;
    energyExact: number;
    energyCoexact: number;
    energyHarmonic: number;
    numEdges: number;
    numClamped: number;
  };

  /**
   * The mass-orthonormal modes that hold the most energy of a field over time, out
   * of core. The steps are meshes in memory. See doc/modal_decomposition.md.
   * @throws {Error} on a missing array or a bad option.
   */
  sequencePod(
    meshes: Mesh[],
    options: {
      /** the numeric array to decompose */
      field: string;
      /** "point" or "cell" */
      location?: 'point' | 'cell';
      /** modes to return at most */
      numModes?: number;
      /** "auto", "snapshots" or "randomized" */
      method?: 'auto' | 'snapshots' | 'randomized';
      /** extra directions of the randomized sketch */
      oversampling?: number;
      /** passes that refine the sketch */
      powerIterations?: number;
      /** seed of the sketch */
      seed?: number;
      /** the most steps held in memory at once */
      maxSnapshots?: number;
      /** decompose the fluctuation about the mean */
      subtractMean?: boolean;
      /** weigh by the lumped mass */
      massWeighted?: boolean;
      /** the time of every step; 0, 1, 2, ... by default */
      times?: ArrayLike<number>;
    },
  ): {
    mesh: Mesh;
    numSteps: number;
    numModes: number;
    numReads: number;
    totalEnergy: number;
    capturedEnergy: number;
    method: 'snapshots' | 'randomized';
  };

  /**
   * The modes of a field over time that grow, decay or oscillate at one rate each,
   * with their rates, frequencies and amplitudes. The steps are meshes in memory.
   * See doc/modal_decomposition.md. @throws {Error} on a missing array or a bad
   * option.
   */
  sequenceDmd(
    meshes: Mesh[],
    options: {
      /** the numeric array to decompose */
      field: string;
      /** "point" or "cell" */
      location?: 'point' | 'cell';
      /** the rank of the linear map; 0 is every direction above tolerance */
      rank?: number;
      /** the smallest singular value kept, over the largest */
      tolerance?: number;
      /** consecutive steps stacked into one state */
      delays?: number;
      /** 0 keeps every mode, towards 1 fewer */
      sparsity?: number;
      /** the spacing of the steps; 0 takes it from their times */
      timeStep?: number;
      /** "auto", "snapshots" or "randomized" */
      method?: 'auto' | 'snapshots' | 'randomized';
      /** extra directions of the randomized sketch */
      oversampling?: number;
      /** passes that refine the sketch */
      powerIterations?: number;
      /** seed of the sketch */
      seed?: number;
      /** the most steps held in memory at once */
      maxSnapshots?: number;
      /** the largest subspace when rank is 0 */
      maxDirections?: number;
      /** fit the fluctuation about the mean */
      subtractMean?: boolean;
      /** weigh by the lumped mass */
      massWeighted?: boolean;
      /** the time of every step; 0, 1, 2, ... by default */
      times?: ArrayLike<number>;
    },
  ): {
    mesh: Mesh;
    numSteps: number;
    rank: number;
    numModes: number;
    numReads: number;
    timeStep: number;
    residual: number;
  };

  /**
   * The mortar matrices that carry a point field from the surface of `master` to
   * the non-matching one of `slave`: `d` (slave x master points), `m` (slave x
   * slave) and, with the dual basis, the projection `p`. See
   * doc/mortar_interface.md. @throws {Error} on a region that does not exist or
   * holds no surface.
   */
  mortarInterface(
    slave: Mesh,
    master: Mesh,
    options?: {
      /** the slave surface's side or cell region; empty is all of it */
      slaveRegion?: string;
      /** the same for the master */
      masterRegion?: string;
      /** "dual" or "standard" */
      basis?: 'dual' | 'standard';
      /** the greatest distance between the surfaces; 0 is a tenth of the mean edge */
      maxGap?: number;
      /** the greatest angle between facets, in degrees */
      normalAngle?: number;
      /** the degree of the quadrature; 0 picks it */
      order?: number;
      /** also return the quadrature points */
      returnQuadrature?: boolean;
    },
  ): {
    d: { rows: number; cols: number; nnz: number; indptr: number[]; indices: number[]; values: number[] };
    m: { rows: number; cols: number; nnz: number; indptr: number[]; indices: number[]; values: number[] };
    p: { rows: number; cols: number; nnz: number; indptr: number[]; indices: number[]; values: number[] };
    quadrature: Mesh | null;
    numSlaveFacets: number;
    numMasterFacets: number;
    numPairs: number;
    numQuadrature: number;
    numPartial: number;
    numUncovered: number;
    numLumped: number;
    slaveArea: number;
    masterArea: number;
    overlapArea: number;
    gap: number;
    maxGap: number;
  };

  /**
   * The incidence matrices and Hodge stars of a mesh of triangles or tetrahedra.
   * `edges` has two points per edge and `faces` three per face. See
   * doc/dec_operators.md. @throws {Error} on another cell type.
   */
  decOperators(
    mesh: Mesh,
    options?: {
      star?: 'cotan' | 'circumcentric' | 'barycentric';
      /** raise star entries that are not positive */
      positive?: boolean;
    },
  ): {
    dim: number;
    edges: Int32Array;
    faces: Int32Array;
    d0: { rows: number; cols: number; nnz: number; indptr: number[]; indices: number[]; values: number[] };
    d1: { rows: number; cols: number; nnz: number; indptr: number[]; indices: number[]; values: number[] };
    d2: { rows: number; cols: number; nnz: number; indptr: number[]; indices: number[]; values: number[] };
    star0: Float64Array;
    star1: Float64Array;
    star2: Float64Array;
    star3: Float64Array;
    numClamped: number;
    numDegenerate: number;
  };

  /**
   * Untangle tetrahedra, hexahedra, wedges and pyramids: move nodes until every corner has a
   * positive signed volume (Escobar et al.'s functional), keeping the
   * connectivity. See doc/untangle.md.
   * Quadratic cells are checked, not moved.
   * @throws {Error} on a mesh with none of these cells.
   */
  untangle(
    mesh: Mesh,
    options?: {
      fixBoundary?: boolean;
      frozen?: ArrayLike<number>;
      rings?: number;
      smooth?: boolean;
      maxSweeps?: number;
    },
  ): {
    mesh: Mesh;
    numInvertedBefore: number;
    numInvertedAfter: number;
    minQualityBefore: number;
    minQualityAfter: number;
    sweeps: number;
    moves: number;
    numQuadraticChecked: number;
    numQuadraticInvalid: number;
  };

  /**
   * Boundary-driven morphing: the constrained points (the boundary unless
   * `fixBoundary` is false, and those `constrainedArray` / `constrained`
   * mark) move by the point-data displacement `array`; every other point by
   * its harmonic extension with Jacobian-based stiffening. See doc/morph.md.
   * @throws {Error} on a missing array or, unless `allowInverted`, a result
   *   with inverted cells.
   */
  morph(
    mesh: Mesh,
    options: {
      array: string;
      fixBoundary?: boolean;
      constrainedArray?: string;
      constrained?: ArrayLike<number>;
      stiffening?: number;
      steps?: number;
      allowInverted?: boolean;
      tolerance?: number;
      maxIterations?: number;
    },
  ): {
    mesh: Mesh;
    numConstrained: number;
    numFree: number;
    numInverted: number;
    iterations: number;
    maxDisplacement: number;
    converged: boolean;
  };

  /**
   * The lowest eigenpairs of a triangle surface's Laplace-Beltrami operator:
   * `mesh` carries point data `laplacian:modes` (n x numModes,
   * M-orthonormal) and field data `laplacian:eigenvalues` (ascending). See
   * doc/eigenmodes.md.
   * @throws {Error} on a non-triangle surface cell or more modes than points.
   */
  laplacianEigenmodes(
    mesh: Mesh,
    options?: {
      numModes?: number;
      tolerance?: number;
      maxIterations?: number;
      intrinsicDelaunay?: boolean;
    },
  ): {
    mesh: Mesh;
    eigenvalues: number[];
    iterations: number;
    maxResidual: number;
    converged: boolean;
  };

  /**
   * The cotangent Laplacian and lumped mass of a triangle surface over its
   * intrinsic Delaunay triangulation: edges are flipped in the metric of their
   * lengths alone, so every interior edge gets a non-negative weight and no
   * point moves. See doc/intrinsic_delaunay.md.
   * @throws {Error} on a cell type that is not a linear triangle of a surface.
   */
  intrinsicDelaunay(
    mesh: Mesh,
    options?: { maxFlips?: number },
  ): {
    laplacian: { rows: number; cols: number; nnz: number; indptr: number[]; indices: number[]; values: number[] };
    mass: { rows: number; cols: number; nnz: number; indptr: number[]; indices: number[]; values: number[] };
    numFlips: number;
    numInteriorEdges: number;
    numBoundaryEdges: number;
    numFixedEdges: number;
    numNegativeBefore: number;
    numNegativeAfter: number;
    minCotanWeightBefore: number;
    minCotanWeightAfter: number;
    numDegenerate: number;
    converged: boolean;
  };

  meshOperator(
    mesh: Mesh,
    options?: { kind?: string; intrinsicDelaunay?: boolean },
  ): { rows: number; cols: number; nnz: number; indptr: number[]; indices: number[]; values: number[] };

  smoothField(
    mesh: Mesh,
    options: { array: string; output?: string; length?: number; tolerance?: number; maxIterations?: number },
  ): { mesh: Mesh; numDegenerate: number; iterations: number; converged: boolean };

  streamlines(
    mesh: Mesh,
    options: {
      array: string;
      seeds?: number;
      seedPoints?: number[];
      direction?: string;
      integrator?: string;
      maxLength?: number;
      stepSize?: number;
      step?: number;
      maxSteps?: number;
      tolerance?: number;
    },
  ): { mesh: Mesh; numLines: number; numSeedsOutside: number; dim: number };

  transferOperator(
    coarse: Mesh,
    fine: Mesh,
    options?: { mode?: string; transpose?: boolean; tolerance?: number; fallbackNearest?: boolean },
  ): { rows: number; cols: number; nnz: number; indptr: number[]; indices: number[]; values: number[] };

  spectralDescriptors(
    mesh: Mesh,
    options?: {
      kind?: string;
      numModes?: number;
      numScales?: number;
      scaleInvariant?: boolean;
      reuseEigenmodes?: boolean;
      wksVariance?: number;
      tolerance?: number;
      maxIterations?: number;
      output?: string;
      intrinsicDelaunay?: boolean;
    },
  ): { mesh: Mesh; numModesUsed: number; reusedEigenmodes: boolean; scales: number[] };

  attachFvmQuality(
    mesh: Mesh,
  ): { mesh: Mesh; numInteriorFaces: number; numCells: number; numNegativePyramids: number };

  denoiseSurface(
    mesh: Mesh,
    options?: {
      method?: string;
      normalIterations?: number;
      vertexIterations?: number;
      sigmaSpatial?: number;
      sigmaNormal?: number;
      fixBoundary?: boolean;
      guardFoldover?: boolean;
      region?: string;
    },
  ): {
    mesh: Mesh;
    numNodesMoved: number;
    maxDisplacement: number;
    numSkippedFoldover: number;
    sigmaSpatialUsed: number;
  };

  extractSkeleton(
    mesh: Mesh,
    options?: {
      maxIterations?: number;
      contractionWeight?: number;
      attractionWeight?: number;
      volumeTolerance?: number;
      mergeTolerance?: number;
      recenter?: boolean;
    },
  ): {
    mesh: Mesh;
    contractionIterations: number;
    volumeRatio: number;
    numNodes: number;
    numSegments: number;
    numBranches: number;
  };

  shortestPath(
    mesh: Mesh,
    options?: { source?: number; target?: number; method?: string; timeFactor?: number },
  ): { mesh: Mesh; totalLength: number; numSegments: number; reached: boolean };

  geodesicVoronoi(
    mesh: Mesh,
    options?: { sources?: number[]; attachCellLabels?: boolean },
  ): { mesh: Mesh; numSources: number; numUnreached: number };

  deformFfd(
    mesh: Mesh,
    options: { gridDims?: number[]; degrees?: number[]; displacements: number[]; region?: string },
  ): { mesh: Mesh; numInverted: number; maxDisplacement: number };

  deformRbf(
    mesh: Mesh,
    options: {
      controlPoints: number[];
      displacements: number[];
      kernel?: string;
      polynomial?: boolean;
      radius?: number;
      regularization?: number;
      region?: string;
    },
  ): { mesh: Mesh; numInverted: number; maxDisplacement: number };

  /**
   * As-rigid-as-possible deformation: the handles (`handlePoints` with the
   * `x, y, z` of each in `handlePositions`, or the finite rows of the
   * displacement point data `handleArray`) go where asked, the fixed points
   * stay, and the rest follows by turning rather than by shearing. See
   * doc/deform_arap.md.
   * @throws {Error} without a handle, or on an index, region or array the mesh
   *   does not have.
   */
  deformArap(
    mesh: Mesh,
    options: {
      handlePoints?: number[];
      handlePositions?: number[];
      handleArray?: string;
      fixedRegion?: string;
      fixedPoints?: number[];
      maxIterations?: number;
      tolerance?: number;
      spokesAndRims?: boolean;
    },
  ): {
    mesh: Mesh;
    numNodesMoved: number;
    maxDisplacement: number;
    numInverted: number;
    numHandles: number;
    numFixed: number;
    numFree: number;
    iterations: number;
    converged: boolean;
    energy: number;
  };

  /**
   * Carry a mesh along from a closed triangle cage to its deformed twin, by mean
   * value coordinates (everywhere, exact for an affine map) or Green coordinates
   * (inside the cage, turning shapes instead of shearing them). See
   * doc/deform_cage.md.
   * @throws {Error} on an open or badly wound cage, a twin with other points or
   *   triangles, or, with `green`, a point outside the cage.
   */
  deformCage(
    mesh: Mesh,
    cage: Mesh,
    cageDeformed: Mesh,
    options?: { coordinates?: 'mean_value' | 'green' },
  ): {
    mesh: Mesh;
    numNodesMoved: number;
    maxDisplacement: number;
    numInverted: number;
    numOutside: number;
  };

  changeBasis(
    mesh: Mesh,
    options?: { target?: string; transformFields?: boolean },
  ): { mesh: Mesh; numConverted: number };

  criticalPoints(
    mesh: Mesh,
    options: {
      array: string;
      tolerance?: number;
      maxIterations?: number;
      mergeTolerance?: number;
      seedSubdivisions?: number;
    },
  ): { mesh: Mesh; numMinima: number; numMaxima: number; numSaddles: number };

  /**
   * Rigid registration by iterative closest points: `matrix` (16 numbers,
   * row-major 4x4) lays `source`'s points onto `target` (its surface when it
   * has surface cells, else its points); apply it with `transform`. See
   * doc/registration.md.
   * @throws {Error} on an unknown method, a target with volume cells, or
   *   `point_to_plane` against a cloud with no `normals`.
   */
  registerRigid(
    source: Mesh,
    target: Mesh,
    options?: {
      method?: 'point_to_point' | 'point_to_plane';
      maxIterations?: number;
      tolerance?: number;
      maxDistance?: number;
      /** A starting 4x4 matrix (16 numbers, row-major), or `'auto'`: the best
       * of the 24 principal-frame candidates (roadmap 7.3.1). */
      initial?: ArrayLike<number> | 'auto';
      symmetricCheck?: boolean;
      symmetricTolerance?: number;
      /** Cell regions restricting the pairs (roadmap 7.3.3). */
      sourceRegion?: string;
      targetRegion?: string;
      /** Drop pairs beyond this multiple of the median pair distance; 0 keeps them. */
      adaptiveTrim?: number;
    },
  ): {
    matrix: number[];
    initialRms: number;
    rms: number;
    iterations: number;
    numPairs: number;
    converged: boolean;
    numRejected: number;
    candidateRms: Float64Array;
    chosenCandidate: number;
    warnings: string[];
  };

  /**
   * Landmark registration (roadmap 7.3.2): the weighted Horn solve laying
   * picked source points (flat xyz) onto their targets.
   * @throws {Error} on fewer than three pairs or collinear source points.
   */
  registerLandmarks(
    source: ArrayLike<number>,
    target: ArrayLike<number>,
    weights?: ArrayLike<number> | null,
  ): { matrix: number[]; residuals: Float64Array; rms: number };

  /**
   * The plane a mesh is most nearly symmetric about (roadmap 7.3.6). See
   * doc/registration.md.
   * @throws {Error} when no plane reaches `minShare`.
   */
  findSymmetryPlane(
    mesh: Mesh,
    options?: {
      seedOrigin?: ArrayLike<number>;
      seedNormal?: ArrayLike<number>;
      tolerance?: number;
      minShare?: number;
      maxSamples?: number;
      maxIterations?: number;
    },
  ): {
    origin: number[];
    normal: number[];
    rms: number;
    share: number;
    tolerance: number;
    candidateRms: Float64Array;
    chosenCandidate: number;
    warnings: string[];
  };

  /**
   * Pose a scan from itself alone (roadmap 7.3.5): on its largest flat face,
   * or a cylinder on the end of its axis. See doc/registration.md.
   * @throws {Error} on a bad option or no surface cell.
   */
  autoAlign(
    mesh: Mesh,
    options?: {
      angleTolerance?: number;
      subdivisions?: number;
      region?: string;
      rotateVectorData?: boolean;
    },
  ): {
    mesh: Mesh;
    matrix: number[];
    mode: 'face' | 'axis';
    primary: number[];
    secondary: number[];
    share: number;
    faceShare: number;
    axisShare: number;
    openingArea: number;
    warnings: string[];
  };

  /**
   * Normals of a point cloud: a plane fitted to each point and its `k`
   * nearest neighbours, as `normals` point data, oriented `'consistent'`
   * (a spanning tree over the neighbour graph, then each piece outward),
   * `'viewpoint'` (towards `viewpoint`) or `'none'`; `NaN` where a
   * neighbourhood spans no plane. See doc/point_normals.md.
   * @throws {Error} on fewer than three points or `k` below 2.
   */
  estimateNormals(
    mesh: Mesh,
    options?: {
      k?: number;
      orientation?: 'consistent' | 'viewpoint' | 'none';
      viewpoint?: ArrayLike<number>;
      recordVariation?: boolean;
    },
  ): { mesh: Mesh; numDegenerate: number; numComponents: number };

  /**
   * The part of a mesh that level sets select, through CutCells
   * (doc/cut.md): the pieces of the cut cells on one side of the level sets
   * or on their zero sets, and with `includeUncut` the whole cells inside.
   * `levelSets` are scalar point-data arrays; `planes` are `[origin, normal]`
   * pairs (or six numbers each), named `plane0`, `plane1`, ...; `selection`
   * is an expression such as `'phi < 0'` or `'a = 0 and b < 0'`.
   * Neither WebAssembly artifact links CutCells yet, so here it throws
   * naming it; the native builds with CutCells run it.
   * @throws {Error} without CutCells, or for a bad level set or selection.
   */
  cutLevelSet(
    mesh: Mesh,
    options?: {
      levelSets?: string[];
      planes?: ArrayLike<ArrayLike<number>>;
      selection?: string;
      includeUncut?: boolean;
      backend?: 'auto' | 'lut' | 'quadrays';
      degree?: number;
      triangulate?: boolean;
      recordParentIds?: boolean;
    }
  ): {
    mesh: Mesh;
    numCells: number;
    numCutCells: number;
    numUncutCells: number;
    numPieces: number;
    dimension: number;
    measure: number;
    selection: string;
    backend: string;
  };

  /**
   * Quadrature rules of degree `order` on that part, as a point cloud with
   * `quadrature:weight`, `quadrature:reference`, `quadrature:rule` and
   * `quadrature:parent_cell` point data. See `cutLevelSet`.
   * @throws {Error} as `cutLevelSet`.
   */
  cutQuadrature(
    mesh: Mesh,
    options?: {
      levelSets?: string[];
      planes?: ArrayLike<ArrayLike<number>>;
      selection?: string;
      order?: number;
      includeUncut?: boolean;
      backend?: 'auto' | 'lut' | 'quadrays';
      triangulate?: boolean;
      recordParentIds?: boolean;
    }
  ): {
    mesh: Mesh;
    numRules: number;
    numPoints: number;
    sumWeights: number;
    dimension: number;
    selection: string;
    backend: string;
  };

  /** Whether this artifact links CutCells (the cut operations work). */
  hasCutcells(): boolean;

  /**
   * Field-aligned quad remeshing of a triangle surface (roadmap 7.7.3)
   * through an installed QuadriFlow or Instant Meshes, run as a separate
   * process. WebAssembly runs no programs, so here it always throws naming
   * them; the native builds run it. See doc/remesh_quads.md.
   * @throws {Error} always in WebAssembly (no quad remesher).
   */
  remeshQuads(
    mesh: Mesh,
    options?: {
      targetFaces?: number;
      backend?: string;
      sharp?: boolean;
      boundary?: boolean;
      adaptive?: boolean;
      dominant?: boolean;
      seed?: number;
      maxCells?: number;
    }
  ): {
    mesh: Mesh;
    numQuads: number;
    numTriangles: number;
    numPoints: number;
    minScaledJacobian: number;
    meanScaledJacobian: number;
    hausdorffToSurface: number;
    backend: string;
  };

  /**
   * A triangle surface through an oriented point cloud: the zero level set of
   * the signed distance to the samples' tangent planes (Hoppe et al. 1992),
   * cut by marching tetrahedra on a band of lattice cells about the samples.
   * `k: 1` is Hoppe's field exactly; a lattice node whose projection onto its
   * nearest sample's plane lies farther than `maxDistance` from it is
   * undefined, which keeps an open scan open. The normals are the `normals`
   * point data, estimated when absent unless `estimateNormals` is false. A
   * `cellSize` and `maxDistance` of 0 are automatic. `method:
   * 'screened_poisson'` closes the surface (Kazhdan and Hoppe 2013), on an octree
   * down to level `depth`; `'ball_pivoting'` joins the samples themselves, by
   * balls of the `radii`. See doc/reconstruct_surface.md.
   * @throws {Error} on fewer than three samples, missing normals with
   *   `estimateNormals: false`, `k` below 1, or a band over `maxCells`.
   */
  reconstructSurface(
    mesh: Mesh,
    options?: {
      normals?: string;
      k?: number;
      cellSize?: number;
      resolution?: number;
      maxDistance?: number;
      estimateNormals?: boolean;
      normalsK?: number;
      maxCells?: number;
      method?: 'tangent_plane' | 'screened_poisson' | 'ball_pivoting';
      depth?: number;
      pointWeight?: number;
      samplesPerNode?: number;
      radii?: number[];
    },
  ): {
    mesh: Mesh;
    numSamples: number;
    spacing: number;
    cellSize: number;
    maxDistance: number;
    numLatticePoints: number;
    numUndefined: number;
    numTriangles: number;
    numComponents: number;
    estimatedNormals: boolean;
    depth: number;
    numLeaves: number;
    isoValue: number;
    radii: Float64Array;
    numUnused: number;
  };

  /**
   * The convex hull of a mesh's points (its cells are ignored): a closed
   * outward `triangle` surface in 3-D, a counter-clockwise `line` loop of the
   * x, y coordinates in 2-D. Only the extreme points are vertices, each with
   * `hull:point_id` (its 0-based input point). `dimension` is 2, 3, or 0 to
   * decide from the points. See doc/hull.md.
   * @throws {Error} on collinear (2-D) or coplanar (3-D) points.
   */
  convexHull(
    mesh: Mesh,
    options?: { dimension?: 0 | 2 | 3 },
  ): {
    mesh: Mesh;
    dimension: number;
    numVertices: number;
    numFacets: number;
    area: number;
    volume: number;
    perimeter: number;
  };

  /**
   * The Delaunay triangulation of a mesh's points in the x, y plane: every
   * point kept (with its z and point data), one counter-clockwise `triangle`
   * block; a point coinciding in x, y with an earlier one is in no triangle.
   * `constraints` keeps the mesh's `line` cells as edges, `alpha` drops the
   * triangles of a larger circumradius, and `maxSize` and `minAngle` (degrees)
   * add points, at most `maxPoints` of them. See doc/hull.md.
   */
  delaunay2d(
    mesh: Mesh,
    options?: {
      maxSize?: number;
      minAngle?: number;
      alpha?: number;
      constraints?: boolean;
      maxPoints?: number;
    },
  ): {
    mesh: Mesh;
    numTriangles: number;
    numDuplicates: number;
    numBoundary: number;
    numTrimmed: number;
    numUnused: number;
    numConstraintEdges: number;
    numAdded: number;
    numForced: number;
    numUnresolved: number;
    leastAngle: number;
    longestEdge: number;
    warnings: string[];
  };

  /**
   * Delaunay tetrahedra of a mesh's points: every point kept (with its point
   * data) under one `tetra` block that covers the convex hull; `alpha` drops
   * the tetrahedra of a larger circumradius. See doc/hull.md.
   * @throws {Error} on coplanar points.
   */
  delaunay3d(
    mesh: Mesh,
    options?: { alpha?: number },
  ): {
    mesh: Mesh;
    numTetrahedra: number;
    numDuplicates: number;
    numTrimmed: number;
    numUnused: number;
    numHullFacets: number;
    numBoundaryFacets: number;
    numOpenEdges: number;
    numNonManifoldEdges: number;
    volume: number;
    warnings: string[];
  };

  /**
   * Cylindrical or spherical components about an axis: the points stay put,
   * their coordinates are recorded as point data (`coords:cylindrical` =
   * `(r, theta, z)`, `coords:spherical` = `(r, theta, phi)`), and each named
   * vector `(n, 3)` or tensor `(n, 9)` array is rewritten in the local basis of
   * its point (a cell's at its centroid), or back to Cartesian with
   * `inverse`. See doc/coordinates.md.
   * @throws {Error} on a zero axis or an array that is missing or not a 3-D
   *   vector or tensor.
   */
  convertCoordinates(
    mesh: Mesh,
    options?: {
      system?: 'cylindrical' | 'spherical';
      axis?: ArrayLike<number>;
      origin?: ArrayLike<number>;
      reference?: ArrayLike<number>;
      arrays?: string[];
      inverse?: boolean;
      recordCoordinates?: boolean;
    },
  ): { mesh: Mesh; numArrays: number; numSingular: number };

  /**
   * Geodesic distance on a triangle surface by the heat method: `mesh`
   * carries the point data `geodesic:distance`, the distance along the surface
   * to the nearest source (0-based point ids, and/or the points of
   * `options.sourceRegion`). A point in no triangle, or in a piece with no
   * source, gets `NaN`. See doc/geodesic.md.
   * @throws {Error} without a source, or on a cell type that is not a linear
   *   triangle of a surface (naming the operation that makes one).
   */
  geodesicDistance(
    mesh: Mesh,
    sources: ArrayLike<number> | number,
    options?: {
      sourceRegion?: string;
      timeFactor?: number;
      tolerance?: number;
      maxIterations?: number;
      intrinsicDelaunay?: boolean;
    },
  ): {
    mesh: Mesh;
    numSources: number;
    numUnreached: number;
    numDegenerate: number;
    maxDistance: number;
    timeStep: number;
    heatIterations: number;
    poissonIterations: number;
    converged: boolean;
  };

  /**
   * A UV atlas of a triangle surface: `mesh` carries the point data `uv` (two
   * texture coordinates per point in the unit square), split at the seams
   * (`parameterize:parent_point` names each point's input point) with the
   * cell data `parameterize:chart`. A chart that folds, or whose L2 stretch
   * exceeds `maxStretch`, is halved up to `maxDepth` times. `method: 'slim'`
   * stretches less and never flips, `packMethod: 'skyline'` fills the square
   * better. See doc/parameterize.md.
   * @throws {Error} on a cell type that is not a linear triangle of a surface
   *   (naming the operation that makes one), or a bad option.
   */
  parameterize(
    mesh: Mesh,
    options?: {
      padding?: number;
      maxDepth?: number;
      maxStretch?: number;
      method?: 'lscm' | 'slim';
      slimIterations?: number;
      packMethod?: 'shelf' | 'skyline';
    },
  ): {
    mesh: Mesh;
    numCharts: number;
    numFlipped: number;
    stretch: number;
    packingEfficiency: number;
    numSeamPoints: number;
    distortion: number;
  };

  /**
   * Sobolev (Helmholtz-filtered) deformation: solve `(M + l^2 K) u = M d`
   * over the mesh's own P1 operators and move the points by `u` -- a
   * screened-Poisson low-pass filter of the raw displacement whose cutoff
   * wavelength is `lengthScale`. Every top-dimensional block must be a linear
   * simplex; lower-dimensional blocks ride along. Nothing is pinned by
   * default. Non-convergence sets `converged` false and returns the last
   * iterate. See doc/sobolev_deform.md.
   * @throws {Error} on a missing array or a non-simplex block (naming the fix).
   */
  sobolevDeform(
    mesh: Mesh,
    array: string,
    lengthScale: number,
    fixedPointsArray?: string,
    fixBoundary?: boolean,
    recordFiltered?: boolean,
    maxIterations?: number,
    tolerance?: number,
  ): {
    mesh: Mesh;
    numIterations: number;
    residual: number;
    converged: boolean;
    numFixed: number;
    numIsolated: number;
    maxDisplacement: number;
  };

  /** Partition a mesh into submeshes by type, connected component, or tag.
   * With `returnMaps: true`, each piece also carries `pointMap`/`cellMaps`
   * (see {@link PointCellMaps}). */
  split(
    mesh: Mesh, by: SplitBy, tagName?: string, returnMaps?: boolean,
  ): ({ key: string; mesh: Mesh } & Partial<PointCellMaps>)[];

  /**
   * Convert the element representation: drop higher-order nodes
   * (`"linearize"`), decompose into same-dimension simplices (`"simplexify"`),
   * or promote linear cells to serendipity quadratic (`"elevate"`).
   * @throws {Error} on a polyhedron block under `"simplexify"`, or a
   *   full-Lagrange target (quad9/hexahedron27) under `"elevate"`.
   *
   * With `returnMaps: true`, returns `{mesh, pointMap, cellMaps}` instead of
   * a bare mesh.
   */
  convertCells(
    mesh: Mesh, mode?: ConvertCellsMode, recordParentIds?: boolean, returnMaps?: false,
    order?: number, full?: boolean,
  ): Mesh;
  convertCells(
    mesh: Mesh, mode?: ConvertCellsMode, recordParentIds?: boolean, returnMaps?: true,
    order?: number, full?: boolean,
  ): { mesh: Mesh } & PointCellMaps;

  /**
   * Polyhedrally refine a mesh: one polyhedral child per face of every
   * eligible 3D cell, connected to a new interior point. Needs no per-type
   * template table -- tabulated types (reduced to corners for a quadratic
   * variant) and existing polyhedron blocks are handled uniformly.
   * Automatically conforming, unlike `refine`. Non-3D blocks and the
   * full-Lagrange family (no face table) pass through unchanged. Unlike
   * `convertCells`, there is no point map -- subdivide never prunes or
   * renumbers an original point.
   * @throws {Error} when a cell's faces are not a closed orientable surface.
   *
   * With `returnMaps: true`, returns `{mesh, cellMaps}` instead of a bare mesh.
   */
  subdivide(mesh: Mesh, recordParentIds?: boolean, returnMaps?: false): Mesh;
  subdivide(mesh: Mesh, recordParentIds?: boolean, returnMaps?: true): { mesh: Mesh; cellMaps: Int32Array[] };

  /**
   * Polyhedrally coarsen a mesh: merge groups of cells into single larger
   * polyhedral cells via greedy seed-and-grow over the mesh's shared-face
   * dual, absorbing face-adjacent neighbours into a group until it reaches
   * `targetGroupSize` (default 8; a short group at a mesh boundary or
   * pocket is expected, not an error). `targetGroupSize=1` groups every
   * cell by itself. Non-volume blocks pass through unchanged; points are
   * never pruned or renumbered (`clean(mesh, ..., true)` is the follow-up
   * for a minimal point set).
   * @throws {Error} when targetGroupSize is 0, or the mesh contains a face
   *   shared by three or more cells (non-manifold).
   *
   * With `returnMaps: true`, returns `{mesh, cellMap}` instead of a bare
   * mesh -- a single FLAT array (global input cell index -> global output
   * cell index), unlike the other ops' per-block `cellMaps` -- plus
   * `numFacesMerged` and `numRejected` for the `options` below.
   *
   * `options.mergeCoplanarFaces` fuses coplanar shared and boundary faces
   * (within `coplanarAngle` degrees, default 1) into one polygon;
   * `options.minSphericity` (0 = off) refuses an absorption that would drop a
   * group's sphericity below it. See doc/agglomerate.md.
   */
  agglomerate(
    mesh: Mesh,
    targetGroupSize?: number,
    returnMaps?: false,
    options?: AgglomerateOptions,
  ): Mesh;
  agglomerate(
    mesh: Mesh,
    targetGroupSize: number | undefined,
    returnMaps: true,
    options?: AgglomerateOptions,
  ): { mesh: Mesh; cellMap: Int32Array; numFacesMerged: number; numRejected: number };

  /**
   * Convert a tetrahedral mesh into its polyhedral (median) dual: one
   * polyhedron per vertex, bounded by the ring of tetrahedron and triangle
   * centroids around each edge and, on the boundary, by the boundary
   * triangles' pieces, fused while their normals differ by at most
   * `options.featureAngle` degrees (default 1). A vertex on an interface
   * between tetra blocks gets one cell per block; each tetra block becomes a
   * polyhedron block and each triangle block a polygon block.
   * @throws {Error} when a volume block is not linear tetra, the mesh has no
   *   tetrahedra, or a face is shared by three or more tetrahedra.
   *
   * With `returnMaps: true`, returns the flat `vertexMap` (output global
   * cell -> input vertex) and the counts. See doc/tet_poly.md.
   */
  tetToPoly(mesh: Mesh, options?: TetToPolyOptions, returnMaps?: false): Mesh;
  tetToPoly(
    mesh: Mesh,
    options: TetToPolyOptions | undefined,
    returnMaps: true,
  ): {
    mesh: Mesh;
    vertexMap: Int32Array;
    numNewPoints: number;
    numBoundaryFaces: number;
    numSplitVertices: number;
    numParts: number;
    numNonConvex: number;
    numCollapsedEdges: number;
    maxTiltDeg: number;
  };

  /**
   * Decompose a polyhedral (or mixed) mesh into tetrahedra: `convertCells`
   * with `"simplexify"`, except that a polyhedron that already is a
   * tetrahedron becomes that one tetra, with no new points.
   *
   * With `returnMaps: true`, returns `{mesh, pointMap, cellMaps}` and the
   * counts. See doc/tet_poly.md.
   */
  polyToTet(mesh: Mesh, recordParentIds?: boolean, returnMaps?: false): Mesh;
  polyToTet(
    mesh: Mesh,
    recordParentIds: boolean | undefined,
    returnMaps: true,
  ): PointCellMaps & { mesh: Mesh; numExactTets: number; numFannedCells: number };

  /**
   * Refine a mesh, subdividing cells into same-type children (`line` → 2,
   * `triangle` → 4, `quad` → 4, `tetra` → 8, `wedge` → 8, `hexahedron` → 8).
   * New nodes sit at edge / quad-face / body midpoints and are shared between
   * neighbouring cells, so the result has no hanging nodes. `levels` applies
   * the templates repeatedly; `0` returns an unchanged copy.
   *
   * With `options` naming a SUBSET of the cells — at most one of `cells`,
   * `region` and `array` — only those are refined and the hanging nodes that
   * leaves are resolved by `closure`, so the output is still conforming.
   * @throws {Error} on a higher-order cell, a `pyramid`, or a ragged
   *   polygon/polyhedron block — none has a same-type subdivision — and on more
   *   than one selector, an unknown region, or an unusable predicate array.
   *
   * With `returnMaps: true`, returns `{mesh, pointMap, cellMaps}` instead of
   * a bare mesh.
   */
  refine(
    mesh: Mesh,
    levels?: number,
    recordParentIds?: boolean,
    options?: RefineOptions,
    returnMaps?: false,
  ): Mesh;
  refine(
    mesh: Mesh,
    levels?: number,
    recordParentIds?: boolean,
    options?: RefineOptions,
    returnMaps?: true,
  ): { mesh: Mesh } & PointCellMaps;

  /**
   * Decimate a SURFACE mesh by quadric-error-metric (Garland-Heckbert) edge
   * collapse — the resolution-reducing inverse of `refine`. Exactly one of
   * `ratio` (fraction of the triangulated faces to KEEP, in (0, 1]),
   * `targetFaces` and `maxError` must be non-negative. The output is
   * all-triangle with the block structure kept 1:1; boundary vertices
   * (once-used-edge test) and feature vertices (face normals differing by
   * more than `featureAngle` degrees) are pinned by default, and the link
   * condition plus a normal-flip guard reject any collapse that would change
   * topology or fold the surface. `frozen` is an optional array of 0-based
   * point ids to pin outright. With `returnMaps: true`, the result also
   * carries `pointMap`/`cellMaps`.
   * @throws {Error} on a 3D volume mesh (extract the surface first),
   *   higher-order or ragged blocks, `line`/`vertex` blocks, an unknown
   *   `placement`, a criterion count other than one, or a `frozen` id outside
   *   `[0, numPoints)`.
   */
  decimate(
    mesh: Mesh,
    ratio?: number,
    targetFaces?: number,
    maxError?: number,
    placement?: DecimatePlacement,
    preserveBoundary?: boolean,
    preserveFeatures?: boolean,
    featureAngle?: number,
    frozen?: number[] | Int32Array | null,
    returnMaps?: boolean,
    bounds?: { maxDeviation?: number; coverage?: number; maxFaces?: number },
  ): {
    mesh: Mesh;
    facesRemoved: number;
    pointsRemoved: number;
    collapsesRejected: number;
    maxErrorApplied: number;
    deviation?: number;
    deviationMet?: boolean;
    rounds?: number;
    pointMap?: Int32Array;
    cellMaps?: Int32Array[];
  };

  /**
   * Decimate a tetrahedral VOLUME mesh by quadric-error-metric tet-edge
   * collapse — `decimate`'s volume sibling. Exactly one of `ratio` (fraction
   * of tets to KEEP, in (0, 1]), `targetCells` and `maxError` must be
   * non-negative. The output is all-tetra with the block structure kept 1:1.
   * `preserveBoundary` defaults to `false` here (unlike `decimate`): the
   * mesh's outer surface is usually interior geometry a solver still wants
   * simplified, not a boundary to protect. `frozen` is an optional array of
   * 0-based point ids to pin outright, unioned with any boundary/feature
   * pins. With `returnMaps: true`, the result also carries
   * `pointMap`/`cellMaps`.
   * @throws {Error} on a non-manifold boundary face, a non-tetra 3D cell,
   *   higher-order tets, ragged/polyhedron blocks, a non-3D block, an unknown
   *   `placement`, a criterion count other than one, or a `frozen` id outside
   *   `[0, numPoints)`.
   */
  decimateVolume(
    mesh: Mesh,
    ratio?: number,
    targetCells?: number,
    maxError?: number,
    placement?: DecimatePlacement,
    preserveBoundary?: boolean,
    preserveFeatures?: boolean,
    featureAngle?: number,
    frozen?: number[] | Int32Array | null,
    returnMaps?: boolean,
  ): {
    mesh: Mesh;
    tetsRemoved: number;
    pointsRemoved: number;
    collapsesRejected: number;
    maxErrorApplied: number;
    pointMap?: Int32Array;
    cellMaps?: Int32Array[];
  };

  /**
   * Decompose a mesh into exactly `nparts` balanced pieces for domain
   * decomposition (the count-driven complement to `split`). Pieces keep the
   * input's cell-block structure 1:1 (empty blocks included, unlike `split`),
   * so concatenating them reproduces the input. Use `recordIds` for the
   * `partition:original_*_id` arrays, or `partitionLabels` for the raw
   * assignment; with `returnMaps: true`, each piece also carries
   * `pointMap`/`cellMaps` (see {@link PointCellMaps}). `weightsKey` names a
   * scalar `cell_data` array of per-cell weights. `ghostLayers > 0` grows
   * each piece by that many shared-node BFS layers of other parts' cells (a
   * halo), tagged `partition:ghost`.
   * @throws {Error} on `method: 'kahip'` outside the full artifact (KaHIP
   *   is linked only there; the message names `MESHIOPLUSPLUS_WITH_KAHIP`),
   *   `nparts < 1`, `ghostLayers < 0`, or a bad weights array.
   */
  partition(
    mesh: Mesh,
    nparts: number,
    method?: PartitionMethod,
    imbalance?: number,
    mode?: PartitionMode,
    seed?: number,
    recordIds?: boolean,
    ghostLayers?: number,
    weightsKey?: string,
    returnMaps?: boolean,
    connectedParts?: boolean,
  ): ({ partId: number; mesh: Mesh } & Partial<PointCellMaps>)[];

  /**
   * The per-cell part assignment only: one array per cell block
   * (block-aligned, like a `cell_data` entry), values in `[0, nparts)`.
   */
  partitionLabels(
    mesh: Mesh,
    nparts: number,
    method?: PartitionMethod,
    imbalance?: number,
    mode?: PartitionMode,
    seed?: number,
    weightsKey?: string,
  ): number[][];

  /** Read-only geometric statistics (bbox, areas, volumes, inverted count). */
  stats(mesh: Mesh): object;

  /**
   * Run `fn` with a provenance scope open, so any write inside it records the
   * richer block (source, target, operation chain, conversion assumptions,
   * timestamp) into the target format's header slot. With no scope open a
   * writer emits only the one-line credit, which is the default everywhere.
   * The scope is closed even if `fn` throws. See doc/provenance.md.
   * @param mode 0 = off, 1 = best-effort (default), 2 = required.
   */
  withProvenance<T>(mode: number | null | undefined, fn: () => T): T;
  /** Open a provenance scope. Prefer `withProvenance`, which cannot leak one. */
  provenanceBegin(mode?: number): void;
  /** Close the most recently opened provenance scope. */
  provenanceEnd(): void;
  /** Record one conversion assumption. A no-op outside a scope. */
  provenanceNote(category: string, detail: string): void;
  /** Record where the mesh came from. A no-op outside a scope. */
  provenanceSetSource(path: string, format: string): void;
  /** Record what was actually written. A no-op outside a scope. */
  provenanceSetTarget(
    format: string,
    encoding?: string,
    codec?: string,
    floatFormat?: string,
  ): void;
  /** Recover the provenance block a file carries, if any. */
  readProvenance(path: string): { lines: string[]; recognised: boolean };

  /**
   * Data operations: act on `point_data`/`cell_data`/`field_data` only -- the
   * geometry is never modified. See doc/data_operations.md. Note the mesh
   * object's flat, shapeless array shape means these only support scalar
   * (1-component) arrays; a vector/tensor field cannot be round-tripped
   * through the WASM boundary at all.
   */

  /** Drop the named arrays at `location`. Empty `names` is a no-op. */
  dataDrop(mesh: Mesh, location: DataLocation, names?: string[], ignoreMissing?: boolean): Mesh;

  /** Keep only the named arrays at `location`; other locations are untouched. */
  dataKeep(mesh: Mesh, location: DataLocation, names?: string[], ignoreMissing?: boolean): Mesh;

  /** Rename one array, preserving its values and dtype. */
  dataRename(mesh: Mesh, location: DataLocation, from: string, to: string): Mesh;
  /** Convert region-backed sets to zero-based labels; overlaps use the later
   * set and uncovered entities use -1. Removes converted regions. */
  setsToData(mesh: Mesh, location: 'point' | 'cell', options?: {
    dataName?: string | null; joinChar?: string; order?: string[];
  }): Mesh;
  /** Convert a scalar integer field to sets and remove that field. */
  dataToSets(mesh: Mesh, location: 'point' | 'cell', key: string): Mesh;

  /** Average point_data onto the cells (mean over each cell's own nodes). */
  dataPointToCell(mesh: Mesh, names?: string[], suffix?: string): Mesh;

  /** Average cell_data onto the points, optionally measure-weighted. */
  dataCellToPoint(mesh: Mesh, names?: string[], weight?: CellPointWeight, suffix?: string): Mesh;

  /**
   * Evaluate an elementwise expression (`+ - * /`, parens, numbers, array
   * names, `abs`/`sqrt`/`min`/`max`/`norm` and the math functions `exp`, `log`,
   * `log10`, `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `sinh`, `cosh`,
   * `tanh`, `floor`, `ceil`, `sign` and `pow`, and the tuple functions `dot`,
   * `cross`, `det`, `trace`, `transpose`, `mag`, `matmul`, `outer` and `inv`, and the mesh-aware calls `grad`, `div`, `curl`,
   * `area`, `volume` and `size`) and store the result as a new
   * array at `location`.
   * @throws {Error} on any lexical, syntactic, or name-resolution error.
   */
  dataCalc(
    mesh: Mesh,
    expression: string,
    location: DataLocation,
    outputName: string,
    overwrite?: boolean,
  ): Mesh;

  /** Clamp / normalize / standardize the selected arrays' values. */
  dataCondition(
    mesh: Mesh,
    location: DataLocation,
    names?: string[],
    mode?: ConditionMode,
    lo?: number,
    hi?: number,
    scope?: ConditionScope,
    nanPolicy?: NanPolicy,
    nanReplacement?: number,
    suffix?: string,
  ): Mesh;

  /**
   * von Mises / principal / hydrostatic / deviatoric fields of a symmetric
   * (6-component, `xx yy zz xy yz zx`) or general 3x3 (9-component,
   * row-major) tensor array. `mises`/`principal` use the symmetric part of a
   * 9-component input; the opt-in `trace`, `determinant`, `invariants` (I1, I2,
   * I3) and `inverse` read the tensor as given, and `eigenvectors` (nine
   * components, column `k` the unit vector of the k-th ascending principal
   * value) uses the symmetric part. `names` empty processes every 6- or 9-component array
   * at `location` (`'field'` throws). `outputs` empty means all four.
   */
  tensorInvariants(
    mesh: Mesh,
    location: DataLocation,
    names?: string[],
    outputs?: TensorInvariantOutput[],
    prefix?: string,
    suffix?: string,
    overwrite?: boolean,
  ): Mesh;

  /** Read-only per-array summary of every data array the mesh carries. */
  dataInfo(mesh: Mesh): DataArrayInfo[];

  /**
   * Cell-measure-weighted total/mean of one or more cell_data arrays --
   * gradient's integration counterpart. `arrays` empty/undefined means
   * every cell_data array. A plain point_data-only name throws naming
   * dataPointToCell as the fix; a name may instead carry a mode prefix:
   * `point:<a>` (a point_data array through its cell means), `flux:<a>` (the
   * flux of a 3-component array through a surface mesh) and
   * `boundary:point:<a>` / `boundary:flux:<a>` (over a volume mesh's boundary).
   * See doc/field_integration.md.
   */
  dataIntegrate(mesh: Mesh, arrays?: string[]): FieldIntegralArray[];

  /**
   * Open a transient (time-series) XDMF writer on the virtual filesystem --
   * the one stateful object in this API. See {@link XdmfTimeSeriesWriter} for
   * the shape, why it is a handle, and how to get the resulting file(s) out of
   * MEMFS (`'HDF'` writes **two**: the `.xdmf` and a sibling `.h5`).
   *
   * @param path virtual FS path of the `.xdmf`/`.xmf` light-data file.
   * @param options.dataFormat `'HDF'` (default; the shipped artifact links a
   *   wasm32 HDF5, so this works here), `'XML'` or `'Binary'`.
   * @param options.gzipLevel gzip level for `'HDF'` datasets; negative (the
   *   default) means uncompressed. Ignored by the other formats.
   * @param options.mode `'append'` continues a series already at `path`
   *   instead of overwriting it; a path with no file yet is simply a fresh
   *   series, so a restartable caller can pass it unconditionally.
   * @param options.autoFlush flush the light data after every `writeData`
   *   (default false). Off by default because a flush re-serializes the whole
   *   document, making per-step flushing quadratic in the step count.
   * @throws {Error} on an unrecognized `dataFormat` or `mode`.
   */
  createXdmfTimeSeriesWriter(
    path: string,
    options?: {
      dataFormat?: XdmfDataFormat;
      gzipLevel?: number;
      mode?: 'truncate' | 'append';
      autoFlush?: boolean;
    },
  ): XdmfTimeSeriesWriter;
  /** Requires netCDF; custom builds without it throw naming the dependency. */
  createExodusTimeSeriesWriter(path: string): ExodusTimeSeriesWriter;
}

/**
 * Instantiate a fresh, independent meshio++ WASM module instance. Safe to
 * call more than once (e.g. one instance per Web Worker).
 *
 * The package ships two native artifacts: the sequential `meshioplusplus_wasm`
 * and the threaded (OpenMP over Wasm threads) `meshioplusplus_wasm_mt`. The
 * threaded build is faster for mesh operations but only loads where the page is
 * cross-origin isolated (COOP `same-origin` + COEP `require-corp`); it aborts on
 * instantiation otherwise. `variant: 'auto'` (default) picks the threaded build
 * under Node and in a cross-origin-isolated browser, else the sequential one.
 *
 * @param moduleOverrides forwarded to the Emscripten module factory, with
 *   `locateFile`/`onAbort` wrapped for diagnostics (your own overrides still
 *   run first) -- see {@link MeshioPlusPlusLoadError}. `locateFile` receives
 *   the requested filename, so return the URL matching the loaded variant
 *   (`meshioplusplus_wasm.wasm` or `meshioplusplus_wasm_mt.wasm`, and their
 *   `_full` counterparts with `full`).
 * @param options.variant which native artifact to load: `'auto'` (default),
 *   `'mt'` (force threaded), or `'seq'` (force sequential).
 * @param options.full load the full artifact (OpenCASCADE, zstd, lz4, bzip2;
 *   mixed licence) rather than the lean, MIT one. Only the chosen artifact's
 *   bytes are fetched.
 * @param options.fullGlue where the full artifact's glue module lives, for a
 *   bundled app that copied `dist/meshioplusplus_wasm_full*.{mjs,wasm}`
 *   itself; the loader never names the full glue literally, so a bundler
 *   does not pull it into a lean bundle.
 * @throws {MeshioPlusPlusLoadError} if the WASM module fails to instantiate.
 */
export function loadMeshioPlusPlus(
    moduleOverrides?: ModuleOverrides,
    options?: LoadOptions,
): Promise<MeshioPlusPlusModule>;

/** The second argument of {@link loadMeshioPlusPlus}. */
export interface LoadOptions {
  variant?: 'auto' | 'mt' | 'seq';
  full?: boolean;
  fullGlue?: string | URL;
  /** Load the 64-bit artifact: a heap of up to 16 GB, lean and sequential.
   *  Needs a runtime with Memory64 (Node 24, Chrome 133, Firefox 134). */
  memory64?: boolean;
  /** Where the 64-bit artifact's glue module lives, for a bundled app. */
  memory64Glue?: string | URL;
}

/** The options of {@link MeshioPlusPlusModule.fitCad}; every key is optional. */
export interface FitCadOptions {
  /** Write the solid as AP214 STEP here (virtual FS); omitted writes nothing. */
  stepPath?: string;
  /** The largest distance a face may lie from the skin; <= 0 is automatic. */
  tolerance?: number;
  /** Try the exact intersection of two analytic surfaces first (default true). */
  exactEdges?: boolean;
  /** The accepted primitive types that become analytic faces (default: all five). */
  types?: Array<'plane' | 'sphere' | 'cylinder' | 'cone' | 'torus'>;
  /** The re-meshed solid's chordal deflection; <= 0 takes tolerance / 4. */
  meshDeflection?: number;
  /** Rounds of demoting failed faces before every patch is faceted (default 8). */
  maxDemotionRounds?: number;
  /** Try a freeform B-spline face where no primitive fits (default true). */
  freeform?: boolean;
  /** The freeform B-spline's highest degree, 3 to 8 (default 3). */
  freeformDegree?: number;
  /** The most grid points per direction a freeform fit samples (default 64). */
  freeformMaxControl?: number;
  /** Split a freeform patch that folds over every flattening (default true). */
  freeformSplit?: boolean;
  /** Try fillets, blends, chamfers and vertex blends (default true). */
  fillets?: boolean;
  /** Try thread faces, tapered and of varying pitch included (default true). */
  threads?: boolean;
  /** Merge faces on one surface once the solid is built (default true; v17.9.0). */
  mergeFaces?: boolean;
  /** The engine: OpenCASCADE when linked in (`'auto'`, the default), or none (v17.9.0). */
  backend?: 'auto' | 'occt' | 'native';
  /** First refine the patches with `refinePatches` (default false; v17.11.0). */
  refineSegmentation?: boolean;
  /** The refinement's most iterations (default 10). */
  maxRefineIterations?: number;
  /** Stop refining when an iteration adds less than this to the explained area share (default 1e-3). */
  refineEpsilon?: number;
  /** The weight of the normal term in the refinement's cell cost (default 1). */
  normalWeight?: number;
  /** Let the refinement merge neighbours one primitive explains (default true). */
  allowMerge?: boolean;
  /** Let the refinement split a primitive out of a freeform patch (default true). */
  allowSplit?: boolean;
  /** The seed of the refinement's RANSAC split, an integer in [0, 2^53] (default `0x6d657368696f2b2b`, beyond 2^53). */
  ransacSeed?: number;
  /** How far a point may lie from its refined patch's primitive (default 1e-3). */
  refineTolerance?: number;
  /** `refineTolerance` is a fraction of the bounding-box diagonal (default true). */
  relativeTolerance?: boolean;
  /** Try what the plane and cylinder freeform fit leaves as a general B-spline face (default false; v17.11.0). */
  freeformGeneral?: boolean;
  /** The general fit's target at the vertices, >= 0; 0 takes a quarter of the tolerance (default 0). */
  freeformTolerance?: number;
  /** The general fit's thin-plate weight, >= 0 (default 1e-12). */
  freeformSmoothing?: number;
  /** The most poles per direction of a general freeform face, 4 to 1024 (default 40). */
  maxFreeformPoles?: number;
  /** The general fit's iteration budget, >= 1 (default 30). */
  maxFreeformIterations?: number;
  /** How many times a patch the general fit cannot explain is halved, >= 0 (default 2). */
  maxFreeformSplits?: number;
  /** The tolerance the faces are sewn at; 0 sews at the tolerance (default 0; OpenCASCADE only). */
  sewTolerance?: number;
  /** Extend freeform B-spline surfaces past their patches before the edges are built (default false; OpenCASCADE only). */
  extendSurfaces?: boolean;
  /** Place the corners where analytic faces meet by least squares on their tangent planes (default false; OpenCASCADE only). */
  snapJunctions?: boolean;
  /** Measure each face's two-sided distance to the skin: `fit_cad:face_hausdorff`, `fit_cad:face_rms` (default false; OpenCASCADE only). */
  faceDeviation?: boolean;
  /** How the patches no primitive or feature fit explains are treated (v17.12.0; default 'legacy', every output as before). */
  freeformMode?: 'legacy' | 'adaptive' | 'network' | 'auto';
  /** The freeform parametrisation outside the legacy mode (default 'auto'). */
  freeformParameterization?: 'auto' | 'projection' | 'lscm' | 'harmonic';
  /** A patch network's continuity at an extraordinary vertex (default 'g1x'). */
  extraordinaryVertex?: 'g0' | 'g1' | 'g1x' | 'g1xx';
  /** How a freeform patch is refined (default 'knots'; 'thb' is experimental). */
  localRefine?: 'knots' | 'thb';
  /** The largest normal jump across an edge between network faces, in degrees (default 1). */
  freeformG1ToleranceDeg?: number;
  /** The most poles of one freeform face (default 400). */
  freeformMaxControlPoints?: number;
  /** A layout patch's target size relative to the bounding-box diagonal (default 0.1). */
  layoutTargetPatchSize?: number;
  /** The largest departure from valence 4 of a layout vertex, 1 to 3 (default 2). */
  layoutMaxValenceDeviation?: number;
  /** Re-segmentation rounds of a residual region (default 2). */
  resegmentRounds?: number;
  /** Whether layout edges snap to feature edges (default true). */
  layoutSnapToFeatures?: boolean;
  /** Whether a freeform face's surface is sampled against the skin too, outside the legacy mode (default true). */
  validateBySurfaceSampling?: boolean;
  /**
   * Whether related primitives are fitted together, on either backend: coaxial cylinders, cones,
   * tori and spheres share one axis, parallel and perpendicular planes and nearly equal radii are
   * made exact, each change kept only where its patch still passes its fit (default false).
   */
  constrainPrimitives?: boolean;
  /**
   * Whether the built solid is measured against the skin: the two-sided distance (faces sampled
   * inside their trims, skin points projected onto the faces), the normal deviation and, with
   * OpenCASCADE and a `stepPath`, the file read back and checked (default false).
   */
  validationReport?: boolean;
  /** Whether every freeform face is also held to those measures before it is accepted (default false). */
  validationAcceptance?: boolean;
  /** The adaptive and general freeform faces' B-spline fit schedule (default 'legacy'). */
  freeformFitSchedule?: 'legacy' | 'continuation';
  /** The error that fit minimises (default 'default'). */
  freeformObjective?: 'default' | 'pdm' | 'tdm' | 'sdm';
  /**
   * Whether a patch no primitive explains is first tried as a surface of linear
   * extrusion, of revolution or a helical surface (default false, unreleased).
   */
  kinematicSurfaces?: boolean;
  /** How the patch network reaches G1 (default 'sweeps', unreleased). */
  freeformG1Solve?: 'sweeps' | 'coupled';
}

/** One patch {@link MeshioPlusPlusModule.fitCad} tried as a surface (v17.12.0). */
export interface FitCadFaceRecord {
  patch: number;
  /** Its first B-rep face, or -1 when it was demoted. */
  face: number;
  /** Its `fit_cad:type`, 0 when demoted. */
  kind: number;
  paramMethod: 'none' | 'plane' | 'cylinder' | 'lscm' | 'meanValue' | 'square';
  numCtrl: number;
  iterations: number;
  refinements: number;
  maxDist: number;
  rmsDist: number;
  reverseMaxDist: number;
  maxG1AngleDeg: number;
  escalationSteps: number;
  demotionReason:
    | 'none'
    | 'paramNotInjective'
    | 'hausdorffExceeded'
    | 'trimFailed'
    | 'sewFailed'
    | 'brepCheckFailed'
    | 'tooSmall'
    | 'nonDisc'
    | 'kernelMeshCoarse'
    | 'budgetExceeded'
    | 'other';
}

/** The options of {@link MeshioPlusPlusModule.multiscaleGraph}; every key is optional. */
export interface MultiscaleGraphOptions {
  /** How many coarsenings (default 3). */
  numLevels?: number;
  coarsening?: 'bistride' | 'decimate' | 'agglomerate';
  /** The graph; by default the one the coarsening needs (`'node'` for bistride). */
  kind?: 'node' | 'cell';
  /** The share of its triangles or cells a level keeps (default 0.25). */
  ratio?: number;
  /** Compute the edges' displacements and lengths (default true). */
  edgeFeatures?: boolean;
  /** Also join the finest level's nodes closer than this that share no edge (default 0: none). */
  worldRadius?: number;
}

/** One level of a {@link MultiscaleGraph}; `null` where an array is absent. */
export interface MultiscaleGraphLevel {
  /** Row-major, `pointDim` values a node. */
  points: Float64Array;
  pointDim: number;
  /** The `e` sources, then the `e` targets; both directions of every edge. */
  edgeIndex: Int32Array;
  /** `pointDim + 1` values an edge: source minus target, then its length. */
  edgeFeatures: Float64Array | null;
  /** The nodes the next level keeps (`'bistride'`). */
  ids: Int32Array | null;
  /** The interpolation from the next level, in compressed rows. */
  indptr: Int32Array | null;
  indices: Int32Array | null;
  weights: Float64Array | null;
}

export interface MultiscaleGraph {
  /** The finest first. */
  levels: MultiscaleGraphLevel[];
  worldEdgeIndex: Int32Array | null;
  worldEdgeFeatures: Float64Array | null;
}

/**
 * The options of {@link MeshioPlusPlusModule.octreeMesh}; every key is
 * optional, `null` included, and defaults to `OctreeMeshOptions`. An unknown
 * key is an error. See doc/octree_mesh.md.
 */
export interface OctreeMeshOptions {
  /** What to produce (default `'tet'`). */
  output?: OctreeMeshOutput;
  /** The smallest leaf edge; 0: `maxSize / 32` (default 0). */
  minSize?: number;
  /** The largest leaf edge; 0: an eighth of the skin's bounding-box diagonal (default 0). */
  maxSize?: number;
  /** A cap on the finest level (at most 19); -1: from the sizes (default -1). */
  maxLevel?: number;
  /** `[xmin, ymin, zmin, xmax, ymax, zmax]` to mesh instead of the padded bounding box (default: unset). */
  bounds?: number[] | null;
  /** Padding added to every side, in world units (default 0). */
  padding?: number;
  /** Padding added to every side, as a fraction of the bounding-box diagonal (default 0.1). */
  paddingRelative?: number;
  /** The angle in degrees a leaf edge may subtend on a curved skin; 0 disables the curvature term (default 15). */
  curvatureAngle?: number;
  /** Edges sharper than this dihedral (degrees) are features; 0 disables features (default 30). */
  featureAngle?: number;
  /** A feature vertex where the feature turns by more than this (degrees) is a corner, as is one where it branches or ends (default 30). */
  cornerAngle?: number;
  /** The size along feature edges; 0: `minSize` (default 0). */
  featureSize?: number;
  /** Leaves across the local thickness of the skin; 0 disables the thickness term (default 2). */
  gapCells?: number;
  /** Also measure the gaps outside the skin, between separate parts (default false). */
  gapOutside?: boolean;
  /** Name of a `point_data` array of target sizes on the skin; empty: none (default `''`). */
  sizeArray?: string;
  /** Restrict the skin to this named cell region; empty: every surface block (default `''`). */
  surfaceRegion?: string;
  /** Rings of leaves around every cut leaf kept at its level (default 1). */
  gradingLayers?: number;
  /**
   * `'graded'` lets the size field vary along the skin too; `'uniform'` keeps
   * every cut leaf at one level, so the 10.7°-164.8° stuffing dihedral bound
   * applies (default `'graded'`).
   */
  skinGrading?: OctreeMeshSkinGrading;
  /** The skin size under `'uniform'` grading; 0: the smallest size the field asks for on the skin (default 0). */
  surfaceSize?: number;
  /** A point is inside where the winding number exceeds this (default 0.5). */
  windingThreshold?: number;
  /** Accuracy of the fast winding number (Barill et al.'s β); 0 sums every triangle exactly (default 2). */
  windingBeta?: number;
  /** How a tetrahedral output conforms to the skin (default `'stuffing'`). */
  conformity?: OctreeMeshConformity;
  /** Stuffing's violation threshold on long lattice edges (default 0.24799). */
  alphaLong?: number;
  /** Stuffing's violation threshold on short lattice edges (default 0.40173). */
  alphaShort?: number;
  /** Snap the boundary to the skin's feature corners and edges (default true). */
  preserveFeatures?: boolean;
  /** Rounds of fitting, untangling and optimisation; 0 disables them (default 5). */
  fitIterations?: number;
  /** Undo any optimisation move that lowers a node's minimum dihedral below the mesh's minimum before the pass (default true). */
  dihedralFloorGuard?: boolean;
  /** Which leaves a castellated output keeps (default `'inside'`). */
  fill?: OctreeMeshFill;
  /** Tetrahedral output: also mesh the space between the skin and the bounds, as the `outside` region (default false). */
  keepOutside?: boolean;
  /** Attach `sdf:distance` (and, castellated, `sdf:closest_point`) point data (default true). */
  attachDistance?: boolean;
  /** Attach the `quality:*` cell data of `attachQuality` (default false). */
  attachQuality?: boolean;
  /** Hexahedral output: insert a layer of hexahedra along the boundary (default true). */
  pillow?: boolean;
  /** Hexahedral output: one grid at the skin's size (`'uniform'`, the default) or the octree's own grading (`'graded'`). */
  hexGrading?: OctreeMeshHexGrading;
  /** Hexahedral output: untangling iterations (default 50). */
  untangleIterations?: number;
  /** Refuse an octree with more leaves than this (default 20000000). */
  maxCells?: number;
  /** Refuse an output with more cells than this (default 100000000). */
  maxTets?: number;
  /** Tetrahedral output: run the volume fix after the optimisation (default true). */
  volumeFix?: boolean;
  /** Degenerate below this fraction of a tetrahedron's longest edge cubed (default 1e-6). */
  zeroVolumeFactor?: number;
  /** A flat tetrahedron is a cap when its apex's height over the opposite face is under this fraction of the face's size (default 0.01). */
  capFlatness?: number;
  /** A sliver's opposite edges cross when the crossing lies this far inside both, as a fraction in [0, 0.5) (default 0.01). */
  crossingMargin?: number;
  /** ... and the edges come this close, relative to the shorter one (default 0.05). */
  crossingGap?: number;
  /** Hexahedral output: how many other grids are tried when a hexahedron's scaled Jacobian is under 0.2 (default 4). */
  hexRetries?: number;
  /** Graded hexahedral output: the octree's 2:1 balance across faces, edges and corners (`'strong'`, the default) or faces only (`'weak'`). */
  hexBalance?: OctreeMeshHexBalance;
}

/** What {@link MeshioPlusPlusModule.octreeMesh} built. See doc/octree_mesh.md#report. */
export interface OctreeMeshResult {
  /**
   * The volume mesh: tetrahedra or hexahedra with the `inside` (and
   * `outside`, `boundary_cells`) cell regions, the `boundary` or
   * `surrogate_boundary` side region, the `feature_corners`/`feature_edges`
   * point regions and, unless `attachDistance: false`, `sdf:distance`.
   */
  mesh: Mesh;
  /** What `mesh` is. */
  output: OctreeMeshOutput;
  /** The lo corner of the root lattice. */
  origin: number[];
  /** The edge of a root cell. */
  rootSize: number;
  /** Root cells per axis. */
  rootCells: number[];
  /** The finest level allowed. */
  maxLevel: number;
  /** The deepest level present. */
  finestLevel: number;
  /** The skin level under `'uniform'` grading, else -1. */
  surfaceLevel: number;
  /** The resolved smallest leaf edge. */
  minSize: number;
  /** The resolved largest leaf edge. */
  maxSize: number;
  /** Leaves of the balanced octree. */
  numLeaves: number;
  /** Leaves at each level, from the root down. */
  leavesPerLevel: number[];
  /** Output points. */
  numPoints: number;
  /** Output cells. */
  numCells: number;
  /** Output hexahedra. */
  numHexahedra: number;
  /** Output tetrahedra. */
  numTetrahedra: number;
  /** Cells in the `inside` region. */
  numInside: number;
  /** Castellated cells the skin cuts. */
  numBoundaryCells: number;
  /** Faces in the `surrogate_boundary` region. */
  numSurrogateFaces: number;
  /** Hanging nodes of a castellated output. */
  numHanging: number;
  /** Points stuffing placed on lattice edges. */
  numCutPoints: number;
  /** Lattice vertices stuffing moved onto the skin. */
  numWarped: number;
  /** Warps refused to keep a tetrahedron valid. */
  numWarpRefused: number;
  /** Smallest dihedral angle over the tetrahedra, degrees. */
  minDihedral: number;
  /** Largest dihedral angle over the tetrahedra, degrees. */
  maxDihedral: number;
  /** Smallest scaled Jacobian over the cells. */
  minScaledJacobian: number;
  /** Cells with a non-positive volume. */
  numInverted: number;
  /** The two-sided distance between the output's boundary and the skin; -1 when not measured (castellated output). */
  hausdorffToSkin: number;
  /** Output boundary edges used once (0 for a watertight boundary). */
  numBoundaryEdgesOpen: number;
  /** Output boundary edges used three or more times. */
  numNonManifoldBoundaryEdges: number;
  /** Feature corners of the skin. */
  numCorners: number;
  /** Corners an output node was snapped to. */
  numCornersSnapped: number;
  /** Feature chains of the skin. */
  numFeatureChains: number;
  /** Chains the boundary did not recover. */
  numFeatureChainsMissed: number;
  /** Boundary nodes moved onto features. */
  numFeatureMoves: number;
  /** Nodes the optimisation moved. */
  numOptimizedMoves: number;
  /** Flips the optimisation kept. */
  numFlips: number;
  /** The Labelle-Shewchuk dihedral bound applies to every tetrahedron: `'uniform'` grading, nothing snapped to features, nothing refused. */
  guaranteeApplies: boolean;
  /** Winding numbers re-evaluated near the threshold. */
  numWindingRechecks: number;
  /** Winding numbers flooded in deep inside a closed skin, not evaluated. */
  numWindingSkipped: number;
  /** Notches between consecutive feature-chain nodes filled with tetrahedra. */
  numGapsFilled: number;
  /** Notches left open. */
  numGapsSkipped: number;
  /** Degenerate tetrahedra removed by collapsing their nodes. */
  numCollapsed: number;
  /** Inverted tetrahedra made positive by swapping two nodes. */
  numReordered: number;
  /** Pairs of tetrahedra sharing a face whose opposite nodes lie on the same side of it. */
  numOverlaps: number;
  /** Flat caps dropped because their opposite face is on the skin or an interface. */
  numCapsRemoved: number;
  /** Tetrahedra split at the apex of a flat cap over an interior face. */
  numSplit: number;
  /** Flat slivers removed by inserting a node where their opposite edges cross. */
  numSlivers: number;
  /** Inverted tetrahedra repaired by moving a free node. */
  numUntangled: number;
  numHexRetries: number;
  /** Seconds spent in each stage, in order, as `[stage, seconds]` pairs. */
  timings: Array<[string, number]>;
  /** Everything that did not meet its target, in order. */
  warnings: string[];
}

/** The options of {@link MeshioPlusPlusModule.refinePatches}; every key is optional. */
export interface RefinePatchesOptions {
  /** How far a point may lie from its patch's proxy (default 1e-3). */
  tolerance?: number;
  /** `tolerance` is a fraction of the bounding-box diagonal (default true). */
  relative?: boolean;
  /** The weight of the normal term in a cell's cost, >= 0 (default 1). */
  normalWeight?: number;
  /** Stop when an iteration adds less than this to the explained area share (default 1e-3). */
  epsilon?: number;
  /** The dihedral angle in degrees above which an edge is a feature no patch crosses (default 30). */
  featureAngle?: number;
  /** The most iterations, >= 0 (default 10). */
  maxIterations?: number;
  /** A freeform or facets patch with fewer cells joins a neighbour, >= 1 (default 3). */
  minPatchCells?: number;
  /** The seed of the RANSAC split, an integer in [0, 2^53] (default `0x6d657368696f2b2b`, beyond 2^53). */
  ransacSeed?: number;
  /** The primitives a proxy may be (default: all five). */
  types?: Array<'plane' | 'sphere' | 'cylinder' | 'cone' | 'torus'>;
  /** Split a primitive out of a freeform patch (default true). */
  allowSplit?: boolean;
  /** Merge neighbouring patches one primitive explains (default true). */
  allowMerge?: boolean;
  /** The patch regions are named `<prefix>:<k>` (default `'patch'`). */
  prefix?: string;
}

/** What {@link MeshioPlusPlusModule.refinePatches} did. */
export interface RefinePatchesResult {
  /** The input with the refined `segment:patch`, patch regions, `fit:*` and `refine:*` data. */
  mesh: Mesh;
  numPatches: number;
  /** Lloyd steps kept. */
  numIterations: number;
  numSplits: number;
  numMerges: number;
  numAbsorbed: number;
  /** Patches a primitive explains. */
  numPrimitive: number;
  numFreeform: number;
  numFacets: number;
  /** The absolute tolerance applied. */
  tolerance: number;
  /** The area share primitives explain, after and before. */
  explainedAreaFraction: number;
  initialExplainedAreaFraction: number;
  /** The largest and the RMS distance of a skin point from its patch's proxy. */
  hausdorffMax: number;
  hausdorffRms: number;
  initialEnergy: number;
  energy: number;
  /** Why refinement stopped. */
  stop: 'unchanged' | 'small_gain' | 'iteration_cap' | 'energy_rose';
}

/** What {@link MeshioPlusPlusModule.fitCad} built. */
export interface FitCadResult {
  /** The solid re-meshed, with `fit_cad:face`, `fit_cad:type` and `fit_cad:patch` cell data. */
  mesh: Mesh;
  /** Whether the solid passed OpenCASCADE's B-rep check. */
  valid: boolean;
  tolerance: number;
  volume: number;
  skinVolume: number;
  volumeRatio: number;
  /** Symmetric Hausdorff distance, skin to re-meshed solid. */
  maxDeviation: number;
  numFaces: number;
  numPlane: number;
  numSphere: number;
  numCylinder: number;
  numCone: number;
  numTorus: number;
  numFacetedFaces: number;
  numPatches: number;
  numDemoted: number;
  numExactEdges: number;
  numApproxEdges: number;
  numSolids: number;
  numBspline: number;
  numSplitPatches: number;
  numFillet: number;
  numHelical: number;
  numVariableFillet: number;
  numBlend: number;
  numRoundedThread: number;
  /** Vertex blends (setback corners), type 9. */
  numVertexBlend: number;
  /** Chamfers (straight-section blends), type 10. */
  numChamfer: number;
  /** Fillet faces whose section is a conic rather than a circle. */
  numConicBlend: number;
  /** Thread flanks on a tapered (conical) thread. */
  numTaperedThread: number;
  /** Thread flanks whose pitch varies along the axis. */
  numVariablePitchThread: number;
  /** The engine that built the solid (v17.9.0). */
  backend: 'occt' | 'native';
  /** Whether `refineSegmentation` refined the patches (v17.11.0); the refinement counts are zero when not. */
  refined: boolean;
  /** Whether the solid was built from the refined patches: the OpenCASCADE backend also builds it from the patches as given and keeps that one when it is better (false without `refineSegmentation`). */
  refinementKept: boolean;
  refineIterations: number;
  numRefineSplits: number;
  numRefineMerges: number;
  /** The area share primitives explain before and after the refinement. */
  initialExplainedAreaFraction: number;
  explainedAreaFraction: number;
  /** Of the B-spline faces, those the general freeform fit built (v17.11.0; 0 without `freeformGeneral`). */
  numFreeformGeneral: number;
  /** Their knot insertion rounds, summed. */
  numFreeformRefinements: number;
  /** Their mean pole count (0 without any). */
  avgFreeformPoles: number;
  /** Exact edges found on the surfaces `extendSurfaces` extended. */
  numExtendedEdges: number;
  /** B-rep vertices `snapJunctions` placed by its least-squares solve. */
  numSnappedJunctions: number;
  /** With `faceDeviation`, the two-sided Hausdorff distance between solid and skin; NaN when not measured. */
  hausdorffMax: number;
  /** With `faceDeviation`, the root mean square of those distances; NaN when not measured. */
  hausdorffRms: number;
  /** Whether every shell is closed: every edge borders two faces (v17.11.0). */
  closed: boolean;
  /** Whether OpenCASCADE's B-rep check ran on the solid (v17.12.0); false from the native backend. */
  brepChecked: boolean;
  /** The freeform mode applied (v17.12.0). */
  freeformMode: 'legacy' | 'adaptive' | 'network' | 'auto';
  /** The share of the result's area on facet faces (`fit_cad:type` 0). */
  facetAreaFraction: number;
  numFreeformAdaptive: number;
  numNetworkPatches: number;
  numNetworkEdges: number;
  numExtraordinaryVertices: number;
  numResegmented: number;
  numEscalations: number;
  maxG1AngleDeg: number;
  /** Its largest angle away from the extraordinary vertices and next to them only (unreleased). */
  maxG1AngleAwayDeg: number;
  maxG1AngleAtEvDeg: number;
  maxFreeformDistance: number;
  rmsFreeformDistance: number;
  /** With `constrainPrimitives`: the patches whose primitive took a shared axis, normal or radius. */
  numConstrainedPrimitives: number;
  /** With `constrainPrimitives`: the coaxial groups, parallel-normal families and equal-radius sets formed. */
  numConstraintGroups: number;
  /** With `validationReport`: whether the solid was measured against the skin. */
  validationReported: boolean;
  /** The largest, 95th- and 99th-percentile distance of the faces' samples from the skin (NaN unmeasured). */
  cadToMeshMax: number;
  cadToMeshP95: number;
  cadToMeshP99: number;
  /** The same of the skin's vertices and facet centres from the solid. */
  meshToCadMax: number;
  meshToCadP95: number;
  meshToCadP99: number;
  /** The largest and 95th-percentile facet-normal deviation, in degrees. */
  normalDeviationMaxDeg: number;
  normalDeviationP95Deg: number;
  /** Whether the STEP file was read back (OpenCASCADE only), whether it was a valid closed solid, its volume over the skin's. */
  stepRoundTripChecked: boolean;
  stepRoundTripValid: boolean;
  stepRoundTripVolumeRatio: number;
  /** The control points of the faces no primitive is (with `validationReport`). */
  totalFreeformControlPoints: number;
  /** The kinematic faces (with `kinematicSurfaces`): extrusions, revolutions and helical faces. */
  numExtrusion: number;
  numRevolution: number;
  numKinematicHelical: number;
  /** The regions whose coupled G1 solve was kept (with `freeformG1Solve: 'coupled'`). */
  numCoupledRegions: number;
  /** Outside the legacy mode: one record per patch tried as a surface. */
  faces?: FitCadFaceRecord[];
  /** The solid's B-rep, for `writeMesh(path, mesh, 'cad_json', {info})`. */
  info: CadJsonInfo;
}

/** Overrides forwarded to the underlying Emscripten module factory. */
export interface ModuleOverrides {
  /**
   * Resolve the URL for a native artifact Emscripten wants to fetch (the
   * `.wasm` binary, and under a threaded build its worker script). Receives
   * the requested filename and Emscripten's own default prefix; return the
   * URL to actually load. Must return the file matching the loaded variant
   * (`meshioplusplus_wasm.wasm` vs `meshioplusplus_wasm_mt.wasm`) -- a
   * mismatch either fails instantiation or, in the case of the sequential
   * binary handed to the threaded glue, loads successfully but reports the
   * wrong {@link MeshioPlusPlusModule.parallelBackend}, which
   * `loadMeshioPlusPlus` detects and rejects with a {@link MeshioPlusPlusLoadError}.
   */
  locateFile?(path: string, prefix: string): string;
  /** Called by Emscripten when the module aborts during instantiation. */
  onAbort?(reason: unknown): void;
  [key: string]: unknown;
}

/**
 * Thrown by `loadMeshioPlusPlus()` when a WASM module fails to instantiate.
 * `cause` is the underlying error (or abort reason) that triggered it.
 */
export interface MeshioPlusPlusLoadError extends Error {
  name: 'MeshioPlusPlusLoadError';
  /** Which native artifact was being loaded. */
  variant: 'mt' | 'seq';
  /** Whether it was the full artifact. */
  full: boolean;
  /** The glue module specifier (e.g. '../dist/meshioplusplus_wasm_mt.mjs'). */
  glue: string;
  /** The filename Emscripten asked `locateFile` to resolve, if it got that far. */
  requestedFile?: string;
  /** What `locateFile` returned for `requestedFile`. */
  resolvedUrl?: string;
  cause?: unknown;
}

export default loadMeshioPlusPlus;
