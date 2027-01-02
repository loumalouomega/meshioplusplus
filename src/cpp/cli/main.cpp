//  ██████   ██████ ██████████  █████████  █████   █████ █████    ███████
// ░░██████ ██████ ░░███░░░░░█ ███░░░░░███░░███   ░░███ ░░███   ███░░░░░███      ███         ███
//  ░███░█████░███  ░███  █ ░ ░███    ░░░  ░███    ░███  ░███  ███     ░░███    ░███        ░███
//  ░███░░███ ░███  ░██████   ░░█████████  ░███████████  ░███ ░███      ░███ ███████████ ███████████
//  ░███ ░░░  ░███  ░███░░█    ░░░░░░░░███ ░███░░░░░███  ░███ ░███      ░███░░░░░███░░░ ░░░░░███░░░
//  ░███      ░███  ░███ ░   █ ███    ░███ ░███    ░███  ░███ ░░███     ███     ░███        ░███
//  █████     █████ ██████████░░█████████  █████   █████ █████ ░░░███████░      ░░░         ░░░
// ░░░░░     ░░░░░ ░░░░░░░░░░  ░░░░░░░░░  ░░░░░   ░░░░░ ░░░░░    ░░░░░░░
//
//
//  License:         MIT License
//                   SPDX-License-Identifier: MIT
//                   meshio++ default license: LICENSE
//
//  Main authors:    Vicente Mataix Ferrandiz
//
//
#include "cli_internal.hpp"
#include "meshioplusplus/detail/classic_stream.hpp"

using namespace meshioplusplus::cli_verbs;

// The verb dispatch: `kUnknownVerb` when @p rCmd names no verb.
constexpr int kUnknownVerb = -0x7fff;
int cmd_completion(const std::vector<std::string>& rArgs);

// One native CLI verb: its name, its alias (or nullptr), its block of the
// usage text and its handler. The rows are in usage order; print_usage and
// cli_run_verb read this table, and the completion scripts read the usage text.
struct CliVerb {
    const char* mName;
    const char* mAlias;
    const char* mUsage;
    int (*mRun)(const std::vector<std::string>&);
};

// NOLINTNEXTLINE(cert-err58-cpp): static CLI verb table
const CliVerb kCliVerbs[] = {
    {"convert", "c",
     "  convert (c)             Convert between mesh formats\n"
     "                            --points-only / --arrays a,b narrow what is read\n"
     "                            --time-step=N picks a step of a multi-step file\n"
     "                            --mesh-name=NAME selects a named MED mesh\n"
     "                            --piece=N keeps one piece of a partitioned file\n"
     "                            --lenient skips constructs the reader cannot represent\n"
     "                            --drop-ghosts removes a .pvtu/.pvd halo (vtkGhostType)\n"
     "                            --heal [--sew-tolerance T] heals a STEP/IGES shape\n"
     "                            (ShapeFix, then sewing) before it is read\n"
     "                            --cad-geometry auto|brep|tessellated picks a STEP\n"
     "                            file's B-rep or the triangles it stores (AP242)\n"
     "                            --appended writes a .vtu's arrays as raw binary in\n"
     "                            one <AppendedData> section (no base64)\n"
     "                            --share-faces stores a polyhedron face shared by two\n"
     "                            cells once (.vtu, .vtkhdf)\n"
     "                            --compression gzip gzips an OpenFOAM case's files\n"
     "                            'out_*.vtu' (quoted) or repeated --input fans a\n"
     "                            sequence IN; an out_{step}.vtu output fans one OUT\n"
     "                            (--times, --time-from, --sequence/--no-sequence)\n"
     "                            --color-by NAME colours svg/tikz output by a data\n"
     "                            array (--component --cmap --vmin --vmax\n"
     "                            --nan-color --colorbar)\n",
     &cmd_convert},
    {"info", "i", "  info (i)                Print mesh info (--fast summarizes from the header)\n",
     &cmd_info},
    {"ascii", "a", "  ascii (a)               Rewrite a file in its ASCII variant (in place)\n",
     [](const std::vector<std::string>& rArgs) {
         return cmd_ascii_binary(rArgs, /*binary=*/false);
     }},
    {"binary", "b", "  binary (b)              Rewrite a file in its binary variant (in place)\n",
     [](const std::vector<std::string>& rArgs) {
         return cmd_ascii_binary(rArgs, /*binary=*/true);
     }},
    {"compress", nullptr,
     "  compress                Compress a mesh file (in place)\n"
     "                            --codec zlib|lz4|zstd for vti/vtu/vtp\n",
     &cmd_compress},
    {"decompress", nullptr, "  decompress              Decompress a mesh file (in place)\n",
     &cmd_decompress},
    {"quality", "q", "  quality (q)             Print mesh quality metrics\n", &cmd_quality},
    {"check", nullptr,
     "  check                   Quality gate: exit 1 when cells break thresholds\n"
     "                            (--require 'scaled_jacobian >= 0.2; ...', --gate FILE,\n"
     "                            --max-inverted/--max-degenerate; exit 2: not checked)\n",
     &cmd_check},
    {"check-conformity", nullptr,
     "  check-conformity        Hanging nodes, T-junctions, partial overlaps: exit 1 when\n"
     "                            not conforming (INFILE [OUTFILE] --tolerance --json)\n",
     &cmd_check_conformity},
    {"check-tetrahedra", nullptr,
     "  check-tetrahedra        Inverted, degenerate and overlapping tetrahedra: exit 1 when\n"
     "                            any (INFILE --zero-volume-factor --json)\n",
     &cmd_check_tetrahedra},
    {"diagnose", nullptr,
     "  diagnose                Every defect of a mesh in one report: exit 1 when it is\n"
     "                            not clean (INFILE [--tolerance T [--absolute]]\n"
     "                            [--no-intersections] [--no-quality] [--needle-ratio R]\n"
     "                            [--cap-angle DEG] [--max-listed N]\n"
     "                            [--fail-on KEY[,KEY...]] --json)\n",
     &cmd_diagnose},
    {"find-intersections", nullptr,
     "  find-intersections      Self-intersections of a surface, or where two meet\n"
     "                            (--other FILE): exit 1 when any (INFILE [OUTFILE]\n"
     "                            [--segments FILE] [--max-pairs N] --json)\n",
     &cmd_find_intersections},
    {"thickness", nullptr,
     "  thickness               Wall thickness / clearance per facet by a ray:\n"
     "                            INFILE [OUTFILE] [--other FILE]\n"
     "                            [--direction auto|inward|outward]\n"
     "                            [--max-distance D] [--min T] [--json]\n",
     &cmd_thickness},
    {"deviation", nullptr,
     "  deviation               Signed deviation of a scan from a reference:\n"
     "                            SCAN REFERENCE [OUTFILE] [--patch ID]\n"
     "                            [--tolerance T] [--min-share S] [--bins N]\n"
     "                            [--range LO,HI] [--max-normal-angle DEG] [--json]\n",
     &cmd_deviation},
    {"deviation-regions", nullptr,
     "  deviation-regions       Excess / missing-material regions beyond a tolerance:\n"
     "                            INFILE OUTFILE --tolerance T [--field F]\n"
     "                            [--prefix P] [--min-area A] [--json]\n",
     &cmd_deviation_regions},
    {"exaggerate", nullptr,
     "  exaggerate              Points moved along their normals by a scaled deviation:\n"
     "                            INFILE OUTFILE [--field F] [--scale S] [--clamp C]\n"
     "                            [--smooth-fraction F] [--json]\n",
     &cmd_exaggerate},
    {"colorize", nullptr,
     "  colorize                Bake a field into red/green/blue through a colormap:\n"
     "                            INFILE OUTFILE --field F [--cmap NAME] [--vmin V --vmax V]\n"
     "                            [--symmetric] [--steps N] [--nan-color #rrggbb] [--json]\n",
     &cmd_colorize},
    {"curvature", nullptr,
     "  curvature               Per-vertex mean/Gaussian curvature of a surface\n", &cmd_curvature},
    {"normals", nullptr,
     "  normals                 Point/cell normals of a surface, optionally split at creases\n",
     &cmd_normals},
    {"feature-edges", nullptr,
     "  feature-edges           Sharp/open/non-manifold edges of a surface as a line mesh\n",
     &cmd_feature_edges},
    {"segment", nullptr,
     "  segment                 Split a surface into smooth patches (regions)\n", &cmd_segment},
    {"fit-primitives", nullptr,
     "  fit-primitives          Fit a plane/sphere/cylinder/cone/torus to each patch\n",
     &cmd_fit_primitives},
    {"refine-patches", nullptr,
     "  refine-patches          Refine a segmentation until one surface explains each\n"
     "                            patch (variational shape approximation; segments\n"
     "                            first without segment:patch)\n",
     &cmd_refine_patches},
    {"iga-refine", nullptr,
     "  iga-refine              Refine a NURBS model exactly (knot insertion, degree\n"
     "                            elevation); MFEM NURBS, CAD JSON, STEP, IGES\n",
     &cmd_iga_refine},
    {"iga-sample", nullptr, "  iga-sample              Sample a NURBS model into Lagrange cells\n",
     &cmd_iga_sample},
    {"iga-closest-point", nullptr,
     "  iga-closest-point       Closest point of a NURBS patch to query points (JSON)\n",
     &cmd_iga_closest_point},
    {"iga-remove-knots", nullptr,
     "  iga-remove-knots        Remove knots from a NURBS patch within a tolerance\n",
     &cmd_iga_remove_knots},
    {"iga-bezier", nullptr,
     "  iga-bezier              Bezier extraction of a NURBS patch into VTK Bezier cells\n",
     &cmd_iga_bezier},
    {"iga-evaluate", nullptr,
     "  iga-evaluate            Evaluate a NURBS patch at parametric coordinates (JSON)\n",
     &cmd_iga_evaluate},
    {"to-cad", nullptr,
     "  to-cad                  Fitted patches as a STEP solid with analytic and\n"
     "                            freeform B-spline, fillet and thread faces (--cad-json: as\n"
     "                            Kratos CAD JSON too; without OpenCASCADE, analytic\n"
     "                            faces, and B-spline faces in the freeform modes;\n"
     "                            --refine refines the patches first)\n",
     &cmd_to_cad},
    {"region-adjacency", nullptr,
     "  region-adjacency        Shared facets between Cell regions or cell blocks\n",
     &cmd_region_adjacency},
    {"find-interface", nullptr,
     "  find-interface         Match boundary facets of two Cell regions\n", &cmd_find_interface},
    {"contact-pairs", nullptr,
     "  contact-pairs          Project slave Point regions onto master facets\n",
     &cmd_contact_pairs},
    {"split-interface", nullptr, "  split-interface        Split point fans along a Side region\n",
     &cmd_split_interface},
    {"hausdorff", nullptr,
     "  hausdorff               Hausdorff distance between two surfaces\n"
     "                            (--max D: nonzero exit when it is exceeded)\n",
     &cmd_hausdorff},
    {"completion", nullptr,
     "  completion              Print a bash, zsh or fish completion script\n", &cmd_completion},
    {"subdivide-surface", nullptr,
     "  subdivide-surface       Loop or Catmull-Clark subdivision with crease rules\n",
     &cmd_subdivide_surface},
    {"convert-units", nullptr,
     "  convert-units           Convert declared field units to a consistent system\n",
     &cmd_convert_units},
    {"mesh-boolean", nullptr,
     "  mesh-boolean            Union/difference/intersection of two closed surfaces\n",
     &cmd_mesh_boolean},
    {"coordinates", nullptr,
     "  coordinates             Fields in cylindrical/spherical components about an axis,\n"
     "                            or a CRS reprojection (--system crs --target-crs)\n",
     &cmd_coordinates},
    {"hull", nullptr,
     "  hull                    Convex hull of the points (3-D surface or 2-D loop)\n", &cmd_hull},
    {"filter-points", nullptr,
     "  filter-points           Outlier removal and thinning of a point cloud\n",
     &cmd_filter_points},
    {"cast-rays", nullptr, "  cast-rays               The nearest surface hit of a batch of rays\n",
     &cmd_cast_rays},
    {"locate", nullptr, "  locate                  The cell containing each point of a file\n",
     &cmd_locate},
    {"mass", nullptr, "  mass                    Mass, centre of mass and inertia of a body\n",
     &cmd_mass},
    {"point-normals", nullptr,
     "  point-normals           Normals of a point cloud by local plane fits\n",
     &cmd_point_normals},
    {"reconstruct", nullptr,
     "  reconstruct             A triangle surface through an oriented point cloud\n",
     &cmd_reconstruct},
    {"register", nullptr,
     "  register                Rigid registration of one mesh onto another (ICP)\n",
     &cmd_register},
    {"register-landmarks", nullptr,
     "  register-landmarks      The rigid motion laying picked points onto their targets\n",
     &cmd_register_landmarks},
    {"auto-align", nullptr,
     "  auto-align              Pose a scan on its largest flat face, or a cylinder on its axis\n",
     &cmd_auto_align},
    {"symmetry-plane", nullptr,
     "  symmetry-plane          The plane a mesh is most nearly symmetric about\n",
     &cmd_symmetry_plane},
    {"eigenmodes", nullptr,
     "  eigenmodes              Lowest eigenpairs of a surface's Laplace-Beltrami operator\n",
     &cmd_eigenmodes},
    {"morph", nullptr,
     "  morph                   Move the boundary by a displacement, carried into the mesh\n",
     &cmd_morph},
    {"deform-arap", nullptr,
     "  deform-arap             Move some points, the rest following as rigidly as it can\n",
     &cmd_deform_arap},
    {"deform-cage", nullptr,
     "  deform-cage             Carry a mesh along from a cage to its deformed twin\n",
     &cmd_deform_cage},
    {"untangle", nullptr,
     "  untangle                Move nodes until no tetrahedron or hexahedron is inverted\n",
     &cmd_untangle},
    {"metric", nullptr,
     "  metric                  Intersect, normalise, clamp and grade metric fields\n",
     &cmd_metric},
    {"error-metric", nullptr,
     "  error-metric            Size a mesh from a field's recovered Hessian\n", &cmd_error_metric},
    {"vortex-criteria", nullptr,
     "  vortex-criteria         Vortex criteria and wall shear stress\n", &cmd_vortex_criteria},
    {"vector-field-topology", nullptr,
     "  vector-field-topology   Critical points and separatrices of a vector field\n",
     &cmd_vector_field_topology},
    {"helmholtz-hodge", nullptr, "  helmholtz-hodge         Helmholtz-Hodge decomposition\n",
     &cmd_helmholtz_hodge},
    {"pod", nullptr, "  pod                     Proper orthogonal decomposition of a sequence\n",
     &cmd_pod},
    {"dmd", nullptr, "  dmd                     Dynamic mode decomposition of a sequence\n",
     &cmd_dmd},
    {"delaunay", nullptr,
     "  delaunay                Delaunay triangulation of the points in the x, y plane,\n"
     "                            [--constraints] [--alpha R] [--max-size H]\n"
     "                            [--min-angle A]\n",
     &cmd_delaunay},
    {"delaunay-3d", nullptr,
     "  delaunay-3d             Delaunay tetrahedra of the points, within --alpha\n",
     &cmd_delaunay_3d},
    {"geodesic", nullptr,
     "  geodesic                Surface distance from source points (heat method)\n",
     &cmd_geodesic},
    {"streamlines", nullptr,
     "  streamlines             Lines along a point vector field, as a mesh of segments\n",
     &cmd_streamlines},
    {"bake-texture", nullptr,
     "  bake-texture            Bake a point or cell array into a texture through uv\n",
     &cmd_bake_texture},
    {"parameterize", nullptr,
     "  parameterize            A UV atlas of a triangle surface (texture coordinates)\n",
     &cmd_parameterize},
    {"graph", nullptr,
     "  graph                   Write a mesh's node or cell graph as a METIS or Scotch file\n",
     &cmd_graph},
    {"periodic", nullptr,
     "  periodic                Match the nodes of two regions a transform maps together\n",
     &cmd_periodic},
    {"repair", nullptr,
     "  repair                  Fix a surface's orientation, holes and bowties\n", &cmd_repair},
    {"split-non-manifold", nullptr,
     "  split-non-manifold      Cut a surface apart where it is not manifold\n"
     "                            (IN OUT [--no-vertices] [--no-edges] [--record-parent-ids]\n"
     "                            [--json])\n",
     &cmd_split_non_manifold},
    {"fill-holes", nullptr,
     "  fill-holes              Close the holes of a surface with patches\n"
     "                            (IN OUT [--max-hole-edges N] [--max-hole-size X]\n"
     "                            [--absolute] [--fill-style STYLE] [--no-refine] [--density\n"
     "                            X] [--keep-boundaries A,B] [--fill-value X] [--region-for-\n"
     "                            new-cells NAME] [--record-parent-ids] [--json])\n",
     &cmd_fill_holes},
    {"fix-cell-orientation", nullptr,
     "  fix-cell-orientation    Turn the mirrored volume cells of a mesh right side\n"
     "                            out\n"
     "                            (IN OUT [--types A,B] [--json])\n",
     &cmd_fix_cell_orientation},
    {"stitch", nullptr,
     "  stitch                  Join the boundary edges of a surface that lie on\n"
     "                            each other\n"
     "                            (IN OUT [--tolerance X] [--absolute] [--no-t-junctions]\n"
     "                            [--only-within-component] [--record-parent-ids] [--json])\n",
     &cmd_stitch},
    {"remove-degenerate-faces", nullptr,
     "  remove-degenerate-faces Remove the needles and caps of a triangle surface\n"
     "                            (IN OUT [--needle-ratio X] [--cap-angle X] [--max-iterations\n"
     "                            N] [--no-preserve-boundary] [--no-preserve-features]\n"
     "                            [--feature-angle X] [--record-parent-ids] [--json])\n",
     &cmd_remove_degenerate_faces},
    {"resolve-self-intersections", nullptr,
     "  resolve-self-intersections  Cut the self-intersections out of a surface and\n"
     "                            close the gaps\n"
     "                            (IN OUT [--ring N] [--max-iterations N] [--max-hole-edges N]\n"
     "                            [--fill-value X] [--region-for-new-cells NAME] [--record-\n"
     "                            parent-ids] [--json])\n",
     &cmd_resolve_self_intersections},
    {"wrap", nullptr,
     "  wrap                    A new closed manifold surface round what a surface\n"
     "                            encloses\n"
     "                            (IN OUT [--cell-size X] [--offset X] [--absolute]\n"
     "                            [--isovalue X] [--no-project] [--max-cells N]\n"
     "                            [--sharp-edges] [--feature-angle X] [--close-gaps X]\n"
     "                            [--transfer-data] [--local] [--rings N] [--max-hole-size X]\n"
     "                            [--keep-boundaries A,B] [--json])\n",
     &cmd_wrap},
    {"repair-ladder", nullptr,
     "  repair-ladder           Repair a surface in rounds of steps, with a\n"
     "                            diagnosis before and after\n"
     "                            (IN OUT [--steps A,B] [--max-rounds N] [--weld-tolerance X]\n"
     "                            [--absolute] [--no-check-intersections]\n"
     "                            [--resolve-self-intersections] [--remove-islands]\n"
     "                            [--stitch-tolerance X] [--max-hole-edges N] [--max-hole-size\n"
     "                            X] [--fill-style STYLE] [--keep-boundaries A,B]\n"
     "                            [--needle-ratio X] [--cap-angle X] [--feature-angle X]\n"
     "                            [--ring N] [--min-island-diagonal X] [--fill-value X]\n"
     "                            [--region-for-new-cells NAME] [--record-parent-ids]\n"
     "                            [--fallback NAME] [--fallback-cell-size X]\n"
     "                            [--fallback-sharp-edges] [--json])\n",
     &cmd_repair_ladder},
    {"shrinkwrap", nullptr,
     "  shrinkwrap              Project a mesh's points onto a target surface\n", &cmd_shrinkwrap},
    {"sobolev-deform", nullptr,
     "  sobolev-deform          Filter a displacement field and apply it\n", &cmd_sobolev_deform},
    {"extract-surface", "surface",
     "  extract-surface (surface)  Extract the boundary surface/edges\n", &cmd_extract_surface},
    {"detect", nullptr,
     "  detect                  Rank the formats a file could be (certain / likely / guess)\n",
     &cmd_detect},
    {"reorder", nullptr,
     "  reorder                 Renumber nodes/elements (RCM / Morton / Hilbert)\n", &cmd_reorder},
    {"diff", nullptr, "  diff                    Compare two meshes (nonzero exit if different)\n",
     &cmd_diff},
    {"merge", nullptr, "  merge                   Merge two or more meshes into one\n", &cmd_merge},
    {"merge-partitions", nullptr,
     "  merge-partitions        Merge the pieces of a decomposition back into one mesh\n",
     &cmd_merge_partitions},
    {"transform", nullptr,
     "  transform               Affine transform (translate/scale/rotate/matrix/units)\n",
     &cmd_transform},
    {"clean", nullptr, "  clean                   Weld / prune / de-dup a mesh\n", &cmd_clean},
    {"crop", nullptr,
     "  crop                    Subset by bounding box, half-space or a data\n"
     "                            predicate: --bbox / --plane / --where 'N < V'\n",
     &cmd_crop},
    {"select", nullptr,
     "  select                  Write a named point/cell/side region (--name) chosen by\n"
     "                            --box / --plane / --sphere / --where / --quality /\n"
     "                            --component / a patch grown from --seed X,Y,Z\n",
     &cmd_select},
    {"slice", nullptr,
     "  slice                   Planar cross-section (volume->surface, surface->lines)\n",
     &cmd_slice},
    {"clip", nullptr,
     "  clip                    Cut a surface by a plane, keep a side and cap it\n", &cmd_clip},
    {"offset-surface", nullptr,
     "  offset-surface          Move a surface's points along their offset directions\n",
     &cmd_offset_surface},
    {"thicken", nullptr,
     "  thicken                 Turn a surface into a closed shell of a thickness\n", &cmd_thicken},
    {"hollow", nullptr, "  hollow                  Give a closed surface an inner wall\n",
     &cmd_hollow},
    {"profile-solid", nullptr,
     "  profile-solid           Extrude or revolve a sketch into a solid (a CAD provider)\n",
     &cmd_profile_solid},
    {"constrain-primitives", nullptr,
     "  constrain-primitives    Fit related primitives together under control\n",
     &cmd_constrain_primitives},
    {"recognize-holes", nullptr,
     "  recognize-holes         The holes of a fitted skin and the patterns they make\n",
     &cmd_recognize_holes},
    {"face-support", nullptr,
     "  face-support            The scan's support of each face of a fitted solid\n",
     &cmd_face_support},
    {"fit-cad-iterate", nullptr,
     "  fit-cad-iterate         Segment, fit and build a solid in rounds towards a target\n",
     &cmd_fit_cad_iterate},
    {"flip-normals", nullptr,
     "  flip-normals            Reverse the winding of every cell, or of a region's\n",
     &cmd_flip_normals},
    {"remove-islands", nullptr,
     "  remove-islands          Drop the small connected components (a scan's crumbs)\n",
     &cmd_remove_islands},
    {"measure", nullptr,
     "  measure                 Elements, dimensions and GD&T tolerances by a JSON spec\n",
     &cmd_measure},
    {"align-datums", nullptr,
     "  align-datums            The 3-2-1 datum alignment of a measured mesh\n", &cmd_align_datums},
    {"step-elements", nullptr,
     "  step-elements           Fitted primitives as exact STEP planes, balls, cylinders, cones, "
     "tori\n",
     &cmd_step_elements},
    {"tile", nullptr,
     "  tile                    A surface as OGC 3D Tiles: a level-of-detail pyramid for "
     "streaming viewers\n",
     &cmd_tile},
    {"silhouette", nullptr,
     "  silhouette              The outline of a part along a direction, optionally offset or a "
     "prism\n",
     &cmd_silhouette},
    {"fit-curves", nullptr,
     "  fit-curves              Lines, arcs and circles from chained sections (a sketch)\n",
     &cmd_fit_curves},
    {"sections", nullptr,
     "  sections                Chained line sections of a surface at parallel planes\n",
     &cmd_sections},
    {"generate", nullptr,
     "  generate                Build a mesh from parameters: SHAPE OUTFILE with\n"
     "                            rectangle | box | disk | uv-sphere | icosa-sphere |\n"
     "                            cylinder | reference-triangle | ngon | annulus |\n"
     "                            lshape | plate-with-hole | honeycomb |\n"
     "                            reference-cells | line | circle | helix |\n"
     "                            sphere-points | box-points | tetra-sphere |\n"
     "                            octa-sphere | cube-sphere | geo-sphere | torus |\n"
     "                            moebius | tube | cone | capsule | box-surface |\n"
     "                            platonic | ball | spherical-shell | pipe |\n"
     "                            fichera | solid-torus; --order 2 for curved\n"
     "                            quadratic cells (--complete: full Lagrange),\n"
     "                            3..10 for VTK Lagrange\n",
     &cmd_generate},
    {"voxelize", nullptr,
     "  voxelize                Regular hexahedron grid around a mesh\n"
     "                            exactly one of --resolution/--cell-size;\n"
     "                            --fill all|surface|inside\n",
     &cmd_voxelize},
    {"octree", nullptr,
     "  octree                  Octree / quadtree around a skin, fine only where\n"
     "                            the skin is: --max-level N --balance none|face|full\n"
     "                            --fill all|surface|inside\n",
     &cmd_octree},
    {"octree-mesh", nullptr,
     "  octree-mesh             Volume mesh of a skin's inside on a balanced\n"
     "                            octree: --output castellated|tet|hex\n"
     "                            --min-size H --max-size H [--json]\n",
     &cmd_octree_mesh},
    {"mesh-cad-surface", nullptr,
     "  mesh-cad-surface        Conforming triangle mesh of a CAD model's faces\n"
     "                            (CAD JSON, STEP, IGES): --size H [--deflection D]\n"
     "                            [--min-angle DEG] [--smooth N]\n"
     "                            [--smooth-method laplacian|odt] [--order 1|2|3]\n"
     "                            [--curvature-deviation D] [--cells-across-gaps N]\n"
     "                            [--grading G] [--pole-rings M]\n"
     "                            [--face-sizes K=H,...] [--edge-sizes K=H,...]\n"
     "                            [--background PATH [--background-array NAME]]\n"
     "                            [--metric-background PATH --metric-array NAME\n"
     "                             --metric-error E]\n"
     "                            [--metric mean|varying] [--virtual-edges]\n"
     "                            [--reparam-condition-number K]\n"
     "                            [--no-model-tolerances] [--no-virtual-faces]\n"
     "                            [--lop-corners] [--untangle]\n"
     "                            [--quads none|dominant|all]\n"
     "                            [--quad-pairs matching|greedy]\n"
     "                            [--heal] [--sew-tolerance T]\n"
     "                            [--strict] [--json]\n",
     &cmd_mesh_cad_surface},
    {"boundary-layer", nullptr,
     "  boundary-layer          Prismatic layers grown from a triangle and quad\n"
     "                            surface: --first-height H [--num-layers N]\n"
     "                            [--growth G] [--reverse] [--collision-fraction F]\n"
     "                            [--smooth N] [--max-shrink N]\n"
     "                            [--collapse points|layers] [--normal-smooth N]\n"
     "                            [--no-front-check] [--json]\n",
     &cmd_boundary_layer},
    {"extrude", nullptr,
     "  extrude                 Sweep a surface into a volume (or a curve into a\n"
     "                            surface) along a vector: [--direction=x,y,z]\n"
     "                            [--num-layers N] [--ratio R] [--offsets a,b,..]\n"
     "                            [--record-layers] [--max-cells N] [--json]\n",
     &cmd_extrude},
    {"revolve", nullptr,
     "  revolve                 Sweep a surface (or a curve) around an axis:\n"
     "                            [--axis=x,y,z] [--axis-point=x,y,z]\n"
     "                            [--angle DEG] [--num-layers N] [--tolerance T]\n"
     "                            [--record-layers] [--max-cells N] [--json]\n",
     &cmd_revolve},
    {"check-curved-jacobian", nullptr,
     "  check-curved-jacobian   Prove that curved cells are valid everywhere:\n"
     "                            [--no-attach] [--tighten] [--max-parts N] [--json]\n",
     &cmd_check_curved_jacobian},
    {"untangle-curved", nullptr,
     "  untangle-curved         Untangle curved cells until they are proved valid:\n"
     "                            [--no-fix-boundary] [--frozen NAME]\n"
     "                            [--no-move-corners] [--target X] [--max-iterations\n"
     "                            N] [--rings N] [--json]\n",
     &cmd_untangle_curved},
    {"sweep-path", nullptr,
     "  sweep-path              Sweep a surface or a curve along a curved rail:\n"
     "                            (--rail FILE | --points \"x,y,z;...\")\n"
     "                            [--smooth-rail] [--subdivisions N] [--scale-start\n"
     "                            X] [--scale-end X] [--twist X] [--closed]\n"
     "                            [--no-cap-ends] [--up=x,y,z] [--in-place]\n"
     "                            [--allow-folded] [--record-layers] [--max-cells N]\n"
     "                            [--json]\n",
     &cmd_sweep_path},
    {"loft", nullptr,
     "  loft                    Join matching sections into a volume: SECTION...\n"
     "                            OUTFILE [--subdivisions-per-span N]\n"
     "                            [--interpolation NAME] [--closed] [--no-cap-ends]\n"
     "                            [--allow-folded] [--record-layers] [--max-cells N]\n"
     "                            [--json]\n",
     &cmd_loft},
    {"sweep-hex", nullptr,
     "  sweep-hex               Fill a sweepable solid with hexahedra and wedges:\n"
     "                            [--source NAME] [--target NAME] [--wall NAME]\n"
     "                            [--copy-target] [--no-untangle] [--record-layers]\n"
     "                            [--max-cells N] [--json]\n",
     &cmd_sweep_hex},
    {"clean-quads", nullptr,
     "  clean-quads             Mend the connectivity of a quad surface:\n"
     "                            [--no-doublets] [--no-flat-corners] [--no-valence]\n"
     "                            [--feature-angle X] [--flat-corner-angle X]\n"
     "                            [--min-quality X] [--max-iterations N] [--json]\n",
     &cmd_clean_quads},
    {"pillow-hex", nullptr,
     "  pillow-hex              Insert a sheet of hexahedra under a skin: [--region\n"
     "                            NAME] [--thickness X] [--iterations N] [--rings N]\n"
     "                            [--no-hold-interfaces] [--record-layer] [--json]\n",
     &cmd_pillow_hex},
    {"mirror", nullptr,
     "  mirror                  Reflect across a plane, cells right side out:\n"
     "                            [--origin=x,y,z] [--normal=x,y,z]\n"
     "                            [--keep-original] [--no-weld] [--tolerance T]\n"
     "                            [--reflect-data] [--json]\n",
     &cmd_mirror},
    {"tetrahedralize", nullptr,
     "  tetrahedralize          Fill a closed triangle surface with tetrahedra,\n"
     "                            its triangles kept (Netgen): [--max-size H]\n"
     "                            [--max-volume V] [--grading G]\n"
     "                            [--optimize-steps N] [--max-cells N]\n"
     "                            [--face-array NAME] [--post-optimize]\n"
     "                            [--strict-boundary]\n"
     "                            [--backend auto|netgen|octree|native|tetgen|gmsh|ftetwild]\n"
     "                            [--json]\n",
     &cmd_tetrahedralize},
    {"remesh-quads", nullptr,
     "  remesh-quads            Field-aligned quads from a triangle surface through\n"
     "                            an installed QuadriFlow or Instant Meshes:\n"
     "                            [--faces N] [--backend auto|quadriflow|\n"
     "                            instant_meshes] [--sharp] [--no-boundary]\n"
     "                            [--adaptive] [--dominant] [--seed S]\n"
     "                            [--max-cells N] [--json]\n",
     &cmd_remesh_quads},
    {"cut", nullptr,
     "  cut                     Cut a mesh by level sets (CutCells): the part a\n"
     "                            selection picks: [--level-set NAME]...\n"
     "                            [--plane OX,OY,OZ,NX,NY,NZ]... [--selection EXPR]\n"
     "                            [--cut-only] [--backend auto|lut|quadrays]\n"
     "                            [--degree K] [--triangulate] [--no-parent-ids]\n"
     "                            [--json]\n",
     [](const std::vector<std::string>& rArgs) { return cmd_cut(rArgs, false); }},
    {"cut-quadrature", nullptr,
     "  cut-quadrature          Quadrature points on that part: the options of\n"
     "                            cut, and [--order K]\n",
     [](const std::vector<std::string>& rArgs) { return cmd_cut(rArgs, true); }},
    {"project-to-cad", nullptr,
     "  project-to-cad          Move a mesh's points back onto the CAD faces and\n"
     "                            edges its cells name: INFILE MODEL OUTFILE\n"
     "                            [--face-array NAME] [--edge-array NAME]\n"
     "                            [--max-distance D] [--trim-samples N] [--json]\n",
     &cmd_project_to_cad},
    {"isosurface", nullptr,
     "  isosurface              Level set of a scalar point_data field (contours)\n"
     "                            --array NAME --values v1,v2 [--component I]\n"
     "                            [--method tetra|dual] [--gradient NAME]\n",
     &cmd_isosurface},
    {"sdf", nullptr,
     "  sdf                     Signed distance field: a grid over a surface,\n"
     "                            filled -- --structure voxel|octree\n",
     &cmd_sdf},
    {"split", nullptr,
     "  split                   Partition into multiple files (type/region/regions/component)\n"
     "                            --by regions is one piece per named Cell region\n"
     "                            (not a partition -- overlapping regions overlap)\n",
     &cmd_split},
    {"regions", nullptr,
     "  regions                 List a mesh's named regions (name/kind/dim/tag/entries),\n"
     "                            or edit them into OUTFILE: --union/--intersection/\n"
     "                            --difference OUT=A,B --rename OLD=NEW\n"
     "                            --retag NAME=TAG[:DIM] --delete NAME\n",
     &cmd_regions},
    {"convert-cells", nullptr,
     "  convert-cells           Convert elements (linearize/simplexify/elevate/\n"
     "                            reduce; --order N, --full)\n",
     &cmd_convert_cells},
    {"tessellate", nullptr,
     "  tessellate              Subdivide curved (quadratic) cells onto a reference\n"
     "                            lattice through their own shape functions\n",
     &cmd_tessellate},
    {"subdivide", nullptr,
     "  subdivide               Polyhedrally refine: one polyhedral child per 3D\n"
     "                            cell face, connected to a new interior point\n",
     &cmd_subdivide},
    {"agglomerate", nullptr,
     "  agglomerate             Polyhedrally coarsen: merge groups of cells into\n"
     "                            single larger polyhedral cells\n",
     &cmd_agglomerate},
    {"tet-to-poly", nullptr,
     "  tet-to-poly             Convert a tetrahedral mesh into its polyhedral\n"
     "                            (median or Voronoi) dual: one polyhedron per\n"
     "                            vertex\n",
     &cmd_tet_to_poly},
    {"poly-to-tet", nullptr,
     "  poly-to-tet             Decompose a polyhedral mesh into tetrahedra\n", &cmd_poly_to_tet},
    {"resample", nullptr,
     "  resample                Resample a sequence onto new times (--times\n"
     "                            START:STOP:STEP | --times-from PATTERN)\n",
     &cmd_resample},
    {"refine", nullptr,
     "  refine                  Subdivide cells into same-type children (all, or a\n"
     "                          selected subset with a conforming closure)\n",
     &cmd_refine},
    {"undo-green", nullptr,
     "  undo-green              Restore a transitional (green) cell to its coarse\n"
     "                            parent: COARSE FINE OUTFILE, or FINE OUTFILE\n",
     &cmd_undo_green},
    {"decimate", nullptr,
     "  decimate                Reduce a surface mesh's face count (QEM edge collapse)\n"
     "                            exactly one of --ratio/--target-faces/--max-error\n",
     &cmd_decimate},
    {"decimate-volume", nullptr,
     "  decimate-volume         Reduce a tet mesh's cell count (QEM tet-edge collapse)\n"
     "                            exactly one of --ratio/--target-cells/--max-error\n",
     &cmd_decimate_volume},
    {"adapt", nullptr,
     "  adapt                   Remesh to a size or a metric with MMG (a build with\n"
     "                            MESHIOPLUSPLUS_WITH_MMG); --hsiz, --size or --metric\n",
     &cmd_adapt},
    {"discretize-levelset", nullptr,
     "  discretize-levelset     Embed a level set conformally and remesh both sides\n"
     "                            with MMG; --level-set NAME, --isovalue, --material\n",
     &cmd_discretize_levelset},
    {"mesh-2d", nullptr,
     "  mesh-2d                 Triangulate the planar domain a line mesh bounds with\n"
     "                            MMG; --hsiz or --size, --hole X,Y (repeatable)\n",
     &cmd_mesh_2d},
    {"move", nullptr,
     "  move                    Move a mesh by a boundary displacement and remesh with\n"
     "                            MMG (needs ELAS); --displacement NAME, --moving REGION\n",
     &cmd_move},
    {"remesh", nullptr,
     "  remesh                  Replace a surface's triangulation with a new,\n"
     "                            well-shaped one (ACVD clustering); --num-clusters\n"
     "                            is required, --metric isotropic|quadric|anisotropic\n",
     &cmd_remesh},
    {"remesh-volume", nullptr,
     "  remesh-volume           Retetrahedralize a volume (or closed surface) by\n"
     "                            isosurface stuffing; --cell-size or --resolution\n"
     "                            is required, --method stuffing (default) bounds\n"
     "                            the dihedral angles, cut does not\n",
     &cmd_remesh_volume},
    {"optimize-volume", nullptr,
     "  optimize-volume         ODT-remesh a tetrahedral mesh: relocate vertices and\n"
     "                            flip connectivity to raise the least dihedral angle\n"
     "                            (--objective worst, the default) or the ODT energy\n",
     &cmd_optimize_volume},
    {"adapt-volume", nullptr,
     "  adapt-volume            Remesh a tetrahedral mesh to a graded size field: collapse,\n"
     "                            split, swap and smooth under a Hausdorff bound\n",
     &cmd_adapt_volume},
    {"adapt-surface", nullptr,
     "  adapt-surface           Remesh a surface to a graded size field within a distance\n"
     "                            of it: [--hausd D] [--hausd-relative] [--hmax H]\n"
     "                            [--min-angle A] [--json]\n",
     &cmd_adapt_surface},
    {"partition", nullptr,
     "  partition               Decompose into N balanced parts (SFC / KaHIP)\n"
     "                            OUT pattern needs {part}, or is a .pvtu/.pvtp index\n"
     "                            over every part; --labels-only writes one file\n"
     "                            with the partition:part cell_data instead\n",
     &cmd_partition},
    {"smooth", nullptr,
     "  smooth                  Relax node positions (Laplacian / Taubin / ODT)\n", &cmd_smooth},
    {"interpolate", nullptr,
     "  interpolate             Sample data arrays from a source mesh onto a target\n"
     "                            (nearest / barycentric; --arrays a,b names them)\n",
     &cmd_interpolate},
    {"conservative-interpolate", nullptr,
     "  conservative-interpolate Mass-preserving (overlap-measure weighted) transfer\n"
     "                            from a source mesh onto a target mesh\n",
     &cmd_conservative_interpolate},
    {"stats", nullptr, "  stats                   Print geometric statistics (bbox/area/volume)\n",
     &cmd_stats},
    {"view", nullptr,
     "  view                    Open a mesh in an interactive viewer (--backend\n"
     "                            polyscope|terminal|auto; auto falls back to the\n"
     "                            terminal viewer without Polyscope or a display)\n",
     &cmd_view},
    {"screenshot", nullptr, "  screenshot              Render a mesh to a PNG without a window\n",
     &cmd_screenshot},
    {"snapshot", nullptr,
     "  snapshot                Draw a mesh in this terminal (OUT = -) or to a\n"
     "                            .png/.txt/.ansi/.html/.cast file, with no display\n"
     "                            or GPU (--encoding --color-depth --view --edges\n"
     "                            --shading --color-by ...; see doc/tui.md)\n",
     &cmd_snapshot},
    {"tui", nullptr,
     "  tui                     Orbit, zoom and pan a mesh in this terminal: drag or\n"
     "                            arrows to move, wheel or +/- to zoom, ? for help,\n"
     "                            q to quit (takes snapshot's flags; several files or a\n"
     "                            quoted glob make a time series: [ ] step, space plays;\n"
     "                            --compare FILE, --follow, --session FILE; see doc/tui.md)\n",
     &cmd_tui},
    {"data", nullptr,
     "  data <verb>             Inspect / rename / average / compute on data arrays\n", &cmd_data},
    {"pipeline", nullptr,
     "  pipeline                Run a settings.json operation chain (read -> ops ->\n"
     "                          write; see doc/pipeline.md). --input/--output\n"
     "                          override the paths in the file; --json for a\n"
     "                          machine-readable report. A Pattern/Paths Input\n"
     "                          or a {step} Output runs the chain per step over a\n"
     "                          whole transient dataset (see doc/sequences.md)\n",
     &cmd_pipeline},
    {"mcp", nullptr,
     "  mcp                     Serve these operations to an AI agent: a Model Context\n"
     "                          Protocol server on standard input and output.\n"
     "                          --root DIR confines every path to a directory,\n"
     "                          --tools a,b offers only those, --cache-mb N bounds\n"
     "                          the meshes kept between calls, --list-tools prints\n"
     "                          the tools' names (see doc/mcp.md)\n",
     &cmd_mcp},
};

void print_usage(std::ostream& os) {
    os << "usage: meshioplusplus <command> [options]\n"
          "\n"
          "Mesh input/output tools (native C++ CLI, no Python required).\n"
          "\n"
          "commands:\n";
    for (const CliVerb& r_verb : kCliVerbs)
        os << r_verb.mUsage;
    os << "\n"
          "  -v, --version           Display version information\n"
          "  -h, --help              Show this message\n"
          "\n"
          "notes: convert -s/-d converts region-backed point/cell sets and integer data.\n"
          "       view's window is Polyscope's, from the release's plugins\n"
          "       (MESHIOPLUSPLUS_PLUGIN_PATH) or -DMESHIOPLUSPLUS_WITH_POLYSCOPE=ON;\n"
          "       without it there are --backend terminal and snapshot.\n";
}

int cli_run_verb(const std::string& cmd, const std::vector<std::string>& rest) {
    for (const CliVerb& r_verb : kCliVerbs)
        if (cmd == r_verb.mName || (r_verb.mAlias && cmd == r_verb.mAlias)) {
            if (std::any_of(rest.begin(), rest.end(), [](const std::string& rArg) {
                    return rArg == "-h" || rArg == "--help";
                })) {
                if (r_verb.mRun == &cmd_data)
                    return cmd_data({"--help"});
                std::cout << "usage: meshioplusplus " << r_verb.mName << " ...\n\n"
                          << r_verb.mUsage;
                return 0;
            }
            return r_verb.mRun(rest);
        }
    return kUnknownVerb;
}

// --- shell completions (roadmap 7.6.2) ----------------------------------------

struct CompletionVerb {
    std::string mName;
    std::vector<std::string> mAliases;
    std::vector<std::string> mOptions;
    std::vector<std::string> mSubverbs;
};

// The verbs a usage text lists under @p rSection: lines "  name (alias)   ...".
std::vector<std::pair<std::string, std::string>> completion_listed(const std::string& rText,
                                                                   const std::string& rSection) {
    std::vector<std::pair<std::string, std::string>> out;
    auto in = meshioplusplus::detail::make_classic_istringstream(rText);
    std::string line;
    bool inside = false;
    while (std::getline(in, line)) {
        if (line == rSection) {
            inside = true;
            continue;
        }
        if (!inside)
            continue;
        if (!line.empty() && line[0] != ' ')
            break;
        if (line.size() < 3 || line[0] != ' ' || line[1] != ' ' ||
            !std::islower(static_cast<unsigned char>(line[2])))
            continue;
        std::size_t end = 2;
        while (end < line.size() &&
               (std::islower(static_cast<unsigned char>(line[end])) ||
                std::isdigit(static_cast<unsigned char>(line[end])) || line[end] == '-'))
            ++end;
        std::string alias;
        if (line.compare(end, 2, " (") == 0) {
            const std::size_t close = line.find(')', end);
            if (close != std::string::npos)
                alias = line.substr(end + 2, close - end - 2);
        }
        out.emplace_back(line.substr(2, end - 2), alias);
    }
    return out;
}

// The options of @p rCmd (with @p rArgs, for a group's sub-verb), from the
// table its own `cli_parse` call holds.
std::vector<std::string> completion_options(const std::string& rCmd,
                                            const std::vector<std::string>& rArgs) {
    std::vector<std::string> out;
    meshioplusplus::cli::set_cli_describe(true);
    try {
        cli_run_verb(rCmd, rArgs);
    } catch (const meshioplusplus::cli::CliDescribeRequest& r) {
        for (const CliOptSpec& spec : r.specs) {
            out.push_back("--" + spec.canonical);
            for (const std::string& alias : spec.aliases)
                out.push_back(alias);
        }
    } catch (...) {  // NOLINT(bugprone-empty-catch): group verb has no options
        // A verb that fails before parsing (a group without its sub-verb) has
        // no options of its own to offer.
    }
    meshioplusplus::cli::set_cli_describe(false);
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

std::vector<CompletionVerb> completion_verbs() {
    auto usage = meshioplusplus::detail::make_classic_ostringstream();
    print_usage(usage);
    std::vector<CompletionVerb> verbs;
    for (const auto& [name, alias] : completion_listed(usage.str(), "commands:")) {
        if (name == "completion")
            continue;  // its shells are written out by cmd_completion itself
        CompletionVerb v;
        v.mName = name;
        if (!alias.empty())
            v.mAliases.push_back(alias);
        if (name == "data") {
            auto sub = meshioplusplus::detail::make_classic_ostringstream();
            print_data_usage(sub);
            for (const auto& entry : completion_listed(sub.str(), "subcommands:")) {
                v.mSubverbs.push_back(entry.first);
                for (const std::string& o : completion_options("data", {entry.first}))
                    v.mOptions.push_back(o);
            }
            std::sort(v.mOptions.begin(), v.mOptions.end());
            v.mOptions.erase(std::unique(v.mOptions.begin(), v.mOptions.end()), v.mOptions.end());
        } else {
            v.mOptions = completion_options(name, {});
        }
        verbs.push_back(std::move(v));
    }
    return verbs;
}

std::string completion_join(const std::vector<std::string>& rItems) {
    std::string out;
    for (const std::string& item : rItems)
        out += (out.empty() ? "" : " ") + item;
    return out;
}

// `meshioplusplus completion bash|zsh|fish`: a script the shell sources.
int cmd_completion(const std::vector<std::string>& rArgs) {
    if (rArgs.size() != 1 || (rArgs[0] != "bash" && rArgs[0] != "zsh" && rArgs[0] != "fish"))
        throw std::runtime_error("completion requires one of: bash, zsh, fish");
    const std::string& shell = rArgs[0];
    const std::vector<CompletionVerb> verbs = completion_verbs();
    std::vector<std::string> names;
    for (const CompletionVerb& v : verbs) {
        names.push_back(v.mName);
        names.insert(names.end(), v.mAliases.begin(), v.mAliases.end());
    }
    names.emplace_back("completion");
    std::ostream& o = std::cout;
    const std::string prog = "meshioplusplus";
    if (shell == "bash") {
        o << "# bash completion for " << prog << " (meshioplusplus completion bash)\n"
          << "_meshioplusplus() {\n"
          << "    local cur=\"${COMP_WORDS[COMP_CWORD]}\" opts=\"\" subs=\"\"\n"
          << "    if [ \"$COMP_CWORD\" -eq 1 ]; then\n"
          << "        COMPREPLY=($(compgen -W \"" << completion_join(names) << "\" -- \"$cur\"))\n"
          << "        return\n"
          << "    fi\n"
          << "    case \"${COMP_WORDS[1]}\" in\n";
        for (const CompletionVerb& v : verbs) {
            std::string pattern = v.mName;
            for (const std::string& a : v.mAliases)
                pattern += "|" + a;
            o << "        " << pattern << ") opts=\"" << completion_join(v.mOptions) << "\" subs=\""
              << completion_join(v.mSubverbs) << "\";;\n";
        }
        o << "        completion) subs=\"bash zsh fish\";;\n"
          << "    esac\n"
          << "    if [ \"$COMP_CWORD\" -eq 2 ] && [ -n \"$subs\" ]; then\n"
          << "        COMPREPLY=($(compgen -W \"$subs\" -- \"$cur\"))\n"
          << "    elif [[ \"$cur\" == -* ]]; then\n"
          << "        COMPREPLY=($(compgen -W \"$opts\" -- \"$cur\"))\n"
          << "    else\n"
          << "        COMPREPLY=($(compgen -f -- \"$cur\"))\n"
          << "    fi\n"
          << "}\n"
          << "complete -o filenames -F _meshioplusplus " << prog << "\n";
    } else if (shell == "zsh") {
        o << "#compdef " << prog << "\n"
          << "# zsh completion for " << prog << " (meshioplusplus completion zsh)\n"
          << "_meshioplusplus() {\n"
          << "    local -a opts subs\n"
          << "    if (( CURRENT == 2 )); then\n"
          << "        compadd -- " << completion_join(names) << "\n"
          << "        return\n"
          << "    fi\n"
          << "    case $words[2] in\n";
        for (const CompletionVerb& v : verbs) {
            std::string pattern = v.mName;
            for (const std::string& a : v.mAliases)
                pattern += "|" + a;
            o << "        " << pattern << ") opts=(" << completion_join(v.mOptions) << ") subs=("
              << completion_join(v.mSubverbs) << ");;\n";
        }
        o << "        completion) subs=(bash zsh fish);;\n"
          << "    esac\n"
          << "    if (( CURRENT == 3 )) && (( ${#subs} )); then\n"
          << "        compadd -- $subs\n"
          << "    elif [[ $PREFIX == -* ]]; then\n"
          << "        compadd -- $opts\n"
          << "    else\n"
          << "        _files\n"
          << "    fi\n"
          << "}\n"
          << "compdef _meshioplusplus " << prog << "\n";
    } else {
        o << "# fish completion for " << prog << " (meshioplusplus completion fish)\n"
          << "complete -c " << prog << " -f\n"
          << "complete -c " << prog << " -n __fish_use_subcommand -a '" << completion_join(names)
          << "'\n";
        for (const CompletionVerb& v : verbs) {
            std::string seen = v.mName;
            for (const std::string& a : v.mAliases)
                seen += " " + a;
            if (!v.mSubverbs.empty())
                o << "complete -c " << prog << " -n '__fish_seen_subcommand_from " << seen
                  << "' -a '" << completion_join(v.mSubverbs) << "'\n";
            for (const std::string& opt : v.mOptions) {
                o << "complete -c " << prog << " -n '__fish_seen_subcommand_from " << seen << "' ";
                if (opt.starts_with("--"))
                    o << "-l " << opt.substr(2);
                else if (opt.size() == 2)
                    o << "-s " << opt.substr(1);
                else
                    o << "-o " << opt.substr(1);
                o << "\n";
            }
            o << "complete -c " << prog << " -n '__fish_seen_subcommand_from " << seen << "' -F\n";
        }
        o << "complete -c " << prog
          << " -n '__fish_seen_subcommand_from completion' -a 'bash zsh fish'\n";
    }
    return 0;
}

int main(int argc, char** argv) {
    std::vector<std::string> args(argv + (argc > 0 ? 1 : 0), argv + argc);

    if (args.empty()) {
        print_usage(std::cerr);
        return 2;
    }
    std::string cmd = args[0];
    std::vector<std::string> rest(args.begin() + 1, args.end());

    if (cmd == "-v" || cmd == "--version") {
        std::cout << kVersionText << "\n";
        // The backends this run has: built in, or loaded from a plugin
        // (MESHIOPLUSPLUS_PLUGIN_PATH, see doc/cli.md).
        const auto yes_no = [](bool Has) { return Has ? "yes" : "no"; };
        std::cout << "providers: OpenCASCADE " << yes_no(meshioplusplus::cad_read_has_occt())
                  << ", Netgen " << yes_no(meshioplusplus::tetrahedralize_has_netgen()) << ", MMG "
                  << yes_no(meshioplusplus::mmg_available()) << "\n";
        std::string meshers;
        for (const std::string& r_name : meshioplusplus::tetrahedralize_backends())
            meshers += (meshers.empty() ? "" : ", ") + r_name;
        std::cout << "tetrahedralize backends: auto, " << meshers << "\n";
        std::string quads;
        for (const std::string& r_name : meshioplusplus::remesh_quads_backends())
            quads += (quads.empty() ? "" : ", ") + r_name;
        std::cout << "quad remeshers: " << (quads.empty() ? std::string("none") : quads) << "\n";
        meshioplusplus::cli::find_viewer();  // registers the one this build links
        std::string viewers;
        for (const std::string& r_name : meshioplusplus::viewer_names())
            viewers += (viewers.empty() ? "" : ", ") + r_name;
        std::cout << "viewers: " << (viewers.empty() ? std::string("none") : viewers) << "\n";
        return 0;
    }
    if (cmd == "-h" || cmd == "--help") {
        print_usage(std::cout);
        return 0;
    }

    try {
        const int rc = cli_run_verb(cmd, rest);
        if (rc != kUnknownVerb)
            return rc;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }

    std::cerr << "error: unknown command '" << cmd << "'\n\n";
    print_usage(std::cerr);
    return 2;
}
