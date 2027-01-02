# Test suite for the meshio++ Julia binding.
#
# The fixture mirrors tests/fortran/test_fortran_api.f90 deliberately: 5 points
# x 3 dims, 2 tetra x 4 nodes, 3-component vector data, and coordinates that
# are asymmetric in every axis. Nothing about it is square, so a transposed
# array mapping or a missed 1-based shift cannot cancel out and pass anyway.

using Test
using MeshioPlusPlus
import MeshioPlusPlus as mio

# The same numbers the Fortran test uses, in Julia's (dim, num_points) shape.
const POINTS = Float64[0.0 1.1 0.4 0.6 1.4
                       0.0 0.2 1.2 0.7 1.5
                       0.0 0.3 0.5 1.3 1.6]
# (nodes_per_cell, num_cells), 1-based.
const CONN = Int64[1 2
                   2 3
                   3 4
                   4 5]
const VEC = Float64[10.0 20.0 30.0 40.0 50.0
                    11.0 21.0 31.0 41.0 51.0
                    12.0 22.0 32.0 42.0 52.0]

"""Build the reference mesh from raw arrays."""
function fixture()
    m = Mesh()
    set_points!(m, POINTS)
    add_cell_block!(m, "tetra", CONN)
    add_point_data!(m, "displacement", VEC)
    add_point_data!(m, "temperature", Float64[1.0, 2.0, 3.0, 4.0, 5.0])
    append_cell_data!(m, "material", Int64[7, 9])
    m
end

@testset "MeshioPlusPlus" begin

@testset "introspection" begin
    @test !isempty(version())
    @test mesh_backend() in ("meshio", "native", "kratos")
    @test !isempty(library_path())
    @test format_readable("vtu")
    @test format_writable("vtu")
    @test format_writable("openfoam")       # writable since v9.20.0
    @test !format_readable("nonexistent")
    @test cell_type_num_nodes("tetra10") == 10
    @test cell_type_dimension("triangle") == 2
    @test cell_type_num_nodes("polygon") == -1   # variable-size
end

@testset "build and inspect" begin
    m = fixture()
    @test num_points(m) == 5
    @test point_dim(m) == 3
    @test num_cell_blocks(m) == 1
    @test num_cells(m) == 2
    @test cell_block_type(m, 1) == "tetra"
    @test cell_block_types(m) == ["tetra"]

    info = cell_block_info(m, 1)
    @test info.num_cells == 2
    @test info.nodes_per_cell == 4
    @test !info.is_ragged

    # Data names come back sorted, on every backend.
    @test point_data_names(m) == ["displacement", "temperature"]
    @test cell_data_names(m) == ["material"]
    @test num_point_data(m) == 2
    @test cell_data_num_blocks(m, "material") == 1
    close(m)
end

@testset "PCD LZF write options" begin
    mktempdir() do dir
        m = Mesh()
        set_points!(m, Float64[1 4; 2 5; 3 6])
        path = joinpath(dir, "cloud.pcd")
        mio.write(m, path; codec="lzf")
        @test occursin("DATA binary_compressed\n", String(Base.read(path)))
        back = mio.read(path)
        @test points(back) == points(m)
        @test_throws Exception mio.write(m, path; codec="lzf", encoding="ascii")
        @test_throws Exception mio.write(m, joinpath(dir, "bad.vtu"); codec="lzf")
        close(back)
        close(m)
    end
end

@testset "MED named meshes" begin
    if format_writable("med")
        mktempdir() do dir
            first = fixture()
            second = fixture()
            add_point_data!(second, "temperature", Float64[6, 7, 8, 9, 10])
            path = joinpath(dir, "multi.med")
            write_med_multi(path, [first, second], ["z_mesh", "a_mesh"])
            @test med_mesh_names(path) == ["z_mesh", "a_mesh"]
            selected = read_med_named(path, "a_mesh")
            @test points(selected) == points(second)
            @test point_data(selected, "temperature") == point_data(second, "temperature")
            @test_throws Exception read_med_named(path, "missing")
            @test_throws Exception write_med_multi(path, [first, second], ["same", "same"])
            @test med_mesh_names(path) == ["z_mesh", "a_mesh"]
            close(selected)
            close(first)
            close(second)
        end
    end
end

@testset "glTF options" begin
    mktempdir() do dir
        m = fixture()
        path = joinpath(dir, "colored.gltf")
        write_gltf(m, path; color_by="temperature", cmap="turbo", up_axis="x",
                   scale=0.001, vmin=1, vmax=5)
        @test occursin("COLOR_0", Base.read(path, String))
        @test isfile(joinpath(dir, "colored.bin"))
        @test_throws Exception write_gltf(m, path; scale=-1)
        @test_throws Exception write_gltf(m, path; color_by="temperature", component=0)
        @test_throws ArgumentError write_gltf(m, path; compression="draco")
        packed = joinpath(dir, "packed.glb")
        try
            write_gltf(m, packed; compression="meshopt")
            @test isfile(packed)
        catch e
            # a build without meshoptimizer names the option
            @test e isa MeshioError && occursin("MESHOPT", sprint(showerror, e))
        end
        close(m)
    end
end

@testset "native Gmsh 4.0 read" begin
    mktempdir() do dir
        path = joinpath(dir, "legacy40.msh")
        Base.write(path, """\$MeshFormat
4.0 0 8
\$EndMeshFormat
\$Nodes
1 3
22 2 0 3
30 1 0 0
10 0 0 0
20 0 1 0
\$EndNodes
\$Elements
1 1
22 2 2 1
90 10 30 20
\$EndElements
""")
        m = mio.read(path; format="gmsh")
        @test num_points(m) == 3
        @test cell_block_type(m, 1) == "triangle"
        @test connectivity(m, 1) == reshape(Int64[2, 1, 3], 3, 1)
        @test !("gmsh:dim_tags" in point_data_names(m))
        close(m)
    end
end

@testset "Gmsh periodic side channel" begin
    mktempdir() do dir
        path = joinpath(dir, "periodic.msh")
        Base.write(path, """\$MeshFormat
4.0 0 8
\$EndMeshFormat
\$Nodes
1 3
22 2 0 3
30 1 0 0
10 0 0 0
20 0 1 0
\$EndNodes
\$Elements
1 1
22 2 2 1
90 10 30 20
\$EndElements
\$Periodic
1
1 12 33
3
30 10
20 10
30 10
\$EndPeriodic
""")
        @test_throws MeshioError mio.read(path; format="gmsh")
        mesh, info = read_with_info(path; format="gmsh")
        @test format_name(info) == "gmsh"
        copied = gmsh_info(info)
        @test isempty(copied.bounding_entities)
        @test copied.periodic[1].entity == (1, 12, 33)
        @test isempty(copied.periodic[1].affine)
        @test copied.periodic[1].node_pairs == reshape(Int64[1, 2, 3, 2, 1, 2], 2, 3)
        for format in ("gmsh", "gmsh22")
            output = joinpath(dir, "output.msh")
            write_with_info(mesh, info, output; format)
            back, back_info = read_with_info(output; format="gmsh")
            @test gmsh_info(back_info).periodic == copied.periodic
            close(back); close(back_info)
        end
        @test_throws MeshioError mdpa_info(info)
        close(mesh); close(info)
        @test copied.periodic[1].node_pairs[2, 2] == 2
        @test_throws MeshioError gmsh_info(info)
    end
end

@testset "Kratos CAD JSON B-rep side channel" begin
    mktempdir() do dir
        path = joinpath(dir, "plate.cad.json")
        Base.write(path, """{"breps": [{"brep_id": 1, "faces": [{"brep_id": 2, "surface": {
            "is_trimmed": true, "degrees": [1, 1], "knot_vectors": [[0, 1], [0, 1]],
            "control_points": [[1, [0, 0, 0, 1]], [2, [2, 0, 0, 1]], [3, [0, 2, 0, 1]], [4, [2, 2, 0, 1]]]},
            "boundary_loops": [{"loop_type": "outer", "trimming_curves": [
              {"trim_index": 0, "curve_direction": true, "parameter_curve": {"degree": 1,
               "knot_vector": [0, 0, 1, 1], "active_range": [0, 1],
               "control_points": [[[0, 0, 0, 1]], [[1, 0, 0, 1]]]}}]}]}],
            "edges": [{"brep_id": 3, "topology": [{"brep_id": 2, "trim_index": 0}]}]}]}""")
        mesh, info = read_with_info(path)
        @test format_name(info) == "cad_json"
        b = brep_info(info)
        @test length(b.faces) == 1
        f = b.faces[1]
        @test f.id == 2 && f.patch == 1 && f.trimmed && f.reduced_knots
        @test f.control_point_ids == [1, 2, 3, 4]
        @test b.patches[1].knots[1] == [0.0, 0.0, 1.0, 1.0]
        @test size(b.patches[1].control_points) == (3, 4)
        @test f.loops[1].type == "outer"
        @test f.loops[1].trims[1].trim_index == 0
        @test size(f.loops[1].trims[1].curve.control_points) == (3, 2)
        @test b.edges[1].curve === nothing
        @test b.edges[1].topology[1].relative_direction == -1
        @test b.breps[1].edges == [1]
        output = joinpath(dir, "output.cad.json")
        write_with_info(mesh, info, output)
        back, back_info = read_with_info(output)
        @test brep_info(back_info).patches == b.patches
        close(back); close(back_info)
        @test_throws MeshioError nurbs_info(info)
        close(mesh); close(info)
    end
end

@testset "MFEM NURBS side channel" begin
    mktempdir() do dir
        path = joinpath(dir, "annulus.mesh")
        w = "0.70710678118654757"
        Base.write(path, join(["MFEM NURBS mesh v1.0", "dimension", "2", "elements", "1",
                               "5 3 0 1 2 3", "boundary", "0", "edges", "4", "0 0 1", "0 3 2",
                               "1 0 3", "1 1 2", "vertices", "4", "knotvectors", "2",
                               "2 3 0 0 0 1 1 1", "1 2 0 0 1 1", "weights", "1", "1", "1", "1",
                               w, w, "FiniteElementSpace", "FiniteElementCollection: NURBS2",
                               "VDim: 2", "Ordering: 1", "1 0", "0 1", "0 2", "2 0", "1 1",
                               "2 2"], "\n") * "\n")
        mesh, info = read_with_info(path; format="mfem")
        @test format_name(info) == "mfem"
        copied = nurbs_info(info)
        @test length(copied.patches) == 1
        p = copied.patches[1]
        @test p.degrees == Int32[2, 1]
        @test p.knots[2] == [0.0, 0.0, 1.0, 1.0]
        @test size(p.control_points) == (2, 6)
        @test p.control_points[:, 2] == [1.0, 1.0]
        @test p.weights[2] == sqrt(0.5)
        @test isempty(copied.field_names)
        @test copied.topology.num_vertices == 4
        @test copied.topology.patch_vertices[:, 1] == [1, 2, 3, 4]
        @test copied.topology.edges[:, 1] == [0, 1, 2]
        @test copied.cell_patch == [1]
        output = joinpath(dir, "output.mesh")
        write_with_info(mesh, info, output; format="mfem")
        @test startswith(Base.read(output, String), "MFEM NURBS mesh v1.0")
        back, back_info = read_with_info(output; format="mfem")
        @test nurbs_info(back_info).patches == copied.patches
        close(back); close(back_info)
        # the isogeometric layer: refine, write back, evaluate
        fine, refined = iga_refine(info; subdivisions=3, elevate=1)
        @test format_name(refined) == "mfem"
        @test nurbs_info(refined).patches[1].degrees == Int32[3, 2]
        write_with_info(fine, refined, joinpath(dir, "refined.mesh"); format="mfem")
        uv = [0.3 0.9; 0.7 0.2]
        a = iga_evaluate(info, 1, uv; derivatives=1)
        c2 = iga_evaluate(info, 1, uv; derivatives=2)
        @test size(c2.second_derivatives) == (2, 2, 2, 2)
        @test c2.second_derivatives[:, 1, 2, :] == c2.second_derivatives[:, 2, 1, :]
        @test a.second_derivatives === nothing
        b = iga_evaluate(refined, 1, uv)
        @test size(a.points) == (2, 2)
        @test maximum(abs.(a.points .- b.points)) < 1e-13
        @test size(a.derivatives) == (2, 2, 2)
        @test a.normals === nothing && a.inside === nothing && isempty(a.fields)
        @test_throws MeshioError iga_evaluate(info, 1, reshape([2.0, 0.5], 2, 1))
        # closest point: the annulus is a surface in 2-D here
        cp = iga_closest_point(info, [3.0 0.0; 0.0 1.5])
        @test size(cp.params) == (2, 2)
        @test cp.points[:, 1] ≈ [2.0, 0.0] atol = 1e-12
        @test cp.distances ≈ [1.0, 0.0] atol = 1e-10
        @test_throws MeshioError iga_closest_point(info, reshape([3.0, 0.0], 2, 1); patch=4)
        # knot removal undoes the refinement's insertions: two knots per direction
        red_mesh, red_info, rep = iga_remove_knots(refined; direction=1)
        @test rep.num_removed == 2 && rep.removed == [1, 1] && rep.requested == [1, 1]
        @test rep.knots ≈ [1 / 3, 2 / 3]
        @test nurbs_info(red_info).patches[1].degrees == Int32[3, 2]
        @test_throws MeshioError iga_remove_knots(refined; knots=[0.5])
        @test_throws MeshioError iga_remove_knots(refined; direction=4)
        close(red_mesh); close(red_info)
        # Bezier extraction: the annulus has unequal degrees; a bi-quadratic square
        # is one Bezier cell of nine points
        @test_throws MeshioError iga_bezier_extract(info, 1)
        square = joinpath(dir, "square.mesh")
        write(square, join(["MFEM NURBS mesh v1.0", "dimension", "2", "elements", "1",
            "5 3 0 1 2 3", "boundary", "0", "edges", "4", "0 0 1", "0 3 2", "1 0 3", "1 1 2",
            "vertices", "4", "knotvectors", "2", "2 3 0 0 0 1 1 1", "2 3 0 0 0 1 1 1",
            "weights", fill("1", 9)...,
            "FiniteElementSpace", "FiniteElementCollection: NURBS2", "VDim: 2", "Ordering: 1",
            "0 0", "1 0", "1 1", "0 1", "0.5 0", "0.5 1", "0 0.5", "1 0.5", "0.5 0.5"], "\n") * "\n")
        sq_mesh, sq_info = read_with_info(square; format="mfem")
        bez = iga_bezier_extract(sq_info)
        @test num_points(bez) == 9
        @test_throws MeshioError iga_bezier_extract(sq_info, 2)
        close(bez); close(sq_mesh); close(sq_info)
        sampled, mapped = iga_sample(info)
        @test format_name(mapped) == "mfem"
        close(sampled); close(mapped); close(fine); close(refined)
        @test_throws MeshioError gmsh_info(info)
        close(mesh); close(info)
    end
end

@testset "mesh_cad_surface" begin
    mktempdir() do dir
        path = joinpath(dir, "triangle.cad.json")
        write(path, """{"breps": [{"brep_id": 1, "faces": [{"brep_id": 2,
            "surface": {"is_trimmed": true, "degrees": [1, 1], "knot_vectors": [[0, 2], [0, 2]],
              "control_points": [[1, [0, 0, 0, 1]], [2, [2, 0, 0, 1]], [3, [0, 2, 0, 1]], [4, [2, 2, 0, 1]]]},
            "boundary_loops": [{"loop_type": "outer", "trimming_curves": [
              {"trim_index": 0, "curve_direction": true, "parameter_curve": {"degree": 1,
               "knot_vector": [0, 0, 1, 1], "active_range": [0, 1], "control_points": [[[0, 0, 0, 1]], [[1.5, 0, 0, 1]]]}},
              {"trim_index": 1, "curve_direction": true, "parameter_curve": {"degree": 1,
               "knot_vector": [0, 0, 1, 1], "active_range": [0, 1], "control_points": [[[1.5, 0, 0, 1]], [[0, 1.5, 0, 1]]]}},
              {"trim_index": 2, "curve_direction": true, "parameter_curve": {"degree": 1,
               "knot_vector": [0, 0, 1, 1], "active_range": [0, 1], "control_points": [[[0, 1.5, 0, 1]], [[0, 0, 0, 1]]]}}]}]}],
            "edges": []}]}""")
        mesh, info = read_with_info(path)
        r = mesh_cad_surface(info; target_size=0.1)
        @test r.num_faces == 1 && r.num_failed == 0
        @test r.num_triangles > 100
        @test r.num_points == num_points(r.mesh)
        @test r.min_angle_deg > 10
        @test r.faces[1].status == "ok" && r.faces[1].reason == ""
        @test isempty(r.warnings)
        @test_throws MeshioError mesh_cad_surface(info; target_size=0.0)
        @test r.min_input_angle_deg == 180.0 && isempty(r.corners)
        # v17.15.0: refined to 25 degrees and smoothed; the two 45-degree
        # corners are reported.
        q = mesh_cad_surface(info; target_size=0.1, min_angle=25, smooth_iterations=2,
                             smooth_method="odt")
        @test q.min_angle_deg >= 25 - 1e-9
        @test q.num_smoothed > 0
        @test isapprox(q.min_input_angle_deg, 45; atol=1e-9)
        @test sum(q.angle_histogram) == 3 * q.num_triangles
        @test length(q.corners) == 2
        @test all(c -> c.face == 1 && !c.pole && isapprox(c.angle_deg, 45; atol=1e-9), q.corners)
        @test_throws ArgumentError mesh_cad_surface(info; target_size=0.1, smooth_method="none")
        @test_throws MeshioError mesh_cad_surface(info; target_size=0.1, min_angle=60)
        close(q.mesh)
        # v17.16.0: curved triangles, their nodes on the geometry.
        for (order, tri) in ((2, "triangle6"), (3, "triangle10"))
            c = mesh_cad_surface(info; target_size=0.1, order=order)
            @test c.num_triangles == r.num_triangles
            @test c.num_points > r.num_points
            @test c.num_curved_straightened == 0
            @test tri in cell_block_types(c.mesh)
            close(c.mesh)
        end
        @test_throws MeshioError mesh_cad_surface(info; target_size=0.1, order=4)
        # v17.18.0: the size field and pole rings.
        s = mesh_cad_surface(info; target_size=0.1, grading=1.3, curvature_deviation=0.01,
                             cells_across_gaps=2.0, pole_rings=2)
        @test s.num_failed == 0
        close(s.mesh)
        @test_throws MeshioError mesh_cad_surface(info; target_size=0.1, grading=0.5)
        # v17.19.0: a size given to face 1 (1-based) refines it.
        g = mesh_cad_surface(info; target_size=0.1, face_sizes=Dict(1 => 0.025))
        @test g.num_failed == 0 && g.num_triangles > 400
        @test g.faces[1].limited_by_edges isa Vector{Int}
        @test g.virtual_edges == Vector{Int}[]
        close(g.mesh)
        @test_throws MeshioError mesh_cad_surface(info; target_size=0.1, face_sizes=[7 => 0.025])
        # v17.20.0: a planar face is never flattened, and nothing is a sliver.
        x = mesh_cad_surface(info; target_size=0.1, reparam_condition_number=4.0,
                             model_tolerances=true, virtual_faces=true)
        @test x.num_failed == 0
        @test isempty(x.reparametrised) && isempty(x.merged_faces) && isempty(x.tolerance_uses)
        @test isempty(x.lopped_corners)
        close(x.mesh)
        # Corner lopping at 20 degrees: the two 45-degree corners, under the
        # straight-segment bound.
        l = mesh_cad_surface(info; target_size=0.1, min_angle=20.0, lop_corners=true)
        @test length(l.lopped_corners) == 2
        @test all(c -> c.face == 1 && isapprox(c.angle_deg, 45.0; atol=1e-9) &&
                       20.7 < c.stated_bound_deg < 20.71 && c.guaranteed && isempty(c.reason),
                  l.lopped_corners)
        close(l.mesh)
        @test_throws MeshioError mesh_cad_surface(info; target_size=0.1,
                                                  reparam_condition_number=0.5)
        # A metric error without a metric background is refused (roadmap 6.10.2).
        @test_throws MeshioError mesh_cad_surface(info; target_size=0.1, metric_error=1.0)
        # Quads (roadmap 6.8) and untangling (6.6.3).
        q = mesh_cad_surface(info; target_size=0.1, min_angle=25.0, quads="dominant")
        @test q.num_quads > 0 && q.min_quad_scaled_jacobian > 0
        @test q.min_metric_angle == 0.0
        close(q.mesh)
        @test_throws ArgumentError mesh_cad_surface(info; target_size=0.1, quads="hex")
        g = mesh_cad_surface(info; target_size=0.1, min_angle=25.0, quads="dominant",
                             quad_pairs="greedy")
        @test g.num_quads > 0
        close(g.mesh)
        @test_throws ArgumentError mesh_cad_surface(info; target_size=0.1, quads="dominant",
                                                    quad_pairs="best")
        @test_throws MeshioError mesh_cad_surface(info; target_size=0.1, untangle=true)
        u = mesh_cad_surface(info; target_size=0.1, order=2, untangle=true)
        @test u.num_untangled == 0
        close(u.mesh)
        # Projection back onto the model (roadmap 6.10.1) moves nothing.
        p = project_to_cad(r.mesh, info)
        @test p.num_projected == num_points(r.mesh) && p.max_move < 1e-12
        @test 0 <= p.num_on_curves <= p.num_on_edges
        @test isempty(p.outside_trim)
        close(p.mesh)
        # Boundary layers (roadmap 6.9) grown from the triangle are wedges.
        b = boundary_layer(r.mesh; first_height=0.01, num_layers=2)
        @test b.num_wedges > 0 && b.min_scaled_jacobian > 0
        close(b.mesh)
        @test_throws MeshioError boundary_layer(r.mesh; first_height=0.0)
        @test b.num_fewer_layers == 0 && b.num_front_crossings >= 0
        bl = boundary_layer(r.mesh; first_height=0.01, num_layers=2, collapse="layers",
                            normal_smooth_iterations=2, front_check=false)
        @test bl.num_wedges > 0 && bl.num_front_crossings == 0
        close(bl.mesh)
        @test_throws ArgumentError boundary_layer(r.mesh; first_height=0.01, collapse="rows")
        @test_throws MeshioError boundary_layer(r.mesh; first_height=0.01,
                                                normal_smooth_iterations=5000)
        @test_throws MeshioError project_to_cad(mesh, info)
        close(r.mesh); close(mesh); close(info)
    end
end

@testset "column-major shape identity" begin
    m = fixture()
    p = points(m)
    # (dim, num_points) in Julia == the C API's row-major (num_points, dim):
    # the SAME memory, never transposed. If a transpose had crept in, this
    # non-square 3x5 fixture would come back 5x3 or scrambled.
    @test size(p) == (3, 5)
    @test p == POINTS
    @test p[:, 2] == [1.1, 0.2, 0.3]      # point 2's coordinates
    @test p[1, :] == [0.0, 1.1, 0.4, 0.6, 1.4]  # every point's x

    # A 3-component vector field is (components, num_points) here.
    d = point_data(m, "displacement")
    @test size(d) == (3, 5)
    @test d == VEC
    # A scalar field stays a plain vector.
    @test point_data(m, "temperature") == [1.0, 2.0, 3.0, 4.0, 5.0]
    @test cell_data(m, "material", 1) == Int64[7, 9]
    close(m)
end

@testset "1-based copying vs 0-based borrowing" begin
    m = fixture()
    c1 = connectivity(m, 1)             # copy, 1-based
    c0 = parent(connectivity_ptr(m, 1)) # borrow, 0-based (the ABI's own)
    @test size(c1) == (4, 2)
    @test c1 == CONN
    @test c1 == c0 .+ 1                 # exactly the documented relationship
    @test eltype(c0) == Int64
    close(m)
end

@testset "ragged (polygon / polyhedron) connectivity" begin
    # Before meshio++ 9.15 the C ABI could neither build nor read one of these,
    # so this whole testset is new ground rather than a regression guard.
    m = Mesh()
    set_points!(m, Float64[0.0 1.0 1.0 0.0 2.0
                           0.0 0.0 1.0 1.0 0.5
                           0.0 0.0 0.0 0.0 0.0])
    # A quad then a triangle -- the point of a jagged block.
    rows = [[1, 2, 3, 4], [2, 5, 3]]
    add_polygon_block!(m, "polygon", rows)
    # A 4-face tetrahedron then a 3-face sliver: different face counts, so the
    # cell offsets carry real information.
    cells = [[[1, 2, 3], [1, 4, 2], [2, 4, 3], [3, 4, 1]],
             [[2, 3, 5], [3, 4, 5], [4, 2, 5]]]
    add_polyhedron_block!(m, "polyhedron", cells)

    @test num_cell_blocks(m) == 2
    i1 = cell_block_info(m, 1)
    @test i1.is_ragged && !i1.is_polyhedron
    @test i1.num_cells == 2 && i1.nodes_per_cell == 0
    @test i1.num_faces == 2 && i1.num_nodes == 7
    i2 = cell_block_info(m, 2)
    @test i2.is_ragged && i2.is_polyhedron
    @test i2.num_cells == 2 && i2.num_faces == 7 && i2.num_nodes == 21

    @test polygon_block(m, 1) == rows
    @test polyhedron_block(m, 2) == cells

    # Each accessor refuses the wrong shape by name rather than returning
    # something plausible-but-wrong.
    @test_throws ArgumentError polyhedron_block(m, 1)
    @test_throws ArgumentError polygon_block(m, 2)
    @test_throws MeshioPlusPlus.MeshioError connectivity(m, 1)
    @test_throws Exception polygon_block(m, 3)   # out of range
    close(m)
end

@testset "zero-copy borrow really aliases" begin
    m = fixture()
    b = points_ptr(m)
    @test size(b) == (3, 5)
    @test b[1, 2] == 1.1
    # Writing through the borrow must be visible to the mesh, or it is not a
    # borrow at all.
    b[1, 2] = 99.0
    @test points(m)[1, 2] == 99.0
    close(m)
end

@testset "borrow window is enforced" begin
    m = fixture()
    b = points_ptr(m)
    @test b[1, 2] == 1.1                     # readable inside the window

    # A MUTATING call ends the window. The C API says a borrowed pointer stays
    # valid only until the next mutating mio_mesh_* call; rather than let a
    # stale read succeed by luck, using the borrow afterwards must throw.
    add_point_data!(m, "extra", Float64[1.0, 2.0, 3.0, 4.0, 5.0])
    @test_throws BorrowError b[1, 2]
    @test_throws BorrowError size(b)

    # A fresh borrow works again.
    b2 = points_ptr(m)
    @test b2[1, 2] == 1.1

    # Closing the mesh also ends every window.
    close(m)
    @test_throws BorrowError b2[1, 2]

    # A read-only accessor does NOT end the window (C API rule 3).
    m2 = fixture()
    b3 = points_ptr(m2)
    _ = num_points(m2); _ = points(m2); _ = connectivity(m2, 1)
    @test b3[1, 2] == 1.1
    close(m2)
end

@testset "file round-trip" begin
    mktempdir() do dir
        m = fixture()
        for ext in ("vtu", "vtk")
            path = joinpath(dir, "mesh.$ext")
            mio.write(m, path)
            @test isfile(path)
            r = mio.read(path)
            @test num_points(r) == 5
            @test point_dim(r) == 3
            @test cell_block_type(r, 1) == "tetra"
            @test points(r) ≈ POINTS
            @test connectivity(r, 1) == CONN
            @test point_data(r, "displacement") ≈ VEC
            @test meshes_equal(m, r; atol=1e-10, rtol=1e-10)
            close(r)
        end

        # convert() never materializes a mesh for the caller.
        src = joinpath(dir, "mesh.vtu")
        dst = joinpath(dir, "converted.vtk")
        mio.convert(src, dst)
        @test isfile(dst)

        # sniff_format reads the leading bytes, not the extension.
        @test mio.sniff_format(src) == "vtu"
        close(m)
    end
end

@testset "selective read and metadata" begin
    mktempdir() do dir
        path = joinpath(dir, "mesh.vtu")
        m = fixture()
        mio.write(m, path)
        close(m)

        r = mio.read(path; options=ReadOptions(points_only=true))
        @test num_points(r) == 5
        @test isempty(point_data_names(r))    # every array skipped
        close(r)

        # `arrays=[...]` keeps only what is named; the empty vector is NOT the
        # same request as `nothing` (which keeps everything).
        r2 = mio.read(path; options=ReadOptions(arrays=["temperature"]))
        @test point_data_names(r2) == ["temperature"]
        close(r2)
        r3 = mio.read(path; options=ReadOptions(arrays=String[]))
        @test isempty(point_data_names(r3))
        close(r3)

        meta = read_metadata(path)
        @test meta.num_points == 5
        @test meta.point_dim == 3
        @test meta.num_cells == 2
        @test meta.num_cell_blocks == 1
        @test meta.cell_blocks[1].type == "tetra"
        @test meta.cell_blocks[1].num_cells == 2
        @test !meta.cell_blocks[1].is_ragged
        @test "temperature" in meta.point_data_names
        @test reader_supports_options("vtu")
    end
end

@testset "piece switch on a VTKHDF file" begin
    # A plain file has exactly one piece, so piece=0 (and piece=-1) are that piece,
    # piece=1 is out of range and must fail naming the count -- and the default
    # (piece=nothing) is the merged mesh, exactly what a read always returned.
    @test ReadOptions().piece === nothing
    @test ReadOptions(piece=-1).piece == -1
    mktempdir() do dir
        path = joinpath(dir, "mesh.vtkhdf")
        m = fixture()
        # VTKHDF is HDF5-backed, and a library built without HDF5 compiles it out.
        written = try
            mio.write(m, path)
            true
        catch e
            (e isa MeshioError && occursin("HDF5", sprint(showerror, e))) || rethrow()
            false
        end
        close(m)

        if !written
            @info "skipping the VTKHDF read half: this library has no HDF5 support"
        else
            whole = mio.read(path)
            @test num_points(whole) == 5
            close(whole)
            for k in (0, -1)
                r = mio.read(path; options=ReadOptions(piece=k))
                @test num_points(r) == 5
                close(r)
            end
            err = try
                mio.read(path; options=ReadOptions(piece=1))
                nothing
            catch e
                e
            end
            @test err !== nothing
            @test occursin("1 piece", sprint(showerror, err))
        end
    end
end

@testset "regions round-trip" begin
    m = fixture()
    add_region!(m, "inlet", :point, [1, 3, 5])
    add_region!(m, "solid", :cell, [1, 2]; dim=3, tag=17)
    # (cell, facet) pairs: column-major, so 2 rows x N columns.
    add_region!(m, "wall", :side, Int64[1 2; 0 2])

    rs = regions(m)
    @test length(rs) == 3
    by_name = Dict(r.name => r for r in rs)

    inlet = by_name["inlet"]
    @test inlet.kind === :point
    @test vec(inlet.entries) == [1, 3, 5]     # 1-based, as given

    solid = by_name["solid"]
    @test solid.kind === :cell
    @test solid.dim == 3
    @test solid.tag == 17
    @test vec(solid.entries) == [1, 2]

    wall = by_name["wall"]
    @test wall.kind === :side
    @test size(wall.entries) == (2, 2)
    # Canonicalized (sorted lexicographically on the pair) by the core. The
    # CELL column is 1-based here; the FACET column is an ordinal within the
    # cell type, not a mesh index, so it is NOT shifted -- the same rule the
    # Fortran module follows.
    @test wall.entries[1, :] == [1, 2]        # cells, 1-based
    @test wall.entries[2, :] == [0, 2]        # facets, unshifted

    @test_throws ArgumentError add_region!(m, "bad", :point, [0, 1])   # 0 is not 1-based
    @test_throws ArgumentError add_region!(m, "bad", :side, [1, 2])    # needs pairs
    close(m)
end

@testset "regions survive a file round-trip" begin
    mktempdir() do dir
        m = Mesh()
        set_points!(m, POINTS)
        add_cell_block!(m, "triangle", Int64[1 2; 2 3; 3 4])
        add_region!(m, "physical", :cell, [1, 2]; dim=2, tag=5)

        # Abaqus is one of the two Phase-1 region formats. Its *ELSET has no
        # notion of a dimension or an integer tag, so those come back
        # unspecified (-1) -- the group itself is what survives.
        path = joinpath(dir, "mesh.inp")
        mio.write(m, path)
        r = mio.read(path)
        got = only(filter(x -> x.name == "physical", regions(r)))
        @test got.kind === :cell
        @test vec(got.entries) == [1, 2]
        close(r); close(m)
    end
end

@testset "operations: geometry" begin
    m = fixture()

    surf = extract_surface(m)
    @test num_points(surf) > 0
    @test cell_block_type(surf, 1) == "triangle"
    close(surf)

    surf2 = extract_surface(m; record_parent_ids=true)
    @test "surface:parent_cell" in cell_data_names(surf2)
    close(surf2)

    skin = extract_skin(m; linearize=true)
    @test num_cells(skin) > 0
    close(skin)

    q = attach_quality(m)
    @test any(startswith(n, "quality:") for n in cell_data_names(q))
    close(q)

    qc = quality_counts(m)
    @test qc.num_cells == 2

    st = stats(m)
    @test st.num_points == 5
    @test st.num_cells == 2
    @test st.bbox_min[1] ≈ 0.0
    @test st.bbox_max[1] ≈ 1.4
    @test st.extent[1] ≈ 1.4

    @test compute_bandwidth(m) >= 0
    close(m)
end

@testset "operations: transform" begin
    m = fixture()
    M = [1.0 0 0 2.0
         0 1.0 0 3.0
         0 0 1.0 4.0
         0 0 0 1.0]
    t = mio.transform(m, M)
    p = points(t)
    @test p[:, 1] ≈ [2.0, 3.0, 4.0]          # the origin moved by the translation
    @test p[:, 2] ≈ POINTS[:, 2] .+ [2.0, 3.0, 4.0]
    @test connectivity(t, 1) == CONN         # topology untouched
    close(t); close(m)
    @test_throws ArgumentError mio.transform(fixture(), [1.0 0; 0 1.0])
end

@testset "operations: refine and the map sentinel" begin
    m = fixture()
    r = refine(m; levels=1)
    @test num_cells(r.mesh) == 16            # 2 tetra -> 8 children each
    # Refinement never prunes, so the point map is the identity -- and it is
    # 1-based here, like every copied index array.
    @test r.point_map == collect(1:5)
    @test length(r.cell_maps) == 1
    @test r.cell_maps[1] == [1, 9]           # each parent's first child, 1-based
    close(r.mesh)

    # convert_cells CAN prune, and a pruned point is reported as 0 -- never a
    # valid 1-based index, so the sentinel stays unambiguous (Fortran's rule).
    c = convert_cells(m, "simplexify")
    @test num_cells(c.mesh) == 2             # a tetra is already a simplex
    @test all(>=(0), c.point_map)
    close(c.mesh)
    close(m)
end

@testset "operations: tessellate (curved cells)" begin
    # One straight-sided tetra10: two levels give 35 points and 64 tetras.
    m = Mesh()
    set_points!(m, [0.0 1.0 0.0 0.0 0.5 0.5 0.0 0.0 0.5 0.0;
                    0.0 0.0 1.0 0.0 0.0 0.5 0.5 0.0 0.0 0.5;
                    0.0 0.0 0.0 1.0 0.0 0.0 0.0 0.5 0.5 0.5])
    add_cell_block!(m, "tetra10", reshape(collect(1:10), 10, 1))
    t = tessellate(m)
    @test t.num_curved_source_cells == 1
    @test t.num_points == 35
    @test num_points(t.mesh) == 35
    @test t.num_cells == 64
    @test t.num_boundary_facets == 64
    @test t.num_interior_facets == 96
    @test t.num_facets_with_bad_count == 0
    @test point_data(t.mesh, "tessellate:source_point")[1:5] == [0, 1, 2, 3, -1]
    close(t.mesh)
    s = tessellate(m; levels=1, record_stencil=true)
    @test s.num_cells == 8
    @test size(point_data(s.mesh, "tessellate:weights")) == (27, 10)
    close(s.mesh)
    p = tessellate(m; curved=false)
    @test p.num_pass_through_source_cells == 1
    close(p.mesh)
    @test_throws MeshioError tessellate(m; levels=-1)
    close(m)
end

@testset "operations: subdivide (polyhedral refinement)" begin
    m = fixture()
    s = subdivide(m; record_parent_ids=true)
    @test num_cell_blocks(s.mesh) == 1
    @test cell_block_type(s.mesh, 1) == "polyhedron"
    info = cell_block_info(s.mesh, 1)
    @test info.is_polyhedron
    @test info.num_cells == 8                # 2 tetra, 4 faces each -> 8 children
    @test num_points(s.mesh) == num_points(m) + 2  # one interior apex per parent

    # No point map (subdivide never prunes/renumbers a point); cell_maps is
    # per-block, first-child, 1-based -- the second parent's children start
    # right after the first parent's 4.
    @test length(s.cell_maps) == 1
    @test s.cell_maps[1] == [1, 5]
    @test "subdivide:parent_cell" in cell_data_names(s.mesh)
    close(s.mesh)
    close(m)
end

@testset "operations: tet_to_poly / poly_to_tet" begin
    m = fixture()  # 2 tetra sharing one face, 5 vertices
    d = tet_to_poly(m; record_vertex_ids=true)
    @test num_cell_blocks(d.mesh) == 1
    @test cell_block_type(d.mesh, 1) == "polyhedron"
    @test cell_block_info(d.mesh, 1).num_cells == 5  # one cell per vertex
    @test sort(d.vertex_map) == collect(1:5)          # 1-based vertex ids
    @test d.num_new_points > 0
    @test d.num_split_vertices == 0
    b = poly_to_tet(d.mesh)
    @test cell_block_type(b.mesh, 1) == "tetra"
    @test b.num_exact_tets == 0
    @test b.num_fanned_cells == 5
    close(b.mesh)
    close(d.mesh)
    # The Voronoi cells: one per vertex, their faces square to the edges.
    v = tet_to_poly(m; dual="voronoi")
    @test cell_block_type(v.mesh, 1) == "polyhedron"
    @test cell_block_info(v.mesh, 1).num_cells - v.num_parts == 5
    @test v.num_collapsed_edges == 0 && v.max_tilt_deg < 1e-6
    close(v.mesh)
    close(m)
end

@testset "operations: agglomerate (polyhedral coarsening)" begin
    m = fixture()  # 2 tetra sharing one face
    a = agglomerate(m; target_group_size=2)
    @test num_cell_blocks(a.mesh) == 1
    @test cell_block_type(a.mesh, 1) == "polyhedron"
    info = cell_block_info(a.mesh, 1)
    @test info.is_polyhedron
    @test info.num_cells == 1                # both tetra merge into one cell
    @test num_points(a.mesh) == num_points(m)  # points never pruned/renumbered

    # cell_map is a single FLAT array (unlike subdivide's per-block
    # cell_maps): both input cells land in the one merged output cell.
    @test length(a.cell_map) == 2
    @test a.cell_map[1] == a.cell_map[2] == 1
    close(a.mesh)
    close(m)
end

@testset "operations: selective refine with a conforming closure" begin
    m = fixture()

    # One cell only. `cells` is 1-based here, like every index array this
    # binding takes, and is shifted to the C API's 0-based numbering inside.
    sel = refine(m; cells=[1], record_levels=true)
    @test num_cells(sel.mesh) > num_cells(m)
    @test num_cells(sel.mesh) < 16           # not the uniform 8-per-cell
    @test "refine:level" in cell_data_names(sel.mesh)
    close(sel.mesh)

    # Propagation is the always-works baseline: on a connected mesh it reaches
    # every cell, which is exactly the uniform refinement.
    prop = refine(m; cells=[1], closure="propagate")
    @test num_cells(prop.mesh) == 16
    close(prop.mesh)

    # At most one selector, and the closure name is validated before the call.
    @test_throws Exception refine(m; cells=[1], region="anything")
    @test_throws ArgumentError refine(m; closure="blue")
    @test_throws ArgumentError refine(m; where_array="q", where_op="~=")
    close(m)
end

@testset "operations: refine's persistent hierarchy" begin
    m = fixture()

    # Opt-in.
    plain = refine(m; cells=[1])
    @test !("refine:cell_id" in cell_data_names(plain.mesh))
    close(plain.mesh)

    hier = refine(m; cells=[1], record_hierarchy=true)
    @test "refine:cell_id" in cell_data_names(hier.mesh)
    @test "refine:parent_id" in cell_data_names(hier.mesh)
    ids = vec(cell_data(hier.mesh, "refine:cell_id", 1))
    parents = vec(cell_data(hier.mesh, "refine:parent_id", 1))
    # Ids/parent-ids are stable IDENTIFIERS, not index maps into a Julia
    # array -- the partition_labels precedent (returns part *ids*,
    # deliberately unshifted). They ride the raw C-side numbering unchanged.
    @test length(unique(ids)) == length(ids)  # every id unique
    # The coarse mesh (m) has 2 cells, implicitly numbered 0 and 1; every
    # parent_id must resolve to one of them.
    @test all(p -> p in (0, 1), parents)
    # Also proves the multigrid-stencil fix: this call used the redgreen
    # closure, which leaves no hanging nodes, so refine:entity would
    # normally never be attached at all.
    @test "refine:entity" in point_data_names(hier.mesh)

    # An existing hierarchy is maintained without the flag.
    again = refine(hier.mesh; cells=[1])
    @test "refine:cell_id" in cell_data_names(again.mesh)
    close(again.mesh)
    close(hier.mesh)
    close(m)
end

@testset "operations: undo_green restores the coarse parent" begin
    m = fixture()  # 2 tetrahedra sharing a whole face

    fine = refine(m; cells=[1], record_hierarchy=true, record_levels=true)
    fine_n = num_cells(fine.mesh)
    coarse_n = num_cells(m)

    undone = undo_green(m, fine.mesh)
    @test undone.num_groups_undone > 0
    @test undone.num_cells_removed > 0
    @test num_cells(undone.mesh) < fine_n
    @test num_cells(undone.mesh) > coarse_n
    # The reserved refine:* arrays are dropped entirely.
    @test !("refine:cell_id" in cell_data_names(undone.mesh))
    @test !("refine:entity" in point_data_names(undone.mesh))

    # Fails by name rather than guessing: no hierarchy on the "fine" argument.
    @test_throws MeshioError undo_green(m, m)

    close(undone.mesh)
    close(fine.mesh)
    close(m)
end

@testset "operations: split and partition own their meshes" begin
    m = fixture()

    pieces = mio.split(m; by="type")
    @test length(pieces) == 1
    key, piece = pieces[1]
    @test key == "tetra"
    # The piece must still be usable after the C result handle is gone --
    # which it is, because every piece takes ownership rather than borrowing.
    @test num_cells(piece) == 2
    @test points(piece) == POINTS
    close(piece)

    parts = partition(m, 2; method="sfc")
    @test length(parts) == 2
    @test [p.part_id for p in parts] == [0, 1]
    @test sum(num_cells(p.mesh) for p in parts) == 2   # partition of unity
    for p in parts
        @test length(p.cell_maps) == 1                 # block structure kept 1:1
        close(p.mesh)
    end

    labels = partition_labels(m, 2; method="sfc")
    @test length(labels) == 2
    # Part IDs, not indices: deliberately NOT shifted to 1-based.
    @test all(l -> 0 <= l < 2, labels)
    @test sort(labels) == [0, 1]
    close(m)
end

@testset "operations: merge_partitions reassembles a ghosted partition" begin
    m = fixture()
    parts = partition(m, 2; method="sfc", record_ids=true, ghost_layers=1)
    r = merge_partitions([p.mesh for p in parts])
    @test r.num_pieces == 2
    @test num_points(r.mesh) == num_points(m)
    @test num_cells(r.mesh) == num_cells(m)
    close(r.mesh)
    foreach(p -> close(p.mesh), parts)
    @test_throws ArgumentError merge_partitions(Mesh[])
    close(m)
end

@testset "operations: reorder" begin
    m = fixture()
    r = reorder(m, "rcm")
    @test num_points(r.mesh) == 5
    @test sort(r.node_perm) == collect(1:5)   # a permutation, 1-based
    @test length(r.cell_perms) == 1
    @test sort(r.cell_perms[1]) == collect(1:2)
    close(r.mesh)
    close(m)
end

@testset "operations: clean, smooth, crop" begin
    m = fixture()

    c = clean(m)
    @test num_points(c.mesh) == 5             # nothing to remove in the fixture
    @test c.points_welded == 0
    close(c.mesh)

    s = smooth(m; iterations=2)
    @test num_points(s.mesh) == 5             # a pure coordinate move
    @test num_cells(s.mesh) == 2
    @test s.max_displacement >= 0.0
    close(s.mesh)

    # method="odt": tet-only, C++-core only. `m`'s own block is "tetra".
    so = smooth(m; method="odt", iterations=1, fix_boundary=false, preserve_features=false)
    @test num_points(so.mesh) == 5
    @test num_cells(so.mesh) == 2
    @test so.num_nodes_moved >= 0
    close(so.mesh)

    # optimize_volume: ODT remeshing (relocate + flip connectivity), tet-only.
    ov = optimize_volume(m; max_iterations=5)
    @test num_points(ov.mesh) == 5                       # the point set is invariant
    @test ov.num_flips >= 0
    @test ov.min_dihedral_after >= ov.min_dihedral_before
    close(ov.mesh)
    ov = optimize_volume(m; max_iterations=5, relocate=false, objective="energy")
    @test ov.min_quality_after >= ov.min_quality_before - 1e-12
    @test ov.num_edge_removals == 0 && ov.num_worst_smoothed == 0
    close(ov.mesh)
    @test_throws ArgumentError optimize_volume(m; objective="best")

    # adapt_volume: size-field tetrahedral remeshing, tet-only.
    av = adapt_volume(m; hmin=1.0, hmax=2.0, max_iterations=3)
    @test av.num_tets_after == num_cells(av.mesh)
    @test av.min_dihedral_after >= min(av.min_dihedral_before, 10.0) - 1e-9
    @test av.max_boundary_deviation <= av.hausd
    close(av.mesh)
    @test_throws ArgumentError adapt_volume(m; quality_metric="best")
    ov = optimize_volume(m; insert_vertices=true, reconnect=true, improve_below=30.0)
    @test ov.min_dihedral_after >= ov.min_dihedral_before
    @test ov.num_inserted >= 0 && ov.num_reconnected >= 0
    close(ov.mesh)
    # The default bound (20 degrees) reaches the core: 80 scattered points have worse tets.
    scattered = Mesh()
    set_points!(scattered, Float64[mod(i * sqrt(p), 1) for p in (2, 3, 5), i in 1:80])
    cloud = delaunay_3d(scattered).mesh
    close(scattered)
    ov = optimize_volume(cloud; insert_vertices=true)
    @test ov.num_inserted > 0
    close(ov.mesh)
    close(cloud)
    av = adapt_volume(m; hmin=1.0, hmax=2.0, max_iterations=2, insert_vertices=true)
    @test av.num_inserted >= 0
    close(av.mesh)

    b = crop_bbox(m, [-1.0, -1.0, -1.0], [10.0, 10.0, 10.0])
    @test num_cells(b) == 2                   # the box holds everything
    close(b)
    b2 = crop_bbox(m, [100.0, 100.0, 100.0], [101.0, 101.0, 101.0])
    @test num_cells(b2) == 0
    close(b2)

    p = crop_plane(m, [0.0, 0.0, 0.0], [1.0, 0.0, 0.0]; mode=:any)
    @test num_cells(p) >= 0
    close(p)
    close(m)
end

@testset "operations: frozen (smooth, decimate)" begin
    m = fixture()

    # frozen reaches the core independently of fix_boundary: with it off,
    # nothing would move on its own, but an explicit frozen id must not
    # raise and must round-trip cleanly.
    s = smooth(m; iterations=3, fix_boundary=false, frozen=[1, 2])
    @test num_points(s.mesh) == 5
    close(s.mesh)

    # An out-of-range frozen id raises by name (0-based internally, so
    # 1-based id 999 is reported as 998).
    @test_throws MeshioError smooth(m; frozen=[999])

    close(m)

    # A 4-triangle fan around a centre vertex (point 5): freezing it
    # prevents its own collapse, the same fixture tests/fortran/
    # test_fortran_api.f90 and tests/cpp/test_c_api.cpp use.
    fan = Mesh()
    set_points!(fan, Float64[0.0 1.0 1.0 0.0 0.5
                             0.0 0.0 1.0 1.0 0.5
                             0.0 0.0 0.0 0.0 0.0])
    add_cell_block!(fan, "triangle", Int64[1 2 3 4
                                           2 3 4 1
                                           5 5 5 5])
    d = decimate(fan; target_faces=1, frozen=[5])
    @test d.points_removed == 0
    close(d.mesh)

    @test_throws MeshioError decimate(fan; target_faces=1, frozen=[999])
    dv = decimate(fan; max_deviation=1e-9)
    @test dv.deviation_met && dv.deviation <= 1e-9 && dv.rounds >= 1
    close(dv.mesh)
    @test_throws MeshioError decimate(fan; max_deviation=0.1, ratio=0.5)
    close(fan)
end

@testset "operations: decimate_volume" begin
    # A 3x3x3 hex block simplexified into tets through the binding itself.
    hexes = box(dims=(3, 3, 3))
    c = convert_cells(hexes, "simplexify")
    tets = c.mesh
    close(hexes)
    @test cell_block_types(tets) == ["tetra"]
    n_in = num_cells(tets)
    np_in = num_points(tets)

    d = decimate_volume(tets; ratio=0.5)
    @test d.tets_removed > 0
    @test num_cells(d.mesh) == n_in - d.tets_removed
    @test all(==("tetra"), cell_block_types(d.mesh))
    # Maps are 1-based copies with 0 for "absent" -- never a -1 leaking through.
    @test length(d.point_map) == np_in
    @test all(i -> 1 <= i <= num_points(d.mesh), d.point_map)
    @test length(d.cell_maps) == 1
    @test length(d.cell_maps[1]) == n_in
    @test all(i -> 0 <= i <= num_cells(d.mesh), d.cell_maps[1])
    @test count(==(0), d.cell_maps[1]) == d.tets_removed
    @test sort(filter(!=(0), d.cell_maps[1])) == collect(1:num_cells(d.mesh))
    @test d.max_error_applied >= 0.0
    close(d.mesh)

    # Exactly one criterion: two set is an error, as is none.
    @test_throws MeshioError decimate_volume(tets; ratio=0.5, target_cells=10)
    @test_throws MeshioError decimate_volume(tets)
    # An out-of-range (1-based) frozen id raises by name.
    @test_throws MeshioError decimate_volume(tets; ratio=0.5, frozen=[np_in + 1])
    # An in-range frozen id is accepted.
    f = decimate_volume(tets; ratio=0.5, frozen=[1])
    @test f.tets_removed > 0
    close(f.mesh)
    close(tets)
end

@testset "operations: slice and isosurface" begin
    m = fixture()

    sl = mio.slice(m, [0.5, 0.5, 0.5], [0.0, 0.0, 1.0])
    @test num_points(sl) >= 0                 # may be empty; never an error
    close(sl)

    iso = isosurface(m, "temperature", 3.0)
    @test num_points(iso) >= 0
    if num_cells(iso) > 0
        @test "iso:value" in cell_data_names(iso)
        @test "iso:index" in cell_data_names(iso)
    end
    close(iso)

    # A cell_data array has no level set: that must fail by name.
    @test_throws MeshioError isosurface(m, "material", 8.0)
    close(m)
end

@testset "operations: gradient" begin
    m = fixture()

    g = gradient(m, "temperature")
    @test g.num_skipped == 0
    @test "temperature:gradient" in cell_data_names(g.mesh)
    close(g.mesh)

    # The underscore spelling must reach the C API's hyphenated name.
    l = gradient(m, "temperature"; method=:least_squares)
    @test l.num_fallback >= 0
    close(l.mesh)

    p = gradient(m, "temperature"; location=:point, output="dT")
    @test "dT" in point_data_names(p.mesh)
    close(p.mesh)

    # A cell_data array is piecewise constant and has no derivative, and a
    # scalar has no divergence: both must fail by name.
    @test_throws MeshioError gradient(m, "material")
    @test_throws MeshioError gradient(m, "temperature"; operator=:divergence)
    close(m)
end

@testset "operations: hessian" begin
    m = fixture()

    h = hessian(m, "temperature")
    @test h.num_skipped == 0
    @test "temperature:hessian" in cell_data_names(h.mesh)
    close(h.mesh)

    l = hessian(m, "temperature"; method=:least_squares)
    @test l.num_fallback >= 0
    close(l.mesh)

    p = hessian(m, "temperature"; location=:point, output="H2")
    @test "H2" in point_data_names(p.mesh)
    close(p.mesh)

    # A cell_data array has no derivative, and a vector field is scalar-only:
    # both must fail by name.
    @test_throws MeshioError hessian(m, "material")
    @test_throws MeshioError hessian(m, "displacement")
    close(m)
end

@testset "operations: estimate_error" begin
    m = fixture()

    e = estimate_error(m, "temperature")
    @test e.num_skipped == 0
    @test e.global_error >= 0.0
    @test e.num_marked == 0
    @test "error:zz" in cell_data_names(e.mesh)
    @test !("error:marked" in cell_data_names(e.mesh))
    close(e.mesh)

    f = estimate_error(m, "temperature"; marking=:absolute, marking_value=1e-9,
                       output="ind", marked="flag")
    @test "ind" in cell_data_names(f.mesh)
    @test "flag" in cell_data_names(f.mesh)
    @test f.num_marked >= 0
    close(f.mesh)

    # A cell_data array has no derivative to recover, and an out-of-range
    # marking_value for "fraction" is rejected: both must fail by name.
    @test_throws MeshioError estimate_error(m, "material")
    @test_throws MeshioError estimate_error(m, "temperature"; marking=:fraction,
                                            marking_value=1.5)
    close(m)
end

@testset "operations: MMG backend" begin
    # Roadmap 3.2: adapt with MMG, or its refusal by name without it.
    sq = rectangle(dims=(4, 4), cell_type="triangle")
    if has_mmg()
        r = adapt(sq; hsiz=0.1, frozen=[13])
        @test r.status == "success" && r.library == "mmg2d"
        @test r.num_elements_out > r.num_elements_in
        @test r.num_points_out == num_points(r.mesh)
        xy = points(sq)
        add_point_data!(sq, "phi", [hypot(xy[1, i] - 0.5, xy[2, i] - 0.5) - 0.3
                                    for i in 1:num_points(sq)])
        ls = discretize_levelset(sq, "phi"; hmax=0.1)
        @test ls.status == "success" && ls.library == "mmg2d"
        box = Mesh()
        set_points!(box, [0.0 1.0 1.0 0.0; 0.0 0.0 1.0 1.0])
        add_cell_block!(box, "line", [1 2 3 4; 2 3 4 1])
        d = mesh_domain(box; hsiz=0.1)
        @test d.num_subdomains == 1 && d.num_holes == 0 && d.num_elements_out > 100
        @test_throws MeshioError move(sq, "phi", "nope")
    else
        @test !has_mmg_elas()
        @test_throws MeshioError adapt(sq; hsiz=0.1)
        @test_throws MeshioError mesh_domain(sq; hsiz=0.1)
    end
end

@testset "operations: tetrahedralize" begin
    # Roadmap 6.7: a closed triangle surface filled with tetrahedra, its skin kept.
    s = icosa_sphere(subdivisions=2)
    # A mesher name is refused by the core when no such program is installed
    # (roadmap 7.7.2); an empty one by the wrapper.
    @test_throws ArgumentError tetrahedralize(s; backend="")
    @test_throws MeshioError tetrahedralize(s; backend="no-such-mesher")
    @test_throws MeshioError tetrahedralize(s; grading=2.0)
    if has_netgen()
        t = tetrahedralize(s; max_size=0.3)
        @test t.num_tetrahedra > 0 && t.num_regions == 1 && t.boundary_preserved
        @test t.backend == "netgen" && t.hausdorff_to_surface == 0.0
        @test t.num_boundary_triangles == 320
        @test t.num_points == num_points(t.mesh)
        @test t.num_points - t.num_new_points == num_points(s)
        @test 0 < t.min_dihedral_deg < t.max_dihedral_deg < 180
        @test 3.9 < t.volume < 4 / 3 * pi
        close(t.mesh)
    else
        t = tetrahedralize(s)  # the octree backend, by default here
        @test t.backend == "octree" && !t.boundary_preserved
        close(t.mesh)
        err = try
            tetrahedralize(s; backend="netgen")
            nothing
        catch e
            e
        end
        @test err isa MeshioError
        @test occursin("MESHIOPLUSPLUS_WITH_NETGEN", sprint(showerror, err))
    end
    # The native constrained Delaunay backend, always there: the surface kept.
    t = tetrahedralize(s; backend="native", strict_boundary=true)
    @test t.backend == "native" && t.boundary_preserved && !t.boundary_subdivided
    @test t.num_boundary_triangles == 320 && t.num_boundary_points_added == 0
    @test t.num_points - t.num_new_points == num_points(s)
    close(t.mesh)
    # No flat cell here, so nothing to split; elsewhere it is refused by name.
    t = tetrahedralize(s; backend="native", split_surface=true)
    @test t.boundary_preserved && t.num_flat_tetrahedra == 0
    close(t.mesh)
    @test_throws MeshioError tetrahedralize(s; backend="octree", split_surface=true)
    # The native octree backend, always there: the boundary fitted.
    t = tetrahedralize(s; backend="octree")
    @test t.backend == "octree" && !t.boundary_preserved
    @test t.num_tetrahedra > 0 && t.hausdorff_to_surface > 0
    @test t.num_new_points == t.num_points
    close(t.mesh)
    close(s)
end

@testset "operations: error_size" begin
    m = fixture()
    e = estimate_error(m, "temperature")

    s = error_size(e.mesh; target_error=1e-3)
    @test "size" in point_data_names(s.mesh)
    @test s.num_cells + s.num_skipped >= 1
    @test s.min_size <= s.max_size
    close(s.mesh)

    t = error_size(e.mesh; target_error=1e-3, output="h", min_size=0.5, max_size=2.0)
    @test "h" in point_data_names(t.mesh)
    close(t.mesh)

    # A target error that is not positive, crossed bounds and a missing
    # indicator are refused by name.
    @test_throws MeshioError error_size(e.mesh; target_error=0.0)
    @test_throws MeshioError error_size(e.mesh; target_error=1e-3, min_size=2.0,
                                        max_size=1.0)
    @test_throws MeshioError error_size(e.mesh; target_error=1e-3, error_array="nope")
    close(e.mesh)
    close(m)
end

@testset "operations: check_conformity" begin
    m = fixture()
    c = check_conformity(m)
    @test c.dimension >= 2
    @test c.conforming
    @test c.interface_mode == "conforming"
    @test "conformity:hanging" in point_data_names(c.mesh)
    @test c.warnings isa Vector{String}
    close(c.mesh)
    @test_throws MeshioError check_conformity(m; tolerance=-1.0)
    close(m)
end

@testset "operations: check_tetrahedra" begin
    # Two tetrahedra over the face (1, 2, 3): the apexes on the same side overlap.
    m = Mesh()
    set_points!(m, Float64[0 1 0 0 0.2
                           0 0 1 0 0.2
                           0 0 0 1 0.5])
    add_cell_block!(m, "tetra", Int64[1 1; 2 2; 3 3; 4 5])
    c = check_tetrahedra(m)
    @test c.num_tetrahedra == 2
    @test c.num_inverted == 0 && c.num_degenerate == 0
    @test c.num_overlaps == 1
    @test !c.valid
    @test c.min_volume > 0 && c.max_volume >= c.min_volume
    @test c.warnings isa Vector{String}
    @test_throws MeshioError check_tetrahedra(m; zero_volume_factor=-1.0)
    close(m)

    # One positive tetrahedron is valid; swapping two nodes inverts it.
    good = Mesh()
    set_points!(good, Float64[0 1 0 0; 0 0 1 0; 0 0 0 1])
    add_cell_block!(good, "tetra", reshape(Int64[1, 2, 3, 4], 4, 1))
    @test check_tetrahedra(good).valid
    flipped = Mesh()
    set_points!(flipped, Float64[0 1 0 0; 0 0 1 0; 0 0 0 1])
    add_cell_block!(flipped, "tetra", reshape(Int64[1, 3, 2, 4], 4, 1))
    @test check_tetrahedra(flipped).num_inverted == 1
    close(good)
    close(flipped)
end

@testset "operations: the repair operations" begin
    # The skin of a tetrahedron without its last face.
    points = Float64[0 1 0 0; 0 0 1 0; 0 0 0 1]
    m = Mesh()
    set_points!(m, points)
    add_cell_block!(m, "triangle", Int64[1 1 2; 3 2 3; 2 4 4])
    has(r, text) = (close(r.mesh); occursin(text, r.report_json))
    @test has(split_non_manifold(m), "\"num_edges_cut\": 0")
    @test has(stitch(m), "\"num_boundary_edges_after\": 3")
    @test has(remove_degenerate_faces(m), "\"num_caps_after\": 0")
    @test has(resolve_self_intersections(m), "\"num_pairs_after\": 0")
    @test has(fill_holes(m), "\"num_holes_filled\": 0")
    @test has(fill_holes(m; max_hole_size=0, refine=false, region_for_new_cells="patch"),
              "\"num_faces_added\": 1")
    @test_throws ArgumentError fill_holes(m; fill_style="lumpy")
    @test has(repair_ladder(m; max_hole_size=0), "\"fully_repaired\": true")
    @test has(repair_ladder(m; steps=["clean", "orient"]), "\"fully_repaired\": false")
    @test_throws MeshioError repair_ladder(m; steps=["polish"])
    @test has(wrap(m; cell_size=0.1, offset=0.1), "\"num_components\": 1")
    @test has(wrap(m; cell_size=0.1, offset=0.1, transfer_data=true), "\"num_faces_far\": ")
    @test has(wrap(m; cell_size=0.05, local_only=true, max_hole_size=0), "\"num_defects_after\": 0")
    @test has(repair_ladder(m; steps=["clean"], max_hole_size=0, fallback="local",
                            fallback_cell_size=0.05), "\"fully_repaired\": true")
    @test_throws ArgumentError repair_ladder(m; fallback="magic")
    r = repair(m; orient="outward", max_hole_size=0.0, refine=false)
    @test r.num_holes_filled == 1
    close(r.mesh)
    r = clean(m; weld=true, rtol=1e-9, point_data_merge="mean")
    @test r.points_welded == 0 && r.weld_tolerance > 0
    close(r.mesh)
    close(m)
    t = Mesh()
    set_points!(t, points)
    add_cell_block!(t, "tetra", reshape(Int64[1, 3, 2, 4], 4, 1))
    @test has(fix_cell_orientation(t; types=["tetra"]), "\"num_flipped\": 1")
    close(t)
end

@testset "operations: diagnose" begin
    # The skin of a tetrahedron, then the same without its last face.
    points = Float64[0 1 0 0; 0 0 1 0; 0 0 0 1]
    faces = Int64[1 1 2 1; 3 2 3 4; 2 4 4 3]
    m = Mesh()
    set_points!(m, points)
    add_cell_block!(m, "triangle", faces)
    d = diagnose(m)
    @test d.verdict == "clean"
    @test occursin("\"is_watertight\": true", d.report_json)
    @test_throws MeshioError diagnose(m; tolerance=-1.0)
    close(m)
    open = Mesh()
    set_points!(open, points)
    add_cell_block!(open, "triangle", faces[:, 1:3])
    d = diagnose(open; check_intersections=false, quality=false, max_listed=1)
    @test d.verdict == "repairable"
    @test occursin("\"num_boundary_edges\": 3", d.report_json)
    @test occursin("\"what\": \"self_intersections\"", d.report_json)
    close(open)
end

@testset "operations: curved, swept and hex-dominant meshes" begin
    r = rectangle(dims=(3, 2))
    s = sweep_path(r, [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 1.0 2.0])
    @test s.num_hexahedra == 12
    @test s.length == 2.0
    @test s.warnings isa Vector{String}
    close(s.mesh)
    @test_throws MeshioError sweep_path(r, zeros(3, 1))
    @test_throws ArgumentError sweep_path(r, zeros(2, 3))
    top = rectangle(dims=(3, 2), origin=(0.0, 0.0, 1.0))
    l = loft([r, top]; subdivisions_per_span=2)
    @test l.num_layers == 2
    close(l.mesh)
    @test_throws MeshioError loft([r, top]; interpolation="cubic")
    close(top)
    q = clean_quads(r)
    @test q.num_doublets == 0
    @test q.min_quality_after == 1.0
    close(q.mesh)
    @test_throws MeshioError sweep_hex(r)
    close(r)
    b = box(dims=(3, 3, 3))
    p = pillow_hex(b)
    @test p.num_pillows == 54
    @test p.num_multi_face_after == 0
    close(p.mesh)
    @test_throws MeshioError pillow_hex(b; region="nowhere")
    close(b)
    t = box(dims=(2, 2, 2), cell_type="tetra", order=2)
    k = check_curved_jacobian(t)
    @test k.num_valid == 48
    close(k.mesh)
    u = untangle_curved(t; frozen=fill(true, num_points(t)))
    @test u.num_invalid_after == 0
    @test u.num_moved == 0
    close(u.mesh)
    close(t)
end

@testset "operations: extrude, revolve, mirror" begin
    r = rectangle(dims=(3, 2))
    e = extrude(r; direction=(0.0, 0.0, 1.0), num_layers=4)
    @test e.num_hexahedra == 24
    @test e.num_flipped == 0
    @test num_points(e.mesh) == num_points(box(dims=(3, 2, 4)))
    @test e.warnings isa Vector{String}
    close(e.mesh)
    g = extrude(r; offsets=[0.25, 1.0])
    @test g.num_cells == 12
    close(g.mesh)
    @test_throws MeshioError extrude(r; direction=(0.0, 1.0, 0.0))
    @test_throws ArgumentError extrude(r; direction=(0.0, 1.0))
    v = revolve(r; num_layers=8)
    @test v.full
    @test v.num_on_axis == 3
    @test v.num_wedges == 2 * 8
    close(v.mesh)
    @test_throws MeshioError revolve(r; num_layers=2)
    close(r)
    b = box(dims=(2, 2, 2), cell_type="tetra")
    mr = mirror(b; normal=(1.0, 0.0, 0.0))
    @test mr.num_flipped_cells == 48
    @test quality_counts(mr.mesh).num_inverted == 0
    close(mr.mesh)
    k = mirror(b; keep_original=true)
    @test k.num_points_on_plane == 9
    @test num_points(k.mesh) == 2 * num_points(b) - 9
    close(k.mesh)
    @test_throws MeshioError mirror(b; normal=(0.0, 0.0, 0.0))
    close(b)
end

@testset "operations: remesh" begin
    # A regular octahedron: the smallest closed 2-manifold triangle mesh with
    # no coplanar faces.
    octa = Mesh()
    set_points!(octa, Float64[1 -1 0 0 0 0; 0 0 1 -1 0 0; 0 0 0 0 1 -1])
    add_cell_block!(octa, "triangle",
                    Int64[1 3 2 4 3 2 4 1; 3 2 4 1 1 3 2 4; 5 5 5 5 6 6 6 6])

    r = remesh(octa, 30)
    @test r.num_clusters == 30
    @test num_points(r.mesh) == 30
    @test r.subdivide_applied > 0  # 6 vertices cannot support 30 clusters unsubdivided
    @test r.num_iterations >= 0
    @test r.num_isolated_clusters >= 0
    close(r.mesh)

    # The quadric ("feature-preserving") metric is accepted too.
    q = remesh(octa, 30; metric=:quadric)
    @test q.num_clusters == 30
    close(q.mesh)

    # The anisotropic metric + max_anisotropy go through mio_remesh_ex.
    a = remesh(octa, 30; metric=:anisotropic, max_anisotropy=3.0)
    @test a.num_clusters > 0
    @test a.num_non_manifold_vertices >= 0
    close(a.mesh)

    # max_anisotropy away from the default under a non-anisotropic metric is
    # guarded, not silently ignored.
    @test_throws MeshioError remesh(octa, 30; metric=:isotropic, max_anisotropy=2.0)

    # Too few clusters is rejected by name.
    @test_throws MeshioError remesh(octa, 3)

    close(octa)
end

@testset "operations: remesh_volume" begin
    octa = Mesh()
    set_points!(octa, Float64[1 -1 0 0 0 0; 0 0 1 -1 0 0; 0 0 0 0 1 -1])
    add_cell_block!(octa, "triangle",
                    Int64[1 3 2 4 3 2 4 1; 3 2 4 1 1 3 2 4; 5 5 5 5 6 6 6 6])

    # Unlike remesh, remesh_volume accepts the closed surface directly and
    # returns a tetra mesh.
    r = remesh_volume(octa; cell_size=0.4, watertight_check=:off)
    @test num_points(r.mesh) > 0
    @test num_cell_blocks(r.mesh) == 1
    @test cell_block_type(r.mesh, 1) == "tetra"
    @test r.num_tets > 0
    @test r.num_tets == num_cells(r.mesh)
    @test r.num_vertices_warped >= 0
    @test r.num_tets_rejected >= 0
    @test r.num_non_manifold_edges >= 0
    @test r.input_quality.watertight
    close(r.mesh)

    s = remesh_volume(octa; cell_size=0.4, watertight_check=:off)
    @test s.num_non_manifold_edges == 0
    @test s.min_dihedral > 10.7
    close(s.mesh)

    # Neither resolution nor cell_size given is rejected by name.
    @test_throws MeshioError remesh_volume(octa)

    close(octa)
end

@testset "operations: merge and interpolate" begin
    a = fixture()
    b = fixture()
    merged = mio.merge([a, b])
    @test num_points(merged) == 10
    @test num_cells(merged) == 4
    @test "source_mesh_id" in cell_data_names(merged)
    close(merged)

    merged2 = mio.merge([a, b]; weld=true, atol=1e-9, source_tag=false)
    @test num_points(merged2) == 5            # the two copies weld together
    close(merged2)

    # The target already carries "temperature", so the default on_conflict
    # ("error") must refuse rather than silently overwrite.
    target = fixture()
    @test_throws MeshioError interpolate(a, target; arrays=["temperature"])

    it = interpolate(a, target; arrays=["temperature"], on_conflict="suffix")
    @test "temperature_interp" in point_data_names(it)
    @test point_data(it, "temperature_interp") ≈ [1.0, 2.0, 3.0, 4.0, 5.0]
    close(it)

    # Onto a target with no data of its own, the plain call works.
    bare = Mesh()
    set_points!(bare, POINTS)
    add_cell_block!(bare, "tetra", CONN)
    it2 = interpolate(a, bare; arrays=["temperature"])
    @test point_data(it2, "temperature") ≈ [1.0, 2.0, 3.0, 4.0, 5.0]
    close(it2); close(bare); close(target); close(a); close(b)
end

@testset "operations: diff" begin
    a = fixture()
    b = fixture()
    rep = mio.diff(a, b)
    @test rep.verdict === :identical
    @test rep.points.num_exceeding == 0

    pb = points_ptr(b)
    pb[1, 1] = 5.0
    rep2 = mio.diff(a, b)
    @test rep2.verdict === :different
    @test rep2.points.max_abs_error ≈ 5.0
    @test !meshes_equal(a, b)
    @test meshes_equal(a, b; atol=10.0)       # inside a loose tolerance
    close(a); close(b)
end

@testset "data operations never touch geometry" begin
    m = fixture()
    before_points = points(m)
    before_conn = connectivity(m, 1)

    d = data_drop(m, :point, ["temperature"])
    @test point_data_names(d) == ["displacement"]
    @test points(d) == before_points          # geometry bit-identical
    @test connectivity(d, 1) == before_conn
    close(d)

    k = data_keep(m, :point, ["temperature"])
    @test point_data_names(k) == ["temperature"]
    close(k)

    r = data_rename(m, :point, "temperature", "T")
    @test "T" in point_data_names(r)
    @test !("temperature" in point_data_names(r))
    close(r)

    p2c = data_point_to_cell(m, ["temperature"])
    @test "temperature" in cell_data_names(p2c)
    close(p2c)

    c2p = data_cell_to_point(m, ["material"]; weight=:uniform)
    @test "material" in point_data_names(c2p)
    close(c2p)

    calc = data_calc(m, "temperature * 2.0", "doubled")
    @test point_data(calc, "doubled") ≈ [2.0, 4.0, 6.0, 8.0, 10.0]
    close(calc)

    cond = data_condition(m, :point, ["temperature"]; mode=:normalize, lo=0.0, hi=1.0)
    t = point_data(cond, "temperature")
    @test minimum(t) ≈ 0.0
    @test maximum(t) ≈ 1.0
    close(cond)

    info = data_info(m)
    @test length(info) == 3
    temp = only(filter(x -> x.name == "temperature", info))
    @test temp.location === :point
    @test temp.num_entries == 5
    @test temp.num_components == 1
    @test temp.min ≈ 1.0
    @test temp.max ≈ 5.0
    @test temp.mean ≈ 3.0
    @test temp.num_nan == 0
    @test length(temp.components) == 1
    close(m)
end

@testset "tensor invariants" begin
    m = fixture()
    add_point_data!(m, "stress",
                    Float64[1.0 1.0 1.0 1.0 1.0
                            2.0 2.0 2.0 2.0 2.0
                            3.0 3.0 3.0 3.0 3.0
                            0.5 0.5 0.5 0.5 0.5
                            0.6 0.6 0.6 0.6 0.6
                            0.7 0.7 0.7 0.7 0.7])

    inv = tensor_invariants(m, :point, ["stress"]; outputs=[:mises, :hydrostatic])
    mises = point_data(inv, "stress_mises")
    expect = sqrt(0.5 * ((1.0 - 2.0)^2 + (2.0 - 3.0)^2 + (3.0 - 1.0)^2 +
                         6.0 * (0.5^2 + 0.6^2 + 0.7^2)))
    @test mises[1] ≈ expect
    @test point_data(inv, "stress_hydrostatic")[1] ≈ 2.0
    @test !("stress_principal" in point_data_names(inv))
    close(inv)

    @test_throws Exception tensor_invariants(m, :field)
    close(m)
end

@testset "region-backed sets/data conversions" begin
    m = fixture()
    add_region!(m, "a", :point, [1, 2])
    add_region!(m, "b", :point, [2, 3])
    labels = sets_to_data(m, :point; order=["b", "a"])
    @test point_data(labels, "b-a") == [1, 1, 0, -1, -1]
    @test isempty(regions(labels))
    @test points(labels) == points(m)
    @test connectivity(labels, 1) == connectivity(m, 1)
    back = data_to_sets(labels, :point, "b-a")
    @test !("b-a" in point_data_names(back))
    @test length(regions(back)) == 3
    @test_throws MeshioError sets_to_data(m, :field)
    @test_throws MeshioError data_to_sets(m, :point, "temperature")
    close(back); close(labels); close(m)
end

@testset "point-cloud conditioning (filter_points)" begin
    cloud = Mesh()
    xyz = hcat([[0.1 * i, 0.0, 0.0] for i in 0:19]..., [50.0, 50.0, 50.0])
    set_points!(cloud, xyz)
    r = filter_points(cloud; radius=0.5, min_neighbors=2)
    @test num_points(r.mesh) == 20
    @test r.point_map == collect(1:20)
    @test r.num_removed == (statistical=0, radius=1, voxel=0, poisson=0)
    @test isempty(r.warnings)
    v = filter_points(cloud; voxel_size=0.5)
    @test num_points(v.mesh) < 21
    @test_throws Exception filter_points(cloud)
    @test_throws Exception filter_points(cloud; radius=-1.0)
end

@testset "ray casting and point location" begin
    cube = Mesh()
    set_points!(cube, Float64[0 1 1 0 0 1 1 0; 0 0 1 1 0 0 1 1; 0 0 0 0 1 1 1 1])
    add_cell_block!(cube, "triangle",
                   Int64[1 1 5 5 1 1 2 2 3 3 4 4;
                         3 4 6 7 2 6 3 7 4 8 1 5;
                         2 3 7 8 6 5 7 6 8 7 5 8])
    r = cast_rays(cube, [-1.0 -1.0; 0.5 9.0; 0.5 9.0], [1.0, 0.0, 0.0])
    @test r.hit == [true, false]
    @test r.distance[1] ≈ 1.0
    @test isnan(r.distance[2])
    @test r.normal[:, 1] ≈ [-1.0, 0.0, 0.0]
    @test r.point[:, 1] ≈ [0.0, 0.5, 0.5]
    @test r.cell[1] > 0 && r.cell[2] == 0
    @test r.num_hits == 1
    @test cast_rays(cube, reshape([-1.0, 0.5, 0.5], 3, 1), [1.0, 0.0, 0.0];
                    max_distance=0.5).num_hits == 0
    @test_throws Exception cast_rays(cube, reshape([0.0, 0.0, 0.0], 3, 1), [0.0, 0.0, 0.0])
    @test_throws Exception cast_rays(cube, reshape([0.0, 0.0, 0.0], 3, 1), [1.0, 0.0, 0.0];
                                     region="nope")

    m = fixture()
    l = locate_points(m, [0.1 99.0; 0.1 99.0; 0.1 99.0])
    @test size(l.nodes) == (4, 2)
    @test size(l.barycentric) == (4, 2)
    @test l.cell[2] == 0
    @test l.nodes[:, 2] == [0, 0, 0, 0]
    @test_throws Exception locate_points(m, reshape([0.0, 0.0, 0.0], 3, 1); tolerance=-1.0)
end

@testset "mass properties" begin
    m = fixture()
    add_region!(m, "second", :cell, [2])
    r = mass_properties(m; density_array="material")
    @test r.kind == "solid"
    @test r.total.num_cells == 2
    @test r.total.measure > 0
    @test 7 * r.total.measure < r.total.mass < 9 * r.total.measure
    @test length(r.regions) == 1 && r.regions[1].name == "second"
    @test size(r.total.principal_axes) == (3, 3)
    @test length(r.total.inertia) == 6
    @test isempty(r.warnings)
    @test_throws Exception mass_properties(m; region="nope")
    @test_throws ArgumentError mass_properties(m; about=:moon)
    o = mass_properties(m; about=:origin)
    @test o.total.mass > 0
end

@testset "field integration (data_integrate)" begin
    m = fixture()
    add_region!(m, "solid", :cell, [1]; dim=3, tag=17)

    report = data_integrate(m, ["material"])
    @test length(report) == 1
    arr = only(report)
    @test arr.name == "material"
    @test arr.num_components == 1
    @test arr.domain.num_cells == 2
    @test arr.domain.num_skipped == 0
    dc = only(arr.domain.components)
    @test dc.domain_measure > 0
    @test dc.mean ≈ dc.total / dc.domain_measure
    @test dc.num_nan == 0

    @test length(arr.regions) == 1
    reg = only(arr.regions)
    @test reg.name == "solid"
    @test reg.num_cells == 1
    rc = only(reg.components)
    @test rc.total < dc.total   # one cell contributes less than both

    # Empty names means every cell_data array (there's exactly one).
    @test length(data_integrate(m)) == 1

    # A point_data-only name throws naming the fix.
    @test_throws MeshioError data_integrate(m, ["temperature"])

    close(m)
end

@testset "transient XDMF series" begin
    # The one writer `write` cannot express: the grid goes out once and each
    # step is appended. "XML" keeps everything in the single .xdmf, so this
    # runs against a library built without HDF5 too.
    mktempdir() do dir
        path = joinpath(dir, "series.xdmf")
        m = fixture()
        add_region!(m, "anchors", :point, [1, 5]; dim=0, tag=7)
        add_region!(m, "empty", :cell, Int64[]; dim=3, tag=21)
        add_region!(m, "wall", :side, reshape(Int64[1, 1], 2, 1); dim=2, tag=9)
        expected_regions = Dict(r.name => r for r in regions(m))

        s = XdmfSeries(path; data_format="XML")
        @test isopen(s)
        @test num_steps(s) == 0
        write_points_cells!(s, m)

        # temperature = t + node id, so no two steps share a value and a
        # step mix-up cannot pass.
        step = Mesh()
        set_points!(step, POINTS)
        add_cell_block!(step, "tetra", CONN)
        times = [0.0, 0.5, 1.0]
        for t in times
            add_point_data!(step, "temperature", Float64[t + i for i in 1:5])
            write_data!(s, t, step)
        end
        @test num_steps(s) == 3
        @test occursin("3 steps", sprint(show, s))

        # The .xdmf is buffered until finalize; nothing is readable before it.
        finalize!(s)
        finalize!(s)                       # idempotent
        close(s)
        @test !isopen(s)
        close(s)                           # idempotent
        @test_throws MeshioError num_steps(s)
        close(step)

        meta = read_metadata(path)
        @test meta.time_values ≈ times

        for (k, t) in enumerate(times)
            back = mio.read(path; options=ReadOptions(time_step=k - 1))
            @test num_points(back) == 5
            @test point_data(back, "temperature") ≈ Float64[t + i for i in 1:5]
            shared = regions(back)
            @test length(shared) == 3
            for r in shared
                expected = expected_regions[r.name]
                @test (r.kind, r.dim, r.tag) == (expected.kind, expected.dim, expected.tag)
                @test r.entries == expected.entries
            end
            close(back)
        end

        # The do-block form closes even when the body throws.
        outer = nothing
        @test_throws ErrorException XdmfSeries(joinpath(dir, "boom.xdmf");
                                               data_format="XML") do inner
            outer = inner
            write_points_cells!(inner, m)
            error("boom")
        end
        @test !isopen(outer)

        # An unknown data format throws from the constructor, carrying the C
        # API's own message.
        @test_throws MeshioError XdmfSeries(joinpath(dir, "bad.xdmf");
                                            data_format="NoSuchFormat")
        close(m)
    end
end

@testset "STEP stored triangles" begin
    mktempdir() do dir
        path = joinpath(dir, "face.step")
        write(path, join([
            "ISO-10303-21;",
            "HEADER;",
            "ENDSEC;",
            "DATA;",
            "#1=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));",
            "#2=TRIANGULATED_FACE('',#1,3,(),\$,(),((1,2,3)));",
            "#3=TESSELLATED_SHAPE_REPRESENTATION('',(#2),\$);",
            "ENDSEC;",
            "END-ISO-10303-21;",
        ], "\n"))
        for geometry in ("auto", "tessellated")
            mesh, info = read_with_info(path; geometry=geometry)
            @test num_points(mesh) == 3
            close(mesh)
            info === nothing || close(info)
        end
        @test_throws Exception read_with_info(path; geometry="mesh")
    end
end

# MESHIOPLUSPLUS_TEST_EXODUS_ASSEMBLIES: tests/python/meshes/exodus_vtk/Assembly-Example.g.
@testset "Exodus side channel" begin
    format_writable("exodus") && mktempdir() do dir
        path = joinpath(dir, "info.exo")
        m = fixture()
        mio.write(m, path)
        mesh, info = read_with_info(path)
        @test format_name(info) == "exodus"
        @test isempty(exodus_info(info).assemblies)
        write_with_info(mesh, info, path)
        @test_throws MeshioError gmsh_info(info)
        close(mesh); close(info); close(m)
        source = get(ENV, "MESHIOPLUSPLUS_TEST_EXODUS_ASSEMBLIES", "")
        if !isempty(source)
            mesh, info = read_with_info(source)
            e = exodus_info(info)
            @test !isempty(e.qa_records)
            top = only(filter(a -> a.name == "Top", e.assemblies))
            @test (top.id, top.type, length(top.members)) == (400, 16, 3)
            write_with_info(mesh, info, path)
            close(mesh); close(info)
            mesh, info = read_with_info(path)
            @test exodus_info(info) == e
            close(mesh); close(info)
        end
    end
end

@testset "transient Exodus series" begin
    mktempdir() do dir
        path = joinpath(dir, "series.e")
        if !format_writable("exodus")
            @test_throws MeshioError ExodusSeries(path)
        else
            m = fixture()
            s = ExodusSeries(path)
            @test num_steps(s) == 0
            @test_throws MeshioError write_data!(s, 0, m)
            write_points_cells!(s, m)
            write_data!(s, 0.123456789012345, m)
            write_data!(s, 1.5, m)
            @test num_steps(s) == 2
            flush!(s)
            finalize!(s)
            finalize!(s)
            @test finalized(s)
            @test_throws MeshioError write_data!(s, 2, m)
            close(s)
            close(s)
            @test !isopen(s)
            @test_throws MeshioError num_steps(s)
            @test read_metadata(path).time_values == [0.123456789012345, 1.5]
            back = mio.read(path; options=ReadOptions(time_step=-1))
            @test point_data(back, "temperature") == point_data(m, "temperature")
            close(back)
            close(m)
        end
    end
end

@testset "settings pipeline" begin
    # A bad document fails naming the offending op.
    bad = """{"Input": {"Path": "a"}, "Output": {"Path": "b"},
              "Operations": [{"Op": "Nope"}]}"""
    err = try
        run_pipeline_json(bad)
        nothing
    catch e
        e
    end
    @test err isa MeshioError
    @test pipeline_has_json()
    @test occursin("Nope", err.msg)
    # ... and a good document runs end to end.
    mktempdir() do dir
        inp = joinpath(dir, "in.vtu")
        out = joinpath(dir, "out.vtu")
        m = fixture()
        MeshioPlusPlus.write(m, inp)
        close(m)
        settings = joinpath(dir, "settings.json")
        open(settings, "w") do io
            print(io, """{"Input": {"Path": "$(inp)"},
                          "Operations": [{"Op": "Quality"}],
                          "Output": {"Path": "$(out)"}}""")
        end
        run_pipeline_file(settings)
        report = run_pipeline_file_report(settings)
        @test occursin("\"op\":\"Quality\"", report)
        @test occursin("\"warnings\":[]", report)
        @test_throws MeshioError run_pipeline_json_report(bad)
        back = MeshioPlusPlus.read(out)
        @test "quality:scaled_jacobian" in cell_data_names(back)
        close(back)
    end
end

@testset "errors carry mio_last_error()" begin
    # Every failure surfaces as a MeshioError carrying the C API's own
    # thread-local message; a status code never reaches the caller.
    err = try
        mio.read("/definitely/not/a/mesh/file.vtu")
        nothing
    catch e
        e
    end
    @test err isa MeshioError
    @test !isempty(err.msg)
    @test err.msg == last_error()             # straight from mio_last_error()
    @test occursin("MeshioError", sprint(showerror, err))

    m = fixture()
    @test_throws MeshioError point_data(m, "no_such_array")
    @test_throws MeshioError cell_block_type(m, 99)
    @test_throws MeshioError data_rename(m, :point, "missing", "x")

    # Using a closed mesh is an error, not a crash.
    close(m)
    @test_throws MeshioError num_points(m)
    close(m)                                   # idempotent
    @test !isopen(m)
end

@testset "parametric generators" begin
    # A quadratic tetrahedral box: one tetra10 block, positive point count.
    b = box(dims=(2, 2, 2), cell_type="tetra", order=2)
    @test num_cell_blocks(b) == 1
    @test num_points(b) > 27
    close(b)

    # A sphere with a quad body and triangle caps is two blocks.
    s = uv_sphere(nu=8, nv=4, cell_type="quad")
    @test num_cell_blocks(s) == 2
    close(s)

    r = rectangle(dims=(3, 2), cell_type="triangle", split="center")
    @test num_points(r) == 12 + 6
    close(r)

    @test num_points(icosa_sphere(subdivisions=1)) == 42
    @test num_cell_blocks(disk(n=3, cell_type="triangle")) == 1
    @test num_cell_blocks(cylinder(nxy=2, nz=2, cell_type="wedge")) == 1
    @test num_cell_blocks(reference_cells(["tetra", "wedge"])) == 2
    @test num_cell_blocks(reference_cells(pairs=true)) == 7

    # The planar domains: closed-form point counts, and an annulus sector keeps its
    # seam apart where a full ring welds it.
    @test num_points(reference_triangle(n=3)) == 10
    @test num_points(ngon(sides=5, rings=2)) == 16
    @test num_points(annulus(ntheta=12, nr=3)) == 48
    @test num_points(annulus(ntheta=6, nr=2, angle=pi / 2)) == 21
    @test num_points(lshape(n=3)) == 40
    @test num_points(plate_with_hole(nt=3, nr=2)) == 36
    @test num_points(honeycomb(dims=(3, 2))) == 22
    @test num_points(line(n=4, stop=(0.0, 0.0, 2.0))) == 5
    @test num_points(circle(n=6, order=2)) == 12
    @test num_points(helix(n=10)) == 11
    @test num_points(sphere_points(n=7)) == 7
    @test num_points(box_points(n=7, seed=3)) == 7
    @test num_points(tetra_sphere(subdivisions=1)) == 10
    @test num_points(octa_sphere(subdivisions=1)) == 18
    @test num_points(cube_sphere(n=2)) == 26
    @test num_points(geo_sphere(n=2)) == 42
    @test num_points(torus(nu=6, nv=4)) == 24
    @test num_points(moebius(nu=6, nv=2)) == 18
    @test num_points(tube(ntheta=6, nz=2)) == 18
    @test num_points(cone(ntheta=6, nz=2)) == 20
    @test num_points(capsule(ntheta=6, nz=1, ncap=2)) == 26
    @test num_points(box_surface(dims=(1, 2, 3))) == 24
    @test num_points(platonic("dodecahedron")) == 20
    @test num_points(ball(n=1)) == 27
    @test num_points(spherical_shell(n=2, nr=1)) == 52
    @test num_points(pipe(ntheta=6, nr=1, nz=2)) == 36
    @test num_points(fichera(n=1)) == 26
    @test num_points(solid_torus(n=2, nu=5)) == 45
    @test num_points(box(order=2, complete=true)) == 27
    @test num_points(ball(n=1, order=3)) == 343
    @test_throws Exception platonic("sphere")
    @test_throws Exception plate_with_hole(radius=0.9)

    # An unknown cell type is refused by name, a bad count by the core.
    @test_throws ArgumentError box(cell_type="blob")
    @test_throws Exception box(dims=(-1, 2, 2))
end

@testset "grids and signed distance" begin
    # A lattice from nothing: the one constructor that takes no input mesh.
    g = grid([2, 2, 2])
    @test num_points(g) == 27
    @test num_cell_blocks(g) == 1
    close(g)

    # An empty lattice is a legal request, not an error.
    e = grid([0, 0, 0])
    @test num_points(e) == 0
    close(e)

    # The unit cube as a closed, outward-wound triangle surface.
    cube = Mesh()
    set_points!(cube, Float64[0 1 1 0 0 1 1 0; 0 0 1 1 0 0 1 1; 0 0 0 0 1 1 1 1])
    add_cell_block!(cube, "triangle",
                   Int64[1 1 5 5 1 1 2 2 3 3 4 4;
                         3 4 6 7 2 6 3 7 4 8 1 5;
                         2 3 7 8 6 5 7 6 8 7 5 8])

    q = surface_watertight_check(cube)
    @test q.watertight
    @test q.boundary_edges == 0

    v = voxelize(cube; resolution=[4, 4, 4])
    @test v.num_occupied == 64
    @test v.dims == (4, 4, 4)
    @test v.spacing[1] ≈ 0.25
    close(v.mesh)

    inside = voxelize(cube; resolution=[5, 5, 5],
                      bounds=[-0.5, -0.5, -0.5, 1.5, 1.5, 1.5],
                      fill=:inside, watertight_check=:off)
    @test inside.num_occupied == 27
    close(inside.mesh)

    tree = octree(cube; max_level=3, bounds=[-0.5, -0.5, -0.5, 1.5, 1.5, 1.5],
                  fill=:inside, watertight_check=:off)
    @test tree.dimension == 3
    @test tree.num_leaves > 0
    @test tree.finest_level == 3
    close(tree.mesh)
    @test_throws ArgumentError octree(cube; balance=:diagonal)
    @test_throws ArgumentError octree(cube; transition=:wedges)
    templ = octree(cube; max_level=3, bounds=[-0.5, -0.5, -0.5, 1.5, 1.5, 1.5],
                   transition=:templates)
    @test templ.num_hanging == 0
    close(templ.mesh)

    # octree_mesh: graded tetrahedra inside the cube, then its castellated leaves.
    tets = octree_mesh(cube; max_size=0.5, min_size=0.125)
    @test tets.output == "tet"
    @test "tetra" in cell_block_types(tets.mesh)
    @test tets.num_tetrahedra > 0
    @test tets.num_inverted == 0
    @test tets.warnings isa Vector{String}
    @test length(tets.warnings) == tets.num_warnings
    close(tets.mesh)
    cells = octree_mesh(cube; output=:castellated, max_size=0.5, min_size=0.125)
    @test cells.output == "castellated"
    @test "hexahedron" in cell_block_types(cells.mesh)
    @test cells.num_hexahedra > 0
    close(cells.mesh)
    # A max_level too coarse for min_size is a warning, one entry per line.
    coarse = octree_mesh(cube; max_size=0.5, min_size=0.125, max_level=1)
    @test coarse.num_warnings == 1
    @test occursin("coarsens min_size", coarse.warnings[1])
    close(coarse.mesh)
    @test_throws ArgumentError octree_mesh(cube; output=:prisms)
    @test_throws ArgumentError octree_mesh(cube; fill=:surface)

    # An unknown fill fails by name rather than silently defaulting.
    @test_throws ArgumentError voxelize(cube; resolution=[2, 2, 2], fill=:solid)
    # An explicit plane for 2-D pixels; an unknown one fails by name.
    flat = voxelize(cube; resolution=[4, 4, 0], plane=:xy)
    @test flat.dims == (4, 4, 1)
    close(flat.mesh)
    @test_throws ArgumentError voxelize(cube; resolution=[4, 4, 0], plane=:uv)

    # The cube's exact SDF is known: the centre is 0.5 in, the others 1.0 out.
    d = sample_distance(cube, [0.5 2.0 -1.0; 0.5 0.5 0.5; 0.5 0.5 0.5];
                        watertight_check=:off)
    @test length(d) == 3
    @test d[1] ≈ -0.5 atol = 1e-12
    @test d[2] ≈ 1.0 atol = 1e-12
    @test d[3] ≈ 1.0 atol = 1e-12

    qgrid = grid([2, 2, 2]; origin=(-0.5, -0.5, -0.5), spacing=(1.0, 1.0, 1.0))
    f = distance_to_surface(qgrid, cube; watertight_check=:off, record_inside=true)
    @test f.quality.watertight
    @test f.num_banded == 0
    @test num_point_data(f.mesh) == 2   # sdf:distance and sdf:inside
    close(f.mesh)
    close(qgrid)

    # compute_sdf: the grid and the field in one call.
    sdf = compute_sdf(cube; resolution=[4, 4, 4], watertight_check=:off)
    @test sdf.dims == (4, 4, 4)
    @test sdf.max_depth == 0
    @test num_point_data(sdf.mesh) == 1
    close(sdf.mesh)

    # The octree refines only near the surface.
    tree = compute_sdf(cube; structure=:octree, root_resolution=4, max_depth=2,
                       watertight_check=:off)
    @test tree.max_depth == 2
    @test cell_block_info(tree.mesh, 1).num_cells > 64
    @test cell_block_info(tree.mesh, 1).num_cells < 4096
    close(tree.mesh)

    # resolution/cell_size size a voxel grid; an octree's finest cell is already
    # determined by root_resolution and max_depth.
    @test_throws MeshioError compute_sdf(cube; structure=:octree, resolution=[4, 4, 4])
    @test_throws ArgumentError compute_sdf(cube; structure=:quadtree)

    # The predicate crop, composed with a cell-centred distance field.
    dom = grid([4, 4, 4]; origin=(-0.5, -0.5, -0.5), spacing=(0.5, 0.5, 0.5))
    field = distance_to_surface(dom, cube; location=:center, watertight_check=:off)
    kept = crop_predicate(field.mesh, "sdf:distance"; compare="<", value=0.0)
    @test cell_block_info(kept, 1).num_cells == 8
    close(kept)
    @test_throws ArgumentError crop_predicate(field.mesh, "sdf:distance"; compare="~")
    @test_throws MeshioError crop_predicate(field.mesh, "nope")
    close(field.mesh)
    close(dom)
    close(cube)
end

@testset "operations: compute_normals" begin
    # The unit cube surface (12 triangles, consistently wound): one smooth
    # normal per point, or 24 points once split at a 30 degree crease.
    conn = Int64[1 1 5 5 1 1 2 2 3 3 4 4;
                 3 4 6 7 2 6 3 7 4 8 1 5;
                 2 3 7 8 6 5 7 6 8 7 5 8]
    cube = Mesh()
    set_points!(cube, Float64[0 1 1 0 0 1 1 0; 0 0 1 1 0 0 1 1; 0 0 0 0 1 1 1 1])
    add_cell_block!(cube, "triangle", conn)

    smooth = compute_normals(cube)
    @test num_points(smooth.mesh) == 8
    @test smooth.num_added_points == 0
    @test smooth.quality.watertight
    close(smooth.mesh)

    split = compute_normals(cube; split_angle=30, cell_normals=true,
                            record_parent_ids=true)
    @test num_points(split.mesh) == 24
    @test split.num_added_points == 16
    @test split.num_split_points == 8
    @test num_point_data(split.mesh) >= 2
    close(split.mesh)

    @test_throws ArgumentError compute_normals(cube; weight=:bogus)
    @test_throws MeshioError compute_normals(cube; split_angle=270)
    close(cube)
end

@testset "operations: feature edges, Hausdorff, regions, periodic" begin
    conn = Int64[1 1 5 5 1 1 2 2 3 3 4 4;
                 3 4 6 7 2 6 3 7 4 8 1 5;
                 2 3 7 8 6 5 7 6 8 7 5 8]
    pts = Float64[0 1 1 0 0 1 1 0; 0 0 1 1 0 0 1 1; 0 0 0 0 1 1 1 1]
    cube = Mesh()
    set_points!(cube, pts)
    add_cell_block!(cube, "triangle", conn)

    fe = feature_edges(cube)
    @test fe.num_feature == 12
    @test fe.num_boundary == 0
    close(fe.mesh)
    @test_throws MeshioError feature_edges(cube; feature_angle=200)

    # select_region: the two triangles of the top face, grown from a seed above it.
    sel = select_region(cube, "top"; seed=(0.5, 0.5, 2.0))
    @test sel.num_selected == 2
    @test sel.num_grown == 2
    @test sel.num_components == -1
    @test any(r -> r.name == "top" && r.kind == :cell, regions(sel.mesh))
    close(sel.mesh)
    sel = select_region(cube, "low"; kind="point", box=((-1, -1, -1), (2, 2, 0.5)))
    @test sel.num_selected == 4
    close(sel.mesh)
    sel = select_region(cube, "flat"; quality_metric="min_angle", quality_op=">",
                        quality_value=0.0, component=1)
    @test sel.num_selected == 12
    @test sel.num_components == 1
    close(sel.mesh)
    @test_throws MeshioError select_region(cube, "none")
    @test_throws ArgumentError select_region(cube, "x"; kind="edge", component=1)

    seg = segment(cube)
    @test seg.num_patches == 6
    @test seg.num_feature_edges == 12
    fit = fit_primitives(seg.mesh)
    @test fit.num_plane == 6
    mz = fit_primitives(seg.mesh; criterion="minimum_zone")
    @test mz.num_plane == 6
    close(mz.mesh)
    @test_throws ArgumentError fit_primitives(seg.mesh; criterion="chebyshev")
    step_path = joinpath(mktempdir(), "elements.step")
    el = write_step_elements(step_path, fit.mesh)
    @test el.num_planes == 6 && isfile(step_path)
    @test write_step_elements(step_path, fit.mesh; patches=[0]).num_planes == 1
    @test_throws MeshioError write_step_elements(step_path, fit.mesh; patches=[99])
    tiles_dir = joinpath(mktempdir(), "tiles")
    tl = tile(cube, tiles_dir; max_triangles=4, up_axis="y")
    @test tl.num_triangles == 12 && tl.num_tiles > 1 && isempty(tl.warnings)
    @test isfile(joinpath(tiles_dir, "tileset.json"))
    @test_throws MeshioError tile(cube, tiles_dir)
    @test tile(cube, tiles_dir; overwrite=true).num_tiles == 1
    @test_throws MeshioError tile(cube, tiles_dir; overwrite=true, arrays=["nope"])
    @test_throws ArgumentError tile(cube, tiles_dir; up_axis="up")
    @test_throws ArgumentError tile(cube, tiles_dir; compression="draco")
    cl = clip(cube, (0.0, 0.0, 0.5), (0.0, 0.0, 1.0))
    @test cl.num_loops == 1 && cl.num_cap_triangles > 0
    close(cl.mesh)
    fl = flip_normals(cube)
    @test fl.num_flipped == 12
    close(fl.mesh)
    ri = remove_islands(cube)
    @test ri.num_components == 1 && ri.num_removed == 0
    close(ri.mesh)
    @test_throws ArgumentError remove_islands(cube; connectivity="face")
    os = offset_surface(cube, 0.1)
    @test os.num_folded == 0 && os.max_move >= 0.1
    close(os.mesh)
    ho = hollow(cube, 0.1)
    @test ho.num_rim_quads == 0
    close(ho.mesh)
    @test_throws ArgumentError thicken(cube, 0.1; side="sideways")
    it = fit_cad_iterate(cube; backend="native")
    @test it.target_met && it.num_rounds == 1 && it.stop_reason == "target"
    fs = face_support(it.mesh, cube)
    @test fs.num_measured == fs.num_faces
    close(fs.mesh)
    close(it.mesh)
    @test_throws ArgumentError fit_cad_iterate(cube; part_class="plastic")
    @test_throws MeshioError constrain_primitives(cube)
    # recognize_holes (roadmap 17.5): three tubes in a row.
    tube_pts = zeros(3, 288)
    tube_quads = zeros(Int64, 4, 288)
    for t in 0:2, k in 0:23
        for ring in 0:3
            a, r = 2pi * k / 24, iseven(ring) ? 2.0 : 3.0
            tube_pts[:, 96t + 24ring + k + 1] = [10t + r * cos(a), r * sin(a), ring < 2 ? 0.0 : 4.0]
        end
        a, a1 = 96t + k + 1, 96t + (k + 1) % 24 + 1
        tube_quads[:, 96t + 4k + 1] = [a + 24, a1 + 24, a1 + 72, a + 72]
        tube_quads[:, 96t + 4k + 2] = [a, a + 48, a1 + 48, a1]
        tube_quads[:, 96t + 4k + 3] = [a + 48, a + 72, a1 + 72, a1 + 48]
        tube_quads[:, 96t + 4k + 4] = [a, a1, a1 + 24, a + 24]
    end
    tubes = Mesh()
    set_points!(tubes, tube_pts)
    add_cell_block!(tubes, "quad", tube_quads)
    tube_seg = segment(tubes)
    tube_fit = fit_primitives(tube_seg.mesh)
    rh = recognize_holes(tube_fit.mesh)
    @test length(rh.holes) == 3 && rh.num_classified == 3 && rh.num_bosses == 3
    @test all(h -> h.kind == "through" && h.pattern == 1, rh.holes)
    @test isapprox(rh.holes[2].centre[1], 10.0; atol=1e-6)
    @test isapprox(rh.holes[2].steps[1].diameter, 4.0; atol=1e-6)
    @test length(rh.patterns) == 1 && rh.patterns[1].model == "grid"
    @test rh.patterns[1].members == [1, 2, 3] && rh.patterns[1].circle === nothing
    @test rh.patterns[1].grid.count == (3, 1)
    @test_throws MeshioError recognize_holes(tubes)
    foreach(close, (rh.mesh, tube_fit.mesh, tube_seg.mesh, tubes))
    @test_throws MeshioError profile_solid(cube, "extrude:1")
    ms = measure(cube, """{"elements": [
        {"name": "A", "fit": "plane", "seeds": [[0.5, 0.5, 0.0]]},
        {"name": "B", "fit": "plane", "seeds": [[1.0, 0.5, 0.5]]}],
      "tolerances": [{"type": "perpendicularity", "feature": "B", "datum": "A", "limit": 1e-9}]}""")
    @test ms.num_elements == 2 && ms.num_fail == 0 && occursin("perpendicularity", ms.report_json)
    al = align_datums(ms.mesh, "A", "B")
    @test size(al.matrix) == (4, 4) && al.matrix[4, 4] == 1.0
    close(al.mesh)
    @test measure_element_primitive(ms.mesh, "A").type == 1
    close(ms.mesh)
    close(fit.mesh)
    # refine_patches (v17.11.0): six planes are already one patch each.
    ref = refine_patches(seg.mesh)
    @test ref.num_patches == 6
    @test ref.num_primitive == 6
    @test ref.num_splits == 0 && ref.num_merges == 0
    @test isapprox(ref.explained_area_fraction, 1.0; atol=1e-12)
    @test ref.stop in (:unchanged, :small_gain, :iteration_cap, :energy_rose)
    @test ref.tolerance > 0
    close(ref.mesh)
    ref = refine_patches(seg.mesh; types=("plane",), ransac_seed=UInt64(42), max_iterations=0)
    @test ref.stop == :iteration_cap
    @test ref.num_iterations == 0
    close(ref.mesh)
    @test_throws ArgumentError refine_patches(seg.mesh; types=("blob",))
    @test_throws MeshioError refine_patches(seg.mesh; tolerance=0)
    @test_throws MeshioError segment(cube; feature_angle=200)
    @test_throws MeshioError fit_primitives(cube)  # no segment:patch labels
    seeded = fit_primitives(seg.mesh; types=("plane",), seeds=[[0.5, 0.5, 1.0]])
    @test seeded.num_plane == 1 && seeded.num_feature_cells > 0
    @test_throws ArgumentError fit_primitives(seg.mesh; used_points="5sigma")
    close(seg.mesh)
    @test_throws MeshioError refine_patches(cube)  # no segment:patch labels
    # fit_cad refines the segmentation on request, on every backend.
    refined = fit_cad(cube; backend="native", refine_segmentation=true, max_refine_iterations=5)
    @test refined.refined
    @test refined.num_plane == 6
    @test isapprox(refined.explained_area_fraction, 1.0; atol=1e-12)
    close(refined.mesh)
    plain = fit_cad(cube; backend="native")
    @test !plain.refined && !plain.refinement_kept
    @test plain.num_refine_splits == 0 && plain.explained_area_fraction == 0.0
    # The Phase 3 report (v17.11.0): closed on every backend, NaN unmeasured.
    @test plain.closed
    @test isnan(plain.hausdorff_max) && isnan(plain.hausdorff_rms)
    @test plain.num_freeform_general == 0 && plain.num_snapped_junctions == 0
    close(plain.mesh)
    @test_throws MeshioError fit_cad(cube; backend="native", max_freeform_poles=3)
    @test_throws MeshioError fit_cad(cube; backend="native", sew_tolerance=-1.0)
    general = fit_cad(cube; backend="native", freeform_general=true, max_freeform_splits=0,
                      freeform_smoothing=1e-10)
    @test general.closed && general.num_plane == 6
    close(general.mesh)
    # The constrained primitives: off by default, and the cube keeps its faces.
    @test plain.num_constrained_primitives == 0 && plain.num_constraint_groups == 0
    constrained = fit_cad(cube; backend="native", constrain_primitives=true)
    @test constrained.num_faces == 6 && constrained.num_demoted == 0
    @test 0 <= constrained.num_constrained_primitives <= 6
    close(constrained.mesh)
    # The validation report (unreleased): the cube's planes lie on its skin.
    validated = fit_cad(cube; backend="native", validation_report=true)
    @test validated.validation_reported
    @test 0.0 <= validated.cad_to_mesh_max <= 1e-9
    @test validated.mesh_to_cad_max >= validated.mesh_to_cad_p95
    close(validated.mesh)
    scheduled = fit_cad(cube; backend="native", freeform_fit_schedule="continuation",
                        freeform_objective="sdm")
    @test scheduled.num_faces == 6
    close(scheduled.mesh)
    @test_throws ArgumentError fit_cad(cube; backend="native", freeform_objective="nope")
    kinematic = fit_cad(cube; backend="native", kinematic_surfaces=true)
    @test kinematic.num_extrusion == 0 && kinematic.num_revolution == 0
    close(kinematic.mesh)
    coupled = fit_cad(cube; backend="native", freeform_g1_solve="coupled")
    @test coupled.num_coupled_regions == 0
    close(coupled.mesh)
    @test_throws ArgumentError fit_cad(cube; backend="native", freeform_g1_solve="nope")
    if has_occt()
        snapped = fit_cad(cube; snap_junctions=true, face_deviation=true)
        @test snapped.valid && snapped.closed
        @test snapped.num_snapped_junctions > 0
        @test isfinite(snapped.hausdorff_max) && snapped.hausdorff_rms <= snapped.hausdorff_max
        close(snapped.mesh)
    end
    if has_occt()
        cad = fit_cad(cube)
        @test cad.valid
        @test cad.num_plane == 6
        @test cad.num_split_patches == 0
        @test cad.num_fillet == 0
        @test cad.num_helical == 0
        @test cad.num_variable_fillet == 0 && cad.num_blend == 0
        @test cad.num_rounded_thread == 0
        @test cad.num_vertex_blend == 0 && cad.num_chamfer == 0 && cad.num_conic_blend == 0
        @test cad.num_tapered_thread == 0 && cad.num_variable_pitch_thread == 0
        close(cad.mesh)
        bare = fit_cad(cube; freeform_split=false, fillets=false, threads=false)
        @test bare.num_plane == 6
        close(bare.mesh)
    else
        fallback = fit_cad(cube)
        @test fallback.backend == "native"
        close(fallback.mesh)
        err = try
            fit_cad(cube; backend="occt")
            nothing
        catch e
            e
        end
        @test err isa MeshioError
        @test occursin("MESHIOPLUSPLUS_WITH_OCCT", sprint(showerror, err))
    end

    other = Mesh()
    set_points!(other, pts)
    add_cell_block!(other, "triangle", conn)
    h = hausdorff_distance(cube, other; face_samples=2)
    @test h.distance < 1e-12  # face samples: rounding, not exactly 0
    @test h.num_samples_a == 8 + 12 * 4
    close(other)

    add_region!(cube, "bottom", :point, [1, 2, 3, 4])
    add_region!(cube, "top", :point, [5, 6, 7, 8])
    u = edit_regions(cube, :union, ["bottom", "top"]; output="all")
    @test length(regions(u)) == 3
    remove_region!(u, 1)
    @test length(regions(u)) == 2
    close(u)
    @test_throws ArgumentError edit_regions(cube, :xor, ["bottom"])

    p = match_periodic_nodes(cube, "bottom", "top"; translate=(0, 0, 1))
    @test p.slave == [1, 2, 3, 4]
    @test p.master == [5, 6, 7, 8]
    @test p.num_fixed == 0
    @test_throws MeshioError match_periodic_nodes(cube, "bottom", "top"; translate=(0, 0, 0.5))

    # Geodesic distance from one cube corner: the far one is about 2.24 away.
    gd = geodesic_distance(cube, [1])
    @test gd.converged && gd.num_sources == 1 && gd.num_unreached == 0
    @test 1.8 < gd.max_distance < 2.6
    close(gd.mesh)
    @test_throws MeshioError geodesic_distance(cube, Int[])
    gi = geodesic_distance(cube, [1]; intrinsic_delaunay=true)
    @test gi.converged && 1.8 < gi.max_distance < 2.6
    close(gi.mesh)

    # Two obtuse triangles across their long edge: one flip clears the negative weight.
    kite = Mesh()
    set_points!(kite, Float64[-1 1 0 0; 0 0 0.1 -0.1; 0 0 0 0])
    add_cell_block!(kite, "triangle", Int64[1 2; 2 1; 3 4])
    idt = intrinsic_delaunay(kite)
    @test idt.num_flips == 1 && idt.num_negative_before == 1 && idt.num_negative_after == 0
    @test idt.converged && idt.num_boundary_edges == 4
    @test sum(idt.mass.values) ≈ 0.2
    @test mesh_operator(kite; intrinsic_delaunay=true).values == idt.laplacian.values
    @test sum(mesh_operator(kite; kind=:mass_lumped).values) ≈ 0.2
    @test_throws MeshioError mesh_operator(kite; kind=:gradient, intrinsic_delaunay=true)
    @test_throws MeshioError intrinsic_delaunay(kite; max_flips=-1)
    close(kite)

    # A UV atlas of the closed cube: several charts, nothing flipped.
    pa = parameterize(cube)
    @test pa.num_charts >= 2 && pa.num_flipped == 0 && pa.num_seam_points > 0
    @test pa.stretch >= 1.0 - 1e-9
    close(pa.mesh)
    @test_throws MeshioError parameterize(cube; max_stretch=0.5)
    ps = parameterize(cube; method=:slim, pack_method=:skyline)
    @test ps.num_flipped == 0 && ps.distortion >= 1.0 - 1e-9
    close(ps.mesh)
    @test_throws ArgumentError parameterize(cube; method=:abf)
    # Three corners pushed one along x: the cube follows whole, and a cage does
    # the same to it again.
    da = deform_arap(cube, [1, 2, 4], [1.0 0 0; 2 0 0; 1 1 0]; max_iterations=200)
    @test da.num_handles == 3 && da.num_nodes_moved == 8
    @test isapprox(da.max_displacement, 1.0; atol=1e-6) && da.energy < 1e-10
    for coordinates in (:mean_value, :green)
        dc = deform_cage(cube, cube, da.mesh; coordinates=coordinates)
        @test dc.num_nodes_moved == 8 && dc.num_outside == 0
        close(dc.mesh)
    end
    close(da.mesh)
    @test_throws MeshioError deform_arap(cube)
    @test_throws ArgumentError deform_arap(cube, [1], zeros(2, 3))
    @test_throws MeshioError morph(cube, "missing")
    @test_throws MeshioError untangle(cube)  # a surface: no volume cell
    @test_throws MeshioError prepare_metric(cube, ["missing"])
    # Math on meshes (roadmap 15): the square [-1, 1]^2 as 32 triangles.
    function math_square(step=0)
        s = Mesh()
        xs = [(-1 + 0.5i, -1 + 0.5j, 0.0) for j in 0:4 for i in 0:4]
        set_points!(s, [p[c] for c in 1:3, p in xs])
        tris = Int64[]
        for j in 0:3, i in 0:3
            a = 5j + i + 1
            append!(tris, (a, a + 1, a + 6, a, a + 6, a + 5))
        end
        add_cell_block!(s, "triangle", reshape(tris, 3, :))
        add_point_data!(s, "turn", [c == 1 ? -p[2] : p[1] for c in 1:2, p in xs])
        add_point_data!(s, "saddle", [c == 1 ? p[1] : -p[2] for c in 1:2, p in xs])
        add_point_data!(s, "bowl", [p[1]^2 + p[2]^2 for p in xs])
        add_point_data!(s, "wave", [cos(0.4step) * p[1] + sin(0.4step) * p[2] for p in xs])
        return s
    end
    sq = math_square()
    em = error_metric(sq, "bowl", 100)
    @test isapprox(em.complexity, 100; rtol=1e-8) && size(point_data(em.mesh, "metric")) == (3, 25)
    vc = vortex_criteria(sq, "turn"; criteria=["q", "wall_shear"])
    @test vc.num_wall_facets == 16 && isapprox(vc.wall_area, 8) && length(vc.wall_force) == 3
    @test_throws MeshioError vortex_criteria(sq, "turn"; criteria=["swirl"])
    vt = vector_field_topology(sq, "saddle")
    @test vt.num_saddles == 1 && vt.num_separatrices == 4
    hh = helmholtz_hodge(sq, "saddle")
    @test isapprox(hh.energy_exact, hh.energy)
    dec = dec_operators(sq)
    @test dec.dim == 2 && 25 - size(dec.edges, 2) + size(dec.faces, 2) == 1
    @test isapprox(sum(dec.star0), 4) && isempty(dec.star3)
    @test_throws MeshioError dec_operators(sq; star="round")
    mi = mortar_interface(sq, sq; return_quadrature=true)
    @test isapprox(mi.overlap_area, 4) && mi.num_uncovered == 0 && mi.quadrature !== nothing
    @test mortar_interface(sq, sq).quadrature === nothing
    mktempdir() do dir
        for k in 0:8
            mio.write(math_square(k), joinpath(dir, "wave_$k.vtu"))
        end
        seq = Sequence(joinpath(dir, "wave_*.vtu"))
        pod = sequence_pod(seq, "wave")
        @test pod.num_modes == 2 && !pod.randomized
        dmd = sequence_dmd(seq, "wave"; time_step=1)
        @test dmd.rank == 2 && dmd.residual < 1e-10
        @test_throws MeshioError sequence_dmd(seq, "missing")
        close(seq)
    end
    ee = laplacian_eigenmodes(cube; num_modes=4)
    @test ee.converged && ee.num_degenerate == 0
    close(ee.mesh)
    @test_throws MeshioError laplacian_eigenmodes(cube; num_modes=9)
    rr = register_rigid(cube, cube)
    @test rr.converged && rr.rms < 1e-12
    @test isapprox(rr.matrix, [1.0 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 1]; atol=1e-12)
    @test_throws ArgumentError register_rigid(cube, cube; method="affine")
    ra = register_rigid(cube, cube; initial="auto", symmetric_check=true)
    @test ra.rms < 1e-8 && length(ra.candidate_rms) == 24 && ra.chosen_candidate >= 0
    @test !isempty(ra.warnings)  # a cube is symmetric
    @test_throws ArgumentError register_rigid(cube, cube; initial="guess")
    lm = register_landmarks([0.0 0 0; 1 0 0; 0 2 0], [1.0 2 3; 2 2 3; 1 4 3])
    @test isapprox(lm.matrix[1:3, 4], [1.0, 2.0, 3.0]; atol=1e-12) && lm.rms < 1e-12
    @test_throws MeshioError register_landmarks([0.0 0 0; 1 0 0], [0.0 0 0; 1 0 0])
    sp = find_symmetry_plane(cube)
    @test sp.share > 0.9 && isapprox(sum(abs2, sp.normal), 1.0; atol=1e-12)
    al = auto_align(cube)
    @test al.mode == "face" && al.share > 0.9
    close(al.mesh)
    dv = deviation(cube, cube; register=true)
    @test dv.registered && size(dv.matrix) == (4, 4)
    close(dv.mesh)
    nn = estimate_normals(cube; k=3)
    @test nn.num_degenerate == 0 && nn.num_components == 1
    close(nn.mesh)
    @test_throws ArgumentError estimate_normals(cube; orientation="inward")
    cloud = sphere_points(; n=800)
    rs = reconstruct_surface(cloud)
    @test rs.estimated_normals && rs.num_components == 1 && rs.num_triangles > 0
    close(rs.mesh)
    @test_throws MeshioError reconstruct_surface(cloud; k=0)
    rp = reconstruct_surface(cloud; method=:screened_poisson, depth=6)
    @test rp.num_components == 1 && 0 < rp.depth <= 6 && rp.num_leaves > 0
    close(rp.mesh)
    rb = reconstruct_surface(cloud; method=:ball_pivoting)
    @test rb.num_triangles > 0 && rb.largest_radius > rb.spacing
    close(rb.mesh)
    @test_throws ArgumentError reconstruct_surface(cloud; method=:poisson)
    @test_throws MeshioError reconstruct_surface(cloud; estimate_normals=false)
    # remesh_quads (roadmap 7.7.3): a name no remesher has is refused; with the
    # installed QuadriFlow the sphere comes back all quads.
    qb = remesh_quads_backends()
    @test issorted(qb)
    skin = reconstruct_surface(cloud).mesh
    @test_throws MeshioError remesh_quads(skin; backend="no-such-remesher")
    if "quadriflow" in qb
        rq = remesh_quads(skin; backend="quadriflow", target_faces=400)
        @test rq.backend == "quadriflow" && rq.num_quads > 0 && rq.num_triangles == 0
        close(rq.mesh)
    end
    close(skin)
    close(cloud)
    # cut_level_set (doc/cut.md): the cube skin cut by the plane x = 0.3 -- four
    # strips of 0.3 and the face x = 0 -- or the refusal naming the build flag.
    plane = [([0.3, 0.0, 0.0], [1.0, 0.0, 0.0])]
    if has_cutcells()
        cl = cut_level_set(cube; planes=plane)
        @test cl.backend == "lut" && abs(cl.measure - 2.2) < 1e-12 && cl.dimension == 2
        close(cl.mesh)
        cq = cut_quadrature(cube; planes=plane, selection="plane0 = 0", order=2)
        @test abs(cq.sum_weights - 4.0) < 1e-12 && cq.num_points > 0
        close(cq.mesh)
    else
        @test_throws MeshioError cut_level_set(cube; planes=plane)
    end
    hh = convex_hull(cube)
    @test hh.dimension == 3 && hh.num_vertices == 8 && hh.num_facets == 12
    @test isapprox(hh.volume, 1.0)
    close(hh.mesh)
    dd = delaunay_2d(cube)
    @test dd.num_triangles == 2 && dd.num_duplicates == 4
    close(dd.mesh)
    dd = delaunay_2d(cube; max_size=0.3)
    @test dd.num_added > 0 && dd.longest_edge <= 0.3 + 1e-12
    close(dd.mesh)
    d3 = delaunay_3d(cube)
    @test isapprox(d3.volume, 1.0) && d3.num_open_edges == 0
    @test num_cells(d3.mesh) == d3.num_tetrahedra
    close(d3.mesh)
    as = adapt_surface(cube; hmax=0.4)
    @test as.num_triangles_after == num_cells(as.mesh)
    @test as.max_deviation <= as.hausd && as.min_angle_after > 25.0
    close(as.mesh)
    @test_throws ArgumentError adapt_surface(cube; sizing="best")
    cc = convert_coordinates(cube; system="spherical", origin=(0.5, 0.5, 0.5))
    @test cc.num_arrays == 0 && cc.num_singular == 0
    close(cc.mesh)
    @test_throws ArgumentError convert_coordinates(cube; system="polar")

    # A triangulated cube surface: 12 edges and 6 face diagonals, 1-based CSR.
    g = adjacency(cube)
    @test length(g.indptr) == 9
    @test g.indptr[1] == 1 && g.indptr[end] == 2 * 18 + 1
    @test extrema(g.indices) == (1, 8)
    @test length(adjacency(cube; kind="cell").indptr) == 12 + 1
    @test_throws MeshioError adjacency(cube; kind="edge")
    mg = multiscale_graph(cube; num_levels=1)
    @test length(mg.levels) == 2
    fine = mg.levels[1]
    @test size(fine.points) == (3, 8) && size(fine.edge_index) == (2 * 18, 2)
    @test extrema(fine.edge_index) == (1, 8) && size(fine.edge_features) == (4, 2 * 18)
    @test fine.points[:, fine.ids] == mg.levels[2].points
    @test fine.indptr[end] == length(fine.indices) + 1 == length(fine.weights) + 1
    @test mg.levels[2].ids === nothing && mg.world_edge_index === nothing
    @test_throws MeshioError multiscale_graph(cube; coarsening="random")
    gpath = joinpath(mktempdir(), "cube.graph")
    gs = write_graph(gpath, cube)
    @test (gs.num_vertices, gs.num_edges) == (8, 18)
    @test startswith(read(gpath, String), "8 18\n")
    @test_throws MeshioError write_graph(joinpath(mktempdir(), "cube.txt"), cube)

    q = check_quality(cube; require="min_angle >= 30")
    @test q.passed
    @test q.num_checks == 3
    @test occursin("PASS", q.summary)
    @test !check_quality(cube; require="min_angle >= 50").passed
    @test_throws MeshioError check_quality(cube; require="bogus >= 1")
    close(cube)

    interface_mesh = Mesh()
    set_points!(interface_mesh, Float64[0 1 0 0 0; 0 0 1 0 0; 0 0 0 1 -1])
    add_cell_block!(interface_mesh, "tetra", Int64[1 1; 2 3; 3 2; 4 5])
    add_region!(interface_mesh, "upper", :cell, [1]; dim=3)
    add_region!(interface_mesh, "lower", :cell, [2]; dim=3)
    add_region!(interface_mesh, "slave", :point, [1])
    add_region!(interface_mesh, "cut", :side, reshape(Int64[1, 3], 2, 1))

    found = find_interface(interface_mesh, "upper", "lower")
    @test found.report.num_pairs == 1
    @test found.report.side_a == reshape(Int64[1, 3], 2, 1)
    @test num_cell_blocks(found.mesh) == 1
    close(found.mesh)

    contacts = contact_pairs(interface_mesh, "slave", "lower"; tolerance=10)
    @test contacts.slave_point == [1]
    @test contacts.master_cell == [2]
    @test size(contacts.local_coordinates) == (3, 1)
    @test isempty(contacts.unmatched)

    split = split_interface(interface_mesh, "cut"; add_cohesive=true)
    @test split.num_duplicated_points == 3
    @test split.num_cohesive_cells == 1
    close(split.mesh)
    close(interface_mesh)
end

@testset "operations: agglomerate options, blend_steps, resample" begin
    m = fixture()
    a = agglomerate(m; target_group_size=2, merge_coplanar_faces=true, min_sphericity=0.1)
    @test a.num_faces_merged >= 0
    @test a.num_rejected >= 0
    close(a.mesh)

    n = num_points(m)
    mktempdir() do dir
        steps = Mesh[]
        for k in 0:1
            add_point_data!(m, "u", fill(10.0 * k, n))
            mio.write(m, joinpath(dir, "step_$k.vtu"))
            push!(steps, mio.read(joinpath(dir, "step_$k.vtu")))
        end
        h = blend_steps(steps[1], steps[2], 0.25)
        @test point_data(h, "u") ≈ fill(2.5, n)
        close(h)
        foreach(close, steps)

        s = Sequence(joinpath(dir, "step_*.vtu"); time_from="index")
        resample(s, joinpath(dir, "out_{index}.vtu"), [0.0, 0.5, 1.0])
        r = mio.read(joinpath(dir, "out_1.vtu"))
        @test point_data(r, "u") ≈ fill(5.0, n)
        close(r)
        @test_throws MeshioError resample(s, joinpath(dir, "bad_{index}.vtu"), [2.0])
        @test_throws ArgumentError resample(s, joinpath(dir, "x_{index}.vtu"), [0.0]; method=:cubic)
        close(s)
    end
    close(m)
end

@testset "operations: repair, shrinkwrap, sobolev_deform" begin
    # The unit cube surface with two facets flipped: repair rewinds exactly
    # those and reports a watertight output; minus one facet, the hole is
    # filled by a centroid fan in a trailing block.
    conn = Int64[1 1 5 5 1 1 2 2 3 3 4 4;
                 3 4 6 7 2 6 3 7 4 8 1 5;
                 2 3 7 8 6 5 7 6 8 7 5 8]
    broken = copy(conn)
    broken[2, 1], broken[3, 1] = broken[3, 1], broken[2, 1]
    broken[2, 9], broken[3, 9] = broken[3, 9], broken[2, 9]
    cube = Mesh()
    set_points!(cube, Float64[0 1 1 0 0 1 1 0; 0 0 1 1 0 0 1 1; 0 0 0 0 1 1 1 1])
    add_cell_block!(cube, "triangle", broken)
    r = repair(cube)
    @test r.quality_before.inconsistent_pairs > 0
    @test r.quality_after.watertight
    @test r.num_flipped == 2
    @test r.num_components == 1
    @test r.num_holes_detected == 0
    @test num_points(r.mesh) == 8
    close(r.mesh)
    close(cube)

    holed = Mesh()
    set_points!(holed, Float64[0 1 1 0 0 1 1 0; 0 0 1 1 0 0 1 1; 0 0 0 0 1 1 1 1])
    add_cell_block!(holed, "triangle", conn[:, 2:end])
    h = repair(holed)
    @test h.num_holes_filled == 1
    @test h.num_faces_added == 3
    @test h.num_points_added == 1
    @test h.quality_after.watertight
    @test num_cell_blocks(h.mesh) == 2
    close(h.mesh)
    h2 = repair(holed; fill_holes=false)
    @test h2.num_holes_detected == 0
    @test h2.quality_after.boundary_edges == 3
    close(h2.mesh)
    h3 = repair(holed; fill_style="flat")
    @test h3.num_faces_added == 1 && h3.num_points_added == 0
    close(h3.mesh)
    @test_throws ArgumentError repair(holed; fill_style="smooth")
    close(holed)

    # Shrinkwrap three points onto the z = 0 square with an offset; a float
    # weights array blends the second one halfway.
    target = Mesh()
    set_points!(target, Float64[0 4 4 0; 0 0 4 4; 0 0 0 0])
    add_cell_block!(target, "triangle", Int64[1 1; 2 3; 3 4])
    cloud = Mesh()
    set_points!(cloud, Float64[1 2 3; 1 2 1; 0.5 -0.7 1.5])
    add_cell_block!(cloud, "vertex", Int64[1 2 3])
    add_point_data!(cloud, "w", Float64[1.0, 0.5, 1.0])
    w = shrinkwrap(cloud, target; offset=0.25, weights="w", record_distance=true)
    @test w.num_projected == 3
    @test w.num_skipped == 0
    @test w.quality.boundary_edges == 4
    p = points(w.mesh)
    @test p[3, 1] ≈ 0.25 atol=1e-15
    @test p[3, 2] ≈ -0.7 + 0.5 * (0.25 + 0.7) atol=1e-15
    @test p[3, 3] ≈ 0.25 atol=1e-15
    close(w.mesh)
    @test_throws ArgumentError shrinkwrap(cloud, target; normal_weight=:nope)
    close(cloud)
    close(target)

    # Sobolev: a checkerboard on a triangle grid is damped, a pinned corner
    # stays, and a constant field is preserved exactly in zero iterations.
    n = 4
    gp = zeros(3, n * n)
    d = zeros(3, n * n)
    for j in 0:n-1, i in 0:n-1
        gp[:, j*n+i+1] = [i, j, 0.0]
        d[3, j*n+i+1] = isodd(i + j) ? 0.1 : -0.1
    end
    gc = Int64[]
    for j in 0:n-2, i in 0:n-2
        a = j * n + i + 1
        append!(gc, [a, a + 1, a + n + 1, a, a + n + 1, a + n])
    end
    gridm = Mesh()
    set_points!(gridm, gp)
    add_cell_block!(gridm, "triangle", reshape(gc, 3, :))
    add_point_data!(gridm, "d", d)
    pin = zeros(n * n); pin[1] = 1.0
    add_point_data!(gridm, "pin", pin)
    s = sobolev_deform(gridm, "d", 2.0; fixed_points_array="pin", record_filtered=true)
    @test s.converged
    @test s.num_iterations > 0
    @test s.num_fixed == 1
    @test s.num_isolated == 0
    @test 0.0 < s.max_displacement < 0.1
    sp = points(s.mesh)
    @test sp[3, 1] == 0.0
    @test num_point_data(s.mesh) == 3
    close(s.mesh)
    add_point_data!(gridm, "c", fill(0.4, 3, n * n))
    c = sobolev_deform(gridm, "c", 2.0)
    @test c.num_iterations == 0
    @test all(points(c.mesh)[1, :] .== gp[1, :] .+ 0.4)
    close(c.mesh)
    @test_throws MeshioError sobolev_deform(gridm, "missing", 1.0)
    close(gridm)
end

@testset "software rendering" begin
    conn = Int64[1 5 1 4 1 2; 4 6 2 8 5 3; 3 7 6 7 8 7; 2 8 5 3 4 6]
    pts = Float64[0 1 1 0 0 1 1 0; 0 0 1 1 0 0 1 1; 0 0 0 0 1 1 1 1]
    cube = Mesh()
    set_points!(cube, pts)
    add_cell_block!(cube, "quad", conn)
    add_point_data!(cube, "x", reshape(pts[1, :], 1, :))

    f = render(cube; width=48, height=32, background=rgba(255, 255, 255))
    @test f isa Frame
    @test (f.width, f.height) == (48, 32)
    @test size(f.rgba) == (4, 48, 32)
    @test size(f.cell_ids) == (48, 32)
    @test f.rgba[:, 1, 1] == UInt8[255, 255, 255, 255]
    @test count(>=(0), f.cell_ids) > 100
    @test f.range === nothing

    g = render(cube; width=40, height=40, color_by="x", colorbar=true, symmetric=true,
               clip=(5, 95), scale="linear", isolines=2, view="+z")
    @test g.range !== nothing
    @test g.range[1] == -g.range[2]
    @test any(n -> startswith(n, "x: "), g.notes)
    @test any(n -> startswith(n, "ticks: "), g.notes)

    text = render_text(cube; cols=20, rows=6, color_depth="mono")
    @test count(==('\n'), text) == 6
    @test !occursin('\e', text)
    html = render_text(cube; cols=20, rows=6, format="html")
    @test startswith(html, "<!DOCTYPE html>")

    png = render_png(cube; width=30, height=20)
    @test png[1:8] == UInt8[0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a]
    @test_throws MeshioError render_png(cube; compress=10)

    path = joinpath(mktempdir(), "frame.png")
    write_snapshot(path, cube; width=32, height=24)
    @test read(path)[1:4] == UInt8[0x89, 0x50, 0x4e, 0x47]
    @test_throws MeshioError write_snapshot(joinpath(dirname(path), "frame.vtu"), cube)

    # A cut-away: the camera sits on -x and a plane keeps x >= 0.5. The cube closes,
    # so the cut is capped (no cell, the fill colour), not the far face in the tint.
    cut = render(cube; width=32, height=32, view="-x", shading="none",
                 background=rgba(0, 0, 0), cutaway=[0.5, 0, 0, 1, 0, 0],
                 cutaway_tint=rgba(10, 200, 30))
    @test cut.cell_ids[17, 17] == -1
    @test cut.rgba[2, 17, 17] != 0xc8
    two = render(cube; width=32, height=32,
                 cutaway=[[0.5, 0, 0, 1, 0, 0], [0, 0.5, 0, 0, 1, 0]])
    @test two isa Frame
    @test_throws ErrorException render(cube; cutaway=[1, 2, 3])
    @test_throws MeshioError render(cube; cutaway=[0, 0, 0, 0, 0, 0])

    # Streamlines of a vector point array.
    add_point_data!(cube, "flow", vcat(reshape(-(pts[2, :] .- 0.5), 1, :),
                                       reshape(pts[1, :] .- 0.5, 1, :), zeros(1, size(pts, 2))))
    red(fr) = count(i -> fr.rgba[1, i] == 255 && fr.rgba[2, i] == 0 && fr.rgba[3, i] == 0,
                    CartesianIndices(size(fr.rgba)[2:3]))
    plain = render(cube; width=64, height=64, view="+z", shading="none", background=rgba(0, 0, 0))
    @test red(plain) == 0
    lines = render(cube; width=64, height=64, view="+z", shading="none",
                   background=rgba(0, 0, 0), streamlines="flow", stream_color=rgba(255, 0, 0))
    @test red(lines) > 20
    @test_throws MeshioError render(cube; streamlines="nope")
    @test_throws MeshioError render(cube; streamlines="flow", stream_seeds=0)

    @test_throws MeshioError render(cube; color_by="nope")
    @test_throws ErrorException render(cube; bogus=1)
    @test_throws ErrorException render(cube; shading="plastic")
    @test detect_color_depth(no_color="1") == "mono"
    @test detect_color_depth(color_term="truecolor") == "truecolor"
    @test detect_color_depth(term="xterm-256color") == "256"
    close(cube)
end

@testset "format side channel (mdpa)" begin
    mktempdir() do dir
        path = joinpath(dir, "side.mdpa")
        Base.write(path, """
        Begin ModelPartData
            SOLVER_TYPE static
        End ModelPartData
        Begin Table 1 TIME VALUE
            0.0 1.0
            2.0 3.0
        End Table
        Begin Nodes
        1 0 0 0
        2 1 0 0
        3 0 1 0
        4 0 0 1
        End Nodes
        Begin Elements Element3D4N
        1 0 1 2 3 4
        End Elements
        Begin Geometries Triangle3D3
        7 2 3 4
        End Geometries
        Begin SubModelPart Part
            Begin SubModelPart Inner
                Begin SubModelPartGeometries
                    7
                End SubModelPartGeometries
                Begin SubModelPartConstraints
                    1
                End SubModelPartConstraints
            End SubModelPart
        End SubModelPart
        Begin Constraints LinearMasterSlaveConstraint
            1 1 DISPLACEMENT_X 2 DISPLACEMENT_X 1.0 0.0
        End Constraints
        """)
        @test_throws MeshioError mio.read(path)
        m, info = read_with_info(path)
        @test info isa FormatInfo
        @test format_name(info) == "mdpa"
        d = mdpa_info(info)
        @test d.model_part_data == ["SOLVER_TYPE" => "static"]
        @test d.tables[1].header == "1 TIME VALUE"
        @test d.tables[1].values == [0.0 1.0; 2.0 3.0]
        @test d.geometries[1].name == "Triangle3D3"
        @test d.geometries[1].connectivity == reshape([2, 3, 4], 3, 1)
        @test d.geometries[1].ids == [7]
        @test d.submodelparts[1].name == "Part/Inner"
        @test d.submodelparts[1].geometry_ids == [7]
        @test d.submodelparts[1].constraint_ids == [1]
        @test d.raw_blocks[1].terminator == "End Constraints"
        out = joinpath(dir, "out.mdpa")
        write_with_info(m, info, out)
        m2, info2 = read_with_info(out)
        @test mdpa_info(info2).raw_blocks == d.raw_blocks
        @test mdpa_info(info2).submodelparts == d.submodelparts
        @test_throws MeshioError write_with_info(m, info, joinpath(dir, "out.vtu"))
        # A format with no side channel: nothing, and a plain read.
        vtu = joinpath(dir, "plain.vtu")
        mio.write(m, vtu)
        _, none = read_with_info(vtu)
        @test none === nothing
        close(info); close(info); close(info2); close(m); close(m2)
    end
end

end # testset

@testset "operations: find_intersections, thickness" begin
    a = icosa_sphere(; subdivisions=3)
    b = icosa_sphere(; subdivisions=3, center=(1.0, 0.0, 0.0))
    one = find_intersections(a)
    @test one.clean
    @test one.other === nothing
    two = find_intersections(a, b)
    @test two.num_pairs > 0
    @test size(two.pairs) == (2, two.num_pairs)
    @test minimum(two.pairs) >= 1
    @test two.segments !== nothing
    t = thickness(a)
    @test t.direction == "inward"
    @test t.num_missed == 0
    @test isapprox(t.min, 2.0; atol=0.05)
    @test_throws ArgumentError thickness(a; direction="sideways")
    ts = thickness(a; method="sphere", two_sided=true)
    @test ts.method == "sphere" && ts.p2 <= ts.p95
    close(ts.mesh)
    @test_throws ArgumentError thickness(a; method="laser")
    ch = slice(a, [0.0, 0.0, 0.1], [0.0, 0.0, 1.0]; chain=true)
    @test num_points(ch) > 0
    close(ch)
    ss = sections(a, [0.0, 0.0, 1.0], [-0.5, 0.5])
    @test num_points(ss) > 0
    close(ss)
    ch = slice(a, [0.0, 0.0, 0.1], [0.0, 0.0, 1.0]; chain=true)
    fc = fit_curves(ch)
    @test fc.num_circles == 1 && fc.pieces[1].type == "circle" && size(fc.frames[1]) == (4, 4)
    close(fc.mesh)
    close(ch)
    sil = silhouette(a; clearance=0.05)
    @test sil.num_loops == 1 && sil.num_holes == 0 && sil.area > 0
    close(sil.mesh)
end

@testset "operations: deviation" begin
    ref = icosa_sphere(; subdivisions=3)
    scan = icosa_sphere(; radius=1.01, subdivisions=3)
    d = deviation(scan, ref; tolerance=0.02)
    @test isapprox(d.mean, 0.01; atol=1e-9)
    @test d.share_within == 1.0
    @test length(d.histogram_counts) == 20
    @test length(d.histogram_edges) == 21
    @test sum(d.histogram_counts) == d.num_measured - d.num_outside_range
    p = deviation(scan, "sphere", [0, 0, 0, 0, 0, 0, 1.0, 0, 0, 0])
    @test isapprox(p.mean, 0.01; atol=1e-12)
    @test_throws ArgumentError deviation(scan, "blob", zeros(10))
    g = deviation_regions(deviation(scan, ref).mesh, 0.005)
    @test g.num_excess == 1
    @test g.regions[1].sign == 1
    @test g.regions[1].name == "deviation:excess_0"
    e = exaggerate(deviation(scan, ref).mesh; scale=20.0)
    @test e.num_moved > 0
    c = colorize(deviation(scan, ref).mesh, "deviation:distance"; steps=4)
    @test c.location == "point"
end

@testset "embedded MCP server" begin
    @test sizeof(MeshioPlusPlus._McpOpts) == 88
    mktempdir() do dir
        server = McpServer(; root=dir, tools=["icosa_sphere", "info"], name="solver")
        add_tool!(server, "double", "Twice n.") do arguments
            string(2 * parse(Int, match(r"\d+", arguments).match))
        end
        add_tool!(_ -> error("no licence"), server, "bad", "")
        @test_throws MeshioError add_tool!(_ -> "1", server, "info", "")
        call(name, arguments) = handle_message(server, """{"jsonrpc":"2.0","id":1,"method":"tools/call",""" *
            """"params":{"name":"$name","arguments":$arguments}}""")
        @test occursin("\"name\":\"solver\"",
                       handle_message(server, """{"jsonrpc":"2.0","id":1,"method":"initialize"}"""))
        @test handle_message(server, """{"jsonrpc":"2.0","method":"notifications/initialized"}""") === nothing
        @test occursin("unknown argument", call("double", """{"n":21}"""))
        add_tool!(server, "double2", ""; schema="""{"type":"object","properties":{"n":{}}}""") do a
            string(2 * parse(Int, match(r"\d+", a).match))
        end
        @test occursin("\"text\":\"42\"", call("double2", """{"n":21}"""))
        @test occursin("no licence", call("bad", "{}"))
        @test occursin("num_points", call("icosa_sphere", """{"output_path":"s.vtu"}"""))
        @test isfile(joinpath(dir, "s.vtu"))
        @test occursin("outside", call("info", """{"input_path":"../s.vtu"}"""))
        close(server)
        close(server)
        @test_throws MeshioError handle_message(server, "{}")
    end
    @test_throws MeshioError McpServer(; root="/no/such/directory")
end
