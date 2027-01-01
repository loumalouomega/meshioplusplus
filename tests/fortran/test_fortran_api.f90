!  License:         MIT License
!                   meshio++ default license: LICENSE
!
!  Main authors:    Vicente Mataix Ferrandiz
!
! Test program for the meshio++ Fortran module (registered as the `fortran_api`
! ctest). Plain checks, no framework: exit code 0 iff every check passed.
! argv(1) is a path PREFIX for the files the test writes (e.g.
! "<builddir>/fortran_test_out" -> "<builddir>/fortran_test_out_mesh.vtu").
!
! The mesh is deliberately non-square everywhere (5 points x 3 dims, 2 cells x
! 4 nodes, 3-component vector data) with asymmetric coordinates, so a
! transposed array mapping or a missed 1-based shift cannot cancel out.
program test_fortran_api
    use, intrinsic :: iso_fortran_env, only: real64, int64, error_unit
    use meshioplusplus
    implicit none

    type(mio_mesh) :: m, r, c, s, q, ro, seq_step
    type(mio_sequence) :: seq
    integer(int64) :: qcells, qinv, qdeg, bw
    integer(int64), allocatable :: node_perm(:)
    logical :: perm_ok, eq
    integer :: verdict
    real(real64) :: points(3, 5), vec(3, 5), sarr(6, 5)
    real(real64), allocatable :: rpoints(:, :), rdata(:), rvec(:, :)
    real(real64), pointer :: pview(:, :)
    integer(int64) :: conn(4, 2)
    integer(int64), allocatable :: rconn(:, :)
    character(:), allocatable :: prefix, vtu_path, vtk_path, msg, name
    integer :: fails, ierr, nargs, arglen, i, j

    fails = 0
    nargs = command_argument_count()
    if (nargs < 1) then
        write (error_unit, '(a)') 'usage: test_fortran_api <output-path-prefix>'
        error stop 2
    end if
    call get_command_argument(1, length=arglen)
    allocate (character(arglen) :: prefix)
    call get_command_argument(1, value=prefix)
    vtu_path = prefix//'_mesh.vtu'
    vtk_path = prefix//'_mesh.vtk'

    ! ---- module-level introspection ------------------------------------
    call check(len(mio_version()) > 0, 'mio_version() is non-empty')
    call check(len(mio_mesh_backend()) > 0, 'mio_mesh_backend() is non-empty')
    call check(mio_cell_type_dimension('tetra10') == 3, 'tetra10 is 3D')
    call check(mio_cell_type_dimension('triangle') == 2, 'triangle is 2D')
    call check(mio_cell_type_dimension('line') == 1, 'line is 1D')
    call check(mio_cell_type_dimension('vertex') == 0, 'vertex is 0D')
    call check(mio_cell_type_dimension('nope') == -1, 'an unknown cell type has dimension -1')
    call check(mio_cell_type_num_nodes('tetra10') == 10, 'tetra10 has 10 nodes')
    call check(mio_cell_type_num_nodes('polygon') == -1, 'polygon is variable-size')
    call check(mio_cell_type_num_nodes('nope') == -1, 'an unknown cell type has -1 nodes')
    call check(mio_format_readable('vtu'), 'vtu is readable')
    call check(mio_format_writable('vtu'), 'vtu is writable')
    call check(mio_format_writable('openfoam'), 'openfoam is writable since v9.20.0')
    call check(.not. mio_format_readable('nonexistent'), 'unknown format is not readable')

    block
        type(mio_mesh) :: cloud, back
        real(real64) :: xyz(3, 2)
        xyz(:, 1) = [1.0_real64, 2.0_real64, 3.0_real64]
        xyz(:, 2) = [4.0_real64, 5.0_real64, 6.0_real64]
        call cloud%create()
        call cloud%set_points(xyz)
        call cloud%write(prefix//'_lzf.pcd', codec='lzf', stat=ierr)
        call check(ierr == 0, 'PCD LZF write')
        call back%read(prefix//'_lzf.pcd', stat=ierr)
        call check(ierr == 0, 'PCD LZF read')
        call check(back%num_points() == 2, 'PCD LZF point count')
        call cloud%write(prefix//'_bad_lzf.pcd', encoding='ascii', codec='lzf', stat=ierr)
        call check(ierr /= 0, 'PCD LZF rejects ASCII')
        call cloud%free()
        call back%free()
    end block

    ! ---- native Gmsh 4.0 read, with sparse/out-of-order node tags --------
    block
        type(mio_mesh) :: legacy
        integer :: unit
        integer(int64), allocatable :: ids(:, :)
        character(:), allocatable :: legacy_path

        legacy_path = prefix//'_legacy40.msh'
        open (newunit=unit, file=legacy_path, status='replace')
        write (unit, '(a)') '$MeshFormat', '4.0 0 8', '$EndMeshFormat', &
            '$Nodes', '1 3', '22 2 0 3', '30 1 0 0', '10 0 0 0', '20 0 1 0', &
            '$EndNodes', '$Elements', '1 1', '22 2 2 1', '90 10 30 20', '$EndElements'
        close (unit)
        call legacy%read(legacy_path, 'gmsh', stat=ierr, errmsg=msg)
        call check(ierr == 0, 'Gmsh 4.0 native read succeeds')
        if (ierr == 0) then
            call check(legacy%num_points() == 3_int64, 'Gmsh 4.0 node count')
            call legacy%get_cell_block(1, ids)
            call check(all(ids(:, 1) == [2_int64, 1_int64, 3_int64]), 'Gmsh 4.0 remap is 1-based')
        end if
        call legacy%free()
        open (newunit=unit, file=legacy_path, status='old')
        close (unit, status='delete')
    end block

    ! ---- build a small tet mesh from arrays ----------------------------
    block
        type(mio_mesh) :: periodic_mesh, back
        type(mio_format_info) :: info, back_info
        integer :: unit, target
        integer(int64), allocatable :: pairs(:, :)
        real(real64), allocatable :: affine(:)
        character(:), allocatable :: input_path, output_path

        input_path = prefix//'_periodic.msh'
        output_path = prefix//'_periodic_out.msh'
        open (newunit=unit, file=input_path, status='replace')
        write (unit, '(a)') '$MeshFormat', '4.0 0 8', '$EndMeshFormat', &
            '$Nodes', '1 3', '22 2 0 3', '30 1 0 0', '10 0 0 0', '20 0 1 0', &
            '$EndNodes', '$Elements', '1 1', '22 2 2 1', '90 10 30 20', '$EndElements', &
            '$Periodic', '1', '1 12 33', '3', '30 10', '20 10', '30 10', '$EndPeriodic'
        close (unit)
        call periodic_mesh%read(input_path, 'gmsh', stat=ierr)
        call check(ierr /= 0, 'periodic info-less read refuses to lose pairs')
        call periodic_mesh%read_with_info(input_path, info, 'gmsh', stat=ierr, errmsg=msg)
        call check(ierr == 0, 'periodic read_with_info succeeds')
        if (ierr == 0) then
            call check(info%format() == 'gmsh', 'periodic format name')
            call check(info%gmsh_count(MIO_GMSH_PERIODIC) == 1, 'periodic link count')
            call check(all(info%gmsh_tags(MIO_GMSH_PERIODIC, 1) == [1, 12, 33]), 'periodic raw tags')
            affine = info%gmsh_affine(1)
            call check(size(affine) == 0, 'periodic absent affine')
            pairs = info%gmsh_pairs(1)
            call check(all(shape(pairs) == [2, 3]), 'periodic pair shape')
            call check(all(pairs == reshape([1_int64, 2_int64, 3_int64, 2_int64, &
                                             1_int64, 2_int64], [2, 3])), 'periodic 1-based rows')
            do target = 1, 2
                if (target == 1) then
                    call periodic_mesh%write_with_info(output_path, info, 'gmsh', stat=ierr)
                else
                    call periodic_mesh%write_with_info(output_path, info, 'gmsh22', stat=ierr)
                end if
                call check(ierr == 0, 'periodic write_with_info succeeds')
                call back%read_with_info(output_path, back_info, 'gmsh', stat=ierr)
                call check(ierr == 0, 'periodic reread succeeds')
                call check(all(back_info%gmsh_pairs(1) == pairs), 'periodic pairs round trip')
                call back%free()
                call back_info%free()
            end do
            open (newunit=unit, file=output_path, status='old')
            close (unit, status='delete')
        end if
        call periodic_mesh%free()
        call info%free()
        open (newunit=unit, file=input_path, status='old')
        close (unit, status='delete')
    end block

    ! ---- the triangles a STEP file stores, without a CAD kernel ---------
    block
        type(mio_mesh) :: step_mesh
        type(mio_format_info) :: info
        integer :: unit

        open (newunit=unit, file=prefix//'_face.step', status='replace', action='write')
        write (unit, '(a)') 'ISO-10303-21;', 'HEADER;', 'ENDSEC;', 'DATA;'
        write (unit, '(a)') "#1=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.)));"
        write (unit, '(a)') "#2=TRIANGULATED_FACE('',#1,3,(),$,(),((1,2,3)));"
        write (unit, '(a)') "#3=TESSELLATED_SHAPE_REPRESENTATION('',(#2),$);"
        write (unit, '(a)') 'ENDSEC;', 'END-ISO-10303-21;'
        close (unit)
        call step_mesh%read_with_info(prefix//'_face.step', info, geometry='tessellated', stat=ierr)
        call check(ierr == 0, 'step tessellated read succeeds')
        if (ierr == 0) call check(step_mesh%num_points() == 3, 'step tessellated points')
        call step_mesh%free()
        call info%free()
        call step_mesh%read_with_info(prefix//'_face.step', info, geometry='mesh', stat=ierr)
        call check(ierr /= 0, 'step geometry name is checked')
        open (newunit=unit, file=prefix//'_face.step', status='old')
        close (unit, status='delete')
    end block

    ! ---- the Exodus side channel ----------------------------------------
    ! MESHIOPLUSPLUS_TEST_EXODUS_ASSEMBLIES: tests/python/meshes/exodus_vtk/Assembly-Example.g
    block
        type(mio_mesh) :: exodus_mesh
        type(mio_format_info) :: info
        character(len=1024) :: source
        character(:), allocatable :: exodus_path
        integer :: i, pass, unit

        call get_environment_variable('MESHIOPLUSPLUS_TEST_EXODUS_ASSEMBLIES', source)
        if (len_trim(source) > 0) then
            exodus_path = prefix//'_info.exo'
            do pass = 1, 2
                if (pass == 1) then
                    call exodus_mesh%read_with_info(trim(source), info, 'exodus', stat=ierr)
                else
                    call exodus_mesh%read_with_info(exodus_path, info, 'exodus', stat=ierr)
                end if
                call check(ierr == 0, 'exodus read_with_info succeeds')
                if (ierr /= 0) exit
                call check(info%exodus_count(MIO_EXODUS_QA_RECORDS) > 0, 'exodus qa records')
                call check(info%exodus_string(MIO_EXODUS_QA_RECORDS, 1, 0) == 'io_shell', &
                           'exodus qa name')
                call check(info%exodus_count(MIO_EXODUS_INFO_RECORDS) == 2, 'exodus info records')
                do i = 1, info%exodus_count(MIO_EXODUS_ASSEMBLIES)
                    if (info%exodus_string(MIO_EXODUS_ASSEMBLIES, i, 0) == 'Top') exit
                end do
                call check(info%exodus_int(MIO_EXODUS_ASSEMBLIES, i, 0) == 400_int64, 'exodus id')
                call check(info%exodus_int(MIO_EXODUS_ASSEMBLIES, i, 1) == 16_int64, 'exodus type')
                call check(info%exodus_int(MIO_EXODUS_ASSEMBLIES, i, 2) == 3_int64, &
                           'exodus member count')
                call check(info%exodus_string(MIO_EXODUS_ASSEMBLIES, i, 1) == 'Odd', &
                           'exodus member name')
                if (pass == 1) then
                    call exodus_mesh%write_with_info(exodus_path, info, 'exodus', stat=ierr)
                    call check(ierr == 0, 'exodus write_with_info succeeds')
                end if
                call exodus_mesh%free()
                call info%free()
            end do
            open (newunit=unit, file=exodus_path, status='old')
            close (unit, status='delete')
        end if
    end block

    ! ---- the NURBS side channel of an MFEM NURBS mesh -------------------
    block
        type(mio_mesh) :: nurbs_mesh, back
        type(mio_format_info) :: info, back_info
        integer :: unit
        integer(int64), allocatable :: ids(:, :)
        real(real64), allocatable :: xyz(:, :), weights(:)
        character(:), allocatable :: input_path, output_path

        input_path = prefix//'_nurbs.mesh'
        output_path = prefix//'_nurbs_out.mesh'
        open (newunit=unit, file=input_path, status='replace')
        write (unit, '(a)') 'MFEM NURBS mesh v1.0', 'dimension', '2', 'elements', '1', &
            '5 3 0 1 2 3', 'boundary', '0', 'edges', '4', '0 0 1', '0 3 2', '1 0 3', '1 1 2', &
            'vertices', '4', 'knotvectors', '2', '2 3 0 0 0 1 1 1', '1 2 0 0 1 1', 'weights', &
            '1', '1', '1', '1', '0.70710678118654757', '0.70710678118654757', &
            'FiniteElementSpace', 'FiniteElementCollection: NURBS2', 'VDim: 2', 'Ordering: 1', &
            '1 0', '0 1', '0 2', '2 0', '1 1', '2 2'
        close (unit)
        call nurbs_mesh%read_with_info(input_path, info, 'mfem', stat=ierr, errmsg=msg)
        call check(ierr == 0, 'nurbs read_with_info succeeds')
        if (ierr == 0) then
            call check(info%format() == 'mfem', 'nurbs format name')
            call check(info%nurbs_count(MIO_NURBS_PATCHES) == 1, 'nurbs patch count')
            call check(info%nurbs_count(MIO_NURBS_FIELDS) == 0, 'nurbs field count')
            call check(info%nurbs_int(MIO_NURBS_PATCHES, 1, 0) == 2_int64, 'nurbs dimension')
            call check(all(info%nurbs_degrees(1) == [2, 1]), 'nurbs degrees')
            call check(all(info%nurbs_knots(1, 2) == [0.0_real64, 0.0_real64, 1.0_real64, &
                                                      1.0_real64]), 'nurbs knots')
            xyz = info%nurbs_control_points(1)
            call check(all(shape(xyz) == [2, 6]), 'nurbs control net shape')
            call check(all(xyz(:, 2) == [1.0_real64, 1.0_real64]), 'nurbs control point')
            weights = info%nurbs_weights(1)
            call check(abs(weights(2) - sqrt(0.5_real64)) < 1e-15_real64, 'nurbs weight')
            ids = info%nurbs_ids(MIO_NURBS_TOPOLOGY, 0)
            call check(all(ids(:, 1) == [1_int64, 2_int64, 3_int64, 4_int64]), &
                       'nurbs 1-based patch vertices')
            ids = info%nurbs_ids(MIO_NURBS_CELL_MAP, 0)
            call check(all(shape(ids) == [1, 1]) .and. ids(1, 1) == 1_int64, 'nurbs cell patch')
            call nurbs_mesh%write_with_info(output_path, info, 'mfem', stat=ierr)
            call check(ierr == 0, 'nurbs write_with_info succeeds')
            call back%read_with_info(output_path, back_info, 'mfem', stat=ierr)
            call check(ierr == 0, 'nurbs reread succeeds')
            call check(all(back_info%nurbs_control_points(1) == xyz), 'nurbs round trip')
            call back%free()
            call back_info%free()
            ! ---- the isogeometric layer: refine, write back, evaluate
            block
                type(mio_mesh) :: fine
                type(mio_format_info) :: refined, refined_again
                type(mio_iga_evaluation) :: ev_a, ev_b
                real(real64) :: uv(2, 2)
                real(real64), allocatable :: pa(:, :), pb(:, :), da(:, :, :), nrm(:, :), d2(:, :, :, :)
                fine = info%iga_refine(subdivisions=[3], elevate=[1], refined=refined, &
                                       stat=ierr, errmsg=msg)
                call check(ierr == 0, 'iga_refine succeeds')
                if (ierr == 0) then
                    call check(refined%format() == 'mfem', 'iga_refine keeps the format')
                    call check(all(refined%nurbs_degrees(1) == [3, 2]), 'iga_refine raised degrees')
                    call fine%write_with_info(output_path, refined, 'mfem', stat=ierr)
                    call check(ierr == 0, 'refined model writes back')
                    uv = reshape([0.3_real64, 0.7_real64, 0.9_real64, 0.2_real64], [2, 2])
                    ev_a = info%iga_evaluate(1, uv, derivatives=1, stat=ierr)
                    ev_b = refined%iga_evaluate(1, uv, stat=ierr)
                    call check(ierr == 0, 'iga_evaluate succeeds')
                    pa = ev_a%points()
                    pb = ev_b%points()
                    call check(all(shape(pa) == [2, 2]), 'iga points shape')
                    call check(maxval(abs(pa - pb)) < 1.0e-13_real64, 'refinement keeps the geometry')
                    da = ev_a%derivatives()
                    call check(all(shape(da) == [2, 2, 2]), 'iga derivatives shape')
                    nrm = ev_a%normals(stat=ierr)
                    call check(ierr /= 0, 'a planar patch has no 3-D normals')
                    d2 = ev_a%second_derivatives(stat=ierr)
                    call check(ierr /= 0, 'derivatives = 1 carries no second derivatives')
                    call ev_a%free()
                    ev_a = info%iga_evaluate(1, uv, derivatives=2, stat=ierr)
                    call check(ierr == 0, 'iga_evaluate with derivatives = 2 succeeds')
                    d2 = ev_a%second_derivatives(stat=ierr)
                    call check(ierr == 0 .and. all(shape(d2) == [2, 2, 2, 2]), &
                               'iga second derivatives shape')
                    call check(maxval(abs(d2(:, 1, 2, :) - d2(:, 2, 1, :))) == 0.0_real64, &
                               'the second derivatives are symmetric')
                    call ev_a%free()
                    ev_a = info%iga_evaluate(1, uv, derivatives=1, stat=ierr)
                    call check(ev_a%num_fields() == 0, 'iga carries no fields here')
                    call ev_a%free()
                    call ev_b%free()
                end if
                call fine%free()
                call refined%free()
                fine = info%iga_refine(subdivisions=[3], elevate=[1], refined=refined_again, stat=ierr)
                call fine%free()
                fine = info%iga_sample(stat=ierr)
                call check(ierr == 0, 'iga_sample succeeds')
                call fine%free()
                ev_a = info%iga_evaluate(1, reshape([2.0_real64, 0.5_real64], [2, 1]), stat=ierr)
                call check(ierr /= 0, 'an out-of-range parameter fails')
                call ev_a%free()
                ! ---- closest point: the annulus is a surface in 2-D here
                block
                    real(real64) :: q(2, 2), prm(2, 2), dst(2)
                    real(real64), allocatable :: cls(:, :), prm_a(:, :), dst_a(:)
                    q = reshape([3.0_real64, 0.0_real64, 0.0_real64, 1.5_real64], [2, 2])
                    cls = info%iga_closest_point(1, q, params=prm_a, distances=dst_a, stat=ierr)
                    call check(ierr == 0, 'iga_closest_point succeeds')
                    call check(all(shape(cls) == [2, 2]) .and. all(shape(prm_a) == [2, 2]), &
                               'closest point shapes')
                    call check(abs(cls(1, 1) - 2.0_real64) < 1.0e-12_real64 .and. &
                               abs(dst_a(1) - 1.0_real64) < 1.0e-12_real64, 'closest point value')
                    cls = info%iga_closest_point(4, q, stat=ierr)
                    call check(ierr /= 0, 'a patch out of range is refused')
                end block
                ! ---- knot removal undoes the refinement's insertions: two knots per direction
                block
                    type(mio_format_info) :: reduced
                    real(real64), allocatable :: rk(:)
                    integer, allocatable :: rq(:), rm(:)
                    fine = refined_again%iga_remove_knots(direction=1, reduced=reduced, report_knots=rk, &
                                                         requested=rq, removed=rm, stat=ierr)
                    call check(ierr == 0, 'iga_remove_knots succeeds')
                    call check(size(rk) == 2 .and. all(rm == 1) .and. all(rq == 1), 'two knots removed once')
                    call check(abs(rk(1) - 1.0_real64/3.0_real64) < 1.0e-15_real64, 'the first knot is 1/3')
                    call fine%free()
                    call reduced%free()
                    fine = refined_again%iga_remove_knots(direction=1, knots=[0.5_real64], stat=ierr)
                    call check(ierr /= 0, 'an absent knot is refused')
                    call fine%free()
                    fine = refined_again%iga_remove_knots(direction=3, stat=ierr)
                    call check(ierr /= 0, 'a bad direction is refused')
                    call fine%free()
                end block
                ! ---- Bezier extraction: the annulus has unequal degrees; a bi-quadratic
                ! square is one Bezier cell of nine points
                fine = info%iga_bezier_extract(1, stat=ierr)
                call check(ierr /= 0, 'unequal degrees are refused by iga_bezier_extract')
                call fine%free()
                block
                    type(mio_format_info) :: sq_info
                    type(mio_mesh) :: sq_mesh
                    character(:), allocatable :: sq_path
                    sq_path = prefix//'_square.mesh'
                    open (newunit=unit, file=sq_path, status='replace')
                    write (unit, '(a)') 'MFEM NURBS mesh v1.0', 'dimension', '2', 'elements', '1', &
                        '5 3 0 1 2 3', 'boundary', '0', 'edges', '4', '0 0 1', '0 3 2', '1 0 3', &
                        '1 1 2', 'vertices', '4', 'knotvectors', '2', '2 3 0 0 0 1 1 1', &
                        '2 3 0 0 0 1 1 1', 'weights', '1', '1', '1', '1', '1', '1', '1', '1', '1', &
                        'FiniteElementSpace', 'FiniteElementCollection: NURBS2', 'VDim: 2', &
                        'Ordering: 1', '0 0', '1 0', '1 1', '0 1', '0.5 0', '0.5 1', '0 0.5', &
                        '1 0.5', '0.5 0.5'
                    close (unit)
                    call back%read_with_info(sq_path, sq_info, 'mfem', stat=ierr)
                    call check(ierr == 0, 'square read_with_info succeeds')
                    fine = sq_info%iga_bezier_extract(1, stat=ierr)
                    call check(ierr == 0, 'iga_bezier_extract succeeds')
                    call check(fine%num_points() == 9, 'one Bezier cell of nine points')
                    call fine%free()
                    fine = sq_info%iga_bezier_extract(2, stat=ierr)
                    call check(ierr /= 0, 'a patch out of range fails')
                    call fine%free()
                    call sq_mesh%free()
                    call sq_info%free()
                    call back%free()
                    open (newunit=unit, file=sq_path, status='old')
                    close (unit, status='delete')
                end block
                call refined_again%free()
            end block
            open (newunit=unit, file=output_path, status='old')
            close (unit, status='delete')
        end if
        call nurbs_mesh%free()
        call info%free()
        open (newunit=unit, file=input_path, status='old')
        close (unit, status='delete')
    end block

    ! ---- the B-rep side channel of a Kratos CAD JSON file -----------------
    block
        type(mio_mesh) :: cad_mesh, back
        type(mio_format_info) :: info, back_info
        integer :: unit
        integer(int64), allocatable :: ids(:)
        real(real64), allocatable :: xyz(:, :), knots(:)
        character(:), allocatable :: input_path, output_path

        input_path = prefix//'_brep.cad.json'
        output_path = prefix//'_brep_out.cad.json'
        open (newunit=unit, file=input_path, status='replace')
        write (unit, '(a)') '{"breps": [{"brep_id": 1, "faces": [{"brep_id": 2, "surface": {', &
            '"is_trimmed": true, "degrees": [1, 1], "knot_vectors": [[0, 1], [0, 1]],', &
            '"control_points": [[1, [0, 0, 0, 1]], [2, [2, 0, 0, 1]], [3, [0, 2, 0, 1]], [4, [2, 2, 0, 1]]]},', &
            '"boundary_loops": [{"loop_type": "outer", "trimming_curves": [', &
            '{"trim_index": 0, "curve_direction": true, "parameter_curve": {"degree": 1,', &
            '"knot_vector": [0, 0, 1, 1], "active_range": [0, 1],', &
            '"control_points": [[[0, 0, 0, 1]], [[1, 0, 0, 1]]]}}]}]}],', &
            '"edges": [{"brep_id": 3, "topology": [{"brep_id": 2, "trim_index": 0}]}]}]}'
        close (unit)
        call cad_mesh%read_with_info(input_path, info, 'cad_json', stat=ierr, errmsg=msg)
        call check(ierr == 0, 'brep read_with_info succeeds')
        if (ierr == 0) then
            call check(info%format() == 'cad_json', 'brep format name')
            call check(info%brep_count(MIO_BREP_FACES) == 1, 'brep face count')
            call check(info%brep_count(MIO_BREP_TRIMS) == 1, 'brep trim count')
            call check(info%brep_int(MIO_BREP_FACES, 1, 0) == 2_int64, 'brep face id')
            call check(info%brep_int(MIO_BREP_FACES, 1, 1) == 1_int64, 'brep 1-based patch')
            call check(info%brep_int(MIO_BREP_FACES, 1, 5) == 1_int64, 'brep reduced knots')
            call check(info%brep_int(MIO_BREP_TRIMS, 1, 1) == 1_int64, 'brep 1-based loop')
            call check(info%brep_int(MIO_BREP_PATCHES, 1, 0) == 1_int64, 'brep degree')
            knots = info%brep_values(MIO_BREP_PATCHES, 1, 2)
            call check(all(knots == [0.0_real64, 0.0_real64, 1.0_real64, 1.0_real64]), &
                       'brep full knots')
            xyz = info%brep_points(MIO_BREP_PATCHES, 1, 0)
            call check(all(shape(xyz) == [3, 4]) .and. xyz(1, 2) == 2.0_real64, 'brep net')
            xyz = info%brep_points(MIO_BREP_TRIMS, 1, 10)
            call check(all(shape(xyz) == [3, 2]), 'brep trim curve')
            ids = info%brep_ids(MIO_BREP_FACES, 1, 0)
            call check(all(ids == [1_int64, 2_int64, 3_int64, 4_int64]), 'brep control ids')
            ids = info%brep_ids(MIO_BREP_BREPS, 1, 1)
            call check(all(ids == [1_int64]), 'brep 1-based edge list')
            call check(info%brep_string(MIO_BREP_LOOPS, 1, 0) == 'outer', 'brep loop type')
            call check(info%brep_int(MIO_BREP_REFS, 1, 1) == 0_int64, 'brep ref trim index')
            call cad_mesh%write_with_info(output_path, info, 'cad_json', stat=ierr)
            call check(ierr == 0, 'brep write_with_info succeeds')
            call back%read_with_info(output_path, back_info, 'cad_json', stat=ierr)
            call check(ierr == 0, 'brep reread succeeds')
            call check(all(back_info%brep_points(MIO_BREP_PATCHES, 1, 0) == &
                           info%brep_points(MIO_BREP_PATCHES, 1, 0)), 'brep round trip')
            call back%free()
            call back_info%free()
            open (newunit=unit, file=output_path, status='old')
            close (unit, status='delete')
        end if
        call cad_mesh%free()
        call info%free()
        open (newunit=unit, file=input_path, status='old')
        close (unit, status='delete')
    end block

    ! ---- mesh generation from CAD: a trimmed triangle face ----------------
    block
        type(mio_mesh) :: cad_mesh, tris
        type(mio_format_info) :: info
        type(mio_mesh_cad_surface_report) :: report
        integer :: unit
        character(:), allocatable :: input_path, warnings

        input_path = prefix//'_mesh_cad.cad.json'
        open (newunit=unit, file=input_path, status='replace')
        write (unit, '(a)') '{"breps": [{"brep_id": 1, "faces": [{"brep_id": 2, "surface": {', &
            '"is_trimmed": true, "degrees": [1, 1], "knot_vectors": [[0, 2], [0, 2]],', &
            '"control_points": [[1, [0, 0, 0, 1]], [2, [2, 0, 0, 1]], [3, [0, 2, 0, 1]], [4, [2, 2, 0, 1]]]},', &
            '"boundary_loops": [{"loop_type": "outer", "trimming_curves": [', &
            '{"trim_index": 0, "curve_direction": true, "parameter_curve": {"degree": 1,', &
            '"knot_vector": [0, 0, 1, 1], "active_range": [0, 1],', &
            '"control_points": [[[0, 0, 0, 1]], [[1.5, 0, 0, 1]]]}},', &
            '{"trim_index": 1, "curve_direction": true, "parameter_curve": {"degree": 1,', &
            '"knot_vector": [0, 0, 1, 1], "active_range": [0, 1],', &
            '"control_points": [[[1.5, 0, 0, 1]], [[0, 1.5, 0, 1]]]}},', &
            '{"trim_index": 2, "curve_direction": true, "parameter_curve": {"degree": 1,', &
            '"knot_vector": [0, 0, 1, 1], "active_range": [0, 1],', &
            '"control_points": [[[0, 1.5, 0, 1]], [[0, 0, 0, 1]]]}}]}]}], "edges": []}]}'
        close (unit)
        call cad_mesh%read_with_info(input_path, info, 'cad_json', stat=ierr, errmsg=msg)
        call check(ierr == 0, 'mesh_cad read_with_info succeeds')
        if (ierr == 0) then
            tris = info%mesh_cad_surface(0.1_real64, report=report, warnings=warnings, &
                                         stat=ierr, errmsg=msg)
            call check(ierr == 0, 'mesh_cad_surface succeeds')
            if (ierr == 0) then
                call check(report%num_faces == 1 .and. report%num_failed == 0, &
                           'mesh_cad_surface meshes the face')
                call check(report%num_triangles > 100, 'mesh_cad_surface triangle count')
                call check(report%num_points == tris%num_points(), 'mesh_cad_surface points')
                call check(report%min_angle_deg > 10.0_real64, 'mesh_cad_surface min angle')
                call check(mio_mesh_cad_face_status(1) == MIO_MESH_CAD_OK, &
                           'mesh_cad_surface face status')
                call check(mio_mesh_cad_face_status(2) == -1, 'mesh_cad_surface out of range')
                call check(mio_mesh_cad_face_reason(1) == '', 'mesh_cad_surface no reason')
                call check(len(warnings) == 0, 'mesh_cad_surface no warnings')
                call tris%free()
            end if
            ! v17.18.0: the size field and pole rings are accepted.
            tris = info%mesh_cad_surface(0.1_real64, report=report, grading=1.3_real64, &
                                         curvature_deviation=0.01_real64, &
                                         cells_across_gaps=2.0_real64, pole_rings=2, &
                                         stat=ierr, errmsg=msg)
            call check(ierr == 0, 'mesh_cad_surface sized')
            if (ierr == 0) then
                call check(report%num_failed == 0, 'mesh_cad_surface sized meshes the face')
                call tris%free()
            end if
            ! v17.19.0: a size given to face 1 (1-based) refines it.
            tris = info%mesh_cad_surface(0.1_real64, report=report, &
                                         face_size_faces=[1_int64], face_sizes=[0.025_real64], &
                                         stat=ierr, errmsg=msg)
            call check(ierr == 0, 'mesh_cad_surface given sizes')
            if (ierr == 0) then
                call check(report%num_failed == 0 .and. report%num_triangles > 400, &
                           'mesh_cad_surface given sizes refine the face')
                call check(size(mio_mesh_cad_face_size_limits(1)) >= 0, &
                           'mesh_cad_surface size limits query')
                call tris%free()
            end if
            tris = info%mesh_cad_surface(0.1_real64, face_size_faces=[7_int64], &
                                         face_sizes=[0.025_real64], stat=ierr, errmsg=msg)
            call check(ierr /= 0, 'mesh_cad_surface refuses a face out of range')
            ! v17.20.0: the reparametrisation, model tolerances and virtual
            ! faces; a planar face is never flattened.
            tris = info%mesh_cad_surface(0.1_real64, report=report, &
                                         reparam_condition_number=4.0_real64, &
                                         model_tolerances=.true., virtual_faces=.true., &
                                         stat=ierr, errmsg=msg)
            call check(ierr == 0, 'mesh_cad_surface takes the v17.20.0 options')
            if (ierr == 0) then
                call check(mio_mesh_cad_num_reparametrised() == 0, &
                           'mesh_cad_surface flattens no planar face')
                call check(mio_mesh_cad_num_merged_faces() == 0 .and. &
                           mio_mesh_cad_num_tolerance_uses() == 0, &
                           'mesh_cad_surface finds no sliver nor declared gap')
                call tris%free()
            end if
            ! Roadmap 6.8: the triangle recombined quad-dominant; untangling
            ! needs curved elements (6.6.3).
            block
                integer(int64) :: nq, nl
                real(real64) :: qsj
            tris = info%mesh_cad_surface(0.1_real64, min_angle=25.0_real64, &
                                         quads=MIO_MESH_CAD_QUADS_DOMINANT, &
                                         quad_pairs=MIO_MESH_CAD_QUAD_PAIRS_GREEDY, stat=ierr, &
                                         errmsg=msg)
            call check(ierr == 0, 'mesh_cad_surface recombines quads')
            if (ierr == 0) then
                call mio_mesh_cad_get_quad_stats(nq, nl, qsj, ierr)
                call check(ierr == 0 .and. nq > 0 .and. qsj > 0.0_real64, &
                           'mesh_cad_surface reports its quads')
                call check(mio_mesh_cad_min_metric_angle() == 0.0_real64, &
                           'mesh_cad_surface reports no metric angle without a metric')
                call tris%free()
            end if
            end block
            tris = info%mesh_cad_surface(0.1_real64, untangle=.true., stat=ierr, errmsg=msg)
            call check(ierr /= 0, 'mesh_cad_surface refuses untangle at order 1')
            tris = info%mesh_cad_surface(0.1_real64, order=2, untangle=.true., stat=ierr, &
                                         errmsg=msg)
            call check(ierr == 0 .and. mio_mesh_cad_num_untangled() == 0, &
                       'mesh_cad_surface untangles nothing on a flat triangle')
            if (ierr == 0) call tris%free()
            ! Roadmap 6.10.1: the mesh projected back onto its triangle moves
            ! nothing; a read's own sampling names no face and is refused.
            block
                type(mio_mesh) :: projected
                type(mio_project_to_cad_report) :: prep
            tris = info%mesh_cad_surface(0.1_real64, stat=ierr, errmsg=msg)
            if (ierr == 0) then
                projected = mio_project_to_cad(tris, info, report=prep, stat=ierr, errmsg=msg)
                call check(ierr == 0 .and. prep%num_projected == tris%num_points() .and. &
                           prep%max_move < 1.0e-12_real64 .and. prep%num_outside_trim == 0, &
                           'project_to_cad leaves a mesh on its model')
                call check(size(mio_project_to_cad_outside_trim()) == 0, &
                           'project_to_cad lists no point outside the trims')
                call check(prep%num_on_curves >= 0 .and. &
                           prep%num_on_curves <= prep%num_on_edges, &
                           'project_to_cad counts the points on edge curves')
                ! Roadmap 6.9: layers grown from the triangle are wedges.
                block
                    type(mio_mesh) :: grown
                    type(mio_boundary_layer_report) :: brep
                    grown = mio_boundary_layer(tris, 0.01_real64, num_layers=2, report=brep, &
                                               stat=ierr, errmsg=msg)
                    call check(ierr == 0 .and. brep%num_wedges > 0 .and. &
                               brep%min_scaled_jacobian > 0.0_real64, &
                               'boundary_layer grows wedges')
                    call check(ierr == 0 .and. brep%num_fewer_layers == 0 .and. &
                               brep%num_front_crossings >= 0, &
                               'boundary_layer reports the collapse and front counters')
                    if (ierr == 0) call grown%free()
                    grown = mio_boundary_layer(tris, 0.01_real64, num_layers=2, report=brep, &
                                               collapse='layers', normal_smooth_iterations=2, &
                                               front_check=.false., stat=ierr, errmsg=msg)
                    call check(ierr == 0 .and. brep%num_wedges > 0 .and. &
                               brep%num_front_crossings == 0, &
                               'boundary_layer takes collapse, normal smoothing and front_check')
                    if (ierr == 0) call grown%free()
                    grown = mio_boundary_layer(tris, 0.01_real64, collapse='rows', stat=ierr, &
                                               errmsg=msg)
                    call check(ierr /= 0, 'boundary_layer refuses an unknown collapse')
                    grown = mio_boundary_layer(tris, 0.01_real64, normal_smooth_iterations=5000, &
                                               stat=ierr, errmsg=msg)
                    call check(ierr /= 0 .and. index(msg, 'normal_smooth_iterations') > 0, &
                               'boundary_layer refuses normal_smooth_iterations by name')
                end block
                if (ierr == 0) call projected%free()
                call tris%free()
            end if
            end block
            ! v17.20.0: corner lopping at 20 degrees lops the two 45-degree
            ! corners and states the straight-segment bound.
            block
                integer(int64) :: lf, lp, lnf
                real(real64) :: la, ll, lr, lt, lb, lm
                logical :: lw, lg
            tris = info%mesh_cad_surface(0.1_real64, min_angle=20.0_real64, lop_corners=.true., &
                                         stat=ierr, errmsg=msg)
            call check(ierr == 0, 'mesh_cad_surface lops corners')
            if (ierr == 0) then
                call check(mio_mesh_cad_num_lopped_corners() == 2, &
                           'mesh_cad_surface lops the two acute corners')
                call mio_mesh_cad_get_lopped_corner(1, lf, lp, la, ll, lr, lt, lb, lnf, lm, &
                                                    lw, lg, ierr)
                call check(ierr == 0 .and. lf == 1 .and. lp >= 1 .and. &
                           abs(la - 45.0_real64) < 1.0e-9_real64 .and. lr > 0.0_real64 .and. &
                           lb > 20.7_real64 .and. lb < 20.71_real64 .and. lw .and. lg, &
                           'mesh_cad_surface reports a lopped corner')
                call check(len(mio_mesh_cad_lopped_corner_reason(1)) == 0, &
                           'mesh_cad_surface guarantees the lopped bound')
                call tris%free()
            end if
            end block
            tris = info%mesh_cad_surface(0.1_real64, reparam_condition_number=0.5_real64, &
                                         stat=ierr, errmsg=msg)
            call check(ierr /= 0, 'mesh_cad_surface refuses a threshold under 1')
            ! v17.15.0: refined to 25 degrees and smoothed; the two 45-degree
            ! corners are reported.
            tris = info%mesh_cad_surface(0.1_real64, report=report, min_angle=25.0_real64, &
                                         smooth_iterations=2, &
                                         smooth_method=MIO_MESH_CAD_SMOOTH_ODT, &
                                         stat=ierr, errmsg=msg)
            call check(ierr == 0, 'mesh_cad_surface refines')
            if (ierr == 0) then
                call check(report%min_angle_deg >= 25.0_real64 - 1.0e-9_real64, &
                           'mesh_cad_surface meets min_angle')
                call check(abs(report%min_input_angle_deg - 45.0_real64) < 1.0e-9_real64, &
                           'mesh_cad_surface reports the sharpest corner')
                call check(sum(mio_mesh_cad_angle_histogram()) == 3*report%num_triangles, &
                           'mesh_cad_surface angle histogram')
                call check(mio_mesh_cad_num_corners() == 2, 'mesh_cad_surface two corners')
                block
                    type(mio_mesh_cad_corner) :: corner
                    corner = mio_mesh_cad_get_corner(1, stat=ierr)
                    call check(ierr == 0 .and. corner%face == 1 .and. corner%pole == 0 .and. &
                               abs(corner%angle_deg - 45.0_real64) < 1.0e-9_real64, &
                               'mesh_cad_surface first corner')
                    corner = mio_mesh_cad_get_corner(3, stat=ierr)
                    call check(ierr /= 0, 'mesh_cad_surface corner out of range')
                end block
                call tris%free()
            end if
            ! v17.16.0: curved quadratic triangles, their nodes on the geometry.
            block
                integer(int64) :: linear_points
                tris = info%mesh_cad_surface(0.1_real64, report=report, stat=ierr)
                linear_points = report%num_points
                if (ierr == 0) call tris%free()
                tris = info%mesh_cad_surface(0.1_real64, report=report, order=2, &
                                             stat=ierr, errmsg=msg)
                call check(ierr == 0, 'mesh_cad_surface order 2')
                if (ierr == 0) then
                    call check(report%num_points > linear_points, &
                               'mesh_cad_surface order 2 adds nodes')
                    call check(report%num_curved_straightened == 0, &
                               'mesh_cad_surface order 2 all valid')
                    call tris%free()
                end if
                tris = info%mesh_cad_surface(0.1_real64, order=4, stat=ierr)
                call check(ierr /= 0, 'mesh_cad_surface order 4 refused')
            end block
            tris = info%mesh_cad_surface(0.0_real64, stat=ierr)
            call check(ierr /= 0, 'mesh_cad_surface refuses a zero size')
        end if
        call cad_mesh%free()
        call info%free()
        open (newunit=unit, file=input_path, status='old')
        close (unit, status='delete')
    end block

    points = reshape([0.0_real64, 0.0_real64, 0.0_real64, &
                      1.1_real64, 0.2_real64, 0.3_real64, &
                      0.4_real64, 1.2_real64, 0.5_real64, &
                      0.6_real64, 0.7_real64, 1.3_real64, &
                      1.4_real64, 1.5_real64, 1.6_real64], [3, 5])
    conn = reshape([1_int64, 2_int64, 3_int64, 4_int64, &
                    2_int64, 3_int64, 4_int64, 5_int64], [4, 2])
    do i = 1, 3
        do j = 1, 5
            vec(i, j) = 10.0_real64*j + i
        end do
    end do

    call m%set_points(points)

    block
        type(mio_gltf_options) :: opts
        opts%up_axis = 3
        opts%scale = 0.001_real64
        call m%write_gltf(prefix//'_options.glb', options=opts, stat=ierr)
        call check(ierr == 0, 'glTF parameterized point cloud')
        opts%scale = -1
        call m%write_gltf(prefix//'_bad_options.glb', options=opts, stat=ierr)
        call check(ierr /= 0, 'glTF rejects invalid scale')
        opts%scale = 1
        opts%compression = 'draco'
        call m%write_gltf(prefix//'_bad_options.glb', options=opts, stat=ierr)
        call check(ierr /= 0, 'glTF rejects an unknown compression')
    end block
    call m%add_cell_block('tetra', conn)
    call m%add_point_data('temperature', [1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, &
                                          5.0_real64])
    call m%add_point_data('velocity', vec)
    call m%add_cell_data('quality', [0.5_real64, 0.75_real64])

    call check(m%num_points() == 5_int64, 'num_points before write')
    call check(m%point_dim() == 3_int64, 'point_dim before write')
    call check(m%num_cell_blocks() == 1_int64, 'num_cell_blocks before write')

    ! ---- mesh operations ------------------------------------------------
    s = m%extract_surface()
    call check(s%num_cell_blocks() >= 1_int64, 'extract_surface produces cells')
    call check(s%cell_block_type(1) == 'triangle', 'extract_surface gives triangles')
    call s%free()

    q = m%attach_quality()
    call check(q%num_cell_data() >= 1_int64, 'attach_quality adds cell_data')
    call q%free()

    ! ---- interfaces, contact projection and splitting --------------------
    block
        type(mio_mesh) :: interface_mesh, split_mesh
        type(mio_find_interface_result) :: found
        type(mio_contact_pairs_result) :: contacts
        real(real64) :: interface_points(3, 5)
        integer(int64) :: interface_cells(4, 2), duplicated, cohesive

        interface_points = reshape([0.0_real64, 0.0_real64, 0.0_real64, &
                                    1.0_real64, 0.0_real64, 0.0_real64, &
                                    0.0_real64, 1.0_real64, 0.0_real64, &
                                    0.0_real64, 0.0_real64, 1.0_real64, &
                                    0.0_real64, 0.0_real64, -1.0_real64], [3, 5])
        interface_cells = reshape([1_int64, 2_int64, 3_int64, 4_int64, &
                                   1_int64, 3_int64, 2_int64, 5_int64], [4, 2])
        call interface_mesh%set_points(interface_points)
        call interface_mesh%add_cell_block('tetra', interface_cells)
        call interface_mesh%add_region('upper', MIO_REGION_CELL, [1_int64], dim=3)
        call interface_mesh%add_region('lower', MIO_REGION_CELL, [2_int64], dim=3)
        call interface_mesh%add_region('slave', MIO_REGION_POINT, [1_int64])
        ! Side entries are (1-based global cell, zero-based local facet).
        call interface_mesh%add_region('cut', MIO_REGION_SIDE, [1_int64, 3_int64])

        found = interface_mesh%find_interface('upper', 'lower', stat=ierr, errmsg=msg)
        call check(ierr == 0, 'find_interface succeeds')
        call check(found%num_pairs == 1_int64, 'find_interface reports one pair')
        call check(size(found%side_a, 1) == 2 .and. size(found%side_a, 2) == 1, &
                   'find_interface Side entries have shape (2, n)')
        call check(all(found%side_a(:, 1) == [0_int64, 3_int64]), &
                   'find_interface Side entries remain 0-based')
        call check(found%mesh%cell_block_type(1) == 'triangle', &
                   'find_interface returns the master facet mesh')
        call found%mesh%free()

        contacts = interface_mesh%contact_pairs('slave', 'lower', tolerance=10.0_real64, &
                                                 stat=ierr, errmsg=msg)
        call check(ierr == 0, 'contact_pairs succeeds')
        call check(size(contacts%slave_point) == 1, 'contact_pairs projects one point')
        call check(contacts%slave_point(1) == 0_int64, 'contact point id remains 0-based')
        call check(contacts%master_cell(1) == 1_int64, 'contact master cell id is 0-based')
        call check(size(contacts%local_coordinates, 1) == 3 .and. &
                   size(contacts%local_coordinates, 2) == 1, &
                   'contact coordinates have shape (3, n)')

        split_mesh = interface_mesh%split_interface('cut', add_cohesive=.true., &
            num_duplicated_points=duplicated, num_cohesive_cells=cohesive, stat=ierr, errmsg=msg)
        call check(ierr == 0, 'split_interface succeeds')
        call check(duplicated == 3_int64, 'split_interface reports three duplicated points')
        call check(cohesive == 1_int64, 'split_interface reports one cohesive cell')
        call split_mesh%free()
        call interface_mesh%free()
    end block

    call m%quality_counts(num_cells=qcells, num_inverted=qinv, num_degenerate=qdeg)
    call check(qcells == 2_int64, 'quality_counts reports two cells')

    ! ---- reorder + bandwidth -------------------------------------------
    bw = m%compute_bandwidth()
    call check(bw >= 0_int64, 'compute_bandwidth is non-negative')
    ro = m%reorder('rcm', node_perm=node_perm)
    call check(ro%num_points() == 5_int64, 'reorder preserves point count')
    call check(ro%num_cell_blocks() == 1_int64, 'reorder preserves cell blocks')
    call check(allocated(node_perm), 'reorder returns a node permutation')
    call check(size(node_perm) == 5, 'node permutation has one entry per node')
    ! 1-based bijection over [1, 5]
    perm_ok = .true.
    do i = 1, 5
        if (count(node_perm == int(i, int64)) /= 1) perm_ok = .false.
    end do
    call check(perm_ok, 'node permutation is a 1-based bijection')
    call ro%free()

    ! ---- write, read back, verify everything ---------------------------
    call m%write(vtu_path)
    call r%read(vtu_path)

    call check(r%num_points() == 5_int64, 'num_points after round-trip')
    call check(r%point_dim() == 3_int64, 'point_dim after round-trip')
    call check(r%num_cell_blocks() == 1_int64, 'num_cell_blocks after round-trip')
    call check(r%cell_block_type(1) == 'tetra', 'cell block type after round-trip')
    call check(r%cell_block_num_cells(1) == 2_int64, 'cell block num_cells')
    call check(r%cell_block_nodes_per_cell(1) == 4_int64, 'cell block nodes_per_cell')
    call check(.not. r%cell_block_is_ragged(1), 'cell block is not ragged')

    ! ---- diff / equals -------------------------------------------------
    eq = m%equals(r, atol=1.0e-8_real64)
    call check(eq, 'equals: round-trip mesh equals the original within tolerance')
    verdict = m%diff(r, atol=1.0e-8_real64)
    call check(verdict <= 1, 'diff: round-trip verdict is identical or within tolerance')

    call r%get_points(rpoints)
    call check(size(rpoints, 1) == 3 .and. size(rpoints, 2) == 5, 'points shape (dim, n)')
    call check(maxval(abs(rpoints - points)) < 1.0e-12_real64, 'point coordinates round-trip')

    call r%points_ptr(pview)
    call check(associated(pview), 'points_ptr is associated')
    call check(maxval(abs(pview - points)) < 1.0e-12_real64, 'points_ptr zero-copy view')

    call r%get_cell_block(1, rconn)
    call check(size(rconn, 1) == 4 .and. size(rconn, 2) == 2, 'connectivity shape (npc, ncells)')
    call check(all(rconn == conn), '1-based connectivity round-trip')

    call check(r%num_point_data() == 2_int64, 'num_point_data after round-trip')
    name = r%point_data_name(1)  ! sorted: "temperature" < "velocity"
    call check(name == 'temperature', 'first sorted point_data name')
    call r%get_point_data('temperature', rdata)
    call check(size(rdata) == 5, 'scalar point_data size')
    call check(maxval(abs(rdata - [1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, &
                                   5.0_real64])) < 1.0e-12_real64, 'scalar point_data values')
    call r%get_point_data('velocity', rvec)
    call check(size(rvec, 1) == 3 .and. size(rvec, 2) == 5, 'vector point_data shape (comp, n)')
    call check(maxval(abs(rvec - vec)) < 1.0e-12_real64, 'vector point_data values')

    call check(r%num_cell_data() == 1_int64, 'num_cell_data after round-trip')
    call check(r%cell_data_num_blocks('quality') == 1_int64, 'cell_data num_blocks')
    call r%get_cell_data('quality', 1, rdata)
    call check(maxval(abs(rdata - [0.5_real64, 0.75_real64])) < 1.0e-12_real64, &
               'cell_data values')

    ! ---- convert + read the result -------------------------------------
    call mio_convert(vtu_path, vtk_path)
    call c%read(vtk_path)
    call check(c%num_points() == 5_int64, 'num_points after convert to vtk')
    call check(c%num_cell_blocks() == 1_int64, 'num_cell_blocks after convert to vtk')

    ! ---- second-format round-trip (gmsh) exercises another writer/reader ----
    ! VTU is XML/binary; gmsh is a wholly different text writer/reader, so this
    ! shakes out format-specific bugs the single VTU path can't.
    block
        type(mio_mesh) :: g
        real(real64), allocatable :: gpoints(:, :)
        integer(int64), allocatable :: gconn(:, :)
        character(:), allocatable :: gmsh_path

        gmsh_path = prefix//'_mesh.msh'
        call m%write(gmsh_path)
        call g%read(gmsh_path)
        call check(g%num_points() == 5_int64, 'gmsh: num_points round-trip')
        call check(g%num_cell_blocks() == 1_int64, 'gmsh: num_cell_blocks round-trip')
        call check(g%cell_block_type(1) == 'tetra', 'gmsh: cell block type round-trip')
        call g%get_points(gpoints)
        call check(maxval(abs(gpoints - points)) < 1.0e-12_real64, &
                   'gmsh: point coordinates round-trip')
        call g%get_cell_block(1, gconn)
        call check(all(gconn == conn), 'gmsh: 1-based connectivity round-trip')
        call g%free()
    end block

    ! ---- error paths ----------------------------------------------------
    ierr = 0
    call r%read(prefix//'_does_not_exist.vtu', stat=ierr, errmsg=msg)
    call check(ierr /= 0, 'reading a nonexistent file sets stat')
    call check(len(msg) > 0, 'reading a nonexistent file sets errmsg')
    call check(len(mio_error_message()) > 0, 'mio_error_message() is populated')
    call check(r%num_points() == 5_int64, 'failed read leaves the previous mesh intact')

    call m%write(prefix//'_mesh.nonsense_extension', stat=ierr, errmsg=msg)
    call check(ierr /= 0, 'unknown extension sets stat')

    ! An explicit but unknown format name is rejected via stat/errmsg too.
    ierr = 0
    msg = ''
    call m%write(vtu_path, format='not-a-real-format', stat=ierr, errmsg=msg)
    call check(ierr /= 0, 'unknown explicit format sets stat')
    call check(len(msg) > 0, 'unknown explicit format sets errmsg')

    ! ---- data operations -----------------------------------------------
    block
        type(mio_exodus_series) :: exodus
        call exodus%create(prefix//'_series.e', stat=ierr, errmsg=msg)
        if (mio_format_writable('exodus')) then
            call check(ierr == 0, 'Exodus series create')
            call exodus%write_points_cells(m, stat=ierr)
            call check(ierr == 0, 'Exodus series fixed grid')
            call exodus%write_data(0.25_real64, m, stat=ierr)
            call check(ierr == 0, 'Exodus series first step')
            call exodus%write_data(1.25_real64, m, stat=ierr)
            call check(ierr == 0, 'Exodus series second step')
            call check(exodus%num_steps() == 2_int64, 'Exodus series step count')
            call exodus%flush(stat=ierr)
            call check(ierr == 0, 'Exodus series flush')
            call exodus%finalize(stat=ierr)
            call check(ierr == 0 .and. exodus%finalized(), 'Exodus series finalize')
            call exodus%finalize(stat=ierr)
            call check(ierr == 0, 'Exodus series finalize idempotent')
        else
            call check(ierr /= 0, 'Exodus series missing dependency errors')
            call check(index(msg, 'MESHIOPLUSPLUS_WITH_NETCDF') > 0, 'Exodus series dependency name')
        end if
        call exodus%free()
        call exodus%free()
        call check(.not. exodus%is_valid(), 'Exodus series released')
    end block
    if (mio_format_writable('med')) then
        block
            type(mio_mesh) :: named
            character(:), allocatable :: names(:)
            call mio_med_write_multi(prefix//'_multi.med', [m, m], ['z_mesh', 'a_mesh'], stat=ierr)
            call check(ierr == 0, 'MED multi-mesh write')
            call mio_med_mesh_names(prefix//'_multi.med', names, stat=ierr)
            call check(ierr == 0, 'MED enumerate names')
            if (ierr == 0) then
                call check(size(names) == 2, 'MED mesh count')
                call check(names(1) == 'z_mesh' .and. names(2) == 'a_mesh', 'MED link order')
            end if
            call mio_med_read_named(prefix//'_multi.med', 'a_mesh', named, stat=ierr)
            call check(ierr == 0, 'MED named read')
            if (ierr == 0) call check(named%num_points() == m%num_points(), 'MED named geometry')
            call mio_med_read_named(prefix//'_multi.med', 'missing', named, stat=ierr)
            call check(ierr /= 0, 'MED missing name error')
            call check(named%is_valid(), 'MED failed named read preserves previous mesh')
            call named%free()
        end block
    end if

    block
        type(mio_mesh) :: source, labels, restored
        source = m%data_keep(MIO_DATA_POINT, ['temperature'], stat=ierr)
        call source%add_region('a', MIO_REGION_POINT, [1_int64, 2_int64])
        call source%add_region('b', MIO_REGION_POINT, [2_int64, 3_int64])
        labels = source%sets_to_data(MIO_DATA_POINT, order=['b', 'a'], stat=ierr)
        call check(ierr == 0, 'sets_to_data succeeds with explicit order')
        call check(size(labels%regions()) == size(source%regions()) - 2, 'sets_to_data removes point sets')
        restored = labels%data_to_sets(MIO_DATA_POINT, 'b-a', stat=ierr)
        call check(ierr == 0, 'data_to_sets succeeds')
        call check(restored%num_points() == source%num_points(), 'sets/data preserves geometry')
        call restored%free()
        call labels%free()
        call source%free()
    end block
    ! These act on the data arrays only; the geometry must come through
    ! untouched. `m` carries point_data temperature/velocity and cell_data
    ! quality.
    block
        type(mio_mesh) :: d
        type(mio_data_array_info), allocatable :: arrays(:)
        character(len=STRBUF_LEN), allocatable :: dkeys(:)
        integer :: k
        logical :: saw

        ! drop / keep / rename
        d = m%data_drop(MIO_DATA_POINT, ['temperature'], stat=ierr)
        call check(ierr == 0, 'data_drop succeeds')
        call check(d%num_points() == 5_int64, 'data_drop leaves geometry intact')
        call check(d%num_point_data() == 1_int64, 'data_drop removed one array')
        call d%free()

        d = m%data_keep(MIO_DATA_POINT, ['velocity   '], stat=ierr)
        call check(ierr == 0, 'data_keep succeeds')
        call check(d%num_point_data() == 1_int64, 'data_keep retained one array')
        call d%free()

        d = m%data_rename(MIO_DATA_POINT, 'temperature', 'T', stat=ierr)
        call check(ierr == 0, 'data_rename succeeds')
        call check(d%num_point_data() == 2_int64, 'data_rename preserves the count')
        call d%free()

        ! An unknown key fails through stat rather than aborting.
        ierr = 0
        d = m%data_drop(MIO_DATA_POINT, ['nope'], stat=ierr, errmsg=msg)
        call check(ierr /= 0, 'data_drop on an unknown key sets stat')
        call check(len(msg) > 0, 'data_drop on an unknown key sets errmsg')

        ! averaging
        d = m%data_point_to_cell(stat=ierr)
        call check(ierr == 0, 'data_point_to_cell succeeds')
        call check(d%num_points() == 5_int64, 'data_point_to_cell keeps geometry')
        call d%free()

        d = m%data_cell_to_point(['quality'], weight=MIO_WEIGHT_MEASURE, stat=ierr)
        call check(ierr == 0, 'data_cell_to_point (measure-weighted) succeeds')
        call check(d%num_point_data() == 3_int64, 'data_cell_to_point added an array')
        call d%free()

        ! calc
        d = m%data_calc('norm(velocity)', 'speed', stat=ierr)
        call check(ierr == 0, 'data_calc succeeds')
        call check(d%num_point_data() == 3_int64, 'data_calc added an array')
        call d%free()

        ierr = 0
        d = m%data_calc('foo(temperature)', 'bad', stat=ierr, errmsg=msg)
        call check(ierr /= 0, 'data_calc rejects an unknown function')
        call check(len(msg) > 0, 'data_calc failure sets errmsg')

        ! conditioning
        d = m%data_condition(MIO_DATA_POINT, ['temperature'], mode=MIO_COND_NORMALIZE, &
                             stat=ierr)
        call check(ierr == 0, 'data_condition normalize succeeds')
        call check(d%num_points() == 5_int64, 'data_condition keeps geometry')
        call d%free()

        ! read-only summary
        arrays = m%data_info(keys=dkeys, stat=ierr)
        call check(ierr == 0, 'data_info succeeds')
        call check(size(arrays) == 3, 'data_info reports every array')
        saw = .false.
        do k = 1, size(arrays)
            if (trim(dkeys(k)) == 'temperature') then
                saw = .true.
                call check(arrays(k)%location == MIO_DATA_POINT, 'temperature is point_data')
                call check(arrays(k)%num_entries == 5_int64, 'temperature has 5 entries')
                call check(arrays(k)%num_components == 1_int64, 'temperature is scalar')
                call check(arrays(k)%num_finite == 5_int64, 'temperature is all finite')
                call check(abs(arrays(k)%min - 1.0_real64) < 1.0e-12_real64, &
                           'temperature min is 1')
                call check(abs(arrays(k)%max - 5.0_real64) < 1.0e-12_real64, &
                           'temperature max is 5')
                call check(abs(arrays(k)%mean - 3.0_real64) < 1.0e-12_real64, &
                           'temperature mean is 3')
            end if
        end do
        call check(saw, 'data_info named the temperature array')
    end block

    ! tensor invariants (adds 'stress' to m; later counts below use m%num_point_data() only via '>')
    block
        type(mio_mesh) :: d
        real(real64), allocatable :: mises(:), hydro(:)
        do j = 1, 5
            sarr(:, j) = [1.0_real64, 2.0_real64, 3.0_real64, 0.5_real64, 0.6_real64, 0.7_real64]
        end do
        call m%add_point_data('stress', sarr)

        d = m%tensor_invariants(MIO_DATA_POINT, ['stress'], &
                                outputs=ior(MIO_TINV_MISES, MIO_TINV_HYDROSTATIC), stat=ierr)
        call check(ierr == 0, 'tensor_invariants succeeds')
        call d%get_point_data('stress_mises', mises)
        call check(abs(mises(1) - sqrt(0.5_real64*((1.0_real64 - 2.0_real64)**2 + &
                                                    (2.0_real64 - 3.0_real64)**2 + &
                                                    (3.0_real64 - 1.0_real64)**2 + &
                                                    6.0_real64*(0.5_real64**2 + 0.6_real64**2 + &
                                                                0.7_real64**2)))) < 1.0e-10_real64, &
                   'tensor_invariants mises matches the closed form')
        call d%get_point_data('stress_hydrostatic', hydro)
        call check(abs(hydro(1) - 2.0_real64) < 1.0e-12_real64, &
                   'tensor_invariants hydrostatic is the mean diagonal')
        call d%free()

        ierr = 0
        d = m%tensor_invariants(MIO_DATA_FIELD, stat=ierr, errmsg=msg)
        call check(ierr /= 0, 'tensor_invariants rejects field_data')
        call check(len(msg) > 0, 'tensor_invariants failure sets errmsg')
    end block

    ! field integration -- gradient's counterpart (total/mean over cells)
    block
        type(mio_field_integral_info), allocatable :: fi(:)
        character(len=STRBUF_LEN), allocatable :: fikeys(:)
        real(real64), allocatable :: fitotals(:), fimeans(:), fidm(:)
        integer(int64), allocatable :: finan(:)

        fi = m%data_integrate(arrays=['quality'], keys=fikeys, totals=fitotals, means=fimeans, &
                              domain_measures=fidm, num_nans=finan, stat=ierr)
        call check(ierr == 0, 'data_integrate succeeds')
        call check(size(fi) == 1, 'data_integrate reports one array')
        call check(trim(fikeys(1)) == 'quality', 'data_integrate names the array')
        call check(fi(1)%num_components == 1_int64, 'quality is scalar')
        call check(fi(1)%num_cells == 2_int64, 'both tets have a computable measure')
        call check(fi(1)%num_skipped == 0_int64, 'no cells skipped')
        call check(fidm(1) > 0.0_real64, 'domain measure is positive')
        call check(abs(fimeans(1) - fitotals(1) / fidm(1)) < 1.0e-9_real64, &
                   'mean is total / domain_measure')
        call check(finan(1) == 0_int64, 'no NaN values')

        ! No array filter means every cell_data array (there is exactly one).
        fi = m%data_integrate(keys=fikeys, stat=ierr)
        call check(ierr == 0, 'data_integrate with no array filter succeeds')
        call check(size(fi) == 1, 'no filter still reports the one cell_data array')

        ! A point_data-only name fails, naming the fix.
        ierr = 0
        fi = m%data_integrate(arrays=['temperature'], stat=ierr, errmsg=msg)
        call check(ierr /= 0, 'data_integrate rejects a point_data array')
        call check(len(msg) > 0, 'data_integrate failure sets errmsg')
    end block

    ! -- selective reads and read_metadata ---------------------------------
    block
        type(mio_mesh) :: sel
        type(mio_metadata) :: meta
        integer :: st

        call m%write(prefix//'_selective.vtu', stat=st)
        call check(st == 0, 'write for selective read')

        ! points_only keeps geometry, drops every data array.
        call sel%read(prefix//'_selective.vtu', points_only=.true., stat=st)
        call check(st == 0, 'selective read succeeded')
        call check(sel%num_points() > 0, 'points_only kept the points')
        call sel%free()

        ! A zero-sized `arrays` means "no arrays", not "every array".
        block
            character(len=16) :: wanted(0)
            call sel%read(prefix//'_selective.vtu', arrays=wanted, stat=st)
            call check(st == 0, 'empty-arrays read succeeded')
            call sel%free()
        end block

        meta = mio_read_metadata(prefix//'_selective.vtu', stat=st)
        call check(st == 0, 'read_metadata succeeded')
        call check(meta%num_points > 0, 'metadata reports points')
        call check(allocated(meta%cell_blocks), 'metadata reports cell blocks')
        call check(size(meta%cell_blocks) > 0, 'metadata has >= 1 cell block')
        call check(meta%num_cells > 0, 'metadata reports cells')
        ! vtu has a native metadata path, so this was genuinely cheap.
        call check(.not. meta%fell_back_to_full_read, 'vtu metadata is not a fallback')
    end block

    ! -- the piece switch on a VTKHDF file ---------------------------------
    ! A plain file has exactly one piece: piece=0 and piece=-1 are that piece,
    ! piece=1 is out of range and fails, and omitting it is the merged mesh.
    ! The formats registry has vtkhdf only on an HDF5 build, so a build without
    ! it skips this block rather than failing.
    block
        type(mio_mesh) :: sel
        integer :: st, st_write

        call m%write(prefix//'_piece.vtkhdf', stat=st_write)
        if (st_write == 0) then
            call sel%read(prefix//'_piece.vtkhdf', stat=st)
            call check(st == 0 .and. sel%num_points() == 5, 'vtkhdf merged read')
            call sel%free()
            call sel%read(prefix//'_piece.vtkhdf', piece=0, stat=st)
            call check(st == 0 .and. sel%num_points() == 5, 'vtkhdf piece=0')
            call sel%free()
            call sel%read(prefix//'_piece.vtkhdf', piece=-1, stat=st)
            call check(st == 0 .and. sel%num_points() == 5, 'vtkhdf piece=-1')
            call sel%free()
            call sel%read(prefix//'_piece.vtkhdf', piece=1, stat=st)
            call check(st /= 0, 'vtkhdf piece out of range fails')
        end if
    end block

    ! -- the ghost switch on a .pvtu (v15.0.0) ----------------------------------
    ! A cell whose vtkGhostType is nonzero is a halo cell. Reading keeps it by
    ! default and drop_ghosts removes it; every other reader ignores the switch.
    block
        type(mio_mesh) :: gm, sel
        integer :: st, st_write
        integer(int64) :: n_keep, n_drop, b

        call gm%set_points(points)
        call gm%add_cell_block('tetra', conn)
        call gm%add_cell_data('vtkGhostType', [0.0_real64, 1.0_real64])
        call gm%write(prefix//'_ghost.pvtu', stat=st_write)
        if (st_write == 0) then
            n_keep = 0
            call sel%read(prefix//'_ghost.pvtu', stat=st)
            call check(st == 0, 'pvtu read')
            do b = 1, sel%num_cell_blocks()
                n_keep = n_keep + sel%cell_block_num_cells(int(b))
            end do
            call sel%free()
            n_drop = 0
            call sel%read(prefix//'_ghost.pvtu', drop_ghosts=.true., stat=st)
            call check(st == 0, 'pvtu read with drop_ghosts')
            do b = 1, sel%num_cell_blocks()
                n_drop = n_drop + sel%cell_block_num_cells(int(b))
            end do
            call check(n_keep == 2_int64, 'pvtu keeps ghost cells by default')
            call check(n_drop == 1_int64, 'drop_ghosts removes the ghost cell')
            call sel%free()
            ! a reader with no halo concept ignores it
            call sel%read(prefix//'_piece.vtkhdf', drop_ghosts=.true., stat=st)
            if (st == 0) call check(sel%num_points() == 5_int64, 'other readers ignore drop_ghosts')
        end if
    end block

    ! -- convert_cells: elevate then linearize returns the original topology --
    block
        type(mio_mesh) :: up, down
        integer(int64), allocatable :: pmap(:)
        integer :: st

        up = m%convert_cells('elevate', stat=st)
        call check(st == 0, 'convert_cells elevate succeeded')
        call check(up%num_points() > m%num_points(), 'elevate added mid-edge nodes')

        down = up%convert_cells('linearize', point_map=pmap, stat=st)
        call check(st == 0, 'convert_cells linearize succeeded')
        call check(down%num_points() == m%num_points(), 'linearize pruned the mid nodes')
        call check(allocated(pmap), 'convert_cells returned a point map')
        call check(size(pmap) == up%num_points(), 'point map covers the input points')

        call up%free()
        call down%free()

        ! An unknown mode fails through stat, never by aborting.
        up = m%convert_cells('nope', stat=st)
        call check(st /= 0, 'convert_cells rejects an unknown mode')
    end block

    ! -- subdivide: one polyhedral child per face, no per-type table needed --
    block
        type(mio_mesh) :: sub
        integer :: st

        sub = m%subdivide(record_parent_ids=.true., stat=st)
        call check(st == 0, 'subdivide succeeded')
        call check(sub%num_cell_blocks() == 1, 'subdivide kept one block')
        call check(sub%cell_block_type(1) == 'polyhedron', 'subdivide produced polyhedron cells')
        call check(sub%cell_block_is_polyhedron(1), 'subdivide block is 2-level ragged')
        ! Two tetra parents, 4 faces each -> 8 children.
        call check(sub%cell_block_num_cells(1) == 8_int64, 'subdivide made 4 children per tetra')
        call check(sub%num_points() == m%num_points() + 2_int64, &
                   'subdivide added one interior point per parent cell')

        call sub%free()
    end block

    ! -- agglomerate: merge face-adjacent cells into one polyhedron --------
    block
        type(mio_mesh) :: agg
        integer :: st
        integer(int64) :: merged, rejected

        ! The two tetra share a face (nodes 2,3,4 1-based), so target=2
        ! merges them into one polyhedron.
        agg = m%agglomerate(target_group_size=2_int64, stat=st)
        call check(st == 0, 'agglomerate succeeded')
        call check(agg%num_cell_blocks() == 1, 'agglomerate kept one block')
        call check(agg%cell_block_type(1) == 'polyhedron', 'agglomerate produced polyhedron cells')
        call check(agg%cell_block_num_cells(1) == 1_int64, 'agglomerate merged both tetra')
        call check(agg%num_points() == m%num_points(), 'agglomerate never prunes points')
        call agg%free()

        agg = m%agglomerate(target_group_size=2_int64, stat=st, merge_coplanar_faces=.true., &
                            min_sphericity=0.1_real64, num_faces_merged=merged, &
                            num_rejected=rejected)
        call check(st == 0, 'agglomerate with options succeeded')
        call check(merged >= 0_int64 .and. rejected >= 0_int64, 'agglomerate reports its counts')
        call agg%free()

        agg = mio_blend_steps(m, m, 0.5_real64, stat=st)
        call check(st == 0, 'blend_steps of a mesh with itself')
        call check(agg%num_points() == m%num_points(), 'blend_steps keeps the points')
        call agg%free()
    end block

    ! -- tet_to_poly / poly_to_tet: the median dual and back ----------------
    block
        type(mio_mesh) :: dual, back
        real(real64) :: tilt
        integer :: st
        integer(int64) :: nnew, nbnd, nsplit, nexact, nfanned

        ! The two tetra have five vertices, so the dual has five polyhedra.
        dual = m%tet_to_poly(stat=st, record_vertex_ids=.true., num_new_points=nnew, &
                             num_boundary_faces=nbnd, num_split_vertices=nsplit)
        call check(st == 0, 'tet_to_poly succeeded')
        call check(dual%num_cell_blocks() == 1, 'tet_to_poly kept one block')
        call check(dual%cell_block_type(1) == 'polyhedron', 'tet_to_poly produced polyhedra')
        call check(dual%cell_block_num_cells(1) == 5_int64, 'tet_to_poly: one cell per vertex')
        call check(nnew > 0_int64 .and. nbnd > 0_int64 .and. nsplit == 0_int64, &
                   'tet_to_poly reports its counts')

        back = dual%poly_to_tet(stat=st, num_exact_tets=nexact, num_fanned_cells=nfanned)
        call check(st == 0, 'poly_to_tet succeeded')
        call check(back%cell_block_type(1) == 'tetra', 'poly_to_tet produced tetra')
        call check(nexact == 0_int64 .and. nfanned == 5_int64, 'poly_to_tet fanned every cell')
        call back%free()
        call dual%free()

        ! The Voronoi cells: one per vertex, their faces square to the edges.
        dual = m%tet_to_poly(stat=st, dual='voronoi', num_parts=nnew, &
                             num_collapsed_edges=nbnd, max_tilt_deg=tilt)
        call check(st == 0, 'tet_to_poly made the Voronoi dual')
        call check(dual%cell_block_num_cells(1) - nnew == 5_int64 .and. nbnd == 0_int64 .and. &
                   tilt < 1.0e-6_real64, 'tet_to_poly reports on the Voronoi dual')
        call dual%free()
    end block

    ! -- smooth: relax coordinates, leaving topology and data intact --
    block
        type(mio_mesh) :: relaxed, bad
        integer(int64) :: moved, skipped, n0, nc0
        real(real64) :: max_disp
        integer :: st
        character(:), allocatable :: errmsg

        n0 = m%num_points()
        nc0 = m%cell_block_num_cells(1)

        relaxed = m%smooth('taubin', 5, nodes_moved=moved, max_displacement=max_disp, &
                           skipped_inversion=skipped, stat=st)
        call check(st == 0, 'smooth succeeded')
        call check(relaxed%num_points() == n0, 'smooth preserves the point count')
        call check(relaxed%cell_block_num_cells(1) == nc0, 'smooth preserves the cell count')
        call check(moved >= 0_int64, 'smooth reported a node-moved count')
        call check(max_disp >= 0.0_real64, 'smooth reported a max displacement')
        call check(skipped >= 0_int64, 'smooth reported a skipped-inversion count')

        ! The optional arguments really are optional.
        call relaxed%free()
        relaxed = m%smooth('laplacian', 3, stat=st)
        call check(st == 0, 'smooth works without the optional out-args')

        ! An unknown method name fails through stat rather than aborting.
        bad = m%smooth('bogus', 1, stat=st)
        call check(st /= 0, 'smooth rejects an unknown method')

        call relaxed%free()

        ! ODT (optimal-Delaunay-triangulation smoothing): tet-only, C++-core
        ! only, moves free vertices toward incident-tet circumcenters. `m`'s
        ! own cell block is 'tetra' (set up above), so this is in scope.
        relaxed = m%smooth('odt', 1, fix_boundary=.false., preserve_features=.false., &
                           nodes_moved=moved, max_displacement=max_disp, stat=st)
        call check(st == 0, 'smooth accepts method=odt on a tet mesh')
        call check(relaxed%num_points() == n0, 'odt smooth preserves the point count')
        call check(moved >= 0_int64, 'odt smooth reported a node-moved count')
        call relaxed%free()

        ! frozen: an explicit pin-by-id list, independent of fix_boundary.
        relaxed = m%smooth('laplacian', 5, fix_boundary=.false., frozen=[1_int64], stat=st)
        call check(st == 0, 'smooth accepts a frozen id list')
        call relaxed%free()

        ! An out-of-range frozen id fails through stat, naming it. The
        ! message reports the shifted 0-based id (998), since that is what
        ! actually crossed the C ABI.
        bad = m%smooth('laplacian', 1, frozen=[999_int64], stat=st, errmsg=errmsg)
        call check(st /= 0, 'smooth rejects an out-of-range frozen id')
        call check(index(errmsg, 'frozen node id 998') > 0, 'the error names the bad id')
    end block

    ! -- adapt_volume: size-field tetrahedral remeshing --
    block
        type(mio_mesh) :: ad, bad
        type(mio_adapt_volume_report_t) :: rep
        integer :: st
        ad = m%adapt_volume(hmin=1.0d0, hmax=2.0d0, max_iterations=3, report=rep, stat=st)
        call check(st == 0, 'adapt_volume succeeded on a tet mesh')
        call check(rep%num_tets_after == ad%cell_block_num_cells(1), 'adapt_volume reports the tet count')
        call check(rep%min_dihedral_after >= min(rep%min_dihedral_before, 10.0d0) - 1.0d-9, &
                   'adapt_volume keeps the quality floor')
        bad = m%adapt_volume(quality_metric='best', stat=st)
        call check(st /= 0, 'adapt_volume refuses an unknown quality metric')
        ad = m%adapt_volume(hmin=1.0d0, hmax=2.0d0, max_iterations=2, insert_vertices=.true., &
                            reconnect=.true., improve_below=20.0d0, report=rep, stat=st)
        call check(st == 0, 'adapt_volume inserts vertices')
        call check(rep%num_inserted >= 0, 'adapt_volume counts the inserted vertices')
    end block

    ! -- optimize_volume: ODT remeshing (relocate + flip connectivity) --
    block
        type(mio_mesh) :: opt
        integer(int64) :: nflips, n23, n32, nmoved, ntets, n0
        real(real64) :: qb, qa, db, da
        integer :: st

        n0 = m%num_points()
        opt = m%optimize_volume(max_iterations=5, num_flips=nflips, num_23_flips=n23, &
                                num_32_flips=n32, num_vertices_moved=nmoved, num_tets=ntets, &
                                min_quality_before=qb, min_quality_after=qa, stat=st, &
                                min_dihedral_before=db, min_dihedral_after=da)
        call check(st == 0, 'optimize_volume succeeded on a tet mesh')
        call check(opt%num_points() == n0, 'optimize_volume preserves the point set')
        call check(nflips >= 0_int64, 'optimize_volume reported a flip count')
        call check(da >= db, 'optimize_volume never lowers the least dihedral angle')
        call opt%free()
        opt = m%optimize_volume(max_iterations=5, relocate=.false., objective='energy', &
                                min_quality_before=qb, min_quality_after=qa, stat=st)
        call check(st == 0, 'optimize_volume runs the energy objective')
        call check(qa >= qb - 1.0e-12_real64, 'energy flips never lower the worst quality')
        call opt%free()
        opt = m%optimize_volume(objective='best', stat=st)
        call check(st /= 0, 'optimize_volume refuses an unknown objective')
    end block

    ! -- interpolate: cross-mesh field transfer --
    block
        type(mio_mesh) :: sampled, bad
        real(real64), allocatable :: tdata(:)
        integer :: st

        ! Sampling the mesh onto itself: nearest reproduces the field exactly.
        ! 'temperature' already exists on the target, so resolve by suffix.
        sampled = mio_interpolate(m, m, method='nearest', &
                                  arrays=[character(len=16) :: 'temperature'], &
                                  on_conflict='suffix', stat=st)
        call check(st == 0, 'interpolate succeeded')
        call check(sampled%num_points() == m%num_points(), &
                   'interpolate preserves the target point count')
        call sampled%get_point_data('temperature_interp', tdata)
        call check(size(tdata) == 5, 'interpolated array has one row per target point')
        call check(maxval(abs(tdata - [1.0_real64, 2.0_real64, 3.0_real64, 4.0_real64, &
                                       5.0_real64])) < 1.0e-12_real64, &
                   'self-interpolation reproduces the field')
        call sampled%free()

        ! Every source point_data name collides under the default 'error'.
        bad = mio_interpolate(m, m, stat=st)
        call check(st /= 0, 'interpolate rejects a name collision under error')

        ! An unknown method fails through stat, never by aborting.
        bad = mio_interpolate(m, m, method='bogus', on_conflict='overwrite', stat=st)
        call check(st /= 0, 'interpolate rejects an unknown method')
    end block

    ! -- conservative_interpolate: mass-preserving cross-mesh field transfer --
    block
        type(mio_mesh) :: sampled, bad
        real(real64), allocatable :: cdata(:)
        integer :: st

        ! Self-remap of cell_data 'quality' onto the identical mesh exactly
        ! reproduces every value (100% coverage, no clipping loss).
        sampled = mio_conservative_interpolate(m, m, &
                                               arrays=[character(len=16) :: 'quality'], &
                                               on_conflict='suffix', stat=st)
        call check(st == 0, 'conservative_interpolate succeeded')
        call sampled%get_cell_data('quality_interp', 1, cdata)
        call check(size(cdata) == 2, 'conservative_interpolate has one row per target cell')
        call check(maxval(abs(cdata - [0.5_real64, 0.75_real64])) < 1.0e-9_real64, &
                   'self-remap reproduces the field exactly')
        call sampled%free()

        ! A name collision under the default 'error' fails through stat.
        bad = mio_conservative_interpolate(m, m, stat=st)
        call check(st /= 0, 'conservative_interpolate rejects a name collision under error')
    end block

    ! -- refine: uniform subdivision into same-type children --
    block
        type(mio_mesh) :: one, two, quadratic, bad
        integer(int64), allocatable :: pmap(:)
        integer(int64) :: n0
        integer :: st

        n0 = m%cell_block_num_cells(1)

        one = m%refine(1, point_map=pmap, stat=st)
        call check(st == 0, 'refine succeeded')
        call check(one%cell_block_num_cells(1) == n0*8, 'refine split each tetra into 8')
        call check(one%num_points() > m%num_points(), 'refine added mid-edge nodes')
        call check(allocated(pmap), 'refine returned a point map')
        call check(size(pmap) == m%num_points(), 'point map covers the input points')

        ! levels=2 matches applying one level twice.
        two = m%refine(2, stat=st)
        call check(st == 0, 'refine levels=2 succeeded')
        call check(two%cell_block_num_cells(1) == n0*64, &
                   'two levels split each tetra into 64')

        ! A cell type with no same-type subdivision fails through stat.
        quadratic = m%convert_cells('elevate', stat=st)
        call check(st == 0, 'built a tetra10 mesh to reject')
        bad = quadratic%refine(1, stat=st)
        call check(st /= 0, 'refine rejects higher-order cells')

        call one%free()
        call two%free()
        call quadratic%free()
    end block

    ! -- refine: selective, with a conforming closure --
    block
        type(mio_mesh) :: sel, prop, oops
        integer(int64) :: n0
        integer :: st

        n0 = m%cell_block_num_cells(1)

        ! One cell only (1-based here, shifted to the C API's 0-based inside).
        sel = m%refine(cells=[1_int64], record_levels=.true., stat=st)
        call check(st == 0, 'selective refine succeeded')
        call check(sel%cell_block_num_cells(1) > n0, 'selective refine added cells')
        call check(sel%cell_block_num_cells(1) < n0*8, &
                   'selective refine did not refine everything')

        ! Propagation is the always-works baseline: on a connected mesh it
        ! reaches every cell, which is exactly a uniform refinement.
        prop = m%refine(cells=[1_int64], closure='propagate', stat=st)
        call check(st == 0, 'propagate closure succeeded')
        call check(prop%cell_block_num_cells(1) == n0*8, &
                   'propagate reproduces the uniform refinement')

        ! Two selectors at once is an error reported through stat.
        oops = m%refine(cells=[1_int64], region='anything', stat=st)
        call check(st /= 0, 'refine rejects two selectors at once')

        call sel%free()
        call prop%free()
    end block

    ! -- refine: the persistent parent/child hierarchy --
    block
        type(mio_mesh) :: hier
        real(real64), allocatable :: entity(:, :)
        integer :: st

        ! record_hierarchy is opt-in ('quality' was attached to m earlier and
        ! is carried through regardless -- only the two new reserved names are
        ! gated on the flag).
        hier = m%refine(cells=[1_int64], stat=st)
        call check(st == 0, 'plain selective refine succeeded')
        call check(hier%cell_data_num_blocks('refine:cell_id') < 0_int64, &
                   'refine:cell_id is not recorded unless asked')
        call hier%free()

        hier = m%refine(cells=[1_int64], record_hierarchy=.true., stat=st)
        call check(st == 0, 'record_hierarchy refine succeeded')
        call check(hier%cell_data_num_blocks('refine:cell_id') == 1_int64, &
                   'refine:cell_id attached')
        call check(hier%cell_data_num_blocks('refine:parent_id') == 1_int64, &
                   'refine:parent_id attached')
        ! Both arrays are (n, 1)-shaped (one component per cell), and the
        ! rank-1 get_cell_data getter refuses anything but a true rank-1
        ! array -- a pre-existing Fortran-binding limitation unrelated to this
        ! feature (there is no rank-2 cell_data getter, unlike point_data), so
        ! presence/coverage is what this binding can check; value-level parity
        ! is covered by the C++ and Python test suites.
        !
        ! Also proves the multigrid-stencil fix: this call used the redgreen
        ! closure, which leaves no hanging nodes, so refine:entity would
        ! normally never be attached at all.
        call hier%get_point_data('refine:entity', entity)
        call check(size(entity, 1) == 4, 'refine:entity is 4 values per point')
        call hier%free()
    end block

    ! -- undo_green: restore a transitional cell to its coarse parent --
    block
        type(mio_mesh) :: fine, undone, bad
        integer(int64) :: ngroups, nremoved, fine_n, undone_n, coarse_n
        integer :: st

        ! m's two tetrahedra share a whole face; refining cell 1 forces cell
        ! 2's shared-face edges to close up as one green group.
        fine = m%refine(cells=[1_int64], record_hierarchy=.true., record_levels=.true., stat=st)
        call check(st == 0, 'refine for undo_green succeeded')
        fine_n = fine%cell_block_num_cells(1)
        coarse_n = m%cell_block_num_cells(1)

        undone = mio_undo_green(m, fine, num_groups_undone=ngroups, &
                                num_cells_removed=nremoved, stat=st)
        call check(st == 0, 'undo_green succeeded')
        call check(ngroups > 0_int64, 'undo_green undid at least one green group')
        call check(nremoved > 0_int64, 'undo_green removed at least one cell')
        undone_n = undone%cell_block_num_cells(1)
        call check(undone_n < fine_n, 'undo_green produced fewer cells than fine')
        call check(undone_n > coarse_n, 'undo_green kept the genuine (red) refinement')
        call check(undone%cell_data_num_blocks('refine:cell_id') < 0_int64, &
                   'the reserved refine:* arrays are dropped')

        ! Fails by name rather than guessing: "fine" here has no hierarchy at all.
        bad = mio_undo_green(m, m, stat=st)
        call check(st /= 0, 'undo_green rejects a mesh with no hierarchy')

        call undone%free()
        call fine%free()
    end block

    ! -- decimate: QEM edge collapse of a surface mesh --
    block
        type(mio_mesh) :: fan, coarse, bad
        integer(int64), allocatable :: pmap(:)
        integer(int64) :: nfaces, npts, nrej
        real(real64) :: err_applied
        integer :: st
        real(real64) :: fan_points(3, 5)
        integer(int64) :: fan_conn(3, 4)

        ! A 4-triangle fan around a centre vertex: the centre collapses into
        ! the pinned boundary, leaving 2 triangles.
        fan_points = reshape([0.0_real64, 0.0_real64, 0.0_real64, &
                              1.0_real64, 0.0_real64, 0.0_real64, &
                              1.0_real64, 1.0_real64, 0.0_real64, &
                              0.0_real64, 1.0_real64, 0.0_real64, &
                              0.5_real64, 0.5_real64, 0.0_real64], [3, 5])
        fan_conn = reshape([1_int64, 2_int64, 5_int64, &
                            2_int64, 3_int64, 5_int64, &
                            3_int64, 4_int64, 5_int64, &
                            4_int64, 1_int64, 5_int64], [3, 4])
        call fan%create()
        call fan%set_points(fan_points)
        call fan%add_cell_block('triangle', fan_conn)

        coarse = fan%decimate(target_faces=1_int64, faces_removed=nfaces, &
                              points_removed=npts, collapses_rejected=nrej, &
                              max_error_applied=err_applied, point_map=pmap, stat=st)
        call check(st == 0, 'decimate succeeded')
        call check(coarse%cell_block_num_cells(1) == 2_int64, &
                   'decimate collapsed the fan to 2 triangles')
        call check(nfaces == 2_int64, 'decimate reported 2 faces removed')
        call check(npts == 1_int64, 'decimate reported 1 point removed')
        call check(nrej >= 0_int64, 'decimate reported a rejection count')
        call check(err_applied >= 0.0_real64, 'decimate reported a max error')
        call check(allocated(pmap) .and. size(pmap) == 5, &
                   'decimate returned a full point map')
        call check(all(pmap >= 1_int64), 'every point maps to a live survivor')

        ! Exactly one stopping criterion is required.
        bad = fan%decimate(stat=st)
        call check(st /= 0, 'decimate rejects a missing criterion')
        block
            type(mio_mesh) :: capped
            real(real64) :: dev
            logical :: met
            integer(int64) :: nround
            ! Roadmap 7.8.5: a deviation the fan's flat interior meets exactly.
            capped = fan%decimate(max_deviation=1e-9_real64, deviation=dev, &
                                  deviation_met=met, rounds=nround, stat=st)
            call check(st == 0 .and. met .and. dev <= 1e-9_real64 .and. nround >= 1_int64, &
                       'decimate holds max_deviation')
            if (st == 0) call capped%free()
            capped = fan%decimate(max_faces=2_int64, stat=st)
            call check(st == 0, 'decimate takes max_faces alone')
            if (st == 0) then
                call check(capped%cell_block_num_cells(1) <= 2_int64, 'max_faces caps the fan')
                call capped%free()
            end if
        end block
        ! A volume mesh is out of scope by name.
        bad = m%decimate(ratio=0.5_real64, stat=st)
        call check(st /= 0, 'decimate rejects a volume mesh')

        call coarse%free()

        ! frozen: freezing the centre vertex (id 5) it would otherwise
        ! collapse into the boundary prevents that removal.
        block
            character(:), allocatable :: errmsg
            coarse = fan%decimate(target_faces=1_int64, frozen=[5_int64], &
                                  points_removed=npts, stat=st)
            call check(st == 0, 'decimate accepts a frozen id list')
            call check(npts == 0_int64, 'the frozen centre vertex is not removed')
            call coarse%free()

            ! An out-of-range frozen id fails through stat, naming it (the
            ! shifted 0-based id 998, since that is what crossed the C ABI).
            bad = fan%decimate(target_faces=1_int64, frozen=[999_int64], stat=st, errmsg=errmsg)
            call check(st /= 0, 'decimate rejects an out-of-range frozen id')
            call check(index(errmsg, 'frozen node id 998') > 0, 'the error names the bad id')
        end block

        call fan%free()
    end block

    ! -- decimate_volume: QEM tet-edge collapse of a tet mesh --
    block
        type(mio_mesh) :: tets, coarse, bad
        integer(int64), allocatable :: pmap(:)
        integer(int64) :: ntets, npts, nrej, nin
        real(real64) :: err_applied
        integer :: st, i
        character(:), allocatable :: errmsg

        tets = mio_box(dims=[3, 3, 3], cell_type='tetra', stat=st)
        call check(st == 0, 'box for decimate_volume')
        nin = 0_int64
        do i = 1, int(tets%num_cell_blocks())
            nin = nin + tets%cell_block_num_cells(i)
        end do

        coarse = tets%decimate_volume(ratio=0.5_real64, tets_removed=ntets, &
                                      points_removed=npts, collapses_rejected=nrej, &
                                      max_error_applied=err_applied, point_map=pmap, stat=st)
        call check(st == 0, 'decimate_volume succeeded')
        call check(ntets > 0_int64, 'decimate_volume removed tets')
        call check(npts > 0_int64, 'decimate_volume removed points')
        call check(nrej >= 0_int64, 'decimate_volume reported a rejection count')
        call check(err_applied >= 0.0_real64, 'decimate_volume reported a max error')
        call check(allocated(pmap) .and. size(pmap) == tets%num_points(), &
                   'decimate_volume returned a full point map')
        call check(all(pmap >= 0_int64 .and. pmap <= coarse%num_points()), &
                   'the point map is 1-based with 0 for an absent survivor')
        call check(any(pmap == 1_int64), 'the point map is 1-based')
        call check(coarse%num_cell_blocks() >= 1_int64, 'decimate_volume kept a cell block')
        do i = 1, int(coarse%num_cell_blocks())
            call check(coarse%cell_block_type(i) == 'tetra', 'decimate_volume output is tet-only')
        end do
        call check(sum([(coarse%cell_block_num_cells(i), i=1, int(coarse%num_cell_blocks()))]) &
                   == nin - ntets, 'tets_removed matches the cell-count drop')
        call coarse%free()

        ! Exactly one stopping criterion is required; two fail by name.
        bad = tets%decimate_volume(ratio=0.5_real64, target_cells=10_int64, stat=st, errmsg=errmsg)
        call check(st /= 0, 'decimate_volume rejects two criteria')
        call check(index(errmsg, 'exactly one of') > 0, 'the two-criteria error names the rule')

        ! frozen ids are 1-based; an out-of-range one fails through stat.
        bad = tets%decimate_volume(ratio=0.5_real64, frozen=[100000_int64], stat=st)
        call check(st /= 0, 'decimate_volume rejects an out-of-range frozen id')

        call tets%free()
    end block

    ! -- remesh: ACVD surface remeshing (a brand-new mesh, no maps) --
    block
        type(mio_mesh) :: octa, out, out_q, out_a, bad
        integer(int64) :: niter, niso, nnm
        integer :: subapp, st
        real(real64) :: octa_points(3, 6)
        integer(int64) :: octa_conn(3, 8)

        ! A regular octahedron: the smallest closed 2-manifold triangle mesh
        ! with no coplanar faces.
        octa_points = reshape([1.0_real64, 0.0_real64, 0.0_real64, &
                               -1.0_real64, 0.0_real64, 0.0_real64, &
                               0.0_real64, 1.0_real64, 0.0_real64, &
                               0.0_real64, -1.0_real64, 0.0_real64, &
                               0.0_real64, 0.0_real64, 1.0_real64, &
                               0.0_real64, 0.0_real64, -1.0_real64], [3, 6])
        octa_conn = reshape([1_int64, 3_int64, 5_int64, 3_int64, 2_int64, 5_int64, &
                             2_int64, 4_int64, 5_int64, 4_int64, 1_int64, 5_int64, &
                             3_int64, 1_int64, 6_int64, 2_int64, 3_int64, 6_int64, &
                             4_int64, 2_int64, 6_int64, 1_int64, 4_int64, 6_int64], [3, 8])
        call octa%create()
        call octa%set_points(octa_points)
        call octa%add_cell_block('triangle', octa_conn)

        ! -- tetrahedralize (roadmap 6.7): the octahedron filled, its skin kept --
        block
            type(mio_mesh) :: tet_out
            type(mio_tetrahedralize_report) :: trep
            integer :: tst
            character(:), allocatable :: tmsg
            tet_out = mio_tetrahedralize(octa, grading=2.0_real64, stat=tst, errmsg=tmsg)
            call check(tst /= 0 .and. index(tmsg, 'grading') > 0, &
                       'tetrahedralize refuses grading by name')
            tet_out = mio_tetrahedralize(octa, backend='no-such-mesher', stat=tst, errmsg=tmsg)
            call check(tst /= 0, 'tetrahedralize refuses an unknown backend')
            tet_out = mio_tetrahedralize(octa, max_size=0.5_real64, report=trep, stat=tst, &
                                         errmsg=tmsg)
            if (mio_has_netgen()) then
                call check(tst == 0 .and. trep%num_tetrahedra > 0 .and. &
                           trep%num_regions == 1_int64 .and. trep%boundary_preserved == 1 .and. &
                           trep%backend == 1 .and. trep%num_boundary_triangles == 8_int64 .and. &
                           abs(trep%volume - 4.0_real64/3.0_real64) < 1.0e-9_real64, &
                           'tetrahedralize fills the octahedron')
                if (tst == 0) call tet_out%free()
            else
                call check(tst == 0 .and. trep%backend == 2, &
                           'tetrahedralize falls back to the octree backend without Netgen')
                if (tst == 0) call tet_out%free()
                tet_out = mio_tetrahedralize(octa, backend='netgen', stat=tst, errmsg=tmsg)
                call check(tst /= 0 .and. index(tmsg, 'MESHIOPLUSPLUS_WITH_NETGEN') > 0, &
                           'tetrahedralize names the build flag for netgen without it')
            end if
            ! The native octree backend, always there: the boundary fitted.
            tet_out = mio_tetrahedralize(octa, backend='octree', report=trep, stat=tst, &
                                         errmsg=tmsg)
            call check(tst == 0 .and. trep%backend == 2 .and. trep%boundary_preserved == 0 .and. &
                       trep%num_tetrahedra > 0 .and. trep%hausdorff_to_surface > 0.0_real64, &
                       'tetrahedralize fills the octahedron with the octree backend')
            if (tst == 0) call tet_out%free()
            ! The native constrained Delaunay backend: the surface kept.
            tet_out = mio_tetrahedralize(octa, backend='native', report=trep, stat=tst, &
                                         errmsg=tmsg, strict_boundary=.true.)
            call check(tst == 0 .and. trep%backend == 4 .and. trep%boundary_preserved == 1 .and. &
                       trep%num_tetrahedra > 0 .and. trep%boundary_subdivided == 0, &
                       'tetrahedralize keeps the octahedron with the native backend')
            if (tst == 0) call tet_out%free()
            ! Nothing crosses: nothing to resolve.
            tet_out = mio_tetrahedralize(octa, backend='native', report=trep, stat=tst, &
                                         errmsg=tmsg, resolve_intersections=.true.)
            call check(tst == 0 .and. trep%num_intersections_resolved == 0 .and. &
                       trep%surface_deviation == 0.0_real64, &
                       'tetrahedralize has no intersections to resolve')
            if (tst == 0) call tet_out%free()
            ! Nothing is flat: no point goes on the surface.
            tet_out = mio_tetrahedralize(octa, backend='native', report=trep, stat=tst, &
                                         errmsg=tmsg, split_surface=.true.)
            call check(tst == 0 .and. trep%num_boundary_points_added == 0, &
                       'tetrahedralize has no flat cell to split the surface for')
            if (tst == 0) call tet_out%free()
            tet_out = mio_tetrahedralize(octa, backend='octree', report=trep, stat=tst, &
                                         errmsg=tmsg, split_surface=.true.)
            call check(tst /= 0 .and. index(tmsg, 'split_surface') > 0, &
                       'tetrahedralize refuses split_surface with the octree backend')
            if (tst == 0) call tet_out%free()
        end block

        ! -- cut_level_set (doc/cut.md): the octahedron's skin cut at z = 0.25,
        ! whose interface is the square |x| + |y| = 0.75 (perimeter 3 sqrt 2) --
        block
            type(mio_mesh) :: cut_out
            type(mio_cut_report) :: crep
            integer :: cst
            character(:), allocatable :: cmsg
            real(real64) :: plane(6, 1)
            plane(:, 1) = [0.0_real64, 0.0_real64, 0.25_real64, 0.0_real64, 0.0_real64, 1.0_real64]
            cut_out = mio_cut_level_set(octa, planes=plane, selection='plane0 = 0', report=crep, &
                                        stat=cst, errmsg=cmsg)
            if (mio_has_cutcells()) then
                call check(cst == 0 .and. crep%dimension == 1 .and. &
                           abs(crep%measure - 3.0_real64*sqrt(2.0_real64)) < 1.0e-12_real64 .and. &
                           mio_cut_backend_name(crep) == 'lut', &
                           'cut_level_set gives the octahedron''s cross-section')
                if (cst == 0) call cut_out%free()
                cut_out = mio_cut_quadrature(octa, planes=plane, order=2, report=crep, stat=cst)
                call check(cst == 0 .and. crep%num_points > 0, 'cut_quadrature on the octahedron')
                if (cst == 0) call cut_out%free()
            else
                call check(cst /= 0 .and. index(cmsg, 'MESHIOPLUSPLUS_WITH_CUTCELLS') > 0, &
                           'cut_level_set names the build flag without CutCells')
            end if
        end block

        ! The MMG backend (roadmap 3.2): adapt with it, its refusal by name
        ! without it; metric_from_hessian needs no MMG.
        block
            type(mio_mesh) :: square, adapted
            type(mio_mmg_report) :: mrep
            integer :: mst
            character(:), allocatable :: mmsg
            square = mio_rectangle(dims=[4, 4], cell_type='triangle', stat=mst)
            call check(mst == 0, 'rectangle for adapt')
            adapted = mio_adapt(square, hsiz=0.1_real64, frozen=[13_int64], report=mrep, &
                                stat=mst, errmsg=mmsg)
            if (mio_has_mmg()) then
                call check(mst == 0 .and. mrep%status == 0 .and. &
                           mrep%num_elements_out > mrep%num_elements_in .and. &
                           mrep%library(1) == 'm' .and. mrep%library(4) == '2', &
                           'adapt remeshes the square with mmg2d')
                if (mst == 0) call adapted%free()
            else
                call check(mst /= 0 .and. index(mmsg, 'MESHIOPLUSPLUS_WITH_MMG') > 0, &
                           'adapt names the build flag without MMG')
                call check(mio_mmg_index_bits() == 0, 'no MMG, no index width')
            end if
            call square%free()
        end block

        block
            ! Roadmap 3.2.3: a unit square's boundary lines, triangulated by mmg2d.
            type(mio_mesh) :: box, dom
            type(mio_mmg_report) :: drep
            integer(int64) :: nsub
            integer :: dst
            character(:), allocatable :: dmsg
            call box%set_points(reshape([0.0_real64, 0.0_real64, 1.0_real64, 0.0_real64, &
                                         1.0_real64, 1.0_real64, 0.0_real64, 1.0_real64], &
                                        [2, 4]))
            call box%add_cell_block('line', reshape([1_int64, 2_int64, 2_int64, 3_int64, &
                                                     3_int64, 4_int64, 4_int64, 1_int64], &
                                                    [2, 4]))
            dom = mio_mesh_domain(box, hsiz=0.1_real64, report=drep, num_subdomains=nsub, &
                                  stat=dst, errmsg=dmsg)
            if (mio_has_mmg()) then
                call check(dst == 0 .and. nsub == 1_int64 .and. drep%num_elements_out > 100, &
                           'mesh_domain triangulates the square')
                if (dst == 0) call dom%free()
            else
                call check(dst /= 0 .and. index(dmsg, 'MESHIOPLUSPLUS_WITH_MMG') > 0, &
                           'mesh_domain names the build flag without MMG')
            end if
            call box%free()
        end block

        block
            ! Roadmap 3.2.4: move refuses a region that is not there, by name,
            ! or the build that cannot move at all.
            type(mio_mesh) :: tets, moved
            integer :: mvst
            character(:), allocatable :: mvmsg
            real(real64), allocatable :: zeros(:, :)
            tets = mio_box(dims=[2, 2, 2], cell_type='tetra', stat=mvst)
            call check(mvst == 0, 'box for move')
            allocate (zeros(3, tets%num_points()))
            zeros = 0.0_real64
            call tets%add_point_data('d', zeros)
            moved = mio_move(tets, 'd', ['nope'], stat=mvst, errmsg=mvmsg)
            call check(mvst /= 0, 'move fails on an unknown region or without its backend')
            call tets%free()
        end block

        out = octa%remesh(30_int64, num_iterations=niter, subdivide_applied=subapp, &
                          num_isolated_clusters=niso, stat=st)
        call check(st == 0, 'remesh succeeded')
        call check(out%num_points() == 30_int64, 'remesh produced 30 clusters')
        call check(subapp > 0, 'remesh auto-subdivided (6 vertices cannot support 30 clusters)')
        call check(niter >= 0_int64, 'remesh reported an iteration count')
        call check(niso >= 0_int64, 'remesh reported an isolated-cluster count')

        ! The quadric ("feature-preserving") metric is accepted too.
        out_q = octa%remesh(30_int64, metric='quadric', stat=st)
        call check(st == 0, 'remesh accepts the quadric metric')

        ! The anisotropic metric + max_anisotropy go through mio_remesh_ex.
        out_a = octa%remesh(30_int64, metric='anisotropic', max_anisotropy=3.0_real64, &
                            num_non_manifold_vertices=nnm, stat=st)
        call check(st == 0, 'remesh accepts the anisotropic metric')
        call check(out_a%num_points() > 0_int64, 'anisotropic remesh produced clusters')
        call check(nnm >= 0_int64, 'remesh reported a non-manifold-vertex count')

        ! Too few clusters is rejected by name.
        bad = octa%remesh(3_int64, stat=st)
        call check(st /= 0, 'remesh rejects a too-small cluster count')

        call out%free()
        call out_q%free()
        call out_a%free()

        ! -- remesh_volume: isosurface stuffing, remesh's volumetric sibling --
        block
            type(mio_mesh) :: rv_out, rv_bad
            integer(int64) :: warped, rejected, nonmanifold
            real(real64) :: least
            type(mio_surface_quality) :: q
            integer :: rv_st

            ! Unlike remesh, remesh_volume accepts the closed surface (octa)
            ! directly and returns a tetra mesh.
            rv_out = octa%remesh_volume(cell_size=0.4_real64, watertight_check='off', &
                                        num_vertices_warped=warped, num_tets_rejected=rejected, &
                                        num_non_manifold_edges=nonmanifold, quality=q, stat=rv_st)
            call check(rv_st == 0, 'remesh_volume succeeded')
            call check(rv_out%num_points() > 0_int64, 'remesh_volume produced points')
            call check(rv_out%num_cell_blocks() == 1, 'remesh_volume produced one cell block')
            call check(rv_out%cell_block_type(1) == 'tetra', 'remesh_volume produced tets')
            call check(warped >= 0_int64, 'remesh_volume reported a warped-vertex count')
            call check(rejected >= 0_int64, 'remesh_volume reported a rejected-tet count')
            call check(nonmanifold >= 0_int64, 'remesh_volume reported a non-manifold-edge count')
            call check(q%watertight /= 0, 'remesh_volume reported the input as watertight')
            call rv_out%free()

            rv_out = octa%remesh_volume(cell_size=0.4_real64, watertight_check='off', &
                                        num_non_manifold_edges=nonmanifold, stat=rv_st, &
                                        min_dihedral=least)
            call check(rv_st == 0, 'remesh_volume by stuffing succeeded')
            call check(nonmanifold == 0_int64, 'stuffing leaves a manifold boundary')
            call check(least > 10.7_real64, 'stuffing keeps its angle bound')

            ! Neither resolution nor cell_size given is rejected by name.
            rv_bad = octa%remesh_volume(stat=rv_st)
            call check(rv_st /= 0, 'remesh_volume rejects a missing resolution/cell_size')

            call rv_out%free()
        end block

        call octa%free()
    end block

    ! -- partition: N balanced pieces + flat labels --
    block
        type(mio_mesh), allocatable :: pieces(:)
        integer(int64), allocatable :: labels(:)
        integer(int64) :: total_in, total_out, i
        integer :: st, p

        total_in = 0
        do p = 1, int(m%num_cell_blocks())
            total_in = total_in + m%cell_block_num_cells(p)
        end do

        pieces = m%partition(2, method='sfc', stat=st)
        call check(st == 0, 'partition succeeded')
        call check(size(pieces) == 2, 'partition returned exactly nparts pieces')
        total_out = 0
        do p = 1, size(pieces)
            call check(pieces(p)%num_cell_blocks() == m%num_cell_blocks(), &
                       'piece keeps the input block structure')
            total_out = total_out + pieces(p)%cell_block_num_cells(1)
        end do
        call check(total_out == total_in, 'pieces cover every cell exactly once')

        labels = m%partition_labels(2, method='sfc', stat=st)
        call check(st == 0, 'partition_labels succeeded')
        call check(size(labels, kind=int64) == total_in, 'labels cover every cell')
        call check(all(labels >= 0) .and. all(labels < 2), 'labels lie in [0, nparts)')

        do p = 1, size(pieces)
            call pieces(p)%free()
        end do
        deallocate (pieces)

        ! A NEGATIVE ghost_layers must fail through stat, not abort.
        pieces = m%partition(2, ghost_layers=-1, stat=st)
        call check(st /= 0, 'partition rejects a negative ghost_layers')
        do i = 1, size(pieces)
            call pieces(i)%free()
        end do

        ! A positive one is a supported request since v9.0.0: it grows each
        ! piece by a shared-node halo, so no piece can shrink.
        pieces = m%partition(2, ghost_layers=1, stat=st)
        call check(st == 0, 'partition accepts a positive ghost_layers')
        call check(size(pieces) == 2, 'ghosted partition still returns nparts pieces')
        do i = 1, size(pieces)
            call check(pieces(i)%num_points() > 0, 'ghosted piece is non-empty')
            call pieces(i)%free()
        end do
    end block

    ! ---- isosurface (the level set of a point_data field) ----------------
    block
        type(mio_mesh) :: iso
        integer :: st

        ! temperature runs 1..5 over the 5 nodes, so the 3.0 level set cuts
        ! both tetrahedra and yields a non-empty contour, tagged per cell.
        iso = m%isosurface('temperature', [3.0_real64], record_parent_ids=.true., stat=st)
        call check(st == 0, 'isosurface succeeded')
        call check(iso%num_cell_blocks() >= 1_int64, 'isosurface produces contour cells')
        call check(iso%num_points() > 0_int64, 'isosurface produces contour points')
        call check(iso%cell_data_num_blocks('iso:value') >= 1_int64, 'iso:value tag attached')
        call check(iso%cell_data_num_blocks('iso:index') >= 1_int64, 'iso:index tag attached')
        call check(iso%cell_data_num_blocks('iso:parent_cell') >= 1_int64, &
                   'iso:parent_cell attached')
        call iso%free()

        ! An isovalue outside the field's range is an empty contour, not a failure.
        iso = m%isosurface('temperature', [99.0_real64], stat=st)
        call check(st == 0, 'an out-of-range isovalue is not an error')
        call check(iso%num_cell_blocks() == 0_int64, 'an out-of-range isovalue is empty')
        call iso%free()

        ! A cell_data name has no level set: it must fail through stat, not abort.
        iso = m%isosurface('quality', [0.5_real64], stat=st)
        call check(st /= 0, 'isosurface rejects a cell_data field')
    end block

    ! ---- gradient (field differential operators) --------------------------
    block
        type(mio_mesh) :: g
        integer(int64) :: nskip, nfall
        integer :: st

        g = m%gradient('temperature', stat=st, num_skipped=nskip, num_fallback=nfall)
        call check(st == 0, 'gradient succeeded')
        call check(g%cell_data_num_blocks('temperature:gradient') >= 1_int64, &
                   'gradient attaches temperature:gradient')
        call check(nfall == 0_int64, 'green-gauss never falls back')
        call g%free()

        ! Least squares on this small mesh may fall back per cell, which is a
        ! reported outcome rather than a failure.
        g = m%gradient('temperature', method='least-squares', stat=st, num_fallback=nfall)
        call check(st == 0, 'least-squares gradient succeeded')
        call check(nfall >= 0_int64, 'the fallback counter is reported')
        call g%free()

        ! The point location moves the result into point_data.
        g = m%gradient('temperature', location='point', output='dT', stat=st)
        call check(st == 0, 'point-located gradient succeeded')
        call check(g%num_point_data() > m%num_point_data(), &
                   'the point-located result adds a point_data array')
        call g%free()

        ! A cell_data field is piecewise constant and has no derivative: it must
        ! fail through stat, never abort.
        g = m%gradient('quality', stat=st)
        call check(st /= 0, 'gradient rejects a cell_data field')
        ! A scalar has no divergence.
        g = m%gradient('temperature', op='divergence', stat=st)
        call check(st /= 0, 'gradient rejects a scalar divergence')
    end block

    ! ---- hessian (second derivative, gradient's companion) ----------------
    block
        type(mio_mesh) :: h
        integer(int64) :: nskip, nfall
        integer :: st

        h = m%hessian('temperature', stat=st, num_skipped=nskip, num_fallback=nfall)
        call check(st == 0, 'hessian succeeded')
        call check(h%cell_data_num_blocks('temperature:hessian') >= 1_int64, &
                   'hessian attaches temperature:hessian')
        call check(nskip == 0_int64, 'no cell skipped on this mesh')
        call h%free()

        ! The point location moves the result into point_data.
        h = m%hessian('temperature', location='point', output='H2', stat=st)
        call check(st == 0, 'point-located hessian succeeded')
        call check(h%num_point_data() > m%num_point_data(), &
                   'the point-located result adds a point_data array')
        call h%free()

        ! A cell_data field is piecewise constant and has no derivative.
        h = m%hessian('quality', stat=st)
        call check(st /= 0, 'hessian rejects a cell_data field')
        ! Hessian is scalar-only: a multi-component field is rejected by name.
        h = m%hessian('velocity', stat=st)
        call check(st /= 0, 'hessian rejects a multi-component field')
    end block

    ! ---- estimate_error (ZZ recovery-based error indicator) ---------------
    block
        type(mio_mesh) :: e
        real(real64) :: gerr
        integer(int64) :: nskip, nmark
        integer :: st

        e = m%estimate_error('temperature', stat=st, global_error=gerr, num_skipped=nskip)
        call check(st == 0, 'estimate_error succeeded')
        call check(e%cell_data_num_blocks('error:zz') >= 1_int64, &
                   'estimate_error attaches error:zz')
        call check(e%cell_data_num_blocks('error:marked') <= 0_int64, &
                   'no marking requested by default')
        call check(gerr >= 0.0_real64, 'global_error is reported')
        call e%free()

        e = m%estimate_error('temperature', marking='absolute', marking_value=1.0d-9, &
                             output='ind', marked='flag', stat=st, num_marked=nmark)
        call check(st == 0, 'estimate_error with marking succeeded')
        call check(e%cell_data_num_blocks('ind') >= 1_int64, 'custom indicator name honoured')
        call check(e%cell_data_num_blocks('flag') >= 1_int64, 'custom marked name honoured')
        call check(nmark >= 0_int64, 'num_marked is reported')
        call e%free()

        ! A cell_data field has no derivative to recover: fails through stat.
        e = m%estimate_error('quality', stat=st)
        call check(st /= 0, 'estimate_error rejects a cell_data field')
        ! An out-of-range marking_value for "fraction" fails through stat too.
        e = m%estimate_error('temperature', marking='fraction', marking_value=1.5d0, stat=st)
        call check(st /= 0, 'estimate_error rejects an out-of-range marking_value')
    end block

    ! ---- error_size (roadmap 6.10.2: a size field from the indicator) -----
    block
        type(mio_mesh) :: e, s
        type(mio_error_size_report) :: srep
        integer :: st

        e = m%estimate_error('temperature', stat=st)
        call check(st == 0, 'estimate_error for error_size succeeded')
        if (st == 0) then
            s = e%error_size(1.0d-3, report=srep, stat=st)
            call check(st == 0, 'error_size succeeded')
            if (st == 0) then
                call check(s%num_point_data() == e%num_point_data() + 1, &
                           'error_size adds one point_data array')
                call check(srep%num_cells + srep%num_skipped >= 1_int64, &
                           'error_size reports the cells it read')
                call s%free()
            end if
            s = e%error_size(1.0d-3, output='h', min_size=0.5d0, max_size=2.0d0, stat=st)
            call check(st == 0, 'error_size with bounds and an output name succeeded')
            if (st == 0) call s%free()
            ! A target error that is not positive fails through stat.
            s = e%error_size(0.0d0, stat=st)
            call check(st /= 0, 'error_size rejects a target error of 0')
            ! min_size above max_size fails through stat.
            s = e%error_size(1.0d-3, min_size=2.0d0, max_size=1.0d0, stat=st)
            call check(st /= 0, 'error_size rejects min_size > max_size')
            ! A missing indicator fails through stat.
            s = e%error_size(1.0d-3, error_array='nope', stat=st)
            call check(st /= 0, 'error_size rejects a missing indicator')
            call e%free()
        end if
    end block

    ! ---- check_conformity (roadmap 3.2.1) ------------------------------------
    block
        type(mio_mesh) :: cm
        type(mio_conformity_report) :: crep
        character(:), allocatable :: cwarn
        integer :: st

        cm = m%check_conformity(report=crep, warnings=cwarn, stat=st)
        call check(st == 0, 'check_conformity succeeded')
        if (st == 0) then
            call check(crep%dimension >= 2_int64, 'check_conformity examined the cells')
            call check(crep%num_hanging_nodes == 0_int64 .and. crep%conforming /= 0, &
                       'a mesh with shared nodes is conforming')
            call check(crep%interface_mode == MIO_CONFORMITY_CONFORMING, &
                       'check_conformity suggests the conforming interface mode')
            call check(cm%num_point_data() == m%num_point_data() + 1, &
                       'check_conformity attaches its flags')
            call cm%free()
        end if
        cm = m%check_conformity(tolerance=-1.0d0, stat=st)
        call check(st /= 0, 'check_conformity rejects a negative tolerance')
    end block

    ! ---- check_tetrahedra ----------------------------------------------------
    block
        type(mio_mesh) :: tm
        type(mio_check_tetrahedra_report) :: trep
        character(:), allocatable :: twarn
        real(real64) :: tpoints(3, 5)
        integer(int64) :: tcells(4, 2)
        integer :: st

        ! Two tetrahedra over the face (1, 2, 3): their apexes on the same side overlap.
        tpoints = reshape([0.0_real64, 0.0_real64, 0.0_real64, &
                           1.0_real64, 0.0_real64, 0.0_real64, &
                           0.0_real64, 1.0_real64, 0.0_real64, &
                           0.0_real64, 0.0_real64, 1.0_real64, &
                           0.2_real64, 0.2_real64, 0.5_real64], [3, 5])
        tcells = reshape([1_int64, 2_int64, 3_int64, 4_int64, &
                          1_int64, 2_int64, 3_int64, 5_int64], [4, 2])
        call tm%set_points(tpoints)
        call tm%add_cell_block('tetra', tcells)
        trep = tm%check_tetrahedra(warnings=twarn, stat=st)
        call check(st == 0, 'check_tetrahedra succeeded')
        if (st == 0) then
            call check(trep%num_tetrahedra == 2_int64, 'check_tetrahedra counts the tetrahedra')
            call check(trep%num_inverted == 0_int64 .and. trep%num_degenerate == 0_int64, &
                       'check_tetrahedra finds no inverted or degenerate tetrahedron')
            call check(trep%num_overlaps == 1_int64 .and. trep%valid == 0, &
                       'check_tetrahedra finds the overlap')
            call check(trep%min_volume > 0.0_real64 .and. trep%max_volume >= trep%min_volume, &
                       'check_tetrahedra reports the volume range')
            call check(len(twarn) == 0, 'check_tetrahedra has no warnings')
        end if
        trep = tm%check_tetrahedra(zero_volume_factor=-1.0_real64, stat=st)
        call check(st /= 0, 'check_tetrahedra rejects a negative factor')
        call tm%free()
    end block

    ! ---- the repair operations -----------------------------------------------
    block
        type(mio_mesh) :: rm, ro
        character(:), allocatable :: json
        character(6) :: steps(2)
        real(real64) :: rpoints(3, 4), tol
        integer(int64) :: rcells(3, 3), rtet(4, 1), nw
        integer :: st

        ! The skin of a tetrahedron without its last face.
        rpoints = reshape([0.0_real64, 0.0_real64, 0.0_real64, &
                           1.0_real64, 0.0_real64, 0.0_real64, &
                           0.0_real64, 1.0_real64, 0.0_real64, &
                           0.0_real64, 0.0_real64, 1.0_real64], [3, 4])
        rcells = reshape([1_int64, 3_int64, 2_int64, 1_int64, 2_int64, 4_int64, &
                          2_int64, 3_int64, 4_int64], [3, 3])
        call rm%set_points(rpoints)
        call rm%add_cell_block('triangle', rcells)
        ro = rm%split_non_manifold(json, stat=st)
        call check(st == 0 .and. index(json, '"num_edges_cut": 0') > 0, 'split_non_manifold')
        ro = rm%stitch(json, tolerance=1.0e-6_real64, stat=st)
        call check(st == 0 .and. index(json, '"num_boundary_edges_after": 3') > 0, 'stitch')
        ro = rm%remove_degenerate_faces(json, stat=st)
        call check(st == 0 .and. index(json, '"num_caps_after": 0') > 0, 'remove_degenerate_faces')
        ro = rm%resolve_self_intersections(json, stat=st)
        call check(st == 0 .and. index(json, '"num_pairs_after": 0') > 0, &
                   'resolve_self_intersections')
        ro = rm%fill_holes(json, max_hole_size=0.0_real64, refine=.false., fill_style='flat', &
                           region_for_new_cells='patch', stat=st)
        call check(st == 0 .and. index(json, '"num_faces_added": 1') > 0, 'fill_holes')
        ro = rm%fill_holes(json, fill_style='lumpy', stat=st)
        call check(st /= 0, 'fill_holes rejects an unknown style')
        ro = rm%repair_ladder(json, max_hole_size=0.0_real64, stat=st)
        call check(st == 0 .and. index(json, '"fully_repaired": true') > 0, 'repair_ladder')
        steps = ['clean ', 'orient']
        ro = rm%repair_ladder(json, steps=steps, stat=st)
        call check(st == 0 .and. index(json, '"fully_repaired": false') > 0, 'repair_ladder steps')
        ro = rm%wrap(json, cell_size=0.1_real64, offset=0.1_real64, stat=st)
        call check(st == 0 .and. index(json, '"num_components": 1') > 0, 'wrap')
        ro = rm%wrap(json, cell_size=0.05_real64, local=.true., max_hole_size=0.0_real64, stat=st)
        call check(st == 0 .and. index(json, '"num_defects_after": 0') > 0, 'wrap local')
        ro = rm%repair_ladder(json, steps=steps(1:1), max_hole_size=0.0_real64, fallback='local', &
                              fallback_cell_size=0.05_real64, stat=st)
        call check(st == 0 .and. index(json, '"fully_repaired": true') > 0, 'repair_ladder fallback')
        ro = rm%repair_ladder(json, fallback='magic', stat=st)
        call check(st /= 0, 'repair_ladder rejects an unknown fallback')
        ro = rm%repair(orient='outward', max_hole_size=0.0_real64, stat=st)
        call check(st == 0, 'repair orients outward')
        ro = rm%clean(weld=.true., rtol=1.0e-9_real64, point_data_merge='mean', &
                      points_welded=nw, weld_tolerance=tol, stat=st)
        call check(st == 0 .and. nw == 0 .and. tol > 0.0_real64, 'clean with a relative tolerance')
        call rm%free()

        ! A tetrahedron with two nodes swapped.
        rtet = reshape([1_int64, 3_int64, 2_int64, 4_int64], [4, 1])
        call rm%set_points(rpoints)
        call rm%add_cell_block('tetra', rtet)
        ro = rm%fix_cell_orientation(json, types=['tetra'], stat=st)
        call check(st == 0 .and. index(json, '"num_flipped": 1') > 0, 'fix_cell_orientation')
        call rm%free()
        call ro%free()
    end block

    ! ---- diagnose ------------------------------------------------------------
    block
        type(mio_mesh) :: dm
        character(:), allocatable :: json
        real(real64) :: dpoints(3, 4)
        integer(int64) :: dcells(3, 4)
        integer :: st

        ! The skin of a tetrahedron, facing out.
        dpoints = reshape([0.0_real64, 0.0_real64, 0.0_real64, &
                           1.0_real64, 0.0_real64, 0.0_real64, &
                           0.0_real64, 1.0_real64, 0.0_real64, &
                           0.0_real64, 0.0_real64, 1.0_real64], [3, 4])
        dcells = reshape([1_int64, 3_int64, 2_int64, 1_int64, 2_int64, 4_int64, &
                          2_int64, 3_int64, 4_int64, 1_int64, 4_int64, 3_int64], [3, 4])
        call dm%set_points(dpoints)
        call dm%add_cell_block('triangle', dcells)
        call check(dm%diagnose(json, stat=st) == MIO_DIAGNOSE_CLEAN, 'diagnose: a closed skin')
        call check(st == 0, 'diagnose succeeded')
        call check(index(json, '"verdict": "clean"') > 0, 'diagnose reports as JSON')
        call check(index(json, '"num_boundary_edges": 0') > 0, 'diagnose counts the open edges')
        call dm%free()
        call dm%set_points(dpoints)
        call dm%add_cell_block('triangle', dcells(:, 1:3))
        call check(dm%diagnose(json, check_intersections=.false., quality=.false., &
                               max_listed=1_int64) == MIO_DIAGNOSE_REPAIRABLE, &
                   'diagnose: an open skin')
        call check(index(json, '"num_boundary_edges": 3') > 0, 'diagnose counts the hole')
        call check(index(json, '"what": "self_intersections"') > 0, 'diagnose lists what it skipped')
        call check(dm%diagnose(tolerance=-1.0_real64, stat=st) == -1 .and. st /= 0, &
                   'diagnose rejects a negative tolerance')
        call dm%free()
    end block

    ! --- named regions (doc/regions.md) ---------------------------------------
    ! The first named groups this API can carry at all; before meshio++ 8.1 they
    ! never left the Python layer.
    block
        type(mio_region_info), allocatable :: regs(:)
        character(len=STRBUF_LEN), allocatable :: rkeys(:)
        integer(int64), allocatable :: rentries(:)
        integer :: st

        call m%add_region('fixed', MIO_REGION_POINT, [1_int64, 4_int64], stat=st)
        call check(st == 0, 'add_region point')
        call m%add_region('solid', MIO_REGION_CELL, [1_int64], dim=3, tag=42_int64, stat=st)
        call check(st == 0, 'add_region cell')

        regs = m%regions(keys=rkeys, entries=rentries, stat=st)
        call check(st == 0, 'regions status')
        call check(size(regs) == 2, 'two regions')
        ! Order is (kind, name, dim, tag): point before cell.
        call check(trim(rkeys(1)) == 'fixed', 'first region name')
        call check(regs(1)%kind == MIO_REGION_POINT, 'first region kind')
        call check(regs(1)%stride == 1, 'point region stride')
        call check(regs(2)%tag == 42_int64, 'cell region tag survives')
        call check(regs(2)%dim == 3, 'cell region dim survives')
        ! Point/cell indices come back 1-based, as everywhere else in this API.
        call check(size(rentries) == 3, 'entry buffer length')
        call check(rentries(1) == 1_int64 .and. rentries(2) == 4_int64, 'point entries 1-based')
    end block

    ! field integration's per-region breakdown, now that `m` carries the
    ! 'solid' Cell region added just above.
    block
        type(mio_field_integral_info), allocatable :: fir(:)
        character(len=STRBUF_LEN), allocatable :: firkeys(:)
        real(real64), allocatable :: firtotals(:)
        integer :: st

        fir = m%data_integrate_region('quality', keys=firkeys, totals=firtotals, stat=st)
        call check(st == 0, 'data_integrate_region succeeds')
        call check(size(fir) == 1, 'one named Cell region reported')
        call check(trim(firkeys(1)) == 'solid', 'data_integrate_region names the region')
        call check(fir(1)%num_cells == 1_int64, 'the region has one cell')
    end block

    ! ---- transient (time-series) XDMF writing ---------------------------
    ! The one writer m%write() cannot express: the grid goes out once and each
    ! solve appends a cheap step. "XML" keeps the whole series in the single
    ! .xdmf file, so this runs in a build without HDF5 too.
    block
        type(mio_xdmf_series) :: series
        type(mio_mesh) :: step, back
        type(mio_metadata) :: meta
        real(real64) :: t, values(5)
        real(real64), allocatable :: got(:)
        character(:), allocatable :: series_path
        type(mio_region_info), allocatable :: shared_regions(:)
        character(len=STRBUF_LEN), allocatable :: shared_keys(:)
        integer(int64), allocatable :: shared_entries(:)
        integer :: st, k

        series_path = prefix//'_series.xdmf'

        call series%create(series_path, data_format='XML', stat=st)
        call check(st == 0, 'xdmf series create')
        call check(series%is_valid(), 'xdmf series handle is valid')
        call check(series%num_steps() == 0_int64, 'a fresh series has no steps')

        call series%write_points_cells(m, stat=st)
        call check(st == 0, 'xdmf series write_points_cells')

        ! Three steps at t = 0.0, 0.5, 1.0, whose 'temperature' is t + node id
        ! so a step mix-up cannot pass: every step's values differ.
        call step%create()
        call step%set_points(points)
        call step%add_cell_block('tetra', conn)
        do k = 0, 2
            t = 0.5_real64*real(k, real64)
            do i = 1, 5
                values(i) = t + real(i, real64)
            end do
            call step%add_point_data('temperature', values, stat=st)
            call check(st == 0, 'step point_data set')
            call series%write_data(t, step, stat=st)
            call check(st == 0, 'xdmf series write_data')
        end do
        call check(series%num_steps() == 3_int64, 'three steps written')

        ! The .xdmf light data is buffered until finalize, so nothing is
        ! readable before this call.
        call series%finalize(stat=st)
        call check(st == 0, 'xdmf series finalize')
        call series%finalize(stat=st)
        call check(st == 0, 'xdmf series finalize is idempotent')
        call series%free()
        call check(.not. series%is_valid(), 'series handle invalid after free')
        call step%free()

        ! Read the series back through the ordinary reader: metadata reports
        ! every step's <Time Value> without touching a payload, and time_step
        ! selects which step's attributes are materialized.
        meta = mio_read_metadata(series_path, stat=st)
        call check(st == 0, 'series metadata read')
        call check(allocated(meta%time_values), 'metadata carries time values')
        if (allocated(meta%time_values)) then
            call check(size(meta%time_values) == 3, 'three recorded time values')
            if (size(meta%time_values) == 3) then
                write (*, '(a,3(1x,f6.3))') 'fortran xdmf series time values:', &
                    meta%time_values(1), meta%time_values(2), meta%time_values(3)
                call check(abs(meta%time_values(1) - 0.0_real64) < 1.0e-12_real64, &
                           'time value 0')
                call check(abs(meta%time_values(2) - 0.5_real64) < 1.0e-12_real64, &
                           'time value 1')
                call check(abs(meta%time_values(3) - 1.0_real64) < 1.0e-12_real64, &
                           'time value 2')
            end if
        end if

        do k = 0, 2
            call back%read(series_path, time_step=k, stat=st)
            call check(st == 0, 'read series step')
            if (st /= 0) cycle
            call check(back%num_points() == 5_int64, 'series step has the shared grid')
            shared_regions = back%regions(keys=shared_keys, entries=shared_entries, stat=st)
            call check(st == 0, 'series shared regions read')
            call check(size(shared_regions) == 2, 'series retains both shared regions')
            if (size(shared_regions) == 2) then
                call check(trim(shared_keys(1)) == 'fixed', 'series point region name')
                call check(all(shared_entries(1:2) == [1_int64, 4_int64]), &
                           'series point region entries are one-based')
                call check(shared_regions(2)%tag == 42_int64, 'series cell region tag')
            end if
            call back%get_point_data('temperature', got, stat=st)
            call check(st == 0, 'series step point_data')
            if (st /= 0) cycle
            write (*, '(a,i0,a,5(1x,f6.3))') 'fortran xdmf series step ', k, &
                ' temperature:', got(1), got(2), got(3), got(4), got(5)
            do i = 1, 5
                call check(abs(got(i) - (0.5_real64*real(k, real64) + real(i, real64))) &
                           < 1.0e-9_real64, 'series step values')
            end do
        end do
        call back%free()

        ! An unknown data format fails through stat rather than aborting.
        call series%create(prefix//'_bad.xdmf', data_format='NoSuchFormat', stat=st)
        call check(st /= 0, 'xdmf series rejects an unknown data format')
        call check(.not. series%is_valid(), 'a failed create leaves no handle')
    end block

    ! ------------------------------------------------------------------
    ! Settings pipeline: a bad document fails naming the offender.
    ! ------------------------------------------------------------------
    block
        character(:), allocatable :: msg
        character(:), allocatable :: report, text
        integer :: st
        call mio_pipeline_run_json('{"Input": {"Path": "a"}, "Output": {"Path": "b"}, '// &
                                   '"Operations": [{"Op": "Nope"}]}', stat=st, errmsg=msg)
        call check(st /= 0, 'pipeline rejects a bad document through stat')
        call check(mio_pipeline_has_json(), 'the JSON parser is always there')
        call check(index(msg, 'Nope') > 0, 'pipeline schema error names the op')
        text = '{"Input":{"Path":"'//vtu_path// &
            '"},"Output":{"Path":"'//prefix//'_report.vtu"},"Operations":[{"Op":"Quality"}]}'
        call mio_pipeline_run_json_report(text, report, stat=st, errmsg=msg)
        call check(st == 0, 'pipeline report succeeds')
        call check(index(report, '"steps"') > 0, 'pipeline report has steps')
        call check(index(report, '"op":"Quality"') > 0, 'pipeline report names step')
        call check(index(report, '"warnings":[]') > 0, 'pipeline report has warnings')
    end block

    call m%free()
    call r%free()
    call c%free()
    call check(.not. m%is_valid(), 'handle invalid after free')

    ! ------------------------------------------------------------------
    ! Sequences (multi-file / transient datasets). The three files below are
    ! deliberately named _1/_2/_10 so the natural-numeric ordering rule is
    ! exercised: a lexicographic sort would put _10 second.
    ! ------------------------------------------------------------------
    call m%create()
    call m%set_points(points)
    call m%add_cell_block('tetra', conn)
    call m%write(prefix//'_seq_1.vtu')
    call m%write(prefix//'_seq_2.vtu')
    call m%write(prefix//'_seq_10.vtu')
    call m%free()

    call seq%open(prefix//'_seq_*.vtu', stat=ierr)
    call check(ierr == 0, 'sequence open')
    call check(seq%count() == 3_int64, 'sequence count')
    call check(index(seq%path(2), '_seq_2.vtu') > 0, 'natural order puts _2 before _10')
    call check(index(seq%path(3), '_seq_10.vtu') > 0, 'natural order puts _10 last')
    call check(seq%time(3) == 10.0_real64, 'time parsed from the filename')
    call check(seq%time_source(3) == 2, 'time source is filename')
    call check(seq%step(1) == 0_int64, 'single-step file has step 0')

    ! read_step hands back an OWNED mesh: freeing it must be right, and the
    ! sequence must stay usable (it caches nothing).
    seq_step = seq%read_step(1, stat=ierr)
    call check(ierr == 0, 'sequence read_step')
    call check(seq_step%num_points() == 5_int64, 'read step has the right points')
    call seq_step%free()
    call check(seq%count() == 3_int64, 'sequence usable after a step was freed')

    call seq%to_timeseries(prefix//'_seq_series.xdmf', stat=ierr)
    call check(ierr == 0, 'sequence fan-in')

    ! Resample onto new times (the filename times are 1, 2, 10). The stem
    ! must not match '_seq_*.vtu' either.
    call seq%resample(prefix//'_rs_{index}.vtu', [1.0_real64, 1.5_real64, 10.0_real64], stat=ierr)
    call check(ierr == 0, 'sequence resample')
    call r%read(prefix//'_rs_1.vtu', stat=ierr)
    call check(ierr == 0, 'resample wrote the blended step')
    call r%free()
    call seq%resample(prefix//'_rs_bad_{index}.vtu', [20.0_real64], stat=ierr)
    call check(ierr /= 0, 'resample outside the range fails without clamp')
    call seq%resample(prefix//'_rs_bad_{index}.vtu', [1.0_real64], method='cubic', stat=ierr)
    call check(ierr /= 0, 'resample rejects an unknown method')

    ! A format that cannot hold a series must fail by name, not truncate.
    call seq%to_timeseries(prefix//'_seq_bad.vtu', stat=ierr, errmsg=msg)
    call check(ierr /= 0, 'fan-in to a non-series format fails')
    call check(index(msg, '{step}') > 0, 'and the message names the remedy')
    call seq%free()
    call check(.not. seq%is_valid(), 'sequence handle invalid after free')

    ! NOTE the fan-out stem: it must NOT match the '_seq_*.vtu' input pattern
    ! above, or a second run in the same build directory would glob its own
    ! previous output back in and the count check would fail.
    call mio_timeseries_to_sequence(prefix//'_seq_series.xdmf', &
                                    prefix//'_fanout_{step}.vtu', stat=ierr)
    call check(ierr == 0, 'sequence fan-out')
    call r%read(prefix//'_fanout_0002.vtu', stat=ierr)
    call check(ierr == 0, 'fan-out wrote the third step')
    call r%free()

    ! ---- ragged (polygon / polyhedron) connectivity ---------------------
    call check_ragged()

    ! ---- regular grids and signed distance -------------------------------
    call check_grids_and_distance()

    ! ---- per-vertex curvature --------------------------------------------
    call check_curvature()
    call check_normals()
    call check_tessellate()
    call check_analysis_editing()
    call check_render(prefix)
    call check_repair_shrinkwrap_sobolev()
    call check_mdpa_side_channel(prefix)
    call check_math_on_meshes(prefix)
    call check_mcp_server()

    if (fails /= 0) then
        write (error_unit, '(a,i0,a)') 'test_fortran_api: ', fails, ' check(s) FAILED'
        error stop 1
    end if
    write (*, '(a)') 'test_fortran_api: all checks passed'

contains

    !> Build a jagged polygon block and a polyhedron block through the module,
    !> read both back, and assert the documented 1-based slice identity. Before
    !> meshio++ 9.15 the C ABI could do neither.
    subroutine check_ragged()
        type(mio_mesh) :: pm
        real(real64) :: pts(3, 5)
        integer(int64) :: row_off(3), poly_nodes(7)
        integer(int64) :: cell_off(3), face_off(8), face_nodes(21)
        integer(int64), allocatable :: g_row(:), g_nodes(:), g_cell(:), g_face(:)
        integer :: ierr2, j

        pts = reshape([0.0_real64, 0.0_real64, 0.0_real64, &
                       1.0_real64, 0.0_real64, 0.0_real64, &
                       1.0_real64, 1.0_real64, 0.0_real64, &
                       0.0_real64, 1.0_real64, 0.0_real64, &
                       2.0_real64, 0.5_real64, 0.0_real64], [3, 5])
        call pm%create()
        call pm%set_points(pts)

        ! A quad then a triangle: 1-based offsets, so cell c spans
        ! nodes(row_off(c) : row_off(c + 1) - 1).
        row_off = [1_int64, 5_int64, 8_int64]
        poly_nodes = [1_int64, 2_int64, 3_int64, 4_int64, 2_int64, 5_int64, 3_int64]
        call pm%add_polygon_block('polygon', row_off, poly_nodes, stat=ierr2)
        call check(ierr2 == 0, 'add_polygon_block succeeds')

        ! A 4-face tetrahedron then a 3-face sliver -- deliberately different
        ! face counts, so cell_offsets carries real information.
        cell_off = [1_int64, 5_int64, 8_int64]
        face_off = [1_int64, 4_int64, 7_int64, 10_int64, 13_int64, 16_int64, 19_int64, 22_int64]
        face_nodes = [1_int64, 2_int64, 3_int64, 1_int64, 4_int64, 2_int64, &
                      2_int64, 4_int64, 3_int64, 3_int64, 4_int64, 1_int64, &
                      2_int64, 3_int64, 5_int64, 3_int64, 4_int64, 5_int64, &
                      4_int64, 2_int64, 5_int64]
        call pm%add_polyhedron_block('polyhedron', cell_off, face_off, face_nodes, stat=ierr2)
        call check(ierr2 == 0, 'add_polyhedron_block succeeds')

        call check(pm%num_cell_blocks() == 2_int64, 'ragged mesh has two blocks')
        call check(pm%cell_block_is_ragged(1), 'polygon block reports ragged')
        call check(.not. pm%cell_block_is_polyhedron(1), 'polygon block is not 2-level')
        call check(pm%cell_block_is_polyhedron(2), 'polyhedron block is 2-level')
        call check(pm%cell_block_num_cells(1) == 2_int64, 'polygon block cell count')
        call check(pm%cell_block_nodes_per_cell(1) == 0_int64, 'ragged nodes_per_cell is 0')

        call pm%get_polygon_block(1, g_row, g_nodes, stat=ierr2)
        call check(ierr2 == 0, 'get_polygon_block succeeds')
        call check(size(g_row) == 3, 'polygon row_offsets has num_cells + 1 entries')
        call check(all(g_row == row_off), 'polygon row_offsets round-trip (1-based)')
        call check(all(g_nodes == poly_nodes), 'polygon nodes round-trip (1-based)')
        ! The documented slice identity, checked rather than described.
        call check(size(g_nodes(g_row(1):g_row(2) - 1)) == 4, 'polygon cell 1 has 4 nodes')
        call check(all(g_nodes(g_row(2):g_row(3) - 1) == [2_int64, 5_int64, 3_int64]), &
                   'polygon cell 2 slices to its own node list')

        call pm%get_polyhedron_block(2, g_cell, g_face, g_nodes, stat=ierr2)
        call check(ierr2 == 0, 'get_polyhedron_block succeeds')
        call check(all(g_cell == cell_off), 'polyhedron cell_offsets round-trip')
        call check(all(g_face == face_off), 'polyhedron face_offsets round-trip')
        call check(all(g_nodes == face_nodes), 'polyhedron nodes round-trip')
        ! Face 1 of cell 2 -- j = cell_offsets(c) + f - 1.
        j = int(g_cell(2))
        call check(all(g_nodes(g_face(j):g_face(j + 1) - 1) == [2_int64, 3_int64, 5_int64]), &
                   'polyhedron cell 2 face 1 slices to its own node list')

        ! Each accessor refuses the other kind by name rather than returning
        ! something wrong.
        call pm%get_polyhedron_block(1, g_cell, g_face, g_nodes, stat=ierr2)
        call check(ierr2 /= 0, 'get_polyhedron_block rejects a 1-level block')
        call pm%get_polygon_block(2, g_row, g_nodes, stat=ierr2)
        call check(ierr2 /= 0, 'get_polygon_block rejects a 2-level block')

        call pm%free()
    end subroutine

    !> grid / voxelize / watertight / sample_distance / distance_to_surface.
    !> The cube's exact SDF is known in closed form, so the distances are
    !> asserted against it rather than against another run of the same code.
    subroutine check_grids_and_distance()
        type(mio_mesh) :: g, cube, vox, field, sdf, kept
        type(mio_surface_quality) :: q
        type(mio_octree_mesh_report) :: omrep
        character(:), allocatable :: omwarn
        real(real64) :: pts(3, 8), query(3, 3), d(3)
        real(real64) :: origin(3), spacing(3)
        integer(int64) :: tri(3, 12), dims(3), occupied, depth, rs_tris, rs_pieces
        integer :: ierr

        ! A lattice from nothing: 2 x 2 x 2 cells means 27 points.
        g = mio_grid([2, 2, 2], stat=ierr)
        call check(ierr == 0, 'grid built')
        call check(g%num_points() == 27_int64, 'grid has 27 points')
        call check(g%num_cell_blocks() == 1_int64, 'grid has one block')
        call g%free()

        ! An empty lattice is a legal request, not an error.
        g = mio_grid([0, 0, 0], stat=ierr)
        call check(ierr == 0, 'an empty grid is not an error')
        call check(g%num_points() == 0_int64, 'an empty grid has no points')
        call g%free()

        ! The parametric generators: a quadratic tetrahedral box, a sphere with a
        ! quad body and triangle caps, and an unknown cell type refused by name.
        g = mio_box(dims=[2, 2, 2], cell_type='tetra', order=2, stat=ierr)
        call check(ierr == 0, 'box built')
        call check(g%num_cell_blocks() == 1_int64, 'box has one block')
        call g%free()
        g = mio_uv_sphere(nu=8, nv=4, cell_type='quad', stat=ierr)
        call check(ierr == 0, 'uv sphere built')
        call check(g%num_cell_blocks() == 2_int64, 'quad sphere has a body and caps')
        call g%free()
        g = mio_icosa_sphere(subdivisions=1, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 42_int64, 'icosa sphere has 42 points')
        call g%free()
        g = mio_reference_cells(types='tetra,wedge', stat=ierr)
        call check(ierr == 0 .and. g%num_cell_blocks() == 2_int64, 'two reference cells')
        call g%free()

        ! The planar domains: counts follow the closed forms, and an annulus
        ! sector keeps its seam apart where a full ring welds it.
        g = mio_reference_triangle(n=3, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 10_int64, 'reference triangle has 10 points')
        call g%free()
        g = mio_ngon(sides=5, rings=2, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 16_int64, 'ngon has 16 points')
        call g%free()
        g = mio_annulus(ntheta=12, nr=3, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 48_int64, 'full annulus welds its seam')
        call g%free()
        g = mio_annulus(ntheta=6, nr=2, angle=1.5707963267948966d0, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 21_int64, 'annulus sector keeps its seam')
        call g%free()
        g = mio_lshape(n=3, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 40_int64, 'lshape has 40 points')
        call g%free()
        g = mio_plate_with_hole(nt=3, nr=2, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 36_int64, 'plate has 36 points')
        call g%free()
        g = mio_honeycomb(dims=[3, 2], stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 22_int64, 'honeycomb has 22 points')
        call g%free()
        g = mio_line(n=4, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 5_int64, 'line has 5 points')
        call g%free()
        g = mio_circle(n=6, order=2, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 12_int64, 'circle has 12 points')
        call g%free()
        g = mio_helix(n=10, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 11_int64, 'helix has 11 points')
        call g%free()
        g = mio_sphere_points(n=7, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 7_int64, 'sphere_points has 7 points')
        call g%free()
        ! An oriented cloud on a sphere reconstructs as one closed piece.
        g = mio_sphere_points(n=800, stat=ierr)
        kept = g%reconstruct_surface(num_triangles=rs_tris, num_components=rs_pieces, stat=ierr)
        call check(ierr == 0, 'reconstruct_surface succeeded')
        call check(rs_tris > 0_int64 .and. rs_pieces == 1_int64, 'the sphere is one piece')
        call kept%free()
        kept = g%reconstruct_surface(method='screened_poisson', depth=6, num_components=rs_pieces, &
                                     stat=ierr)
        call check(ierr == 0 .and. rs_pieces == 1_int64, 'screened Poisson closes the sphere')
        call kept%free()
        kept = g%reconstruct_surface(method='ball_pivoting', num_triangles=rs_tris, stat=ierr)
        call check(ierr == 0 .and. rs_tris > 0_int64, 'ball pivoting joins the samples')
        call check(kept%num_points() == 800_int64, 'ball pivoting keeps the samples')
        call kept%free()
        kept = g%reconstruct_surface(method='poisson', stat=ierr)
        call check(ierr /= 0, 'reconstruct_surface refuses an unknown method')
        call g%free()
        g = mio_box_points(n=7, seed=3_int64, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 7_int64, 'box_points has 7 points')
        call g%free()
        g = mio_tetra_sphere(subdivisions=1, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 10_int64, 'tetra_sphere has 10 points')
        call g%free()
        g = mio_octa_sphere(subdivisions=1, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 18_int64, 'octa_sphere has 18 points')
        call g%free()
        g = mio_cube_sphere(n=2, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 26_int64, 'cube_sphere has 26 points')
        call g%free()
        g = mio_geo_sphere(n=2, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 42_int64, 'geo_sphere has 42 points')
        call g%free()
        g = mio_torus(nu=6, nv=4, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 24_int64, 'torus has 24 points')
        call g%free()
        g = mio_moebius(nu=6, nv=2, num_twists=1, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 18_int64, 'moebius has 18 points')
        call g%free()
        g = mio_tube(ntheta=6, nz=2, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 18_int64, 'tube has 18 points')
        call g%free()
        g = mio_cone(ntheta=6, nz=2, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 20_int64, 'cone has 20 points')
        call g%free()
        g = mio_capsule(ntheta=6, nz=1, ncap=2, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 26_int64, 'capsule has 26 points')
        call g%free()
        g = mio_box_surface(dims=[1, 2, 3], stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 24_int64, 'box_surface has 24 points')
        call g%free()
        g = mio_platonic(name='dodecahedron', stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 20_int64, 'platonic has 20 points')
        call g%free()
        g = mio_ball(n=1, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 27_int64, 'ball has 27 points')
        call g%free()
        g = mio_spherical_shell(n=2, nr=1, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 52_int64, 'spherical_shell has 52 points')
        call g%free()
        g = mio_pipe(ntheta=6, nr=1, nz=2, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 36_int64, 'pipe has 36 points')
        call g%free()
        g = mio_fichera(n=1, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 26_int64, 'fichera has 26 points')
        call g%free()
        g = mio_solid_torus(n=2, nu=5, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 45_int64, 'solid_torus has 45 points')
        call g%free()
        g = mio_box(order=2, complete=.true., stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 27_int64, 'box has 27 points')
        call g%free()
        g = mio_ball(n=1, order=3, stat=ierr)
        call check(ierr == 0 .and. g%num_points() == 343_int64, 'ball has 343 points')
        call g%free()
        g = mio_platonic(name='sphere', stat=ierr)
        call check(ierr /= 0, 'an unknown platonic solid is an error')
        g = mio_plate_with_hole(radius=0.9d0, stat=ierr)
        call check(ierr /= 0, 'a hole as large as the plate is an error')
        g = mio_box(cell_type='blob', stat=ierr)
        call check(ierr /= 0, 'an unknown cell type is an error')

        ! Roadmap 16: rails, sections, sheets and curved cells.
        block
            type(mio_mesh) :: rect, top, boxm, out
            type(mio_sweep_path_report) :: srep
            type(mio_loft_report) :: lrep
            type(mio_clean_quads_report) :: qrep
            type(mio_pillow_hex_report) :: prep
            type(mio_check_curved_jacobian_report) :: crep
            type(mio_untangle_curved_report) :: urep
            logical, allocatable :: keep(:)
            character(:), allocatable :: msg
            rect = mio_rectangle(dims=[3, 2], stat=ierr)
            out = rect%sweep_path(rail_points=reshape([0.0_real64, 0.0_real64, 0.0_real64, &
                                                       0.0_real64, 0.0_real64, 2.0_real64], &
                                                      [3, 2]), &
                                  subdivisions=1, report=srep, stat=ierr, errmsg=msg)
            call check(ierr == 0 .and. srep%num_hexahedra == 12_int64 .and. &
                       srep%length == 2.0_real64, 'sweep_path follows a rail')
            if (ierr == 0) call out%free()
            out = rect%sweep_path(stat=ierr, errmsg=msg)
            call check(ierr /= 0, 'sweep_path needs a rail')
            top = mio_rectangle(dims=[3, 2], origin=[0.0_real64, 0.0_real64, 1.0_real64], &
                                stat=ierr)
            out = mio_loft([rect, top], subdivisions_per_span=2, report=lrep, stat=ierr)
            call check(ierr == 0 .and. lrep%num_layers == 2_int64, 'loft joins two sections')
            if (ierr == 0) call out%free()
            out = mio_loft([rect, top], interpolation='cubic', stat=ierr, errmsg=msg)
            call check(ierr /= 0 .and. index(msg, 'interpolation') > 0, 'loft checks its curve')
            call top%free()
            out = rect%clean_quads(report=qrep, stat=ierr)
            call check(ierr == 0 .and. qrep%num_doublets == 0_int64 .and. &
                       qrep%min_quality_after == 1.0_real64, 'clean_quads leaves a grid')
            if (ierr == 0) call out%free()
            out = rect%sweep_hex(stat=ierr, errmsg=msg)
            call check(ierr /= 0 .and. index(msg, 'source') > 0, 'sweep_hex needs its caps')
            call rect%free()
            boxm = mio_box(dims=[3, 3, 3], stat=ierr)
            out = boxm%pillow_hex(report=prep, stat=ierr)
            call check(ierr == 0 .and. prep%num_pillows == 54_int64 .and. &
                       prep%num_multi_face_after == 0_int64, 'pillow_hex adds a sheet')
            if (ierr == 0) call out%free()
            call boxm%free()
            boxm = mio_box(dims=[2, 2, 2], cell_type='tetra', order=2, stat=ierr)
            out = boxm%check_curved_jacobian(report=crep, stat=ierr)
            call check(ierr == 0 .and. crep%num_valid == 48_int64, 'straight cells are valid')
            if (ierr == 0) call out%free()
            allocate (keep(boxm%num_points()))
            keep = .true.
            out = boxm%untangle_curved(frozen=keep, report=urep, stat=ierr)
            call check(ierr == 0 .and. urep%num_invalid_after == 0_int64 .and. &
                       urep%num_moved == 0_int64, 'untangle_curved leaves valid cells')
            if (ierr == 0) call out%free()
            call boxm%free()
        end block

        ! Roadmap 3.1.2, 3.1.3, 3.2.5: sweeps of a rectangle, a reflected box.
        block
            type(mio_mesh) :: rect, swept, boxm
            type(mio_sweep_report) :: srep
            type(mio_mirror_report) :: mrep
            integer(int64) :: ninv
            character(:), allocatable :: msg
            rect = mio_rectangle(dims=[3, 2], stat=ierr)
            call check(ierr == 0, 'rectangle for the sweeps built')
            swept = mio_extrude(rect, num_layers=4, report=srep, stat=ierr, errmsg=msg)
            call check(ierr == 0 .and. srep%num_hexahedra == 24_int64, 'extrude gives hexahedra')
            if (ierr == 0) call swept%free()
            swept = mio_extrude(rect, offsets=[0.25_real64, 1.0_real64], report=srep, stat=ierr)
            call check(ierr == 0 .and. srep%num_cells == 12_int64, 'extrude takes offsets')
            if (ierr == 0) call swept%free()
            swept = mio_extrude(rect, direction=[0.0_real64, 1.0_real64, 0.0_real64], &
                                stat=ierr, errmsg=msg)
            call check(ierr /= 0 .and. index(msg, 'parallel') > 0, &
                       'extrude refuses a direction in the faces'' plane')
            swept = mio_revolve(rect, num_layers=8, report=srep, stat=ierr, errmsg=msg)
            call check(ierr == 0 .and. srep%full == 1 .and. srep%num_on_axis == 3_int64 .and. &
                       srep%num_wedges == 16_int64, 'revolve closes a full turn')
            if (ierr == 0) call swept%free()
            call rect%free()
            boxm = mio_box(dims=[2, 2, 2], cell_type='tetra', stat=ierr)
            swept = mio_mirror(boxm, report=mrep, stat=ierr, errmsg=msg)
            call check(ierr == 0 .and. mrep%num_flipped_cells == 48_int64, 'mirror flips the box')
            if (ierr == 0) then
                call swept%quality_counts(num_inverted=ninv)
                call check(ninv == 0_int64, 'mirror leaves no cell inverted')
                call swept%free()
            end if
            swept = mio_mirror(boxm, keep_original=.true., report=mrep, stat=ierr)
            call check(ierr == 0 .and. mrep%num_points_on_plane == 9_int64, &
                       'mirror welds the plane')
            if (ierr == 0) call swept%free()
            swept = mio_mirror(boxm, normal=[0.0_real64, 0.0_real64, 0.0_real64], stat=ierr)
            call check(ierr /= 0, 'mirror refuses a zero normal')
            call boxm%free()
        end block

        ! find_intersections and thickness (roadmap 3.1.2, 3.1.4).
        block
            type(mio_mesh) :: sa, sb, flagged, segs, thick
            type(mio_find_intersections_report) :: frep
            type(mio_thickness_report) :: trep
            integer(int64), allocatable :: pairs(:, :)
            sa = mio_icosa_sphere(subdivisions=3, stat=ierr)
            sb = mio_icosa_sphere(subdivisions=3, center=[1.0_real64, 0.0_real64, 0.0_real64], &
                                  stat=ierr)
            flagged = mio_find_intersections(sa, report=frep, stat=ierr)
            call check(ierr == 0 .and. frep%clean == 1, 'one sphere does not intersect itself')
            if (ierr == 0) call flagged%free()
            flagged = mio_find_intersections(sa, other=sb, segments=segs, pairs=pairs, &
                                             report=frep, stat=ierr)
            call check(ierr == 0 .and. frep%num_pairs > 0 .and. &
                       size(pairs, 2) == frep%num_pairs, 'two spheres interpenetrate')
            if (ierr == 0) then
                call segs%free()
                call flagged%free()
            end if
            thick = mio_thickness(sa, report=trep, stat=ierr)
            call check(ierr == 0 .and. trep%num_missed == 0_int64 .and. &
                       abs(trep%min - 2.0_real64) < 0.05_real64, 'a sphere is two thick')
            if (ierr == 0) call thick%free()
            thick = mio_thickness(sa, direction='sideways', stat=ierr)
            call check(ierr /= 0, 'thickness refuses an unknown direction')
            thick = mio_thickness(sa, method='sphere', two_sided=.true., report=trep, stat=ierr)
            call check(ierr == 0 .and. trep%method == 1 .and. trep%p2 <= trep%p95, &
                       'thickness by the sphere method')
            if (ierr == 0) call thick%free()
            thick = mio_thickness(sa, method='laser', stat=ierr)
            call check(ierr /= 0, 'thickness refuses an unknown method')
            ! Chained sections (roadmap 7.6.1).
            thick = sa%slice([0.0_real64, 0.0_real64, 0.1_real64], &
                             [0.0_real64, 0.0_real64, 1.0_real64], chain=.true., stat=ierr)
            call check(ierr == 0, 'a chained slice of the sphere')
            if (ierr == 0) call thick%free()
            thick = mio_sections(sa, [0.0_real64, 0.0_real64, 1.0_real64], &
                                 [-0.5_real64, 0.5_real64], stat=ierr)
            call check(ierr == 0, 'sections of the sphere')
            if (ierr == 0) call thick%free()
            block
                type(mio_mesh) :: sec, sk
                type(mio_fit_curves_report) :: frep
                type(mio_sketch_piece) :: piece
                type(mio_silhouette_report) :: srep
                sec = sa%slice([0.0_real64, 0.0_real64, 0.1_real64], &
                               [0.0_real64, 0.0_real64, 1.0_real64], chain=.true., stat=ierr)
                sk = mio_fit_curves(sec, report=frep, stat=ierr)
                call check(ierr == 0 .and. frep%num_circles == 1_int64, &
                           'fit_curves finds the circle')
                call mio_fit_curves_piece(1, piece, stat=ierr)
                call check(ierr == 0 .and. piece%type == 3, 'the first piece is a circle')
                call sk%free()
                sk = mio_silhouette(sa, clearance=0.05_real64, report=srep, stat=ierr)
                call check(ierr == 0 .and. srep%num_loops == 1_int64 .and. &
                           srep%num_holes == 0_int64, 'silhouette outlines the sphere')
                call sk%free()
                call sec%free()
            end block
            call sb%free()
            call sa%free()
        end block

        ! deviation (roadmap 7.4.1, 7.4.2).
        block
            type(mio_mesh) :: ref, scan, dev
            type(mio_deviation_report) :: drep
            real(real64) :: sphere(10)
            ref = mio_icosa_sphere(subdivisions=3, stat=ierr)
            scan = mio_icosa_sphere(radius=1.01_real64, subdivisions=3, stat=ierr)
            dev = mio_deviation(scan, ref, tolerance=0.02_real64, report=drep, stat=ierr)
            call check(ierr == 0 .and. abs(drep%mean - 0.01_real64) < 1e-9_real64 .and. &
                       drep%share_within == 1.0_real64, 'deviation of an offset sphere')
            if (ierr == 0) call dev%free()
            sphere = 0.0_real64
            sphere(7) = 1.0_real64
            dev = mio_deviation_primitive(scan, 2, sphere, report=drep, stat=ierr)
            call check(ierr == 0 .and. abs(drep%mean - 0.01_real64) < 1e-12_real64, &
                       'deviation from a sphere primitive')
            if (ierr == 0) call dev%free()
            dev = mio_deviation(scan, ref, bins=0, stat=ierr)
            call check(ierr /= 0, 'deviation refuses zero bins')
            block
                type(mio_mesh) :: measured, regs
                type(mio_deviation_regions_report) :: rrep
                type(mio_deviation_region_info) :: info
                integer :: ist
                measured = mio_deviation(scan, ref, stat=ierr)
                regs = mio_deviation_regions(measured, 0.005_real64, report=rrep, stat=ierr)
                call check(ierr == 0 .and. rrep%num_excess == 1_int64 .and. &
                           rrep%num_missing == 0_int64, 'one excess region on an offset sphere')
                info = mio_deviation_region(1, stat=ist)
                call check(ist == 0 .and. info%sign == 1_int64, 'the region is excess material')
                block
                    type(mio_mesh) :: big, coloured
                    type(mio_exaggerate_report) :: erep
                    type(mio_colorize_report) :: crep
                    big = mio_exaggerate(measured, scale=20.0_real64, report=erep, stat=ierr)
                    call check(ierr == 0 .and. erep%num_moved > 0_int64, 'exaggerate moves points')
                    if (ierr == 0) call big%free()
                    coloured = mio_colorize(measured, 'deviation:distance', steps=4, &
                                            report=crep, stat=ierr)
                    call check(ierr == 0 .and. crep%location == 0, 'colorize colours the points')
                    if (ierr == 0) call coloured%free()
                end block
                if (ierr == 0) call regs%free()
                call measured%free()
            end block
            call scan%free()
            call ref%free()
        end block

        ! The unit cube as a closed, outward-wound triangle surface.
        pts = reshape([0d0, 0d0, 0d0, 1d0, 0d0, 0d0, 1d0, 1d0, 0d0, 0d0, 1d0, 0d0, &
                       0d0, 0d0, 1d0, 1d0, 0d0, 1d0, 1d0, 1d0, 1d0, 0d0, 1d0, 1d0], [3, 8])
        tri = reshape([1_int64, 3_int64, 2_int64, 1_int64, 4_int64, 3_int64, &
                       5_int64, 6_int64, 7_int64, 5_int64, 7_int64, 8_int64, &
                       1_int64, 2_int64, 6_int64, 1_int64, 6_int64, 5_int64, &
                       2_int64, 3_int64, 7_int64, 2_int64, 7_int64, 6_int64, &
                       3_int64, 4_int64, 8_int64, 3_int64, 8_int64, 7_int64, &
                       4_int64, 1_int64, 5_int64, 4_int64, 5_int64, 8_int64], [3, 12])
        call cube%create()
        call cube%set_points(pts, stat=ierr)
        call check(ierr == 0, 'cube points set')
        call cube%add_cell_block('triangle', tri, stat=ierr)
        call check(ierr == 0, 'cube triangles set')

        q = cube%watertight_check(stat=ierr)
        call check(ierr == 0, 'watertight check ran')
        call check(q%watertight /= 0, 'the cube is watertight')
        call check(q%boundary_edges == 0_int64, 'the cube has no boundary edges')

        vox = cube%voxelize(resolution=[4, 4, 4], dims=dims, origin=origin, &
                            spacing=spacing, num_occupied=occupied, stat=ierr)
        call check(ierr == 0, 'voxelize ran')
        call check(occupied == 64_int64, 'voxelize all kept 64 cells')
        call check(dims(1) == 4_int64, 'voxelize reported the cell counts')
        call check(abs(spacing(1) - 0.25d0) < 1d-12, 'voxelize reported the cell size')
        call check(abs(origin(1)) < 1d-12, 'voxelize reported the origin')
        call vox%free()

        vox = cube%voxelize(resolution=[5, 5, 5], &
                            bounds=[-0.5d0, -0.5d0, -0.5d0, 1.5d0, 1.5d0, 1.5d0], &
                            fill='inside', watertight_check='off', &
                            num_occupied=occupied, stat=ierr)
        call check(ierr == 0, 'voxelize inside ran')
        call check(occupied == 27_int64, 'voxelize inside kept the 27 interior cells')
        call vox%free()

        ! An octree around the cube: fine only where the cube's skin is.
        vox = cube%octree(max_level=3_int64, &
                          bounds=[-0.5d0, -0.5d0, -0.5d0, 1.5d0, 1.5d0, 1.5d0], &
                          fill='inside', watertight_check='off', &
                          num_leaves=occupied, finest_level=depth, stat=ierr)
        call check(ierr == 0, 'octree ran')
        call check(occupied > 0_int64, 'octree inside kept leaves')
        call check(depth == 3_int64, 'octree reached its finest level')
        call vox%free()
        vox = cube%octree(balance='diagonal', stat=ierr)
        call check(ierr /= 0, 'an unknown balance is refused')
        vox = cube%octree(max_level=3_int64, transition='templates', &
                          bounds=[-0.5d0, -0.5d0, -0.5d0, 1.5d0, 1.5d0, 1.5d0], &
                          num_leaves=occupied, stat=ierr)
        call check(ierr == 0, 'octree with the templates transition ran')
        call vox%free()
        vox = cube%octree(transition='wedges', stat=ierr)
        call check(ierr /= 0, 'an unknown transition is refused')

        ! octree_mesh: graded tetrahedra inside the cube, then its castellated
        ! leaves; an unknown option string fails by name.
        vox = cube%octree_mesh(max_size=0.5d0, min_size=0.125d0, report=omrep, &
                               warnings=omwarn, stat=ierr)
        call check(ierr == 0, 'octree_mesh ran')
        call check(vox%cell_block_type(1) == 'tetra', 'octree_mesh produced tetrahedra')
        call check(omrep%output == 1, 'octree_mesh reported the tet output')
        call check(omrep%num_tetrahedra > 0_int64, 'octree_mesh counted its tetrahedra')
        call check(omrep%num_inverted == 0_int64, 'octree_mesh inverted nothing')
        call check(allocated(omwarn), 'octree_mesh returned its warnings')
        call check((len(omwarn) == 0) .eqv. (omrep%num_warnings == 0_int64), &
                   'octree_mesh warnings agree with the report')
        call vox%free()
        vox = cube%octree_mesh(output='castellated', max_size=0.5d0, min_size=0.125d0, &
                               report=omrep, stat=ierr)
        call check(ierr == 0, 'castellated octree_mesh ran')
        call check(vox%cell_block_type(1) == 'hexahedron', 'castellated output is hexahedra')
        call check(omrep%num_hexahedra > 0_int64, 'castellated output counted hexahedra')
        call vox%free()
        ! A max_level too coarse for min_size is a warning.
        vox = cube%octree_mesh(max_size=0.5d0, min_size=0.125d0, max_level=1_int64, &
                               report=omrep, warnings=omwarn, stat=ierr)
        call check(ierr == 0, 'coarse octree_mesh ran')
        call check(omrep%num_warnings == 1_int64, 'a coarse max_level warns once')
        call check(index(omwarn, 'coarsens min_size') > 0, 'the warning text came back')
        call vox%free()
        vox = cube%octree_mesh(output='prisms', stat=ierr)
        call check(ierr /= 0, 'an unknown octree_mesh output is refused')
        vox = cube%octree_mesh(fill='surface', stat=ierr)
        call check(ierr /= 0, 'an unknown octree_mesh fill is refused')

        ! An unknown fill fails by name rather than silently defaulting.
        vox = cube%voxelize(resolution=[2, 2, 2], fill='solid', stat=ierr)
        call check(ierr /= 0, 'an unknown fill is refused')

        ! 2-D pixels in an explicit plane; an unknown plane is refused.
        vox = cube%voxelize(resolution=[4, 2, 0], plane='yz', dims=dims, stat=ierr)
        call check(ierr == 0, 'voxelize took a plane')
        call check(dims(3) == 1_int64, 'voxelize in a plane is one cell thick')
        call vox%free()
        vox = cube%voxelize(resolution=[4, 2, 0], plane='uv', stat=ierr)
        call check(ierr /= 0, 'an unknown plane is refused')

        ! The centre is 0.5 inside; the other two are 1.0 outside.
        query = reshape([0.5d0, 0.5d0, 0.5d0, 2d0, 0.5d0, 0.5d0, -1d0, 0.5d0, 0.5d0], [3, 3])
        d = cube%sample_distance(query, watertight_check='off', stat=ierr)
        call check(ierr == 0, 'sample_distance ran')
        call check(abs(d(1) + 0.5d0) < 1d-12, 'the cube centre is 0.5 inside')
        call check(abs(d(2) - 1d0) < 1d-12, 'a point 1 unit out reads +1')
        call check(abs(d(3) - 1d0) < 1d-12, 'the other side reads +1 too')

        g = mio_grid([2, 2, 2], origin=[-0.5d0, -0.5d0, -0.5d0], &
                     spacing=[1d0, 1d0, 1d0], stat=ierr)
        call check(ierr == 0, 'query grid built')
        field = g%distance_to_surface(cube, watertight_check='off', stat=ierr)
        call check(ierr == 0, 'distance_to_surface ran')
        call check(field%num_point_data() == 1_int64, 'sdf:distance was attached')
        call field%free()
        call g%free()

        ! compute_sdf: the grid and the field in one call.
        sdf = cube%compute_sdf(resolution=[4, 4, 4], watertight_check='off', &
                               dims=dims, origin=origin, spacing=spacing, depth=depth, &
                               stat=ierr)
        call check(ierr == 0, 'compute_sdf voxel ran')
        call check(dims(1) == 4_int64, 'compute_sdf reported the root cell counts')
        call check(depth == 0_int64, 'a voxel grid has no octree depth')
        call check(sdf%num_point_data() == 1_int64, 'sdf:distance was attached')
        call check(sdf%cell_block_num_cells(1) == 64_int64, 'compute_sdf built 4^3 cells')
        call sdf%free()

        ! The octree refines only near the surface: more than the root, far less
        ! than the uniform grid of the same finest resolution.
        sdf = cube%compute_sdf(structure='octree', root_resolution=4_int64, &
                               max_depth=2_int64, watertight_check='off', &
                               depth=depth, stat=ierr)
        call check(ierr == 0, 'compute_sdf octree ran')
        call check(depth == 2_int64, 'the octree ran two passes')
        call check(sdf%cell_block_num_cells(1) > 64_int64, 'the octree refined')
        call check(sdf%cell_block_num_cells(1) < 4096_int64, 'the octree is not uniform')
        call sdf%free()

        ! resolution/cell_size size a voxel grid; an octree's finest cell is
        ! already determined, so passing one is an error, not a preference.
        sdf = cube%compute_sdf(structure='octree', resolution=[4, 4, 4], stat=ierr)
        call check(ierr /= 0, 'octree refuses a voxel sizing')

        ! The predicate crop, composed with the distance field: the inside.
        g = mio_grid([4, 4, 4], origin=[-0.5d0, -0.5d0, -0.5d0], &
                     spacing=[0.5d0, 0.5d0, 0.5d0], stat=ierr)
        field = g%distance_to_surface(cube, location='center', watertight_check='off', &
                                      stat=ierr)
        call check(ierr == 0, 'cell-centred distance ran')
        kept = field%crop_predicate('sdf:distance', compare='<', value=0.0d0, stat=ierr)
        call check(ierr == 0, 'crop_predicate ran')
        call check(kept%cell_block_num_cells(1) == 8_int64, &
                   'the eight cells inside the unit cube were kept')
        call kept%free()
        ! An unknown array fails by name rather than keeping everything.
        kept = field%crop_predicate('nope', stat=ierr)
        call check(ierr /= 0, 'crop_predicate refuses an unknown array')
        call field%free()
        call g%free()
        call cube%free()
    end subroutine

    subroutine check_curvature()
        type(mio_mesh) :: oct, curv, bad
        integer(int64) :: nb, ni, nd, incons
        real(real64) :: defect
        logical :: wt
        integer :: ierr
        real(real64) :: oct_points(3, 6)
        integer(int64) :: oct_conn(3, 8)

        ! A regular octahedron: the smallest closed, consistently wound
        ! triangle surface, so Gauss-Bonnet applies exactly.
        oct_points = reshape([ 1.0_real64,  0.0_real64,  0.0_real64, &
                              -1.0_real64,  0.0_real64,  0.0_real64, &
                               0.0_real64,  1.0_real64,  0.0_real64, &
                               0.0_real64, -1.0_real64,  0.0_real64, &
                               0.0_real64,  0.0_real64,  1.0_real64, &
                               0.0_real64,  0.0_real64, -1.0_real64], [3, 6])
        oct_conn = reshape([1_int64, 3_int64, 5_int64, &
                            3_int64, 2_int64, 5_int64, &
                            2_int64, 4_int64, 5_int64, &
                            4_int64, 1_int64, 5_int64, &
                            3_int64, 1_int64, 6_int64, &
                            2_int64, 3_int64, 6_int64, &
                            4_int64, 2_int64, 6_int64, &
                            1_int64, 4_int64, 6_int64], [3, 8])
        call oct%create()
        call oct%set_points(oct_points)
        call oct%add_cell_block('triangle', oct_conn)

        curv = oct%curvature(record_principal=.true., num_boundary=nb, &
                             num_isolated=ni, num_degenerate=nd, &
                             total_angle_defect=defect, inconsistent_pairs=incons, &
                             watertight=wt, stat=ierr)
        call check(ierr == 0, 'curvature succeeded')
        ! The tessellation-independent oracle: on a closed surface the angle
        ! defects sum to 2*pi*chi, which is 4*pi for anything sphere-like.
        call check(abs(defect - 4.0_real64*3.141592653589793_real64) < 1.0e-12_real64, &
                   'curvature satisfies Gauss-Bonnet on a closed surface')
        call check(nb == 0_int64, 'a closed surface has no boundary vertices')
        call check(ni == 0_int64, 'no isolated vertices')
        call check(nd == 0_int64, 'no degenerate triangles')
        call check(incons == 0_int64, 'the octahedron is consistently wound')
        call check(wt, 'the octahedron is watertight')
        call check(curv%num_points() == 6_int64, 'curvature is a pure data step')
        call check(curv%num_point_data() >= 3_int64, 'curvature attached its arrays')
        call curv%free()

        ! An unknown dual area is refused by name rather than silently defaulted.
        bad = oct%curvature(dual_area='nope', stat=ierr)
        call check(ierr /= 0, 'curvature rejects an unknown dual area')
        call oct%free()
    end subroutine

    subroutine check_normals()
        type(mio_mesh) :: sq, out, bad
        integer(int64) :: nadd, nsplit, niso
        integer :: ierr
        real(real64) :: cube_points(3, 8)
        integer(int64) :: cube_conn(4, 6)

        ! A unit cube of six outward-wound quads over 8 points.
        cube_points = reshape([0.0_real64, 0.0_real64, 0.0_real64, &
                               1.0_real64, 0.0_real64, 0.0_real64, &
                               1.0_real64, 1.0_real64, 0.0_real64, &
                               0.0_real64, 1.0_real64, 0.0_real64, &
                               0.0_real64, 0.0_real64, 1.0_real64, &
                               1.0_real64, 0.0_real64, 1.0_real64, &
                               1.0_real64, 1.0_real64, 1.0_real64, &
                               0.0_real64, 1.0_real64, 1.0_real64], [3, 8])
        cube_conn = reshape([1_int64, 4_int64, 3_int64, 2_int64, &
                             5_int64, 6_int64, 7_int64, 8_int64, &
                             1_int64, 2_int64, 6_int64, 5_int64, &
                             4_int64, 8_int64, 7_int64, 3_int64, &
                             1_int64, 5_int64, 8_int64, 4_int64, &
                             2_int64, 3_int64, 7_int64, 6_int64], [4, 6])
        call sq%create()
        call sq%set_points(cube_points)
        call sq%add_cell_block('quad', cube_conn)

        ! No split: one smooth normal per point, the cube unchanged.
        out = sq%normals(stat=ierr)
        call check(ierr == 0, 'normals succeeded')
        call check(out%num_points() == 8_int64, 'unsplit normals add no points')
        call out%free()

        ! Split at 30 degrees: 8 points become 24, every one on a face.
        out = sq%normals(split_angle=30.0_real64, num_added_points=nadd, &
                         num_split_points=nsplit, num_isolated=niso, stat=ierr)
        call check(ierr == 0, 'split normals succeeded')
        call check(out%num_points() == 24_int64, 'a split cube has 24 points')
        call check(nadd == 16_int64, 'a split cube adds 16 points')
        call check(nsplit == 8_int64, 'every cube corner was split')
        call check(niso == 0_int64, 'no isolated points')
        call check(out%num_point_data() >= 1_int64, 'normals attached')
        call out%free()

        ! Unknown weight and out-of-range split angle are refused.
        bad = sq%normals(weight='nope', stat=ierr)
        call check(ierr /= 0, 'normals rejects an unknown weight')
        bad = sq%normals(split_angle=270.0_real64, stat=ierr)
        call check(ierr /= 0, 'normals rejects a split angle above 180')
        call sq%free()
    end subroutine

    !> Tessellate one straight-sided tetra10: the default two levels give the
    !> 35-point, 64-tetra lattice with every facet used once or twice.
    subroutine check_tessellate()
        type(mio_mesh) :: t10, out, bad
        integer(int64) :: ncurved, npts, ncells, nbound, ninner, nbad
        integer :: ierr
        real(real64) :: pts(3, 10)
        integer(int64) :: conn(10, 1)

        pts = reshape([0.0_real64, 0.0_real64, 0.0_real64, &
                       1.0_real64, 0.0_real64, 0.0_real64, &
                       0.0_real64, 1.0_real64, 0.0_real64, &
                       0.0_real64, 0.0_real64, 1.0_real64, &
                       0.5_real64, 0.0_real64, 0.0_real64, &
                       0.5_real64, 0.5_real64, 0.0_real64, &
                       0.0_real64, 0.5_real64, 0.0_real64, &
                       0.0_real64, 0.0_real64, 0.5_real64, &
                       0.5_real64, 0.0_real64, 0.5_real64, &
                       0.0_real64, 0.5_real64, 0.5_real64], [3, 10])
        conn = reshape([1_int64, 2_int64, 3_int64, 4_int64, 5_int64, &
                        6_int64, 7_int64, 8_int64, 9_int64, 10_int64], [10, 1])
        call t10%create()
        call t10%set_points(pts)
        call t10%add_cell_block('tetra10', conn)

        out = t10%tessellate(num_curved_source_cells=ncurved, num_points=npts, &
                             num_cells=ncells, num_boundary_facets=nbound, &
                             num_interior_facets=ninner, num_facets_with_bad_count=nbad, &
                             stat=ierr)
        call check(ierr == 0, 'tessellate succeeded')
        call check(ncurved == 1_int64, 'tessellate counts one curved cell')
        call check(npts == 35_int64 .and. out%num_points() == 35_int64, &
                   'a twice-split tetra10 has 35 points')
        call check(ncells == 64_int64, 'a twice-split tetra10 has 64 tetras')
        call check(nbound == 64_int64 .and. ninner == 96_int64, 'tessellate facet counts')
        call check(nbad == 0_int64, 'tessellate is conforming')
        call check(out%num_point_data() == 1_int64, 'tessellate adds source_point')
        call check(out%point_data_name(1) == 'tessellate:source_point', &
                   'tessellate:source_point attached')
        call out%free()

        out = t10%tessellate(levels=1_int64, record_stencil=.true., num_cells=ncells, &
                             stat=ierr)
        call check(ierr == 0 .and. ncells == 8_int64, 'one level splits into 8 tetras')
        call check(out%num_point_data() == 3_int64, 'record_stencil adds stencil and weights')
        call out%free()

        bad = t10%tessellate(levels=-1_int64, stat=ierr)
        call check(ierr /= 0, 'tessellate rejects negative levels')
        call t10%free()
    end subroutine

    subroutine check_analysis_editing()
        type(mio_mesh) :: sq, other, edges, edited, bad, seg, fitted, solid, refined_mesh
        integer(int64) :: nfeat, nbound, nfixed, npatch, nplane, nfaces
        integer(int64) :: nrsplit, nrmerge
        real(real64) :: explained
        logical :: was_refined, was_closed, was_kept
        integer(int64) :: nsnapped, nkin
        real(real64) :: hmax, hrms
        integer(int64) :: nsplit, nfillet, nhelical, nvarfillet, nblend, nrounded
        integer(int64) :: nvertex, nchamfer, nconic, ntapered, nvarpitch
        logical :: cad_valid, used_native
        character(:), allocatable :: msg
        integer(int64), allocatable :: s_ids(:), m_ids(:)
        integer(int64), allocatable :: g_ptr(:), g_idx(:), ms_world(:, :)
        type(mio_multiscale_level), allocatable :: ms_levels(:)
        integer(int64) :: g_nv, g_ne, g_md
        type(mio_mesh) :: square, dist, atlas, kite
        type(mio_intrinsic_delaunay_report) :: k_rep
        integer(int64), allocatable :: k_ptr(:), k_col(:)
        real(real64), allocatable :: k_val(:), k_val2(:), k_mass(:)
        integer(int64) :: k_rows, k_cols
        real(real64) :: g_far, p_stretch
        integer(int64) :: p_charts, p_flipped
        real(real64) :: g_matrix(4, 4)
        logical :: g_ok
        integer :: ierr
        real(real64) :: cube_points(3, 8), d, ab, mass
        type(mio_mass_entry) :: mtotal
        character(:), allocatable :: mkind
        logical :: passed
        integer(int64) :: nchecks
        character(:), allocatable :: text
        integer(int64) :: cube_conn(4, 6)

        cube_points = reshape([0.0_real64, 0.0_real64, 0.0_real64, &
                               1.0_real64, 0.0_real64, 0.0_real64, &
                               1.0_real64, 1.0_real64, 0.0_real64, &
                               0.0_real64, 1.0_real64, 0.0_real64, &
                               0.0_real64, 0.0_real64, 1.0_real64, &
                               1.0_real64, 0.0_real64, 1.0_real64, &
                               1.0_real64, 1.0_real64, 1.0_real64, &
                               0.0_real64, 1.0_real64, 1.0_real64], [3, 8])
        cube_conn = reshape([1_int64, 4_int64, 3_int64, 2_int64, &
                             5_int64, 6_int64, 7_int64, 8_int64, &
                             1_int64, 2_int64, 6_int64, 5_int64, &
                             4_int64, 8_int64, 7_int64, 3_int64, &
                             1_int64, 5_int64, 8_int64, 4_int64, &
                             2_int64, 3_int64, 7_int64, 6_int64], [4, 6])
        call sq%create()
        call sq%set_points(cube_points)
        call sq%add_cell_block('quad', cube_conn)

        ! Feature edges: the 12 edges of the cube.
        edges = sq%feature_edges(num_feature=nfeat, num_boundary=nbound, stat=ierr)
        call check(ierr == 0, 'feature_edges succeeded')
        call check(nfeat == 12_int64, 'a cube has 12 feature edges')
        call check(nbound == 0_int64, 'a closed cube has no boundary edges')
        call check(edges%cell_block_type(1) == 'line', 'feature edges are lines')
        call edges%free()
        bad = sq%feature_edges(feature_angle=200.0_real64, stat=ierr)
        call check(ierr /= 0, 'feature_edges rejects an angle above 180')

        ! Segment and fit: six flat faces, six planes.
        seg = sq%segment(num_patches=npatch, stat=ierr)
        call check(ierr == 0, 'segment succeeded')
        call check(npatch == 6_int64, 'a cube segments into 6 patches')

        ! select_region: the face nearest a seed above the cube, then its points.
        bad = sq%select_region('top', seed=[0.5_real64, 0.5_real64, 2.0_real64], &
                               num_selected=npatch, stat=ierr)
        call check(ierr == 0, 'select_region succeeded')
        call check(npatch == 1_int64, 'the grown patch is the top face')
        call bad%free()
        bad = sq%select_region('top', kind='point', box_lo=[-1.0_real64, -1.0_real64, 0.5_real64], &
                               box_hi=[2.0_real64, 2.0_real64, 2.0_real64], &
                               num_selected=npatch, stat=ierr)
        call check(ierr == 0 .and. npatch == 4_int64, 'select_region takes the top points')
        call bad%free()
        bad = sq%select_region('none', stat=ierr)
        call check(ierr /= 0, 'select_region needs a criterion')
        fitted = seg%fit_primitives(num_plane=nplane, stat=ierr)
        call check(ierr == 0, 'fit_primitives succeeded')
        call check(nplane == 6_int64, 'every cube face fits a plane')
        block
            type(mio_tile_report) :: trep
            call mio_tile(sq, prefix//'_tiles', max_triangles=4_int64, up_axis='y', &
                          overwrite=.true., report=trep, stat=ierr)
            call check(ierr == 0 .and. trep%num_triangles == 12_int64 .and. &
                       trep%num_tiles > 1_int64, 'tile writes the cube as a tileset')
            call mio_tile(sq, prefix//'_tiles', stat=ierr)
            call check(ierr /= 0, 'tile refuses a directory that is not empty')
            call mio_tile(sq, prefix//'_tiles', up_axis='up', overwrite=.true., stat=ierr)
            call check(ierr /= 0, 'tile refuses an unknown up axis')
            call mio_tile(sq, prefix//'_tiles', arrays=['nope'], overwrite=.true., stat=ierr)
            call check(ierr /= 0, 'tile refuses an unknown array')
            call mio_tile(sq, prefix//'_tiles', overwrite=.true., stat=ierr, compression='draco')
            call check(ierr /= 0, 'tile refuses an unknown compression')
        end block
        block
            type(mio_step_elements_report) :: erep
            call mio_write_step_elements(prefix//'_elements.step', fitted, report=erep, stat=ierr)
            call check(ierr == 0 .and. erep%num_planes == 6_int64, &
                       'write_step_elements writes the six planes')
            call mio_write_step_elements(prefix//'_elements.step', fitted, &
                                         patches=[99_int64], stat=ierr)
            call check(ierr /= 0, 'write_step_elements refuses an unknown patch')
        end block
        block
            type(mio_mesh) :: kept
            type(mio_remove_islands_report) :: irep
            kept = mio_remove_islands(sq, report=irep, stat=ierr)
            call check(ierr == 0 .and. irep%num_components == 1_int64 .and. &
                       irep%num_removed == 0_int64, 'remove_islands keeps the cube')
            if (ierr == 0) call kept%free()
            kept = mio_remove_islands(sq, connectivity='face', stat=ierr)
            call check(ierr /= 0, 'remove_islands refuses an unknown connectivity')
            block
                type(mio_mesh) :: f1
                integer(int64) :: nflip
                f1 = mio_flip_normals(sq, num_flipped=nflip, stat=ierr)
                call check(ierr == 0 .and. nflip == 6_int64, 'flip_normals flips the six faces')
                if (ierr == 0) call f1%free()
                f1 = mio_flip_normals(sq, region='nope', stat=ierr)
                call check(ierr /= 0, 'flip_normals refuses an unknown region')
                block
                    type(mio_clip_report) :: crep
                    f1 = mio_clip(sq, [0.0_real64, 0.0_real64, 0.5_real64], &
                                  [0.0_real64, 0.0_real64, 1.0_real64], report=crep, stat=ierr)
                    call check(ierr == 0 .and. crep%num_loops == 1_int64 .and. &
                               crep%num_cap_triangles > 0_int64, 'clip halves the cube and caps it')
                    if (ierr == 0) call f1%free()
                end block
                block
                    type(mio_offset_report) :: orep
                    f1 = mio_offset_surface(sq, 0.1_real64, report=orep, stat=ierr)
                    call check(ierr == 0 .and. orep%num_folded == 0_int64 .and. &
                               abs(orep%max_move - 0.1_real64 * sqrt(3.0_real64)) < 1e-12_real64, &
                               'offset_surface grows the cube by the distance')
                    if (ierr == 0) call f1%free()
                    f1 = mio_hollow(sq, 0.1_real64, report=orep, stat=ierr)
                    call check(ierr == 0 .and. orep%num_rim_quads == 0_int64, 'hollow walls the cube')
                    if (ierr == 0) call f1%free()
                    f1 = mio_thicken(sq, 0.1_real64, side='sideways', stat=ierr)
                    call check(ierr /= 0, 'thicken refuses an unknown side')
                    f1 = mio_thicken(sq, 0.1_real64, side='both', report=orep, stat=ierr)
                    call check(ierr == 0, 'thicken shells the cube')
                    if (ierr == 0) call f1%free()
                end block
                block
                    ! Roadmap 7.7: the loop on the cube.
                    type(mio_fit_cad_iterate_report) :: irep
                    type(mio_face_support_report) :: srep
                    type(mio_mesh) :: solid, marked
                    solid = mio_fit_cad_iterate(sq, backend='native', report=irep, stat=ierr)
                    call check(ierr == 0 .and. irep%num_rounds == 1_int64 .and. &
                               irep%target_met == 1, 'fit_cad_iterate meets the target at once')
                    if (ierr == 0) then
                        marked = mio_face_support(solid, sq, report=srep, stat=ierr)
                        call check(ierr == 0 .and. srep%num_measured == 6_int64, &
                                   'face_support measures the six faces')
                        if (ierr == 0) call marked%free()
                        call solid%free()
                    end if
                    solid = mio_fit_cad_iterate(sq, part_class='plastic', stat=ierr)
                    call check(ierr /= 0, 'fit_cad_iterate refuses an unknown part class')
                    marked = mio_constrain_primitives(sq, stat=ierr)
                    call check(ierr /= 0, 'constrain_primitives needs a fitted skin')
                    marked = mio_profile_solid(sq, 'extrude:1', stat=ierr)
                    call check(ierr /= 0, 'profile_solid needs a sketch')
                end block
                block
                    ! Roadmap 17.5: three tubes in a row, each a hole in a boss.
                    type(mio_mesh) :: tubes, tube_seg, tube_fit, marked
                    type(mio_recognize_holes_report) :: hrep
                    type(mio_hole) :: hole
                    type(mio_hole_pattern) :: pat
                    real(real64) :: tp(3, 288), ang, rad
                    real(real64), allocatable :: di(:), de(:)
                    integer(int64) :: tq(4, 288), a0, a1
                    integer(int64), allocatable :: members(:), patches(:)
                    integer :: t, ring, k
                    do t = 0, 2
                        do ring = 0, 3
                            do k = 0, 23
                                ang = 2.0_real64 * acos(-1.0_real64) * k / 24.0_real64
                                rad = merge(2.0_real64, 3.0_real64, mod(ring, 2) == 0)
                                tp(:, 96 * t + 24 * ring + k + 1) = [10.0_real64 * t + rad * cos(ang), &
                                    rad * sin(ang), merge(0.0_real64, 4.0_real64, ring < 2)]
                            end do
                        end do
                        do k = 0, 23
                            a0 = 96 * t + k + 1
                            a1 = 96 * t + mod(k + 1, 24) + 1
                            tq(:, 96 * t + 4 * k + 1) = [a0 + 24, a1 + 24, a1 + 72, a0 + 72]
                            tq(:, 96 * t + 4 * k + 2) = [a0, a0 + 48, a1 + 48, a1]
                            tq(:, 96 * t + 4 * k + 3) = [a0 + 48, a0 + 72, a1 + 72, a1 + 48]
                            tq(:, 96 * t + 4 * k + 4) = [a0, a1, a1 + 24, a0 + 24]
                        end do
                    end do
                    call tubes%create()
                    call tubes%set_points(tp)
                    call tubes%add_cell_block('quad', tq)
                    marked = mio_recognize_holes(tubes, stat=ierr)
                    call check(ierr /= 0, 'recognize_holes needs a fitted skin')
                    tube_seg = tubes%segment(stat=ierr)
                    call check(ierr == 0, 'segment splits the tubes')
                    tube_fit = tube_seg%fit_primitives(stat=ierr)
                    call check(ierr == 0, 'fit_primitives fits the tubes')
                    marked = mio_recognize_holes(tube_fit, report=hrep, stat=ierr)
                    call check(ierr == 0 .and. hrep%num_holes == 3_int64 .and. &
                               hrep%num_bosses == 3_int64 .and. hrep%num_patterns == 1_int64, &
                               'recognize_holes finds three holes in a row')
                    call mio_recognize_holes_hole(2_int64, hole, di, de, patches, stat=ierr)
                    call check(ierr == 0 .and. hole%kind == 1 .and. hole%pattern == 1_int64 .and. &
                               size(patches) == 1 .and. abs(di(1) - 4.0_real64) < 1e-6_real64 .and. &
                               abs(hole%centre(1) - 10.0_real64) < 1e-6_real64, &
                               'the second hole is a through hole at x = 10')
                    call mio_recognize_holes_pattern(1_int64, pat, members, stat=ierr)
                    call check(ierr == 0 .and. pat%model == 1 .and. pat%grid_count(1) == 3_int64 &
                               .and. all(members == [1_int64, 2_int64, 3_int64]), &
                               'the pattern is a row of three')
                    call mio_recognize_holes_hole(4_int64, hole, stat=ierr)
                    call check(ierr /= 0, 'a hole out of range is refused')
                    call marked%free()
                    call tube_fit%free()
                    call tube_seg%free()
                    call tubes%free()
                end block
            end block
        end block
        block
            type(mio_mesh) :: measured, aligned
            type(mio_measure_report) :: mrep
            character(:), allocatable :: mjson
            real(real64) :: mat(4, 4), prm(10)
            integer :: ptype
            measured = mio_measure(sq, '{"elements": [' // &
                '{"name": "A", "fit": "plane", "seeds": [[0.5, 0.5, 0.0]]},' // &
                '{"name": "B", "fit": "plane", "seeds": [[1.0, 0.5, 0.5]]}],' // &
                '"tolerances": [{"type": "perpendicularity", "feature": "B", "datum": "A",' // &
                ' "limit": 1e-9}]}', report=mrep, report_json=mjson, stat=ierr)
            call check(ierr == 0 .and. mrep%num_elements == 2_int64 .and. &
                       mrep%num_fail == 0_int64 .and. index(mjson, 'perpendicularity') > 0, &
                       'measure fits two planes and checks a tolerance')
            if (ierr == 0) then
                aligned = mio_align_datums(measured, 'A', 'B', matrix=mat, stat=ierr)
                call check(ierr == 0 .and. abs(mat(4, 4) - 1.0_real64) < 1e-15_real64, &
                           'align_datums aligns on two planes')
                if (ierr == 0) call aligned%free()
                call mio_measure_element_primitive(measured, 'A', ptype, prm, stat=ierr)
                call check(ierr == 0 .and. ptype == 1, 'an element is a plane primitive')
                call measured%free()
            end if
        end block
        call fitted%free()
        ! Roadmap 7.1.1: a seed on the top face fits it alone.
        block
            integer(int64) :: nfeature
            real(real64) :: one_seed(3, 1)
            one_seed(:, 1) = [0.5_real64, 0.5_real64, 1.0_real64]
            fitted = seg%fit_primitives(types=2, seeds=one_seed, num_plane=nplane, &
                                        num_feature_cells=nfeature, stat=ierr)
            call check(ierr == 0 .and. nplane == 1_int64 .and. nfeature > 0_int64, &
                       'a seed fits one face')
            if (ierr == 0) call fitted%free()
            fitted = seg%fit_primitives(used_points='5sigma', stat=ierr)
            call check(ierr /= 0, 'fit_primitives refuses an unknown used_points')
            fitted = seg%fit_primitives(criterion='minimum_zone', num_plane=nplane, stat=ierr)
            call check(ierr == 0 .and. nplane == 6_int64, 'fit_primitives takes the minimum zone')
            if (ierr == 0) call fitted%free()
            fitted = seg%fit_primitives(criterion='chebyshev', stat=ierr)
            call check(ierr /= 0, 'fit_primitives refuses an unknown criterion')
        end block

        ! refine_patches (v17.11.0): six planes are already one patch each.
        refined_mesh = seg%refine_patches(num_patches=npatch, num_splits=nrsplit, &
                                          num_merges=nrmerge, explained_area_fraction=explained, &
                                          ransac_seed=42_int64, stat=ierr, errmsg=msg)
        call check(ierr == 0, 'refine_patches succeeded')
        call check(npatch == 6_int64, 'refine_patches keeps the 6 faces')
        call check(nrsplit == 0_int64 .and. nrmerge == 0_int64, 'nothing to split or merge')
        call check(abs(explained - 1.0_real64) < 1.0e-12_real64, 'planes explain the whole cube')
        call refined_mesh%free()
        refined_mesh = sq%refine_patches(stat=ierr, errmsg=msg)
        call check(ierr /= 0, 'refine_patches needs segment:patch')
        call check(index(msg, 'segment') > 0, 'the error names segment:patch')
        refined_mesh = seg%refine_patches(tolerance=0.0_real64, stat=ierr)
        call check(ierr /= 0, 'refine_patches rejects a zero tolerance')
        call seg%free()

        ! fit_cad refines the segmentation on request, on every backend.
        solid = sq%fit_cad(backend='native', refine_segmentation=.true., refined=was_refined, &
                           max_refine_iterations=5_int64, num_refine_splits=nrsplit, &
                           num_refine_merges=nrmerge, explained_area_fraction=explained, &
                           num_faces=nfaces, stat=ierr, errmsg=msg)
        call check(ierr == 0, 'fit_cad with refine_segmentation succeeded')
        call check(was_refined, 'fit_cad reports the refinement')
        call check(nfaces == 6_int64, 'the refined cube still has six faces')
        call check(explained > 0.999_real64, 'the refined cube is explained by planes')
        call solid%free()
        solid = sq%fit_cad(backend='native', refined=was_refined, refinement_kept=was_kept, &
                           stat=ierr)
        call check(ierr == 0 .and. .not. was_refined, 'fit_cad does not refine by default')
        call check(.not. was_kept, 'nothing refined is kept without refinement')
        call solid%free()
        ! The constrained primitives: the cube's six planes keep their faces.
        solid = sq%fit_cad(backend='native', constrain_primitives=.true., num_faces=nfaces, &
                           num_constrained_primitives=nrsplit, num_constraint_groups=nrmerge, &
                           stat=ierr, errmsg=msg)
        call check(ierr == 0, 'fit_cad with constrain_primitives succeeded')
        call check(nfaces == 6_int64, 'the constrained cube still has six faces')
        call check(nrsplit >= 0_int64 .and. nrsplit <= 6_int64, 'at most six planes constrained')
        call check(nrmerge >= 0_int64, 'the constraint groups are counted')
        call solid%free()
        ! The validation report (unreleased): the cube's planes lie on its skin.
        solid = sq%fit_cad(backend='native', validation_report=.true., &
                           validation_reported=was_closed, cad_to_mesh_max=hmax, stat=ierr)
        call check(ierr == 0 .and. was_closed, 'the native cube solid is measured')
        call check(hmax >= 0.0_real64 .and. hmax <= 1.0e-9_real64, &
                   'the cube planes lie on the skin')
        call solid%free()
        solid = sq%fit_cad(backend='native', freeform_fit_schedule='continuation', &
                           freeform_objective='sdm', stat=ierr)
        call check(ierr == 0, 'fit_cad takes the fit schedule and objective')
        call solid%free()
        solid = sq%fit_cad(backend='native', freeform_objective='nope', stat=ierr)
        call check(ierr /= 0, 'fit_cad refuses an unknown objective')
        solid = sq%fit_cad(backend='native', kinematic_surfaces=.true., &
                           num_extrusion=nkin, stat=ierr)
        call check(ierr == 0 .and. nkin == 0_int64, 'a cube has no kinematic surface')
        call solid%free()
        solid = sq%fit_cad(backend='native', freeform_g1_solve='coupled', &
                           num_coupled_regions=nkin, stat=ierr)
        call check(ierr == 0 .and. nkin == 0_int64, 'a cube has no network to couple')
        call solid%free()
        solid = sq%fit_cad(backend='native', freeform_g1_solve='nope', stat=ierr)
        call check(ierr /= 0, 'fit_cad refuses an unknown G1 solve')
        ! The Phase 3 options (v17.11.0): closed on every backend, nothing
        ! measured is NaN, and an option out of range is refused.
        solid = sq%fit_cad(backend='native', closed=was_closed, hausdorff_max=hmax, &
                           freeform_general=.true., max_freeform_splits=0_int64, stat=ierr)
        call check(ierr == 0 .and. was_closed, 'the native cube solid is closed')
        call check(hmax /= hmax, 'no deviation is measured unless asked')
        call solid%free()
        solid = sq%fit_cad(backend='native', max_freeform_poles=3_int64, stat=ierr, errmsg=msg)
        call check(ierr /= 0, 'fit_cad rejects max_freeform_poles below 4')
        call check(index(msg, 'max_freeform_poles') > 0, 'the error names max_freeform_poles')

        ! fit_cad: six exact planes with OpenCASCADE. Without it the automatic
        ! backend is the native one, and backend='occt' names the flag.
        solid = sq%fit_cad(valid=cad_valid, num_faces=nfaces, used_native=used_native, &
                           stat=ierr, errmsg=msg)
        if (mio_has_occt()) then
            call check(ierr == 0, 'fit_cad succeeded')
            call check(cad_valid, 'the cube solid is valid')
            call check(nfaces == 6_int64, 'the cube solid has 6 faces')
            call check(.not. used_native, 'the automatic backend is OCCT')
            call solid%free()
            solid = sq%fit_cad(snap_junctions=.true., face_deviation=.true., closed=was_closed, &
                               num_snapped_junctions=nsnapped, hausdorff_max=hmax, &
                               hausdorff_rms=hrms, stat=ierr, errmsg=msg)
            call check(ierr == 0 .and. was_closed, 'the snapped cube solid is closed')
            call check(nsnapped > 0_int64, 'the cube corners are snapped')
            call check(hmax == hmax .and. hrms <= hmax, 'the face deviation is measured')
            call solid%free()
            solid = sq%fit_cad(freeform_split=.false., fillets=.false., threads=.false., &
                               num_faces=nfaces, num_split_patches=nsplit, &
                               num_fillet=nfillet, num_helical=nhelical, &
                               num_variable_fillet=nvarfillet, num_blend=nblend, &
                               num_rounded_thread=nrounded, num_vertex_blend=nvertex, &
                               num_chamfer=nchamfer, num_conic_blend=nconic, &
                               num_tapered_thread=ntapered, &
                               num_variable_pitch_thread=nvarpitch, stat=ierr)
            call check(ierr == 0, 'fit_cad without fillets and threads succeeded')
            call check(nfaces == 6_int64, 'still 6 plane faces')
            call check(nsplit == 0_int64 .and. nfillet == 0_int64 .and. nhelical == 0_int64, &
                       'a cube has no split, fillet or thread faces')
            call check(nvarfillet == 0_int64 .and. nblend == 0_int64 .and. nrounded == 0_int64, &
                       'a cube has no varying fillet, blend or rounded thread')
            call check(nvertex == 0_int64 .and. nchamfer == 0_int64 .and. nconic == 0_int64 &
                       .and. ntapered == 0_int64 .and. nvarpitch == 0_int64, &
                       'a cube has no vertex blend, chamfer, conic blend or tapered thread')
            call solid%free()
        else
            call check(ierr == 0, 'fit_cad falls back to the native backend')
            call check(used_native, 'the fallback is reported as native')
            call check(nfaces == 6_int64, 'the native backend still finds six faces')
            call solid%free()
            solid = sq%fit_cad(backend='occt', stat=ierr, errmsg=msg)
            call check(ierr /= 0, 'backend occt fails without OpenCASCADE')
            call check(index(msg, 'MESHIOPLUSPLUS_WITH_OCCT') > 0, 'backend occt names the flag')
        end if
        bad = sq%segment(feature_angle=200.0_real64, stat=ierr)
        call check(ierr /= 0, 'segment rejects an angle above 180')

        ! Hausdorff: a cube against itself.
        call other%create()
        call other%set_points(cube_points)
        call other%add_cell_block('quad', cube_conn)
        d = sq%hausdorff_distance(other, a_to_b=ab, stat=ierr)
        call check(ierr == 0, 'hausdorff_distance succeeded')
        call check(d == 0.0_real64 .and. ab == 0.0_real64, 'a cube is at distance 0 from itself')
        ! Mass properties of the same closed cube.
        mass = other%mass_properties(density=2.0_real64, total=mtotal, body_kind=mkind, stat=ierr)
        call check(ierr == 0, 'mass_properties succeeded')
        call check(mkind == 'solid', 'a closed surface is a solid')
        call check(mtotal%measure > 0.0_real64, 'the enclosed volume is positive')
        call check(abs(mass - 2.0_real64*mtotal%measure) < 1.0e-12_real64, 'mass is density times volume')
        call check(mtotal%principal_moments(1) <= mtotal%principal_moments(3), &
                   'principal moments are ascending')
        ! Rays at the same closed cube, and point location in a tetrahedron.
        block
            real(real64) :: org(3, 2), dir(3, 1), tpts(3, 4), q(3, 2), w(4, 2)
            type(mio_mesh) :: tet
            integer(int64), allocatable :: lcell(:), lnodes(:, :)
            real(real64), allocatable :: lbary(:, :)
            logical, allocatable :: rhit(:)
            integer(int64), allocatable :: rcell(:)
            integer(int64) :: nh
            org(:, 1) = [-1.0_real64, 0.5_real64, 0.5_real64]
            org(:, 2) = [-1.0_real64, 99.0_real64, 99.0_real64]
            dir(:, 1) = [1.0_real64, 0.0_real64, 0.0_real64]
            nh = other%cast_rays(org, dir, hit=rhit, cell=rcell, stat=ierr)
            call check(ierr == 0, 'cast_rays succeeded')
            call check(nh == 1_int64, 'one of the two rays hits the cube')
            call check(rhit(1) .and. .not. rhit(2), 'the first ray hits and the second misses')
            call check(rcell(1) >= 1_int64 .and. rcell(2) == 0_int64, 'hit cells are 1-based, 0 on a miss')
            nh = other%cast_rays(org, dir, max_distance=0.5_real64, stat=ierr)
            call check(ierr == 0 .and. nh == 0_int64, 'a distance limit drops the hit')
            dir(:, 1) = 0.0_real64
            nh = other%cast_rays(org, dir, stat=ierr)
            call check(ierr /= 0, 'cast_rays rejects a zero direction')
            tpts(:, 1) = [0.0_real64, 0.0_real64, 0.0_real64]
            tpts(:, 2) = [1.0_real64, 0.0_real64, 0.0_real64]
            tpts(:, 3) = [0.0_real64, 1.0_real64, 0.0_real64]
            tpts(:, 4) = [0.0_real64, 0.0_real64, 1.0_real64]
            call tet%create()
            call tet%set_points(tpts)
            call tet%add_cell_block('tetra', reshape([1_int64, 2_int64, 3_int64, 4_int64], [4, 1]))
            q(:, 1) = [0.1_real64, 0.1_real64, 0.1_real64]
            q(:, 2) = [5.0_real64, 5.0_real64, 5.0_real64]
            nh = tet%locate_points(q, cell=lcell, nodes=lnodes, barycentric=lbary, stat=ierr)
            call check(ierr == 0, 'locate_points succeeded')
            call check(nh == 1_int64, 'one of the two points is inside the tetrahedron')
            call check(lcell(1) == 1_int64 .and. lcell(2) == 0_int64, 'cells are 1-based, 0 outside')
            call check(all(lnodes(:, 1) == [1_int64, 2_int64, 3_int64, 4_int64]), 'nodes are 1-based')
            w = lbary
            call check(abs(sum(w(:, 1)) - 1.0_real64) < 1.0e-12_real64, 'the weights sum to one')
            nh = tet%locate_points(q, tolerance=-1.0_real64, stat=ierr)
            call check(ierr /= 0, 'locate_points rejects a negative tolerance')
            call tet%free()
        end block
        ! Point-cloud conditioning: a line of points and one far outlier.
        block
            type(mio_mesh) :: cloud_in, cloud_out
            real(real64) :: cpts(3, 21)
            integer(int64), allocatable :: cmap(:)
            integer(int64) :: removed(4)
            integer :: ci
            do ci = 1, 20
                cpts(:, ci) = [0.1_real64*real(ci - 1, real64), 0.0_real64, 0.0_real64]
            end do
            cpts(:, 21) = [50.0_real64, 50.0_real64, 50.0_real64]
            call cloud_in%create()
            call cloud_in%set_points(cpts)
            cloud_out = cloud_in%filter_points(radius=0.5_real64, min_neighbors=2, point_map=cmap, &
                                               num_removed=removed, stat=ierr)
            call check(ierr == 0, 'filter_points succeeded')
            call check(cloud_out%num_points() == 20_int64, 'the outlier is removed')
            call check(removed(2) == 1_int64 .and. removed(1) == 0_int64, 'the radius step removed one')
            call check(size(cmap) == 20 .and. cmap(1) == 1_int64 .and. cmap(20) == 20_int64, &
                       'the point map is 1-based')
            call cloud_out%free()
            cloud_out = cloud_in%filter_points(stat=ierr)
            call check(ierr /= 0, 'filter_points needs a step')
            call cloud_in%free()
        end block
        mass = other%mass_properties(about='moon', stat=ierr)
        call check(ierr /= 0, 'mass_properties rejects an unknown reference point')
        call other%free()

        ! Regions: bottom and top faces' nodes, then their union, then periodic
        ! pairs under a +1 z translation (1-based ids).
        call sq%add_region('bottom', MIO_REGION_POINT, [1_int64, 2_int64, 3_int64, 4_int64])
        call sq%add_region('top', MIO_REGION_POINT, [5_int64, 6_int64, 7_int64, 8_int64])
        edited = sq%edit_regions('union', [character(len=6) :: 'bottom', 'top'], output='all', &
                                 stat=ierr)
        call check(ierr == 0, 'edit_regions union succeeded')
        call edited%remove_region(1, stat=ierr)
        call check(ierr == 0, 'remove_region succeeded')
        call edited%free()
        bad = sq%edit_regions('xor', [character(len=6) :: 'bottom'], stat=ierr)
        call check(ierr /= 0, 'edit_regions rejects an unknown operation')

        call sq%match_periodic_nodes('bottom', 'top', s_ids, m_ids, &
                                     translate=[0.0_real64, 0.0_real64, 1.0_real64], &
                                     num_fixed=nfixed, stat=ierr)
        call check(ierr == 0, 'match_periodic_nodes succeeded')
        call check(size(s_ids) == 4, 'four periodic pairs')
        if (size(s_ids) == 4) then
            call check(all(m_ids == s_ids + 4_int64), 'each bottom node pairs with the one above')
        end if
        call check(nfixed == 0_int64, 'a translation has no fixed points')
        call sq%match_periodic_nodes('bottom', 'top', s_ids, m_ids, &
                                     translate=[0.0_real64, 0.0_real64, 0.5_real64], stat=ierr)
        call check(ierr /= 0, 'an incomplete periodic match fails')

        ! Adjacency: the cube's 12 edges, 1-based CSR; its 6 faces each meet 4.
        call sq%adjacency(g_ptr, g_idx, stat=ierr)
        call check(ierr == 0, 'adjacency succeeded')
        call check(size(g_ptr) == 9, 'node graph has 8 + 1 offsets')
        call check(g_ptr(1) == 1_int64 .and. g_ptr(9) == 25_int64, 'node graph is 1-based, 24 entries')
        call check(minval(g_idx) == 1_int64 .and. maxval(g_idx) == 8_int64, 'neighbours are 1-based')
        call sq%adjacency(g_ptr, g_idx, kind='cell', stat=ierr)
        call check(ierr == 0 .and. size(g_idx) == 24, 'every face of the cube meets four')
        call sq%adjacency(g_ptr, g_idx, kind='edge', stat=ierr)
        call check(ierr /= 0, 'adjacency rejects an unknown kind')
        call sq%multiscale_graph(ms_levels, num_levels=1, world_radius=1.5_real64, &
                                 world_edge_index=ms_world, stat=ierr)
        call check(ierr == 0 .and. size(ms_levels) == 2, 'multiscale_graph has two levels')
        if (ierr == 0) then
            call check(all(shape(ms_levels(1)%points) == [3, 8]), 'the finest level is the cube')
            call check(all(shape(ms_levels(1)%edge_index) == [24, 2]), 'with its 12 edges twice')
            call check(size(ms_levels(1)%ids) == 4, 'four corners survive')
            call check(all(ms_levels(1)%points(:, ms_levels(1)%ids) == ms_levels(2)%points), &
                       'the ids are 1-based')
            call check(ms_levels(1)%indptr(9) == size(ms_levels(1)%weights) + 1, 'and the rows')
            call check(.not. allocated(ms_levels(2)%ids), 'the coarsest level keeps none')
            call check(size(ms_world, 1) == 24, 'the face diagonals are world edges')
        end if
        call sq%multiscale_graph(ms_levels, coarsening='random', stat=ierr)
        call check(ierr /= 0, 'multiscale_graph rejects an unknown coarsening')
        call sq%write_graph('fortran_cube.graph', num_vertices=g_nv, num_edges=g_ne, &
                            max_degree=g_md, stat=ierr)
        call check(ierr == 0 .and. g_nv == 8 .and. g_ne == 12 .and. g_md == 3, &
                   'write_graph writes the cube''s 12 edges')
        call sq%write_graph('fortran_cube.txt', stat=ierr)
        call check(ierr /= 0, 'write_graph needs a known extension or a format')

        ! Geodesic distance on two triangles: the far corner is about sqrt(2) away.
        call square%create()
        call square%set_points(reshape([0.0_real64, 0.0_real64, 0.0_real64, &
                                        1.0_real64, 0.0_real64, 0.0_real64, &
                                        1.0_real64, 1.0_real64, 0.0_real64, &
                                        0.0_real64, 1.0_real64, 0.0_real64], [3, 4]))
        call square%add_cell_block('triangle', reshape([1_int64, 2_int64, 3_int64, &
                                                        1_int64, 3_int64, 4_int64], [3, 2]))
        dist = square%geodesic_distance(sources=[1_int64], max_distance=g_far, &
                                        converged=g_ok, stat=ierr)
        call check(ierr == 0 .and. g_ok, 'geodesic_distance succeeded')
        call check(abs(g_far - sqrt(2.0_real64)) < 0.3_real64, 'the far corner is about sqrt(2) away')
        call dist%free()
        dist = square%geodesic_distance(stat=ierr)
        call check(ierr /= 0, 'geodesic_distance needs a source')
        dist = square%geodesic_distance(sources=[1_int64], max_distance=g_far, &
                                        stat=ierr, intrinsic_delaunay=.true.)
        call check(ierr == 0 .and. abs(g_far - sqrt(2.0_real64)) < 0.3_real64, &
                   'geodesic_distance over the intrinsic triangulation')
        call dist%free()
        ! Two obtuse triangles across their long edge: one flip clears the negative weight.
        call kite%create()
        call kite%set_points(reshape([-1.0_real64, 0.0_real64, 0.0_real64, &
                                      1.0_real64, 0.0_real64, 0.0_real64, &
                                      0.0_real64, 0.1_real64, 0.0_real64, &
                                      0.0_real64, -0.1_real64, 0.0_real64], [3, 4]))
        call kite%add_cell_block('triangle', reshape([1_int64, 2_int64, 3_int64, &
                                                      2_int64, 1_int64, 4_int64], [3, 2]))
        call mio_intrinsic_delaunay(kite, k_ptr, k_col, k_val, k_mass, report=k_rep, stat=ierr)
        call check(ierr == 0 .and. k_rep%num_flips == 1 .and. k_rep%num_negative_before == 1 &
                   .and. k_rep%num_negative_after == 0, 'intrinsic_delaunay flipped the long edge')
        call check(abs(sum(k_mass) - 0.2_real64) < 1.0e-12_real64, 'the mass sums to the area')
        call mio_mesh_operator(kite, 0, k_rows, k_cols, k_ptr, k_col, k_val2, stat=ierr, &
                               intrinsic_delaunay=.true.)
        call check(ierr == 0 .and. all(k_val2 == k_val), 'mesh_operator takes the same flag')
        call mio_intrinsic_delaunay(kite, k_ptr, k_col, k_val, k_mass, max_flips=-1_int64, stat=ierr)
        call check(ierr /= 0, 'intrinsic_delaunay refuses a negative cap')
        call kite%free()
        ! Parameterize the two triangles: one flat chart, nothing flipped.
        atlas = square%parameterize(num_charts=p_charts, num_flipped=p_flipped, &
                                    stretch=p_stretch, stat=ierr)
        call check(ierr == 0 .and. p_charts == 1_int64 .and. p_flipped == 0_int64, &
                   'parameterize made one chart')
        call check(abs(p_stretch - 1.0_real64) < 1.0e-6_real64, 'a flat square keeps its lengths')
        call atlas%free()
        atlas = square%parameterize(max_stretch=0.5_real64, stat=ierr)
        call check(ierr /= 0, 'parameterize refuses max_stretch below 1')
        atlas = square%parameterize(method='slim', pack_method='skyline', num_charts=p_charts, &
                                    distortion=p_stretch, stat=ierr)
        call check(ierr == 0 .and. p_charts == 1_int64, 'slim keeps one chart')
        call check(abs(p_stretch - 1.0_real64) < 1.0e-6_real64, 'a flat square is not distorted')
        call atlas%free()
        atlas = square%parameterize(method='abf', stat=ierr)
        call check(ierr /= 0, 'parameterize refuses an unknown method')
        ! Two corners pushed one along x: the square follows whole.
        atlas = square%deform_arap([1_int64, 2_int64], &
                                   reshape([1.0_real64, 0.0_real64, 0.0_real64, &
                                            2.0_real64, 0.0_real64, 0.0_real64], [3, 2]), &
                                   num_handles=p_charts, max_displacement=p_stretch, stat=ierr)
        call check(ierr == 0 .and. p_charts == 2_int64, 'deform_arap moves two handles')
        call check(abs(p_stretch - 1.0_real64) < 1.0e-3_real64, 'the square follows whole')
        call atlas%free()
        atlas = square%deform_arap(stat=ierr)
        call check(ierr /= 0, 'deform_arap refuses to run without a handle')
        atlas = square%deform_cage(square, square, stat=ierr)
        call check(ierr /= 0, 'deform_cage refuses an open cage')
        ! prepare_metric on the square: a missing metric field is refused.
        dist = square%prepare_metric([character(7) :: 'missing'], stat=ierr)
        call check(ierr /= 0, 'prepare_metric refuses a missing metric field')
        ! Untangle of the square: it has no tetrahedron or hexahedron.
        dist = square%untangle(stat=ierr)
        call check(ierr /= 0, 'untangle refuses a mesh with no volume cell')
        ! Morph of the square: a missing displacement array is refused.
        dist = square%morph('missing', stat=ierr)
        call check(ierr /= 0, 'morph refuses a missing displacement array')
        ! Eigenmodes of the square: four corners, two triangles.
        dist = square%laplacian_eigenmodes(num_modes=2, converged=g_ok, stat=ierr)
        call check(ierr == 0 .and. g_ok, 'laplacian_eigenmodes succeeded')
        call dist%free()
        dist = square%laplacian_eigenmodes(num_modes=9, stat=ierr)
        call check(ierr /= 0, 'laplacian_eigenmodes refuses more modes than points')
        ! Registration of the square onto itself: the identity.
        call square%register_rigid(square, g_matrix, iterations=g_nv, converged=g_ok, stat=ierr)
        call check(ierr == 0 .and. g_ok, 'register_rigid succeeded')
        call check(abs(g_matrix(1, 1) - 1.0_real64) < 1.0e-12_real64 .and. &
                   abs(g_matrix(1, 4)) < 1.0e-12_real64, 'the square registers onto itself')
        call square%register_rigid(square, g_matrix, method='affine', stat=ierr)
        call check(ierr /= 0, 'register_rigid rejects an unknown method')
        ! The automatic start and adaptive trimming (roadmap 7.3.1, 7.3.3).
        call square%register_rigid(square, g_matrix, initial='auto', adaptive_trim=3.0_real64, &
                                   num_rejected=g_nv, stat=ierr)
        call check(ierr == 0, 'register_rigid with initial=auto succeeded')
        call square%register_rigid(square, g_matrix, initial='guess', stat=ierr)
        call check(ierr /= 0, 'register_rigid rejects an unknown initial')
        ! Landmarks (7.3.2): three pairs shifted by (1, 2, 3).
        block
            real(real64) :: lsrc(3, 3), ldst(3, 3), lrms
            type(mio_symmetry_plane_report) :: srep
            type(mio_auto_align_report) :: arep
            type(mio_mesh) :: aligned
            lsrc = reshape([0.0_real64, 0.0_real64, 0.0_real64, 1.0_real64, 0.0_real64, &
                            0.0_real64, 0.0_real64, 2.0_real64, 0.0_real64], [3, 3])
            ldst = lsrc
            ldst(1, :) = ldst(1, :) + 1.0_real64
            ldst(2, :) = ldst(2, :) + 2.0_real64
            ldst(3, :) = ldst(3, :) + 3.0_real64
            call mio_register_landmarks(lsrc, ldst, g_matrix, rms=lrms, stat=ierr)
            call check(ierr == 0 .and. abs(g_matrix(2, 4) - 2.0_real64) < 1.0e-12_real64, &
                       'register_landmarks recovers the shift')
            call mio_register_landmarks(lsrc(:, 1:2), ldst(:, 1:2), g_matrix, stat=ierr)
            call check(ierr /= 0, 'register_landmarks refuses two pairs')
            ! The square is symmetric (7.3.6) and lies on its face (7.3.5).
            call mio_find_symmetry_plane(square, srep, stat=ierr)
            call check(ierr == 0 .and. srep%share > 0.9_real64, 'find_symmetry_plane succeeded')
            aligned = mio_auto_align(square, report=arep, stat=ierr)
            call check(ierr == 0 .and. arep%mode == 0, 'auto_align lays the square on its face')
            call aligned%free()
        end block
        ! Normals of the square's corners: one plane, facing +z.
        dist = square%estimate_normals(k=3, num_degenerate=g_nv, stat=ierr)
        call check(ierr == 0, 'estimate_normals succeeded')
        call check(g_nv == 0_int64, 'no corner is degenerate')
        call dist%free()
        dist = square%estimate_normals(orientation='inward', stat=ierr)
        call check(ierr /= 0, 'estimate_normals rejects an unknown orientation')
        ! Reconstruction refuses a flat cloud's missing normals when told not to
        ! estimate them, and a zero k.
        dist = square%reconstruct_surface(estimate_normals=.false., stat=ierr)
        call check(ierr /= 0, 'reconstruct_surface refuses missing normals')
        dist = square%reconstruct_surface(k=0, stat=ierr)
        call check(ierr /= 0, 'reconstruct_surface rejects k = 0')
        ! Hull and Delaunay of the square's corners (2-D: z is all zero).
        dist = square%convex_hull(num_vertices=g_nv, stat=ierr)
        call check(ierr == 0, 'convex_hull succeeded')
        call check(g_nv == 4_int64, 'the square hull has four vertices')
        call dist%free()
        dist = square%convex_hull(dimension=3, stat=ierr)
        call check(ierr /= 0, 'convex_hull refuses a 3-D hull of coplanar points')
        dist = square%delaunay_2d(num_triangles=g_nv, stat=ierr)
        call check(ierr == 0, 'delaunay_2d succeeded')
        call check(g_nv == 2_int64, 'the square triangulates into two triangles')
        call dist%free()
        block
            type(mio_delaunay_2d_report_t) :: d2
            type(mio_delaunay_3d_report_t) :: d3
            type(mio_adapt_surface_report_t) :: asr
            dist = square%delaunay_2d(max_size=0.3d0, report=d2, stat=ierr)
            call check(ierr == 0, 'delaunay_2d refines')
            call check(d2%num_added > 0 .and. d2%longest_edge <= 0.3d0 + 1.0d-12, &
                       'delaunay_2d respects max_size')
            call dist%free()
            dist = square%delaunay_3d(report=d3, stat=ierr)
            call check(ierr /= 0 .or. d3%num_tetrahedra == 0, 'a flat square has no tetrahedron')
            if (ierr == 0) call dist%free()
            dist = square%adapt_surface(hmax=0.4d0, report=asr, stat=ierr)
            call check(ierr == 0, 'adapt_surface succeeded')
            call check(asr%num_triangles_after == dist%cell_block_num_cells(1), &
                       'adapt_surface reports the triangle count')
            call check(asr%max_deviation <= asr%hausd, 'adapt_surface stays within hausd')
            call dist%free()
            dist = square%adapt_surface(sizing='best', stat=ierr)
            call check(ierr /= 0, 'adapt_surface refuses an unknown sizing')
        end block
        ! Coordinates: the square's corners in cylindrical components about z.
        dist = square%convert_coordinates(num_singular=g_nv, stat=ierr)
        call check(ierr == 0, 'convert_coordinates succeeded')
        call check(g_nv == 1_int64, 'the corner on the axis is the one singular point')
        call dist%free()
        dist = square%convert_coordinates(system='polar', stat=ierr)
        call check(ierr /= 0, 'convert_coordinates rejects an unknown system')
        call square%free()

        ! Quality gate: a unit cube of squares passes aspect_ratio <= 1.5.
        passed = sq%check_quality('aspect_ratio <= 1.5', num_checks=nchecks, summary=text, &
                                  stat=ierr)
        call check(ierr == 0 .and. passed, 'check_quality passes a cube')
        call check(nchecks == 3_int64, 'check_quality reports three checks')
        call check(index(text, 'PASS') > 0, 'check_quality summary says PASS')
        passed = sq%check_quality('aspect_ratio <= 0.5', stat=ierr)
        call check(ierr == 0 .and. .not. passed, 'check_quality fails a tight bound')
        passed = sq%check_quality('bogus >= 1', stat=ierr)
        call check(ierr /= 0, 'check_quality rejects an unknown metric')
        call sq%free()
    end subroutine

    subroutine check_render(out_prefix)
        character(*), intent(in) :: out_prefix
        type(mio_mesh) :: sq
        type(mio_frame) :: f, bad
        type(mio_render_settings) :: set
        type(mio_text_settings) :: tset
        real(real64) :: cube_points(3, 8), lo, hi
        integer(int64) :: cube_conn(4, 6)
        integer(int64), allocatable :: ids(:, :)
        integer, allocatable :: rgba(:, :, :), png(:)
        character(:), allocatable :: text
        integer :: ierr, w, h, x, y, covered
        logical :: colored
        real(real64) :: flow(3, 8)

        cube_points = reshape([0.0_real64, 0.0_real64, 0.0_real64, &
                               1.0_real64, 0.0_real64, 0.0_real64, &
                               1.0_real64, 1.0_real64, 0.0_real64, &
                               0.0_real64, 1.0_real64, 0.0_real64, &
                               0.0_real64, 0.0_real64, 1.0_real64, &
                               1.0_real64, 0.0_real64, 1.0_real64, &
                               1.0_real64, 1.0_real64, 1.0_real64, &
                               0.0_real64, 1.0_real64, 1.0_real64], [3, 8])
        cube_conn = reshape([1_int64, 4_int64, 3_int64, 2_int64, &
                             5_int64, 6_int64, 7_int64, 8_int64, &
                             1_int64, 2_int64, 6_int64, 5_int64, &
                             4_int64, 8_int64, 7_int64, 3_int64, &
                             1_int64, 5_int64, 8_int64, 4_int64, &
                             2_int64, 3_int64, 7_int64, 6_int64], [4, 6])
        call sq%create()
        call sq%set_points(cube_points)
        call sq%add_cell_block('quad', cube_conn)
        flow(1, :) = -(cube_points(2, :) - 0.5_real64)
        flow(2, :) = cube_points(1, :) - 0.5_real64
        flow(3, :) = 0.0_real64
        call sq%add_point_data('flow', flow)

        ! A frame: size, pixels, ids.
        set%width = 48
        set%height = 32
        set%background = mio_rgba(255, 255, 255)
        f = sq%render(set, stat=ierr)
        call check(ierr == 0 .and. f%is_valid(), 'render succeeded')
        w = f%width()
        h = f%height()
        call check(w == 48 .and. h == 32, 'the frame has the requested size')
        call f%get_rgba(rgba)
        call f%get_cell_ids(ids)
        call check(all(shape(rgba) == [4, 48, 32]), 'rgba is (4, width, height)')
        call check(rgba(4, 1, 1) == 255 .and. rgba(1, 1, 1) == 255, 'the corner is the white background')
        covered = 0
        do y = 1, h
            do x = 1, w
                if (ids(x, y) >= 0) covered = covered + 1
            end do
        end do
        call check(covered > 100, 'the cube covers pixels')
        call check(.not. f%range(lo, hi), 'no field is mapped by default')
        call f%png(png, stat=ierr)
        call check(ierr == 0 .and. size(png) > 8, 'the PNG has bytes')
        call check(png(2) == 80 .and. png(3) == 78 .and. png(4) == 71, 'the PNG starts with the PNG signature')
        call f%png(png, compress=10, stat=ierr)
        call check(ierr /= 0, 'a compression level of 10 is refused')
        tset%color_depth = MIO_COLOR_MONO
        text = f%text(tset, stat=ierr)
        call check(ierr == 0 .and. len(text) > 0, 'a frame encodes as text')
        call f%free()

        ! Text sized to the cells, with a mapped field's note.
        tset%cols = 20
        tset%rows = 6
        tset%color_depth = MIO_COLOR_MONO
        set = mio_render_settings()
        text = sq%render_text(set, tset, stat=ierr)
        call check(ierr == 0, 'render_text succeeded')
        call check(count([(text(x:x) == achar(10), x=1, len(text))]) == 6, 'render_text has one line per row')
        call check(.not. any([(iachar(text(x:x)) == 27, x=1, len(text))]), 'mono text has no escape sequence')

        ! A mapped field: a vertex array that does not exist is refused by name.
        set%color_by = 'nope'
        bad = sq%render(set, stat=ierr)
        call check(ierr /= 0 .and. .not. bad%is_valid(), 'an unknown array is refused')
        call check(index(mio_error_message(), 'nope') > 0, 'the error names the array')
        set%color_by = ''
        set%scale = 9
        bad = sq%render(set, stat=ierr)
        call check(ierr /= 0, 'an unknown scale is refused')

        ! A cut-away: the camera sits on -x and a plane keeps x >= 0.5, so the near
        ! face goes. The cube closes, so the cut is capped (no cell, the fill colour)
        ! rather than showing the far face from inside in the tint.
        set = mio_render_settings()
        set%width = 32
        set%height = 32
        set%view = '-x'
        set%shading = MIO_SHADING_NONE
        set%background = mio_rgba(0, 0, 0)
        set%cutaways = [0.5_real64, 0.0_real64, 0.0_real64, 1.0_real64, 0.0_real64, 0.0_real64]
        set%cutaway_tint = mio_rgba(10, 200, 30)
        f = sq%render(set, stat=ierr)
        call check(ierr == 0 .and. f%is_valid(), 'render with a cut-away succeeded')
        call f%get_cell_ids(ids)
        call f%get_rgba(rgba)
        call check(ids(17, 17) == -1, 'the cut is capped at the centre')
        call check(rgba(2, 17, 17) /= 200, 'the cap is not drawn in the tint')
        call f%free()
        set%cutaways = [0.5_real64, 0.0_real64, 0.0_real64, 1.0_real64, 0.0_real64, 0.0_real64, &
                        0.0_real64, 0.5_real64, 0.0_real64, 0.0_real64, 1.0_real64, 0.0_real64]
        f = sq%render(set, stat=ierr)
        call check(ierr == 0, 'two cut-away planes are accepted')
        call f%free()
        set%cutaways = [1.0_real64, 2.0_real64, 3.0_real64]
        bad = sq%render(set, stat=ierr)
        call check(ierr /= 0 .and. .not. bad%is_valid(), 'a plane of three numbers is refused')
        set%cutaways = [0.0_real64, 0.0_real64, 0.0_real64, 0.0_real64, 0.0_real64, 0.0_real64]
        bad = sq%render(set, stat=ierr)
        call check(ierr /= 0 .and. index(mio_error_message(), 'normal') > 0, 'a plane with no normal is refused')

        ! Streamlines of a vector point array: red lines on the top face, none
        ! without the array named, and an unknown array is refused by name.
        set = mio_render_settings()
        set%width = 64
        set%height = 64
        set%view = '+z'
        set%shading = MIO_SHADING_NONE
        set%background = mio_rgba(0, 0, 0)
        f = sq%render(set, stat=ierr)
        call f%get_rgba(rgba)
        call check(count(rgba(1, :, :) == 255 .and. rgba(2, :, :) == 0 .and. rgba(3, :, :) == 0) == 0, &
                   'no streamline without an array named')
        call f%free()
        set%streamlines = 'flow'
        set%stream_color = mio_rgba(255, 0, 0)
        f = sq%render(set, stat=ierr)
        call check(ierr == 0 .and. f%is_valid(), 'render with streamlines succeeded')
        call f%get_rgba(rgba)
        call check(count(rgba(1, :, :) == 255 .and. rgba(2, :, :) == 0 .and. rgba(3, :, :) == 0) > 20, &
                   'the streamlines are drawn in their colour')
        call f%free()
        set%streamlines = 'nope'
        bad = sq%render(set, stat=ierr)
        call check(ierr /= 0 .and. index(mio_error_message(), 'nope') > 0, 'an unknown streamline array is refused')
        set%streamlines = 'flow'
        set%stream_seeds = 0
        bad = sq%render(set, stat=ierr)
        call check(ierr /= 0 .and. index(mio_error_message(), 'seeds') > 0, 'zero seeds are refused')

        ! Files by extension.
        set = mio_render_settings()
        set%width = 32
        set%height = 24
        call sq%write_snapshot(out_prefix//'_render.png', set, stat=ierr)
        call check(ierr == 0, 'write_snapshot .png succeeded')
        call sq%write_snapshot(out_prefix//'_render.vtu', set, stat=ierr)
        call check(ierr /= 0, 'write_snapshot refuses an unknown extension')

        call check(mio_detect_color_depth(no_color='1') == MIO_COLOR_MONO, 'NO_COLOR gives mono')
        call check(mio_detect_color_depth(color_term='truecolor') == MIO_COLOR_TRUECOLOR, 'truecolor')
        call check(mio_detect_color_depth(term='xterm-256color') == MIO_COLOR_256, '256 colours')
        call sq%free()
    end subroutine

    subroutine check_repair_shrinkwrap_sobolev()
        type(mio_mesh) :: oct, fixed, holed, filled, target, cloud, wrapped, grid, moved
        integer(int64) :: nflip, nholes, nfaces, npts, nproj, nskip, nit, nfixed
        integer(int64) :: incons
        logical :: wt, conv
        integer :: ierr, i, j
        real(real64) :: oct_points(3, 6), cloud_points(3, 3), grid_points(3, 16)
        real(real64) :: disp(3, 16), pin(16), pick(3), maxd
        real(real64), allocatable :: out_points(:, :)
        integer(int64) :: oct_conn(3, 8), seven(3, 7), vconn(1, 3), gconn(3, 18)

        oct_points = reshape([ 1.0_real64,  0.0_real64,  0.0_real64, &
                              -1.0_real64,  0.0_real64,  0.0_real64, &
                               0.0_real64,  1.0_real64,  0.0_real64, &
                               0.0_real64, -1.0_real64,  0.0_real64, &
                               0.0_real64,  0.0_real64,  1.0_real64, &
                               0.0_real64,  0.0_real64, -1.0_real64], [3, 6])
        oct_conn = reshape([1_int64, 3_int64, 5_int64, &
                            3_int64, 2_int64, 5_int64, &
                            2_int64, 4_int64, 5_int64, &
                            4_int64, 1_int64, 5_int64, &
                            3_int64, 1_int64, 6_int64, &
                            2_int64, 3_int64, 6_int64, &
                            4_int64, 2_int64, 6_int64, &
                            1_int64, 4_int64, 6_int64], [3, 8])
        ! Flip facet 0 (swap its second and third corners).
        oct_conn(2, 1) = 5_int64
        oct_conn(3, 1) = 3_int64
        call oct%create()
        call oct%set_points(oct_points)
        call oct%add_cell_block('triangle', oct_conn)
        fixed = oct%repair(num_flipped=nflip, inconsistent_pairs_after=incons, &
                           watertight_after=wt, stat=ierr)
        call check(ierr == 0, 'repair succeeded')
        call check(nflip == 1_int64, 'repair rewound exactly the flipped facet')
        call check(incons == 0_int64, 'repair left no inconsistent pair')
        call check(wt, 'repair output is watertight')
        call check(fixed%num_points() == 6_int64, 'repair added no point to a closed surface')
        call fixed%free()
        call oct%free()

        ! Drop one facet: the hole is filled by three triangles and one point.
        seven = oct_conn(:, 2:8)
        call holed%create()
        call holed%set_points(oct_points)
        call holed%add_cell_block('triangle', seven)
        filled = holed%repair(num_holes_filled=nholes, num_faces_added=nfaces, &
                              num_points_added=npts, watertight_after=wt, stat=ierr)
        call check(ierr == 0, 'repair of a holed surface succeeded')
        call check(nholes == 1_int64 .and. nfaces == 3_int64 .and. npts == 1_int64, &
                   'repair filled the hole with a centroid fan')
        call check(wt, 'the filled surface is watertight')
        call check(filled%num_cell_blocks() == 2_int64, 'fill triangles land in a trailing block')
        call filled%free()
        ! fill_holes off leaves it open.
        filled = holed%repair(fill_holes=.false., num_holes_filled=nholes, stat=ierr)
        call check(ierr == 0 .and. nholes == 0_int64, 'repair honours fill_holes=.false.')
        call filled%free()
        ! Roadmap 7.8.6: the flat fill of a triangular hole is one triangle.
        filled = holed%repair(fill_style='flat', num_faces_added=nfaces, num_points_added=npts, &
                              watertight_after=wt, stat=ierr)
        call check(ierr == 0 .and. nfaces == 1_int64 .and. npts == 0_int64 .and. wt, &
                   'repair fills flat')
        if (ierr == 0) call filled%free()
        filled = holed%repair(fill_style='smooth', stat=ierr)
        call check(ierr /= 0, 'repair refuses an unknown fill_style')
        call holed%free()

        ! Shrinkwrap three points onto a z = 0 square, offset 0.25, one point
        ! deselected by an integer-valued weights array.
        call target%create()
        call target%set_points(reshape([0.0_real64, 0.0_real64, 0.0_real64, &
                                        4.0_real64, 0.0_real64, 0.0_real64, &
                                        4.0_real64, 4.0_real64, 0.0_real64, &
                                        0.0_real64, 4.0_real64, 0.0_real64], [3, 4]))
        call target%add_cell_block('triangle', reshape([1_int64, 2_int64, 3_int64, &
                                                        1_int64, 3_int64, 4_int64], [3, 2]))
        cloud_points = reshape([1.0_real64, 1.0_real64, 0.5_real64, &
                                2.0_real64, 2.0_real64, -0.7_real64, &
                                3.0_real64, 1.0_real64, 1.5_real64], [3, 3])
        vconn = reshape([1_int64, 2_int64, 3_int64], [1, 3])
        pick = [1.0_real64, 0.0_real64, 1.0_real64]
        call cloud%create()
        call cloud%set_points(cloud_points)
        call cloud%add_cell_block('vertex', vconn)
        call cloud%add_point_data('pick', pick)
        wrapped = mio_shrinkwrap(cloud, target, offset=0.25_real64, weights='pick', &
                                 num_projected=nproj, num_skipped=nskip, &
                                 max_displacement=maxd, target_watertight=wt, stat=ierr)
        call check(ierr == 0, 'shrinkwrap succeeded')
        call check(nproj == 2_int64 .and. nskip == 1_int64, 'shrinkwrap honoured the selection')
        call check(abs(maxd - 1.25_real64) < 1.0e-12_real64, 'shrinkwrap max displacement')
        call wrapped%get_points(out_points)
        call check(abs(out_points(3, 1) - 0.25_real64) < 1.0e-12_real64, &
                   'shrinkwrap put the first point at the offset height')
        call check(abs(out_points(3, 2) + 0.7_real64) < 1.0e-12_real64, &
                   'shrinkwrap left the deselected point alone')
        call wrapped%free()
        ! An unknown normal weight is refused by name.
        wrapped = mio_shrinkwrap(cloud, target, normal_weight='nope', stat=ierr)
        call check(ierr /= 0, 'shrinkwrap rejects an unknown normal weight')
        call cloud%free()
        call target%free()

        ! Sobolev deformation of a checkerboard on a 3x3 triangle grid with one
        ! corner pinned by array: converges, damps, pins.
        do j = 0, 3
            do i = 0, 3
                grid_points(:, j*4 + i + 1) = [real(i, real64), real(j, real64), 0.0_real64]
                disp(:, j*4 + i + 1) = [0.0_real64, 0.0_real64, &
                                        merge(0.1_real64, -0.1_real64, mod(i + j, 2) == 1)]
            end do
        end do
        do j = 0, 2
            do i = 0, 2
                gconn(:, (j*3 + i)*2 + 1) = [j*4 + i + 1, j*4 + i + 2, j*4 + i + 6]
                gconn(:, (j*3 + i)*2 + 2) = [j*4 + i + 1, j*4 + i + 6, j*4 + i + 5]
            end do
        end do
        pin = 0.0_real64
        pin(1) = 1.0_real64
        call grid%create()
        call grid%set_points(grid_points)
        call grid%add_cell_block('triangle', gconn)
        call grid%add_point_data('d', disp)
        call grid%add_point_data('pin', pin)
        moved = grid%sobolev_deform('d', 2.0_real64, fixed_points_array='pin', &
                                    record_filtered=.true., num_iterations=nit, &
                                    converged=conv, num_fixed=nfixed, &
                                    max_displacement=maxd, stat=ierr)
        call check(ierr == 0, 'sobolev_deform succeeded')
        call check(conv .and. nit > 0_int64, 'sobolev_deform converged')
        call check(nfixed == 1_int64, 'sobolev_deform pinned by array')
        call check(maxd > 0.0_real64 .and. maxd < 0.1_real64, 'sobolev_deform damped the field')
        call moved%get_points(out_points)
        call check(abs(out_points(3, 1)) < 1.0e-15_real64, 'the pinned point did not move')
        call moved%free()
        ! A missing array is refused.
        moved = grid%sobolev_deform('missing', 1.0_real64, stat=ierr)
        call check(ierr /= 0, 'sobolev_deform rejects a missing array')
        call grid%free()
    end subroutine

    !> MDPA content a mesh cannot hold reaches Fortran through mio_format_info,
    !> and survives a write_with_info round trip.
    subroutine check_mdpa_side_channel(prefix)
        character(*), intent(in) :: prefix
        type(mio_mesh) :: dm, dm2
        type(mio_format_info) :: info, info2
        character(:), allocatable :: in_path, out_path
        integer(int64), allocatable :: gconn(:, :), ids(:)
        real(real64), allocatable :: table(:, :), vals(:)
        integer :: u, ierr
        in_path = prefix//'_side.mdpa'
        out_path = prefix//'_side_out.mdpa'
        open (newunit=u, file=in_path, status='replace', action='write')
        write (u, '(a)') 'Begin ModelPartData', '    SOLVER_TYPE static', 'End ModelPartData'
        write (u, '(a)') 'Begin Table 1 TIME VALUE', '    0.0 1.0', '    2.0 3.0', 'End Table'
        write (u, '(a)') 'Begin Nodes', '1 0 0 0', '2 1 0 0', '3 0 1 0', '4 0 0 1', 'End Nodes'
        write (u, '(a)') 'Begin Elements Element3D4N', '1 0 1 2 3 4', 'End Elements'
        write (u, '(a)') 'Begin Geometries Triangle3D3', '7 2 3 4', 'End Geometries'
        write (u, '(a)') 'Begin SubModelPart Part', '    Begin SubModelPart Inner', &
            '        Begin SubModelPartGeometries', '            7', '        End SubModelPartGeometries', &
            '        Begin SubModelPartConstraints', '            1', '        End SubModelPartConstraints', &
            '    End SubModelPart', 'End SubModelPart'
        write (u, '(a)') 'Begin Mesh 5', '    Begin MeshNodes', '        4', &
            '    End MeshNodes', 'End Mesh'
        write (u, '(a)') 'Begin Constraints LinearMasterSlaveConstraint', &
            '    1 1 DISPLACEMENT_X 2 DISPLACEMENT_X 1.0 0.0', 'End Constraints'
        close (u)

        call dm%read(in_path, stat=ierr)
        call check(ierr /= 0, 'plain read refuses the side-channel blocks')
        call dm%read_with_info(in_path, info, stat=ierr)
        call check(ierr == 0, 'read_with_info succeeded')
        call check(info%is_valid(), 'read_with_info returned a side channel')
        call check(info%format() == 'mdpa', 'the side channel is mdpa')
        call check(info%mdpa_count(MIO_MDPA_MODEL_PART_DATA) == 1, 'one ModelPartData item')
        call check(info%mdpa_data_kind(MIO_MDPA_MODEL_PART_DATA, 1, 1) == MIO_MDPA_VALUE_TEXT, &
                   'SOLVER_TYPE is text')
        call check(info%mdpa_data_text(MIO_MDPA_MODEL_PART_DATA, 1, 1) == 'static', &
                   'SOLVER_TYPE value')
        call check(info%mdpa_count(MIO_MDPA_TABLES) == 1, 'one table')
        call check(info%mdpa_string(MIO_MDPA_TABLES, 1, 0) == '1 TIME VALUE', 'table header')
        table = info%mdpa_table(1)
        call check(size(table, 1) == 2 .and. size(table, 2) == 2, 'table is 2 x 2')
        call check(abs(table(2, 1) - 2.0_real64) < 1.0e-12_real64, 'table(row 2, col 1)')
        gconn = info%mdpa_geometry(1)
        call check(size(gconn, 1) == 3 .and. size(gconn, 2) == 1, 'geometry conn is (3, 1)')
        call check(gconn(1, 1) == 2 .and. gconn(3, 1) == 4, 'geometry conn is 1-based points')
        ids = info%mdpa_ids(MIO_MDPA_GEOMETRIES, 1, 1)
        call check(size(ids) == 1 .and. ids(1) == 7, 'geometry ids are the file ids')
        call check(info%mdpa_string(MIO_MDPA_SUBMODELPARTS, 1, 0) == 'Part/Inner', 'nested part name')
        ids = info%mdpa_ids(MIO_MDPA_SUBMODELPARTS, 1, 1)
        call check(size(ids) == 1 .and. ids(1) == 7, 'geometry membership is raw ids, not 1-based rows')
        ids = info%mdpa_ids(MIO_MDPA_SUBMODELPARTS, 1, 2)
        call check(size(ids) == 1 .and. ids(1) == 1, 'constraint membership is raw ids')
        call check(info%mdpa_int(MIO_MDPA_MESH_BLOCKS, 1, 0) == 5_int64, 'Mesh block id')
        ids = info%mdpa_ids(MIO_MDPA_MESH_BLOCKS, 1, 0)
        call check(size(ids) == 1 .and. ids(1) == 4, 'Mesh block nodes are 1-based points')
        call check(info%mdpa_string(MIO_MDPA_RAW_BLOCKS, 1, 2) == 'End Constraints', &
                   'raw block terminator')
        vals = info%mdpa_data_values(MIO_MDPA_MODEL_PART_DATA, 1, 1)
        call check(size(vals) == 0, 'a text entry has no numbers')

        call dm%write_with_info(out_path, info, stat=ierr)
        call check(ierr == 0, 'write_with_info succeeded')
        call dm2%read_with_info(out_path, info2, stat=ierr)
        call check(ierr == 0, 'the written deck reads back')
        call check(info2%mdpa_count(MIO_MDPA_RAW_BLOCKS) == 1, 'the raw block survived')
        call check(info2%mdpa_count(MIO_MDPA_GEOMETRIES) == 1, 'the geometry survived')
        ids = info2%mdpa_ids(MIO_MDPA_SUBMODELPARTS, 1, 1)
        call check(size(ids) == 1 .and. ids(1) == 7, 'geometry membership survived')
        ids = info2%mdpa_ids(MIO_MDPA_SUBMODELPARTS, 1, 2)
        call check(size(ids) == 1 .and. ids(1) == 1, 'constraint membership survived')
        call dm%write_with_info(prefix//'_side_out.vtu', info, stat=ierr)
        call check(ierr /= 0, 'an mdpa side channel is refused for vtu')

        call info2%free()
        call info%free()
        call check(.not. info%is_valid(), 'side channel invalid after free')
        call dm2%free()
        call dm%free()
    end subroutine

    !> The square [-1, 1]^2 as 32 triangles.
    subroutine math_square(m, step)
        type(mio_mesh), intent(out) :: m
        integer, intent(in) :: step
        real(real64) :: pts(3, 25), turn(2, 25), saddle(2, 25), bowl(25), wave(25), x, y
        integer(int64) :: tris(3, 32)
        integer :: ix, iy, k, a
        k = 0
        do iy = 0, 4
            do ix = 0, 4
                k = k + 1
                x = 0.5_real64 * ix - 1.0_real64
                y = 0.5_real64 * iy - 1.0_real64
                pts(:, k) = [x, y, 0.0_real64]
                turn(:, k) = [-y, x]
                saddle(:, k) = [x, -y]
                bowl(k) = x * x + y * y
                wave(k) = cos(0.4_real64 * step) * x + sin(0.4_real64 * step) * y
            end do
        end do
        k = 0
        do iy = 0, 3
            do ix = 0, 3
                a = 5 * iy + ix + 1
                tris(:, k + 1) = [a, a + 1, a + 6]
                tris(:, k + 2) = [a, a + 6, a + 5]
                k = k + 2
            end do
        end do
        call m%create()
        call m%set_points(pts)
        call m%add_cell_block('triangle', tris)
        call m%add_point_data('turn', turn)
        call m%add_point_data('saddle', saddle)
        call m%add_point_data('bowl', bowl)
        call m%add_point_data('wave', wave)
    end subroutine

    !> Roadmap 15: metrics, vortex criteria, topology, Hodge, mortar, POD and DMD.
    subroutine check_math_on_meshes(prefix)
        character(*), intent(in) :: prefix
        type(mio_mesh) :: m, r
        type(mio_sequence) :: waves
        type(mio_dec) :: dec
        type(mio_csr) :: d, mass, p
        type(mio_error_metric_report) :: em
        type(mio_vortex_criteria_report) :: vc
        type(mio_vector_field_topology_report) :: vt
        type(mio_helmholtz_hodge_report) :: hh
        type(mio_mortar_interface_report) :: mi
        type(mio_sequence_pod_report) :: pod
        type(mio_sequence_dmd_report) :: dmd
        character(1) :: digit
        integer :: k, ierr

        call math_square(m, 0)
        r = m%error_metric('bowl', 100.0_real64, report=em, stat=ierr)
        call check(ierr == 0 .and. abs(em%complexity - 100.0_real64) < 1.0e-6_real64, 'error_metric')
        call r%free()
        r = m%vortex_criteria('turn', criteria=[character(10) :: 'q', 'wall_shear'], &
                              report=vc, stat=ierr)
        call check(ierr == 0 .and. vc%num_wall_facets == 16, 'vortex_criteria')
        call check(abs(vc%wall_area - 8.0_real64) < 1.0e-12_real64, 'the wall is the perimeter')
        call r%free()
        r = m%vortex_criteria('turn', criteria=['swirl'], stat=ierr)
        call check(ierr /= 0, 'vortex_criteria refuses an unknown criterion')
        r = m%vector_field_topology('saddle', report=vt, stat=ierr)
        call check(ierr == 0 .and. vt%num_saddles == 1 .and. vt%num_separatrices == 4, &
                   'vector_field_topology')
        call r%free()
        r = m%helmholtz_hodge('saddle', report=hh, stat=ierr)
        call check(ierr == 0 .and. abs(hh%energy_exact - hh%energy) < 1.0e-10_real64, &
                   'helmholtz_hodge')
        call r%free()
        dec = mio_dec_operators(m, stat=ierr)
        call check(ierr == 0 .and. dec%dim == 2, 'dec_operators')
        call check(25 - size(dec%edges, 2) + size(dec%faces, 2) == 1, 'Euler characteristic')
        call check(abs(sum(dec%star0) - 4.0_real64) < 1.0e-12_real64, 'star0 sums to the area')
        dec = mio_dec_operators(m, star='round', stat=ierr)
        call check(ierr /= 0, 'dec_operators refuses an unknown star')
        call mio_mortar_interface(m, m, d, mass, p, quadrature=r, report=mi, stat=ierr)
        call check(ierr == 0 .and. abs(mi%overlap_area - 4.0_real64) < 1.0e-12_real64, &
                   'mortar_interface')
        call check(r%num_points() == mi%num_quadrature, 'the mortar quadrature')
        call r%free()
        call m%free()

        do k = 0, 8
            call math_square(m, k)
            write (digit, '(i1)') k
            call m%write(prefix//'_wave_'//digit//'.vtu')
            call m%free()
        end do
        call waves%open(prefix//'_wave_*.vtu', stat=ierr)
        call check(ierr == 0, 'the wave sequence opens')
        r = waves%pod('wave', report=pod, stat=ierr)
        call check(ierr == 0 .and. pod%num_modes == 2 .and. pod%randomized == 0, 'sequence pod')
        call r%free()
        r = waves%dmd('wave', time_step=1.0_real64, report=dmd, stat=ierr)
        call check(ierr == 0 .and. dmd%rank == 2 .and. dmd%residual < 1.0e-10_real64, 'sequence dmd')
        call r%free()
        call waves%free()
    end subroutine

    ! Twice the call's one-digit `n`; without one, a failure.
    subroutine twice(arguments, result, failed)
        character(*), intent(in) :: arguments
        character(:), allocatable, intent(out) :: result
        logical, intent(inout) :: failed
        integer :: at, n
        character(8) :: text
        at = index(arguments, ':')
        failed = at == 0
        result = 'no n'
        if (failed) return
        read (arguments(at + 1:at + 1), *) n
        write (text, '(i0)') 2 * n
        result = trim(text)
    end subroutine

    subroutine check_mcp_server()
        type(mio_mcp_server) :: server
        character(:), allocatable :: reply, err
        integer :: ierr
        character(*), parameter :: schema = '{"type":"object","properties":{"n":{"type":"integer"}}}'
        character(*), parameter :: head = '{"jsonrpc":"2.0","id":1,"method":'
        character(*), parameter :: run = head//'"tools/call","params":{"name":'
        call server%create(root='.', tools=['formats'], name='solver', stat=ierr)
        call check(ierr == 0 .and. server%is_valid(), 'mcp server create')
        call server%handle(head//'"initialize"}', reply)
        call check(index(reply, '"name":"solver"') > 0, 'mcp initialize')
        call server%handle('{"jsonrpc":"2.0","method":"notifications/initialized"}', reply)
        call check(len(reply) == 0, 'an mcp notification gets no reply')
        call server%add_tool('double', 'Twice n.', twice, schema)
        call server%add_tool('formats', '', twice, stat=ierr, errmsg=err)
        call check(ierr /= 0 .and. index(err, 'already') > 0, 'mcp tool names are unique')
        call server%handle(run//'"double","arguments":{"n":4}}}', reply)
        call check(index(reply, '"text":"8"') > 0, 'an mcp tool in Fortran')
        call server%handle(run//'"double","arguments":{}}}', reply)
        call check(index(reply, 'no n') > 0, 'an mcp tool in Fortran that fails')
        call server%handle(run//'"formats"}}', reply)
        call check(index(reply, 'readable') > 0, 'a built-in mcp tool')
        call server%free()
        call server%free()
        call server%create(root='', stat=ierr)
        call check(ierr /= 0, 'an empty mcp root is refused')
    end subroutine

    subroutine check(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            fails = fails + 1
            write (error_unit, '(a)') 'FAIL: '//what
        end if
    end subroutine

end program test_fortran_api
