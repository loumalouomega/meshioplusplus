function r = repair_ladder(mesh, varargin)
%REPAIR_LADDER  Repair a surface in rounds of steps, with a diagnosis before and after.
%   R = mio.repair_ladder(MESH, ...). The steps repeat while diagnose counts
%   fewer defects and at most max_rounds times; a round that makes things worse
%   is taken back. With a fallback, what the rounds leave is wrapped, and that
%   is kept when it has fewer defects. Options:
%     'steps'                       the steps of a round, in order: clean,
%                                   split_non_manifold, orient, stitch,
%                                   fill_holes, orient_outward,
%                                   remove_degenerate_faces,
%                                   resolve_self_intersections, remove_islands,
%                                   remove_orphans; the default ones when not
%                                   given ({})
%     'max_rounds'                  rounds at most (3)
%     'weld_tolerance'              the distance within which points are joined
%                                   (1e-09)
%     'relative'                    weld_tolerance is a fraction of the
%                                   bounding-box diagonal (true)
%     'check_intersections'         count self-intersections in the diagnoses
%                                   (true)
%     'resolve_self_intersections'  add that step to the default ones (false)
%     'remove_islands'              add that step to the default ones (false)
%     'stitch_tolerance'            stitch's tolerance, as a fraction of the
%                                   bounding-box diagonal (1e-06)
%     'max_hole_edges'              the most edges a hole may have to be closed;
%                                   0 for no limit (100)
%     'max_hole_size'               the largest hole to close, as a fraction of
%                                   the mesh's bounding-box diagonal; 0 for no
%                                   limit (0.1)
%     'fill_style'                  how a hole is filled: fan, flat or curved
%                                   ('curved')
%     'keep_boundaries'             regions whose holes stay open: side regions,
%                                   cell regions of lines or point regions ({})
%     'needle_ratio'                a triangle whose shortest edge is below this
%                                   fraction of its longest is a needle (0.01)
%     'cap_angle'                   a triangle with an angle of at least this,
%                                   in degrees, is a cap (177)
%     'feature_angle'               the angle of an edge that
%                                   remove_degenerate_faces keeps, in degrees
%                                   (30)
%     'ring'                        rings of faces that
%                                   resolve_self_intersections removes (1)
%     'min_island_diagonal'         remove_islands drops the components below
%                                   this fraction of the mesh's bounding-box
%                                   diagonal (0.01)
%     'fill_value'                  the floating-point data of the new cells;
%                                   NaN when not given (NaN)
%     'region_for_new_cells'        the cell region the new cells join ('')
%     'record_parent_ids'           attach repair:parent_cell and
%                                   repair:source_point (false)
%     'fallback'                    what to do when the rounds leave defects:
%                                   none, local (wrap the places that have some)
%                                   or full (wrap the whole surface) ('none')
%     'fallback_cell_size'          the lattice cells of the fallback, as a
%                                   fraction of the bounding-box diagonal (0.01)
%     'fallback_sharp_edges'        put points on the edges and corners of the
%                                   input in the fallback (false)
%   R is a struct: mesh, the new mesh, and report_json, the report as JSON text
%   (jsondecode reads it), whose ids are 0-based.

    o = mio.internal.opts(varargin, {'steps', {}, 'max_rounds', 3, ...
        'weld_tolerance', 1e-09, 'relative', true, 'check_intersections', true, ...
        'resolve_self_intersections', false, 'remove_islands', false, ...
        'stitch_tolerance', 1e-06, 'max_hole_edges', 100, 'max_hole_size', 0.1, ...
        'fill_style', 'curved', 'keep_boundaries', {}, 'needle_ratio', 0.01, ...
        'cap_angle', 177, 'feature_angle', 30, 'ring', 1, 'min_island_diagonal', 0.01, ...
        'fill_value', NaN, 'region_for_new_cells', '', 'record_parent_ids', false, ...
        'fallback', 'none', 'fallback_cell_size', 0.01, ...
        'fallback_sharp_edges', false}, 'mio.repair_ladder');
    style = mio.internal.choice(o.fill_style, {'fan', 'flat', 'curved'}, 'fill_style');
    fallback = mio.internal.choice(o.fallback, {'none', 'local', 'full'}, 'fallback');
    r = meshioplusplus_mex('mio_repair_ladder', mesh, o.steps, double(o.max_rounds), ...
        double(o.weld_tolerance), logical(o.relative), logical(o.check_intersections), ...
        logical(o.resolve_self_intersections), logical(o.remove_islands), ...
        double(o.stitch_tolerance), double(o.max_hole_edges), double(o.max_hole_size), ...
        double(style), o.keep_boundaries, double(o.needle_ratio), double(o.cap_angle), ...
        double(o.feature_angle), double(o.ring), double(o.min_island_diagonal), ...
        double(o.fill_value), ...
        mio.internal.str(o.region_for_new_cells, 'region_for_new_cells'), ...
        logical(o.record_parent_ids), double(fallback), double(o.fallback_cell_size), ...
        logical(o.fallback_sharp_edges));
end
