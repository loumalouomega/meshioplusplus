function r = resolve_self_intersections(mesh, varargin)
%RESOLVE_SELF_INTERSECTIONS  Cut the self-intersections out of a surface and close the gaps.
%   R = mio.resolve_self_intersections(MESH, ...). The faces that pass through
%   each other and the faces round them are removed and patched, in rounds,
%   while that lowers the number of intersecting pairs. This is no union of
%   bodies: a component that would lose more than half of its faces is left
%   alone. Options:
%     'ring'                  rings of faces to remove round the intersecting
%                             ones (1)
%     'max_iterations'        rounds at most (10)
%     'max_hole_edges'        the most edges a hole may have to be closed; 0 for
%                             no limit (100)
%     'fill_value'            the floating-point data of the new cells; NaN when
%                             not given (NaN)
%     'region_for_new_cells'  the cell region the new cells join ('')
%     'record_parent_ids'     attach repair:parent_cell and repair:source_point
%                             (false)
%   R is a struct: mesh, the new mesh, and report_json, the report as JSON text
%   (jsondecode reads it), whose ids are 0-based.

    o = mio.internal.opts(varargin, {'ring', 1, 'max_iterations', 10, ...
        'max_hole_edges', 100, 'fill_value', NaN, 'region_for_new_cells', '', ...
        'record_parent_ids', false}, 'mio.resolve_self_intersections');
    r = meshioplusplus_mex('mio_resolve_self_intersections', mesh, double(o.ring), ...
        double(o.max_iterations), double(o.max_hole_edges), double(o.fill_value), ...
        mio.internal.str(o.region_for_new_cells, 'region_for_new_cells'), ...
        logical(o.record_parent_ids));
end
