function r = fill_holes(mesh, varargin)
%FILL_HOLES  Close the holes of a surface with patches.
%   R = mio.fill_holes(MESH, ...). Each hole is closed by the triangulation of
%   its rim that bends least, refined to the density of the rim and faired,
%   after Liepa (2003). Options:
%     'max_hole_edges'        the most edges a hole may have to be closed; 0 for
%                             no limit (100)
%     'max_hole_size'         the longest bounding-box diagonal of a hole to
%                             close; 0 for no limit (0.1)
%     'relative'              max_hole_size is a fraction of the mesh's
%                             bounding-box diagonal (true)
%     'fill_style'            how a hole is filled: fan, flat or curved
%                             ('curved')
%     'refine'                refine the patch to the density of the rim (true)
%     'density'               the higher, the finer the patch (sqrt(2))
%     'keep_boundaries'       regions whose holes stay open: side regions, cell
%                             regions of lines or point regions ({})
%     'fill_value'            the floating-point data of the new cells; NaN when
%                             not given (NaN)
%     'region_for_new_cells'  the cell region the new cells join ('')
%     'record_parent_ids'     attach repair:parent_cell and repair:source_point
%                             (false)
%   R is a struct: mesh, the new mesh, and report_json, the report as JSON text
%   (jsondecode reads it), whose ids are 0-based.

    o = mio.internal.opts(varargin, {'max_hole_edges', 100, 'max_hole_size', 0.1, ...
        'relative', true, 'fill_style', 'curved', 'refine', true, 'density', sqrt(2), ...
        'keep_boundaries', {}, 'fill_value', NaN, 'region_for_new_cells', '', ...
        'record_parent_ids', false}, 'mio.fill_holes');
    style = mio.internal.choice(o.fill_style, {'fan', 'flat', 'curved'}, 'fill_style');
    r = meshioplusplus_mex('mio_fill_holes', mesh, double(o.max_hole_edges), ...
        double(o.max_hole_size), logical(o.relative), double(style), logical(o.refine), ...
        double(o.density), o.keep_boundaries, double(o.fill_value), ...
        mio.internal.str(o.region_for_new_cells, 'region_for_new_cells'), ...
        logical(o.record_parent_ids));
end
