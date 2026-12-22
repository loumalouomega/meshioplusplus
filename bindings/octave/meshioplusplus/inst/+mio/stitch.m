function r = stitch(mesh, varargin)
%STITCH  Join the boundary edges of a surface that lie on each other.
%   R = mio.stitch(MESH, ...). Boundary edges that run opposite ways between the
%   same places within the tolerance are joined, the lower point staying, and
%   edges are cut where a boundary point lies on them (T-junctions). Options:
%     'tolerance'              how far apart two points may be to be joined
%                              (1e-06)
%     'relative'               tolerance is a fraction of the bounding-box
%                              diagonal (true)
%     't_junctions'            cut edges where a boundary point lies on them
%                              (true)
%     'only_within_component'  join only edges of one connected component
%                              (false)
%     'record_parent_ids'      attach repair:parent_cell and repair:source_point
%                              (false)
%   R is a struct: mesh, the new mesh, and report_json, the report as JSON text
%   (jsondecode reads it), whose ids are 0-based.

    o = mio.internal.opts(varargin, {'tolerance', 1e-06, 'relative', true, ...
        't_junctions', true, 'only_within_component', false, ...
        'record_parent_ids', false}, 'mio.stitch');
    r = meshioplusplus_mex('mio_stitch', mesh, double(o.tolerance), logical(o.relative), ...
        logical(o.t_junctions), logical(o.only_within_component), ...
        logical(o.record_parent_ids));
end
