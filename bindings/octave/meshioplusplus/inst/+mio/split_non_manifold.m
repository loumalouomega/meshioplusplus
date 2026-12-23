function r = split_non_manifold(mesh, varargin)
%SPLIT_NON_MANIFOLD  Cut a surface apart where it is not manifold.
%   R = mio.split_non_manifold(MESH, ...). Edges used by more than two faces are
%   cut so that at most two faces share each, and points whose faces form
%   several fans get one copy per fan. No face is added or removed and nothing
%   moves. Options:
%     'vertices'           split the points whose faces form several fans (true)
%     'edges'              split the edges used by more than two faces (true)
%     'record_parent_ids'  attach repair:parent_cell and repair:source_point
%                          (false)
%   R is a struct: mesh, the new mesh, and report_json, the report as JSON text
%   (jsondecode reads it), whose ids are 0-based.

    o = mio.internal.opts(varargin, {'vertices', true, 'edges', true, ...
        'record_parent_ids', false}, 'mio.split_non_manifold');
    r = meshioplusplus_mex('mio_split_non_manifold', mesh, logical(o.vertices), ...
        logical(o.edges), logical(o.record_parent_ids));
end
