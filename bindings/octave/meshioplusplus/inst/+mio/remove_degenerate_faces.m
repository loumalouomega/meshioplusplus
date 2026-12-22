function r = remove_degenerate_faces(mesh, varargin)
%REMOVE_DEGENERATE_FACES  Remove the needles and caps of a triangle surface.
%   R = mio.remove_degenerate_faces(MESH, ...). Needles are collapsed and caps
%   are flipped or cut away, where that keeps the surface manifold and turns no
%   face over. Options:
%     'needle_ratio'       a triangle whose shortest edge is below this fraction
%                          of its longest is a needle (0.01)
%     'cap_angle'          a triangle with an angle of at least this, in
%                          degrees, is a cap (177)
%     'max_iterations'     rounds at most (10)
%     'preserve_boundary'  keep the boundary where it is (true)
%     'preserve_features'  keep the edges where the faces meet at more than
%                          feature_angle (true)
%     'feature_angle'      the angle of a feature edge, in degrees (30)
%     'record_parent_ids'  attach repair:parent_cell and repair:source_point
%                          (false)
%   R is a struct: mesh, the new mesh, and report_json, the report as JSON text
%   (jsondecode reads it), whose ids are 0-based.

    o = mio.internal.opts(varargin, {'needle_ratio', 0.01, 'cap_angle', 177, ...
        'max_iterations', 10, 'preserve_boundary', true, 'preserve_features', true, ...
        'feature_angle', 30, 'record_parent_ids', false}, 'mio.remove_degenerate_faces');
    r = meshioplusplus_mex('mio_remove_degenerate_faces', mesh, double(o.needle_ratio), ...
        double(o.cap_angle), double(o.max_iterations), logical(o.preserve_boundary), ...
        logical(o.preserve_features), double(o.feature_angle), ...
        logical(o.record_parent_ids));
end
