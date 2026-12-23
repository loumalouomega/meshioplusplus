function r = repair(mesh, varargin)
%REPAIR  Repair a surface's orientation, holes and pinched vertices.
%   Options: 'fix_orientation' (true), 'orient_outward' (true), 'fill_holes'
%   (true), 'split_non_manifold' (true), 'max_hole_edges' (10; <= 0 no
%   limit), 'weld_tolerance' (0: no weld), 'record_provenance' (false) and
%   'fill_style' ('fan', 'flat' or 'curved'; roadmap 7.8.6), 'orient' ('none',
%   'consistent' or 'outward', in place of the two orientation flags; 'outward'
%   also turns a cavity's wall inward), 'max_hole_size' (0; leave holes above
%   this fraction of the bounding-box diagonal open) and 'refine' (true; let
%   'flat' and 'curved' patches add points).
%   Returns a struct: mesh, quality_before, quality_after (structs of
%   boundary_edges, non_manifold_edges, inconsistent_pairs,
%   degenerate_triangles, watertight), num_flipped, num_components,
%   largest_component, num_oriented_outward, num_unorientable,
%   num_vertices_split, num_holes_detected, num_holes_filled,
%   num_holes_skipped, num_faces_added, num_points_added and points_welded.

    o = mio.internal.opts(varargin, {'fix_orientation', true, 'orient_outward', true, ...
        'fill_holes', true, 'split_non_manifold', true, 'max_hole_edges', 10, ...
        'weld_tolerance', 0, 'record_provenance', false, 'fill_style', 'fan', 'orient', '', ...
        'max_hole_size', 0, 'refine', true}, 'mio.repair');
    if isempty(o.orient)
        turn = 0;
    else
        turn = 1 + mio.internal.choice(o.orient, {'none', 'consistent', 'outward'}, 'orient');
    end
    style = mio.internal.choice(o.fill_style, {'fan', 'flat', 'curved'}, 'fill_style');
    r = meshioplusplus_mex('mio_repair', mesh, logical(o.fix_orientation), ...
        logical(o.orient_outward), logical(o.fill_holes), logical(o.split_non_manifold), ...
        double(o.max_hole_edges), double(o.weld_tolerance), logical(o.record_provenance), ...
        double(style), double(turn), double(o.max_hole_size), logical(o.refine));
end
