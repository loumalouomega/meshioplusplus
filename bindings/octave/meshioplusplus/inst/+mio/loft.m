function r = loft(sections, varargin)
%LOFT  Join matching sections into a volume.
%   Join two or more sections of the same connectivity, node by node, into
%   wedges and hexahedra (or quads from curves).
%   SECTIONS: a cell array of two or more meshes with the same cells.
%   Options:
%   - 'subdivisions_per_span' (4): layers between two consecutive sections
%   - 'interpolation' ('catmull-rom'): the curve through each node's places:
%     "linear", "catmull-rom" or "bspline"
%   - 'closed' (false): join the last section to the first
%   - 'cap_ends' (true): close the ends of a swept closed loop of lines with
%     triangles
%   - 'allow_folded' (false): return folded cells, counted, instead of refusing
%     them
%   - 'record_layers' (false): attach loft:layer cell data
%   - 'max_cells' (20000000): refuse more section cells times layers; 0 or less
%     has no limit
%   Returns a struct: mesh, num_layers, num_cells, num_hexahedra, num_wedges,
%   num_quads, num_cap_triangles, num_flipped, num_folded, length,
%   min_scaled_jacobian and warnings (n x 1 cellstr). See doc/sweep_path.md.

    o = mio.internal.opts(varargin, {'subdivisions_per_span', 4, ...
        'interpolation', 'catmull-rom', 'closed', false, 'cap_ends', true, ...
        'allow_folded', false, 'record_layers', false, 'max_cells', 20000000}, 'mio.loft');
    if ~iscell(sections)
        sections = num2cell(sections);
    end
    r = meshioplusplus_mex('mio_loft', sections, double(o.subdivisions_per_span), ...
        mio.internal.str(o.interpolation, 'interpolation'), logical(o.closed), ...
        logical(o.cap_ends), logical(o.allow_folded), logical(o.record_layers), ...
        double(o.max_cells));
    r = mio.internal.split_warnings(r);
end
