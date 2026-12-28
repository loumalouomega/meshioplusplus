function r = pillow_hex(mesh, varargin)
%PILLOW_HEX  Insert a sheet of hexahedra under a skin.
%   Double the points of the skin of a set of hexahedra, shrink the set away
%   from it and fill the gap with one hexahedron per face, then optimise around
%   the sheet.
%   Options:
%   - 'region' (''): a cell or side region to pillow; empty for the whole skin
%   - 'thickness' (0.3): the sheet's thickness over the shortest edge at a
%     point; in (0, 0.5)
%   - 'iterations' (3): rounds of optimisation; 0 leaves the points where they
%     were put
%   - 'rings' (4): edges from the sheet the optimisation reaches
%   - 'hold_interfaces' (true): keep the points between cells of different cell
%     regions or blocks
%   - 'record_layer' (false): attach pillow:layer cell data
%   Returns a struct: mesh, num_pillows, num_new_points, num_added,
%   num_multi_face_before, num_multi_face_after, min_scaled_jacobian_before,
%   min_scaled_jacobian_after and warnings (n x 1 cellstr). See
%   doc/pillow_hex.md.

    o = mio.internal.opts(varargin, {'region', '', 'thickness', 0.3, 'iterations', 3, ...
        'rings', 4, 'hold_interfaces', true, 'record_layer', false}, 'mio.pillow_hex');
    r = meshioplusplus_mex('mio_pillow_hex', mesh, mio.internal.str(o.region, 'region'), ...
        double(o.thickness), double(o.iterations), double(o.rings), ...
        logical(o.hold_interfaces), logical(o.record_layer));
    r = mio.internal.split_warnings(r);
end
