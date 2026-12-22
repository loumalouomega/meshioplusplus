function r = wrap(mesh, varargin)
%WRAP  A new closed manifold surface round what a surface encloses.
%   R = mio.wrap(MESH, ...). For surfaces past mending: soups, overlapping
%   bodies, large holes. The new surface follows the winding number of the
%   input, or a distance to it with an offset. It has no data and no regions of
%   the input; interpolate brings data over. Options:
%     'cell_size'  the size of the lattice cells at the input (0.01)
%     'offset'     everything within this distance of the input counts as inside
%                  (0)
%     'relative'   cell_size and offset are fractions of the bounding-box
%                  diagonal (true)
%     'isovalue'   the winding number that counts as inside, between 0 and 1
%                  (0.5)
%     'project'    move the points onto the input where it is near (not with an
%                  offset) (true)
%     'max_cells'  the most lattice cells to make (20000000)
%   R is a struct: mesh, the new mesh, and report_json, the report as JSON text
%   (jsondecode reads it), whose ids are 0-based.

    o = mio.internal.opts(varargin, {'cell_size', 0.01, 'offset', 0, 'relative', true, ...
        'isovalue', 0.5, 'project', true, 'max_cells', 20000000}, 'mio.wrap');
    r = meshioplusplus_mex('mio_wrap', mesh, double(o.cell_size), double(o.offset), ...
        logical(o.relative), double(o.isovalue), logical(o.project), double(o.max_cells));
end
