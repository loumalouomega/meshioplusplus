function r = wrap(mesh, varargin)
%WRAP  A new closed manifold surface round what a surface encloses.
%   R = mio.wrap(MESH, ...). For surfaces past mending: soups, overlapping
%   bodies, large holes. The new surface follows the winding number of the
%   input, or a distance to it with an offset. It has no data and no regions of
%   the input unless transfer_data is set. With local, only the places with
%   defects are rebuilt and every other cell stays as it is. Options:
%     'cell_size'        the size of the lattice cells at the input (0.01)
%     'offset'           everything within this distance of the input counts as
%                        inside (0)
%     'relative'         cell_size and offset are fractions of the bounding-box
%                        diagonal (true)
%     'isovalue'         the winding number that counts as inside, between 0 and
%                        1 (0.5)
%     'project'          move the points onto the input where it is near (not
%                        with an offset) (true)
%     'max_cells'        the most lattice cells to make (20000000)
%     'sharp_edges'      put points on the edges and corners of the input
%                        (false)
%     'feature_angle'    the least angle between two faces that makes the edge
%                        between them sharp, in degrees (30)
%     'close_gaps'       fill the gaps up to this width without making the rest
%                        thicker; 0 for none; in the units of cell_size (0)
%     'transfer_data'    give the new cells and points the data and the cell
%                        regions of the nearest input (false)
%     'local'            rebuild only the places with defects and keep every
%                        other cell (false)
%     'rings'            with local: rings of cells round a defect to rebuild as
%                        well (1)
%     'max_hole_size'    with local: the longest bounding-box diagonal of a hole
%                        to close, in the units of cell_size; 0 for no limit
%                        (0.1)
%     'keep_boundaries'  with local: regions whose holes stay open: side
%                        regions, cell regions of lines or point regions ({})
%   R is a struct: mesh, the new mesh, and report_json, the report as JSON text
%   (jsondecode reads it), whose ids are 0-based.

    o = mio.internal.opts(varargin, {'cell_size', 0.01, 'offset', 0, 'relative', true, ...
        'isovalue', 0.5, 'project', true, 'max_cells', 20000000, 'sharp_edges', false, ...
        'feature_angle', 30, 'close_gaps', 0, 'transfer_data', false, 'local', false, ...
        'rings', 1, 'max_hole_size', 0.1, 'keep_boundaries', {}}, 'mio.wrap');
    r = meshioplusplus_mex('mio_wrap', mesh, double(o.cell_size), double(o.offset), ...
        logical(o.relative), double(o.isovalue), logical(o.project), double(o.max_cells), ...
        logical(o.sharp_edges), double(o.feature_angle), double(o.close_gaps), ...
        logical(o.transfer_data), logical(o.local), double(o.rings), ...
        double(o.max_hole_size), o.keep_boundaries);
end
