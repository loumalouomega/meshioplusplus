function r = fix_cell_orientation(mesh, varargin)
%FIX_CELL_ORIENTATION  Turn the mirrored volume cells of a mesh right side out.
%   R = mio.fix_cell_orientation(MESH, ...). A volume cell whose corners are all
%   inside out is renumbered. A cell with corners of both signs is tangled: it
%   is left alone and counted, for untangle. Options:
%     'types'  the cell types to look at; all when not given ({})
%   R is a struct: mesh, the new mesh, and report_json, the report as JSON text
%   (jsondecode reads it), whose ids are 0-based.

    o = mio.internal.opts(varargin, {'types', {}}, 'mio.fix_cell_orientation');
    r = meshioplusplus_mex('mio_fix_cell_orientation', mesh, o.types);
end
