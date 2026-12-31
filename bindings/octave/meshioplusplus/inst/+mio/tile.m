function r = tile(mesh, directory, varargin)
%TILE  A surface as OGC 3D Tiles.
%   R = mio.tile(MESH, DIRECTORY, ...) writes the surface of MESH (a volume's
%   skin) as an OGC 3D Tiles 1.1 tileset: tileset.json and a level-of-detail
%   pyramid of .glb tiles, for viewers that stream (roadmap 4.22). Options:
%   'max_triangles' (65536), 'max_depth' (20), 'feature_angle' (30), 'scale'
%   (1: source unit to metres), 'up_axis' ('z', 'y' or 'x'), 'fields' (true),
%   'normals' (true), 'arrays' ({}: every data array), 'overwrite' (false:
%   true replaces an earlier tileset, and nothing else) and 'compression'
%   ('none', or 'meshopt' for the lossless EXT_meshopt_compression in a build
%   with meshoptimizer). R is a struct:
%   num_tiles, num_leaves, num_levels, num_triangles, num_tile_triangles,
%   num_root_triangles, num_oversized, num_bytes, root_error and warnings.
%   See doc/tile.md.

    o = mio.internal.opts(varargin, {'max_triangles', 65536, 'max_depth', 20, ...
        'feature_angle', 30, 'scale', 1, 'up_axis', 'z', 'fields', true, 'normals', true, ...
        'arrays', {}, 'overwrite', false, 'compression', 'none'}, 'mio.tile');
    up_axis = find(strcmp(o.up_axis, {'z', 'y', 'x'}));
    if isempty(up_axis)
        error('meshioplusplus:args', 'mio.tile: ''up_axis'' must be ''z'', ''y'' or ''x''');
    end
    r = meshioplusplus_mex('mio_tile', mesh, directory, double(o.max_triangles), ...
        double(o.max_depth), double(o.feature_angle), double(o.scale), up_axis - 1, ...
        logical(o.fields), logical(o.normals), ...
        mio.internal.cellstr_arg(o.arrays, 'arrays'), logical(o.overwrite), ...
        double(mio.internal.choice(o.compression, {'none', 'meshopt'}, 'compression')));
    if isempty(r.warnings)
        r.warnings = cell(0, 1);
    else
        r.warnings = strsplit(r.warnings, char(10));
        r.warnings = r.warnings(:);
    end
end
