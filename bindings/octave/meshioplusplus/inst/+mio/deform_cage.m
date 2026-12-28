function r = deform_cage(mesh, cage, cage_deformed, varargin)
%DEFORM_CAGE  Carry a mesh along from a cage to its deformed twin.
%   CAGE is a closed surface of triangles about MESH, and CAGE_DEFORMED the same
%   triangles over other points. Option 'coordinates': 'mean_value' (everywhere,
%   exact for an affine map) or 'green' (inside the cage, turning shapes instead
%   of shearing them). Returns a struct: mesh, num_nodes_moved,
%   max_displacement, num_inverted and num_outside. See doc/deform_cage.md.

    o = mio.internal.opts(varargin, {'coordinates', 'mean_value'}, 'mio.deform_cage');
    r = meshioplusplus_mex('mio_deform_cage', mesh, cage, cage_deformed, ...
        mio.internal.str(o.coordinates, 'coordinates'));
end
