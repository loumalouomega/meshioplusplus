function r = helmholtz_hodge(mesh, array, varargin)
%HELMHOLTZ_HODGE  Helmholtz-Hodge decomposition.
%   Split a vector field on triangles or tetrahedra into a gradient, a curl and
%   a harmonic part, orthogonal to each other, with the potential and the stream
%   function.
%   ARRAY: the vector field, or an edge form.
%   Options:
%   - 'location' ('point'): "point", "cell", or "field" for one value per edge
%   - 'star' ('cotan'): "cotan", "circumcentric" or "barycentric"
%   - 'tolerance' (1e-13): the relative residual iterative solves stop at
%   - 'overwrite' (false): replace existing output arrays
%   Returns a struct: mesh, energy, energy_exact, energy_coexact,
%   energy_harmonic, num_edges and num_clamped. See doc/dec_operators.md.

    o = mio.internal.opts(varargin, {'location', 'point', 'star', 'cotan', ...
        'tolerance', 1e-13, 'overwrite', false}, 'mio.helmholtz_hodge');
    r = meshioplusplus_mex('mio_helmholtz_hodge', mesh, mio.internal.str(array, 'array'), ...
        mio.internal.str(o.location, 'location'), mio.internal.str(o.star, 'star'), ...
        double(o.tolerance), logical(o.overwrite));
end
