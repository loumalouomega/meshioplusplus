function r = dec_operators(mesh, varargin)
%DEC_OPERATORS  Exterior derivatives and Hodge stars of a mesh.
%   The discrete exterior calculus of a mesh of triangles or tetrahedra.
%   Options: 'star' ('cotan', 'circumcentric' or 'barycentric') and 'positive'
%   (false: raise star entries that are not positive). Returns a struct: edges
%   and faces (one row of 0-based points each, as the matrices' indices), the
%   incidence matrices d0, d1 and d2 (each as mio.mesh_operator returns it), the
%   diagonals star0 to star3, dim, num_clamped and num_degenerate. See
%   doc/dec_operators.md.

    o = mio.internal.opts(varargin, {'star', 'cotan', 'positive', false}, 'mio.dec_operators');
    r = meshioplusplus_mex('mio_dec_operators', mesh, mio.internal.str(o.star, 'star'), ...
        logical(o.positive));
end
