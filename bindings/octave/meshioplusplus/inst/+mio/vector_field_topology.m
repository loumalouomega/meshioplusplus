function r = vector_field_topology(mesh, array, varargin)
%VECTOR_FIELD_TOPOLOGY  Critical points and separatrices of a vector field.
%   Find the zeroes of a vector field, classify each by the eigenvalues of its
%   Jacobian and trace the separatrices of the saddles, as a mesh of vertices
%   and lines.
%   ARRAY: the 2- or 3-component point field.
%   Options:
%   - 'tolerance' (1e-10): the relative residual Newton stops at
%   - 'max_iterations' (50): Newton steps at most
%   - 'merge_tolerance' (1e-6): zeroes closer than this share of the diagonal
%     are one
%   - 'center_tolerance' (0.01): the growth of a center, as a share of its
%     rotation
%   - 'offset' (0.001): where lines start off a saddle, as a share of the
%     diagonal
%   - 'max_length' (2): the longest line, in diagonals
%   - 'max_steps' (0): steps per line; 0 is 20000
%   - 'separatrices' (true): trace the separatrices of the saddles
%   Returns a struct: mesh, num_attracting_nodes, num_repelling_nodes,
%   num_attracting_foci, num_repelling_foci, num_saddles, num_centers,
%   num_degenerate, num_separatrices, num_connected and num_skipped. See
%   doc/vector_field_topology.md.

    o = mio.internal.opts(varargin, {'tolerance', 1e-10, 'max_iterations', 50, ...
        'merge_tolerance', 1e-6, 'center_tolerance', 0.01, 'offset', 0.001, ...
        'max_length', 2, 'max_steps', 0, ...
        'separatrices', true}, 'mio.vector_field_topology');
    r = meshioplusplus_mex('mio_vector_field_topology', mesh, ...
        mio.internal.str(array, 'array'), double(o.tolerance), double(o.max_iterations), ...
        double(o.merge_tolerance), double(o.center_tolerance), double(o.offset), ...
        double(o.max_length), double(o.max_steps), logical(o.separatrices));
end
