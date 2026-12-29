function r = untangle_curved(mesh, varargin)
%UNTANGLE_CURVED  Untangle curved cells until they are proved valid.
%   Move the nodes on the edges and faces and inside curved cells, then the
%   inner corners, by a moving log barrier until every cell's Jacobian
%   determinant is proved positive.
%   Options:
%   - 'fix_boundary' (true): keep the points on the mesh's boundary
%   - 'frozen' ([]): more points to keep: one entry per point, nonzero keeps it
%   - 'move_corners' (true): move inner corners too, once the other nodes have
%     settled
%   - 'target' (0.1): the least Bernstein coefficient to reach, as a part of the
%     straight cell's determinant; in [0, 1)
%   - 'max_iterations' (100): sweeps at most for each of the two rounds
%   - 'rings' (1): rings of cells around one short of the target whose nodes
%     move
%   Returns a struct: mesh, num_checked, num_skipped, num_invalid_before,
%   num_invalid_after, num_moved, iterations, min_scaled_before,
%   min_scaled_after, max_displacement and warnings (n x 1 cellstr). See
%   doc/untangle_curved.md.

    o = mio.internal.opts(varargin, {'fix_boundary', true, 'frozen', [], ...
        'move_corners', true, 'target', 0.1, 'max_iterations', 100, ...
        'rings', 1}, 'mio.untangle_curved');
    r = meshioplusplus_mex('mio_untangle_curved', mesh, logical(o.fix_boundary), ...
        double(o.frozen), logical(o.move_corners), double(o.target), ...
        double(o.max_iterations), double(o.rings));
    r = mio.internal.split_warnings(r);
end
