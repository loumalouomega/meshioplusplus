function r = check_curved_jacobian(mesh, varargin)
%CHECK_CURVED_JACOBIAN  Prove that curved cells are valid everywhere.
%   Bound the Jacobian determinant of every cell of orders 1 to 4 by its
%   Bernstein coefficients, splitting the cell until its sign is proved, and
%   attach the cell data curved:bound, curved:sampled, curved:scaled and
%   curved:status.
%   Options:
%   - 'attach' (true): attach the four curved:* cell data
%   - 'tighten' (false): close the gap between the two bounds of valid cells to
%     a hundredth, instead of stopping at the proof
%   - 'max_parts' (4096): parts a cell may be split into before it is left
%     undecided
%   Returns a struct: mesh, num_checked, num_valid, num_invalid, num_undecided,
%   num_skipped, worst_cell, min_bound, min_sampled, min_scaled and warnings (n
%   x 1 cellstr). See doc/untangle_curved.md.

    o = mio.internal.opts(varargin, {'attach', true, 'tighten', false, ...
        'max_parts', 4096}, 'mio.check_curved_jacobian');
    r = meshioplusplus_mex('mio_check_curved_jacobian', mesh, logical(o.attach), ...
        logical(o.tighten), double(o.max_parts));
    r = mio.internal.split_warnings(r);
end
