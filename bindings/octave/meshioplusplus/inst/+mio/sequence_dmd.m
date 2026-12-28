function r = sequence_dmd(seq, field, varargin)
%SEQUENCE_DMD  Dynamic mode decomposition of a sequence.
%   The modes of a field over time that grow, decay or oscillate at one rate
%   each, with their rates, frequencies and amplitudes.
%   FIELD: the numeric array to decompose.
%   Options:
%   - 'location' ('point'): "point" or "cell"
%   - 'rank' (0): the rank of the linear map; 0 is every direction above
%     tolerance
%   - 'tolerance' (1e-10): the smallest singular value kept, over the largest
%   - 'delays' (1): consecutive steps stacked into one state
%   - 'sparsity' (0): 0 keeps every mode, towards 1 fewer
%   - 'time_step' (0): the spacing of the steps; 0 takes it from their times
%   - 'method' ('auto'): "auto", "snapshots" or "randomized"
%   - 'oversampling' (10): extra directions of the randomized sketch
%   - 'power_iterations' (1): passes that refine the sketch
%   - 'seed' (0): seed of the sketch
%   - 'max_snapshots' (64): the most steps held in memory at once
%   - 'max_directions' (64): the largest subspace when rank is 0
%   - 'subtract_mean' (false): fit the fluctuation about the mean
%   - 'mass_weighted' (true): weigh by the lumped mass
%   Returns a struct: mesh, num_steps, rank, num_modes, num_reads, time_step and
%   residual. See doc/modal_decomposition.md.

    o = mio.internal.opts(varargin, {'location', 'point', 'rank', 0, 'tolerance', 1e-10, ...
        'delays', 1, 'sparsity', 0, 'time_step', 0, 'method', 'auto', 'oversampling', 10, ...
        'power_iterations', 1, 'seed', 0, 'max_snapshots', 64, 'max_directions', 64, ...
        'subtract_mean', false, 'mass_weighted', true}, 'mio.sequence_dmd');
    r = meshioplusplus_mex('mio_sequence_dmd', seq, mio.internal.str(field, 'field'), ...
        mio.internal.str(o.location, 'location'), double(o.rank), double(o.tolerance), ...
        double(o.delays), double(o.sparsity), double(o.time_step), ...
        mio.internal.str(o.method, 'method'), double(o.oversampling), ...
        double(o.power_iterations), double(o.seed), double(o.max_snapshots), ...
        double(o.max_directions), logical(o.subtract_mean), logical(o.mass_weighted));
end
