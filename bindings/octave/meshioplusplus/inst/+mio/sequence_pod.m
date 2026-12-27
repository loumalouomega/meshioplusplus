function r = sequence_pod(seq, field, varargin)
%SEQUENCE_POD  Proper orthogonal decomposition of a sequence.
%   The mass-orthonormal modes that hold the most energy of a field over time,
%   out of core.
%   FIELD: the numeric array to decompose.
%   Options:
%   - 'location' ('point'): "point" or "cell"
%   - 'num_modes' (10): modes to return at most
%   - 'method' ('auto'): "auto", "snapshots" or "randomized"
%   - 'oversampling' (10): extra directions of the randomized sketch
%   - 'power_iterations' (1): passes that refine the sketch
%   - 'seed' (0): seed of the sketch
%   - 'max_snapshots' (64): the most steps held in memory at once
%   - 'subtract_mean' (true): decompose the fluctuation about the mean
%   - 'mass_weighted' (true): weigh by the lumped mass
%   Returns a struct: mesh, num_steps, num_modes, num_reads, total_energy,
%   captured_energy and randomized. See doc/modal_decomposition.md.

    o = mio.internal.opts(varargin, {'location', 'point', 'num_modes', 10, ...
        'method', 'auto', 'oversampling', 10, 'power_iterations', 1, 'seed', 0, ...
        'max_snapshots', 64, 'subtract_mean', true, ...
        'mass_weighted', true}, 'mio.sequence_pod');
    r = meshioplusplus_mex('mio_sequence_pod', seq, mio.internal.str(field, 'field'), ...
        mio.internal.str(o.location, 'location'), double(o.num_modes), ...
        mio.internal.str(o.method, 'method'), double(o.oversampling), ...
        double(o.power_iterations), double(o.seed), double(o.max_snapshots), ...
        logical(o.subtract_mean), logical(o.mass_weighted));
end
