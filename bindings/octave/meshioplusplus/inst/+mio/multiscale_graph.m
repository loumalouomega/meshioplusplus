function g = multiscale_graph(mesh, varargin)
%MULTISCALE_GRAPH  The mesh's graph and its coarsenings: a struct with levels
%   (a struct array, the finest first), world_edge_index and world_edge_features.
%   A level holds points (n x d), edge_index (e x 2, 1-based), edge_features
%   (e x (d + 1)), ids (the nodes the next level keeps), and indptr, indices and
%   weights (the interpolation from the next level); [] where absent.
%   Options: 'num_levels' (3), 'coarsening' ('bistride', 'decimate',
%   'agglomerate'), 'kind' ('node', 'cell'; [] for the coarsening's), 'ratio'
%   (0.25), 'edge_features' (true), 'world_radius' (0).

    o = mio.internal.opts(varargin, {'num_levels', 3, 'coarsening', 'bistride', ...
        'kind', [], 'ratio', 0.25, 'edge_features', true, 'world_radius', 0}, ...
        'mio.multiscale_graph');
    kind = '';
    if ~isempty(o.kind)
        kind = mio.internal.str(o.kind, 'kind');
    end
    g = meshioplusplus_mex('mio_multiscale_graph', mesh, double(o.num_levels), ...
        mio.internal.str(o.coarsening, 'coarsening'), kind, double(o.ratio), ...
        double(o.edge_features), double(o.world_radius));
end
