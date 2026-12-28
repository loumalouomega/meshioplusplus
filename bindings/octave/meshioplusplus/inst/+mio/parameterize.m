function r = parameterize(mesh, varargin)
%PARAMETERIZE  A UV atlas of a triangle surface.
%   Cuts the surface into charts, flattens and packs them into the unit
%   square; the result is split at the seams (point data 'uv' and
%   'parameterize:parent_point', cell data 'parameterize:chart'). Options:
%   'padding' (0.02), 'max_depth' (8), 'max_stretch' (2), 'method' ('lscm', or
%   'slim' for less stretch and fewer charts), 'slim_iterations' (20) and
%   'pack_method' ('shelf', or 'skyline' for a fuller square). Returns a
%   struct: mesh, num_charts, num_flipped, stretch, packing_efficiency,
%   num_seam_points and distortion.

    o = mio.internal.opts(varargin, {'padding', 0.02, 'max_depth', 8, 'max_stretch', 2, ...
        'method', 'lscm', 'slim_iterations', 20, 'pack_method', 'shelf'}, 'mio.parameterize');
    r = meshioplusplus_mex('mio_parameterize', mesh, double(o.padding), double(o.max_depth), ...
        double(o.max_stretch), mio.internal.str(o.method, 'method'), ...
        double(o.slim_iterations), mio.internal.str(o.pack_method, 'pack_method'));
end
