function r = error_metric(mesh, array, target_vertices, varargin)
%ERROR_METRIC  Size a mesh from a field's recovered Hessian.
%   Recover the Hessian of a point field patch by patch and turn it into the
%   anisotropic metric that spends target_vertices where the interpolation error
%   is, ready for adapt.
%   ARRAY: the one-component point field.
%   TARGET_VERTICES: the vertex count to aim at.
%   Options:
%   - 'norm' (2): the L^p norm of the error (at least 1); 0 is infinity
%   - 'hmin' (0): the smallest size asked; 0 open
%   - 'hmax' (0): the largest; 0 is the mesh's diagonal
%   - 'gradation' (0): the largest growth per unit length (> 1); 0 skips
%   - 'output' ('metric'): the metric's point-data name
%   - 'overwrite' (false): replace an existing array of that name
%   Returns a struct: mesh, complexity, max_anisotropy, num_graded and
%   num_unrecovered. See doc/error_metric.md.

    o = mio.internal.opts(varargin, {'norm', 2, 'hmin', 0, 'hmax', 0, 'gradation', 0, ...
        'output', 'metric', 'overwrite', false}, 'mio.error_metric');
    r = meshioplusplus_mex('mio_error_metric', mesh, mio.internal.str(array, 'array'), ...
        double(target_vertices), double(o.norm), double(o.hmin), double(o.hmax), ...
        double(o.gradation), mio.internal.str(o.output, 'output'), logical(o.overwrite));
end
