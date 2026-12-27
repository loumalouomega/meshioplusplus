function r = vortex_criteria(mesh, velocity, varargin)
%VORTEX_CRITERIA  Vortex criteria and wall shear stress.
%   Compute Q, lambda2, Delta, enstrophy, normalized helicity and the wall shear
%   stress of a velocity field from one gradient per cell, into vortex:* arrays.
%   VELOCITY: the 2- or 3-component point field.
%   Options:
%   - 'criteria' ({}): of q, lambda2, delta, enstrophy, helicity, wall_shear,
%     all; none is every one but wall_shear
%   - 'method' ('green-gauss'): "green-gauss" or "least-squares"
%   - 'location' ('cell'): where the criteria go: "cell" or "point"
%   - 'viscosity' (1): the dynamic viscosity of the wall shear
%   - 'wall_regions' ({}): the side regions that are walls; none is every outer
%     facet
%   - 'wall_facets' (false): also return the walls as cells, with their own
%     stress
%   - 'overwrite' (false): replace existing vortex:* arrays
%   Returns a struct: mesh, num_skipped, num_fallback, num_wall_facets,
%   num_wall_skipped, wall_area and wall_force. See doc/vortex_criteria.md.

    o = mio.internal.opts(varargin, {'criteria', {}, 'method', 'green-gauss', ...
        'location', 'cell', 'viscosity', 1, 'wall_regions', {}, 'wall_facets', false, ...
        'overwrite', false}, 'mio.vortex_criteria');
    r = meshioplusplus_mex('mio_vortex_criteria', mesh, ...
        mio.internal.str(velocity, 'velocity'), ...
        mio.internal.cellstr_arg(o.criteria, 'criteria'), ...
        mio.internal.str(o.method, 'method'), mio.internal.str(o.location, 'location'), ...
        double(o.viscosity), mio.internal.cellstr_arg(o.wall_regions, 'wall_regions'), ...
        logical(o.wall_facets), logical(o.overwrite));
end
