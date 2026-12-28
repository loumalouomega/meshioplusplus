function r = mortar_interface(slave, master, varargin)
%MORTAR_INTERFACE  Mortar matrices between two non-matching surfaces.
%   The matrices that carry a point field from the surface of MASTER to the
%   non-matching one of SLAVE: d (slave x master points), m (slave x slave) and,
%   with the dual basis, the projection p = m^-1 d.
%   Options:
%   - 'slave_region' (''): the slave surface's side or cell region; empty is all
%     of it
%   - 'master_region' (''): the same for the master
%   - 'basis' ('dual'): "dual" or "standard"
%   - 'max_gap' (0): the greatest distance between the surfaces; 0 is a tenth of
%     the mean edge
%   - 'normal_angle' (45): the greatest angle between facets, in degrees
%   - 'order' (0): the degree of the quadrature; 0 picks it
%   - 'return_quadrature' (false): also return the quadrature points
%   Returns a struct: d, m, p, quadrature, num_slave_facets, num_master_facets,
%   num_pairs, num_quadrature, num_partial, num_uncovered, num_lumped,
%   slave_area, master_area, overlap_area, gap and max_gap. See
%   doc/mortar_interface.md.

    o = mio.internal.opts(varargin, {'slave_region', '', 'master_region', '', ...
        'basis', 'dual', 'max_gap', 0, 'normal_angle', 45, 'order', 0, ...
        'return_quadrature', false}, 'mio.mortar_interface');
    r = meshioplusplus_mex('mio_mortar_interface', slave, master, ...
        mio.internal.str(o.slave_region, 'slave_region'), ...
        mio.internal.str(o.master_region, 'master_region'), ...
        mio.internal.str(o.basis, 'basis'), double(o.max_gap), double(o.normal_angle), ...
        double(o.order), logical(o.return_quadrature));
end
