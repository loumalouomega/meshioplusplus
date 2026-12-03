function m = openfoam_read_cloud(path, cloud, varargin)
    %OPENFOAM_READ_CLOUD Read an OpenFOAM Lagrangian particle cloud.
    o = mio.internal.opts(varargin, {'time_step', 0, 'lenient', false}, 'mio.openfoam_read_cloud');
    m = meshioplusplus_mex('mio_openfoam_read_cloud', mio.internal.str(path, 'path'), ...
        mio.internal.str(cloud, 'cloud'), double(o.time_step), logical(o.lenient));
end
