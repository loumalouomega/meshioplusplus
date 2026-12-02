function r = bake_texture(mesh, array, varargin)
    %BAKE_TEXTURE Bake a point or cell field into a UV-mapped PNG texture.
    o = mio.internal.opts(varargin, ...
        {'width', 512, 'height', 512, 'cmap', 'viridis', ...
         'vmin', [], 'vmax', [], 'component', []}, ...
        'mio.bake_texture');
    if isempty(o.component)
        comp = -1;
    else
        comp = double(o.component) - 1;
    end
    r = meshioplusplus_mex('mio_bake_texture', mesh, mio.internal.str(array, 'array'), ...
        double(o.width), double(o.height), mio.internal.str(o.cmap, 'cmap'), ...
        o.vmin, o.vmax, comp);
    if isempty(r.warnings)
        r.warnings = {};
    else
        r.warnings = strsplit(r.warnings, char(10));
    end
end
