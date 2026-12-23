function r = diagnose(mesh, varargin)
%DIAGNOSE  What is wrong with a mesh, in one report.
%   R = mio.diagnose(MESH, ...) reports the defects of the 2-D cells of MESH, as
%   they are stored, and of its volume cells, with its quality and a verdict. The
%   mesh is not changed. Options:
%     'tolerance'            the length below which two things coincide, as a
%                            fraction of the bounding-box diagonal (1e-9)
%     'relative'             false makes the tolerance a length (true)
%     'check_intersections'  count self-intersections, the slowest check (true)
%     'quality'              add the quality summary (true)
%     'needle_ratio'         a triangle whose shortest edge is below this fraction
%                            of its longest is a needle (0.01)
%     'cap_angle'            a triangle with an angle above this, in degrees, is a
%                            cap (177)
%     'max_listed'           entries kept in each list (100)
%   R is a struct: verdict, one of 'clean' (no defect), 'repairable' (a meshio++
%   operation fixes each kind found) and 'defective', and report_json, the full
%   report as JSON text (jsondecode reads it), whose ids are 0-based.

    o = mio.internal.opts(varargin, {'tolerance', 1e-9, 'relative', true, ...
        'check_intersections', true, 'quality', true, 'needle_ratio', 0.01, ...
        'cap_angle', 177, 'max_listed', 100}, 'mio.diagnose');
    r = meshioplusplus_mex('mio_diagnose', mesh, double(o.tolerance), ...
        logical(o.relative), logical(o.check_intersections), logical(o.quality), ...
        double(o.needle_ratio), double(o.cap_angle), double(o.max_listed));
end
