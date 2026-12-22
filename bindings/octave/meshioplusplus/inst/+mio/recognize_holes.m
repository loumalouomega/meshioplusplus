function r = recognize_holes(skin, varargin)
%RECOGNIZE_HOLES  The holes of a fitted skin and the patterns they make.
%   R = mio.recognize_holes(SKIN, ...) reads the drilled holes off a
%   fit_primitives skin and the rectangular grids, rows and bolt circles they
%   make (roadmap 17.5). Options: 'solid' (its fit_cad re-mesh), 'tolerance'
%   (0: three times the largest patch tolerance) and 'angle_tolerance' (1
%   degree). R is a struct: mesh (the skin with hole:id, hole:kind and
%   hole:pattern), holes and patterns (cell arrays of structs),
%   num_classified, num_bosses and tolerance. A hole's pattern and a
%   pattern's members are 1-based (0: no pattern).

    o = mio.internal.opts(varargin, {'solid', [], 'tolerance', 0, ...
        'angle_tolerance', 1}, 'mio.recognize_holes');
    r = meshioplusplus_mex('mio_recognize_holes', skin, o.solid, double(o.tolerance), ...
        double(o.angle_tolerance));
    kinds = {'unclassified', 'through', 'blind', 'counterbore'};
    reasons = {'', 'open_boundary', 'ambiguous_wall', 'partial_wall', 'interrupted_wall', ...
        'demoted_wall', 'demoted_neighbour', 'non_planar_rim', 'oblique_rim', ...
        'floor_features', 'inferred_face', 'undercut', 'enclosed'};
    supports = {'unknown', 'measured', 'partial', 'inferred'};
    models = {'grid', 'circle', 'ambiguous'};
    for i = 1:numel(r.holes)
        r.holes{i}.kind = kinds{r.holes{i}.kind + 1};
        r.holes{i}.reason = reasons{r.holes{i}.reason + 1};
        r.holes{i}.support = supports{r.holes{i}.support + 2};
    end
    for i = 1:numel(r.patterns)
        r.patterns{i}.model = models{r.patterns{i}.model};
    end
end
