function C = get_coord(name)
% get_coord  Look up a curated node's MNI coordinates by region name.
%
%   C = get_coord('LDTg')      % exact or partial, case-insensitive
%   get_coord('hippo')         % prints every match across all sets
%
%   Searches the coordinate registry (load_coords) by label and returns the
%   matching rows (set, hemi, x, y, z, radius, source). This covers only the
%   ~15 curated DCM nodes. To retrieve ANY region from the full atlases, use:
%       python3 brain_coordinates/region_lookup.py <region name>

T = load_coords;
m = contains(lower(string(T.label)), lower(string(name)));
if ~any(m)
    error(['no curated node matching "%s". For atlas-wide search run:\n' ...
           '   python3 brain_coordinates/region_lookup.py %s'], name, name);
end
C = T(m, {'set', 'label', 'hemi', 'x', 'y', 'z', 'radius_mm', 'source'});
disp(C);
end
