function T = load_atlas(query)
% load_atlas  Full-brain reference registry: every atlas region's centre of mass,
%             with its ORIGINAL atlas name and label.
%
%   T = load_atlas               % all ~222 regions (whole brain + brainstem + cerebellum)
%   T = load_atlas('cerebel')    % case-insensitive substring on original_name
%   T = load_atlas('genicul')
%
%   Reads coordinates_atlas_public.csv (Neuromorphometrics: whole brain, cerebellum,
%   coarse brainstem) + coordinates_atlas_restricted.csv (BrainstemNavigator: detailed
%   brainstem + diencephalic nuclei; gitignored). Regenerate with
%   build_atlas_registry.py. For picking one region fast, region_lookup.py is easier.
%
%   This is the REFERENCE atlas, distinct from load_coords (your ~15 curated DCM nodes).

DIR = fileparts(mfilename('fullpath'));
T = read_atlas(fullfile(DIR, 'coordinates_atlas_public.csv'));
rf = fullfile(DIR, 'coordinates_atlas_restricted.csv');
if exist(rf, 'file')
    T = [T; read_atlas(rf)];
end
if nargin >= 1 && ~isempty(query)
    q = lower(string(query));
    T = T(contains(lower(T.original_name), q) | contains(lower(T.full_name), q), :);
end
end

% ------------------------------------------------------------------------
function T = read_atlas(path)
opts = detectImportOptions(path, 'TextType', 'string', 'Delimiter', ',');
for v = ["atlas","original_name","full_name","original_label","hemi","space","redistributable"]
    if any(opts.VariableNames == v); opts = setvartype(opts, char(v), 'string'); end
end
for v = ["x","y","z","radius_mm","nvox"]
    if any(opts.VariableNames == v); opts = setvartype(opts, char(v), 'double'); end
end
T = readtable(path, opts);
end
