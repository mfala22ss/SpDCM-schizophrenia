function out = load_coords(setname, as_nodes)
% load_coords  Central registry of DCM node coordinates (one source of truth).
%
%   T = load_coords                    % every coordinate, as a table
%   T = load_coords('dmn')             % just one set
%   nodes = load_coords('dmn', true)   % as a {label, coords, radius} cell (build_nodes-style)
%
%   Reads brain_coordinates/coordinates_public.csv, plus coordinates_restricted.csv
%   if present (Bianciardi-derived, gitignored). Coordinates are stored ONCE with
%   provenance, so nothing is re-derived per run. Columns: set,label,hemi,x,y,z,
%   radius_mm,space,atlas,source,redistributable,verified_mm,verified_date.
%
%   Mirrors junifer's coordinate model (name, x/y/z, space) with added provenance.

if nargin < 2; as_nodes = false; end
DIR = fileparts(mfilename('fullpath'));
T = read_reg(fullfile(DIR, 'coordinates_public.csv'));
rf = fullfile(DIR, 'coordinates_restricted.csv');
if exist(rf, 'file')
    T = [T; read_reg(rf)];   % consistent column types (see read_reg) so vertcat works
end
if nargin >= 1 && ~isempty(setname)
    T = T(T.set == string(setname), :);
    assert(~isempty(T), 'no coordinates for set "%s" in the registry', setname);
end

if ~as_nodes
    out = T; return;
end

% collapse to one row per label with a coords matrix (one row per hemisphere)
labels = unique(T.label, 'stable');
nodes = cell(numel(labels), 3);
for i = 1:numel(labels)
    R = T(T.label == labels(i), :);
    nodes{i, 1} = char(labels(i));
    nodes{i, 2} = [R.x, R.y, R.z];       % 1 row (midline) or 2 rows (bilateral)
    nodes{i, 3} = R.radius_mm(1);
end
out = nodes;
end

% ------------------------------------------------------------------------
function T = read_reg(path)
% Read one registry CSV with FIXED column types, so the public (empty dates)
% and restricted (real dates) tables always concatenate. Text/provenance
% columns -> string; verified_date forced to string (never auto-datetime);
% numeric columns -> double.
opts = detectImportOptions(path, 'TextType', 'string', 'Delimiter', ',');
strvars = ["set","label","hemi","space","atlas","source","redistributable","verified_date"];
for v = strvars
    if any(opts.VariableNames == v); opts = setvartype(opts, char(v), 'string'); end
end
numvars = ["x","y","z","radius_mm","verified_mm"];
for v = numvars
    if any(opts.VariableNames == v); opts = setvartype(opts, char(v), 'double'); end
end
T = readtable(path, opts);
end
