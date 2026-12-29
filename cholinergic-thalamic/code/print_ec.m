function print_ec(thr)
% print_ec  Print the effective connectivity found in EVERY area (node set).
%
%   print_ec           % credible connections at Pp > 0.95, per PEB_*.mat
%   print_ec(0.99)     % stricter threshold
%
%   For each PEB_<set>.mat it prints the group-mean directed connections found
%   in that area: FROM -> TO, coupling strength in Hz, and posterior probability.
%   Also writes results/EC_all.txt. Pure read; no pipeline is run.
%
%   Convention (SPM DCM): A(i,j) is the connection FROM node j TO node i, in Hz.
%   Diagonal entries are log self-inhibition, not directed edges, so are skipped.

if nargin < 1; thr = 0.95; end
ROOT = '/path/to/datasets/spdcm';
RES  = fullfile(ROOT, 'results');
if ~exist(RES, 'dir'); mkdir(RES); end
fid = fopen(fullfile(RES, 'EC_all.txt'), 'w');
P = @(varargin) both_(fid, varargin{:});

P('================================================================\n');
P(' Effective connectivity by area (group mean). Pp > %.2f is credible.\n', thr);
P(' A(i,j) = FROM node j TO node i, in Hz. Self-connections skipped.\n');
P('================================================================\n');

pebs = dir(fullfile(ROOT, 'PEB_*.mat'));
for f = 1:numel(pebs)
    setname = regexprep(pebs(f).name, '^PEB_|\.mat$', '');
    S = load(fullfile(ROOT, pebs(f).name));
    if ~isfield(S, 'BMA') || ~isfield(S.BMA, 'Ep')
        P('\n--- %s: no BMA/Ep in file - skipped ---\n', upper(setname));
        continue;
    end
    BMA = S.BMA;
    Np  = numel(BMA.Pnames);
    Nx  = round(numel(BMA.Ep) / Np);
    n   = round(sqrt(Np));                    % A is n x n for an A-only PEB
    lab = resolve_labels_(setname, n);
    if n * n ~= Np
        P('\n--- %s: %d params not a square A matrix - skipped ---\n', upper(setname), Np);
        continue;
    end
    A  = reshape(full(BMA.Ep(1:Np)), n, n);   % covariate 1 = group mean
    Pm = reshape(full(BMA.Pp(1:Np)), n, n);

    P('\n--- %s  (%d nodes: %s) ---\n', upper(setname), n, strjoin(lab, ', '));
    P('  %-24s %10s %8s\n', 'connection (from -> to)', 'Hz', 'Pp');
    cnt = 0;
    for i = 1:n            % TO
        for j = 1:n        % FROM
            if i == j; continue; end
            if Pm(i, j) > thr
                P('  %-24s %10.3f %8.3f *\n', ...
                    sprintf('%s -> %s', lab{j}, lab{i}), A(i, j), Pm(i, j));
                cnt = cnt + 1;
            end
        end
    end
    if cnt == 0; P('  (no connections above Pp %.2f)\n', thr); end
    P('  %d credible connection(s) at Pp > %.2f.\n', cnt, thr);
end

P('\n(Saved to %s)\n', fullfile(RES, 'EC_all.txt'));
fclose(fid);
fprintf('\nWrote results/EC_all.txt\n');
end

% ------------------------------------------------------------------------
function lab = resolve_labels_(setname, n)
% Best-effort node labels of length n. Falls back to generic node indices.
lab = {};
try
    if strcmpi(setname, 'cholthal') || strcmpi(setname, 'transdx')
        c = node_sets_cholthal(); lab = c.labels;
    else
        c = node_sets(setname); lab = regexprep(c.nodes(:, 1)', '^node\d+_', '');
    end
catch
    lab = {};
end
if numel(lab) ~= n
    try c = node_sets_cholthal(); if numel(c.labels) == n; lab = c.labels; end; catch; end
end
if numel(lab) ~= n
    lab = arrayfun(@(k) sprintf('n%d', k), 1:n, 'UniformOutput', false);
end
lab = lab(:)';
end

function both_(fid, varargin)
fprintf(varargin{:});
fprintf(fid, varargin{:});
end
