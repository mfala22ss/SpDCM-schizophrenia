function dcm_diagnostics(setname)
% dcm_diagnostics  Per-subject DCM fit quality and leverage on the group effect.
%
%   dcm_diagnostics                 % cholthal
%   dcm_diagnostics('hipins')
%
%   Loads every subject's first-level DCM and checks whether a few poorly-fit
%   subjects could be inflating the group posterior. Pure read; no estimation.
%   Writes results/dcm_diagnostics_<set>.csv.
%
%   Reports:
%     - free energy F and variance explained per subject, sorted;
%     - low-fit outliers (F below median - 3*MAD, or VE < 10%);
%     - for cholthal, the first-level PPT->LDTg estimate per subject, and a
%       leave-one-out jackknife of its group mean (leverage on the descriptive
%       mean). A subject that both fits poorly AND swings the mean is the concern.

if nargin < 1; setname = 'cholthal'; end
ROOT = '/path/to/datasets/spdcm';
if strcmpi(setname, 'cholthal'); cfg = node_sets_cholthal(); else; cfg = node_sets(setname); end
lab = cfg.labels; if isempty(lab); lab = regexprep(cfg.nodes(:,1)', '^node\d+_', ''); end

parts = readtable('/path/to/datasets/ds000030/participants.tsv', ...
    'FileType', 'text', 'Delimiter', '\t', 'TreatAsEmpty', {'n/a'});
d = dir(fullfile(cfg.subjroot, 'sub-*'));

sub = {}; grp = {}; F = []; VE = []; edge = [];
% key edge PPT -> LDTg = A(LDTg, PPT): from PPT to LDTg
iTo = find(strcmpi(lab, 'LDTg'), 1); iFrom = find(strcmpi(lab, 'PPT'), 1);
haveEdge = ~isempty(iTo) && ~isempty(iFrom);

for i = 1:numel(d)
    s = erase(d(i).name, 'sub-');
    f = fullfile(cfg.subjroot, d(i).name, [cfg.prefix '_sub-' s '.mat']);
    if ~exist(f, 'file'); continue; end
    row = parts(strcmp(parts.participant_id, ['sub-' s]), :); if isempty(row); continue; end
    L = load(f, 'DCM'); DCM = L.DCM;
    sub{end+1,1} = s; grp{end+1,1} = row.diagnosis{1}; %#ok<AGROW>
    F(end+1,1) = DCM.F; %#ok<AGROW>
    if isfield(DCM, 'diagnostics') && ~isempty(DCM.diagnostics); VE(end+1,1) = DCM.diagnostics(1); else; VE(end+1,1) = NaN; end %#ok<AGROW>
    if haveEdge; edge(end+1,1) = DCM.Ep.A(iTo, iFrom); else; edge(end+1,1) = NaN; end %#ok<AGROW>
end
N = numel(sub);
assert(N >= 8, 'only %d DCMs found under %s', N, cfg.subjroot);

fprintf('\n=== DCM fit diagnostics: %s (N=%d) ===\n', setname, N);
medF = median(F); madF = 1.4826 * median(abs(F - medF));
loF  = F < medF - 3 * madF;
loVE = VE < 10;

fprintf('free energy F: median %.1f, MAD %.1f, range [%.1f, %.1f]\n', medF, madF, min(F), max(F));
fprintf('variance explained: median %.1f%%, min %.1f%%\n', median(VE, 'omitnan'), min(VE));

fprintf('\nLowest-F subjects (potential poor fits):\n');
[~, ord] = sort(F); k = min(8, N);
fprintf('  %-10s %-9s %10s %8s %10s\n', 'subject', 'group', 'F', 'VE%', 'PPT->LDTg');
for r = 1:k
    j = ord(r);
    flag = ''; if loF(j); flag = ' <-low F'; end; if loVE(j); flag = [flag ' <-low VE']; end %#ok<AGROW>
    fprintf('  %-10s %-9s %10.1f %8.1f %10.3f%s\n', sub{j}, grp{j}, F(j), VE(j), edge(j), flag);
end
fprintf('\noutliers: %d by free energy (F<median-3*MAD), %d by VE<10%%\n', sum(loF), sum(loVE));
if any(loF)
    og = grp(loF); fprintf('  low-F group split: %s\n', tally(og));
end

% ----- leverage on the descriptive group mean of the key edge -----
if haveEdge
    m = mean(edge, 'omitnan');
    fprintf('\nPPT->LDTg first-level estimate: group mean %.3f Hz (SD %.3f)\n', m, std(edge, 'omitnan'));
    jk = zeros(N, 1);
    for j = 1:N; jk(j) = mean(edge([1:j-1, j+1:N]), 'omitnan') - m; end   % LOO shift
    [~, lev] = sort(abs(jk), 'descend');
    fprintf('Most influential subjects (leave-one-out shift of that mean):\n');
    fprintf('  %-10s %-9s %10s %10s %8s\n', 'subject', 'group', 'edge', 'LOO shift', 'F');
    for r = 1:min(6, N)
        j = lev(r);
        fprintf('  %-10s %-9s %10.3f %+10.4f %8.1f%s\n', sub{j}, grp{j}, edge(j), jk(j), F(j), ...
            tern(loF(j), ' <-low F', ''));
    end
    rho = pearson_(F, edge);
    fprintf('corr(F, PPT->LDTg estimate) = %+.3f ', rho);
    if abs(rho) < 0.2
        fprintf('(weak: poor fits are NOT driving the edge).\n');
    else
        fprintf('(NOTE: fit quality correlates with the edge - inspect).\n');
    end
    fprintf(['This is leverage on the DESCRIPTIVE mean. Full leverage on the PEB\n' ...
             'posterior needs a leave-one-out refit (peb_loo-style); flag any\n' ...
             'subject that is BOTH low-F and high-shift above for that.\n']);
end

T = table(sub, grp, F, VE, edge, 'VariableNames', {'subject','group','F','VE','PPT_to_LDTg'});
outf = fullfile(ROOT, 'results', ['dcm_diagnostics_' setname '.csv']);
if ~exist(fullfile(ROOT,'results'),'dir'); mkdir(fullfile(ROOT,'results')); end
writetable(T, outf);
fprintf('\nSaved -> %s\n', outf);
end

% ------------------------------------------------------------------------
function s = tally(c)
u = unique(c); parts = cell(1, numel(u));
for i = 1:numel(u); parts{i} = sprintf('%s=%d', u{i}, sum(strcmp(c, u{i}))); end
s = strjoin(parts, ', ');
end
function s = tern(c, a, b); if c; s = a; else; s = b; end; end
function r = pearson_(x, y)
% Pearson correlation, NaN-pairs dropped. No Statistics Toolbox.
x = x(:); y = y(:); ok = isfinite(x) & isfinite(y);
x = x(ok) - mean(x(ok)); y = y(ok) - mean(y(ok));
d = sqrt(sum(x.^2) * sum(y.^2));
if d == 0; r = 0; else; r = sum(x .* y) / d; end
end
