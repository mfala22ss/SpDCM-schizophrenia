function peb_priors(setname)
% peb_priors  Report the PEB prior variance ACTUALLY used (not a tutorial default).
%
%   peb_priors               % cholthal
%   peb_priors('hipins')
%
%   Loads PEB_<set>.mat and prints (i) exactly what our pipeline passed to
%   spm_dcm_peb, and (ii) the prior covariance SPM then used at the second
%   level, read straight out of PEB.M. Pure read; no estimation.
%
%   Why this matters: if Pp = 1.000 is saturating, the first question is whether
%   the second-level priors are tight. peb_group.m passes only {Q, X, Xnames,
%   maxit} - it sets NO pC/hC/bC - so SPM used its own defaults. This prints
%   those defaults from the saved object so you can decide whether to loosen them
%   (peb_null.m re-runs with a wider hC to see if the saturation relaxes).

if nargin < 1; setname = 'cholthal'; end
ROOT = '/path/to/datasets/spdcm';
f = fullfile(ROOT, ['PEB_' setname '.mat']);
assert(exist(f, 'file') == 2, 'no %s', f);
S = load(f);

fprintf('\n=== PEB priors actually used: %s ===\n', setname);

% (i) what we passed
fprintf('\nWhat peb_group.m passed to spm_dcm_peb (M):\n');
if isfield(S, 'M')
    fn = fieldnames(S.M);
    for k = 1:numel(fn)
        v = S.M.(fn{k});
        if ischar(v); fprintf('  M.%-8s = %s\n', fn{k}, v);
        elseif isnumeric(v) && isscalar(v); fprintf('  M.%-8s = %g\n', fn{k}, v);
        else; fprintf('  M.%-8s = <%s %s>\n', fn{k}, class(v), mat2str(size(v)));
        end
    end
    hasPrior = any(ismember({'pC','bC','hC','hE','bE'}, fn));
    if ~hasPrior
        fprintf('  -> no pC/bC/hC/hE set => spm_dcm_peb used its DEFAULTS below.\n');
    end
end

% (ii) what SPM used, read from PEB.M
if ~isfield(S, 'PEB') || ~isfield(S.PEB, 'M')
    fprintf('\n(no PEB.M in file - cannot report the resolved priors)\n'); return;
end
PM = S.PEB.M;
fprintf('\nResolved second-level priors in PEB.M:\n');

% prior covariance on the PEB (between-subject) parameters
if isfield(PM, 'pC') && ~isempty(PM.pC)
    pc = PM.pC; if ~isvector(pc); pc = diag(pc); end
    pc = full(pc(:));
    fprintf('  PEB.M.pC (prior VARIANCE per 2nd-level parameter):\n');
    fprintf('     n=%d  min=%.4g  median=%.4g  max=%.4g\n', ...
        numel(pc), min(pc), median(pc), max(pc));
    u = unique(round(pc, 6));
    if numel(u) <= 6
        fprintf('     distinct values: %s\n', mat2str(u', 4));
    end
    fprintf('     (larger = looser prior. Tightening pC pushes Pp toward 1.)\n');
else
    fprintf('  PEB.M.pC not stored.\n');
end

% precision-component hyperpriors (the "1/16" some tutorials quote)
if isfield(PM, 'hE'); fprintf('  PEB.M.hE (hyperprior mean, log-precision) = %s\n', num2str(full(PM.hE(:)'))); end
if isfield(PM, 'hC')
    hc = PM.hC; if ~isvector(hc); hc = diag(hc); end
    fprintf('  PEB.M.hC (hyperprior VARIANCE, log-precision) = %s\n', mat2str(full(hc(:)'), 4));
    fprintf('     SPM default hC is 1/16 = %.4f; compare above.\n', 1/16);
end

% empirical prior on parameters (bE/bC) if present
if isfield(PM, 'bC') && ~isempty(PM.bC)
    bc = PM.bC; if ~isvector(bc); bc = diag(bc); end
    fprintf('  PEB.M.bC (empirical prior variance) present: median=%.4g\n', median(full(bc(:))));
end

fprintf(['\nTo TEST whether Pp=1.000 is prior-driven: re-run with looser priors,\n' ...
         'e.g. peb_null(''%s'') which refits with a widened hC and also with\n' ...
         'permuted diagnosis labels (the null). If loosening drops Pp well below\n' ...
         '1.000, the saturation was partly the prior; if it stays ~1.000 on the\n' ...
         'real model but collapses under the null, the effect is defensible.\n'], setname);
end
