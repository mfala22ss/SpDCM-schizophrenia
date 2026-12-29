function peb_null(setname, opts)
% peb_null  Null-model and prior-sensitivity check for the Pp=1.000 saturation.
%
%   peb_null                                  % cholthal, 25 label permutations
%   peb_null('cholthal', struct('nperm',50,'hC',0.25))
%
%   Reuses the subject DCMs stored in PEB_<set>.mat (the saved GCM) - no DCM is
%   re-inverted. Two tests on the diagnosis effect:
%
%   (A) NULL via label permutation. Shuffle the diagnosis column of the design
%       (age/sex/motion kept aligned to the real subjects) and refit PEB + BMC.
%       Repeat nperm times. If a RANDOM labelling still drives connections to
%       Pp > 0.95 / = 1.000, the machinery is over-confident. If the null
%       collapses to low Pp, the real saturation is defensible.
%
%   (B) PRIOR SENSITIVITY. Refit the REAL model with a looser precision
%       hyperprior (M.hC). If Pp stays ~1.000 under a looser prior, the effect
%       is precise rather than prior-driven.
%
%   Runs spm_dcm_peb (a few seconds per fit). Read-only on disk except it does
%   not save; it prints a verdict.

if nargin < 1; setname = 'cholthal'; end
if nargin < 2; opts = struct; end
if ~isfield(opts, 'nperm'); opts.nperm = 25; end
if ~isfield(opts, 'hC');    opts.hC    = 0.25; end   % looser than SPM default 1/16
spm('defaults', 'FMRI');

ROOT = '/path/to/datasets/spdcm';
S = load(fullfile(ROOT, ['PEB_' setname '.mat']), 'GCM', 'X', 'Xn', 'M');
GCM = S.GCM; X = S.X; Xn = S.Xn; M = S.M;
[nS, Nx] = size(X);
n  = size(GCM{1}.a, 1);                    % nodes
Np = n * n;                                 % A-only
offMask = true(n); offMask(1:n+1:end) = false; offMask = offMask(:);

idxDx = find(~ismember(Xn, {'mean', 'age', 'sex', 'meanFD'}));
assert(~isempty(idxDx), 'no diagnosis column found in Xn (%s)', strjoin(Xn, ','));
fprintf('\n=== PEB null / prior check: %s (N=%d, %d nodes) ===\n', setname, nS, n);
fprintf('diagnosis column(s): %s\n', strjoin(Xn(idxDx), ', '));

% ----- reference: the REAL model -----
[~, realMax, realCnt] = fit_dx(GCM, M, X, idxDx(1), Np, Nx, offMask);
fprintf('\nREAL model: diagnosis effect max Pp = %.3f, connections at Pp>0.95 = %d\n', ...
    realMax, realCnt);

% ----- (A) permutation null -----
rng('default');
nullMax = zeros(opts.nperm, 1); nullCnt = zeros(opts.nperm, 1);
% progress teed to a logfile (append+close per line so `tail -f` sees it live)
logf = fullfile(ROOT, 'results', 'peb_null_progress.log');
if ~exist(fullfile(ROOT, 'results'), 'dir'); mkdir(fullfile(ROOT, 'results')); end
fclose(fopen(logf, 'w'));                    % truncate
tee_(logf, '(A) permutation null: %d fits (tail -f %s)\n', opts.nperm, logf);
t0 = tic;
for p = 1:opts.nperm
    Xp = X; Xp(:, idxDx) = X(randperm(nS), idxDx);   % scramble only diagnosis
    [~, nullMax(p), nullCnt(p)] = fit_dx(GCM, M, Xp, idxDx(1), Np, Nx, offMask);
    el = toc(t0); per = el / p; rem = per * (opts.nperm - p);
    tee_(logf, '   perm %2d/%2d  maxPp=%.3f   (%.1f s/fit, ~%.0f s left)\n', ...
        p, opts.nperm, nullMax(p), per, rem);
end
fprintf('\n(A) NULL (%d permuted labellings):\n', opts.nperm);
fprintf('    max Pp on the fake diagnosis effect: mean %.3f, max %.3f\n', ...
    mean(nullMax), max(nullMax));
fprintf('    permutations with any Pp>0.95: %d/%d (%.0f%%)\n', ...
    sum(nullMax > 0.95), opts.nperm, 100 * mean(nullMax > 0.95));
fprintf('    permutations reaching Pp>0.999: %d/%d\n', sum(nullMax > 0.999), opts.nperm);
pperm = mean(nullMax >= realMax);            % permutation p for the real max
fprintf('    permutation p (null max >= real max) = %.3f\n', pperm);
if mean(nullMax > 0.95) < 0.1
    fprintf('    => null is well-behaved; the real saturation is defensible.\n');
else
    fprintf('    => null ALSO saturates; treat Pp=1.000 as machinery, not evidence.\n');
end

% ----- (B) prior sensitivity -----
Mlo = M; Mlo.hC = opts.hC;
[~, looseMax, looseCnt] = fit_dx(GCM, Mlo, X, idxDx(1), Np, Nx, offMask);
fprintf('\n(B) PRIOR SENSITIVITY (hC %g -> %g, looser):\n', deflt_hC(), opts.hC);
fprintf('    real diagnosis effect max Pp: %.3f (default) -> %.3f (loosened)\n', realMax, looseMax);
fprintf('    connections at Pp>0.95: %d -> %d\n', realCnt, looseCnt);
nullBad = mean(nullMax > 0.95);   % fraction of permutations that also saturate
if looseMax > 0.99
    if nullBad > 0.1
        fprintf(['    => Pp stays ~1.000 under a looser prior, so the saturation is NOT\n' ...
                 '       prior-driven -- but the null (%.0f%% of random labellings also reach\n' ...
                 '       Pp>0.95) shows it is not evidence either. It is BMR over-confidence;\n' ...
                 '       do NOT report these Pp as a group effect. Interpret jointly with (A).\n'], ...
                 100 * nullBad);
    else
        fprintf(['    => Pp stays ~1.000 under a looser prior AND the null is well-behaved:\n' ...
                 '       the effect is precise and prior-insensitive -- defensible.\n']);
    end
else
    fprintf('    => Pp drops under a looser prior: saturation was partly the prior.\n');
end
end

% ------------------------------------------------------------------------
function [BMA, maxPp, cnt] = fit_dx(GCM, M, X, dxCol, Np, Nx, offMask)
M.X = X;
PEB = spm_dcm_peb(GCM, M, {'A'});
BMA = spm_dcm_peb_bmc(PEB);
Pp  = reshape(full(BMA.Pp), Np, Nx);
col = Pp(:, dxCol);
maxPp = max(col(offMask));
cnt   = sum(col(offMask) > 0.95);
end

function v = deflt_hC(); v = 1/16; end

function tee_(logf, varargin)
% print to the console AND append one line to the logfile (flushed per call).
fprintf(varargin{:});
fid = fopen(logf, 'a'); fprintf(fid, varargin{:}); fclose(fid);
end
