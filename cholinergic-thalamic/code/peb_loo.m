function peb_loo(setname)
% peb_loo  Leave-one-out cross-validation of the group effect.
%   peb_loo('thal6')
%
%   Loads PEB_<set>.mat (from peb_group), leaves each subject out, re-estimates
%   the PEB, and predicts the left-out subject's group membership (design
%   column 2) from connectivity. Reports the out-of-sample correlation r and p.
%   r>0 with p<0.05 => the group effect GENERALISES; a null here means the
%   in-sample effect does not predict unseen subjects.
%   spm_dcm_loo; Zeidman et al. 2019 part 2.
if nargin < 1; error('usage: peb_loo(''thal6'')'); end
spm('defaults','FMRI');
if isstruct(setname); cfg = setname; else; cfg = node_sets(setname); end   % accept name or cfg
matf = fullfile('/path/to/datasets/spdcm', ['PEB_' cfg.name '.mat']);
assert(exist(matf,'file')==2, 'run peb_group(''%s'') first', cfg.name);
S = load(matf,'GCM','M','Xn');
assert(size(S.M.X,2) >= 2, 'no group regressor to cross-validate (one-sample PEB)');

fprintf('%s LOO: predicting "%s" (design col 2), N=%d\n', cfg.name, S.Xn{2}, numel(S.GCM));
[qE,~,Q] = spm_dcm_loo(S.GCM, S.M, {'A'}); %#ok<ASGLU>
actual = S.M.X(:,2);
[r,p] = corr(actual(:), qE(:));
fprintf('\n=== %s LOO result: r=%.3f  p=%.4f  (%s at p<0.05) ===\n', ...
  cfg.name, r, p, tern(p<0.05,'GENERALISES','does NOT generalise'));
save(fullfile('/path/to/datasets/spdcm',['LOO_' cfg.name '.mat']),'qE','Q','r','p');
end

function s = tern(c,a,b); if c; s=a; else; s=b; end; end
