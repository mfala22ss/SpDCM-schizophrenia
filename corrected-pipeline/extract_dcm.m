function extract_dcm(setname, only, opts)
% extract_dcm  Per-subject VOI extraction + spectral DCM for a node set.
%   extract_dcm('dmn')            all subjects found under derivatives/fmriprep
%   extract_dcm('thal6')
%   extract_dcm('dmn', {'10159','10171'})   restrict to a subject subset
%
%   Replaces extract_dcm / extract_dcm6 / extract_dcm_dmn. Pipeline per subject:
%     1. NaN/Inf clean the BOLD          (edge/dropout voxels -> 0)
%     2. smooth 6 mm
%     3. nuisance GLM (motion + aCompCor + WM + FD) -> adjusted residuals
%     4. VOI first-eigenvariate per node, INTERSECTED with the brain mask (i1 & i2)
%     5. spectral DCM (spm_dcm_fmri_csd, induced=1)
%   Resumes (skips finished subjects); per-subject try/catch collects failures.
%
%   The i1 & i2 brain-mask intersection is the fix that removed the RIPC/edge
%   NaN crashes; it applies to every node set here (the old 6-node script used
%   i1 only). Method basis: Zeidman et al. 2019 part 1 (first-level DCM).
if nargin < 1; error('usage: extract_dcm(''dmn'') or extract_dcm(''thal6'')'); end
if nargin < 3; opts = struct; end
% opts.physio: append 18 RETROICOR regressors (make_physio) to the nuisance GLM.
% Point cfg.subjroot/prefix somewhere NEW when using it - the whole purpose is to
% compare against the uncorrected run, so do not overwrite it. See runs/run_retroicor.m.
if ~isfield(opts,'physio'); opts.physio = false; end
spm('defaults','FMRI'); spm_jobman('initcfg');
if isstruct(setname); cfg = setname; else; cfg = node_sets(setname); end   % accept name or cfg
deriv = '/path/to/datasets/derivatives/fmriprep';
nodes = cfg.nodes(:,1); nreg = numel(nodes);
TR = cfg.TR; TE = cfg.TE;
if ~exist(cfg.subjroot,'dir'); mkdir(cfg.subjroot); end

dd = dir(fullfile(deriv,'sub-*')); dd = dd([dd.isdir]); subs = erase({dd.name},'sub-');
if nargin >= 2 && ~isempty(only); subs = intersect(subs, cellstr(only)); end
fprintf('%s: processing %d subjects\n', cfg.name, numel(subs)); failed = {};

for s = 1:numel(subs)
 try
  % Reset per subject. Without this a 'skip' leaves the PREVIOUS subject's
  % paths in scope, and a later failure's catch block would target them.
  bold = ''; sbold = '';
  sub = subs{s}; sdir = fullfile(cfg.subjroot,['sub-' sub]);
  if ~exist(sdir,'dir'); mkdir(sdir); end
  dcmout = fullfile(sdir,[cfg.prefix '_sub-' sub '.mat']);
  if exist(dcmout,'file'); fprintf('skip sub-%s (done)\n',sub); continue; end
  fb = fullfile(deriv,['sub-' sub],'func');
  bz = fullfile(fb,['sub-' sub '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
  cf = fullfile(fb,['sub-' sub '_task-rest_bold_confounds.tsv']);
  if ~exist(bz,'file'); warning('skip %s (no rest bold)',sub); continue; end

  % 1. NaN/Inf clean
  bold = char(gunzip(bz,sdir));
  Vb = spm_vol(bold);
  for t = 1:numel(Vb); y = spm_read_vols(Vb(t)); y(~isfinite(y)) = 0; spm_write_vol(Vb(t),y); end

  % 2. smooth
  mb = {}; mb{1}.spm.spatial.smooth.data = cellstr(spm_select('expand',bold));
  mb{1}.spm.spatial.smooth.fwhm = [6 6 6]; mb{1}.spm.spatial.smooth.prefix = 's';
  spm_jobman('run',mb); sbold = spm_file(bold,'prefix','s');

  % 3. nuisance GLM
  T = readtable(cf,'FileType','text','Delimiter','\t','TreatAsEmpty',{'n/a','NA',''});
  want = {'X','Y','Z','RotX','RotY','RotZ','aCompCor00','aCompCor01','aCompCor02', ...
          'aCompCor03','aCompCor04','aCompCor05','WhiteMatter','FramewiseDisplacement'};
  R = [];
  for k = 1:numel(want)
    if ismember(want{k},T.Properties.VariableNames)
      c = T.(want{k}); if ~isnumeric(c); c = str2double(c); end; c(isnan(c)) = 0; R = [R c]; %#ok<AGROW>
    end
  end
  % Fail loud on a renamed or missing confound column. The loop above skips
  % absent names silently, which shrinks R with no warning. These derivatives
  % use pre-1.4 fMRIPrep names (X/RotX/aCompCor00), not the post-1.4 ones.
  assert(size(R,2) == numel(want), ...
    'confound mismatch sub-%s: got %d of %d columns', sub, size(R,2), numel(want));

  % RETROICOR. Appended AFTER the assert above so the 14-column check still means
  % what it says. These 18 regressors model the cardiac and respiratory cycles in
  % PHASE, which is the only thing here that can remove an ALIASED signal: at TR=2s
  % a ~1 Hz heartbeat folds to ~0.2 Hz, inside the band spDCM fits, and none of the
  % 14 confounds above knows when the heart beat.
  if opts.physio
      Rp = make_physio(sub);
      if isempty(Rp)
          error(['sub-%s: physio requested but unavailable. Run fetch_physio.sh. ' ...
                 'If this subject genuinely has no recording, exclude it explicitly - ' ...
                 'do NOT mix corrected and uncorrected subjects in one group PEB.'], sub);
      end
      assert(size(Rp,1) == size(R,1), ...
          'sub-%s: %d physio rows vs %d scans - scan/physio alignment is wrong', ...
          sub, size(Rp,1), size(R,1));
      R = [R Rp];
      fprintf('sub-%s: +%d RETROICOR regressors (%d total)\n', sub, size(Rp,2), size(R,2));
  end

  regfile = fullfile(sdir,'confounds.mat'); save(regfile,'R');

  glmdir = fullfile(sdir,'glm'); if ~exist(glmdir,'dir'); mkdir(glmdir); end
  if exist(fullfile(glmdir,'SPM.mat'),'file'); delete(fullfile(glmdir,'SPM.mat')); end
  mb = {};
  mb{1}.spm.stats.fmri_spec.dir = {glmdir};
  mb{1}.spm.stats.fmri_spec.timing.units = 'secs';
  mb{1}.spm.stats.fmri_spec.timing.RT = TR;
  mb{1}.spm.stats.fmri_spec.sess.scans = cellstr(spm_select('expand',sbold));
  mb{1}.spm.stats.fmri_spec.sess.multi = {''};
  mb{1}.spm.stats.fmri_spec.sess.multi_reg = {regfile};
  mb{1}.spm.stats.fmri_spec.sess.hpf = 128;
  mb{2}.spm.stats.fmri_est.spmmat = {fullfile(glmdir,'SPM.mat')};
  spm_jobman('run',mb);
  mb = {};
  mb{1}.spm.stats.con.spmmat = {fullfile(glmdir,'SPM.mat')};
  mb{1}.spm.stats.con.consess{1}.fcon.name = 'confounds';
  mb{1}.spm.stats.con.consess{1}.fcon.weights = eye(size(R,2));
  mb{1}.spm.stats.con.consess{1}.fcon.sessrep = 'none';
  spm_jobman('run',mb);

  % 4. VOI eigenvariate, node INTERSECT brain mask
  for nidx = 1:nreg
    mb = {};
    mb{1}.spm.util.voi.spmmat = {fullfile(glmdir,'SPM.mat')};
    mb{1}.spm.util.voi.adjust = NaN; mb{1}.spm.util.voi.session = 1;   % NaN = regress out ALL modeled effects (confounds). adjust=1 (confound contrast) RETAINED them - verified bug.
    mb{1}.spm.util.voi.name = nodes{nidx};
    mb{1}.spm.util.voi.roi{1}.mask.image = {fullfile(cfg.nodedir,[nodes{nidx} '.nii'])};
    mb{1}.spm.util.voi.roi{1}.mask.threshold = 0.5;
    mb{1}.spm.util.voi.roi{2}.mask.image = {fullfile(glmdir,'mask.nii')};
    mb{1}.spm.util.voi.roi{2}.mask.threshold = 0.5;
    mb{1}.spm.util.voi.expression = 'i1 & i2';
    spm_jobman('run',mb);
  end

  % 5. spectral DCM
  clear DCM
  for nidx = 1:nreg; load(fullfile(glmdir,['VOI_' nodes{nidx} '_1.mat']),'xY'); DCM.xY(nidx) = xY; end
  DCM.n = nreg; DCM.v = length(DCM.xY(1).u); DCM.Y.dt = TR;
  for nidx = 1:nreg; DCM.Y.y(:,nidx) = DCM.xY(nidx).u; DCM.Y.name{nidx} = DCM.xY(nidx).name; end
  DCM.Y.Q = spm_Ce(ones(1,nreg)*DCM.v);
  DCM.a = ones(nreg,nreg); DCM.b = zeros(nreg,nreg,0); DCM.c = zeros(nreg,0); DCM.d = zeros(nreg,nreg,0);
  DCM.U.u = zeros(DCM.v,0); DCM.U.name = {};
  DCM.delays = repmat(TR/2,nreg,1); DCM.TE = TE;
  DCM.options.nonlinear = 0; DCM.options.two_state = 0; DCM.options.stochastic = 0;
  DCM.options.centre = 0; DCM.options.induced = 1;  % centre=0 = SPM default (spm_dcm_fmri_csd), matches dcm_rs.md protocol
  DCM.name = dcmout; DCM = spm_dcm_fmri_csd(DCM);
  % Post-hoc diagnostics. nograph=true is REQUIRED here: the default opens a
  % figure per subject (spm_dcm_fmri_check.m:55,218) - 124 windows in this loop.
  % diagnostics(1)=percent variance explained, (2)=largest |param|, (3)=eff params.
  % VE below 10% is a fit failure (spm_dcm_fmri_check.m:18). VE is NOT signal
  % quality: this project already hit 88% VE on a node that was pulsation.
  % Always read VE alongside the low-frequency power check before trusting a node.
  DCM = spm_dcm_fmri_check(DCM, true);
  save(DCM.name,'DCM');
  fprintf('sub-%s done: F=%.1f VE=%.1f%% maxA=%.3f\n', ...
          sub, DCM.F, DCM.diagnostics(1), DCM.diagnostics(2));

  % Housekeeping. The gunzipped and smoothed 4D volumes are ~149 MB EACH and are
  % pure intermediates: the VOI timeseries live in glm/VOI_*.mat and xY is
  % embedded in the DCM, so nothing downstream reads them. Left in place they
  % cost ~300 MB per subject - 38 GB for a 124-subject set, and re-extracting
  % overwrites them anyway. check_adjust needs confounds.mat + glm/VOI_*.mat,
  % neither of which is touched here.
  cleanup_nii(bold, sbold);
 catch ME
  warning('FAILED sub-%s: %s', subs{s}, ME.message); failed{end+1} = subs{s}; %#ok<SAGROW>
  cleanup_nii(bold, sbold);   % free the intermediates even when a subject fails
 end
end
fprintf('\n%s extraction complete. %d failed: %s\n', cfg.name, numel(failed), strjoin(failed,' '));
fprintf('Run:  peb_group(''%s'')\n', cfg.name);
end

% ------------------------------------------------------------------------
function cleanup_nii(varargin)
% Delete intermediate NIfTI volumes if they exist. Silent and idempotent, so it
% is safe to call from the catch block where a path may be '' or unassigned.
for k = 1:numel(varargin)
    f = varargin{k};
    if ~isempty(f) && (ischar(f) || isstring(f)) && exist(f,'file') == 2
        delete(f);
    end
end
end
