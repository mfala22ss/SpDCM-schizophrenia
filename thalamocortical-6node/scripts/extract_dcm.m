% extract_dcm.m - per-subject VOI extraction + spectral DCM, from fMRIPrep data.
% Auto-discovers every subject in derivatives/fmriprep. For each: smooth 6mm ->
% nuisance GLM (motion + aCompCor + WM + FD) -> VOI eigenvariate per node mask
% (adjusted for confounds) -> spectral DCM (spm_dcm_fmri_csd). Run build_nodes.m first.
clear; clc; spm('defaults','FMRI'); spm_jobman('initcfg');
deriv  ='/path/to/datasets/derivatives/fmriprep';
nodedir='/path/to/datasets/spdcm/nodes';
outroot='/path/to/datasets/spdcm/subjects';
TR=2.0; TE=0.03;
nodes={'node1_MD_thalamus','node2_ACC','node3_visual','node4_DLPFC'};
nreg=numel(nodes);
if ~exist(outroot,'dir'); mkdir(outroot); end

dd=dir(fullfile(deriv,'sub-*')); dd=dd([dd.isdir]);
subs=erase({dd.name},'sub-');
fprintf('found %d subjects\n',numel(subs));
failed={};

for s=1:numel(subs)
 try
  sub=subs{s}; sdir=fullfile(outroot,['sub-' sub]);
  if ~exist(sdir,'dir'); mkdir(sdir); end
  dcmout=fullfile(sdir,['DCM_sub-' sub '.mat']);
  if exist(dcmout,'file'); fprintf('skip sub-%s (already done)\n',sub); continue; end
  fb=fullfile(deriv,['sub-' sub],'func');
  bz=fullfile(fb,['sub-' sub '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
  cf=fullfile(fb,['sub-' sub '_task-rest_bold_confounds.tsv']);
  if ~exist(bz,'file'); warning('skip %s (no bold)',sub); continue; end

  bold=char(gunzip(bz,sdir));
  % zero NaN/Inf voxels (fMRIPrep MNI output has NaN outside brain -> VOI fails)
  Vb=spm_vol(bold);
  for t=1:numel(Vb); y=spm_read_vols(Vb(t)); y(~isfinite(y))=0; spm_write_vol(Vb(t),y); end
  mb={}; mb{1}.spm.spatial.smooth.data=cellstr(spm_select('expand',bold));
  mb{1}.spm.spatial.smooth.fwhm=[6 6 6]; mb{1}.spm.spatial.smooth.prefix='s';
  spm_jobman('run',mb); sbold=spm_file(bold,'prefix','s');

  % confounds (old fMRIPrep v1.0.x names)
  T=readtable(cf,'FileType','text','Delimiter','\t','TreatAsEmpty',{'n/a','NA',''});
  want={'X','Y','Z','RotX','RotY','RotZ','aCompCor00','aCompCor01','aCompCor02', ...
        'aCompCor03','aCompCor04','aCompCor05','WhiteMatter','FramewiseDisplacement'};
  R=[];
  for k=1:numel(want)
    if ismember(want{k},T.Properties.VariableNames)
      c=T.(want{k}); if ~isnumeric(c); c=str2double(c); end
      c(isnan(c))=0; R=[R c]; %#ok<AGROW>
    end
  end
  regfile=fullfile(sdir,'confounds.mat'); save(regfile,'R');   % SPM needs var named 'R'

  glmdir=fullfile(sdir,'glm'); if ~exist(glmdir,'dir'); mkdir(glmdir); end
  if exist(fullfile(glmdir,'SPM.mat'),'file'); delete(fullfile(glmdir,'SPM.mat')); end
  mb={};
  mb{1}.spm.stats.fmri_spec.dir={glmdir};
  mb{1}.spm.stats.fmri_spec.timing.units='secs';
  mb{1}.spm.stats.fmri_spec.timing.RT=TR;
  mb{1}.spm.stats.fmri_spec.sess.scans=cellstr(spm_select('expand',sbold));
  mb{1}.spm.stats.fmri_spec.sess.multi={''};
  mb{1}.spm.stats.fmri_spec.sess.multi_reg={regfile};
  mb{1}.spm.stats.fmri_spec.sess.hpf=128;
  mb{2}.spm.stats.fmri_est.spmmat={fullfile(glmdir,'SPM.mat')};
  spm_jobman('run',mb);
  mb={};
  mb{1}.spm.stats.con.spmmat={fullfile(glmdir,'SPM.mat')};
  mb{1}.spm.stats.con.consess{1}.fcon.name='confounds';
  mb{1}.spm.stats.con.consess{1}.fcon.weights=eye(size(R,2));
  mb{1}.spm.stats.con.consess{1}.fcon.sessrep='none';
  spm_jobman('run',mb);

  for nidx=1:nreg
    mb={};
    mb{1}.spm.util.voi.spmmat={fullfile(glmdir,'SPM.mat')};
    mb{1}.spm.util.voi.adjust=1; mb{1}.spm.util.voi.session=1;
    mb{1}.spm.util.voi.name=nodes{nidx};
    mb{1}.spm.util.voi.roi{1}.mask.image={fullfile(nodedir,[nodes{nidx} '.nii'])};
    mb{1}.spm.util.voi.roi{1}.mask.threshold=0.5;
    mb{1}.spm.util.voi.expression='i1';
    spm_jobman('run',mb);
  end

  clear DCM
  for nidx=1:nreg
    load(fullfile(glmdir,['VOI_' nodes{nidx} '_1.mat']),'xY'); DCM.xY(nidx)=xY;
  end
  DCM.n=nreg; DCM.v=length(DCM.xY(1).u); DCM.Y.dt=TR;
  for nidx=1:nreg; DCM.Y.y(:,nidx)=DCM.xY(nidx).u; DCM.Y.name{nidx}=DCM.xY(nidx).name; end
  DCM.Y.Q=spm_Ce(ones(1,nreg)*DCM.v);
  DCM.a=ones(nreg,nreg); DCM.b=zeros(nreg,nreg,0); DCM.c=zeros(nreg,0); DCM.d=zeros(nreg,nreg,0);
  DCM.U.u=zeros(DCM.v,0); DCM.U.name={};
  DCM.delays=repmat(TR/2,nreg,1); DCM.TE=TE;
  DCM.options.nonlinear=0; DCM.options.two_state=0; DCM.options.stochastic=0;
  DCM.options.centre=1; DCM.options.induced=1;
  DCM.name=dcmout;
  DCM=spm_dcm_fmri_csd(DCM); save(DCM.name,'DCM');
  fprintf('sub-%s done: F=%.1f\n',sub,DCM.F);
 catch ME
  warning('FAILED sub-%s: %s',subs{s},ME.message);
  failed{end+1}=subs{s}; %#ok<SAGROW>
 end
end
fprintf('\nextraction + DCM complete. %d failed: %s\n',numel(failed),strjoin(failed,' '));
fprintf('Run qc_nodes.m next.\n');
