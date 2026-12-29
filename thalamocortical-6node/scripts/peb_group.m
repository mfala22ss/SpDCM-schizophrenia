% peb_group.m - trans-diagnostic second-level PEB over the A matrix.
% Groups: CONTROL (ref) vs SCHZ, BIPOLAR, ADHD. Covariates: age, sex, meanFD.
% Needs per-subject DCM_sub-*.mat from extract_dcm.m (patient data must be present).
clear; clc; spm('defaults','FMRI');
outroot='/path/to/datasets/spdcm/subjects';
deriv  ='/path/to/datasets/derivatives/fmriprep';
parts  =readtable('/path/to/datasets/ds000030/participants.tsv', ...
        'FileType','text','Delimiter','\t','TreatAsEmpty',{'n/a'});

d=dir(fullfile(outroot,'sub-*')); GCM={}; dx={}; age=[]; sex=[]; fd=[];
for i=1:numel(d)
  sub=erase(d(i).name,'sub-');
  f=fullfile(outroot,d(i).name,['DCM_sub-' sub '.mat']);
  if ~exist(f,'file'); continue; end
  row=parts(strcmp(parts.participant_id,['sub-' sub]),:); if isempty(row); continue; end
  GCM{end+1,1}=f; dx{end+1,1}=row.diagnosis{1}; %#ok<SAGROW>
  age(end+1,1)=row.age; sex(end+1,1)=double(strcmpi(row.gender{1},'F')); %#ok<SAGROW>
  cf=fullfile(deriv,['sub-' sub],'func',['sub-' sub '_task-rest_bold_confounds.tsv']); m=0;
  if exist(cf,'file')
    T=readtable(cf,'FileType','text','Delimiter','\t','TreatAsEmpty',{'n/a'});
    if ismember('FramewiseDisplacement',T.Properties.VariableNames)
      v=T.FramewiseDisplacement; if ~isnumeric(v); v=str2double(v); end; m=mean(v(~isnan(v)));
    end
  end
  fd(end+1,1)=m; %#ok<SAGROW>
end
nS=numel(GCM);
fprintf('N=%d  CTRL=%d SCHZ=%d BIP=%d ADHD=%d\n',nS,sum(strcmp(dx,'CONTROL')), ...
  sum(strcmp(dx,'SCHZ')),sum(strcmp(dx,'BIPOLAR')),sum(strcmp(dx,'ADHD')));
if nS<8 || numel(unique(dx))<2; error('need patient groups present - download them first'); end

grp={'SCHZ','BIPOLAR','ADHD'}; Xg=[]; Xgn={};
for g=1:numel(grp)
  col=double(strcmp(dx,grp{g}));
  if sum(col)>0; Xg=[Xg col]; Xgn{end+1}=grp{g}; end %#ok<AGROW>  only non-empty groups
end
X=[ones(nS,1), Xg, age-mean(age), sex-mean(sex), fd-mean(fd)];
Xn=[{'mean'}, Xgn, {'age','sex','meanFD'}];
M=struct('Q','all','X',X,'Xnames',{Xn},'maxit',256);
GCM=spm_dcm_load(GCM);
[PEB,~]=spm_dcm_peb(GCM,M,{'A'});
BMA=spm_dcm_peb_bmc(PEB);
save('/path/to/datasets/spdcm/PEB_transdx.mat','PEB','BMA','M','X','Xn','GCM');
spm_dcm_peb_review(BMA,GCM);
fprintf('PEB done. Review SCHZ/BIPOLAR/ADHD regressors at Pp>0.95.\n');
