% peb_group6.m - second-level PEB over the A matrix, 6-node model, CONTROL vs SCHZ.
% Covariates: age, sex, meanFD. Saves PEB6_transdx.mat + GCM6 for LOO. Needs DCM6_sub-*.
clear all; clc; spm('defaults','FMRI'); %#ok<CLALL>
outroot='/path/to/datasets/spdcm/subjects6';
deriv  ='/path/to/datasets/derivatives/fmriprep';
parts  =readtable('/path/to/datasets/ds000030/participants.tsv','FileType','text','Delimiter','\t','TreatAsEmpty',{'n/a'});

d=dir(fullfile(outroot,'sub-*')); GCM={}; dx={}; age=[]; sex=[]; fd=[];
for i=1:numel(d)
  sub=erase(d(i).name,'sub-'); f=fullfile(outroot,d(i).name,['DCM6_sub-' sub '.mat']);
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
fprintf('N=%d  CTRL=%d SCHZ=%d\n',nS,sum(strcmp(dx,'CONTROL')),sum(strcmp(dx,'SCHZ')));
if nS<8 || numel(unique(dx))<2; error('need both groups present'); end

X=[ones(nS,1), double(strcmp(dx,'SCHZ')), age-mean(age), sex-mean(sex), fd-mean(fd)];
Xn={'mean','SCHZ','age','sex','meanFD'};
M=struct('Q','all','X',X,'Xnames',{Xn},'maxit',256);
GCM=spm_dcm_load(GCM);
[PEB,~]=spm_dcm_peb(GCM,M,{'A'}); BMA=spm_dcm_peb_bmc(PEB);
save('/path/to/datasets/spdcm/PEB6_transdx.mat','PEB','BMA','M','X','Xn','GCM');
fprintf('6-node PEB done -> PEB6_transdx.mat. Read SCHZ effect + run LOO next.\n');
