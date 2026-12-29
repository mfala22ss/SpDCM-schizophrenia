% test_pons_definitive.m - airtight test of the cholinergic pons (PPN+LDTg).
% Uses the full toolkit: findpeaks (Signal Toolbox) + physio recordings + self-computed
% RETROICOR (Glover) cardiac denoising. Answers:
%   (1) does pons power sit at the cardiac-aliased frequency? (is it CARDIAC, not random?)
%   (2) does cardiac RETROICOR recover the pons (LF rise) or not?
% DLPFC is the neural control (RETROICOR should barely change it).
clear; clc; spm('defaults','FMRI');
deriv ='/path/to/datasets/derivatives/fmriprep';
bids  ='/path/to/datasets/ds000030';
nodedir='/path/to/datasets/spdcm/nodes'; tmp=tempdir; TR=2.0; fs=1000;
Mp=spm_read_vols(spm_vol(fullfile(nodedir,'node1_pontine_cholinergic.nii')))>0.5;
Md=spm_read_vols(spm_vol(fullfile(nodedir,'node4_DLPFC.nii')))>0.5;
alias=@(f) abs(f-round(f/(1/TR))*(1/TR));

d=dir(fullfile(deriv,'sub-*')); d=d([d.isdir]);
res=[];  % [pons_LFraw pons_LFret dlpf_LFraw dlpf_LFret pons_cardFrac dlpf_cardFrac]
subs={};
for a=1:numel(d)
  sub=erase(d(a).name,'sub-');
  b=fullfile(deriv,d(a).name,'func',['sub-' sub '_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz']);
  phz=fullfile(bids,['sub-' sub],'func',['sub-' sub '_task-rest_physio.tsv.gz']);
  if ~exist(b,'file')||~exist(phz,'file'); continue; end

  bb=char(gunzip(b,tmp)); Y=spm_read_vols(spm_vol(bb)); T=size(Y,4); Y2=reshape(Y,[],T).'; delete(bb);
  ep=eig1(Y2(:,Mp(:))); ed=eig1(Y2(:,Md(:)));   % raw eigenvariates

  g=gunzip(phz,tmp); M=readmatrix(g{1},'FileType','text','Delimiter','\t');
  resp=M(:,1); pulse=M(:,3); ndur=size(M,1)/fs;
  scan0=ndur-T*TR; tv=scan0+((1:T)-0.5)*TR;      % align scan to physio END

  % cardiac phase (Glover) from pulse peaks
  [~,pk]=findpeaks(pulse,'MinPeakDistance',round(0.4*fs)); tpk=pk/fs;
  hr=60/median(diff(tpk));                        % bpm
  phic=zeros(T,1);
  for v=1:T
    p=find(tpk<=tv(v),1,'last'); q=find(tpk>tv(v),1,'first');
    if ~isempty(p)&&~isempty(q); phic(v)=2*pi*(tv(v)-tpk(p))/(tpk(q)-tpk(p)); end
  end
  rv=interp1((1:numel(resp))/fs,resp,tv,'linear','extrap')';
  Rphys=[cos(phic) sin(phic) cos(2*phic) sin(2*phic) rv-mean(rv) [0;diff(rv)]];

  epr=ep-Rphys*(Rphys\ep); edr=ed-Rphys*(Rphys\ed);   % RETROICOR residuals

  fa=alias(hr/60);
  subs{end+1}=sub; %#ok<SAGROW>
  res(end+1,:)=[lf(ep,TR) lf(epr,TR) lf(ed,TR) lf(edr,TR) ...
                cardfrac(ep,TR,fa) cardfrac(ed,TR,fa)]; %#ok<SAGROW>
end

m=mean(res,1);
fprintf('\n===== DEFINITIVE PONS TEST (n=%d) =====\n',size(res,1));
fprintf('pons  low-freq: raw=%.2f  after RETROICOR=%.2f\n', m(1), m(2));
fprintf('DLPFC low-freq: raw=%.2f  after RETROICOR=%.2f  (control)\n', m(3), m(4));
fprintf('power AT cardiac-aliased freq: pons=%.2f  DLPFC=%.2f\n', m(5), m(6));
fprintf('\nVERDICT:\n');
if m(5) > m(6)+0.05
  fprintf(' - pons power concentrates at the cardiac freq -> contamination is CARDIAC (real).\n');
end
if m(2) > m(1)+0.10
  fprintf(' - RETROICOR RAISED pons low-freq -> node partly RECOVERABLE.\n');
else
  fprintf(' - RETROICOR did NOT recover pons -> not usable even with full physio denoising.\n');
end

function u=eig1(Yv); Yv=Yv-mean(Yv,1); [U,~,~]=svd(Yv,'econ'); u=U(:,1); end
function v=lf(u,TR)
  u=u-mean(u); N=numel(u); P=abs(fft(u)).^2; f=(0:N-1)/(N*TR); h=1:floor(N/2);
  P=P(h); f=f(h); v=sum(P(f<0.1))/sum(P);
end
function v=cardfrac(u,TR,fa)
  u=u-mean(u); N=numel(u); P=abs(fft(u)).^2; f=(0:N-1)/(N*TR); h=1:floor(N/2);
  P=P(h); f=f(h); v=sum(P(abs(f-fa)<0.03))/sum(P);
end
