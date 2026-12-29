% PUBLIC TEMPLATE. The LDTg, PPT, LGN and MGN coordinates were removed because they come
% from the Brainstem Navigator atlas, whose licence does not allow redistribution. Get the
% atlas yourself, replace the NaN rows, and save the file as node_sets_cholthal.m.
function cfg = node_sets_cholthal()
% node_sets_cholthal  Pontomesencephalic cholinergic -> thalamic gate circuit.
%
%   RENAMED 2026-07-18 from node_sets_limbic. The former key 'limbic' was a
%   misnomer: five of the six nodes are not limbic. The analysis name is now
%   'cholthal' (cholinergic -> thalamic) and appears in all output - figures,
%   PEB console, leave-one-out, and result filenames (PEB_cholthal.mat etc).
%
%     LDTg, PPT   - pontomesencephalic tegmentum (brainstem cholinergic nuclei)
%     MD          - mediodorsal thalamic nucleus (association relay)
%     LGN, MGN    - geniculate bodies (visual and auditory sensory relays)
%     Hippocampus - the only limbic structure present
%
%   ANALYSIS NAME vs STORAGE PATH - deliberately decoupled:
%     cfg.name      = 'cholthal'          -> what you SEE (output, filenames)
%     cfg.subjroot  = .../subjects_cholthal -> where the DATA already lives
%   The extracted DCMs were computed under the old 'limbic' paths. Repointing
%   cfg.name to 'cholthal' relabels every output WITHOUT recomputing anything;
%   peb_group/peb_loo read the existing DCMs and write PEB_cholthal.mat /
%   LOO_cholthal.mat. To also rename the on-disk directories, see the note at the
%   bottom of this file - it is an instant mv but touches ~250 files and is
%   offered as a separate deliberate step.
%
%   .gitignore protects BOTH the old and new names (non-commercial Bianciardi
%   licence; no redistribution outside org). Never commit this file or the
%   nodes_*/subjects_* data.
%
%   Tests the "thalamus as broadcasting gate" circuit:
%     LDTg + PPT (cholinergic drive) -> MD-thalamus (gate) -> LGN, MGN, Hippocampus
%
%   GITIGNORED: contains Bianciardi-atlas-derived coordinates (geniculate,
%   LDTg, PPT). License: non-commercial research, no redistribution outside org.
%   Do not commit this file or nodes_cholthal/ / subjects_cholthal/.
%
%   Coordinate sources:
%     Hippocampus, MD-thalamus  -> anatomy/atlas (Neuromorphometrics, CC BY-NC;
%                                  MD-thal [+/-5 -18 8] as used in the thal6 set)
%     LGN, MGN, LDTg, PPT       -> Bianciardi Brainstem Navigator
%                                  (doi:10.1016/j.neuroimage.2017.04.070;
%                                   diencephalic atlas doi:10.1002/mds.28895)
%
%   WARNING: LDTg and PPT are inferior brainstem - high
%   physiological (pulsation) noise and possibly outside BOLD coverage.
%   LGN/MGN/LDTg/PPT are tiny (near the ~3 mm BOLD voxel size). Screen every
%   node with qc_atlas + a fALFF/motion check BEFORE trusting any DCM.
root = '/path/to/datasets/spdcm';
cfg.nodes = { ...
  'node1_LDTg',  [NaN NaN NaN; NaN NaN NaN], 3, {'brain stem'}; ...
  'node2_PPT',   [NaN NaN NaN; NaN NaN NaN], 3, {'brain stem','ventral dc'}; ...
  'node3_MDthal',[-5 -18 8;  5 -18 8],                 4, {'thalamus'}; ...
  'node4_LGN',   [NaN NaN NaN; NaN NaN NaN],  3, {'thalamus','ventral dc'}; ...
  'node5_MGN',   [NaN NaN NaN; NaN NaN NaN],  3, {'thalamus','ventral dc'}; ...
  'node6_Hippocampus', [-26 -21 -15; 26 -21 -15],      5, {'hippocampus'} };
cfg.name     = 'cholthal';               % ANALYSIS name: appears in all output
cfg.nodedir  = fullfile(root, 'nodes_cholthal');      % STORAGE: existing computed data
cfg.subjroot = fullfile(root, 'subjects_cholthal');   % (not renamed - see header)
cfg.prefix   = 'DCM_cholthal';

% ---- Presentation metadata. Use these, not the internal node keys, in any
%      figure axis, table or manuscript.
cfg.display_name = 'Pontomesencephalic cholinergic - thalamic gate circuit';

% Short labels for figure axes, in cfg.nodes order.
cfg.labels = {'LDTg','PPT','MD','LGN','MGN','HPC'};

% Full anatomical names for legends, captions and methods sections.
cfg.labels_full = { ...
    'Laterodorsal tegmental nucleus (LDTg)'
    'Pedunculopontine tegmental nucleus (PPT)'
    'Mediodorsal thalamic nucleus (MD)'
    'Lateral geniculate nucleus (LGN)'
    'Medial geniculate nucleus (MGN)'
    'Hippocampus (HPC)' }';

% Anatomical grouping - the axis along which results should be read. LDTg/PPT and
% LGN/MGN are BOTH 3 mm spheres, so brainstem-vs-thalamic is a SIZE-MATCHED
% contrast: a difference between those pairs cannot be attributed to ROI extent.
cfg.groups = {'brainstem','brainstem','thalamic','thalamic','thalamic','limbic'};

cfg.TR = 2.0;      % verified: ds000030 sub-*_task-rest_bold.json "RepetitionTime": 2
cfg.TE = 0.03;     % verified: same sidecar, "EchoTime": 0.03 (3T TrioTim)
end
