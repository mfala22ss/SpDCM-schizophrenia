# Protocol — Pontomesencephalic cholinergic → thalamic-gate circuit (cholthal)

A reproducible, from-zero protocol for the 6-node cholinergic effective-connectivity
analysis on ds000030 (UCLA CNP LA5c). Every project should have one of these.

**Node set is the single source of truth:** `node_sets_cholthal.m`
(6 nodes: LDTg, PPT, MD, LGN, MGN, HPC; coordinates from the Bianciardi Brainstem
Navigator + Neuromorphometrics; **non-redistributable — keep gitignored**).

---

## 0. Prerequisites (verify before running)

| Requirement | Path / check |
|---|---|
| SPM25 on the MATLAB path | `spm('Ver')` |
| fMRIPrep derivatives | `/path/to/datasets/derivatives/fmriprep/sub-*/func/*_task-rest_bold_confounds.tsv` |
| Participants table | `/path/to/datasets/ds000030/participants.tsv` |
| Physio (for the heart-rate QC) | `/path/to/datasets/physio/` (else run `fetch_physio.sh`) |
| Node masks | `nodes_cholthal/node*.nii` (6 files) |

**Motion source (fixed 2026-07-18):** `qc_motion.m` reads `FramewiseDisplacement`
from the fMRIPrep confounds — complete for every subject. Do NOT revert to MRIQC
`funcMRIQC.csv`: it covered only ~2/3 of subjects and caused `fd=0` substitution for
42/117, corrupting the motion covariate.

---

## 1. Node integrity (do this first, every time)

```matlab
cfg = node_sets_cholthal();
% each node mask should be non-empty and fall in its expected atlas territory
for k = 1:size(cfg.nodes,1)
    qc_atlas(fullfile(cfg.nodedir, [cfg.nodes{k,1} '.nii']), cfg.nodes{k,4}, atlas);
end
```
Coordinates are provenance-tracked in `verified_coordinates.md`. A node that fails
its atlas label is a stop-the-line error — fix the coordinate before proceeding.

## 2. Extract time series → first-level spectral DCMs

```matlab
extract_dcm(cfg);        % first eigenvariate per node, adjust = NaN (rest), 14 nuisance regressors
```
Produces `subjects_cholthal/sub-*/DCM_cholthal_sub-*.mat`. Spectral DCM
(`spm_dcm_fmri_csd`, `induced = 1`). Re-run only if nodes or preprocessing change.

## 3. Group inference (PEB) + Bayesian model reduction

```matlab
peb_group(cfg);          % 2nd-level PEB over A; covariates: mean, SCHZ, age, sex, meanFD (fMRIPrep)
```
Writes `PEB_cholthal.mat` (PEB, BMA, GCM, X, Xn). Motion enters twice: as an
exclusion gate (`fd > 0.5` dropped) and as a nuisance covariate.

## 4. Out-of-sample validation

```matlab
peb_loo(cfg);            % leave-one-out; predicts diagnosis, motion-adjusted
```
Writes `LOO_cholthal.mat` (r, p).

---

## 5. Quality control — the analysis is not done until ALL of these pass/are reported

| Check | Command | Interprets |
|---|---|---|
| Spectral quality | `qc_lfpower(cfg)` | is the node signal tissue-like (cortex ~0.49, CSF ~0.27)? |
| Size-matched contrast | (inside `qc_lfpower`) | is low quality just small ROIs? |
| RETROICOR before/after | `compare_physio(struct('save',true))` | is low quality cardiac pulsation? |
| Heart rate by group | `qc_heartrate` | group-specific aliasing FD cannot remove |
| Head motion by group | via `qc_motion` | motion confound vs diagnosis effect |
| **Design collinearity** | `corrcoef(X(:,2:end))` + join heart rate | is the group contrast clean? \|r\|>0.3 = not |
| **Permutation null** | `peb_null(cfg, struct('nperm',5))` | is Pp=1.000 evidence or BMR over-confidence? |
| **Prior sensitivity** | (inside `peb_null`) | is the posterior prior-driven? |
| Subject leverage | `dcm_diagnostics(cfg)` | do a few poor-fit subjects distort the group? |

## 6. Reporting

```matlab
collect_results        % results/RESULTS.md ledger + per-test CSVs
print_results          % one console/text summary of every saved result
print_ec               % effective connectivity per area -> results/EC_all.txt
make_tables            % paper/tables/*.tex (one table per result)
```

---

## Interpretation rules (do not skip)

1. **Cross-validation success is not proof of a neural effect.** A confound that
   differs by group (heart rate, motion) is itself a group-separating signal a
   classifier can exploit. Rows in §5 test whether the signal is neural.
2. **Pp = 1.000 is not evidence until the permutation null is clean.** If random
   diagnosis labels also reach Pp > 0.95, the posterior is BMR over-confidence.
   Report the null result alongside any between-group Pp.
3. **A covariate only controls a confound if it is real and complete.** Check the
   design matrix for fabricated/substituted values before claiming "adjusted for X".
4. **Group-mean architecture vs between-group difference are separate claims.**
   The null tests the difference; spectral quality tests the mean.

## Provenance / do-not-commit

`node_sets_cholthal.m`, `nodes_cholthal/`, `subjects_cholthal/`,
`subjects_cholthal_physio/`, and `results/` are gitignored (Bianciardi-derived,
non-redistributable). Never commit or redistribute them.
