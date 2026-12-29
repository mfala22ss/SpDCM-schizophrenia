# Spectral DCM in schizophrenia: two analyses of ds000030

Do the connections between brainstem, thalamus and cortex differ in people with schizophrenia? Two analyses of the public UCLA CNP study, with the checks that decide how far the answers can be trusted.

**In one line: these analyses do not show a neural difference between the groups.** This is exploratory work and has not been peer reviewed.

> **Please cite this work.** If you use the code, figures, results or text, or if an idea here inspired your own work, cite:
>
> Alenezi, M. (2026). *Spectral DCM in schizophrenia: two analyses of ds000030*. GitHub. https://github.com/mfala22ss/spdcm-schizophrenia
>
> Forms for LaTeX (BibTeX, biblatex), APA, MLA, Chicago, Harvard, IEEE, Vancouver and RIS are ready to copy at the end of [LICENSE](LICENSE). What the licences require is set out under [Licence](#7-licence-and-citation).

## Contents

1. [Introduction](#1-introduction)
2. [Hypothesis](#2-hypothesis)
3. [Results in brief](#3-results-in-brief)
4. [The study in full](#4-the-study-in-full): [data](#41-data), [methods](#42-methods), [results, figure by figure](#43-results-figure-by-figure), [limits](#44-limits)
5. [Every file, explained](#5-every-file-explained)
6. [Replicate it](#6-replicate-it)
7. [Licence and citation](#7-licence-and-citation)
8. [References](#8-references)

---

# 1. Introduction

Brain regions influence each other all the time, even at rest. **Resting-state fMRI** records the slow blood signal in each region while a person lies still. **Dynamic causal modelling (DCM)** goes one step further than asking which regions rise and fall together: it estimates which region drives which, and how strongly. The spectral version used here does this from the frequencies in the signal.

## Why this question

**The thalamus and brainstem are hard to study in living people.** The thalamus passes signals to the cortex. Two small brainstem nuclei, LDTg and PPT, send acetylcholine to it. If their influence differs in schizophrenia, a model of directed connections is one way to look for it without surgery or drugs.

**The same regions are the easiest place to be fooled.** They are small, deep, and next to pulsing arteries and fluid. A heartbeat or a head movement can look like a brain signal, and people with schizophrenia may differ in both. So half of this work is about the measurement: can these regions be recorded at all, and does a group difference survive once the body is ruled out?

# 2. Hypothesis

> Directed connections between the brainstem, the thalamus and the cortex or hippocampus differ between people with schizophrenia and controls, and the difference is strong enough to predict the diagnosis of a person the model has not seen.

This was not registered in advance: it is the question the two analyses were built to test. A group difference counts here only if it passes all four checks.

| Check | What it rules out |
|---|---|
| Each region's signal is mostly slow | pulsation and fluid read as brain activity |
| Diagnosis is predicted in people left out of the fit | a difference that exists only in the people it was fitted to |
| Shuffled diagnosis labels do not give the same result | an over-confident model |
| Heart rate and head motion are equal, or cannot explain it | a body difference read as a brain difference |

# 3. Results in brief

**Background.** Two analyses of resting fMRI from the public study `ds000030`, comparing people with schizophrenia and controls. **Method.** Spectral DCM for each person, then parametric empirical Bayes across the group. **Findings:**

- **The pons could not be measured well enough.** Only 0.40 of its signal was slow, below the 0.65 mark that cortex and most thalamic regions pass.
- **The first analysis is superseded.** An extraction setting kept head-motion and body signals in instead of removing them. Its connections cannot be relied on, and neither can its failed predictions.
- **The second analysis predicted diagnosis weakly out of sample** (r = 0.226, p = 0.014).
- **But the group effects did not survive shuffled labels**, and the groups also differed in heart rate (74.0 against 63.4 beats per minute) and head motion (0.268 against 0.158 mm).

**Conclusion.** The prediction can come from heartbeat and movement. The hypothesis is not supported.

| Check | Six regions (superseded) | Brainstem, thalamus, hippocampus |
|---|---|---|
| Signal mostly slow | passed | failed in the brainstem |
| Predicts people left out | no, but unreliable | yes, weakly |
| Survives shuffled labels | not tested | **no** |
| Equal heart rate and motion | not reported | **no** |

# 4. The study in full

## 4.1 Data

OpenNeuro `ds000030`, the UCLA Consortium for Neuropsychiatric Phenomics study: resting fMRI, one image every 2 seconds, about 152 images per person, already preprocessed with fMRIPrep.

| Folder | What it is | Status |
|---|---|---|
| `thalamocortical-6node/` | July 11, 2026. Six thalamic and cortical regions, 124 people (75 controls, 49 schizophrenia). | **DCM results superseded.** The region signals were extracted with a wrong setting (`adjust = 1`) that kept the head-motion and body signals instead of removing them. Neither the directed effects nor the null predictions can be relied on. |
| `cholinergic-thalamic/` | July 18, 2026. Brainstem cholinergic nuclei, thalamus and hippocampus, 117 people (73 controls, 44 schizophrenia). | That setting is fixed. Diagnosis was predicted out of sample (r = 0.226, p = 0.014), but the group effects do not survive a label-permutation test, and the groups also differ in heart rate and head motion. The group results predate the 60% variance-explained gate added on July 23, 2026. |
| `corrected-pipeline/` | The four scripts as corrected by July 23, 2026, and the note explaining the extraction error. | Use these for any re-run. |

The documents inside the first two folders are kept as they were written, so some of their statements are overtaken by the table above.

## 4.2 Methods

1. **Choose regions and draw masks.** First analysis: mediodorsal thalamus (MD), pulvinar, DLPFC, ACC, STG and visual cortex. Second: LDTg, PPT, MD, LGN, MGN and hippocampus.
2. **Check the signal.** Measure how much of each region's signal is slow, below 0.1 Hz.
3. **Clean and extract.** Remove head movement, white matter and fluid signals, then keep one time course per region. SPM's `adjust` setting decides what is removed: `1` kept the unwanted signals, `NaN` is the correction.
4. **Fit a model per person.** Spectral DCM (`spm_dcm_fmri_csd`) estimates every directed connection.
5. **Compare the groups.** Parametric empirical Bayes, with age, sex and head motion as covariates.
6. **Predict.** Leave one person out, fit on the rest, predict that person's diagnosis, repeat for everyone.
7. **Try to break it.** Shuffle the labels, compare heart rate and movement, and repeat the quality check with the heartbeat removed.

## 4.3 Results, figure by figure

LDTg and PPT are two brainstem nuclei that release acetylcholine. MD, LGN and MGN are parts of the thalamus, and HPC is the hippocampus. SCHZ means schizophrenia.

### Part 1. Can these brain regions be measured at all?

#### Figure 1. How cleanly each region can be measured

<img src="figures/01.png" width="760" alt="How cleanly each region can be measured">

Real resting brain signal is slow, below about 0.1 Hz. Heartbeat and fluid movement are not. Each bar is the share of a region's signal that is slow, in 20 people. Cortex and most thalamic regions pass the 0.65 mark. The pons, in the brainstem, scores 0.40 and fails, so its signal is mostly pulsation from nearby arteries and fluid.

#### Figure 2. The first screen, with four regions

<img src="figures/02.png" width="760" alt="The first screen, with four regions">

The same check in 17 controls on the raw signal. Thalamus, visual cortex and DLPFC score 0.84 to 0.91. The pons scores 0.45 and stands alone. This is why the first analysis moved from the brainstem to thalamus and cortex.

#### Figure 3. Why explained variance is the wrong check

<img src="figures/03.png" width="760" alt="Why explained variance is the wrong check">

Grey bars show how much of a region's signal one shared time course explains. Green bars show the slow share. Fluid (CSF) has more explained variance than clean cortex (0.52 against 0.29), so that measure cannot tell brain signal from pulsation. The slow share can.

### Part 2. Six thalamic and cortical regions

#### Figure 4. One person's model fit

<img src="figures/04.png" width="760" alt="One person's model fit">

Spectral DCM describes the signal as frequencies and asks which directed connections would produce them. The top plots compare the measured and predicted spectra for one person. The bars are the estimated parameters. A good fit shows that the model can describe the signal. It does not show that the signal is neural.

#### Figure 5. Connections that seemed to differ in schizophrenia

<img src="figures/05.png" width="760" alt="Connections that seemed to differ in schizophrenia">

Green connections were estimated as stronger and red as weaker in schizophrenia, in the same 124 people the model was fitted to. **Superseded:** the region signals were extracted with a setting that kept head-motion and body signals in, so these differences cannot be relied on.

#### Figure 6. The same connection changes sign

<img src="figures/06.png" width="760" alt="The same connection changes sign">

Thalamus to anterior cingulate is -0.193 with four regions and +0.236 with six. An effect that reverses when regions are added is not a stable finding, even before the extraction error is considered.

#### Figure 7. Can it predict who has a diagnosis?

<img src="figures/07.png" width="760" alt="Can it predict who has a diagnosis?">

Each person is predicted from a model fitted on everyone else. None of the three models predicts diagnosis (r = 0.03, 0.10 and -0.09). **Superseded:** these null results came from the same faulty extraction, so they are not evidence that no effect exists.

### Part 3. Brainstem, thalamus and hippocampus

#### Figure 8. Signal quality in the second analysis

<img src="figures/08.png" width="760" alt="Signal quality in the second analysis">

One dot per person and region, 124 people, after the extraction error was fixed. LDTg and PPT, the two brainstem nuclei, sit at 0.22 and 0.25, at or below fluid (0.27). LGN and MGN are spheres of the same 3 mm size and score 0.33, so small size alone does not explain the low brainstem values. The axis labels were shifted in the original drawing and are corrected here.

#### Figure 9. The same signals, frequency by frequency

<img src="figures/09.png" width="760" alt="The same signals, frequency by frequency">

MD thalamus and hippocampus carry most of their power at slow frequencies, on the left. The brainstem regions carry more at fast frequencies, on the right. With one image every 2 seconds, a heartbeat near 1 Hz is too fast to follow and shows up falsely at about 0.2 Hz, where the brainstem lines rise.

#### Figure 10. Does removing the heartbeat rescue the brainstem?

<img src="figures/10.png" width="760" alt="Does removing the heartbeat rescue the brainstem?">

RETROICOR models heartbeat and breathing and removes them. In 96 people the brainstem values rise from 0.22 to 0.26 and from 0.25 to 0.27. That fits a pulsation problem, but they remain close to fluid and well below tissue.

#### Figure 11. Average connections across everyone

<img src="figures/11.png" width="760" alt="Average connections across everyone">

Read from column to row: how strongly each region drives another, both groups together. Blue lowers activity, red raises it, and a black outline marks a posterior probability above 0.95. Cells on the diagonal are each region's control of itself, on a different scale. The starred regions, LDTg and PPT, failed the signal check, so their connections may not be neural.

#### Figure 12. Into and out of the brainstem

<img src="figures/12.png" width="760" alt="Into and out of the brainstem">

The same averages drawn as a network. Input to the brainstem from thalamus and hippocampus is estimated as inhibitory (blue). Output is weaker and mostly excitatory (red). This is the average of both groups, not a difference between them.

#### Figure 13. The network in space

<img src="figures/13.png" width="760" alt="The network in space">

All credible connections, seen from the side: brainstem at the bottom, thalamus above, hippocampus in green.

#### Figure 14. The network inside a brain

<img src="figures/14.png" width="760" alt="The network inside a brain">

The same regions inside a transparent brain, to show how deep and close together they are. That is part of why they are hard to measure.

#### Figure 15. Predicting diagnosis out of sample

<img src="figures/15.png" width="760" alt="Predicting diagnosis out of sample">

Each dot is one person, predicted from a model fitted on everyone else. This chart shows r = 0.211, p = 0.022. The value after complete head-motion data were added is r = 0.226, p = 0.014. The two groups overlap heavily, and the group effects do not survive when the diagnosis labels are shuffled.

#### Figure 16. Diagnosis against head motion

<img src="figures/16.png" width="760" alt="Diagnosis against head motion">

For each connection, blue is the effect of schizophrenia and orange the effect of head motion, in the same units. On the connections where head motion matters, its effect is mostly larger, and on some it points the other way.

#### Figure 17. People with schizophrenia moved more

<img src="figures/17.png" width="760" alt="People with schizophrenia moved more">

Median movement between images is 0.268 mm against 0.158 mm. This chart covers the 82 people with values in the older motion file. The final analysis took motion from fMRIPrep, which covers everyone.

#### Figure 18. And their hearts beat faster

<img src="figures/18.png" width="760" alt="And their hearts beat faster">

74.0 against 63.4 beats per minute, in 23 and 50 people (d = 0.97, p = 0.001). Because images come every 2 seconds, the two rates show up at different false frequencies: 0.061 Hz for controls, inside the range the model reads, and 0.210 Hz for schizophrenia, outside it. A group difference can therefore come from heartbeat alone.

## 4.4 Limits

- **The groups differ in body signals.** Heart rate and movement were not matched, and a covariate does not fully remove them.
- **Brainstem nuclei are small** and sit beside pulsing arteries. Both failed the signal check here.
- **Medication was not modelled.** It can change heart rate and the blood signal.
- **The group results predate the last quality gate** (60% variance explained, added July 23, 2026). They have not been re-run with it.
- **One dataset, no replication.** The questions were not registered in advance.

# 5. Every file, explained

## The second analysis: `cholinergic-thalamic/`

| File | What it does |
|---|---|
| [`node_sets_cholthal.example.m`](cholinergic-thalamic/code/node_sets_cholthal.example.m) | The list of six regions, their coordinates and the settings every other script reads. Four coordinates are blank because of the atlas licence: fill them in and save it as `node_sets_cholthal.m`. |
| [`build_nodes.m`](cholinergic-thalamic/code/build_nodes.m) | Turns the coordinates into region masks on the same grid as the fMRI images. |
| [`extract_dcm.m`](cholinergic-thalamic/code/extract_dcm.m) | For each person: takes one signal per region, removes head motion and body signals, and fits the spectral DCM. |
| [`peb_group.m`](cholinergic-thalamic/code/peb_group.m) | Compares the groups with parametric empirical Bayes. Age, sex and head motion are covariates, and people who moved more than 0.5 mm on average are left out. |
| [`peb_loo.m`](cholinergic-thalamic/code/peb_loo.m) | Predicts each person's diagnosis from a model fitted on everyone else. |
| [`peb_null.m`](cholinergic-thalamic/code/peb_null.m) | Shuffles the diagnosis labels and fits again. If shuffled labels look as convincing as real ones, the real result is not evidence. |
| [`peb_priors.m`](cholinergic-thalamic/code/peb_priors.m) | Reports the prior variance the group model really used. |
| [`qc_lfpower.m`](cholinergic-thalamic/code/qc_lfpower.m) | Measures the share of slow signal in each region. |
| [`qc_motion.m`](cholinergic-thalamic/code/qc_motion.m) | Average head movement per person, from the fMRIPrep files. |
| [`qc_heartrate.m`](cholinergic-thalamic/code/qc_heartrate.m) | Tests whether heart rate differs between the groups. |
| [`compare_physio.m`](cholinergic-thalamic/code/compare_physio.m) | Signal quality before and after heartbeat removal (RETROICOR), in the same people. |
| [`dcm_diagnostics.m`](cholinergic-thalamic/code/dcm_diagnostics.m) | How well each person's model fits, and how much each person pulls on the group result. |
| [`read_tsv_gz.m`](cholinergic-thalamic/code/read_tsv_gz.m) | Helper that reads a compressed table into MATLAB. |
| [`collect_results.m`](cholinergic-thalamic/code/collect_results.m)<br>[`print_results.m`](cholinergic-thalamic/code/print_results.m)<br>[`print_ec.m`](cholinergic-thalamic/code/print_ec.m)<br>[`make_tables.m`](cholinergic-thalamic/code/make_tables.m) | Gather the saved numbers, print them, list the connections of every region, and write one table per result. |
| [`figs_paper.m`](cholinergic-thalamic/code/figs_paper.m)<br>[`figs_peb.m`](cholinergic-thalamic/code/figs_peb.m)<br>[`fig_ec_network.m`](cholinergic-thalamic/code/fig_ec_network.m)<br>[`brainnet_render.m`](cholinergic-thalamic/code/brainnet_render.m)<br>[`make_brainnet.m`](cholinergic-thalamic/code/make_brainnet.m) | Draw the figures: quality and group charts, the network from the side, and the network inside a transparent brain. |

## Coordinates, protocol and figures of the second analysis

| File | What it does |
|---|---|
| [`coordinates_public.csv`](cholinergic-thalamic/code/brain_coordinates/coordinates_public.csv) | The region coordinates that may be shared, each with its source. |
| [`load_coords.m`](cholinergic-thalamic/code/brain_coordinates/load_coords.m)<br>[`get_coord.m`](cholinergic-thalamic/code/brain_coordinates/get_coord.m)<br>[`load_atlas.m`](cholinergic-thalamic/code/brain_coordinates/load_atlas.m)<br>[`region_lookup.py`](cholinergic-thalamic/code/brain_coordinates/region_lookup.py) | Look up a region by name and return its coordinates, in MATLAB or Python. |
| [`build_atlas_registry.py`](cholinergic-thalamic/code/brain_coordinates/build_atlas_registry.py) | Rebuilds the full coordinate table from the atlas copy that ships with SPM. |
| [`verify_coords.py`](cholinergic-thalamic/code/brain_coordinates/verify_coords.py) | Checks every coordinate against the atlas it came from. |
| [`README.md`](cholinergic-thalamic/code/brain_coordinates/README.md) | How the registry is organised. |
| [`PROTOCOL_cholthal.md`](cholinergic-thalamic/docs/PROTOCOL_cholthal.md) | The full protocol, step by step, with the quality checks and the rules for reading the results. |
| [`figures/`](cholinergic-thalamic/figures) | The original figures as PDF and PNG. |

## The first analysis: `thalamocortical-6node/`

| File | What it does |
|---|---|
| [`README.md`](thalamocortical-6node/README.md)<br>[`METHODS.md`](thalamocortical-6node/METHODS.md)<br>[`RESULTS.md`](thalamocortical-6node/RESULTS.md)<br>[`FIGURES.md`](thalamocortical-6node/FIGURES.md)<br>[`PONS_FINDING.md`](thalamocortical-6node/PONS_FINDING.md) | Index, methods with every participant ID, all numbers, one line per figure, and why the pons was dropped. Kept as written, so the superseded results are still in them. |
| [`build_nodes.m`](thalamocortical-6node/scripts/build_nodes.m)<br>[`build_nodes6.m`](thalamocortical-6node/scripts/build_nodes6.m) | Make the masks for the four-region and six-region models. |
| [`extract_dcm.m`](thalamocortical-6node/scripts/extract_dcm.m)<br>[`extract_dcm6.m`](thalamocortical-6node/scripts/extract_dcm6.m) | Region signals and spectral DCM per person. **These contain the `adjust = 1` error.** Use `corrected-pipeline/extract_dcm.m`. |
| [`peb_group.m`](thalamocortical-6node/scripts/peb_group.m)<br>[`peb_group6.m`](thalamocortical-6node/scripts/peb_group6.m) | Group comparison for the two models. |
| [`qc_nodes.m`](thalamocortical-6node/scripts/qc_nodes.m)<br>[`qc_brainstem.m`](thalamocortical-6node/scripts/qc_brainstem.m)<br>[`qc_vta_dmn.m`](thalamocortical-6node/scripts/qc_vta_dmn.m) | Signal quality of the chosen regions, of five brainstem nuclei, and of midbrain nuclei against the default mode network. |
| [`screen6.m`](thalamocortical-6node/scripts/screen6.m)<br>[`screen_networks.m`](thalamocortical-6node/scripts/screen_networks.m)<br>[`screen_thal2.m`](thalamocortical-6node/scripts/screen_thal2.m) | Quality screens run before choosing regions. |
| [`test_ve_pulsation.m`](thalamocortical-6node/scripts/test_ve_pulsation.m)<br>[`test_pgo.m`](thalamocortical-6node/scripts/test_pgo.m)<br>[`test_pons_definitive.m`](thalamocortical-6node/scripts/test_pons_definitive.m) | Tests of whether the pons signal is neural or pulsation, the last one with recorded heartbeat. |
| [`save_all_figures.m`](thalamocortical-6node/scripts/save_all_figures.m) | Redraws the SPM figures. |
| [`build_nodes.m`](thalamocortical-6node/1st_ex/build_nodes.m)<br>[`voi_dcm_fmriprep.m`](thalamocortical-6node/1st_ex/voi_dcm_fmriprep.m)<br>[`qc_ve.m`](thalamocortical-6node/1st_ex/qc_ve.m)<br>[`README.md`](thalamocortical-6node/1st_ex/README.md) | The first brainstem attempt, kept to show how explained variance misled it. |
| [`nodes/`](thalamocortical-6node/nodes)<br>[`nodes6/`](thalamocortical-6node/nodes6) | Region masks for the two models (NIfTI images). |
| [`figures/`](thalamocortical-6node/figures) | The original figures. `figures/spm/` holds saved SPM windows, named by the time they were saved. |

## The corrected scripts: `corrected-pipeline/`

| File | What it does |
|---|---|
| [`RETRACTION-voi-adjustment.md`](corrected-pipeline/RETRACTION-voi-adjustment.md) | What the extraction error was, the evidence for it, and which results it withdraws. |
| [`extract_dcm.m`](corrected-pipeline/extract_dcm.m) | The corrected extraction (`adjust = NaN`), which also saves fit measures for each person. |
| [`peb_group.m`](corrected-pipeline/peb_group.m)<br>[`qc_lfpower.m`](corrected-pipeline/qc_lfpower.m)<br>[`qc_motion.m`](corrected-pipeline/qc_motion.m) | Group comparison, now leaving out models that explain less than 60% of the variance, plus the slow-signal and head-motion checks. |

## Top level

| File | What it does |
|---|---|
| [`figures/`](figures) | The 18 pictures shown in section 4.3, in order. |
| [`LICENSE`](LICENSE)<br>[`LICENSE-CC-BY-4.0.txt`](LICENSE-CC-BY-4.0.txt)<br>[`CITATION.cff`](CITATION.cff) | MIT licence for code, CC BY 4.0 for documents and figures, and the citation GitHub reads. |

# 6. Replicate it

**You need** MATLAB (R2026a was used) with the Signal Processing and Statistics toolboxes, SPM25 (25.01.02), and the fMRIPrep derivatives of `ds000030` from [OpenNeuro](https://openneuro.org/datasets/ds000030/).

**What was left out, and how to get it**

- Region masks and coordinates from the Brainstem Navigator atlas (Bianciardi and colleagues).
  Its licence does not allow redistribution. Get the atlas from its authors, then fill in
  `cholinergic-thalamic/code/node_sets_cholthal.example.m` and save it as `node_sets_cholthal.m`.
  `thalamocortical-6node/1st_ex/build_nodes.m` rebuilds the pontine mask from the atlas.
- The Neuromorphometrics coordinate table (non-commercial licence).
  `brain_coordinates/build_atlas_registry.py` makes it from the copy that ships with SPM.
- The interactive MATLAB figures, because the atlas coordinates are stored inside them.
- The imaging data. Download it from OpenNeuro.

**Steps for the second analysis**

1. Download the data. Change every `/path/to/...` at the top of the scripts to your own folders.
2. Get the Brainstem Navigator atlas, fill in the coordinates, and save `node_sets_cholthal.m`.
3. Run this in MATLAB:

```matlab
addpath('/path/to/spm')
cd cholinergic-thalamic/code
cfg = node_sets_cholthal();
build_nodes(cfg)       % region masks
qc_lfpower(cfg)        % is each signal mostly slow?
extract_dcm(cfg)       % one model per person
peb_group(cfg)         % compare the groups
peb_loo(cfg)           % predict people left out
peb_null(cfg)          % shuffled labels
qc_heartrate           % heart rate by group
collect_results        % gather every number
```

4. Compare with section 3. [`PROTOCOL_cholthal.md`](cholinergic-thalamic/docs/PROTOCOL_cholthal.md) explains every step and how to read each check.

**For a new analysis**, start from `corrected-pipeline/`, not from the older copies. The first analysis can be repeated with [`METHODS.md`](thalamocortical-6node/METHODS.md), but its extraction error comes with it.

# 7. Licence and citation

**What you must do.** The MIT licence for the code requires you to keep the copyright notice, "Copyright (c) 2026 Meshaal Alenezi", in every copy or substantial part. CC BY 4.0 for the documents, figures and slides requires you to credit Meshaal Alenezi, link to the licence and say what you changed.

**What you are asked to do.** Cite this repository in any paper, thesis, talk, post or software that uses it or builds on its ideas, methods or findings. Copyright does not cover ideas, so this part is a request based on normal academic practice, not a condition of the licence.


**Free to use, with credit to Meshaal Alenezi.**

- **Code: [MIT](LICENSE).** Every copy or substantial part must keep the copyright notice.
- **Documents and figures: [CC BY 4.0](LICENSE-CC-BY-4.0.txt).** Give credit, link to the licence and say what was changed.
- **Cite as:** Meshaal Alenezi (2026). https://github.com/mfala22ss/spdcm-schizophrenia. GitHub's "Cite this repository" button gives other formats.

SPM (GNU GPL), the atlases and `ds000030` (CC0) keep their own terms. Please cite the dataset: https://www.nature.com/articles/sdata2016110

# 8. References

Each DOI was checked on Crossref on 29 December 2026.

1. Almgren, H., Van de Steen, F., Kühn, S., et al. (2018). Variability and reliability of effective connectivity within the core default mode network. NeuroImage 183, 757-768. https://doi.org/10.1016/j.neuroimage.2018.08.053
2. Bianciardi, M., Toschi, N., Edlow, B. L., et al. (2015). Toward an in vivo neuroimaging template of human brainstem nuclei. Brain Connectivity 5, 597-607. https://doi.org/10.1089/brain.2015.0347
3. Esteban, O., Markiewicz, C. J., Blair, R. W., et al. (2019). fMRIPrep: a robust preprocessing pipeline for functional MRI. Nature Methods 16, 111-116. https://doi.org/10.1038/s41592-018-0235-4
4. Friston, K. J., Kahan, J., Biswal, B., Razi, A. (2014). A DCM for resting state fMRI. NeuroImage 94, 396-407. https://doi.org/10.1016/j.neuroimage.2013.12.009
5. Friston, K. J., Litvak, V., Oswal, A., et al. (2016). Bayesian model reduction and empirical Bayes for group (DCM) studies. NeuroImage 128, 413-431. https://doi.org/10.1016/j.neuroimage.2015.11.015
6. Glover, G. H., Li, T. Q., Ress, D. (2000). Image-based method for retrospective correction of physiological motion effects in fMRI: RETROICOR. Magnetic Resonance in Medicine 44, 162-167. https://doi.org/10.1002/1522-2594(200007)44:1%3C162::aid-mrm23%3E3.0.co;2-e
7. Parkes, L., Fulcher, B., Yücel, M., Fornito, A. (2018). An evaluation of the efficacy, reliability, and sensitivity of motion correction strategies for resting-state functional MRI. NeuroImage 171, 415-436. https://doi.org/10.1016/j.neuroimage.2017.12.073
8. Poldrack, R. A., Congdon, E., Triplett, W., et al. (2016). A phenome-wide examination of neural and cognitive function. Scientific Data 3, 160110. The `ds000030` dataset. https://doi.org/10.1038/sdata.2016.110
9. Razi, A., Kahan, J., Rees, G., Friston, K. J. (2015). Construct validation of a DCM for resting state fMRI. NeuroImage 106, 1-14. https://doi.org/10.1016/j.neuroimage.2014.11.027
10. Van Dijk, K. R. A., Hedden, T., Venkataraman, A., et al. (2010). Intrinsic functional connectivity as a tool for human connectomics. Journal of Neurophysiology 103, 297-321. https://doi.org/10.1152/jn.00783.2009
11. Xia, M., Wang, J., He, Y. (2013). BrainNet Viewer: a network visualization tool for human brain connectomics. PLoS ONE 8, e68910. https://doi.org/10.1371/journal.pone.0068910
12. Zeidman, P., Jafarian, A., Seghier, M. L., et al. (2019). A guide to group effective connectivity analysis, part 2: second level analysis with PEB. NeuroImage 200, 12-25. https://doi.org/10.1016/j.neuroimage.2019.06.032
