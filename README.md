# Spectral DCM in schizophrenia: two analyses of ds000030

Resting-state effective connectivity in people with schizophrenia and controls, estimated with
spectral dynamic causal modelling (SPM25) and parametric empirical Bayes. Data: the public UCLA
CNP LA5c study, OpenNeuro `ds000030`.

This is exploratory work and has not been peer reviewed. **It does not show a neural difference
between the groups.** Read the status column before using any number.

| Folder | What it is | Status |
|---|---|---|
| `thalamocortical-6node/` | July 11, 2026. Six thalamic and cortical regions, 124 people (75 controls, 49 schizophrenia). | **DCM results superseded.** The region signals were extracted with a wrong setting (`adjust = 1`) that kept the head-motion and body signals instead of removing them. Neither the directed effects nor the null predictions can be relied on. |
| `cholinergic-thalamic/` | July 18, 2026. Brainstem cholinergic nuclei, thalamus and hippocampus, 117 people (73 controls, 44 schizophrenia). | That setting is fixed. Diagnosis was predicted out of sample (r = 0.226, p = 0.014), but the group effects do not survive a label-permutation test, and the groups also differ in heart rate and head motion. The group results predate the 60% variance-explained gate added on July 23, 2026. |
| `corrected-pipeline/` | The four scripts as corrected by July 23, 2026, and the note explaining the extraction error. | Use these for any re-run. |

The documents inside the first two folders are kept as they were written, so some of their
statements are overtaken by the table above.

# The study, figure by figure

LDTg and PPT are two brainstem nuclei that release acetylcholine. MD, LGN and MGN are parts of the thalamus, and HPC is the hippocampus. SCHZ means schizophrenia. DCM, dynamic causal modelling, estimates which region drives which.

## Part 1. Can these brain regions be measured at all?

### 1. How cleanly each region can be measured

<img src="figures/01.png" width="760" alt="How cleanly each region can be measured">

Real resting brain signal is slow, below about 0.1 Hz. Heartbeat and fluid movement are not. Each bar is the share of a region's signal that is slow, in 20 people. Cortex and most thalamic regions pass the 0.65 mark. The pons, in the brainstem, scores 0.40 and fails, so its signal is mostly pulsation from nearby arteries and fluid.

### 2. The first screen, with four regions

<img src="figures/02.png" width="760" alt="The first screen, with four regions">

The same check in 17 controls on the raw signal. Thalamus, visual cortex and DLPFC score 0.84 to 0.91. The pons scores 0.45 and stands alone. This is why the first analysis moved from the brainstem to thalamus and cortex.

### 3. Why explained variance is the wrong check

<img src="figures/03.png" width="760" alt="Why explained variance is the wrong check">

Grey bars show how much of a region's signal one shared time course explains. Green bars show the slow share. Fluid (CSF) has more explained variance than clean cortex (0.52 against 0.29), so that measure cannot tell brain signal from pulsation. The slow share can.

## Part 2. Six thalamic and cortical regions

### 4. One person's model fit

<img src="figures/04.png" width="760" alt="One person's model fit">

Spectral DCM describes the signal as frequencies and asks which directed connections would produce them. The top plots compare the measured and predicted spectra for one person. The bars are the estimated parameters. A good fit shows that the model can describe the signal. It does not show that the signal is neural.

### 5. Connections that seemed to differ in schizophrenia

<img src="figures/05.png" width="760" alt="Connections that seemed to differ in schizophrenia">

Green connections were estimated as stronger and red as weaker in schizophrenia, in the same 124 people the model was fitted to. **Superseded:** the region signals were extracted with a setting that kept head-motion and body signals in, so these differences cannot be relied on.

### 6. The same connection changes sign

<img src="figures/06.png" width="760" alt="The same connection changes sign">

Thalamus to anterior cingulate is -0.193 with four regions and +0.236 with six. An effect that reverses when regions are added is not a stable finding, even before the extraction error is considered.

### 7. Can it predict who has a diagnosis?

<img src="figures/07.png" width="760" alt="Can it predict who has a diagnosis?">

Each person is predicted from a model fitted on everyone else. None of the three models predicts diagnosis (r = 0.03, 0.10 and -0.09). **Superseded:** these null results came from the same faulty extraction, so they are not evidence that no effect exists.

## Part 3. Brainstem, thalamus and hippocampus

### 8. Signal quality in the second analysis

<img src="figures/08.png" width="760" alt="Signal quality in the second analysis">

One dot per person and region, 124 people, after the extraction error was fixed. LDTg and PPT, the two brainstem nuclei, sit at 0.22 and 0.25, at or below fluid (0.27). LGN and MGN are spheres of the same 3 mm size and score 0.33, so small size alone does not explain the low brainstem values. The axis labels were shifted in the original drawing and are corrected here.

### 9. The same signals, frequency by frequency

<img src="figures/09.png" width="760" alt="The same signals, frequency by frequency">

MD thalamus and hippocampus carry most of their power at slow frequencies, on the left. The brainstem regions carry more at fast frequencies, on the right. With one image every 2 seconds, a heartbeat near 1 Hz is too fast to follow and shows up falsely at about 0.2 Hz, where the brainstem lines rise.

### 10. Does removing the heartbeat rescue the brainstem?

<img src="figures/10.png" width="760" alt="Does removing the heartbeat rescue the brainstem?">

RETROICOR models heartbeat and breathing and removes them. In 96 people the brainstem values rise from 0.22 to 0.26 and from 0.25 to 0.27. That fits a pulsation problem, but they remain close to fluid and well below tissue.

### 11. Average connections across everyone

<img src="figures/11.png" width="760" alt="Average connections across everyone">

Read from column to row: how strongly each region drives another, both groups together. Blue lowers activity, red raises it, and a black outline marks a posterior probability above 0.95. Cells on the diagonal are each region's control of itself, on a different scale. The starred regions, LDTg and PPT, failed the signal check, so their connections may not be neural.

### 12. Into and out of the brainstem

<img src="figures/12.png" width="760" alt="Into and out of the brainstem">

The same averages drawn as a network. Input to the brainstem from thalamus and hippocampus is estimated as inhibitory (blue). Output is weaker and mostly excitatory (red). This is the average of both groups, not a difference between them.

### 13. The network in space

<img src="figures/13.png" width="760" alt="The network in space">

All credible connections, seen from the side: brainstem at the bottom, thalamus above, hippocampus in green.

### 14. The network inside a brain

<img src="figures/14.png" width="760" alt="The network inside a brain">

The same regions inside a transparent brain, to show how deep and close together they are. That is part of why they are hard to measure.

### 15. Predicting diagnosis out of sample

<img src="figures/15.png" width="760" alt="Predicting diagnosis out of sample">

Each dot is one person, predicted from a model fitted on everyone else. This chart shows r = 0.211, p = 0.022. The value after complete head-motion data were added is r = 0.226, p = 0.014. The two groups overlap heavily, and the group effects do not survive when the diagnosis labels are shuffled.

### 16. Diagnosis against head motion

<img src="figures/16.png" width="760" alt="Diagnosis against head motion">

For each connection, blue is the effect of schizophrenia and orange the effect of head motion, in the same units. On the connections where head motion matters, its effect is mostly larger, and on some it points the other way.

### 17. People with schizophrenia moved more

<img src="figures/17.png" width="760" alt="People with schizophrenia moved more">

Median movement between images is 0.268 mm against 0.158 mm. This chart covers the 82 people with values in the older motion file. The final analysis took motion from fMRIPrep, which covers everyone.

### 18. And their hearts beat faster

<img src="figures/18.png" width="760" alt="And their hearts beat faster">

74.0 against 63.4 beats per minute, in 23 and 50 people (d = 0.97, p = 0.001). Because images come every 2 seconds, the two rates show up at different false frequencies: 0.061 Hz for controls, inside the range the model reads, and 0.210 Hz for schizophrenia, outside it. A group difference can therefore come from heartbeat alone.

# Using this repository

## What was left out

- Region masks and coordinates from the Brainstem Navigator atlas (Bianciardi and colleagues).
  Its licence does not allow redistribution. Get the atlas from its authors, then fill in
  `cholinergic-thalamic/code/node_sets_cholthal.example.m` and save it as `node_sets_cholthal.m`.
  `thalamocortical-6node/1st_ex/build_nodes.m` rebuilds the pontine mask from the atlas.
- The Neuromorphometrics coordinate table (non-commercial licence).
  `brain_coordinates/build_atlas_registry.py` makes it from the copy that ships with SPM.
- The interactive MATLAB figures, because the atlas coordinates are stored inside them.
- The imaging data. Download it from OpenNeuro.

## Running it

You need MATLAB (R2026a was used), SPM25 (25.01.02), and the fMRIPrep derivatives of `ds000030`.
Paths are written as `/path/to/...`: change them at the top of each script. Then follow
`thalamocortical-6node/METHODS.md` or `cholinergic-thalamic/docs/PROTOCOL_cholthal.md`.

## Licence

**Free to use, but credit Meshaal Alenezi.**

- **Code: [MIT](LICENSE).** Every copy or substantial part must keep the copyright notice with my name.
- **Documents and figures: [CC BY 4.0](LICENSE-CC-BY-4.0.txt).** You must credit me, link to the licence and say what you changed.
- **In a paper, thesis, talk or product, please cite it as:** Meshaal Alenezi (2026). https://github.com/mfala22ss/spdcm-schizophrenia. GitHub's "Cite this repository" button gives other formats, from [CITATION.cff](CITATION.cff).

SPM (GNU GPL), the atlases and `ds000030` (CC0)
keep their own terms. Please cite the dataset: https://www.nature.com/articles/sdata2016110

# References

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
