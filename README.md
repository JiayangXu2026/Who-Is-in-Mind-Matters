# Who Is in Mind Matters: Emotional Bonds in Early Childhood Synchronize Child–Adult Interacting Brains

This repository provides the preprocessed EEG data, behavioral data, and MATLAB analysis code for the study of interbrain synchrony during mother–child and stranger–child tangram cooperation. The study used a Remote Partner-Belief Manipulation paradigm to investigate the effects of children's believed partner identity independently of their actual partner identity.

## 1. Repository structure

```text
data/
    S001-same.mat
    S001-diff.mat
    S002-same.mat
    S002-diff.mat
    ...
    behaviordata.xlsx
code/
    main.m
    pn_eegPLV_hyper.m
    surrogate_hyper.m
    calculate_IBD.m
    calculate_IBS.m
    find_components.m
    README.md
README.md
```

## 2. Data description

The `data/` directory contains 66 MATLAB data files for 33 child–mother–stranger triads included in the EEG analyses. Each participant has two corresponding files:

- `<participant_id>-same.mat`: EEG data recorded during side-by-side cooperation with the mother or a stranger.
- `<participant_id>-diff.mat`: EEG data recorded during remote cooperation, in which actual partner identity and the child's believed partner identity were manipulated independently.

The two files belonging to the same participant share the same filename prefix. The prefix identifies a matched participant record; it should be pseudonymized before public release.

### 2.1. Experimental condition codes

For the side-by-side task, the first digit indicates the actual partner (1 = mother; 2 = stranger), and the second digit indicates the actor role (1 = child; 2 = adult).

For the remote task, the first digit indicates the actual partner, the second digit indicates the believed partner (1 = mother; 2 = stranger), and the third digit indicates the actor role (1 = child; 2 = adult).

| Dataset | Code | Actual partner | Believed partner | Actor | MATLAB variable |
|---|---|---|---|---|---|
| Side-by-side | **11** | Mother | Not manipulated | Child | `EEGdata_same11` |
| Side-by-side | 12 | Mother | Not manipulated | Adult | `EEGdata_same12` |
| Side-by-side | **21** | Stranger | Not manipulated | Child | `EEGdata_same21` |
| Side-by-side | 22 | Stranger | Not manipulated | Adult | `EEGdata_same22` |
| Remote | **111** | Mother | Mother | Child | `EEGdata_diff111` |
| Remote | 112 | Mother | Mother | Adult | `EEGdata_diff112` |
| Remote | **121** | Mother | Stranger | Child | `EEGdata_diff121` |
| Remote | 122 | Mother | Stranger | Adult | `EEGdata_diff122` |
| Remote | **211** | Stranger | Mother | Child | `EEGdata_diff211` |
| Remote | 212 | Stranger | Mother | Adult | `EEGdata_diff212` |
| Remote | **221** | Stranger | Stranger | Child | `EEGdata_diff221` |
| Remote | 222 | Stranger | Stranger | Adult | `EEGdata_diff222` |

The six conditions in bold are used in the main analysis, corresponding to the child-actor/adult-observer role context investigated in the manuscript. Data recorded during the adult-actor role are also included in the MAT files but are not used by `main.m`.

### 2.2. EEG data format

Each `EEGdata_...` variable is a 4 × 1 cell array containing preprocessed, frequency-band-specific EEG epochs. The main analysis uses the following two cells:

| Cell index | Frequency band |
|---|---|
| `{2,1}` | Theta (3–6 Hz) |
| `{3,1}` | Alpha (6–9 Hz) |

The EEG arrays have the following dimension order:

```matlab
EEGdata_diff111{2,1}  % channels × samples × retained trials
```

- **Channels:** 60 stacked EEG channels, comprising 30 child channels followed by 30 adult channels.
- **Samples:** 1,000 samples per epoch, corresponding to 1 s at a sampling rate of 1,000 Hz. The epoch is centered on puzzle-piece movement, as described in the manuscript.
- **Trials:** the number of retained epochs varies across participants and experimental conditions.

The main analysis excludes T7, T8, TP9 and TP10 from each partner's EEG, retaining 26 channels per partner (52 stacked channels in total). The retained electrode order is:

`Fp1, Fp2, Fz, F3, F4, F7, F8, FC1, FC2, FC5, FC6, Cz, C3, C4, CP1, CP2, CP5, CP6, Pz, P3, P4, P7, P8, Oz, O1, O2`.

The files also contain auxiliary trial metadata (`num_trial` in the side-by-side files and `num_trial_remove` in both sets of files). These variables are not used directly by the main PLV analysis.

### 2.3. Behavioral data (`behaviordata.xlsx`)

The workbook contains 6,132 puzzle-piece movement records from the 36 participants included in the behavioral analyses. Each row of the `all data` worksheet corresponds to the movement of an individual puzzle piece during the side-by-side or remote cooperation task. The `Note` worksheet provides variable descriptions and the experimental condition coding scheme. The behavioral sample is larger than the EEG sample (33 participants) because three triads were excluded from the EEG analyses due to poor EEG quality.

| Variable | Description |
|---|---|
| `subnum_full` | Pseudonymized participant identifier (e.g., S001, S002), used to match behavioral records to EEG files. |
| `subnum` | Sequential pseudonymized participant number (e.g., 1, 2, 3). |
| `Type` | Experimental condition for the current puzzle-piece movement, using the 12 condition codes defined in Section 2.1. |
| `Duration` | Time elapsed from the initiation to the successful placement of the current puzzle piece. |
| `reaction_time_new` | Reaction time (s): the time interval from placement of the previous puzzle piece to the onset of movement of the current piece. The first piece in each puzzle is labeled `start` because there is no preceding movement. This variable is described as `reaction_time` in the `Note` worksheet. |
| `trial_num` | Sequential number of the puzzle trial. Most participants completed 24 trials; some completed additional trials because of EEG recording issues. |
| `RT_analysis` | Reaction-time analysis eligibility flag (1 = eligible, 0 = excluded). The first movement of each puzzle and consecutive movements by the same participant are excluded from the RT analysis. |

For the behavioral analyses in the manuscript, select the child-actor remote conditions (111, 121, 211 and 221). For RT, retain records with `RT_analysis = 1`, a numeric `reaction_time_new` value, and a reaction time between 0.5 and 5 s (inclusive). Calculate the median RT across valid puzzle-piece movements for each participant and condition. Moving duration is summarized by the participant's condition-level median `Duration`. The RT-specific exclusion flag and time-range criterion apply to RT, not automatically to moving duration. These participant-level measures provide the inputs for the 2 × 2 repeated-measures analyses of actual and believed partner identity.

The behavioral and EEG records are linked through pseudonymized participant identifiers (`subnum_full` and the EEG filename prefix). The same pseudonymous identifiers are used consistently across both datasets. The mapping between original and pseudonymous identifiers is maintained separately and is not included in this repository.

## 3. Analysis code

The `code/` directory contains one main MATLAB function and five supporting functions.

| File | Description |
|---|---|
| `main.m` | Reads paired MAT files, selects child-actor epochs, calculates observed and surrogate PLV, identifies retained connections, calculates IBD and IBS, and performs spatial cluster permutation analysis when electrode adjacency is provided. |
| `pn_eegPLV_hyper.m` | Calculates phase-locking value (PLV) using instantaneous phases obtained by the Hilbert transform and averages the within-epoch PLV across trials. |
| `surrogate_hyper.m` | Generates surrogate PLV by shuffling adult trials within each participant and experimental condition, then averaging over permutations. |
| `calculate_IBD.m` | Calculates interbrain density (IBD) as the proportion of retained interbrain connections relative to all possible connections. |
| `calculate_IBS.m` | Calculates interbrain strength (IBS) as the mean PLV of the N strongest retained connections, using a common N for each comparison set. |
| `find_components.m` | Identifies spatially connected clusters of interbrain connections using scalp-electrode adjacency. |

### 3.1. Software requirements

- MATLAB (the original study used R2019b).
- Signal Processing Toolbox, for Hilbert transformation.
- Statistics and Machine Learning Toolbox, for paired t-tests and permutation thresholds.

### 3.2. Running the analysis

Clone or download this repository. If Git LFS is used to store the MAT files, ensure that the actual LFS objects, rather than only the Git LFS pointer files, have been downloaded (see `git lfs pull`).

Open MATLAB, set the current folder to the repository root, and run:

```matlab
addpath('code');
results = main('data');
```

The function automatically matches the paired `-same.mat` and `-diff.mat` files and uses 1,000 permutations by default. Both the observed and surrogate PLV calculations in the current code use samples 1:1000.

For a quick code check only, the number of permutations can be reduced:

```matlab
results = main('data','files',10);
```

For the complete theta-band spatial cluster analysis, place the original electrode coordinates or adjacency matrix in `data/channel_xy.mat`. The file must contain either `channel_xy` (26 × 2 electrode coordinates in the order specified above) or `adjacency` (26 × 26 logical, symmetric adjacency matrix with a zero diagonal). This additional file is not present in the current data directory; without it, `main.m` skips the spatial cluster analysis. The original adjacency should be used to reproduce the spatial clusters exactly.

### 3.3. Main analysis procedure

1. Compute observed interbrain PLV for the theta and alpha bands in each of the six child-actor conditions.
2. Generate surrogate PLV by randomly re-pairing child and adult epochs within a participant and condition. Average over 1,000 permutations, followed by pooling the surrogate baseline across conditions with the same actual partner.
3. Select interbrain connections with observed PLV significantly greater than the surrogate baseline using a one-tailed paired t-test across participants (p < 0.05).
4. Compute IBD and participant-level IBS separately for the side-by-side comparison and the four remote conditions.
5. Test the theta-band spatial components associated with believed-mother and actual-mother patterns using condition-label permutation and the null distribution of maximum cluster size, when the electrode adjacency is available.

## 4. Output

Running `main.m` generates `data/analysis_results.mat`, containing the MATLAB structure `results`.

| Field | Description |
|---|---|
| `participant_id` | Participant filename prefixes in analysis order |
| `condition`, `condition_code` | Six analysis conditions, in order: 11, 21, 111, 121, 211, 221 |
| `frequency` | Theta, alpha |
| `channel` | Retained electrode labels |
| `PLV` | Observed participant-level PLV: participant × 6 conditions × 2 bands cell array |
| `PLV_stemp` | Mean trial-shuffled surrogate PLV for individual conditions |
| `PLV_s` | Pooled surrogate PLV baseline for significance testing |
| `h_value`, `p_value`, `t_value` | Edge-wise significance masks, p-values and t-statistics |
| `plvmatrix`, `plvmatrix_per` | Group-mean and participant-level retained PLV matrices |
| `IBD` | Interbrain density: 6 conditions × 2 bands |
| `IBS` | Individual interbrain strength: participants × 6 conditions × 2 bands |
| `minpixel` | Common number of retained strongest connections (N) |
| `cluster` | Observed spatial components, permutation null distributions, cluster-level p-values and component-level IBS, when available |

The rows and columns of each 26 × 26 interbrain PLV matrix correspond to child and adult electrodes, respectively. Participants can be matched across the analysis results and other data using their participant identifiers.

## 5. Scope and reproducibility notes

The included MAT files contain the EEG analysis inputs, not the continuous raw EEG recordings. The behavioral workbook provides the puzzle-piece-level behavioral records. The current repository does not contain the attachment-score table, the original Jamovi statistical analysis project, or the electrode adjacency/coordinates required for spatial cluster inference. These are additional materials needed to reproduce all the reported results in the manuscript.

The current MATLAB code is a cleaned, standalone adaptation of the original scripts. The reimplemented surrogate and condition-permutation procedures, the spatial adjacency rule and comparison-specific IBS edge counts should be checked against the archived original analysis before exact numerical replication is claimed. The current code uses an explicit seed (`rng(1)`) for reproducibility of new permutations; it is not asserted to be the historical seed used for the manuscript. Behavioral, Bayesian, repeated-measures ANOVA and correlation analyses were conducted in Jamovi 2.3.21 and require the corresponding analysis inputs and settings.

## 6. Data use and citation

The dataset contains preprocessed EEG data from human research participants, including children. Data sharing and reuse must conform to the participant consent, the study's institutional ethics approval and any applicable access restrictions. All participant identifiers in the shared dataset have been pseudonymized. The mapping between original and pseudonymous identifiers is excluded from this repository. Data sharing and reuse must comply with participant consent, institutional ethics approval, and applicable data protection requirements.

When using these materials, please cite the accompanying article: *Who Is in Mind Matters: Emotional Bonds in Early Childhood Synchronize Child–Adult Interacting Brains*. Add the final bibliographic citation and DOI to this README when available.

