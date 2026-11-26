# Slow oscillations gate interictal spikes across the human thalamocortical–epileptogenic network — analysis code

MATLAB code for the analyses in the manuscript: detection of slow oscillations (SOs) in scalp EEG and stereo-EEG (SEEG), detection of interictal epileptiform spikes (IIS) in the seizure onset zone (SOZ), SO–IIS coupling across the prefrontal cortex (PFC), thalamus and SOZ, SO morphology, and pre-onset phase–amplitude coupling (PAC) of SOs with and without IIS.

The recordings are not included. De-identified data are available from the corresponding author on reasonable request (see the Data Availability statement).

## Requirements

* MATLAB R2021a or later
* Signal Processing Toolbox; Statistics and Machine Learning Toolbox
* Parallel Computing Toolbox (optional, S08)

Electrode localisation (CT–MRI co-registration and tissue classification in Brainstorm, thalamic nucleus assignment with Lead-DBS and the Morel atlas, SOZ categories with AAL3; Methods 2.1) was carried out in those toolboxes and is not part of this code. Its results enter the pipeline as the electrode montage (`config_local.m`) and the SOZ category table.

## Setup

1. Copy `config_local_TEMPLATE.m` to `config_local.m` and fill in the recording list, the retained recordings and the electrode montage of each participant. `config_local.m` is excluded from version control.
2. Place the input files:
   * `data/raw/Data_Sub<subject>_<session>.edf`: recordings
   * `data/preprocessed/Data_Sub<subject>_<session>_hypnogram.mat`: sleep scoring (format below)
   * `data/SOZ_contact_categories.xlsx`: one row per SOZ contact with columns `Subject`, `ChannelName`, `SOZCategory` (`MesialTemporal`, `TemporalNeocortical`, `Extratemporal`)
3. Run the scripts in order from the repository root. Each script reads its settings from `config_study.m`.

### Hypnogram file

One MAT file per recording (manual AASM scoring, 30-s epochs) with:

* `hypnogram_table`: table with `Stage_Num` (0 W, 1 N1, 2 N2, 3 N3, 4 REM), `Stage_Label` and `Time_sec`
* `analysis_epoch_labels`: 1 = wake period, 3 = nocturnal sleep period
* `artifactual_epoch_mask`, `seizure_epoch_mask`: logical per epoch; seizure epochs span 5 min before to 30 min after each seizure
* `epoch_sec`, `total_epochs`

## Pipeline

| Script | Step | Manuscript |
|---|---|---|
| `S01_Preprocessing.m` | EDF reading, SEEG Laplacian/bipolar re-reference, resampling to 256 Hz | Methods 2.1 |
| `S02_SO_Detection.m` | SO detection: scalp EEG (common average) and SEEG (gamma-based polarity); regional scalp SO density and amplitude | Methods 2.2–2.3; Fig. 1D; Supp. Fig. S1 |
| `S03_IIS_Detection.m` | Rule-based IIS detection on SOZ contacts | Methods 2.4 |
| `S04_Build_Event_Tables.m` | Event tables per recording (SOs of the three origins, IIS, stage intervals); recording coverage; sleep outcomes | Supp. Tables S1–S2 |
| `S05_SO_IIS_Coupling.m` | Gamma validation, peri-event histograms, SO phase of IIS, mixed-effects models, SO morphology vs IIS rate; SO counts and gamma-validation yield | Methods 2.3, 2.5, 2.6, 2.8; Figs 3, 5; Supp. Figs S2, S3, S8–S10; Supp. Table S3 |
| `S06_Structure_Level_Coupling.m` | Coupling per thalamic nucleus and SOZ category | Fig. 4; Supp. Fig. S7; Supp. Tables S5–S6 |
| `S07_Patient_Level_and_Morphology_Statistics.m` | Hierarchical bootstrap, patient-level sign-flip tests, leave-one-patient-out; morphology statistics | Supp. Fig. S4; Supp. Table S4; Fig. 5 statistics |
| `S08_PreOnset_PAC.m` | Pre-onset PAC, permissive vs non-permissive SOs, origin level; robustness analyses | Methods 2.7; Fig. 6; Supp. Figs S11–S12 |
| `S09_Structure_Level_PAC.m` | PAC per thalamic nucleus and SOZ category; 30% recording-day criterion, its sensitivity and permutation null | Fig. 7; Supp. Fig. S13 |
| `S10_IIS_Triggered_SO_Average.m` | IIS-triggered SO average | Supp. Figs S5–S6 |

Shared functions are in `functions/`: `so_gamma_valid` (gamma criterion), `load_soz_category_map` and `soz_subject_key`.

Results are written to `results/` (one folder per step; analyses under `results/06_analyses/`). Several steps save checkpoints and skip work that is already done; delete the corresponding results folder to recompute.
