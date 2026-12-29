# 3. Data

The study uses four public datasets. They are not copied here. Please download them from the original sources and follow their terms.

| Cohort in the article | Dataset | Participants | Source |
|---|---|---|---|
| China | A multi-paradigm EEG dataset for studying upper limb rehabilitation exercises | 28 released (25 in the cleaned epochs that we received) | Article: https://doi.org/10.1038/s41597-025-06147-6 <br> Raw: https://doi.org/10.6084/m9.figshare.28831730.v2 <br> Preprocessed: https://doi.org/10.6084/m9.figshare.28837016.v2 |
| Austria | BCI Competition IV, dataset 2a | 9 | https://www.bbci.de/competition/iv/download/ |
| Germany IVa | BCI Competition III, dataset IVa | 5 | https://www.bbci.de/competition/iii/download/ |
| Netherlands | Psychological and Cognitive Factors in Motor Imagery Brain Computer Interfaces | 55 | https://doi.org/10.34894/Z7ZVOD |

## Folder structure

```
TSGCEWD_DATA/
  Chinese_Data/        S201_MI_left_right_clean.mat, ...   (left/right-hand motor-imagery epochs, 512 Hz)
  IV2a_Data/
    EEG_BCI_IV_2a/     A01T.gdf, A01E.gdf, ...
    true_labels/       A01E.mat, ...
  IVa_Data/            data_set_IVa_aa.mat, ... (aa, al, av, aw, ay)
  Netherlands_Data/    sub-1/ses-0/eeg/..., sub-2/...
  biosig-3.9.8-Windows-64bit/
```

Experiment 19 reads the raw Chinese recordings (EEGLAB `.set` and `.fdt` files). Put them in a folder `raw` inside the working folder that you pass to the `X19_*` functions.

## Before you use the preprocessed Chinese data

They contain a narrow artefact at 24 Hz. See [step 6](06_resampling_artefact.md).