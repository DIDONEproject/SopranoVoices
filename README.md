# SopranoVoices

Repository reproducing the case studies from the paper:

> Llorens, A., García-Portugués, E., Vaquero, C., and Torrente, Á. (2026). Soprano voices in opera seria: A corpus-based inquiry into eighteenth-century vocal types. *arXiv:2608.05257*. [doi:10.48550/arXiv.2608.05257](https://doi.org/10.48550/arXiv.2608.05257).

## Data

The data source is `extraction_2027_01_01_full_aria_unfolded_soprano.csv` (version 4.0 of the Zenodo deposit): the 1,898 soprano arias of the five dramas and of the three texts imported into their productions, with 34 metadata columns (`AriaId`, `AriaName`, `AriaOpera`, `Character`, `Gender`, `Composer`, `Year`, `Singer`, `Sex`, and further contextual descriptors) and the 469 principal-soprano features (`PartSop_*`): the 464 extracted with `musif` 1.5.0 and the five end-of-A vocal-demand features (`PartSop_*_EndA`) computed with `musif`'s functions on the last vocal period of the A section. The dataset is deposited on Zenodo under [10.5281/zenodo.25868183](https://doi.org/10.5281/zenodo.25868183) (CC BY 4.0) and is cited as:

> Llorens, A., García-Portugués, E., Vaquero, C., and Torrente, Á. (2027). *Soprano voices in opera seria: dataset of musical features and metadata for 1,898 arias* (Version 4.0) [Data set]. Zenodo. <https://doi.org/10.5281/zenodo.25868183>

`case_studies.qmd` downloads the data from Zenodo the first time it is rendered, verifies its MD5 checksum, and reuses the local copy on every later run, so no manual download is needed.

Both case studies are computed in a single render of `case_studies.qmd`: (1) the character's gender, on all arias and, as a check, on the arias whose singer's sex matches it; (2) the singer's sex, on the arias with a known singer, overall and within the masculine and the feminine roles.

## Reproducing the case studies

From the repository root:

```sh
./case_studies.sh
```

Alternatively (e.g. on Windows, where the shell script is not available), execute the following block in R from the repository root:

```r
quarto::quarto_render(input = "case_studies.qmd")
```

Either route renders `case_studies.qmd` once and writes:

| Output | Contents |
| --- | --- |
| `case_studies.pdf` | Full report |
| `preprocessed_datasets/` | Baked train / test / combined designs |
| `results/dataset_summary/` | Corpus-description tables of the paper |
| `results/case_studies/` | Test-set metrics and model comparisons |
| `results/grouped_cv/` | AUC under random and grouped cross-validation of both case studies, with the permutation p-values (Bonferroni-corrected in Case study 2) |
| `results/final_model/` | Ridge fit on all data (coefficient CIs, also adjusted for rank, affect, and decade; in-sample metrics for reference only) |
| `results/y_hats/` | Per-model test-set predictions |
| `plots/` | Coefficient plot and the vocal-ranges figure |
| `paper_numbers.tex`, `paper_numbers.csv` | Every number quoted in the paper, as one `\sv<Name>` LaTeX macro each and in long format |

`case_studies.sh` is the reference render; keep the R block above in sync with it.

### Requirements

R (>= 4.4), [Quarto](https://quarto.org), a LaTeX engine providing `xelatex`, and the R packages `knitr`, `dplyr`, `recipes`, `rsample`, `yardstick`, `glmnet`, `ggplot2`, `caret`, `randomForest`, `tibble`, `survival`, `lme4` and `quarto`.
