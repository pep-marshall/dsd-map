# Proteomics and metabolomics of the Scn1a-A1783V Dravet syndrome mouse model: Dravet Syndrome Disease Map

This repository holds my re-analysis of two published datasets from the Scn1a-A1783V knock-in mouse model of Dravet syndrome:

- the hippocampal proteome at 2 weeks (before seizure onset) and 4 weeks (after onset), with 5 Dravet and 5 wild-type mice per age ([Miljanovic et al. 2021, *Neurobiology of Disease*](https://doi.org/10.1016/j.nbd.2021.105423));
- the hippocampal and plasma metabolome of adult mice on a control or ketogenic diet ([Miljanovic et al. 2021, *Epilepsia*](https://doi.org/10.1111/epi.16976); correction [2025](https://doi.org/10.1111/epi.70037)).

The work began in 2022 as part of the Dravet Syndrome Disease Map (DSDMap) project. It has been carried out with the original authors, and a joint re-analysis is planned for publication.

## The report

The full analysis is a Quarto report, `index.qmd`, rendered to `docs/index.html`. It will be published with GitHub Pages once the repository is public. Until then, clone or download the repository and open `docs/index.html` in a browser.

In short: age dominates the proteome, and there is no detectable Dravet effect at 2 weeks. At 4 weeks, 273 proteins differ at 5% FDR, and 203 Reactome pathways pass a permutation-calibrated test, led by lower glutamatergic synaptic transmission in Dravet mice. The report also shows that a widely used gene-set method finds about as many "significant" pathways for shuffled genotype labels as for the real ones at this sample size. The metabolome analysis reproduces the published hippocampal genotype effect (68 metabolites at 5% FDR) and finds no genotype × diet interaction.

## Running the analysis

You need R (developed with R 4.3 and 4.6) and Quarto, which comes with RStudio.

1. Clone the repository and open it as an RStudio project.
2. Install the package versions recorded in `renv.lock`:

   ```r
   install.packages("renv")
   renv::restore()
   ```

3. Run the unit tests:

   ```r
   source("tests/testthat.R")
   ```

4. Render the report: open `index.qmd` and click Render, or run `quarto render` in the Terminal. This writes `docs/index.html` and the PathVisio files in `output/`. It takes about a minute, mostly for the pathway permutation test, which refits the limma model 504 times.

Two scripts are not part of the routine run:

- `analysis/run_reactomegsa.R` sends the prepared proteome to the ReactomeGSA server and caches the results in `cache/reactomegsa/`. The report reads the cache, so rendering works offline and does not change when Reactome updates. Re-run it only to refresh the cache.
- `tools/build_annotation.R` rebuilds the current gene symbols and the mouse Reactome pathway table in `data/annotation/`. It needs the large Bioconductor packages `reactome.db` and `org.Mm.eg.db`, which are deliberately left out of the lockfile.

## Repository layout

| Path | Contents |
|---|---|
| `index.qmd`, `_quarto.yml`, `references.bib` | The report and its settings |
| `R/` | Functions used by the report: reading and preparing the data, PCA and PERMANOVA, limma models, the pathway permutation test, data-quality checks, plots, PathVisio export |
| `tests/` | testthat unit tests for those functions, including checks that the published values are reproduced |
| `data/raw/` | The published supplementary data files, unmodified |
| `data/annotation/` | Protein, sample, metabolite and pathway annotation. See `data/README.md` |
| `analysis/` | ReactomeGSA script |
| `cache/reactomegsa/` | Cached ReactomeGSA results and the Reactome release they used |
| `tools/` | Script that builds the annotation files |
| `docs/` | The rendered report |
| `output/` | Files written when the report is rendered (not tracked) |
| `legacy/`, `results/legacy/` | My original 2023–2024 scripts and outputs, kept as a record |
| `third_party/QC_Quant/` | QC_Quant v1.3 from the Medizinisches Proteom-Center, Ruhr-University Bochum (BSD 3-Clause), unchanged |

## Data

All analysis starts from the journals' supplementary files, which are included unmodified in `data/raw/`. The annotation tables in `data/annotation/` add what the published files do not contain: UniProt accessions and unique-peptide counts for each protein, the link between the anonymised sample labels and animal IDs, corrected metabolite names with ChEBI IDs, and mouse Reactome pathways. Details, licences and file checksums are in `data/README.md`.

## History of the project

This is my first data analysis project in R. I developed it on a local machine in 2023–2024, while learning R alongside the work, and imported it to Git in October 2026. The first commit is the third-party QC code I started from, exactly as downloaded. The following commits add my scripts and outputs as they were at the end of 2024. Everything after that is the rebuild into the reproducible pipeline described above.

The legacy scripts are kept as a record and will not run from this repository as they stand: they read intermediate spreadsheets that are not included here, and their file paths are relative to my original working folder.

### Provenance of the legacy code

`third_party/QC_Quant/` is the QC_Quant repository as downloaded on 20 March 2023 (files dated 3 March 2023), with its licence. My versions of its main script are in `legacy/qc_pca/`. Compared with the original, they set file paths and parameters for these datasets, keep protein and metabolite names through the analysis, add PCA follow-up (scree, cos2 and contribution plots, biplots, 3D plots, ellipses, and t-tests, ANOVA and Tukey tests on PC scores), and export PC scores, contributions and normalised data. The QC_Quant helper scripts were used unchanged. Everything in `legacy/limma/`, `legacy/reactomegsa/` and the outlier scripts is my own code. Some of the legacy code was drafted with help from ChatGPT. The 2026 rebuild uses Claude (Anthropic) as a coding assistant, as recorded in the commit messages.

### Known issues in the legacy code

These were found when the project was reviewed in October 2026. The new pipeline was written from scratch and does not share them; the legacy files are left as they were.

- The PCA in the modified QC scripts log2-transforms data that are already on the log2 scale (`PCA_Plot(log_data = TRUE)` after `log_data = TRUE` at import). The effect on the results is negligible: 98–99 of the top 100 PC1 proteins are unchanged. It is still a bug. The new code log-transforms once and refuses to transform data that already look logged.
- QC_Quant's "median" option uses `limma::normalizeBetweenArrays(method = "scale")`. On log-scale data this scales each sample multiplicatively; it should subtract the median, which is what the new code does. The effect is small here because the data had already been normalised.
- The limma input CSVs start with a UTF-8 byte-order mark. On Windows R reads the protein column correctly. On macOS and Linux, `D$protein` is `NULL` and the protein names are silently dropped from the results.
- In `MAIN_QC_script_quant_v1_3_outliers_removed.R` and `outlier_tests/z_scores.R`, `which()` on a matrix returns cell indices, which are then used as row indices.
- `limma_proteome_4weeks_reactomegsa.R` calls functions that do not exist in ReactomeGSA and never ran. The 2023 ReactomeGSA analyses were run through the web interface.
- The limma B statistic is used in the scripts and notes as a filter alongside the p-value. It is the log-odds of differential abundance, not a fold change, and it adds little beyond the adjusted p-value.

## Next steps

- Draft the joint re-analysis for publication.
- Pathway or enrichment analysis for the metabolome.
- Update the WikiPathways data for WP5298 from the new PathVisio files.

## Related resources

- WikiPathways [WP5298](https://www.wikipathways.org/pathways/WP5298.html): Dravet syndrome, Scn1a-A1783V point mutation model (Mus musculus). This is the pathway I built for this model, with the proteome and metabolome data mapped onto it.
- WikiPathways [WP5200](https://www.wikipathways.org/pathways/WP5200.html): Dravet syndrome (Homo sapiens).

## Citation

If you use the data, please cite the original articles:

- Miljanovic N, Hauck SM, van Dijk RM, Di Liberto V, Rezaei A, Potschka H. Proteomic signature of the Dravet syndrome in the genetic Scn1a-A1783V mouse model. *Neurobiol Dis.* 2021;157:105423. doi:10.1016/j.nbd.2021.105423
- Miljanovic N, van Dijk RM, Buchecker V, Potschka H. Metabolomic signature of the Dravet syndrome: a genetic mouse model study. *Epilepsia.* 2021;62:2000–2014. doi:10.1111/epi.16976. Correction: *Epilepsia* 2025, doi:10.1111/epi.70037

QC_Quant: Medizinisches Proteom-Center, Ruhr-University Bochum.

## Licence

My code is released under the BSD 3-Clause licence (`LICENSE`). The scripts in `legacy/qc_pca/` are modified from QC_Quant and also carry its copyright notice; see `third_party/QC_Quant/LICENSE`. The data files are not covered by the code licence. They are the journals' supplementary material, published under CC BY-NC-ND 4.0, and are redistributed here unmodified with attribution. WikiPathways content is CC0.
