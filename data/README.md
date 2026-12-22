# Data

## Raw data: the published supplementary files, unmodified

| File | Source | Licence | SHA-256 |
|---|---|---|---|
| `raw/proteome/1-s2.0-S0969996121001728-mmc2.xlsx` | Appendix A (Dataset) of Miljanovic et al. 2021, *Neurobiol Dis* 157:105423, [doi:10.1016/j.nbd.2021.105423](https://doi.org/10.1016/j.nbd.2021.105423). Downloaded 21 Oct 2026 | CC BY-NC-ND 4.0 | `e25086e9a1998abab1911f6413cc12f277840f9d94961a29674f879b6cfeca20` |
| `raw/metabolome/epi16976-sup-0002-appendixs1.xlsx` | Appendix S1 of Miljanovic et al. 2021, *Epilepsia* 62:2000–2014, [doi:10.1111/epi.16976](https://doi.org/10.1111/epi.16976). Downloaded 21 Oct 2026 | CC BY-NC-ND 4.0 | `66b3f3c4d9f0b630c7ba01b5d14bd8798e59ca1051a4fe63dd2258444f519960` |

The files are redistributed exactly as published, with attribution, for non-commercial use, as the licence allows. Any filtering, transformation or normalisation happens in code. No modified copies of the data are stored in this repository.

### Proteome

Sheet `Raw data sheet` covers left hippocampus from male mice, 5 Dravet and 5 wild-type per age, at 2 and 4 weeks. The method is label-free DIA LC-MS/MS (Q Exactive HF) quantified in Spectronaut 11 at Helmholtz Munich.

- There are 4,015 protein groups, identified by gene symbol (all unique).
- For each age the sheet gives the published fold change and p-value (Excel `T.TEST` type 3, i.e. Welch's t-test on log2 abundances) and the abundance per animal.
- The matrix has no missing values.
- Gene symbols are as they were in 2019. 200 of them have since been renamed by MGI (Sept2 is now Septin2, March5 is Marchf5) and one is malformed (`C2cd4cC2CD4 family`). The analysis joins on UniProt accession and labels proteins with current symbols.

### Metabolome

Sheets `Hippocampus` and `Plasma` each hold 41 animals (Genotype × Diet: Dravet CD 10, Dravet KD 11, WT CD 10, WT KD 10, with sex recorded) and 124 metabolite columns. Untargeted GC-MS and LC-MS by metaSysX. Values were normalised by the provider: hippocampus to sample weight and then to the sample median, plasma to the sample median.

- Empty cells are missing values.
- Some metabolite names contain typos ("Nicotimide", "Noradreline").
- Serotonin appears twice, once as a GC peak and once as an LC peak.
- In the plasma sheet, missing values for cholic, deoxycholic and allocholic acid are entered as 0 (27 cells). The provider's original files have these cells empty, so 0 should be treated as missing.

## Annotation

From the original Spectronaut report, with the authors' permission:

- `annotation/proteome_protein_annotation.csv`: for all 4,015 proteins, the published gene symbol, UniProt accession, number of unique peptides used for quantification and protein description. The published file has no accessions or peptide counts, and the analysis uses both: accessions for pathway mapping, and peptide counts for the at-least-2-peptides filter. The columns `entrez_id`, `symbol_current` and `is_contaminant` are added by `tools/build_annotation.R` (see below).
- `annotation/proteome_samples.csv`: links each anonymised supplement label (`WT-1`…`Dra-5`, separately for each age) to the animal ID, genotype, age and Spectronaut run file.

Compiled by hand from the supplement, the provider's original files (peak IDs and platform) and ChEBI:

- `annotation/metabolite_annotation.csv`: one row per metabolite column of Appendix S1, matched by column position. It records the name as it appears in each sheet, a corrected name, the provider's peak ID, platform (GC-MS or LC-MS), ChEBI ID, and whether the column is analysed. The two serotonin peaks are kept as separate features. One GC-MS peak is reported under three names (putrescine, agmatine and 2,4-diaminobutyric acid) with identical values; it is analysed once, under a combined name. The report code checks that the sheet headers match this table before using it.

Built by `tools/build_annotation.R` from Bioconductor annotation packages (versions in `annotation/reactome_version.txt`):

- the `entrez_id`, `symbol_current` and `is_contaminant` columns of the protein annotation (UniProt to Entrez and current MGI symbol via org.Mm.eg.db; keratins flagged as contaminants);
- `annotation/reactome_mmu_sets.csv`: mouse Reactome pathways and their member proteins (UniProt accessions), from reactome.db. Reactome data are released under CC0 ([reactome.org/license](https://reactome.org/license)); please cite Reactome if you reuse them.

The script does not need to be run to reproduce the report. It needs the packages `reactome.db` and `org.Mm.eg.db`, which are large and are not in the renv lockfile.

I checked that every abundance, fold change and p-value in the published proteome file is identical to the original Spectronaut report, using this sample mapping. Likewise, every metabolite value in Appendix S1 matches the provider's normalised data, apart from the zeros noted above.
