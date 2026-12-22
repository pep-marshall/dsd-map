# File locations, defined once and relative to the project root (found by `here`).

project_paths <- function() {
  list(
    proteome_raw          = here::here("data", "raw", "proteome", "1-s2.0-S0969996121001728-mmc2.xlsx"),
    metabolome_raw        = here::here("data", "raw", "metabolome", "epi16976-sup-0002-appendixs1.xlsx"),
    protein_annotation    = here::here("data", "annotation", "proteome_protein_annotation.csv"),
    proteome_samples      = here::here("data", "annotation", "proteome_samples.csv"),
    metabolite_annotation = here::here("data", "annotation", "metabolite_annotation.csv"),
    reactome_sets         = here::here("data", "annotation", "reactome_mmu_sets.csv"),
    reactome_version      = here::here("data", "annotation", "reactome_version.txt"),
    reactomegsa_cache     = here::here("cache", "reactomegsa"),
    output                = here::here("output")
  )
}
