# Run ReactomeGSA (Camera) on the prepared proteome and cache the results.
#
# ReactomeGSA sends the data to Reactome's analysis server and maps mouse
# UniProt accessions to Reactome pathways through orthology. The report reads
# the cached tables in cache/reactomegsa/ so that rendering does not depend on
# the server being available or on Reactome's database changing.
#
# Re-run by hand only to refresh the cache:
#   source("analysis/run_reactomegsa.R")
#
# Requires the Bioconductor package ReactomeGSA and internet access.

for (f in list.files(here::here("R"), pattern = "\\.R$", full.names = TRUE)) source(f)
library(ReactomeGSA)

pp <- prepare_proteome(read_proteome())
out_dir <- project_paths()$reactomegsa_cache
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

request <- ReactomeAnalysisRequest(method = "Camera")
request <- set_parameters(request, max_missing_values = 0.5, create_reports = FALSE,
                          create_reactome_visualization = FALSE)
for (age in levels(pp$samples$age)) {
  d <- subset_age(pp, age)
  sample_data <- data.frame(genotype = as.character(d$samples$genotype), row.names = d$samples$animal_id)
  colnames(d$x) <- d$samples$animal_id
  # comparison_group_1 is the reference: "Up" means higher in Dravet than in WT
  request <- add_dataset(request, expression_values = as.data.frame(d$x), sample_data = sample_data,
                         name = sub(" weeks", "w", age), type = "proteomics_int",
                         comparison_factor = "genotype",
                         comparison_group_1 = "WT", comparison_group_2 = "Dravet")
}

result <- perform_reactome_analysis(request, compress = FALSE)

pw <- pathways(result)
pw$pathway_id <- rownames(pw)
rownames(pw) <- NULL
utils::write.csv(pw, file.path(out_dir, "camera_pathways.csv"), row.names = FALSE)

writeLines(c(
  paste("Method: Camera via ReactomeGSA; datasets 2w and 4w; type proteomics_int;",
        "comparison WT (group 1) vs Dravet (group 2); max_missing_values = 0.5"),
  paste("Input: proteins with >= 2 unique peptides, keratins removed, log2, median-centred:",
        nrow(pp$x), "proteins"),
  paste("Reactome release:", result@reactome_release),
  paste("ReactomeGSA package version:", as.character(packageVersion("ReactomeGSA"))),
  paste("Run on:", format(Sys.Date()))
), file.path(out_dir, "camera_run_info.txt"))

message("Cached ", nrow(pw), " pathways in ", out_dir)
