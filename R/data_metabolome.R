# Reading and cleaning the published metabolome dataset
# (Miljanovic et al. 2021, Epilepsia, Appendix S1).

#' Read one tissue sheet of the published metabolome file
#'
#' Metabolite columns are matched to `data/annotation/metabolite_annotation.csv`
#' by position, after checking that each published header is the expected one.
#' This handles spelling that differs between the two sheets and the duplicated
#' "Serotonin" header. Corrections applied here, never in the raw file:
#'   - zeros are set to missing (27 plasma bile-acid cells were entered as 0);
#'   - names are harmonised and typos fixed (e.g. "Nicotimide" -> "Nicotinamide");
#'   - the two serotonin peaks are kept apart as GC-MS and LC-MS features;
#'   - one GC-MS peak reported under three names is kept once.
#'
#' @param tissue "Hippocampus" or "Plasma"
#' @return list with `values` (metabolites x animals, raw scale, NA = missing),
#'   `samples`, `features` and `n_zero_set_missing`.
read_metabolome <- function(tissue = c("Hippocampus", "Plasma"), paths = project_paths()) {
  tissue <- match.arg(tissue)
  raw <- readxl::read_excel(paths$metabolome_raw, sheet = tissue, .name_repair = "minimal")
  raw <- raw[!is.na(raw[[1]]), ]
  ann <- utils::read.csv(paths$metabolite_annotation, stringsAsFactors = FALSE, encoding = "UTF-8")

  expected <- if (tissue == "Hippocampus") ann$name_hippocampus_sheet else ann$name_plasma_sheet
  found <- names(raw)[ann$column]
  if (!identical(found, expected)) {
    stop("Metabolite headers in the ", tissue, " sheet do not match the annotation: ",
         paste(head(setdiff(found, expected)), collapse = ", "))
  }

  values <- vapply(ann$column, function(j) suppressWarnings(as.numeric(raw[[j]])), numeric(nrow(raw)))
  values <- t(values)
  n_zero <- sum(values == 0, na.rm = TRUE)
  values[values == 0] <- NA

  samples <- data.frame(
    animal_id = as.character(raw[[1]]),
    genotype  = factor(ifelse(raw[[2]] == "Dravet", "Dravet", "WT"), levels = c("WT", "Dravet")),
    diet      = factor(raw[[3]], levels = c("CD", "KD")),
    sex       = factor(raw[[4]], levels = c("female", "male")),
    stringsAsFactors = FALSE
  )
  stopifnot(!anyNA(samples$genotype), !anyNA(samples$diet), !anyNA(samples$sex))
  samples$group <- factor(paste(samples$genotype, samples$diet, sep = "_"),
                          levels = c("WT_CD", "Dravet_CD", "WT_KD", "Dravet_KD"))

  keep <- as.logical(ann$keep)
  values <- values[keep, , drop = FALSE]
  features <- ann[keep, c("metabolite", "peak_id", "platform", "chebi", "note")]
  rownames(values) <- features$metabolite
  colnames(values) <- samples$animal_id
  rownames(features) <- NULL

  list(values = values, samples = samples, features = features, n_zero_set_missing = n_zero,
       tissue = tissue)
}

#' Drop metabolites with too many missing values, then log2-transform
#'
#' The data were already normalised by the provider (to tissue weight and the
#' sample median for hippocampus; to the sample median for plasma), so no
#' further normalisation is applied.
#'
#' @param max_missing largest allowed fraction of missing values per metabolite
#' @return list with `x` (log2, may contain NA), `x_imputed` (for PCA),
#'   `features`, `samples` and `filter_log`.
prepare_metabolome <- function(met, max_missing = 0.2) {
  frac_missing <- rowMeans(is.na(met$values))
  keep <- frac_missing <= max_missing
  x <- log2_intensities(met$values[keep, , drop = FALSE])
  filter_log <- data.frame(
    step = c("Metabolite features in the published sheet (one shared peak counted once)",
             sprintf("At most %d%% missing values", round(100 * max_missing))),
    metabolites = c(nrow(met$values), sum(keep))
  )
  list(x = x, x_imputed = impute_half_min(x), features = met$features[keep, ],
       samples = met$samples, filter_log = filter_log, frac_missing = frac_missing,
       n_zero_set_missing = met$n_zero_set_missing, tissue = met$tissue)
}
