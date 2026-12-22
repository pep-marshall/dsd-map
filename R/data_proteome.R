# Reading and cleaning the published proteome dataset
# (Miljanovic et al. 2021, Neurobiol Dis, Appendix A).

#' Read the published proteome file and attach sample and protein annotation
#'
#' The sheet has two header rows: a block row ("2 weeks", "protein abundances -
#' 4 weeks", ...) and a label row ("WT-1" ... "Dra-5"). The anonymised labels
#' restart at each age, so a column is identified by block plus label and
#' mapped to an animal through `data/annotation/proteome_samples.csv`.
#'
#' @return list with `abundance` (proteins x animals, raw scale, rownames =
#'   UniProt accession), `features` (one row per protein), `samples` (one row per
#'   animal, in column order) and `published` (published fold changes and p-values).
read_proteome <- function(paths = project_paths()) {
  raw <- readxl::read_excel(paths$proteome_raw, sheet = "Raw data sheet",
                            col_names = FALSE, .name_repair = "minimal")
  block <- as.character(unlist(raw[1, ]))
  label <- as.character(unlist(raw[2, ]))
  # carry the block header forward across the columns it spans
  for (j in seq_along(block)) if (is.na(block[j]) && j > 1) block[j] <- block[j - 1]
  stopifnot(identical(label[1:2], c("Genes", "Protein names")))

  body <- raw[-(1:2), ]
  genes <- as.character(body[[1]])

  samples <- utils::read.csv(paths$proteome_samples, stringsAsFactors = FALSE)
  ab_cols <- which(grepl("^protein abundances - ", block))
  stopifnot(length(ab_cols) == 20)
  age_of_col <- sub("^protein abundances - ", "", block[ab_cols])
  animal_of_col <- vapply(seq_along(ab_cols), function(k) {
    hit <- samples$animal_id[samples$age == age_of_col[k] & samples$supplement_label == label[ab_cols[k]]]
    stopifnot(length(hit) == 1)
    hit
  }, character(1))

  abundance <- vapply(ab_cols, function(j) as.numeric(body[[j]]), numeric(nrow(body)))
  colnames(abundance) <- animal_of_col

  ann <- utils::read.csv(paths$protein_annotation, stringsAsFactors = FALSE)
  stopifnot(setequal(genes, ann$gene), !anyDuplicated(genes))
  features <- ann[match(genes, ann$gene), ]
  rownames(abundance) <- features$uniprot_accession
  rownames(features) <- NULL

  samples <- samples[match(animal_of_col, samples$animal_id), ]
  samples$age <- factor(samples$age, levels = c("2 weeks", "4 weeks"))
  samples$genotype <- factor(samples$genotype, levels = c("WT", "Dravet"))
  samples$group <- factor(paste(samples$genotype, sub(" weeks", "w", samples$age), sep = "_"),
                          levels = c("WT_2w", "Dravet_2w", "WT_4w", "Dravet_4w"))
  rownames(samples) <- NULL

  num <- function(j) as.numeric(body[[j]])
  pub_idx <- function(blk) which(block == blk)
  published <- data.frame(
    uniprot_accession = features$uniprot_accession,
    gene = genes,
    fc_2w = num(pub_idx("2 weeks")[1]), p_2w = num(pub_idx("2 weeks")[2]),
    fc_4w = num(pub_idx("4 weeks")[1]), p_4w = num(pub_idx("4 weeks")[2])
  )

  list(abundance = abundance, features = features, samples = samples, published = published)
}

#' Filter proteins, log2-transform and median-centre
#'
#' Steps, in order: keep proteins quantified from at least `min_peptides`
#' unique peptides; drop common contaminants (keratins); log2-transform; centre
#' each sample on its median (subtracting on the log scale).
#'
#' @return list with `x` (log2, centred; rownames = accession), `features`,
#'   `samples` and `filter_log` (proteins remaining after each step).
prepare_proteome <- function(prot, min_peptides = 2, remove_contaminants = TRUE) {
  keep_pep <- prot$features$n_unique_peptides >= min_peptides
  keep_con <- if (remove_contaminants) !prot$features$is_contaminant else rep(TRUE, nrow(prot$features))
  keep <- keep_pep & keep_con
  filter_log <- data.frame(
    step = c("Protein groups in the published file",
             sprintf("Quantified from at least %d unique peptides", min_peptides),
             "Common contaminants (keratins) removed"),
    proteins = c(nrow(prot$features), sum(keep_pep), sum(keep))
  )
  x <- log2_intensities(prot$abundance[keep, , drop = FALSE])
  x <- median_centre(x)
  list(x = x, features = prot$features[keep, ], samples = prot$samples, filter_log = filter_log)
}

#' Subset a prepared dataset to one age
subset_age <- function(d, age) {
  idx <- d$samples$age == age
  d$x <- d$x[, idx, drop = FALSE]
  d$samples <- droplevels(d$samples[idx, ])
  d
}
