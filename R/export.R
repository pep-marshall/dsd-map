# Export results as PathVisio data files (tab-separated, with a BridgeDb
# system code per row: "S" = UniProt, "Ce" = ChEBI).

write_pathvisio_proteome <- function(tab, file) {
  out <- data.frame(
    Database = "S",
    ID = tab$uniprot_accession,
    Gene = tab$symbol_current,
    log2FC = signif(tab$logFC, 4),
    P = signif(tab$P.Value, 4),
    adj.P = signif(tab$adj.P.Val, 4)
  )
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  utils::write.table(out, file, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  invisible(out)
}

write_pathvisio_metabolome <- function(tab, file) {
  tab <- tab[!is.na(tab$chebi), ]
  out <- data.frame(
    Database = "Ce",
    ID = paste0("CHEBI:", tab$chebi),
    Metabolite = tab$metabolite,
    log2FC = signif(tab$logFC, 4),
    P = signif(tab$P.Value, 4),
    adj.P = signif(tab$adj.P.Val, 4)
  )
  # one row per ChEBI ID (serotonin is measured twice); keep the stronger evidence
  out <- out[order(out$P), ]
  out <- out[!duplicated(out$ID), ]
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  utils::write.table(out, file, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  invisible(out)
}
