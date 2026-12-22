# Build the annotation tables in data/annotation/ that the pipeline uses.
#
# Run once by hand; the outputs are committed, so the pipeline itself does not
# need the large annotation packages. Requires org.Mm.eg.db and reactome.db
# (Bioconductor). Last run with reactome.db 1.96.0 (Reactome release 96) and
# org.Mm.eg.db 3.18.0.
#
# Inputs:
#   data/annotation/proteome_protein_annotation.csv  gene, UniProt accession,
#     unique-peptide count and description per protein, taken from the original
#     Spectronaut report (the published supplement has gene symbols only).
# Outputs (overwritten):
#   data/annotation/proteome_protein_annotation.csv  adds entrez_id,
#     symbol_current and is_contaminant
#   data/annotation/reactome_mmu_sets.csv            mouse Reactome pathways
#     (R-MMU) and their member proteins among the 4,015 detected proteins
#   data/annotation/reactome_version.txt             release and date

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Mm.eg.db)
  library(reactome.db)
})

ann_file <- here::here("data", "annotation", "proteome_protein_annotation.csv")
ann <- read.csv(ann_file, stringsAsFactors = FALSE)
ann <- ann[, c("gene", "uniprot_accession", "n_unique_peptides", "protein_description")]

# UniProt accession -> Entrez ID and current MGI symbol
map <- suppressMessages(AnnotationDbi::select(org.Mm.eg.db, keys = ann$uniprot_accession,
                                              keytype = "UNIPROT", columns = c("ENTREZID", "SYMBOL")))
map <- map[!is.na(map$ENTREZID), ]
# where one accession maps to several genes, prefer the gene whose symbol matches
# the published symbol, otherwise take the first
map$match <- map$SYMBOL == ann$gene[match(map$UNIPROT, ann$uniprot_accession)]
map <- map[order(map$UNIPROT, !map$match), ]
map <- map[!duplicated(map$UNIPROT), ]
ann$entrez_id <- map$ENTREZID[match(ann$uniprot_accession, map$UNIPROT)]
ann$symbol_current <- map$SYMBOL[match(ann$uniprot_accession, map$UNIPROT)]
ann$symbol_current[is.na(ann$symbol_current)] <- ann$gene[is.na(ann$symbol_current)]
# keep the published symbol where the lookup would make two proteins share a name
# (e.g. Akap2 and Palm2 both map to the read-through gene Pakap)
dup <- duplicated(ann$symbol_current) | duplicated(ann$symbol_current, fromLast = TRUE)
ann$symbol_current[dup] <- ann$gene[dup]
stopifnot(!anyDuplicated(ann$symbol_current))

# Common contaminants: skin and hair keratins
ann$is_contaminant <- grepl("^Krt[0-9]", ann$gene)

write.csv(ann, ann_file, row.names = FALSE)

# Mouse Reactome pathways for the detected proteins
p2g <- suppressMessages(AnnotationDbi::select(reactome.db, keys = unique(na.omit(ann$entrez_id)),
                                              keytype = "ENTREZID", columns = "PATHID"))
p2g <- p2g[!is.na(p2g$PATHID) & grepl("^R-MMU-", p2g$PATHID), ]
names_tbl <- suppressMessages(AnnotationDbi::select(reactome.db, keys = unique(p2g$PATHID),
                                                    keytype = "PATHID", columns = "PATHNAME"))
names_tbl$PATHNAME <- sub("^Mus musculus: ", "", names_tbl$PATHNAME)
sets <- data.frame(
  pathway_id = p2g$PATHID,
  pathway_name = names_tbl$PATHNAME[match(p2g$PATHID, names_tbl$PATHID)],
  uniprot_accession = ann$uniprot_accession[match(p2g$ENTREZID, ann$entrez_id)]
)
sets <- unique(sets[order(sets$pathway_id, sets$uniprot_accession), ])
write.csv(sets, here::here("data", "annotation", "reactome_mmu_sets.csv"), row.names = FALSE)

meta <- reactome.db::reactome_dbInfo()
writeLines(c(
  paste("reactome.db package version:", as.character(packageVersion("reactome.db"))),
  paste("Reactome database schema version (release):", meta$value[meta$name == "DBSCHEMAVERSION"]),
  paste("Source date (days since 1970-01-01):", meta$value[meta$name == "SOURCEDATE"]),
  paste("org.Mm.eg.db package version:", as.character(packageVersion("org.Mm.eg.db"))),
  paste("Built:", format(Sys.Date()))
), here::here("data", "annotation", "reactome_version.txt"))

message(sprintf("%d proteins, %d with Entrez IDs, %d contaminants; %d pathways, %d protein-pathway pairs",
                nrow(ann), sum(!is.na(ann$entrez_id)), sum(ann$is_contaminant),
                length(unique(sets$pathway_id)), nrow(sets)))
