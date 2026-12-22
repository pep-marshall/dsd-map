# Clear the workspace
rm(list=ls())

# install ReactomeGSA if needed
BiocManager::install("ReactomeGSA")

# Load necessary packages
library(limma)
library(openxlsx)
library(ReactomeGSA)

# Set paths and parameters
path <- "limma/proteome/4weeks"
setwd(path)
data_path <- "4weeks.csv"
output_path <- "/results/"

# Create output directory if it doesn't exist
if (!dir.exists(paste0(path, output_path))) {
  dir.create(paste0(path, output_path))
}
output_path <- paste0(path, output_path)

# Define symbols recognized as missing values
na_strings <- c("NA", "NaN", "Filtered", "#NV", "", " ", "#N/A", "#NA")

# Load the data
D <- read.csv(data_path, na.strings = na_strings, sep = ",")
protein_names <- D$protein  # Store protein names separately
expression_data <- as.matrix(D[, -1])

# Log2-transform the expression data
constant <- 1
expression_data_log2 <- log2(expression_data + constant)

# Define group labels and design matrix
group_labels <- c("Dravet", "Dravet", "Dravet", "Dravet", "Dravet", "WT", "WT", "WT", "WT", "WT")
group_factor <- factor(group_labels, levels = c("Dravet", "WT"))
design <- model.matrix(~ 0 + group_factor)
colnames(design) <- levels(group_factor)

# Fit the linear model and apply contrasts
fit <- lmFit(expression_data_log2, design)
contrast <- makeContrasts(Dravet_vs_WT = Dravet - WT, levels = design)
fit2 <- contrasts.fit(fit, contrast)
fit2 <- eBayes(fit2)

# Extract top differentially expressed proteins and add protein names
results <- topTable(fit2, number = Inf, adjust = "fdr", sort.by = "none")
results_with_proteins <- cbind(protein_names, results)

# Export the results to an Excel file
output_file_path <- paste0(output_path, "results for reactome.xlsx")
write.xlsx(results_with_proteins, file = output_file_path, rowNames = TRUE)
cat("Results exported to", output_file_path, "\n")


# Reactome Pathway Analysis using ReactomeGSA
# Filter significant proteins (e.g., FDR < 0.05)
significant_proteins <- results_with_proteins[results_with_proteins$adj.P.Val < 0.05, ]

# Prepare data for Reactome pathway analysis if there are significant proteins
if (nrow(significant_proteins) > 0) {
  # Create a data frame with protein names and logFC values for pathway analysis
  reactome_input <- data.frame(
    gene = significant_proteins$protein_names,
    logFC = significant_proteins$logFC
  )
  
  # Convert data frame to SummarizedExperiment object as required by ReactomeGSA
  se <- ReactomeGSA::create_reactome_data(data = reactome_input, species = "Mus musculus", analysis_type = "log2_fold_change")
  
  # Submit data to Reactome for pathway analysis
  reactome_result <- ReactomeGSA::submit_reactome_analysis(se)
  
  # Save pathway analysis results
  pathway_output_file <- paste0(output_path, "pathway_analysis_results.xlsx")
  write.xlsx(as.data.frame(reactome_result), file = pathway_output_file, rowNames = TRUE)
  cat("Pathway analysis results exported to", pathway_output_file, "\n")
} else {
  cat("No significant proteins found for pathway analysis.\n")
}
