rm(list=ls())
# Load the limma package
library(limma)
# load package for reading -xlsx files
library(openxlsx)
### set path to working directory (most other paths are defined relative to this)
path <- "PCA/limma/proteome/2weeks"
setwd("PCA/limma/proteome/2weeks")
### set path to data file (relative to the working directory specified above)
data_path <- "proteome_2weeks.csv"
### set output_path were all created graphics are saved (relativ to the working directory specified above)
output_path <- "/results/"
### check if output path exists
if (!dir.exists(paste0(path, output_path))){
  dir.create(paste0(path, output_path))
}
###
output_path <- paste0(path, output_path)

### Set symbols, that should be recognized as a missing value (do not include "0", this will be treated by zero_to_NA)
na_strings = c("NA", "NaN", "Filtered","#NV", "", " ", "#N/A", "#NA")

#D <- read.xlsx(data_path)
D <- read.csv(data_path, na.strings = na_strings, sep = ",")

head(D)

# copy the "protein" column (we will store it separately)
protein_names <- D$protein

head(protein_names)
# Extract the expression data (excluding the protein names column)
# Assuming that columns 2 and 3 are outliers and columns 4 to 6 are non-outliers
expression_data <- as.matrix(D[, -1])

# View the first few rows to check the structure
head(expression_data)

# Log2-transform the expression data (add a small constant to avoid log2(0))
# You can adjust the constant (e.g., 1 or 0.01) based on your data
constant <- 1
expression_data_log2 <- log2(expression_data +  constant)

# Create a vector for the group labels (2 outliers and 3 non-outliers)
group_labels <- c("NonOutlier", "NonOutlier", "NonOutlier", "Outlier", "Outlier")

# Convert group_labels to a factor, which limma requires
group_factor <- factor(group_labels, levels = c("NonOutlier", "Outlier"))

# Create a design matrix based on the group factor
design <- model.matrix(~ 0 + group_factor)

# Label the columns of the design matrix
colnames(design) <- levels(group_factor)

# Check the design matrix
print(design)

# Fit the linear model to the expression data
fit <- lmFit(expression_data_log2, design)

# Define a contrast between Outliers and NonOutliers
contrast <- makeContrasts(Outlier_vs_NonOutlier = Outlier - NonOutlier, levels = design)

# Fit the contrast to the linear model
fit2 <- contrasts.fit(fit, contrast)

# Apply empirical Bayes moderation
fit2 <- eBayes(fit2)

# Extract the top differentially expressed proteins
results <- topTable(fit2, number = Inf, adjust = "fdr", sort.by = "none")

# View the top results
head(results)
# Add protein names back to the results
results_with_proteins <- cbind(protein_names, results)

# View the results with protein names
head(results_with_proteins)

# Set the output file path
output_file_path <- "results_with_proteins_test.xlsx"

# Write the data frame to an Excel file
write.xlsx(results_with_proteins, file = output_file_path, rowNames = TRUE)

# Optionally, print a message to confirm that the file has been saved
cat("Results exported to", output_file_path, "\n")