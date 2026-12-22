rm(list=ls())
# Load the limma package
library(limma)
# load package for reading -xlsx files
library(openxlsx)
### set path to working directory (most other paths are defined relative to this)
path <- "limma/proteome/2weeks"
setwd("limma/proteome/2weeks")
### set path to data file (relative to the working directory specified above)
data_path <- "2weeks.csv"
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
group_labels <- c("Dravet", "Dravet", "Dravet", "Dravet","Dravet","WT", "WT", "WT", "WT", "WT")

# Convert group_labels to a factor, which limma requires
group_factor <- factor(group_labels, levels = c("Dravet", "WT"))

# Create a design matrix based on the group factor
design <- model.matrix(~ 0 + group_factor)

# Label the columns of the design matrix
colnames(design) <- levels(group_factor)

# Check the design matrix
print(design)

# Fit the linear model to the expression data
fit <- lmFit(expression_data_log2, design)

# Define a contrast between Outliers and NonOutliers
contrast <- makeContrasts(Dravet_vs_WT = Dravet - WT, levels = design)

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
output_file_path <- "results.xlsx"

# Write the data frame to an Excel file
write.xlsx(results_with_proteins, file = output_file_path, rowNames = TRUE)

# Optionally, print a message to confirm that the file has been saved
cat("Results exported to", output_file_path, "\n")

#beta volcanoplot(fit2)
# Create a plotting function
create_volcano_plot <- function() {
  # Enhanced to show B
  volcanoplot(fit2, style="b-statistic", xlab = expression(log[2] * " FC"), ylab = "Log odds of diff. expr. (Beta)")
  
  # Add a horizontal line at y = 0.5
  abline(h = 0.5, col = "red", lty = 2)
  
  # Optional: Add a label for the cutoff line
  text(x = 1, y = 0.55, labels = "Beta cutoff 0.5", col = "red", pos = 3)
}

# Call the function to display the plot in R Studio
create_volcano_plot()

# Set up a PNG device to save the plot
png(filename = paste0(output_path, "volcano_plot_beta.png"), height = 6, width = 8, units = "in", res = 300)

# Call the function again to create the plot in the PNG device
create_volcano_plot()

# Close the PNG device to save the file
dev.off()


#p-value volcanoplot

# Create a plotting function
create_volcano_plotP <- function() {
  # Enhanced to show B
  volcanoplot(fit2, coef=1, style="p-value", xlab = expression(log[2] * " FC"), ylab = "-log P")
  
  # Add a horizontal line at y = 0.5
  abline(h = 2, col = "red", lty = 2)
  
  # Optional: Add a label for the cutoff line
  text(x = 1, y = 0.55, labels = "Unadjusted P cutoff 0.01", col = "red", pos = 1)
}

# Call the function to display the plot in R Studio
create_volcano_plotP()

# Set up a PNG device to save the plot
png(filename = paste0(output_path, "volcano_plot_P.png"), height = 6, width = 8, units = "in", res = 300)

# Call the function again to create the plot in the PNG device
create_volcano_plotP()

# Close the PNG device to save the file
dev.off()



#Create a scatterplot based upon adjusted p-value and Beta values
# Filter the results to keep only those with adj.P.Val < 0.05
#filtered_results <- results_with_proteins[results_with_proteins$P.Value < 0.05, ]
library(dplyr)
# Create the scatter plot with lines
plot_ly(filtered_results, x = ~B, y = ~P.Value, type = "scatter", mode = "markers", name = "proteins P <0.05") %>%
  add_lines(x = c(0.5, 0.5), y = c(0, 0.06), line = list(color = "red", dash = "dash"), name = "x = 0.5 B cutoff") %>%
  add_lines(x = c(-3, 9), y = c(0.01, 0.01), line = list(color = "blue", dash = "dash"), name = "y = 0.01 P. cutoff") %>%
  layout(title = 'Scatter plot with P and Beta values',
         xaxis = list(title = 'B'),
         yaxis = list(title = 'P-Value'))

