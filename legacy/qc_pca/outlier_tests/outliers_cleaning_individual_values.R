library(openxlsx)

# Load the Excel file
data <- read.xlsx("filename.xlsx", sheet = 1)

# Calculate z-scores for each sample
z_scores <- apply(data, 2, function(x) abs(scale(x, na.rm = TRUE)))

# Find the indices of outliers
outlier_indices <- which(z_scores > 3, arr.ind = TRUE)

# Replace outliers with NA
data[outlier_indices] <- NA

# Write the modified data to a new Excel file
write.xlsx(data, "filename_modified.xlsx")

# Create a graph of outlier rows
outlier_rows <- unique(outlier_indices[,1])
outlier_graph <- barplot(table(outlier_indices[,1]), ylim = c(0, max(table(outlier_indices[,1])) + 1), xlab = "Row index", ylab = "Number of outliers")
text(outlier_graph, table(outlier_indices[,1]) + 0.5, labels = table(outlier_indices[,1]), cex = 0.8)