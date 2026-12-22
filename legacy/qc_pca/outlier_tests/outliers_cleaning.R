# Load required libraries
library(readxl)

# Load the Excel file into R
data <- read_excel("path/to/your/file.xlsx")

# Calculate z-values for each metabolite
z <- apply(data, 1, function(x) abs((x - mean(x))/sd(x)))

# Identify rows (samples) with z-values greater than 3
outliers <- apply(z, 2, function(x) any(x > 3))

# Remove outliers
clean_data <- data[, !outliers]

# Save the cleaned data as a new Excel file
write.xlsx(clean_data, "path/to/new/file.xlsx")
