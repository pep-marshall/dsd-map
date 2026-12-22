# Calculate the Z-scores
z_scores <- scale(D1_transposed)

# Identify the outliers
outliers <- which(abs(z_scores) > 3)

# Remove the outliers
mydata_clean <- D1_transposed[-outliers,]

write.xlsx(mydata_clean,
           "PCA/QCworkflow/metabolome/brain_norm_keto/QC_results/mydata_clean.xlsx",
           rowNames = TRUE)


outliers_df <- as.data.frame(outliers)