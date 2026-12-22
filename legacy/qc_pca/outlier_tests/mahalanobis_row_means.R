# Calculate the row means
row_means <- apply(D, 1, mean)

# Calculate the covariance matrix
cov_mat <- cov(t(D))

# Calculate the Mahalanobis distance for each row mean
mah_dist <- mahalanobis(row_means, colMeans(D), cov_mat)

# Calculate the threshold for outlier detection
threshold <- mean(mah_dist) + 3 * sd(mah_dist)

# Identify the outliers
outliers <- which(mah_dist > threshold)

# Print the number of outliers detected
cat(sprintf("%d outliers were detected.\n", length(outliers)))

# Remove the outliers from the original dataset
Dlean<- D[-outliers,]