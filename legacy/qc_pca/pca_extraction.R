# to create a list "pca" for further manipulation with prcomp, after main script has run and generated lists etc

pca <- prcomp(t(X_3), scale. = TRUE, center = TRUE)
