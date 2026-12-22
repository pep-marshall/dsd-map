install.packages("outliers")
library(outliers)

#x: a numeric vector of data values
#type:10 = check if the maximum value is an outlier, 11 = check if both the minimum
#and maximum values are outliers, 20 = check if one tail has two outliers.
#opposite: logically specifying whether you want to verify the value with the largest departure from the mean,
#or the value with the smallest difference from the mean (lowest, if most suspicious is highest, etc.)
#two-sided: If this test is to be treated as two-sided, this logical value indicates that.
#t transposes the data (D)
D1 <- D

# if you need to add row names
#rownames(D1) = id

D1_transposed <- as.data.frame(t(D1))

#gives outliers
tests = lapply(D1_transposed,grubbs.test, type = 10, opposite = FALSE, two.sided = FALSE)

# output the results with a filter for tests with a p-value of less than 0.05 and save to Excel
output <- data.frame(name = character(), p_val = numeric(), alter = character())
#give the list numbers you want to extract based on the list length of "tests", eg. seq_along(1:3422)
for (i in seq_along(1:3422)){
  name <- names(tests[i])
  p_val <- tests[[i]][[3]]
  alter <- tests[[i]][[2]]
  if (p_val <= 0.05) {
    print(paste(name, alter, p_val))
    output <- rbind(output, data.frame(name = name, p_val = p_val, alter = alter))
  }
}
write.xlsx(output,
           "PCA/QCworkflow/proteome/proteome_2and4weeks/QC_results/output.xlsx")
