output <- data.frame(name = character(), p_val = numeric(), alter = character())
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
