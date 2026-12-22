# Load the pipeline functions for the tests
for (f in list.files(here::here("R"), pattern = "\\.R$", full.names = TRUE)) source(f)

# A small simulated proteome with the same structure as the real one:
# 4 groups x 5 animals, log2 scale. `effect` is added to `affected` rows in
# 4-week Dravet animals.
simulate_proteome <- function(n_features = 300, affected = 1:20, effect = 1, seed = 1) {
  set.seed(seed)
  samples <- data.frame(
    animal_id = paste0("A", 1:20),
    age = factor(rep(c("2 weeks", "4 weeks"), each = 10), levels = c("2 weeks", "4 weeks")),
    genotype = factor(rep(rep(c("WT", "Dravet"), each = 5), 2), levels = c("WT", "Dravet"))
  )
  samples$group <- factor(paste(samples$genotype, sub(" weeks", "w", samples$age), sep = "_"),
                          levels = c("WT_2w", "Dravet_2w", "WT_4w", "Dravet_4w"))
  x <- matrix(rnorm(n_features * 20, mean = 20, sd = 0.2), n_features, 20)
  rownames(x) <- sprintf("P%04d", seq_len(n_features))
  colnames(x) <- samples$animal_id
  x[affected, samples$group == "Dravet_4w"] <- x[affected, samples$group == "Dravet_4w"] + effect
  list(x = x, samples = samples)
}
