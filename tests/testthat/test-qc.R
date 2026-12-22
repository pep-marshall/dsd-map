samples_qc <- data.frame(
  age = factor(rep(c("2 weeks", "4 weeks"), each = 10)),
  genotype = factor(rep(rep(c("WT", "Dravet"), each = 5), 2), levels = c("WT", "Dravet"))
)
samples_qc$group <- factor(paste(samples_qc$genotype, sub(" weeks", "w", samples_qc$age), sep = "_"),
                           levels = c("WT_2w", "Dravet_2w", "WT_4w", "Dravet_4w"))

test_that("flag_on_off finds a bimodal protein that ignores genotype", {
  set.seed(1)
  x <- matrix(rnorm(3 * 20, 20, 0.2), nrow = 3)
  low <- c(1, 6, 7, 11, 16, 17)              # mixed genotypes and ages
  x[1, low] <- x[1, low] - 4                  # 16-fold on/off pattern
  out <- flag_on_off(x, samples_qc)
  expect_equal(out$row, 1)
  expect_equal(out$n_low, length(low))
  expect_equal(unname(unlist(out[1, c("WT_2w", "Dravet_2w", "WT_4w", "Dravet_4w")])), c(1, 2, 1, 2))
})

test_that("flag_on_off ignores splits that are age or genotype effects", {
  set.seed(2)
  x <- matrix(rnorm(2 * 20, 20, 0.2), nrow = 2)
  x[1, samples_qc$age == "4 weeks"] <- x[1, samples_qc$age == "4 weeks"] - 3       # age effect
  x[2, samples_qc$genotype == "Dravet"] <- x[2, samples_qc$genotype == "Dravet"] - 3 # genotype effect
  expect_equal(nrow(flag_on_off(x, samples_qc)), 0)
})

test_that("flag_on_off needs at least min_n animals on each side", {
  set.seed(3)
  x <- matrix(rnorm(20, 20, 0.2), nrow = 1)
  x[1, 3] <- x[1, 3] - 5                      # a single outlier, not a cluster
  expect_equal(nrow(flag_on_off(x, samples_qc)), 0)
})
