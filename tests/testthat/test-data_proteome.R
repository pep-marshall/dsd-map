prot <- read_proteome()

test_that("the published proteome is read completely", {
  expect_equal(dim(prot$abundance), c(4015L, 20L))
  expect_false(anyNA(prot$abundance))
  expect_false(anyDuplicated(rownames(prot$abundance)) > 0)
  expect_equal(nrow(prot$samples), 20L)
  expect_equal(as.vector(table(prot$samples$group)), rep(5L, 4))
})

test_that("columns are mapped to the right animals", {
  # value taken from the original Spectronaut report
  expect_equal(prot$abundance[prot$features$gene == "Grin2b", "WT-219"], 1760123)
  # the published fold changes are ratios of raw group means; recomputing them
  # from the mapped columns checks every column's group and age at once
  a <- prot$abundance
  s <- prot$samples
  fc2 <- rowMeans(a[, s$group == "Dravet_2w"]) / rowMeans(a[, s$group == "WT_2w"])
  fc4 <- rowMeans(a[, s$group == "Dravet_4w"]) / rowMeans(a[, s$group == "WT_4w"])
  expect_equal(unname(fc2), prot$published$fc_2w, tolerance = 1e-9)
  expect_equal(unname(fc4), prot$published$fc_4w, tolerance = 1e-9)
})

test_that("published p-values are Welch t-tests on log2 abundance", {
  l <- log2(prot$abundance)
  s <- prot$samples
  i <- 1:50
  p <- apply(l[i, ], 1, function(r) t.test(r[s$group == "Dravet_2w"], r[s$group == "WT_2w"])$p.value)
  expect_equal(unname(p), prot$published$p_2w[i], tolerance = 1e-8)
})

test_that("preparation filters, logs once and centres", {
  pp <- prepare_proteome(prot)
  expect_equal(pp$filter_log$proteins, c(4015, 3422, 3412))
  expect_true(all(pp$features$n_unique_peptides >= 2))
  expect_false(any(pp$features$is_contaminant))
  expect_true(max(pp$x) < 40)
  expect_equal(length(unique(round(apply(pp$x, 2, median), 10))), 1L)
})
