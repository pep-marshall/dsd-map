hip <- read_metabolome("Hippocampus")
pla <- read_metabolome("Plasma")

test_that("both tissues have 41 animals in the published design", {
  for (m in list(hip, pla)) {
    expect_equal(ncol(m$values), 41L)
    expect_equal(as.vector(table(m$samples$group)), c(10L, 10L, 10L, 11L))
  }
})

test_that("zeros entered for missing values are set to missing", {
  expect_equal(pla$n_zero_set_missing, 27L)
  expect_equal(hip$n_zero_set_missing, 0L)
  expect_false(any(pla$values == 0, na.rm = TRUE))
})

test_that("names are harmonised and typos fixed", {
  for (m in list(hip, pla)) {
    expect_true(all(c("Nicotinamide", "Noradrenaline", "GABA", "Corticosterone") %in% rownames(m$values)))
    expect_false(any(c("Nicotimide", "Noradreline", "Corticosteron") %in% rownames(m$values)))
    expect_false(anyDuplicated(rownames(m$values)) > 0)
  }
})

test_that("the two serotonin peaks are kept apart and the shared GC-MS peak is kept once", {
  expect_true(all(c("Serotonin (GC-MS)", "Serotonin (LC-MS)") %in% rownames(hip$values)))
  expect_equal(nrow(hip$values), 122L)
  expect_false("Agmatine" %in% rownames(hip$values))
})

test_that("preparation drops metabolites with too many missing values and logs once", {
  mp <- prepare_metabolome(pla, max_missing = 0.2)
  expect_true(all(rowMeans(is.na(mp$x)) <= 0.2))
  expect_false(anyNA(mp$x_imputed))
  expect_true(max(mp$x, na.rm = TRUE) < 40)
})
