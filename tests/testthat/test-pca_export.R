test_that("PCA variance proportions sum to one and PERMANOVA returns a table", {
  sim <- simulate_proteome(effect = 2)
  pc <- run_pca(sim$x, sim$samples)
  expect_equal(sum(pc$variance), 1)
  pm <- run_permanova(sim$x, sim$samples, "age * genotype", permutations = 99)
  expect_true(all(c("term", "R2", "Pr(>F)") %in% names(pm)))
  expect_equal(pm$term[1:3], c("age", "genotype", "age:genotype"))
})

test_that("PathVisio exports use the right system codes and one row per ID", {
  f <- tempfile(fileext = ".txt")
  tab <- data.frame(uniprot_accession = c("P1", "P2"), symbol_current = c("A", "B"),
                    logFC = c(0.5, -0.2), P.Value = c(0.01, 0.2), adj.P.Val = c(0.05, 0.4))
  out <- write_pathvisio_proteome(tab, f)
  expect_equal(unique(out$Database), "S")
  expect_true(file.exists(f))
  mtab <- data.frame(metabolite = c("Serotonin (GC-MS)", "Serotonin (LC-MS)", "X"), chebi = c(28790, 28790, NA),
                     logFC = c(0.1, 0.3, 0.2), P.Value = c(0.5, 0.01, 0.2), adj.P.Val = c(0.6, 0.05, 0.3))
  mout <- write_pathvisio_metabolome(mtab, f)
  expect_equal(mout$ID, "CHEBI:28790")
  expect_equal(mout$P, 0.01)
})
