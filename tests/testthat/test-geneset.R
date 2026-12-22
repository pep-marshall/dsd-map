test_that("all relabellings of 5 + 5 animals are enumerated", {
  expect_equal(ncol(all_relabellings(10, 5)), 252L)
})

test_that("competitive scores are set means relative to the overall mean", {
  t <- c(1, 2, 3, 4, 10)
  expect_equal(unname(competitive_scores(t, list(a = c(1, 2), b = 5))), c(1.5 - 4, 10 - 4))
})

test_that("build_set_index keeps sets within the size limits", {
  sets <- data.frame(pathway_id = rep(c("A", "B"), c(12, 3)), pathway_name = rep(c("a", "b"), c(12, 3)),
                     uniprot_accession = sprintf("P%04d", c(1:12, 1:3)))
  idx <- build_set_index(sets, sprintf("P%04d", 1:300), min_size = 10)
  expect_equal(names(idx), "A")
  expect_equal(attr(idx, "pathway_name"), "a")
})

test_that("the permutation test finds a planted pathway and stays quiet without an effect", {
  sim <- simulate_proteome(n_features = 2000, affected = 1:20, effect = 0.5)
  sets <- data.frame(pathway_id = rep(c("hit", "null1", "null2"), each = 20),
                     pathway_name = rep(c("hit", "null1", "null2"), each = 20),
                     uniprot_accession = sprintf("P%04d", c(1:20, 101:120, 201:220)))
  idx <- build_set_index(sets, rownames(sim$x))
  res <- permutation_pathway_test(sim$x, sim$samples, "4 weeks", idx, coef = "Dravet_vs_WT_4w")
  expect_equal(res$n_relabellings, 252L)
  expect_equal(res$results$pathway_id[1], "hit")
  expect_lt(res$results$p[res$results$pathway_id == "hit"], 0.01)
  expect_true(all(res$results$q[res$results$pathway_id != "hit"] > 0.05))
  expect_equal(sum(res$null$true_labels), 1L)
  expect_equal(sum(res$null$mirror_of_true), 1L)
  res2 <- permutation_pathway_test(sim$x, sim$samples, "2 weeks", idx, coef = "Dravet_vs_WT_2w")
  expect_true(all(res2$results$q > 0.05))
})
