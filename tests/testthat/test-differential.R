test_that("the proteome model recovers a planted 4-week effect and nothing at 2 weeks", {
  sim <- simulate_proteome(affected = 1:20, effect = 1)
  feats <- data.frame(id = rownames(sim$x))
  m <- fit_proteome_model(sim$x, sim$samples)
  t4 <- de_table(m, "Dravet_vs_WT_4w", feats)
  t2 <- de_table(m, "Dravet_vs_WT_2w", feats)
  hits <- t4$id[t4$adj.P.Val < 0.05]
  expect_true(all(sprintf("P%04d", 1:20) %in% hits))
  expect_lt(length(setdiff(hits, sprintf("P%04d", 1:20))), 3)
  expect_equal(unname(count_significant(t2)["total"]), 0)
  expect_equal(mean(t4$logFC[t4$id %in% sprintf("P%04d", 1:20)]), 1, tolerance = 0.1)
})

test_that("BH adjustment in de_table matches p.adjust", {
  sim <- simulate_proteome()
  m <- fit_proteome_model(sim$x, sim$samples)
  tab <- de_table(m, "Dravet_vs_WT_4w", data.frame(id = rownames(sim$x)))
  expect_equal(tab$adj.P.Val, p.adjust(tab$P.Value, "BH")[seq_len(nrow(tab))][order(order(tab$P.Value))][order(tab$P.Value)])
})
