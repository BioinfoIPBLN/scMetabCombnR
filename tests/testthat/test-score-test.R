scores_data <- synthetic_scores()
scores <- scores_data$scores
cells <- scores_data$cells

test_that("means, effect sizes and z-scores equal a plain computation", {
  test <- scMetabCombnR:::.score_test(scores, cells$cell_type, n_perm = 0)
  in_a <- cells$cell_type == "typeA"
  expect_equal(test$activity[, "typeA"], rowMeans(scores[, in_a]))
  pooled <- sqrt(((sum(in_a) - 1) * apply(scores[, in_a], 1, var) + (sum(!in_a) - 1) * apply(scores[, !in_a], 1, var)) /
                   (ncol(scores) - 2))
  expect_equal(test$effect[, "typeA"], (rowMeans(scores[, in_a]) - rowMeans(scores[, !in_a])) / pooled)
  null_sd <- sqrt(apply(scores, 1, var) / sum(in_a) * (1 - sum(in_a) / ncol(scores)))
  expect_equal(test$z[, "typeA"], (rowMeans(scores[, in_a]) - rowMeans(scores)) / null_sd)
  expect_gt(test$effect["SET_3", "typeA"], 0.5)
})

test_that("the permutation p-values of the scores equal a plain implementation on the same permutations", {
  n_perm <- 30
  set.seed(8)
  test <- scMetabCombnR:::.score_test(scores, cells$cell_type, n_perm = n_perm)
  set.seed(8)
  seeds <- sample.int(.Machine$integer.max, n_perm)
  types <- unique(cells$cell_type)
  observed <- sapply(types, function(k) rowMeans(scores[, cells$cell_type == k]))
  greater <- less <- observed * 0
  for(seed in seeds){
    permuted <- scMetabCombnR:::.with_seed(seed, cells$cell_type[sample.int(ncol(scores))])
    value <- sapply(types, function(k) rowMeans(scores[, permuted == k]))
    greater <- greater + (value > observed)
    less <- less + (value < observed)
  }
  expected <- 2 * pmin(n_perm - less + 1, n_perm - greater + 1) / (n_perm + 1)
  expected[expected > 1] <- 1
  expect_equal(scMetabCombnR:::.perm_pvalue(test), expected)
  expect_true(all(scMetabCombnR:::.perm_pvalue(test) > 0))
})

test_that("the test of the scores does not depend on the number of cores", {
  skip_on_os("windows")
  run <- function(cores){set.seed(2); scMetabCombnR:::.score_test(scores, cells$cell_type, n_perm = 20, cores = cores)}
  expect_equal(run(2), run(1))
})
