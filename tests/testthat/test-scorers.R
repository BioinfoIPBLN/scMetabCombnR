data <- synthetic_data(n_genes = 200, n_per_group = 30)
scored_sets <- setdiff(names(data$sets), "ABSENT")

test_that("AUCell and ssGSEA give the same scores for sparse and dense input", {
  for(scorer in list(aucell_funct, ssgsea_funct)){
    set.seed(1); sparse <- quiet(scorer(data$counts, 1, data$gmt))
    set.seed(1); dense <- quiet(scorer(as.matrix(data$counts), 1, data$gmt))
    expect_true(is.matrix(sparse))
    expect_equal(sparse, dense)
    expect_identical(colnames(sparse), colnames(data$counts))
    expect_true(all(c("PLANTED_SET", "Name, with comma") %in% rownames(sparse)))
  }
})

test_that("the scorers rank the planted gene set highest in its cell type", {
  for(scorer in list(aucell_funct, ssgsea_funct, gsva_funct)){
    set.seed(1)
    scores <- quiet(scorer(data$counts, 1, data$gmt))
    means <- tapply(scores["PLANTED_SET", ], data$labels, mean)
    expect_identical(names(which.max(means)), "alpha")
  }
})

test_that("a data frame is accepted and cell names are kept as they are", {
  set.seed(2)
  scores <- quiet(aucell_funct(as.data.frame(as.matrix(data$counts), check.names = FALSE), 1, data$gmt))
  expect_identical(colnames(scores), colnames(data$counts))
  expect_true(all(grepl("-1$", colnames(scores))))
})

test_that("VISION scores have one row per gene set and one column per cell", {
  skip_if_not_installed("VISION")
  scores <- quiet(vision_funct(data$counts, 1, data$gmt))
  expect_true(is.matrix(scores))
  expect_identical(colnames(scores), colnames(data$counts))
  expect_true("PLANTED_SET" %in% rownames(scores))
})

test_that("VISION is asked for by name when it is missing", {
  skip_if(requireNamespace("VISION", quietly = TRUE), "VISION is installed")
  expect_error(vision_funct(data$counts, 1, data$gmt), "VISION")
})
