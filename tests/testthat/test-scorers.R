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

test_that("AUCell gives the same scores on one and on several cores, also over several blocks of cells", {
  skip_on_os("windows")
  wide <- synthetic_data(n_genes = 80, n_per_group = 1400, n_null_sets = 3, set_size = 12)
  set.seed(4); one <- quiet(aucell_funct(wide$counts, 1, wide$gmt))
  set.seed(4); two <- quiet(aucell_funct(wide$counts, 2, wide$gmt))
  set.seed(5); other_seed <- quiet(aucell_funct(wide$counts, 2, wide$gmt))
  expect_identical(ncol(one), 4200L)
  expect_identical(colnames(one), colnames(wide$counts))
  expect_equal(two, one)
  expect_false(isTRUE(all.equal(other_seed, one)))
})

test_that("a data frame is accepted and cell names are kept as they are", {
  set.seed(2)
  scores <- quiet(aucell_funct(as.data.frame(as.matrix(data$counts), check.names = FALSE), 1, data$gmt))
  expect_identical(colnames(scores), colnames(data$counts))
  expect_true(all(grepl("-1$", colnames(scores))))
})

test_that("the window of AUCell is an argument and is checked against the detected genes", {
  expect_message(suppressWarnings(aucell_funct(data$counts, 1, data$gmt)), "10 highest-ranked genes")
  set.seed(3); narrow <- quiet(aucell_funct(data$counts, 1, data$gmt, aucMaxRank = 10))
  set.seed(3); default <- quiet(aucell_funct(data$counts, 1, data$gmt))
  set.seed(3); wide <- quiet(aucell_funct(data$counts, 1, data$gmt, aucMaxRank = 60))
  expect_equal(narrow, default)
  expect_false(isTRUE(all.equal(wide, default)))
  warnings <- testthat::capture_warnings(suppressMessages(aucell_funct(data$counts, 1, data$gmt, aucMaxRank = 199)))
  expect_true(any(grepl("fewer detected genes", warnings)))
})

test_that("GSVA uses the Poisson kernel only for whole numbers", {
  expect_message(suppressWarnings(gsva_funct(data$counts, 1, data$gmt)), "GSVA kernel: Poisson")
  normalised <- as.matrix(data$counts) / 1.7
  expect_message(suppressWarnings(gsva_funct(normalised, 1, data$gmt)), "GSVA kernel: Gaussian")
  expect_message(suppressWarnings(gsva_funct(normalised, 1, data$gmt, kcdf = "Poisson")), "GSVA kernel: Poisson")
})

test_that("VISION scores match a plain implementation of the score", {
  skip_if_not_installed("VISION")
  cores_option <- getOption("mc.cores")
  scores <- quiet(vision_funct(data$counts, 1, data$gmt))
  expect_true(is.matrix(scores))
  expect_identical(colnames(scores), colnames(data$counts))
  expect_setequal(rownames(scores), setdiff(scored_sets, "ONE_GENE"))
  expect_equal(scores, reference_vision(data$counts, data$sets[rownames(scores)]), tolerance = 1e-10)
  expect_equal(quiet(vision_funct(as.matrix(data$counts), 1, data$gmt)), scores, tolerance = 1e-10)
  expect_identical(getOption("mc.cores"), cores_option)
  means <- tapply(scores["PLANTED_SET", ], data$labels, mean)
  expect_identical(names(which.max(means)), "alpha")
})

test_that("VISION gives the same scores on one and on several cores", {
  skip_if_not_installed("VISION")
  skip_on_os("windows")
  expect_equal(quiet(vision_funct(data$counts, 2, data$gmt)), quiet(vision_funct(data$counts, 1, data$gmt)))
})

test_that("VISION is asked for by name when it is missing", {
  skip_if(requireNamespace("VISION", quietly = TRUE), "VISION is installed")
  expect_error(vision_funct(data$counts, 1, data$gmt), "VISION")
})

test_that("UCell scores match a plain implementation of the score", {
  skip_if_not_installed("UCell")
  scores <- quiet(ucell_funct(data$counts, 1, data$gmt, maxRank = 150))
  expect_true(is.matrix(scores))
  expect_identical(colnames(scores), colnames(data$counts))
  expect_identical(rownames(scores), names(data$sets))
  expect_equal(scores, reference_ucell(data$counts, data$sets, 150), tolerance = 1e-10)
  expect_true(all(scores["ABSENT", ] == 0))
  expect_equal(quiet(ucell_funct(as.matrix(data$counts), 1, data$gmt, maxRank = 150)), scores)
  means <- tapply(scores["PLANTED_SET", ], data$labels, mean)
  expect_identical(names(which.max(means)), "alpha")
  expect_error(ucell_funct(data$counts, 1, data$gmt, maxRank = 10), "at least the size of the largest gene set")
})

test_that("UCell gives the same scores on one and on several cores", {
  skip_if_not_installed("UCell")
  skip_on_os("windows")
  expect_equal(quiet(ucell_funct(data$counts, 2, data$gmt, maxRank = 150)),
               quiet(ucell_funct(data$counts, 1, data$gmt, maxRank = 150)))
})

test_that("the automatic window of AUCell follows the genes detected per cell", {
  auto_window <- scMetabCombnR:::.auto_window
  expect_identical(auto_window(rep(3000, 10), 20000), 1000L)
  expect_identical(auto_window(rep(400, 10), 20000), 400L)
  expect_identical(auto_window(rep(10, 10), 20000), 50L)
  expect_identical(auto_window(rep(150, 10), 200), 10L)
  expect_identical(auto_window(c(rep(300, 2), rep(900, 18)), 20000), 840L)

  wide <- synthetic_data(n_genes = 2000, n_per_group = 20, set_size = 20)
  detected <- Matrix::colSums(wide$counts > 0)
  window <- auto_window(detected, nrow(wide$counts))
  expect_lte(window, 100L)
  expect_message(suppressWarnings(aucell_funct(wide$counts, 1, wide$gmt, aucMaxRank = "auto")),
                 paste("looks at the", window, "highest-ranked genes"))
  set.seed(3); auto <- quiet(aucell_funct(wide$counts, 1, wide$gmt, aucMaxRank = "auto"))
  set.seed(3); same <- quiet(aucell_funct(wide$counts, 1, wide$gmt, aucMaxRank = window))
  expect_equal(auto, same)
  expect_error(aucell_funct(data$counts, 1, data$gmt, aucMaxRank = "wide"), "'aucMaxRank' must be")
  expect_error(aucell_funct(data$counts, 1, data$gmt, aucMaxRank = c(5, 10)), "'aucMaxRank' must be")
})
