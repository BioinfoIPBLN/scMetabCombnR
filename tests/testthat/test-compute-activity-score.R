data <- synthetic_data(n_genes = 200, n_per_group = 30)
obj <- synthetic_seurat(data)

test_that("scores, means per cell type and p-values are stored in the object", {
  wd <- getwd()
  global_before <- ls(globalenv(), all.names = TRUE)
  options_before <- options()
  files_before <- list.files(tempdir(), recursive = TRUE)
  set.seed(1)
  out <- quiet(sc.compute.activity.score(obj, method = "AUCell", metabolism.type = data$gmt, ncores = 1, num.permut = 30))

  expect_s4_class(out, "Seurat")
  expect_identical(getwd(), wd)
  expect_setequal(setdiff(ls(globalenv(), all.names = TRUE), ".Random.seed"), setdiff(global_before, ".Random.seed"))
  expect_identical(options()[names(options_before)], options_before)
  expect_setequal(list.files(tempdir(), recursive = TRUE), files_before)

  expect_true("METABOLISM_aucell" %in% SeuratObject::Assays(out))
  expect_identical(metabolism_methods(out), "aucell")
  scores <- metabolism_scores(out)
  expect_identical(colnames(scores), colnames(obj))
  expect_true(all(c("PLANTED_SET", "NULL_SET_1", "Name, with comma") %in% rownames(scores)))

  results <- metabolism_results(out)
  expect_named(results, c("score_collapsed_cell_type", "pvals"))
  expect_identical(colnames(results$score_collapsed_cell_type), data$groups)
  expect_identical(dimnames(results$pvals), dimnames(results$score_collapsed_cell_type))
  manual <- sapply(data$groups, function(g) rowMeans(scores[, data$labels == g, drop = FALSE]))
  expect_equal(as.matrix(results$score_collapsed_cell_type), manual, tolerance = 1e-12)
  expect_true(all(is.na(results$pvals["ONE_GENE", ])))
  expect_false(anyNA(results$pvals["PLANTED_SET", ]))
  expect_true(all(unlist(results$pvals) >= 0 & unlist(results$pvals) <= 1, na.rm = TRUE))
})

test_that("the tables are written when a folder is given and can be read back", {
  out_dir <- file.path(tempdir(), "scores_out")
  set.seed(1)
  out <- quiet(sc.compute.activity.score(obj, method = "ssGSEA", metabolism.type = data$gmt, ncores = 1, num.permut = 20,
                                         out.filepath = out_dir, out.filename = "run"))
  expect_setequal(list.files(out_dir), c("run_ssgsea.txt", "run_ssgsea_cell_types_collapsed.txt", "run_pvals.txt",
                                         "run_final_table_cell_types_pvals.txt"))
  results <- metabolism_results(out)
  collapsed <- as.data.frame(data.table::fread(file.path(out_dir, "run_ssgsea_cell_types_collapsed.txt")), check.names = FALSE)
  expect_identical(collapsed[[1]], rownames(results$score_collapsed_cell_type))
  expect_equal(unname(as.matrix(collapsed[, -1])), unname(as.matrix(results$score_collapsed_cell_type)), tolerance = 1e-10)
  final <- as.data.frame(data.table::fread(file.path(out_dir, "run_final_table_cell_types_pvals.txt")), check.names = FALSE)
  expect_true(all(c("Row.names", data$groups, paste0(data$groups, "_pval_permut")) %in% colnames(final)))
  expect_true("Name, with comma" %in% final$Row.names)
  per_cell <- data.table::fread(file.path(out_dir, "run_ssgsea.txt"), nrows = 2)
  expect_identical(colnames(per_cell)[-1], colnames(obj))
  unlink(out_dir, recursive = TRUE)
})

test_that("several methods are kept side by side in the object", {
  set.seed(1)
  first <- quiet(sc.compute.activity.score(obj, method = "AUCell", metabolism.type = data$gmt, ncores = 1, num.permut = 10))
  both <- quiet(sc.compute.activity.score(first, method = "ssGSEA", metabolism.type = data$gmt, ncores = 1, num.permut = 10))
  expect_setequal(metabolism_methods(both), c("aucell", "ssgsea"))
  expect_equal(metabolism_scores(both, "AUCell"), metabolism_scores(first))
  expect_false(isTRUE(all.equal(metabolism_scores(both, "aucell"), metabolism_scores(both, "ssgsea"))))
  expect_equal(metabolism_scores(both), metabolism_scores(both, "ssGSEA"))
  expect_error(metabolism_scores(both, "vision"), "No scores for method")
})

test_that("the p-values can be skipped", {
  out <- quiet(sc.compute.activity.score(obj, method = "AUCell", metabolism.type = data$gmt, ncores = 1, num.permut = 0))
  expect_named(metabolism_results(out), "score_collapsed_cell_type")
})

test_that("wrong input is refused with a clear message", {
  expect_error(sc.compute.activity.score(obj, method = "nonsense", metabolism.type = data$gmt), "'method' must be one of")
  expect_error(sc.compute.activity.score(obj, method = "AUCell", metabolism.type = "nonsense"), "must be")
  expect_error(metabolism_scores(obj), "no scores")
  broken <- obj
  rownames(broken@meta.data) <- seq_len(ncol(broken))
  expect_error(sc.compute.activity.score(broken, method = "AUCell", metabolism.type = data$gmt), "not valid")
})

test_that("method = 'combined' asks for VISION when it is missing", {
  skip_if(requireNamespace("VISION", quietly = TRUE), "VISION is installed")
  expect_error(sc.compute.activity.score(obj, method = "combined", metabolism.type = data$gmt), "VISION")
})

test_that("the plots are ggplot objects for every normalisation", {
  out <- quiet(sc.compute.activity.score(obj, method = "AUCell", metabolism.type = data$gmt, ncores = 1, num.permut = 0))
  out$group <- data$labels
  sets <- c("PLANTED_SET", "NULL_SET_1", "NULL_SET_2")
  for(norm in c("y", "x", "na", "both")){
    expect_s3_class(DotPlot.metabolism(out, pathway = sets, phenotype = "group", norm = norm), "ggplot")
  }
  expect_s3_class(BoxPlot.metabolism(out, pathway = sets, phenotype = "group", ncol = 2), "ggplot")
  expect_s3_class(DotPlot.metabolism(out, pathway = sets[1], phenotype = "group"), "ggplot")
})
