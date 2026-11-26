data <- synthetic_data(n_genes = 200, n_per_group = 30)
obj <- synthetic_seurat(data)
tables <- c("score_collapsed_cell_type", "effect_size", "zscore", "pvals", "padj")

test_that("scores and the tables per cell type are stored in the object", {
  wd <- getwd()
  global_before <- ls(globalenv(), all.names = TRUE)
  options_before <- options()
  files_before <- list.files(tempdir(), recursive = TRUE)
  set.seed(1)
  out <- quiet(sc.compute.activity.score(obj, metabolism.type = data$gmt, ncores = 1, num.permut = 30))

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
  expect_named(results, tables)
  for(table in tables){
    expect_identical(dimnames(results[[table]]), dimnames(results$score_collapsed_cell_type))
  }
  expect_identical(colnames(results$score_collapsed_cell_type), data$groups)
  manual <- sapply(data$groups, function(g) rowMeans(scores[, data$labels == g, drop = FALSE]))
  expect_equal(as.matrix(results$score_collapsed_cell_type), manual, tolerance = 1e-12)
  expect_false(anyNA(results$pvals))
  expect_true(all(unlist(results$pvals) >= 2 / 31 - 1e-12 & unlist(results$pvals) <= 1))
  expect_true(all(as.matrix(results$padj) >= as.matrix(results$pvals) - 1e-12))
  expect_gt(results$effect_size["PLANTED_SET", "alpha"], 2)
  expect_identical(top_gene_sets(out, n = 1), "PLANTED_SET")
  expect_identical(top_gene_sets(out, n = 1, cell_type = "alpha"), "PLANTED_SET")
})

test_that("gene sets outside the range of detected genes are not scored", {
  out <- quiet(sc.compute.activity.score(obj, metabolism.type = data$gmt, ncores = 1, num.permut = 0))
  sets <- metabolism_gene_sets(out)
  expect_identical(sets$gene_set, names(data$sets))
  expect_identical(sets$kept, !names(data$sets) %in% c("ONE_GENE", "ABSENT"))
  expect_equal(sets$n_detected[sets$gene_set == "ABSENT"], 0)
  expect_setequal(rownames(metabolism_scores(out)), sets$gene_set[sets$kept])
  expect_named(metabolism_results(out), c("score_collapsed_cell_type", "effect_size", "zscore"))

  narrow <- quiet(sc.compute.activity.score(obj, metabolism.type = data$gmt, ncores = 1, num.permut = 0,
                                            min.genes = 1, max.genes = 5))
  expect_identical(rownames(metabolism_scores(narrow)), "ONE_GENE")
  expect_error(quiet(sc.compute.activity.score(obj, metabolism.type = data$gmt, ncores = 1, min.genes = 50)),
               "No gene set has between")
})

test_that("each method is tested on its own scores", {
  set.seed(1)
  out <- quiet(sc.compute.activity.score(obj, method = c("ssGSEA", "aucell"), metabolism.type = data$gmt, ncores = 1,
                                         num.permut = 50))
  expect_setequal(metabolism_methods(out), c("aucell", "ssgsea"))
  expect_false(isTRUE(all.equal(metabolism_results(out, "aucell")$zscore, metabolism_results(out, "ssgsea")$zscore)))
  expect_false(isTRUE(all.equal(metabolism_scores(out, "aucell"), metabolism_scores(out, "ssgsea"))))
  expect_equal(metabolism_scores(out), metabolism_scores(out, "ssGSEA"))
  expect_error(metabolism_scores(out, "vision"), "No scores for method")

  combined <- combine_methods(out)
  expect_identical(nrow(combined), nrow(metabolism_scores(out)) * length(data$groups))
  expect_true(all(c("gene_set", "cell_type", "mean_aucell", "effect_size_aucell", "zscore_aucell", "pval_aucell",
                    "padj_aucell", "mean_ssgsea", "n_methods", "n_significant", "same_direction",
                    "median_effect_size") %in% colnames(combined)))
  planted <- combined[combined$gene_set == "PLANTED_SET" & combined$cell_type == "alpha", ]
  expect_identical(planted$n_methods, 2)
  expect_true(planted$same_direction)
  expect_gt(planted$median_effect_size, 2)
  expect_true(all(combined$n_significant <= combined$n_methods))
  expect_identical(colnames(combine_methods(out, methods = "AUCell"))[3], "mean_aucell")
})

test_that("methods from separate calls are kept side by side", {
  set.seed(1)
  first <- quiet(sc.compute.activity.score(obj, method = "AUCell", metabolism.type = data$gmt, ncores = 1, num.permut = 10))
  both <- quiet(sc.compute.activity.score(first, method = "ssGSEA", metabolism.type = data$gmt, ncores = 1, num.permut = 10))
  expect_setequal(metabolism_methods(both), c("aucell", "ssgsea"))
  expect_equal(metabolism_scores(both, "AUCell"), metabolism_scores(first))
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
  expect_true(all(c("Row.names", data$groups, paste0(data$groups, "_pval_permut"), paste0(data$groups, "_padj"),
                    paste0(data$groups, "_effect_size"), paste0(data$groups, "_zscore")) %in% colnames(final)))
  expect_true("Name, with comma" %in% final$Row.names)
  expect_equal(final[match("PLANTED_SET", final$Row.names), "alpha_effect_size"],
               results$effect_size["PLANTED_SET", "alpha"], tolerance = 1e-10)
  per_cell <- data.table::fread(file.path(out_dir, "run_ssgsea.txt"), nrows = 2)
  expect_identical(colnames(per_cell)[-1], colnames(obj))
  unlink(out_dir, recursive = TRUE)

  set.seed(1)
  quiet(sc.compute.activity.score(obj, method = c("AUCell", "ssGSEA"), metabolism.type = data$gmt, ncores = 1,
                                  num.permut = 5, out.filepath = out_dir, out.filename = "run"))
  expect_true(all(c("run_aucell_final_table_cell_types_pvals.txt", "run_ssgsea_final_table_cell_types_pvals.txt") %in%
                    list.files(out_dir)))
  unlink(out_dir, recursive = TRUE)
})

test_that("results are reproducible with set.seed", {
  run <- function(){set.seed(4); metabolism_results(quiet(sc.compute.activity.score(obj, method = "ssGSEA", metabolism.type = data$gmt, ncores = 1, num.permut = 25)))}
  expect_equal(run(), run())
})

test_that("wrong input is refused with a clear message", {
  expect_error(sc.compute.activity.score(obj, method = "nonsense", metabolism.type = data$gmt), "'method' must be")
  expect_error(sc.compute.activity.score(obj, method = "AUCell", metabolism.type = "nonsense"), "must be")
  expect_error(metabolism_scores(obj), "no scores")
  broken <- obj
  rownames(broken@meta.data) <- seq_len(ncol(broken))
  expect_error(sc.compute.activity.score(broken, method = "AUCell", metabolism.type = data$gmt), "not valid")
  repeated <- write_gmt(c(data$sets[1:2], data$sets[1]))
  expect_error(quiet(sc.compute.activity.score(obj, metabolism.type = repeated)), "repeated gene-set names")
})

test_that("method = 'combined' asks for VISION when it is missing", {
  skip_if(requireNamespace("VISION", quietly = TRUE), "VISION is installed")
  expect_error(sc.compute.activity.score(obj, method = "combined", metabolism.type = data$gmt), "VISION")
})

test_that("method = 'combined' runs VISION and AUCell", {
  skip_if_not_installed("VISION")
  out <- quiet(sc.compute.activity.score(obj, method = "combined", metabolism.type = data$gmt, ncores = 1, num.permut = 10))
  expect_setequal(metabolism_methods(out), c("vision", "aucell"))
  expect_equal(metabolism_scores(out, "VISION"),
               reference_vision(data$counts, data$sets[rownames(metabolism_scores(out, "VISION"))]), tolerance = 1e-10)
  expect_gt(metabolism_results(out, "VISION")$effect_size["PLANTED_SET", "alpha"], 2)
  planted <- combine_methods(out)
  planted <- planted[planted$gene_set == "PLANTED_SET" & planted$cell_type == "alpha", ]
  expect_identical(planted$n_methods, 2)
  expect_true(planted$same_direction)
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

test_that("the detected-genes diagnostic finds a score that follows the number of detected genes", {
  out <- quiet(sc.compute.activity.score(obj, method = "AUCell", metabolism.type = data$gmt, ncores = 1, num.permut = 0))
  detected <- Matrix::colSums(data$counts > 0)
  custom <- rbind(FOLLOWS_DEPTH = detected + stats::rnorm(length(detected), sd = 0.5),
                  INDEPENDENT = scMetabCombnR:::.with_seed(1, stats::rnorm(length(detected))))
  colnames(custom) <- colnames(out)
  out <- save_results(out, custom, name = "custom")
  diagnostic <- score_diagnostics(out, method = "custom")
  expect_identical(diagnostic$gene_set, c("FOLLOWS_DEPTH", "INDEPENDENT"))
  expect_gt(diagnostic$cor_detected[1], 0.9)
  expect_gt(diagnostic$cor_detected_within[1], 0.9)
  expect_lt(abs(diagnostic$cor_detected[2]), 0.3)
  expect_equal(unname(attr(diagnostic, "detected_genes")), unname(detected))
  expect_true(all(c("gene_set", "cor_detected", "cor_detected_within", "n_detected") %in%
                    colnames(score_diagnostics(out, method = "aucell"))))
})
