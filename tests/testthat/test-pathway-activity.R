data <- synthetic_data()

test_that("the activity equals a plain implementation of Xiao et al. (2019)", {
  for(filtered in c(TRUE, FALSE)){
    for(thresholds in list(c(2, 2), c(5, 3))){
      test <- scMetabCombnR:::.activity_test(data$counts, data$labels, data$sets, n_perm = 0, filtered = filtered,
                                             min_genes = thresholds[1], min_genes_filtered = thresholds[2])
      reference <- reference_activity(data$counts, data$labels, data$sets, filtered = filtered,
                                      min_genes = thresholds[1], min_filtered = thresholds[2])
      expect_equal(test$activity, reference$activity, tolerance = 1e-10)
      expect_equal(names(test$genes_used)[lengths(test$genes_used) > 0], names(reference$matrices))
      expect_equal(lapply(test$genes_used[names(reference$matrices)], sort),
                   lapply(reference$matrices, function(m) sort(rownames(m))))
    }
  }
})

test_that("the permutation p-values equal a plain implementation on the same permutations", {
  n_perm <- 40
  for(filtered in c(TRUE, FALSE)){
    set.seed(42)
    test <- scMetabCombnR:::.activity_test(data$counts, data$labels, data$sets, n_perm = n_perm, filtered = filtered)
    set.seed(42)
    seeds <- sample.int(.Machine$integer.max, n_perm)
    reference <- reference_activity(data$counts, data$labels, data$sets, filtered = filtered)
    for(alternative in c("two.sided", "observed.direction")){
      expect_equal(scMetabCombnR:::.perm_pvalue(test, alternative),
                   reference_pvalues(reference, data$labels, seeds, alternative))
    }
  }
})

test_that("p-values are never zero and at most one", {
  set.seed(1)
  result <- quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 50))
  expect_true(all(result$pvalue >= 2 / 51 - 1e-12))
  expect_true(all(result$pvalue <= 1))
  expect_equal(result$pvalue["PLANTED_SET", "alpha"], 2 / 51)
  expect_true(all(result$padj >= result$pvalue - 1e-12))
  expect_gt(result$zscore["PLANTED_SET", "alpha"], 5)
  expect_lt(result$zscore["PLANTED_SET", "gamma+"], -3)
})

test_that("without a difference the two-sided p-value keeps its level and the one-sided one does not", {
  null <- synthetic_data(n_genes = 400, n_per_group = 50, n_null_sets = 60, fold = 1, seed = 11)
  shuffled <- scMetabCombnR:::.with_seed(3, sample(null$labels))
  set.seed(5)
  test <- scMetabCombnR:::.activity_test(null$counts, shuffled, null$sets, n_perm = 199, filtered = FALSE)
  two_sided <- scMetabCombnR:::.perm_pvalue(test, "two.sided")
  one_sided <- scMetabCombnR:::.perm_pvalue(test, "observed.direction")
  expect_gt(sum(!is.na(two_sided)), 150)
  expect_lt(mean(two_sided < 0.05, na.rm = TRUE), 0.09)
  expect_gt(mean(one_sided < 0.05, na.rm = TRUE), mean(two_sided < 0.05, na.rm = TRUE))
  expect_true(all(one_sided <= two_sided + 1e-12, na.rm = TRUE))
})

test_that("gene sets below the thresholds of Xiao et al. are left out", {
  result <- quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 10))
  expect_false(any(c("ONE_GENE", "ABSENT") %in% rownames(result$activity)))
  expect_true(all(c("PLANTED_SET", "Name, with comma") %in% rownames(result$activity)))
  expect_identical(dimnames(result$activity), dimnames(result$pvalue))
  expect_identical(dimnames(result$activity), dimnames(result$padj))
  expect_equal(colnames(result$activity), data$groups)
  expect_false(anyNA(result$pvalue))
  expect_true(all(lengths(result$genes_used) >= 3))

  small <- c(data$sets, list(FOUR_GENES = rownames(data$counts)[30:33]))
  strict <- quiet(pathway_activity(data$counts, write_gmt(small), label_cells = data$labels, num_perm = 0))
  loose <- quiet(pathway_activity(data$counts, write_gmt(small), label_cells = data$labels, num_perm = 0,
                                  min_genes = 2, min_genes_filtered = 2))
  expect_false("FOUR_GENES" %in% rownames(strict$activity))
  expect_true("FOUR_GENES" %in% rownames(loose$activity))
  expect_named(strict, c("activity", "genes_used"))
})

test_that("the planted gene set is found in the right cell type and direction", {
  set.seed(1)
  result <- quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 200))
  expect_gt(result$activity["PLANTED_SET", "alpha"], 1.3)
  expect_lt(result$activity["PLANTED_SET", "gamma+"], 1)
  expect_lt(result$pvalue["PLANTED_SET", "alpha"], 0.02)
  expect_true(all(abs(result$activity[grep("^NULL_SET", rownames(result$activity)), ] - 1) < 0.15))
})

test_that("dense, sparse and data-frame input give the same result", {
  run <- function(x){set.seed(7); quiet(pathway_activity(x, data$gmt, label_cells = data$labels, num_perm = 20))}
  sparse <- run(data$counts)
  expect_equal(run(as.matrix(data$counts)), sparse)
  expect_equal(run(as.data.frame(as.matrix(data$counts), check.names = FALSE)), sparse)
})

test_that("a Seurat object can be given, with its identities as cell types", {
  obj <- synthetic_seurat(data)
  set.seed(7); from_matrix <- quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 20))
  set.seed(7); from_object <- quiet(pathway_activity(obj, data$gmt, num_perm = 20))
  expect_equal(from_object, from_matrix)
})

test_that("results are reproducible with set.seed and do not depend on the number of cores", {
  skip_on_os("windows")
  run <- function(cores){set.seed(3); quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 30, cores = cores))}
  one <- run(1)
  expect_equal(run(1), one)
  expect_equal(run(2), one)
  set.seed(4)
  other <- quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 30))
  expect_false(identical(other$pvalue, one$pvalue))
})

test_that("the random number stream of the session is advanced only by the draw of the seeds", {
  set.seed(9)
  expected <- {sample.int(.Machine$integer.max, 15); stats::runif(1)}
  set.seed(9)
  quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 15))
  expect_equal(stats::runif(1), expected)
})

test_that("labels can come from a file or from the column names", {
  label_file <- tempfile(fileext = ".txt")
  writeLines(data$labels, label_file)
  set.seed(5); from_vector <- quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 10))
  set.seed(5); from_file <- quiet(pathway_activity(data$counts, data$gmt, label_cells = label_file, num_perm = 10))
  expect_equal(from_file, from_vector)
  relabelled <- data$counts
  colnames(relabelled) <- data$labels
  set.seed(5); from_names <- quiet(pathway_activity(relabelled, data$gmt, num_perm = 10))
  expect_equal(from_names$activity, from_vector$activity)
})

test_that("the activity within samples says how often a result repeats", {
  samples <- paste0("sample", rep(1:4, length.out = ncol(data$counts)))
  result <- quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 0,
                                   sample = samples, min_cells = 10))
  expect_named(result$by_sample, c("activity", "n_samples", "n_same_direction"))
  expect_length(result$by_sample$activity, 4)
  expect_identical(dimnames(result$by_sample$n_samples), dimnames(result$activity))
  expect_equal(unname(result$by_sample$n_samples["PLANTED_SET", ]), rep(4, 3))
  expect_equal(unname(result$by_sample$n_same_direction["PLANTED_SET", ]), rep(4, 3))
  expect_true(all(result$by_sample$n_same_direction <= result$by_sample$n_samples))
  expect_error(quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 0,
                                      sample = samples[-1])), "one value per cell")
})

test_that("the former name still works", {
  set.seed(6); new_name <- quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 10))
  set.seed(6); old_name <- quiet(locasale_gsea_funct(data$counts, data$gmt, label_cells = data$labels, num_perm = 10))
  expect_equal(old_name, new_name)
})

test_that("wrong input is refused with a clear message", {
  expect_error(quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels[-1], num_perm = 5)), "cell labels")
  with_na <- as.matrix(data$counts)
  with_na[1, 1] <- NA
  expect_error(quiet(pathway_activity(with_na, data$gmt, label_cells = data$labels, num_perm = 5)), "Missing values")
  expect_error(scMetabCombnR:::.activity_test(data$counts, data$labels, unname(data$sets)), "unique names")
  expect_error(pathway_activity(data$counts, data$gmt, label_cells = data$labels, alternative = "greater"), "should be one of")
})

test_that("files are written only when an output folder is given, and the working directory stays", {
  before <- list.files(tempdir(), recursive = TRUE)
  wd <- getwd()
  quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 5))
  expect_identical(getwd(), wd)
  expect_setequal(list.files(tempdir(), recursive = TRUE), before)

  out <- file.path(tempdir(), "activity_out")
  here <- list.files(wd, all.files = TRUE)
  devices <- grDevices::dev.list()
  result <- quiet(pathway_activity(data$counts, data$gmt, outDir = out, out.filename = "run", label_cells = data$labels, num_perm = 5))
  expect_identical(getwd(), wd)
  expect_setequal(list.files(wd, all.files = TRUE), here)
  expect_identical(grDevices::dev.list(), devices)
  widget_files <- "run_pathway_activity_heatmap_files"
  expect_setequal(setdiff(list.files(out), widget_files),
                  c("run_pathway_activity_empirical_dist.tsv", "run_pathway_activity_pvalue.tsv",
                    "run_pathway_activity_padj.tsv", "run_pathway_activity_zscore.tsv",
                    "run_pathway_activity_heatmap.pdf", "run_pathway_global_activity_violinplot.pdf",
                    "run_pathway_global_activity_barplots.pdf",
                    if(requireNamespace("iheatmapr", quietly = TRUE)) "run_pathway_activity_heatmap.html"))
  if(nzchar(Sys.which("pandoc"))){expect_false(dir.exists(file.path(out, widget_files)))}
  written <- utils::read.delim(file.path(out, "run_pathway_activity_empirical_dist.tsv"), row.names = 1, check.names = FALSE)
  expect_equal(as.matrix(written), result$activity, tolerance = 1e-8)
  unlink(out, recursive = TRUE)
})

test_that("the tables per sample, the .xlsx table and the .RData file are written on request", {
  skip_if_not_installed("openxlsx")
  out <- file.path(tempdir(), "activity_all")
  samples <- paste0("sample", rep(1:4, length.out = ncol(data$counts)))
  result <- quiet(pathway_activity(data$counts, data$gmt, outDir = out, out.filename = "run", label_cells = data$labels,
                                   num_perm = 5, write_excel = TRUE, write_envir = TRUE, sample = samples, min_cells = 10,
                                   plots = FALSE))
  expect_setequal(list.files(out), c("run_pathway_activity_empirical_dist.tsv", "run_pathway_activity_pvalue.tsv",
                                     "run_pathway_activity_padj.tsv", "run_pathway_activity_zscore.tsv",
                                     "run_pathway_activity_n_samples.tsv", "run_pathway_activity_n_same_direction.tsv",
                                     "run_final_table.xlsx", "scRNA_pathway_activity.RData"))
  for(table in c("n_samples", "n_same_direction")){
    written <- utils::read.delim(file.path(out, paste0("run_pathway_activity_", table, ".tsv")), row.names = 1,
                                 check.names = FALSE)
    expect_equal(as.matrix(written), result$by_sample[[table]])
  }
  sheet <- openxlsx::read.xlsx(file.path(out, "run_final_table.xlsx"), rowNames = TRUE, sep.names = " ")
  expect_setequal(colnames(sheet), c(data$groups, paste0(data$groups, "_pval_permut"), paste0(data$groups, "_padj")))
  expect_equal(sheet[rownames(result$activity), "alpha"], unname(result$activity[, "alpha"]), tolerance = 1e-8)
  unlink(out, recursive = TRUE)
})

test_that("the sample can be the name of a metadata column of a Seurat object", {
  seurat <- synthetic_seurat(data)
  seurat$donor <- paste0("sample", rep(1:4, length.out = ncol(seurat)))
  set.seed(1)
  from_object <- quiet(pathway_activity(seurat, data$gmt, num_perm = 5, sample = "donor", min_cells = 10))
  set.seed(1)
  from_matrix <- quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 5,
                                        sample = seurat$donor, min_cells = 10))
  expect_equal(from_object$activity, from_matrix$activity)
  expect_equal(from_object$by_sample$n_same_direction, from_matrix$by_sample$n_same_direction)
  expect_error(quiet(pathway_activity(seurat, data$gmt, num_perm = 0, sample = "not_a_column")), "sample")
})

test_that("gene sets can be given as a named list or as a keyword", {
  before <- list.files(tempdir(), recursive = TRUE)
  from_list <- quiet(pathway_activity(data$counts, data$sets, label_cells = data$labels, num_perm = 0))
  from_file <- quiet(pathway_activity(data$counts, data$gmt, label_cells = data$labels, num_perm = 0))
  expect_equal(from_list$activity, from_file$activity)
  expect_setequal(list.files(tempdir(), recursive = TRUE), before)
  expect_error(pathway_activity(data$counts, "KEGG", label_cells = data$labels), "no longer distributed")
})
