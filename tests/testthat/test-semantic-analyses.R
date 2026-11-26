data <- synthetic_data(n_genes = 200, n_per_group = 30, fold = 4)
obj <- synthetic_seurat(data)
tables_dir <- file.path(tempdir(), "semantic_tables")
inputs <- vapply(c("AUCell", "ssGSEA"), function(method){
  set.seed(1)
  folder <- file.path(tables_dir, method)
  quiet(sc.compute.activity.score(obj, method = method, metabolism.type = data$gmt, ncores = 1, num.permut = 100,
                                  out.filepath = folder, out.filename = paste0("run_", tolower(method))))
  file.path(folder, paste0("run_", tolower(method), "_final_table_cell_types_pvals.txt"))
}, character(1))

test_that("the combined table has one block of columns per cell type, whatever its name", {
  before <- list.files(tempdir(), recursive = TRUE)
  result <- quiet(semantic_analyses(inputs, overlap_number = 2, nCores = 1, gmtFile = data$gmt, name_similarity = FALSE))
  expect_setequal(list.files(tempdir(), recursive = TRUE), before)

  first_block <- c("alpha_aucell", "alpha_ssgsea", "alpha_pval_permut_aucell", "alpha_pval_permut_ssgsea",
                   "alpha_pval_adj_permut_aucell", "alpha_pval_adj_permut_ssgsea", "alpha_num_significant_methods")
  expect_identical(colnames(result$table)[1:8], c("NAMES", first_block))
  expect_true(all(c("beta cell_1_num_significant_methods", "gamma+_num_significant_methods",
                    "any_cell_type_and_2_methods") %in% colnames(result$table)))
  expect_true("PLANTED_SET" %in% result$pathways)
  expect_true(all(result$pathways %in% result$table$NAMES))
  expect_identical(result$table$NAMES[result$table$any_cell_type_and_2_methods], result$pathways)
  expect_true(all(result$table$alpha_num_significant_methods %in% 0:2))
  expect_false(anyNA(result$table$alpha_aucell))
  expect_false(anyNA(result$table$alpha_pval_adj_permut_ssgsea))
})

test_that("the p-values are adjusted over all gene sets of each table", {
  result <- quiet(semantic_analyses(inputs, overlap_number = 1, nCores = 1, gmtFile = data$gmt, name_similarity = FALSE,
                                    gene_similarity = FALSE))
  table <- as.data.frame(data.table::fread(inputs[["AUCell"]]), check.names = FALSE)
  expected <- stats::p.adjust(table$alpha_pval_permut, "BH")[match(result$table$NAMES, table$Row.names)]
  expect_equal(result$table$alpha_pval_adj_permut_aucell, expected)
})

test_that("the similarity by shared genes is the Jaccard index", {
  result <- quiet(semantic_analyses(inputs, overlap_number = 1, nCores = 1, gmtFile = data$gmt, name_similarity = FALSE))
  jaccard <- result$gene_similarity
  expect_identical(rownames(jaccard), result$pathways)
  expect_equal(unname(diag(jaccard)), rep(1, nrow(jaccard)))
  pair <- result$pathways[1:2]
  expected <- length(intersect(data$sets[[pair[1]]], data$sets[[pair[2]]])) /
    length(union(data$sets[[pair[1]]], data$sets[[pair[2]]]))
  expect_equal(jaccard[pair[1], pair[2]], expected)
})

test_that("the tables and a single PDF are written when a folder is given", {
  out_dir <- file.path(tempdir(), "semantic_out")
  quiet(semantic_analyses(inputs, overlap_number = 1, nCores = 1, gmtFile = data$gmt, out.filepath = out_dir,
                          out.filename = "cmp", name_similarity = FALSE))
  expect_setequal(list.files(out_dir), c("cmp_pvals_2_out_of_3.txt", "cmp_pvals_2_out_of_3_pathways.txt",
                                         "cmp_similarity_matrix_shared_genes.txt", "cmp_similarity_plots.pdf"))
  written <- as.data.frame(data.table::fread(file.path(out_dir, "cmp_pvals_2_out_of_3.txt")), check.names = FALSE)
  expect_true("Name, with comma" %in% written$NAMES || !"Name, with comma" %in% readLines(file.path(out_dir, "cmp_pvals_2_out_of_3_pathways.txt")))
  unlink(out_dir, recursive = TRUE)
})

test_that("the alignment of names gives a square matrix with the gene sets as names", {
  skip_if_not(requireNamespace("pwalign", quietly = TRUE) || requireNamespace("Biostrings", quietly = TRUE))
  result <- quiet(semantic_analyses(inputs, overlap_number = 1, nCores = 1, gmtFile = data$gmt, gene_similarity = FALSE))
  expect_identical(dimnames(result$name_similarity), list(result$pathways, result$pathways))
  expect_equal(result$name_similarity, t(result$name_similarity))
})

test_that("wrong input is refused with a clear message", {
  expect_error(semantic_analyses(inputs, GO_terms = TRUE), "not implemented")
  expect_error(semantic_analyses(c(inputs, file.path(tempdir(), "table_without_method.txt"))), "cannot be read from its file name")
})


test_that("the alignment matrices, the .xlsx copies and the .RData files are written on request", {
  skip_if_not_installed("openxlsx")
  skip_if_not(requireNamespace("pwalign", quietly = TRUE) || requireNamespace("Biostrings", quietly = TRUE))
  out_dir <- file.path(tempdir(), "semantic_all")
  result <- quiet(semantic_analyses(inputs, overlap_number = 1, nCores = 1, gmtFile = data$gmt, out.filepath = out_dir,
                                    out.filename = "cmp", write_xlsx_file = TRUE, write_envir = TRUE))
  tables <- c("cmp_pvals_2_out_of_3", "cmp_similarity_matrix_pairwiseAlignment", "cmp_distance_matrix_pairwiseAlignment",
              "cmp_similarity_matrix_shared_genes")
  expect_setequal(list.files(out_dir), c(paste0(tables, ".txt"), paste0(tables, ".xlsx"), "cmp_pvals_2_out_of_3_pathways.txt",
                                         "cmp_distance_pairwiseAlignment.RData", "cmp_distance_shared_genes.RData",
                                         "cmp_similarity_plots.pdf"))
  written <- as.data.frame(data.table::fread(file.path(out_dir, "cmp_similarity_matrix_pairwiseAlignment.txt")),
                           check.names = FALSE)
  expect_equal(unname(as.matrix(written[, -1])), unname(result$name_similarity))
  unlink(out_dir, recursive = TRUE)
})

unlink(tables_dir, recursive = TRUE)
