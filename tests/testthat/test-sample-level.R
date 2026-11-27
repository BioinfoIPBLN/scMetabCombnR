scores_data <- synthetic_scores()
scores <- scores_data$scores
cells <- scores_data$cells

test_that("a difference between conditions is found with samples as the unit", {
  result <- quiet(condition_contrast(scores, condition = cells$condition, sample = cells$sample,
                                     cell_type = cells$cell_type))
  expect_identical(colnames(result), c("cell_type", "gene_set", "mean_control", "mean_treated", "difference", "t",
                                       "p_value", "padj", "n_control", "n_treated"))
  expect_identical(nrow(result), nrow(scores) * 2L)
  expect_identical(attr(result, "comparison"), "treated minus control")
  expect_true(all(result$n_control == 3 & result$n_treated == 3))

  in_a <- result[result$cell_type == "typeA", ]
  planted <- in_a[in_a$gene_set == "SET_1", ]
  expect_gt(planted$difference, 1)
  expect_lt(planted$padj, 0.05)
  expect_identical(in_a$gene_set[which.min(in_a$p_value)], "SET_1")
  expect_equal(planted$difference, planted$mean_treated - planted$mean_control)
  expect_equal(in_a$padj, stats::p.adjust(in_a$p_value, "BH"))
  expect_gt(result$padj[result$cell_type == "typeB" & result$gene_set == "SET_1"], 0.05)
})

test_that("a difference between samples is not taken for a difference between conditions", {
  cell_level <- scMetabCombnR:::.score_test(scores[, cells$cell_type == "typeA"],
                                            cells$condition[cells$cell_type == "typeA"], n_perm = 0)
  expect_gt(abs(cell_level$z["SET_2", "treated"]), 4)

  result <- quiet(condition_contrast(scores, condition = cells$condition, sample = cells$sample,
                                     cell_type = cells$cell_type))
  expect_gt(result$p_value[result$cell_type == "typeA" & result$gene_set == "SET_2"], 0.05)
  null_sets <- result[!result$gene_set %in% c("SET_1", "SET_2"), ]
  expect_lt(mean(null_sets$p_value < 0.05), 0.15)
})

test_that("the reference level and a paired design can be chosen", {
  swapped <- quiet(condition_contrast(scores, condition = cells$condition, sample = cells$sample,
                                      cell_type = cells$cell_type, reference = "treated"))
  expect_identical(attr(swapped, "comparison"), "control minus treated")
  expect_lt(swapped$difference[swapped$cell_type == "typeA" & swapped$gene_set == "SET_1"], -1)

  paired <- quiet(condition_contrast(scores, condition = cells$condition, sample = cells$sample,
                                     cell_type = cells$cell_type, block = cells$donor))
  expect_lt(paired$padj[paired$cell_type == "typeA" & paired$gene_set == "SET_1"], 0.05)
  expect_identical(nrow(paired), nrow(scores) * 2L)
})

test_that("cell types without enough samples are skipped and reported", {
  result <- quiet(condition_contrast(scores, condition = cells$condition, sample = cells$sample,
                                     cell_type = cells$cell_type, min_cells = 81))
  expect_identical(nrow(result), 0L)
  expect_named(attr(result, "skipped"), c("typeA", "typeB"))

  keep <- !(cells$cell_type == "typeB" & cells$sample %in% c("sample1", "sample2"))
  partial <- quiet(condition_contrast(scores[, keep], condition = cells$condition[keep], sample = cells$sample[keep],
                                      cell_type = cells$cell_type[keep]))
  expect_identical(unique(partial$cell_type), "typeA")
  expect_named(attr(partial, "skipped"), "typeB")
})

test_that("wrong designs are refused with a clear message", {
  three <- rep(c("a", "b", "c"), length.out = ncol(scores))
  expect_error(condition_contrast(scores, condition = three, sample = cells$sample, cell_type = cells$cell_type),
               "exactly two levels")
  expect_error(condition_contrast(scores, condition = cells$condition, sample = cells$donor, cell_type = cells$cell_type),
               "Every sample has to belong to one condition")
  expect_error(condition_contrast(scores, condition = cells$condition, sample = cells$sample), "one value per cell")
  expect_error(condition_contrast(scores, condition = cells$condition, sample = cells$sample,
                                  cell_type = cells$cell_type, reference = "other"), "not a level")
})

test_that("effects between cell types come with their consistency over samples", {
  effects <- cell_type_effects(scores, sample = cells$sample, cell_type = cells$cell_type)
  expect_identical(colnames(effects), c("cell_type", "gene_set", "mean", "mean_other", "effect_size", "n_samples",
                                        "n_same_direction", "mean_difference_samples"))
  planted <- effects[effects$cell_type == "typeA" & effects$gene_set == "SET_3", ]
  expect_gt(planted$effect_size, 0.5)
  expect_identical(planted$n_samples, 6)
  expect_identical(planted$n_same_direction, 6)
  in_a <- cells$cell_type == "typeA"
  expect_equal(planted$mean, mean(scores["SET_3", in_a]))
  expect_equal(planted$mean_other, mean(scores["SET_3", !in_a]))
  per_sample <- vapply(unique(cells$sample), function(s){
    mean(scores["SET_3", in_a & cells$sample == s]) - mean(scores["SET_3", !in_a & cells$sample == s])
  }, numeric(1))
  expect_equal(planted$mean_difference_samples, mean(per_sample))
  expect_true(all(effects$n_same_direction <= effects$n_samples))

  without <- cell_type_effects(scores, cell_type = cells$cell_type)
  expect_identical(colnames(without), c("cell_type", "gene_set", "mean", "mean_other", "effect_size"))
  expect_equal(without$effect_size, effects$effect_size)
})

test_that("the functions take the scores and the metadata from a Seurat object", {
  data <- synthetic_data(n_genes = 200, n_per_group = 60)
  obj <- synthetic_seurat(data)
  obj$sample <- paste0("sample", rep(1:6, length.out = ncol(obj)))
  obj$condition <- ifelse(obj$sample %in% paste0("sample", 1:3), "control", "treated")
  obj <- quiet(sc.compute.activity.score(obj, metabolism.type = data$gmt, ncores = 1, num.permut = 0))

  contrast <- quiet(condition_contrast(obj, condition = "condition", sample = "sample", min_cells = 5))
  expect_setequal(unique(contrast$cell_type), data$groups)
  expect_lt(mean(contrast$padj < 0.05, na.rm = TRUE), 0.1)
  effects <- cell_type_effects(obj, sample = "sample", min_cells = 5)
  planted <- effects[effects$cell_type == "alpha" & effects$gene_set == "PLANTED_SET", ]
  expect_identical(planted$n_same_direction, 6)
  expect_error(condition_contrast(obj, condition = "missing_column", sample = "sample"), "not a column")
})

design <- synthetic_design_counts()

test_that("the gene-set test on summed counts finds the planted difference and its direction", {
  before <- list.files(tempdir(), recursive = TRUE)
  result <- quiet(pseudobulk_contrast(design$counts, design$sets, condition = design$cells$condition,
                                      sample = design$cells$sample, cell_type = design$cells$cell_type))
  expect_setequal(list.files(tempdir(), recursive = TRUE), before)
  expect_identical(colnames(result), c("cell_type", "gene_set", "n_genes", "direction", "mean_logFC", "p_value", "padj",
                                       "p_value_mixed", "padj_mixed", "n_control", "n_treated"))
  expect_identical(attr(result, "comparison"), "treated minus control")
  expect_identical(nrow(result), 2L * length(design$sets))
  expect_true(all(result$n_control == 3 & result$n_treated == 3))

  in_a <- result[result$cell_type == "typeA", ]
  expect_identical(in_a$gene_set[1], "SET_1")
  expect_identical(in_a$direction[1], "up")
  expect_lt(in_a$padj[1], 0.05)
  expect_gt(in_a$mean_logFC[1], 0.8)
  expect_false(is.unsorted(in_a$p_value))
  expect_equal(in_a$padj, stats::p.adjust(in_a$p_value, "BH"))
  expect_true(all(result$padj[result$cell_type == "typeB"] > 0.05))
  expect_true(all(result$padj[result$gene_set == "SET_2"] > 0.05))
})

test_that("the summed-count test takes the reference, a paired design, objects and metadata columns", {
  swapped <- quiet(pseudobulk_contrast(design$counts, design$sets, condition = design$cells$condition,
                                       sample = design$cells$sample, cell_type = design$cells$cell_type,
                                       reference = "treated"))
  planted <- swapped[swapped$cell_type == "typeA" & swapped$gene_set == "SET_1", ]
  expect_identical(planted$direction, "down")
  expect_lt(planted$mean_logFC, -0.8)

  paired <- quiet(pseudobulk_contrast(design$counts, design$sets, condition = design$cells$condition,
                                      sample = design$cells$sample, cell_type = design$cells$cell_type,
                                      block = design$cells$donor))
  expect_lt(paired$padj[paired$cell_type == "typeA" & paired$gene_set == "SET_1"], 0.05)

  from_matrix <- quiet(pseudobulk_contrast(design$counts, design$sets, condition = design$cells$condition,
                                           sample = design$cells$sample, cell_type = design$cells$cell_type))
  metadata <- design$cells[, c("cell_type", "sample", "condition", "donor")]
  rownames(metadata) <- colnames(design$counts)
  seurat <- SeuratObject::CreateSeuratObject(design$counts, meta.data = metadata)
  SeuratObject::Idents(seurat) <- design$cells$cell_type
  expect_equal(quiet(pseudobulk_contrast(seurat, write_gmt(design$sets), condition = "condition", sample = "sample")),
               from_matrix)
  skip_if_not_installed("SingleCellExperiment")
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = design$counts), colData = metadata)
  expect_equal(quiet(pseudobulk_contrast(sce, design$sets, condition = "condition", sample = "sample",
                                         cell_type = "cell_type")), from_matrix)
})

test_that("the summed-count test refuses normalised values and reports what it skips", {
  expect_error(pseudobulk_contrast(design$counts / 2, design$sets, condition = design$cells$condition,
                                   sample = design$cells$sample, cell_type = design$cells$cell_type), "raw counts")
  expect_error(pseudobulk_contrast(design$counts, design$sets, condition = design$cells$condition,
                                   sample = design$cells$sample), "'cell_type' needs one value per cell")
  none <- quiet(pseudobulk_contrast(design$counts, design$sets, condition = design$cells$condition,
                                    sample = design$cells$sample, cell_type = design$cells$cell_type, min_cells = 61))
  expect_identical(nrow(none), 0L)
  expect_named(attr(none, "skipped"), c("typeA", "typeB"))
  large_sets <- quiet(pseudobulk_contrast(design$counts, design$sets, condition = design$cells$condition,
                                          sample = design$cells$sample, cell_type = design$cells$cell_type,
                                          min.genes = 21))
  expect_identical(nrow(large_sets), 0L)
  expect_match(attr(large_sets, "skipped")[["typeA"]], "no gene set has between")
})
