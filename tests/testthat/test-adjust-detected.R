adjust_data <- function(){
  data <- synthetic_scores(n_sets = 12, samples_per_condition = 4, cells_per_sample = 80)
  cells <- data$cells
  detected <- scMetabCombnR:::.with_seed(5, {
    round(1500 + 500 * (cells$condition == "treated") + stats::rnorm(nrow(cells), sd = 300))
  })
  scores <- data$scores
  scores["SET_4", ] <- scores["SET_4", ] + 0.004 * detected
  scores["SET_1", ] <- scores["SET_1", ] + 0.002 * detected
  list(scores = scores, cells = cells, detected = detected)
}
input <- adjust_data()
scores <- input$scores
cells <- input$cells
detected <- input$detected
contrast <- function(values = scores, ...){
  quiet(condition_contrast(values, condition = cells$condition, sample = cells$sample, cell_type = cells$cell_type, ...))
}
row_of <- function(table, set, type = "typeA") table[table$gene_set == set & table$cell_type == type, ]

test_that("a difference that only follows the detected genes goes away with the adjustment and a real one stays", {
  plain <- contrast()
  adjusted <- contrast(adjust_detected = TRUE, detected = detected)

  expect_gt(row_of(plain, "SET_4")$difference, 1.5)
  expect_lt(row_of(plain, "SET_4")$padj, 0.05)
  expect_lt(abs(row_of(adjusted, "SET_4")$difference), 0.35)
  expect_lt(abs(row_of(adjusted, "SET_4")$t), abs(row_of(plain, "SET_4")$t) / 4)
  expect_equal(row_of(adjusted, "SET_4")$slope_detected, 0.004, tolerance = 0.15)

  expect_gt(row_of(plain, "SET_1")$difference, 2)
  expect_equal(row_of(adjusted, "SET_1")$difference, 1.5, tolerance = 0.2)
  expect_lt(row_of(adjusted, "SET_1")$padj, 0.05)

  expect_null(attr(plain, "adjusted"))
  expect_identical(attr(adjusted, "adjusted"), "detected genes")
  expect_identical(setdiff(colnames(adjusted), colnames(plain)),
                   c("slope_detected", "detected_control", "detected_treated"))
  expect_equal(row_of(adjusted, "SET_4")$detected_treated - row_of(adjusted, "SET_4")$detected_control, 500,
               tolerance = 0.1)
})

test_that("the adjustment is that of a linear model with one intercept per sample", {
  manual <- scores
  slopes <- matrix(NA_real_, nrow(scores), 2, dimnames = list(rownames(scores), c("typeA", "typeB")))
  for(type in colnames(slopes)){
    use <- cells$cell_type == type
    for(set in rownames(scores)){
      fit <- stats::lm(y ~ 0 + sample + detected,
                       data.frame(y = scores[set, use], sample = cells$sample[use], detected = detected[use]))
      slopes[set, type] <- stats::coef(fit)[["detected"]]
    }
    manual[, use] <- scores[, use] - outer(slopes[, type], detected[use] - mean(detected[use]))
  }

  reference <- contrast(manual)
  adjusted <- contrast(adjust_detected = TRUE, detected = detected)
  expect_equal(adjusted[, colnames(reference)], reference, ignore_attr = TRUE)
  expect_equal(adjusted$slope_detected, unname(slopes[cbind(adjusted$gene_set, adjusted$cell_type)]))

  reference_paired <- contrast(manual, block = cells$donor)
  adjusted_paired <- contrast(adjust_detected = TRUE, detected = detected, block = cells$donor)
  expect_equal(adjusted_paired[, colnames(reference_paired)], reference_paired, ignore_attr = TRUE)
})

test_that("cells with the same number of detected genes leave the result as it is", {
  plain <- contrast()
  constant <- contrast(adjust_detected = TRUE, detected = rep(1000, ncol(scores)))
  expect_equal(constant[, colnames(plain)], plain, ignore_attr = TRUE)
  expect_true(all(constant$slope_detected == 0))
})

test_that("the detected genes come from the counts of the object, a metadata column or a vector", {
  design <- synthetic_design_counts()
  metadata <- design$cells[, c("cell_type", "sample", "condition", "donor")]
  rownames(metadata) <- colnames(design$counts)
  seurat <- SeuratObject::CreateSeuratObject(design$counts, meta.data = metadata)
  SeuratObject::Idents(seurat) <- design$cells$cell_type
  seurat <- quiet(sc.compute.activity.score(seurat, method = "AUCell", metabolism.type = design$sets, ncores = 1,
                                            num.permut = 0))
  counted <- unname(Matrix::colSums(design$counts > 0))

  from_object <- quiet(condition_contrast(seurat, condition = "condition", sample = "sample", adjust_detected = TRUE))
  from_vector <- quiet(condition_contrast(seurat, condition = "condition", sample = "sample", adjust_detected = TRUE,
                                          detected = counted))
  expect_equal(from_object, from_vector)
  expect_false(isTRUE(all.equal(from_object$difference,
                                quiet(condition_contrast(seurat, condition = "condition", sample = "sample"))$difference)))

  seurat$my_detected <- counted
  expect_equal(quiet(condition_contrast(seurat, condition = "condition", sample = "sample", adjust_detected = TRUE,
                                        detected = "my_detected")), from_vector)

  score_matrix <- metabolism_scores(seurat)
  expect_equal(quiet(condition_contrast(score_matrix, condition = design$cells$condition, sample = design$cells$sample,
                                        cell_type = design$cells$cell_type, adjust_detected = TRUE,
                                        detected = counted)), from_vector)
  expect_error(condition_contrast(score_matrix, condition = design$cells$condition, sample = design$cells$sample,
                                  cell_type = design$cells$cell_type, adjust_detected = TRUE), "detected")
  expect_error(condition_contrast(score_matrix, condition = design$cells$condition, sample = design$cells$sample,
                                  cell_type = design$cells$cell_type, adjust_detected = TRUE,
                                  detected = counted[-1]), "one value per cell")
})
