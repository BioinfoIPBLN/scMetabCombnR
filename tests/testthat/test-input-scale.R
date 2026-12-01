data <- synthetic_data()
counts <- as.matrix(data$counts)
logged <- log1p(t(t(counts) / colSums(counts)) * 1e4)
per_million <- t(t(counts) / colSums(counts)) * 1e6

with_values <- function(values){
  obj <- SeuratObject::CreateSeuratObject(counts = methods::as(values, "CsparseMatrix"))
  SeuratObject::Idents(obj) <- data$labels
  obj
}
about_scale <- function(expr) grep("log-transformed", caught_warnings(expr), value = TRUE)

test_that("sc.compute.activity.score warns when the values look log-transformed", {
  score <- function(values){
    sc.compute.activity.score(with_values(values), method = "AUCell", metabolism.type = data$gmt, ncores = 1,
                              num.permut = 0)
  }
  expect_length(about_scale(score(logged)), 1)
  expect_length(about_scale(score(counts)), 0)
  expect_length(about_scale(score(per_million)), 0)
})

test_that("sc.normalize warns when the values look log-transformed", {
  expect_length(about_scale(sc.normalize(with_values(logged), method = "library_size")), 1)
  expect_length(about_scale(sc.normalize(with_values(counts), method = "library_size")), 0)
  expect_length(about_scale(sc.normalize(with_values(per_million), method = "library_size")), 0)
})

test_that("pathway_activity warns when the values look log-transformed", {
  normalised <- quiet(sc.normalize(with_values(counts), method = "library_size"))
  activity <- function(values) pathway_activity(values, data$gmt, label_cells = data$labels, num_perm = 10, plots = FALSE)
  expect_length(about_scale(activity(logged)), 1)
  expect_length(about_scale(activity(normalised)), 0)
  expect_length(about_scale(activity(data$counts)), 0)
})

test_that("pathway_heterogeneity warns when the values look log-transformed", {
  skip_if_not_installed("fgsea")
  heterogeneity <- function(values) pathway_heterogeneity(values, data$gmt, label_cells = data$labels)
  expect_length(about_scale(heterogeneity(logged)), 1)
  expect_length(about_scale(heterogeneity(per_million)), 0)
  expect_length(about_scale(heterogeneity(data$counts)), 0)
})

test_that("the warning names what was found and what is expected", {
  message <- about_scale(sc.normalize(with_values(logged), method = "library_size"))
  expect_match(message, "whole numbers")
  expect_match(message, sprintf("%.1f", max(logged)), fixed = TRUE)
  expect_match(message, "counts")
})
