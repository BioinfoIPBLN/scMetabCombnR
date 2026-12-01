test_that("the copied helpers and the old alias are not exported and stay in the package", {
  namespace <- readLines(system.file("NAMESPACE", package = "scMetabCombnR"))
  exported <- sub("^export\\((.*)\\)$", "\\1", grep("^export\\(", namespace, value = TRUE))
  internal <- c("alra", "choose_k", "randomized.svd", "normalize_data", "estimateSizeFactorsForMatrix",
                "num_of_pathways", "locasale_gsea_funct")
  expect_length(intersect(internal, exported), 0)
  expect_true(all(c("sc.impute", "sc.compute.activity.score", "pathway_activity", "gmtPathways") %in% exported))
  expect_true(all(vapply(internal, exists, logical(1), envir = asNamespace("scMetabCombnR"), inherits = FALSE)))
})

test_that("the citation file names the package and the two papers it builds on", {
  file <- system.file("CITATION", package = "scMetabCombnR")
  expect_true(nzchar(file))
  entries <- utils::readCitationFile(file, meta = list(Version = "9.9.9", Encoding = "UTF-8"))
  expect_length(entries, 3)
  expect_match(format(entries[1], style = "text"), "9.9.9", fixed = TRUE)
  expect_setequal(unlist(lapply(entries, function(entry) entry$doi)),
                  c("10.1038/s41467-019-11738-0", "10.1158/2159-8290.CD-21-0316"))
})
