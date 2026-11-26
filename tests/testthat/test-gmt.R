test_that("gmtPathways reads names and genes", {
  sets <- list(A_SET = c("G1", "G2", "G3"), "B set" = c("G2", "G9"))
  expect_equal(gmtPathways(write_gmt(sets)), sets)
})

test_that("num_of_pathways counts the gene sets that contain each gene", {
  sets <- list(A = c("G1", "G2", "G3"), B = c("G2", "G3", "G4"), C = c("G3", "G7"))
  counts <- num_of_pathways(write_gmt(sets), c("G1", "G2", "G3", "G4", "G5"))
  expect_equal(sort(rownames(counts)), c("G1", "G2", "G3", "G4"))
  expect_equal(counts[c("G1", "G2", "G3", "G4"), "num"], c(1, 2, 3, 1))
})

test_that("the bundled gene sets are found and other choices are refused", {
  kegg <- gmtPathways(scMetabCombnR:::.resolve_gmt("KEGG"))
  reactome <- gmtPathways(scMetabCombnR:::.resolve_gmt("REACTOME"))
  expect_length(kegg, 85)
  expect_length(reactome, 82)
  expect_false(anyDuplicated(names(kegg)) > 0)
  expect_error(scMetabCombnR:::.resolve_gmt("CP"), "not bundled")
  expect_error(scMetabCombnR:::.resolve_gmt("something"), "must be")
  expect_error(scMetabCombnR:::.resolve_gmt(file.path(tempdir(), "missing_file.gmt")), "not found")
})
