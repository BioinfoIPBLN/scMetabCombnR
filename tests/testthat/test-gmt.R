resolve <- scMetabCombnR:::.resolve_gmt

test_that("write_gmt and gmtPathways are the reverse of each other", {
  sets <- list(A_SET = c("G1", "G2", "G3"), "B set" = c("G2", "G9"))
  file <- write_gmt(sets, description = c("first", "second"))
  expect_equal(gmtPathways(file), sets)
  expect_identical(vapply(strsplit(readLines(file), "\t"), `[`, "", 2), c("first", "second"))
  expect_equal(gmtPathways(write_gmt(list(A = c("G1", "G1", NA, "", "G2")))), list(A = c("G1", "G2")))
  nested <- file.path(tempdir(), "new_folder", "sets.gmt")
  expect_identical(write_gmt(sets, nested), nested)
  expect_true(file.exists(nested))
  unlink(dirname(nested), recursive = TRUE)
})

test_that("write_gmt refuses gene sets without usable names", {
  expect_error(write_gmt(list("G1")), "named list")
  expect_error(write_gmt(c(A = "G1")), "named list")
  expect_error(write_gmt(list(A = "G1", A = "G2")), "unique names")
  expect_error(write_gmt(list("A\tB" = "G1")), "tabs")
  expect_error(write_gmt(list(A = "G1", B = "G2"), description = c("a", "b", "c")), "description")
})

test_that("num_of_pathways counts the gene sets that contain each gene", {
  sets <- list(A = c("G1", "G2", "G3"), B = c("G2", "G3", "G4"), C = c("G3", "G7"))
  counts <- num_of_pathways(write_gmt(sets), c("G1", "G2", "G3", "G4", "G5"))
  expect_equal(sort(rownames(counts)), c("G1", "G2", "G3", "G4"))
  expect_equal(counts[c("G1", "G2", "G3", "G4"), "num"], c(1, 2, 3, 1))
})

test_that("the bundled gene sets are found by keyword", {
  bundled <- bundled_gene_sets()
  expect_identical(bundled$keyword, c("REACTOME", "REACTOME_METABOLISM", "HUMAN_GEM"))
  expect_identical(bundled$n_gene_sets, c(82L, 325L, 138L))
  expect_true(all(file.exists(bundled$path)))
  for(keyword in bundled$keyword){
    sets <- gmtPathways(resolve(keyword))
    expect_false(anyDuplicated(names(sets)) > 0)
    expect_true(all(lengths(sets) > 0))
    expect_false(any(grepl("^ENSG[0-9]+$", unlist(sets))))
  }
  expect_true(all(c("HK2", "PFKP", "LDHA") %in% gmtPathways(resolve("HUMAN_GEM"))[["Glycolysis / Gluconeogenesis"]]))
  expect_true(all(c("HK2", "PFKP") %in% gmtPathways(resolve("REACTOME_METABOLISM"))[["Glycolysis"]]))
})

test_that("other choices of gene sets are refused with a clear message", {
  expect_error(resolve("KEGG"), "no longer distributed")
  expect_error(resolve("CP"), "msigdb_gmt")
  expect_error(resolve("something"), "must be")
  expect_error(resolve(c("REACTOME", "HUMAN_GEM")), "must be")
  expect_error(resolve(42), "must be")
  expect_error(resolve(file.path(tempdir(), "missing_file.gmt")), "not found")
})

test_that("msigdb_gmt writes a collection of MSigDB as a GMT file", {
  skip_if_not_installed("msigdbr")
  file <- tryCatch(msigdb_gmt("H"), error = function(e) NULL)
  skip_if(is.null(file), "the MSigDB data are not available")
  hallmark <- gmtPathways(file)
  expect_length(hallmark, 50)
  expect_true(all(c("HK2", "LDHA") %in% hallmark$HALLMARK_GLYCOLYSIS))
  pid <- gmtPathways(msigdb_gmt("C2", "CP:PID"))
  canonical <- gmtPathways(msigdb_gmt("C2", "CP"))
  expect_true(all(startsWith(names(pid), "PID_")))
  expect_true(all(names(pid) %in% names(canonical)))
  expect_true(any(startsWith(names(canonical), "REACTOME_")))
  expect_false(any(lengths(canonical) == 0))
  expect_error(msigdb_gmt("C2", "not_a_subcollection"), "Not a subcollection")

  mouse <- gmtPathways(msigdb_gmt("H", species = "Mus musculus"))
  expect_length(mouse, 50)
  expect_true(all(c("Hk2", "Ldha") %in% mouse$HALLMARK_GLYCOLYSIS))
  native <- tryCatch(msigdb_gmt("MH", species = "Mus musculus", db_species = "MM"), error = function(e) NULL)
  skip_if(is.null(native), "the mouse collections of MSigDB are not available")
  expect_length(gmtPathways(native), 50)
})
