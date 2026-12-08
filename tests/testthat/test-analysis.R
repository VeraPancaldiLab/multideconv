# Keep any Results/ output out of the package tree
withr::local_dir(withr::local_tempdir(), .local_envir = teardown_env())

test_that("get_cell_type_nomenclature returns the vocabulary plus extras", {
  ct <- get_cell_type_nomenclature()
  expect_type(ct, "character")
  expect_true(all(c("B.cells", "CD8.cells", "CD4.regulatory") %in% ct))
  expect_equal(tail(get_cell_type_nomenclature("mesenchymal"), 1), "mesenchymal")
  expect_false(any(duplicated(get_cell_type_nomenclature("Myeloid.cells"))))
})

test_that("standardize_celltype_colnames harmonises macrophage names", {
  mat <- matrix(runif(30), nrow = 10, ncol = 3)
  colnames(mat) <- c("CBSX_LM22_Macrophages M0", "Quantiseq_TIL10_Macrophage.M1", "DWLS_Sig_Macrophages M2")
  expect_setequal(colnames(standardize_celltype_colnames(mat)),
                  c("CBSX_LM22_Macrophages.M0", "Quantiseq_TIL10_Macrophages.M1", "DWLS_Sig_Macrophages.M2"))
})

test_that("preprocessing handles method-signature combinations with a single column", {
  m <- data.frame(Epidish_X_B.cells = rep(0.5, 3), Epidish_X_CD8.cells = 0.5, Solo_Y_B.cells = 1)
  expect_no_error(out <- suppressWarnings(utils::capture.output(
    res <- multideconv:::compute.deconvolution.preprocessing(m))))
  expect_equal(ncol(res), 3)
})

test_that("compute.deconvolution.analysis runs and its subgroups replicate exactly", {
  data("deconvolution", package = "multideconv", envir = environment())
  res <- compute.deconvolution.analysis(deconvolution, corr = 0.7)
  expect_named(res)
  expect_equal(nrow(res[["Deconvolution matrix"]]), nrow(deconvolution))
  expect_false(dir.exists("Results")) # return = FALSE must not write anything

  rep <- replicate_deconvolution_subgroups(res, deconvolution)
  expect_setequal(colnames(rep), colnames(res[["Deconvolution matrix"]]))
  expect_equal(as.matrix(rep[, colnames(res[["Deconvolution matrix"]])]),
               as.matrix(res[["Deconvolution matrix"]]), ignore_attr = TRUE)
})

test_that("compute_subgroups only groups features whose every pair correlates >= corr, whatever the column order", {
  set.seed(1); n <- 30; a <- rnorm(n); b <- rnorm(n)
  y <- data.frame(M1_S_B.cells = a + rnorm(n, sd = 0.2), M2_S_B.cells = a + rnorm(n, sd = 0.2), M3_S_B.cells = a + rnorm(n, sd = 0.2),
                  M4_S_B.cells = b + rnorm(n, sd = 0.2), M5_S_B.cells = b + rnorm(n, sd = 0.2), M6_S_B.cells = rnorm(n))
  res <- multideconv:::compute_subgroups(y, 0.7, "spearman", "B.cells")
  expect_equal(lapply(res[[2]], sort), list(B.cells_Subgroup.1 = c("M1_S_B.cells", "M2_S_B.cells", "M3_S_B.cells"),
                                            B.cells_Subgroup.2 = c("M4_S_B.cells", "M5_S_B.cells")))
  for (g in res[[2]]) expect_gte(min(cor(y[, g], method = "spearman")), 0.7)
  shuffled <- multideconv:::compute_subgroups(y[, c(6, 4, 2, 5, 1, 3)], 0.7, "spearman", "B.cells")
  expect_equal(lapply(shuffled[[2]], sort), lapply(res[[2]], sort))
})

test_that("compute_subgroups groups same-method features and keeps names of ungrouped ones", {
  set.seed(3)
  y <- data.frame(A_S1_B.cells = runif(20)); y$A_S2_B.cells <- y$A_S1_B.cells
  y$C_S_B.cells <- runif(20); y$D_S_B.cells <- runif(20)
  res <- multideconv:::compute_subgroups(y, 0.7, "spearman", "B.cells")
  expect_length(res, 2)
  expect_setequal(colnames(res[[1]]), c("B.cells_Subgroup.1", "C_S_B.cells", "D_S_B.cells"))
  expect_equal(res[[2]]$B.cells_Subgroup.1, c("A_S1_B.cells", "A_S2_B.cells"))
  expect_equal(res[[1]]$C_S_B.cells, y$C_S_B.cells)
})

test_that("replicate_deconvolution_subgroups computes subgroup medians, also from earlier subgroups", {
  test <- data.frame(a = 1:3, b = 3:5, c = 10:12)
  groups <- list(B.cells = list(B.cells_Subgroup.1 = c("a", "b"),
                                B.cells_Subgroup.2 = c("c", "B.cells_Subgroup.1")))
  res <- list(`Deconvolution subgroups composition` = groups,
              `Deconvolution matrix` = data.frame(B.cells_Subgroup.1 = 0, B.cells_Subgroup.2 = 0))
  out <- replicate_deconvolution_subgroups(res, test)
  expect_equal(out$B.cells_Subgroup.1, c(2, 3, 4))
  expect_equal(out$B.cells_Subgroup.2, c(6, 7, 8))
})

test_that("aggregate_cell_groups sums cell types within each method-signature combination", {
  d <- data.frame(M1_S_Macrophages.M1 = c(0.1, 0.2), M1_S_Monocytes = c(0.3, 0.1), M1_S_B.cells = c(0.6, 0.7),
                  M2_S_Myeloid.cells = c(0.4, 0.3), M2_S_Monocytes = c(0.2, 0.1), M2_S_Macrophages.M1 = c(0.1, 0.1),
                  M3_S_Monocytes = c(0.5, 0.4), M3_S_B.cells = c(0.5, 0.6))
  groups <- list(Myeloid.cells = c("Macrophages.M1", "Monocytes"))
  utils::capture.output(out <- aggregate_cell_groups(d, groups))
  expect_equal(out$M1_S_Myeloid.cells, c(0.4, 0.3))   # sum of its two members
  expect_equal(out$M2_S_Myeloid.cells, c(0.4, 0.3))   # already estimated: kept as it is
  expect_false("M3_S_Myeloid.cells" %in% colnames(out)) # a single member: skipped
  expect_equal(out[, colnames(d)], d)                 # original features are kept
  expect_equal(aggregate_cell_groups(out, groups, verbose = FALSE), out)
  expect_true("M3_S_Myeloid.cells" %in% colnames(aggregate_cell_groups(d, groups, min_types = 1, verbose = FALSE)))

  expect_warning(aggregate_cell_groups(d, list(Myeloid.cells = c("Monocytes", "Macrophages.M1", "Monocyte")), verbose = FALSE), "Monocyte$")
  expect_error(aggregate_cell_groups(d, list(c("Monocytes", "B.cells"))), "named list")
  expect_error(aggregate_cell_groups(d, list(All.B.cells = c("Monocytes", "B.cells"))), "Group names")
})

test_that("aggregated cell groups can be analysed as a cell type and replicated in new data", {
  data("deconvolution", package = "multideconv", envir = environment())
  groups <- list(Lymphocytes = c("B.cells", "CD4.cells", "CD8.cells", "NK.cells"))
  agg <- aggregate_cell_groups(deconvolution, groups, verbose = FALSE)
  res <- compute.deconvolution.analysis(agg[1:10, ], cells_extra = "Lymphocytes")
  expect_length(res, 6)
  expect_true(any(grepl("Lymphocytes", colnames(res[["Deconvolution matrix"]]))))
  expect_false(any(duplicated(colnames(res[["Deconvolution matrix"]]))))

  rep <- expect_no_warning(replicate_deconvolution_subgroups(res, agg[11:15, ]))
  expect_equal(colnames(rep), colnames(res[["Deconvolution matrix"]]))
  expect_false(anyNA(rep))
})

test_that("extract_cell_type returns exactly the features of the cell type", {
  m <- data.frame(CBSX_LM22_B.cells = 1:3, CBSX_LM22_B.naive.cells = 1:3, DWLS_TIL10_NK.cells = 1:3,
                  Quantiseq_TIL10_uncharacterized_cell = 1:3, B.cells_Subgroup.12 = 1:3, B.cells_Subgroup.2 = 1:3,
                  Macrophages.M2_Subgroup.1 = 1:3, X_Y_Lymphocytes = 1:3, check.names = FALSE)
  # exact match: B.cells does not return B.naive.cells; subgroups (by number) then raw features
  expect_equal(colnames(extract_cell_type(m, "B.cells")),
               c("B.cells_Subgroup.2", "B.cells_Subgroup.12", "CBSX_LM22_B.cells"))
  expect_equal(colnames(extract_cell_type(m, "uncharacterized_cell")), "Quantiseq_TIL10_uncharacterized_cell")
  expect_equal(rownames(extract_cell_type(m, "B.cells")), rownames(m))
  # one cell type only; outside the nomenclature needs cells_extra; no features gives a warning
  expect_error(extract_cell_type(m, c("B.cells", "NK.cells")), "one cell type")
  expect_error(extract_cell_type(m, "Lymphocytes"), "nomenclature")
  expect_equal(colnames(extract_cell_type(m, "Lymphocytes", cells_extra = "Lymphocytes")), "X_Y_Lymphocytes")
  expect_warning(res <- extract_cell_type(m, "CD8.cells"), "CD8.cells")
  expect_equal(ncol(res), 0)
})

test_that("extract_cell_type works on the output of compute.deconvolution.analysis and plots", {
  data("deconvolution", package = "multideconv", envir = environment())
  res <- compute.deconvolution.analysis(deconvolution, corr = 0.7)
  mat <- res[["Deconvolution matrix"]]
  b <- extract_cell_type(res, "B.cells")
  expect_equal(b, extract_cell_type(mat, "B.cells"))
  expect_true(all(grepl("(^B\\.cells_Subgroup\\.[0-9]+$)|(_B\\.cells$)", colnames(b))))
  expect_equal(ncol(b), sum(grepl("(^B\\.cells_Subgroup\\.[0-9]+$)|(_B\\.cells$)", colnames(mat))))

  p <- extract_cell_type(mat, "CD8.cells", plot = TRUE, file_name = "test")
  expect_s3_class(attr(p, "plot"), "ggplot")
  expect_equal(nrow(attr(p, "plot")$data), ncol(p)) # one bar per feature
  expect_true(file.exists("Results/Cell_type_features_test.pdf"))
})

test_that("compute_expression_profiles recovers known profiles and takes subgroup medians", {
  skip_if_not_installed("nnls")
  set.seed(1)
  genes <- paste0("G", 1:50); samples <- paste0("S", 1:30)
  E <- matrix(rexp(50 * 3, 1 / 100), 50, 3, dimnames = list(genes, c("B.cells", "CD8.cells", "Cancer")))
  P <- matrix(runif(30 * 3), 30, 3); P <- P / rowSums(P)
  bulk <- E %*% t(P); colnames(bulk) <- samples
  deconv <- data.frame(P, P[, c(2, 1, 3)], row.names = samples)
  colnames(deconv) <- c(paste0("M1_SigA_", colnames(E)), paste0("Solo_", colnames(E)))
  profiles <- compute_expression_profiles(bulk, deconv, verbose = FALSE)
  expect_equal(dim(profiles), c(50, 6))
  expect_equal(colnames(profiles), colnames(deconv))
  expect_equal(unname(profiles[, 1:3]), unname(E), tolerance = 1e-6)          # method_signature_celltype
  expect_equal(unname(profiles[, 4:6]), unname(E[, c(2, 1, 3)]), tolerance = 1e-6) # two-part name: own combination

  # Subgroups: median of the members' profiles; ungrouped features keep their own
  sg <- list("Deconvolution matrix" = data.frame(B.cells_Subgroup.1 = 1, M1_SigA_CD8.cells = 1, check.names = FALSE),
             "Deconvolution subgroups composition" = list(B.cells = list(B.cells_Subgroup.1 = c("M1_SigA_B.cells", "Solo_B.cells"))))
  ps <- compute_expression_profiles(bulk, deconv, subgroups = sg, verbose = FALSE)
  expect_equal(colnames(ps), c("B.cells_Subgroup.1", "M1_SigA_CD8.cells"))
  expect_equal(unname(ps[, 1]), matrixStats::rowMedians(profiles[, c("M1_SigA_B.cells", "Solo_B.cells")], useNames = FALSE))
  expect_equal(ps[, 2], profiles[, "M1_SigA_CD8.cells"])
  expect_equal(extract_cell_type(ps, "B.cells")[, 1], unname(ps[, 1])) # profiles have features as columns

  # Checks on the input
  expect_error(compute_expression_profiles(-bulk, deconv, verbose = FALSE), "linear scale")
  expect_warning(compute_expression_profiles(log2(bulk + 1), deconv, verbose = FALSE), "log-transformed")
  expect_error(compute_expression_profiles(bulk[, 1], deconv, verbose = FALSE), "samples in common")
  w <- capture_warnings(compute_expression_profiles(bulk[, 1:3], deconv, verbose = FALSE)) # one per combination
  expect_length(w, 2)
  expect_true(all(grepl("not unique", w)))
  sg_bad <- sg; sg_bad[["Deconvolution subgroups composition"]]$B.cells$B.cells_Subgroup.1 <- "X_Y_B.cells"
  expect_error(compute_expression_profiles(bulk, deconv, subgroups = sg_bad, verbose = FALSE), "not in deconvolution")
})

test_that("compute_profile_pathways scores the pathways of each profile", {
  skip_if_not_installed("decoupleR")
  set.seed(1)
  genes <- paste0("G", 1:200)
  network <- data.frame(source = rep(c("Up", "Other"), each = 30), target = genes[1:60], weight = 1)
  profiles <- matrix(rexp(200 * 2, 1 / 10), 200, 2, dimnames = list(genes, c("A", "B")))
  profiles[1:30, "A"] <- profiles[1:30, "A"] + 1000 # pathway "Up" high in profile A only
  res <- compute_profile_pathways(profiles, network = network, plot = FALSE)
  expect_equal(colnames(res), c("Feature", "Pathway", "Score", "p_value", "p_adj"))
  expect_equal(nrow(res), 4)
  up_a <- res[res$Feature == "A" & res$Pathway == "Up", ]
  expect_gt(up_a$Score, 0)
  expect_lt(up_a$p_adj, 0.05)
  expect_gt(res$p_adj[res$Feature == "B" & res$Pathway == "Up"], 0.05)
  expect_true(all(res$p_adj >= res$p_value))

  # one feature, plot saved, custom column names
  net2 <- setNames(network, c("pathway", "gene", "w"))
  res_a <- compute_profile_pathways(profiles, features = "A", network = net2, source = "pathway", target = "gene",
                                    weight = "w", file_name = "test")
  expect_equal(unique(res_a$Feature), "A")
  expect_s3_class(attr(res_a, "plot"), "ggplot")
  expect_true(file.exists("Results/Profile_pathways_test.pdf"))

  expect_error(compute_profile_pathways(profiles, features = "C", network = network), "not in the columns")
  expect_error(compute_profile_pathways(profiles - 50, network = network), "negative")
  expect_error(compute_profile_pathways(profiles, network = net2), "Columns not in network")
  profiles_const <- cbind(profiles, C = 1)
  expect_warning(compute_profile_pathways(profiles_const, network = network, plot = FALSE), "same value")
})

test_that("compute.subgroup.pathways is deprecated", {
  w <- capture_warnings(try(compute.subgroup.pathways(list()), silent = TRUE))
  expect_true(any(grepl("deprecated", w)))
})
