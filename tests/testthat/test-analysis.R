test_that("split_matrix separates numeric columns and symbols", {
  sp <- split_matrix(example_counts(), as_counts = TRUE)
  expect_null(sp$error)
  expect_equal(sp$ignored, "gene_name")
  expect_equal(ncol(sp$matrix), 8)
  expect_equal(storage.mode(sp$matrix), "integer")
  expect_equal(unname(sp$symbols["GENE0001"]), "Sim001")
})

test_that("split_matrix reports missing numeric columns and NA", {
  expect_equal(split_matrix(data.frame(a = c("x", "y")))$error, "nonum")
  expect_equal(split_matrix(data.frame(a = c(1, NA)))$error, "na")
})

test_that("DESeq2 fit and contrast find the simulated signal", {
  sp <- split_matrix(example_counts(), TRUE)
  meta <- example_meta()
  fit <- fit_deseq(sp$matrix, meta, "group", "control", min_count = 10)
  expect_equal(fit$type, "counts")
  out <- contrast_deseq(fit, "treated", "control")
  res <- classify_status(out$res[!is.na(out$res$padj), ], 0.05, 1)
  expect_gt(sum(res$status == "Up"), 10)
  expect_gt(sum(res$status == "Down"), 10)
  # the reverse comparison flips the sign without refitting
  rev <- contrast_deseq(fit, "control", "treated")$res
  m <- merge(out$res, rev, by = "gene")
  expect_equal(m$log2FoldChange.x, -m$log2FoldChange.y, tolerance = 1e-6)
})

test_that("DESeq2 batch correction and shrinkage work", {
  sp <- split_matrix(example_counts(), TRUE)
  meta <- example_meta()
  fit <- fit_deseq(sp$matrix, meta, "group", "control", batch = "batch")
  expect_equal(fit$batch, "batch")
  raw <- contrast_deseq(fit, "treated", "control", shrink = FALSE)
  shr <- contrast_deseq(fit, "treated", "control", shrink = TRUE)
  expect_null(shr$note)
  expect_equal(raw$res$padj, shr$res$padj)  # p-values unchanged
  expect_lte(sum(abs(shr$res$log2FoldChange), na.rm = TRUE),
             sum(abs(raw$res$log2FoldChange), na.rm = TRUE))
  expect_equal(shr$res$lfc_unshrunk, raw$res$log2FoldChange)
})

test_that("fit_deseq signals an empty filter", {
  sp <- split_matrix(example_counts(), TRUE)
  expect_error(fit_deseq(sp$matrix, example_meta(), "group", "control",
                         min_count = 1e9), "nofilter")
})

test_that("limma fit and contrast work, also for a reverse comparison", {
  skip_if_not_installed("limma")
  sp <- split_matrix(example_counts(), FALSE)
  fit <- fit_limma(sp$matrix, example_meta(), "group", ref = "control")
  expect_equal(fit$type, "tpm")
  a <- contrast_limma(fit, "treated", "control")$res
  b <- contrast_limma(fit, "control", "treated")$res
  expect_equal(a$log2FoldChange, -b$log2FoldChange, tolerance = 1e-8)
  expect_equal(a$padj, b$padj, tolerance = 1e-8)
  expect_gt(sum(classify_status(a, 0.05, 1)$status != "NS"), 10)
  expect_error(contrast_limma(fit, "nope", "control"), "contrast")
})

test_that("three-group designs allow every pair", {
  skip_if_not_installed("limma")
  set.seed(1)
  m <- matrix(rpois(600 * 9, 50), 600, 9,
              dimnames = list(paste0("g", 1:600), paste0("s", 1:9)))
  m[1:20, 7:9] <- m[1:20, 7:9] * 4L
  meta <- data.frame(grp = rep(c("a", "b", "c"), each = 3), row.names = colnames(m))
  fit <- fit_deseq(m, meta, "grp", "a")
  for (p in list(c("b", "a"), c("c", "a"), c("c", "b"))) {
    out <- contrast_deseq(fit, p[1], p[2])
    expect_equal(nrow(out$res), nrow(fit$dds))
  }
  top <- contrast_deseq(fit, "c", "a")$res
  expect_gt(mean(top$log2FoldChange[1:20]), 1.5)
})

test_that("map_symbols uses file symbols and degrades gracefully", {
  ids <- c("G1", "G2", "G3")
  fs <- c(G1 = "A", G2 = "", G3 = NA)
  r <- map_symbols(ids, fs, orgdb = "none")
  expect_equal(unname(r$symbols), c("A", "G2", "G3"))
  expect_length(r$issues, 0)
  r2 <- map_symbols(ids, NULL, orgdb = "human", idtype = "SYMBOL")
  expect_equal(unname(r2$symbols), ids)
  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    r3 <- map_symbols(ids, NULL, orgdb = "human", idtype = "ENSEMBL")
    expect_equal(r3$issues$nopkg, "org.Hs.eg.db")
  }
})

test_that("classify_status and top_genes behave", {
  r <- data.frame(gene = paste0("g", 1:6),
                  log2FoldChange = c(3, 2, -3, -1.5, 0.2, 4),
                  padj = c(0.001, 0.01, 0.002, 0.04, 0.001, 0.2))
  r <- classify_status(r, 0.05, 1)
  expect_equal(r$status, c("Up", "Up", "Down", "Down", "NS", "NS"))
  tg <- top_genes(r, 1, "lfc")
  expect_equal(tg$up$gene, "g1")
  expect_equal(tg$down$gene, "g3")
  expect_equal(top_genes(r, 5, "padj")$up$gene, c("g1", "g2"))
})

test_that("QC helpers return consistent shapes", {
  sp <- split_matrix(example_counts(), TRUE)
  fit <- fit_deseq(sp$matrix, example_meta(), "group", "control")
  d <- sample_dist_matrix(fit$expr)
  expect_equal(dim(d), c(8, 8))
  expect_equal(unname(diag(d)), rep(0, 8))
  p <- pca_scores(fit$expr)
  expect_equal(nrow(p$df), 8)
  expect_length(p$pv, 8)
  expect_equal(colSums(fit$cts_all)[["S1"]], sum(sp$matrix[, "S1"]))
})

test_that("enrichment helpers", {
  expect_equal(ratio_to_num(c("1/4", "12/48")), c(0.25, 0.25))
  expect_equal(nrow(empty_enrichment()), 0)
  df <- data.frame(Description = c("a", "b"), GeneRatio = c("2/10", "5/10"),
                   p.adjust = c(0.01, 0.001), Count = c(2L, 5L))
  expect_s3_class(enrichment_plot(df), "ggplot")
  expect_error(run_enrichment("g1", "g1", "human", "SYMBOL"), "nopkg|few")
})
