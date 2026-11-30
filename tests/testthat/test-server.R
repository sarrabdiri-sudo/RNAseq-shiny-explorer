# End-to-end test of the Shiny server logic (no browser needed)
test_that("the server runs an analysis and builds every output", {
  skip_if_not_installed("limma")
  app <- root
  counts <- file.path(root, "example_data", "counts.tsv")
  meta <- file.path(root, "example_data", "metadata.tsv")

  testServer(app, {
    session$setInputs(lang = "en", example = FALSE, datatype = "counts",
                      sep = "\t", orgdb = "none", idtype = "ENSEMBL",
                      batch = "__none__", minc = 10, shrink = FALSE,
                      limma_trend = TRUE, padj = 0.05, lfc = 1,
                      hm_n = 5, hm_rank = "lfc", hm_scale = TRUE,
                      pca_labels = FALSE, run = 0, apply = 0, enr_run = 0)
    session$setInputs(counts_file = data.frame(name = "counts.tsv", size = 1,
                                               type = "text/tab-separated-values",
                                               datapath = counts),
                      meta_file = data.frame(name = "metadata.tsv", size = 1,
                                             type = "text/tab-separated-values",
                                             datapath = meta))
    session$setInputs(cond = "group", color = "group")
    session$setInputs(ref = "control", test = "treated")
    expect_equal(nrow(counts_raw()), 800)

    session$setInputs(run = 1)
    expect_equal(analysis()$type, "counts")
    expect_equal(de_res()$test, "treated")
    expect_gt(sum(res_df()$status != "NS"), 10)
    expect_true(all(c("symbol", "status") %in% names(res_df())))
    expect_equal(unname(annot()["GENE0001"]), "Sim001")

    expect_error(output$volcano, NA)
    expect_error(output$ma, NA)
    expect_error(output$pca, NA)
    expect_error(output$heatmap, NA)
    expect_error(output$qc_lib, NA)
    expect_error(output$qc_box, NA)
    expect_error(output$qc_dist, NA)
    expect_error(output$table, NA)

    # change the comparison without refitting
    fit_before <- analysis()
    session$setInputs(ref = "treated", test = "control", apply = 1)
    expect_equal(de_res()$ref, "treated")
    expect_identical(analysis()$dds, fit_before$dds)

    session$setInputs(gene = "GENE0001")
    expect_error(output$geneplot, NA)
  })
})

test_that("the server runs limma on TPM-like values", {
  skip_if_not_installed("limma")
  counts <- file.path(root, "example_data", "counts.tsv")
  meta <- file.path(root, "example_data", "metadata.tsv")
  testServer(root, {
    session$setInputs(lang = "fr", example = FALSE, datatype = "tpm",
                      sep = "\t", orgdb = "none", idtype = "ENSEMBL",
                      batch = "batch", minc = 10, shrink = FALSE,
                      limma_trend = TRUE, padj = 0.05, lfc = 1,
                      hm_n = 5, hm_rank = "padj", hm_scale = FALSE,
                      pca_labels = TRUE, run = 0, apply = 0, enr_run = 0)
    session$setInputs(counts_file = data.frame(name = "c", size = 1, type = "t", datapath = counts),
                      meta_file = data.frame(name = "m", size = 1, type = "t", datapath = meta))
    session$setInputs(cond = "group", color = "batch")
    session$setInputs(ref = "control", test = "treated")
    session$setInputs(run = 1)
    expect_equal(analysis()$type, "tpm")
    expect_equal(analysis()$batch, "batch")
    expect_gt(sum(res_df()$status != "NS"), 5)
    expect_error(output$volcano, NA)
    expect_error(output$heatmap, NA)
  })
})
