# =====================================================================
# RNA-seq Explorer : Shiny app (Francais / English)
#
# Differential expression (DESeq2 for raw counts, limma for TPM), QC,
# PCA, volcano, MA plot, heatmap, GO / KEGG enrichment, gene boxplot,
# exports and HTML report.
#
# Structure:
#   app.R         user interface and server
#   R/i18n.R      translations (fr / en)
#   R/analysis.R  analysis functions (unit-tested)
#   R/plots.R     plot helpers
#   report/       R Markdown template of the HTML report
#
# Shiny sources every file of R/ automatically before app.R.
# =====================================================================

library(shiny)
library(ggplot2)
library(DT)
library(plotly)
library(DESeq2)
library(SummarizedExperiment)

options(shiny.maxRequestSize = 200 * 1024^2)  # uploads up to 200 MB

# Packages loaded dynamically (requireNamespace, getExportedValue, data(...)).
# Never executed: it only lets rsconnect / renv detect these dependencies.
if (FALSE) {
  library(limma); library(airway); library(apeglm); library(ashr)
  library(clusterProfiler); library(org.Hs.eg.db); library(org.Mm.eg.db)
  library(rmarkdown); library(AnnotationDbi)
}

# =====================================================================
# UI
# =====================================================================
ui <- fluidPage(
  fluidRow(column(12, div(style = "text-align:right; margin-top:8px;",
    radioButtons("lang", NULL,
                 c("Fran\u00e7ais" = "fr", "English" = "en"),
                 selected = "fr", inline = TRUE)))),
  titlePanel(tl("title"), windowTitle = "RNA-seq Explorer"),
  sidebarLayout(
    sidebarPanel(
      h4(tl("h_data")),
      checkboxInput("example", tl("example"), FALSE),
      selectInput("datatype", tl("datatype"), ch_datatype("fr")),
      helpText(tl("help_type")),
      conditionalPanel(
        "!input.example",
        fileInput("counts_file", tl("counts_file"),
                  accept = c(".tsv", ".txt", ".csv")),
        fileInput("meta_file", tl("meta_file"),
                  accept = c(".tsv", ".txt", ".csv")),
        selectInput("sep", tl("sep"), ch_sep("fr"), selected = "\t")
      ),
      selectInput("orgdb", tl("orgdb"), ch_org("fr")),
      selectInput("idtype", tl("idtype"), ch_id("fr")),
      hr(),
      h4(tl("h_design")),
      selectInput("cond", tl("cond"), choices = NULL),
      selectInput("ref", tl("ref"), choices = NULL),
      selectInput("test", tl("test"), choices = NULL),
      selectInput("batch", tl("batch"), choices = ch_batch("fr")),
      numericInput("minc", tl("minc"), value = 10, min = 0),
      conditionalPanel(
        "input.datatype == 'counts'",
        checkboxInput("shrink", tl("shrink"), FALSE),
        helpText(tl("shrink_help"))
      ),
      conditionalPanel(
        "input.datatype == 'tpm'",
        checkboxInput("limma_trend", tl("limma_trend"), TRUE)
      ),
      actionButton("run", tl("run"), class = "btn-primary"),
      actionButton("apply", tl("apply_cmp")),
      helpText(tl("apply_help")),
      hr(),
      h4(tl("h_thr")),
      sliderInput("padj", tl("padj"), 0.001, 0.1, 0.05, step = 0.001),
      sliderInput("lfc", tl("lfc"), 0, 4, 1, step = 0.25),
      hr(),
      h4(tl("h_dl")),
      downloadButton("dl", tl("dl")),
      br(), br(),
      downloadButton("dl_sig", tl("dl_sig")),
      br(), br(),
      downloadButton("dl_norm", tl("dl_norm")),
      br(), br(),
      downloadButton("dl_report", tl("dl_report"))
    ),
    mainPanel(
      tabsetPanel(
        id = "tabs",
        tabPanel(tl("tab_overview"), value = "overview",
                 h4(tl("h_expr_head")),
                 tableOutput("head_counts"),
                 h4(tl("h_meta_head")),
                 tableOutput("head_meta")),
        tabPanel(tl("tab_qc"), value = "qc",
                 helpText(tl("qc_help")),
                 h4(tl("qc_libsize")),
                 plotlyOutput("qc_lib", height = "320px"),
                 h4(tl("qc_box")),
                 plotlyOutput("qc_box", height = "380px"),
                 h4(tl("qc_dist")),
                 plotlyOutput("qc_dist", height = "520px")),
        tabPanel(tl("tab_pca"), value = "pca",
                 fluidRow(
                   column(5, selectInput("color", tl("color_by"), choices = NULL)),
                   column(7, br(), checkboxInput("pca_labels", tl("pca_labels"), FALSE))
                 ),
                 helpText(tl("pca_help")),
                 plotlyOutput("pca", height = "500px")),
        tabPanel(tl("tab_volcano"), value = "volcano",
                 helpText(tl("volcano_help")),
                 plotlyOutput("volcano", height = "500px"),
                 uiOutput("gene_info_v"),
                 plotOutput("geneplot_v", height = "300px")),
        tabPanel(tl("tab_ma"), value = "ma",
                 helpText(tl("ma_help")),
                 plotlyOutput("ma", height = "500px"),
                 uiOutput("gene_info_m"),
                 plotOutput("geneplot_m", height = "300px")),
        tabPanel(tl("tab_heatmap"), value = "heatmap",
                 fluidRow(
                   column(3, numericInput("hm_n", tl("hm_n"), value = 10,
                                          min = 1, max = 50, step = 1)),
                   column(5, selectInput("hm_rank", tl("hm_rank"), ch_rank("fr"))),
                   column(4, br(), checkboxInput("hm_scale", tl("hm_scale"), TRUE))
                 ),
                 helpText(tl("hm_help")),
                 plotlyOutput("heatmap", height = "650px")),
        tabPanel(tl("tab_sig"), value = "sig", DTOutput("table")),
        tabPanel(tl("tab_box"), value = "box",
                 selectizeInput("gene", tl("gene"), choices = NULL),
                 plotOutput("geneplot", height = "400px")),
        tabPanel(tl("tab_enrich"), value = "enrich",
                 helpText(tl("enr_help")),
                 fluidRow(
                   column(3, selectInput("enr_db", tl("enr_db"),
                                         c("GO" = "GO", "KEGG" = "KEGG"))),
                   column(3, conditionalPanel(
                     "input.enr_db == 'GO'",
                     selectInput("enr_ont", tl("enr_ont"),
                                 c("BP" = "BP", "MF" = "MF", "CC" = "CC")))),
                   column(3, selectInput("enr_dir", tl("enr_dir"), ch_enr_dir("fr"))),
                   column(3, numericInput("enr_pcut", tl("enr_pcut"), value = 0.05,
                                          min = 0.001, max = 1, step = 0.01))
                 ),
                 actionButton("enr_run", tl("enr_run"), class = "btn-primary"),
                 downloadButton("enr_dl", tl("enr_dl")),
                 br(), br(),
                 plotOutput("enr_plot", height = "480px"),
                 DTOutput("enr_table"))
      )
    )
  )
)

# =====================================================================
# SERVER
# =====================================================================
server <- function(input, output, session) {

  # ---------- Language ----------
  lang <- reactive({ if (is.null(input$lang)) "fr" else input$lang })
  tr <- function(key, ...) {
    s <- tx(lang(), key)
    if (...length() > 0) sprintf(s, ...) else s
  }
  tr_iso <- function(key, ...) isolate(tr(key, ...))

  # One text output per translation key (used by tl() in the UI)
  for (k in names(i18n$fr)) local({
    kk <- k
    output[[paste0("t_", kk)]] <- renderText(tr(kk))
  })

  # Translate the choice labels of the select inputs
  observeEvent(lang(), {
    l <- lang()
    updateSelectInput(session, "datatype", choices = ch_datatype(l), selected = input$datatype)
    updateSelectInput(session, "sep",      choices = ch_sep(l),      selected = input$sep)
    updateSelectInput(session, "orgdb",    choices = ch_org(l),      selected = input$orgdb)
    updateSelectInput(session, "idtype",   choices = ch_id(l),       selected = input$idtype)
    updateSelectInput(session, "hm_rank",  choices = ch_rank(l),     selected = input$hm_rank)
    updateSelectInput(session, "enr_dir",  choices = ch_enr_dir(l),  selected = input$enr_dir)
    cols <- tryCatch(colnames(meta_raw()), error = function(e) character(0))
    updateSelectInput(session, "batch", choices = ch_batch(l, cols),
                      selected = input$batch)
  })

  # ---------- Data reading ----------
  example_data <- reactive(load_airway())

  counts_df <- reactive({
    if (isTRUE(input$example)) {
      example_data()$counts
    } else {
      req(input$counts_file)
      read_table(input$counts_file$datapath, input$sep, FALSE)
    }
  })

  meta_raw <- reactive({
    if (isTRUE(input$example)) {
      example_data()$meta
    } else {
      req(input$meta_file)
      read_table(input$meta_file$datapath, input$sep, TRUE)
    }
  })

  # Numeric matrix + symbols found in the file (text column, e.g. gene_name)
  counts_split <- reactive({
    sp <- split_matrix(counts_df(), as_counts = input$datatype == "counts")
    validate(
      need(!identical(sp$error, "nonum"), tr_iso("m_nonum")),
      need(!identical(sp$error, "na"), tr_iso("m_na"))
    )
    if (length(sp$ignored)) {
      showNotification(tr_iso("m_ignored", paste(sp$ignored, collapse = ", ")),
                       type = "message", duration = 8)
    }
    sp
  })
  counts_raw <- reactive(counts_split()$matrix)
  file_symbols <- reactive(counts_split()$symbols)

  observeEvent(meta_raw(), {
    cols <- colnames(meta_raw())
    sel <- if ("dex" %in% cols) "dex" else cols[1]
    updateSelectInput(session, "cond", choices = cols, selected = sel)
    updateSelectInput(session, "batch", choices = ch_batch(lang(), cols))
    updateSelectInput(session, "color", choices = cols, selected = sel)
  })

  observeEvent(list(input$cond, meta_raw()), {
    req(input$cond %in% colnames(meta_raw()))
    lv <- levels(factor(meta_raw()[[input$cond]]))
    ref_def <- intersect(c("untrt", "control", "ctrl", "mock", "WT", "normal"), lv)
    ref_sel <- if (length(ref_def)) ref_def[1] else lv[1]
    test_sel <- setdiff(lv, ref_sel)[1]
    updateSelectInput(session, "ref", choices = lv, selected = ref_sel)
    updateSelectInput(session, "test", choices = lv, selected = test_sel)
  })

  output$head_counts <- renderTable({
    m <- counts_raw()
    head(m[, seq_len(min(6, ncol(m))), drop = FALSE], 8)
  }, rownames = TRUE)
  output$head_meta <- renderTable(meta_raw(), rownames = TRUE)

  # ---------- Model fit (Run analysis) ----------
  # DESeq2 / limma are fitted on all samples once. Any pair of groups can then
  # be compared with "Apply comparison" without refitting the model.
  analysis <- eventReactive(input$run, {
    validate(
      need(input$cond != "", tr("m_pickcond")),
      need(input$ref != input$test, tr("m_samegrp"))
    )
    cts  <- counts_raw()
    meta <- meta_raw()
    validate(need(all(colnames(cts) %in% rownames(meta)), tr("m_match")))
    validate(need(ncol(cts) >= 3, tr("m_min3")))
    meta <- meta[colnames(cts), , drop = FALSE]

    gs <- group_sizes(meta, input$cond)
    validate(need(all(c(input$ref, input$test) %in% names(gs)) &&
                    gs[[input$ref]] >= 2 && gs[[input$test]] >= 2,
                  tr("m_min2")))

    if (input$datatype == "tpm") {
      validate(
        need(requireNamespace("limma", quietly = TRUE), tr("m_nolimma")),
        need(!isTRUE(input$example), tr("m_airway"))
      )
    }

    on_error <- function(e) {
      msg <- conditionMessage(e)
      if (identical(msg, "nofilter")) validate(need(FALSE, tr_iso("m_filter")))
      validate(need(FALSE, tr_iso("m_fit_fail", msg)))
    }
    if (input$datatype == "counts") {
      withProgress(message = tr("m_prog_deseq"), value = 0.4,
        tryCatch(fit_deseq(cts, meta, input$cond, input$ref, input$batch,
                           input$minc), error = on_error))
    } else {
      withProgress(message = tr("m_prog_limma"), value = 0.4,
        tryCatch(fit_limma(cts, meta, input$cond, input$ref, input$batch,
                           input$minc), error = on_error))
    }
  })

  # ---------- Comparison (Run analysis or Apply comparison) ----------
  de_res <- eventReactive(list(input$run, input$apply), {
    a <- analysis()
    ref <- input$ref
    test <- input$test
    validate(need(ref != test, tr("m_samegrp")))
    gs <- group_sizes(a$meta, a$cond)
    validate(need(all(c(ref, test) %in% names(gs)) &&
                    gs[[ref]] >= 2 && gs[[test]] >= 2, tr("m_min2")))

    out <- withProgress(message = tr("m_prog_cmp"), value = 0.5, {
      tryCatch(
        if (a$type == "counts") {
          contrast_deseq(a, test, ref, shrink = isTRUE(input$shrink))
        } else {
          contrast_limma(a, test, ref, trend = isTRUE(input$limma_trend))
        },
        error = function(e) validate(need(FALSE, tr_iso("m_contrast"))))
    })
    if (!is.null(out$note)) {
      showNotification(tr_iso("m_shrink_fail", out$note),
                       type = "warning", duration = 10)
    }
    out$ref <- ref
    out$test <- test
    out$shrink <- isTRUE(input$shrink) && a$type == "counts" && is.null(out$note)
    out
  })

  cmp_label <- reactive({
    d <- de_res()
    paste0(d$test, " vs ", d$ref)
  })

  # ---------- Gene symbols ----------
  annot <- reactive({
    a <- analysis()
    m <- map_symbols(rownames(a$expr), file_symbols(), input$orgdb, input$idtype)
    iss <- m$issues
    if (!is.null(iss$nopkg))
      showNotification(tr_iso("m_nopkg", iss$nopkg, iss$nopkg),
                       type = "error", duration = NULL)
    if (!is.null(iss$conv))
      showNotification(tr_iso("m_conv", iss$conv), type = "error", duration = NULL)
    if (!is.null(iss$nosym))
      showNotification(tr_iso("m_nosym"), type = "warning", duration = NULL)
    m$symbols
  })

  # ---------- Results ----------
  res_base <- reactive({
    r <- de_res()$res
    r$symbol <- unname(annot()[r$gene])
    r <- r[!is.na(r$padj), ]
    rownames(r) <- NULL
    r
  })

  res_df <- reactive(classify_status(res_base(), input$padj, input$lfc))

  gene_choices <- reactive({
    r <- res_base()
    r <- r[order(r$padj), ]
    lab <- ifelse(r$symbol == r$gene, r$gene, paste0(r$symbol, " (", r$gene, ")"))
    setNames(r$gene, lab)
  })

  observe({
    updateSelectizeInput(session, "gene", choices = gene_choices(),
                         selected = isolate(input$gene), server = TRUE)
  })

  select_gene <- function(g) {
    updateSelectizeInput(session, "gene", choices = gene_choices(),
                         selected = g, server = TRUE)
  }

  # ---------- Quality control ----------
  group_colors <- reactive({
    a <- analysis()
    grp <- as.character(a$meta[colnames(a$expr), a$cond])
    setNames(grp, colnames(a$expr))
  })

  output$qc_lib <- renderPlotly({
    a <- analysis()
    tot <- colSums(a$cts_all)
    d <- data.frame(sample = factor(names(tot), levels = names(tot)),
                    total = as.numeric(tot),
                    grp = group_colors()[names(tot)])
    plot_ly(d, x = ~sample, y = ~total, color = ~grp, type = "bar",
            text = ~paste0("<b>", sample, "</b><br>", tr("qc_total"), " : ",
                           format(round(total, 1), big.mark = " ")),
            hoverinfo = "text") |>
      layout(xaxis = list(title = "", tickangle = -45),
             yaxis = list(title = tr("qc_total")),
             legend = list(title = list(text = a$cond))) |>
      plotly_export("qc_library_size")
  })

  output$qc_box <- renderPlotly({
    a <- analysis()
    m <- a$expr
    set.seed(1)
    m <- m[sample(nrow(m), min(nrow(m), 3000)), , drop = FALSE]
    d <- data.frame(sample = factor(rep(colnames(m), each = nrow(m)),
                                    levels = colnames(m)),
                    value = as.vector(m))
    d$grp <- group_colors()[as.character(d$sample)]
    plot_ly(d, x = ~sample, y = ~value, color = ~grp, type = "box") |>
      layout(xaxis = list(title = "", tickangle = -45),
             yaxis = list(title = tr("qc_value")),
             legend = list(title = list(text = a$cond))) |>
      plotly_export("qc_distribution")
  })

  output$qc_dist <- renderPlotly({
    a <- analysis()
    dm <- sample_dist_matrix(a$expr)
    xs <- colnames(dm)
    txt <- matrix(paste0(rep(xs, each = nrow(dm)), " / ", rep(xs, ncol(dm)),
                         "<br>", round(as.vector(dm), 2)), nrow = nrow(dm))
    plot_ly(z = dm, x = xs, y = xs, type = "heatmap", colorscale = "Blues",
            reversescale = TRUE, text = txt, hoverinfo = "text") |>
      layout(xaxis = list(type = "category", tickangle = -45),
             yaxis = list(type = "category", autorange = "reversed")) |>
      plotly_export("qc_sample_distances")
  })

  # ---------- Interactive PCA ----------
  pca_data <- reactive(pca_scores(analysis()$expr))

  output$pca <- renderPlotly({
    a <- analysis()
    req(input$color %in% colnames(a$meta))
    d <- pca_data()
    p <- d$df
    p$grp <- as.character(a$meta[p$name, input$color])
    p$hover <- paste0("<b>", p$name, "</b><br>", input$color, " : ", p$grp,
                      "<br>PC1 : ", round(p$PC1, 2),
                      "<br>PC2 : ", round(p$PC2, 2))
    plot_ly(p, x = ~PC1, y = ~PC2, color = ~grp,
            type = "scatter",
            mode = if (isTRUE(input$pca_labels)) "markers+text" else "markers",
            text = ~name, textposition = "top center",
            hovertext = ~hover, hoverinfo = "text",
            marker = list(size = 12)) |>
      layout(xaxis = list(title = paste0("PC1 : ", d$pv[1], "%")),
             yaxis = list(title = paste0("PC2 : ", d$pv[2], "%")),
             legend = list(title = list(text = input$color))) |>
      plotly_export("pca")
  })

  # ---------- Interactive volcano ----------
  output$volcano <- renderPlotly({
    d <- res_df()
    lab <- c(Up = tr("up"), Down = tr("down"), NS = tr("ns"))
    d$st <- factor(lab[d$status], levels = unname(lab[c("Up", "Down", "NS")]))
    d$nlp <- -log10(pmax(d$padj, 1e-300))
    d$hover <- paste0("<b>", d$symbol, "</b><br>", tr("col_gene"), " : ", d$gene,
                      "<br>log2FC : ", round(d$log2FoldChange, 2),
                      "<br>padj : ", signif(d$padj, 3))
    plot_ly(d, x = ~log2FoldChange, y = ~nlp, color = ~st,
            colors = status_colors(lab),
            type = "scattergl", mode = "markers",
            text = ~hover, hoverinfo = "text", key = ~gene,
            source = "volcano",
            marker = list(size = 6, opacity = 0.6)) |>
      layout(title = list(text = paste0(tr("cmp"), " : ", cmp_label()), x = 0.05),
             xaxis = list(title = "log2 Fold Change"),
             yaxis = list(title = "-log10(padj)"),
             shapes = list(vline(-input$lfc), vline(input$lfc),
                           hline(-log10(input$padj)))) |>
      event_register("plotly_click") |>
      plotly_export("volcano")
  })

  observeEvent(event_data("plotly_click", source = "volcano"), {
    ev <- event_data("plotly_click", source = "volcano")
    g <- ev$key[[1]]
    req(g)
    select_gene(g)
  })

  # ---------- MA plot ----------
  output$ma <- renderPlotly({
    d <- res_df()
    lab <- c(Up = tr("up"), Down = tr("down"), NS = tr("ns"))
    d$st <- factor(lab[d$status], levels = unname(lab[c("Up", "Down", "NS")]))
    d$lbm <- log10(d$baseMean + 1)
    d$hover <- paste0("<b>", d$symbol, "</b><br>", tr("col_gene"), " : ", d$gene,
                      "<br>", tr("mean_expr"), " : ", round(d$baseMean, 1),
                      "<br>log2FC : ", round(d$log2FoldChange, 2),
                      "<br>padj : ", signif(d$padj, 3))
    plot_ly(d, x = ~lbm, y = ~log2FoldChange, color = ~st,
            colors = status_colors(lab),
            type = "scattergl", mode = "markers",
            text = ~hover, hoverinfo = "text", key = ~gene,
            source = "ma",
            marker = list(size = 6, opacity = 0.6)) |>
      layout(title = list(text = paste0(tr("cmp"), " : ", cmp_label()), x = 0.05),
             xaxis = list(title = "log10(mean expression + 1)"),
             yaxis = list(title = "log2 Fold Change"),
             shapes = list(hline(-input$lfc), hline(input$lfc))) |>
      event_register("plotly_click") |>
      plotly_export("ma_plot")
  })

  observeEvent(event_data("plotly_click", source = "ma"), {
    ev <- event_data("plotly_click", source = "ma")
    g <- ev$key[[1]]
    req(g)
    select_gene(g)
  })

  # ---------- Gene card and boxplot ----------
  gene_card <- function() {
    g <- input$gene
    if (is.null(g) || g == "") return(helpText(tr("no_gene")))
    row <- res_df()[res_df()$gene == g, ]
    req(nrow(row) == 1)
    wellPanel(
      h4(row$symbol),
      p(strong(paste0(tr("col_gene"), " : ")), row$gene, " | ",
        strong("log2FC : "), round(row$log2FoldChange, 2), " | ",
        strong("padj : "), signif(row$padj, 3), " | ",
        strong(paste0(tr("mean_expr"), " : ")), round(row$baseMean, 1), " | ",
        strong(paste0(tr("status"), " : ")), row$status)
    )
  }
  output$gene_info_v <- renderUI(gene_card())
  output$gene_info_m <- renderUI(gene_card())

  gene_plot <- reactive({
    a <- analysis()
    req(input$gene, input$gene %in% rownames(a$expr))
    if (a$type == "counts") {
      pc <- plotCounts(a$dds, gene = input$gene, intgroup = a$cond,
                       returnData = TRUE)
      d <- data.frame(grp = pc[[a$cond]], value = pc$count)
      ylab <- tr("y_counts")
    } else {
      d <- data.frame(grp = a$meta[[a$cond]], value = a$expr[input$gene, ])
      ylab <- tr("y_tpm")
    }
    sym <- annot()[[input$gene]]
    p <- ggplot(d, aes(grp, value, fill = grp)) +
      geom_boxplot(alpha = 0.6) +
      geom_jitter(width = 0.1, size = 3) +
      labs(title = paste0(sym, " (", input$gene, ")"),
           x = a$cond, y = ylab, fill = a$cond) +
      theme_minimal(base_size = 14)
    if (a$type == "counts") p <- p + scale_y_log10()
    p
  })
  output$geneplot   <- renderPlot(gene_plot())
  output$geneplot_v <- renderPlot(gene_plot())
  output$geneplot_m <- renderPlot(gene_plot())

  # ---------- Heatmap of top up / down genes ----------
  output$heatmap <- renderPlotly({
    a <- analysis()
    r <- res_df()
    n <- input$hm_n
    req(n, n >= 1)

    tg <- top_genes(r, n, input$hm_rank)
    up <- tg$up[tg$up$gene %in% rownames(a$expr), , drop = FALSE]
    dn <- tg$down[tg$down$gene %in% rownames(a$expr), , drop = FALSE]
    validate(need(nrow(up) + nrow(dn) > 0, tr("hm_none")))

    genes <- c(up$gene, dn$gene)
    mat <- a$expr[genes, , drop = FALSE]
    zlab <- tr("hm_value")
    if (isTRUE(input$hm_scale)) {
      mat <- t(scale(t(mat)))
      mat[is.na(mat)] <- 0
      zlab <- "z-score"
    }

    # samples grouped by condition (reference group first)
    grp <- as.character(a$meta[colnames(mat), a$cond])
    o <- order(match(grp, levels(a$meta[[a$cond]])), colnames(mat))
    mat <- mat[, o, drop = FALSE]
    grp <- grp[o]
    xs <- colnames(mat)

    sym <- make.unique(unname(annot()[genes]))
    arrows <- c(rep("\u25b2 ", nrow(up)), rep("\u25bc ", nrow(dn)))
    ylab <- paste0(arrows, sym)

    nr <- nrow(mat); nc <- ncol(mat)
    txt <- matrix(paste0("<b>", rep(sym, nc), "</b> (", rep(genes, nc), ")<br>",
                         tr("sample"), " : ", rep(xs, each = nr),
                         " [", rep(grp, each = nr), "]<br>",
                         zlab, " : ", round(as.vector(mat), 2)),
                  nrow = nr)

    shapes <- list()
    b <- which(grp[-nc] != grp[-1])
    for (i in b) shapes[[length(shapes) + 1]] <- vline(i - 0.5, "white", 3, "solid")
    if (nrow(up) > 0 && nrow(dn) > 0)
      shapes[[length(shapes) + 1]] <- hline(nrow(up) - 0.5, "black", 2, "solid")

    plot_ly(z = unname(mat), x = xs, y = ylab, type = "heatmap",
            colorscale = "RdBu", reversescale = TRUE,
            zmid = if (isTRUE(input$hm_scale)) 0 else NULL,
            text = txt, hoverinfo = "text",
            colorbar = list(title = zlab)) |>
      layout(xaxis = list(type = "category", categoryorder = "array",
                          categoryarray = xs, tickangle = -45),
             yaxis = list(type = "category", categoryorder = "array",
                          categoryarray = ylab, autorange = "reversed"),
             shapes = shapes,
             margin = list(l = 130, b = 110)) |>
      plotly_export("heatmap")
  })

  # ---------- Significant genes table ----------
  sig_table <- reactive({
    d <- res_df()
    d <- d[d$status != "NS",
           c("gene", "symbol", "baseMean", "log2FoldChange", "padj", "status")]
    d[order(d$padj), ]
  })

  output$table <- renderDT({
    d <- sig_table()
    d$fiche <- ifelse(d$symbol == d$gene, "",
      paste0("<a href='https://www.genecards.org/cgi-bin/carddisp.pl?gene=",
             d$symbol, "' target='_blank'>GeneCards</a>"))
    cn <- c(tr("col_gene"), tr("col_symbol"), tr("col_mean"), tr("col_lfc"),
            tr("col_padj"), tr("col_status"), tr("col_card"))
    names(d) <- cn
    datatable(d, rownames = FALSE, escape = FALSE, filter = "top",
              options = list(language = dt_lang(lang()))) |>
      formatRound(cn[3:4], 2) |>
      formatSignif(cn[5], 3)
  })

  # ---------- GO / KEGG enrichment ----------
  enr <- eventReactive(input$enr_run, {
    validate(need(input$orgdb != "none", tr("enr_need_org")))
    r <- res_df()
    g <- switch(input$enr_dir,
                up   = r$gene[r$status == "Up"],
                down = r$gene[r$status == "Down"],
                both = r$gene[r$status != "NS"])
    withProgress(message = tr("enr_prog"), value = 0.3, {
      tryCatch(
        run_enrichment(g, r$gene, input$orgdb, input$idtype,
                       db = input$enr_db, ont = input$enr_ont,
                       p_cut = input$enr_pcut),
        error = function(e) {
          m <- conditionMessage(e)
          if (identical(m, "nopkg")) validate(need(FALSE, tr_iso("enr_nopkg")))
          if (startsWith(m, "few:"))
            validate(need(FALSE, tr_iso("enr_few", sub("few:", "", m))))
          validate(need(FALSE, tr_iso("enr_fail", m)))
        })
    })
  })

  output$enr_plot <- renderPlot({
    d <- enr()
    validate(need(nrow(d) > 0, tr("enr_none")))
    enrichment_plot(d, labels = list(ratio = tr("enr_ratio"), count = tr("enr_count")))
  })

  output$enr_table <- renderDT({
    d <- enr()
    validate(need(nrow(d) > 0, tr("enr_none")))
    out <- data.frame(d$ID, d$Description, d$GeneRatio, d$p.adjust, d$Count,
                      d$geneID, stringsAsFactors = FALSE)
    names(out) <- c("ID", tr("enr_term"), tr("enr_ratio"), "padj",
                    tr("enr_count"), tr("enr_genes"))
    datatable(out, rownames = FALSE, filter = "top",
              options = list(language = dt_lang(lang()))) |>
      formatSignif("padj", 3)
  })

  # ---------- Downloads ----------
  write_tsv <- function(x, file)
    write.table(x, file, sep = "\t", quote = FALSE, row.names = FALSE)

  output$dl <- downloadHandler(
    filename = function() "results.tsv",
    content = function(file) write_tsv(res_df(), file)
  )

  output$dl_sig <- downloadHandler(
    filename = function() "significant_genes.tsv",
    content = function(file) write_tsv(sig_table(), file)
  )

  output$dl_norm <- downloadHandler(
    filename = function() "normalized_matrix.tsv",
    content = function(file) {
      a <- analysis()
      d <- data.frame(gene = rownames(a$expr),
                      symbol = unname(annot()[rownames(a$expr)]),
                      a$expr, check.names = FALSE)
      write_tsv(d, file)
    }
  )

  output$enr_dl <- downloadHandler(
    filename = function() "enrichment.tsv",
    content = function(file) write_tsv(enr(), file)
  )

  output$dl_report <- downloadHandler(
    filename = function() "rnaseq_report.html",
    content = function(file) {
      a <- analysis()
      d <- de_res()
      r <- res_df()
      tmp <- tempfile(fileext = ".Rmd")
      file.copy("report/report.Rmd", tmp, overwrite = TRUE)
      params <- list(
        settings = list(
          data_type = a$type, condition = a$cond, reference = d$ref,
          compared = d$test, batch = if (is.null(a$batch)) "none" else a$batch,
          min_count = input$minc, shrink = d$shrink,
          limma_trend = if (a$type == "tpm") isTRUE(input$limma_trend) else NA,
          padj = input$padj, lfc = input$lfc,
          n_samples = ncol(a$expr), n_genes = nrow(r)),
        res = r,
        volcano = volcano_static(r, input$padj, input$lfc),
        ma = ma_static(r, input$lfc),
        pca = pca_static(pca_data(), a$meta, a$cond),
        enrichment = tryCatch(enr(), error = function(e) NULL)
      )
      tryCatch(
        rmarkdown::render(tmp, output_file = file, params = params,
                          envir = new.env(parent = globalenv()), quiet = TRUE),
        error = function(e) {
          showNotification(tr_iso("m_report_fail", conditionMessage(e)),
                           type = "error", duration = NULL)
          stop(e)
        })
    }
  )
}

shinyApp(ui, server)
