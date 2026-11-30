# =====================================================================
# RNA-seq Explorer : Shiny app (Francais / English)
# Differential expression (DESeq2 for raw counts, limma for TPM),
# interactive PCA, volcano plot, heatmap of top up/down genes,
# significant genes table, gene boxplot.
# =====================================================================

library(shiny)
library(ggplot2)
library(DT)
library(plotly)
library(DESeq2)
library(SummarizedExperiment)

options(shiny.maxRequestSize = 200 * 1024^2)  # uploads up to 200 MB

# =====================================================================
# TRANSLATIONS
# =====================================================================
i18n <- list(
  fr = list(
    title = "Explorateur RNA-seq : expression diff\u00e9rentielle",
    h_data = "1. Donn\u00e9es",
    example = "Utiliser le jeu d'exemple (airway, comptages bruts)",
    datatype = "Type de donn\u00e9es",
    dt_counts = "Comptages bruts (DESeq2)",
    dt_tpm = "TPM / valeurs normalis\u00e9es (limma)",
    help_type = "Comptages bruts : entiers (lectures par g\u00e8ne). TPM/FPKM : valeurs d\u00e9cimales normalis\u00e9es.",
    counts_file = "Matrice d'expression (g\u00e8nes x \u00e9chantillons)",
    meta_file = "M\u00e9tadonn\u00e9es (\u00e9chantillons x variables)",
    sep = "S\u00e9parateur des fichiers",
    sep_tab = "Tabulation (TSV)",
    sep_comma = "Virgule (,)",
    sep_semi = "Point-virgule (;)",
    orgdb = "Organisme (pour les symboles de g\u00e8nes)",
    org_human = "Humain",
    org_mouse = "Souris",
    org_none = "Aucun",
    idtype = "Type d'identifiant des g\u00e8nes",
    id_ensembl = "Ensembl (ENSG...)",
    id_entrez = "Entrez (num\u00e9ros)",
    id_symbol = "D\u00e9j\u00e0 des symboles",
    h_design = "2. Design",
    cond = "Variable \u00e0 comparer",
    ref = "Groupe de r\u00e9f\u00e9rence (contr\u00f4le)",
    test = "Groupe \u00e0 comparer (trait\u00e9)",
    batch = "Variable de correction (optionnel)",
    batch_none = "(aucun)",
    minc = "Filtre : somme minimale par g\u00e8ne (tous \u00e9chantillons)",
    run = "Lancer l'analyse",
    h_thr = "3. Seuils",
    padj = "Seuil padj",
    lfc = "Seuil |log2 Fold Change|",
    dl = "T\u00e9l\u00e9charger les r\u00e9sultats (TSV)",
    tab_overview = "Aper\u00e7u des donn\u00e9es",
    tab_pca = "PCA",
    tab_volcano = "Volcano plot",
    tab_heatmap = "Heatmap",
    tab_sig = "G\u00e8nes significatifs",
    tab_box = "Boxplot d'un g\u00e8ne",
    h_expr_head = "Matrice d'expression (extrait)",
    h_meta_head = "M\u00e9tadonn\u00e9es",
    color_by = "Colorier par",
    pca_labels = "Afficher les noms des \u00e9chantillons",
    pca_help = "Survole un point pour voir l'\u00e9chantillon.",
    volcano_help = "Survole un point pour voir le g\u00e8ne, clique dessus pour afficher sa fiche.",
    no_gene = "Aucun g\u00e8ne s\u00e9lectionn\u00e9.",
    gene = "G\u00e8ne",
    hm_n = "Nombre de g\u00e8nes par sens (up / down)",
    hm_rank = "Classer les g\u00e8nes par",
    rank_lfc = "Fold change (|log2FC|)",
    rank_padj = "p-value ajust\u00e9e (padj)",
    hm_scale = "Centrer-r\u00e9duire par g\u00e8ne (z-score)",
    hm_help = "Les g\u00e8nes sur-exprim\u00e9s (\u25b2) sont en haut, les sous-exprim\u00e9s (\u25bc) en bas. Les seuils padj et log2FC de la barre lat\u00e9rale s'appliquent. Les \u00e9chantillons sont regroup\u00e9s par condition.",
    hm_none = "Aucun g\u00e8ne significatif avec ces seuils : assouplis padj ou |log2FC|.",
    hm_value = "expression",
    up = "Sur-exprim\u00e9",
    down = "Sous-exprim\u00e9",
    ns = "Non significatif",
    sample = "\u00c9chantillon",
    mean_expr = "Expression moyenne",
    status = "Statut",
    col_gene = "ID",
    col_symbol = "Symbole",
    col_mean = "Expr. moyenne",
    col_lfc = "log2FC",
    col_padj = "padj",
    col_status = "Statut",
    col_card = "Fiche",
    y_counts = "Comptages normalis\u00e9s (\u00e9chelle log)",
    y_tpm = "log2(TPM + 1)",
    m_pickcond = "Choisis la variable \u00e0 comparer.",
    m_samegrp = "Le groupe de r\u00e9f\u00e9rence doit diff\u00e9rer du groupe compar\u00e9.",
    m_match = "Les noms des colonnes de la matrice doivent correspondre aux noms de lignes des m\u00e9tadonn\u00e9es.",
    m_min3 = "Il faut au moins 3 \u00e9chantillons.",
    m_min2 = "Il faut au moins 2 \u00e9chantillons dans chacun des deux groupes compar\u00e9s.",
    m_nonum = "Aucune colonne num\u00e9rique trouv\u00e9e : v\u00e9rifie le s\u00e9parateur des fichiers.",
    m_ignored = "Colonne(s) texte ignor\u00e9e(s) dans la matrice : %s",
    m_na = "La matrice contient des valeurs manquantes (NA).",
    m_filter = "Aucun g\u00e8ne ne passe le filtre.",
    m_prog_deseq = "Analyse DESeq2 en cours...",
    m_prog_limma = "Analyse limma en cours...",
    m_nolimma = "Le package limma n'est pas install\u00e9 : BiocManager::install('limma')",
    m_airway = "Le jeu d'exemple airway contient des comptages bruts : choisis \u00ab Comptages bruts \u00bb.",
    m_contrast = "Impossible de construire le contraste (v\u00e9rifie les noms de groupes).",
    m_nopkg = "Le package %s n'est pas install\u00e9 : symboles officiels indisponibles. Installe-le avec BiocManager::install('%s').",
    m_conv = "Conversion en symboles impossible : %s",
    m_nosym = "Aucun symbole trouv\u00e9 : v\u00e9rifie l'organisme et le type d'identifiant."
  ),
  en = list(
    title = "RNA-seq explorer: differential expression",
    h_data = "1. Data",
    example = "Use the example dataset (airway, raw counts)",
    datatype = "Data type",
    dt_counts = "Raw counts (DESeq2)",
    dt_tpm = "TPM / normalized values (limma)",
    help_type = "Raw counts: integers (reads per gene). TPM/FPKM: normalized decimal values.",
    counts_file = "Expression matrix (genes x samples)",
    meta_file = "Metadata (samples x variables)",
    sep = "File separator",
    sep_tab = "Tab (TSV)",
    sep_comma = "Comma (,)",
    sep_semi = "Semicolon (;)",
    orgdb = "Organism (for gene symbols)",
    org_human = "Human",
    org_mouse = "Mouse",
    org_none = "None",
    idtype = "Gene identifier type",
    id_ensembl = "Ensembl (ENSG...)",
    id_entrez = "Entrez (numbers)",
    id_symbol = "Already symbols",
    h_design = "2. Design",
    cond = "Variable to compare",
    ref = "Reference group (control)",
    test = "Group to compare (treated)",
    batch = "Correction variable (optional)",
    batch_none = "(none)",
    minc = "Filter: minimum total per gene (all samples)",
    run = "Run analysis",
    h_thr = "3. Thresholds",
    padj = "padj threshold",
    lfc = "|log2 Fold Change| threshold",
    dl = "Download results (TSV)",
    tab_overview = "Data overview",
    tab_pca = "PCA",
    tab_volcano = "Volcano plot",
    tab_heatmap = "Heatmap",
    tab_sig = "Significant genes",
    tab_box = "Gene boxplot",
    h_expr_head = "Expression matrix (preview)",
    h_meta_head = "Metadata",
    color_by = "Color by",
    pca_labels = "Show sample names",
    pca_help = "Hover over a point to see the sample.",
    volcano_help = "Hover over a point to see the gene, click it to show its profile.",
    no_gene = "No gene selected.",
    gene = "Gene",
    hm_n = "Number of genes per direction (up / down)",
    hm_rank = "Rank genes by",
    rank_lfc = "Fold change (|log2FC|)",
    rank_padj = "Adjusted p-value (padj)",
    hm_scale = "Scale per gene (z-score)",
    hm_help = "Up-regulated genes (\u25b2) are at the top, down-regulated genes (\u25bc) at the bottom. The padj and log2FC thresholds from the sidebar apply. Samples are grouped by condition.",
    hm_none = "No significant gene with these thresholds: relax padj or |log2FC|.",
    hm_value = "expression",
    up = "Up",
    down = "Down",
    ns = "Not significant",
    sample = "Sample",
    mean_expr = "Mean expression",
    status = "Status",
    col_gene = "ID",
    col_symbol = "Symbol",
    col_mean = "Mean expr.",
    col_lfc = "log2FC",
    col_padj = "padj",
    col_status = "Status",
    col_card = "Profile",
    y_counts = "Normalized counts (log scale)",
    y_tpm = "log2(TPM + 1)",
    m_pickcond = "Choose the variable to compare.",
    m_samegrp = "The reference group must differ from the compared group.",
    m_match = "Matrix column names must match the metadata row names.",
    m_min3 = "At least 3 samples are required.",
    m_min2 = "At least 2 samples are needed in each of the two compared groups.",
    m_nonum = "No numeric column found: check the file separator.",
    m_ignored = "Text column(s) ignored in the matrix: %s",
    m_na = "The matrix contains missing values (NA).",
    m_filter = "No gene passes the filter.",
    m_prog_deseq = "Running DESeq2...",
    m_prog_limma = "Running limma...",
    m_nolimma = "Package limma is not installed: BiocManager::install('limma')",
    m_airway = "The airway example contains raw counts: choose \u201cRaw counts\u201d.",
    m_contrast = "Cannot build the contrast (check the group names).",
    m_nopkg = "Package %s is not installed: official symbols unavailable. Install it with BiocManager::install('%s').",
    m_conv = "Symbol conversion failed: %s",
    m_nosym = "No symbol found: check the organism and identifier type."
  )
)

miss <- setdiff(names(i18n$fr), names(i18n$en))
miss <- c(miss, setdiff(names(i18n$en), names(i18n$fr)))
if (length(miss)) warning("Missing translations: ", paste(miss, collapse = ", "))

tx <- function(lang, key) {
  v <- i18n[[lang]][[key]]
  if (is.null(v)) key else v
}

# Named choices (label = value) in a given language
mkch <- function(lang, vals, keys) {
  setNames(vals, vapply(keys, function(k) tx(lang, k), character(1)))
}
ch_datatype <- function(l) mkch(l, c("counts", "tpm"), c("dt_counts", "dt_tpm"))
ch_sep  <- function(l) mkch(l, c("\t", ",", ";"), c("sep_tab", "sep_comma", "sep_semi"))
ch_org  <- function(l) mkch(l, c("human", "mouse", "none"), c("org_human", "org_mouse", "org_none"))
ch_id   <- function(l) mkch(l, c("ENSEMBL", "ENTREZID", "SYMBOL"), c("id_ensembl", "id_entrez", "id_symbol"))
ch_rank <- function(l) mkch(l, c("lfc", "padj"), c("rank_lfc", "rank_padj"))
ch_batch <- function(l, cols = character(0)) {
  setNames(c("__none__", cols), c(tx(l, "batch_none"), cols))
}

dt_lang <- function(l) {
  if (l == "fr") {
    list(search = "Rechercher :", lengthMenu = "Afficher _MENU_ entr\u00e9es",
         info = "_START_ \u00e0 _END_ sur _TOTAL_ entr\u00e9es",
         infoEmpty = "Aucune entr\u00e9e", zeroRecords = "Aucun r\u00e9sultat",
         paginate = list(previous = "Pr\u00e9c\u00e9dent", `next` = "Suivant",
                         first = "Premier", last = "Dernier"))
  } else NULL
}

# ---------- Helpers ----------
T <- function(key) textOutput(paste0("t_", key), inline = TRUE)

lire_tableau <- function(path, sep, check_names) {
  read.table(path, header = TRUE, sep = sep, row.names = 1,
             check.names = check_names, stringsAsFactors = FALSE,
             quote = "\"", comment.char = "")
}

vline <- function(x, col = "black", w = 1, dash = "dash")
  list(type = "line", x0 = x, x1 = x, y0 = 0, y1 = 1, yref = "paper",
       line = list(dash = dash, color = col, width = w))
hline <- function(y, col = "black", w = 1, dash = "dash")
  list(type = "line", x0 = 0, x1 = 1, xref = "paper", y0 = y, y1 = y,
       line = list(dash = dash, color = col, width = w))

# =====================================================================
# UI
# =====================================================================
ui <- fluidPage(
  fluidRow(column(12, div(style = "text-align:right; margin-top:8px;",
    radioButtons("lang", NULL,
                 c("Fran\u00e7ais" = "fr", "English" = "en"),
                 selected = "fr", inline = TRUE)))),
  titlePanel(T("title"), windowTitle = "RNA-seq Explorer"),
  sidebarLayout(
    sidebarPanel(
      h4(T("h_data")),
      checkboxInput("example", T("example"), FALSE),
      selectInput("datatype", T("datatype"), ch_datatype("fr")),
      helpText(T("help_type")),
      conditionalPanel(
        "!input.example",
        fileInput("counts_file", T("counts_file"),
                  accept = c(".tsv", ".txt", ".csv")),
        fileInput("meta_file", T("meta_file"),
                  accept = c(".tsv", ".txt", ".csv")),
        selectInput("sep", T("sep"), ch_sep("fr"), selected = "\t")
      ),
      selectInput("orgdb", T("orgdb"), ch_org("fr")),
      selectInput("idtype", T("idtype"), ch_id("fr")),
      hr(),
      h4(T("h_design")),
      selectInput("cond", T("cond"), choices = NULL),
      selectInput("ref", T("ref"), choices = NULL),
      selectInput("test", T("test"), choices = NULL),
      selectInput("batch", T("batch"), choices = ch_batch("fr")),
      numericInput("minc", T("minc"), value = 10, min = 0),
      actionButton("run", T("run"), class = "btn-primary"),
      hr(),
      h4(T("h_thr")),
      sliderInput("padj", T("padj"), 0.001, 0.1, 0.05, step = 0.001),
      sliderInput("lfc", T("lfc"), 0, 4, 1, step = 0.25),
      hr(),
      downloadButton("dl", T("dl"))
    ),
    mainPanel(
      tabsetPanel(
        id = "tabs",
        tabPanel(T("tab_overview"), value = "overview",
                 h4(T("h_expr_head")),
                 tableOutput("head_counts"),
                 h4(T("h_meta_head")),
                 tableOutput("head_meta")),
        tabPanel(T("tab_pca"), value = "pca",
                 fluidRow(
                   column(5, selectInput("color", T("color_by"), choices = NULL)),
                   column(7, br(), checkboxInput("pca_labels", T("pca_labels"), FALSE))
                 ),
                 helpText(T("pca_help")),
                 plotlyOutput("pca", height = "500px")),
        tabPanel(T("tab_volcano"), value = "volcano",
                 helpText(T("volcano_help")),
                 plotlyOutput("volcano", height = "500px"),
                 uiOutput("gene_info"),
                 plotOutput("geneplot_v", height = "300px")),
        tabPanel(T("tab_heatmap"), value = "heatmap",
                 fluidRow(
                   column(3, numericInput("hm_n", T("hm_n"), value = 10,
                                          min = 1, max = 50, step = 1)),
                   column(5, selectInput("hm_rank", T("hm_rank"), ch_rank("fr"))),
                   column(4, br(), checkboxInput("hm_scale", T("hm_scale"), TRUE))
                 ),
                 helpText(T("hm_help")),
                 plotlyOutput("heatmap", height = "650px")),
        tabPanel(T("tab_sig"), value = "sig", DTOutput("table")),
        tabPanel(T("tab_box"), value = "box",
                 selectizeInput("gene", T("gene"), choices = NULL),
                 plotOutput("geneplot", height = "400px"))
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

  # One text output per translation key (used by T() in the UI)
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
    cols <- tryCatch(colnames(meta_raw()), error = function(e) character(0))
    updateSelectInput(session, "batch", choices = ch_batch(l, cols),
                      selected = input$batch)
  })

  # ---------- Data reading ----------
  counts_df <- reactive({
    if (isTRUE(input$example)) {
      e <- new.env()
      data("airway", package = "airway", envir = e)
      as.data.frame(assay(e$airway))
    } else {
      req(input$counts_file)
      lire_tableau(input$counts_file$datapath, input$sep, FALSE)
    }
  })

  # Symbols possibly present in the file (text column, e.g. gene_name)
  file_symbols <- reactive({
    df <- counts_df()
    txt <- !vapply(df, is.numeric, logical(1))
    if (any(txt)) {
      s <- as.character(df[[which(txt)[1]]])
      setNames(s, rownames(df))
    } else NULL
  })

  counts_raw <- reactive({
    df <- counts_df()
    num <- vapply(df, is.numeric, logical(1))
    validate(need(any(num), tr_iso("m_nonum")))
    if (!all(num)) {
      showNotification(
        tr_iso("m_ignored", paste(colnames(df)[!num], collapse = ", ")),
        type = "message", duration = 8)
    }
    m <- as.matrix(df[, num, drop = FALSE])
    validate(need(!anyNA(m), tr_iso("m_na")))
    if (input$datatype == "counts") {
      m <- round(m)
      storage.mode(m) <- "integer"
    }
    m
  })

  meta_raw <- reactive({
    if (isTRUE(input$example)) {
      e <- new.env()
      data("airway", package = "airway", envir = e)
      as.data.frame(colData(e$airway))
    } else {
      req(input$meta_file)
      lire_tableau(input$meta_file$datapath, input$sep, TRUE)
    }
  })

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

  # ---------- Analysis (DESeq2 or limma) ----------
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
    cond <- input$cond
    meta[[cond]] <- relevel(factor(meta[[cond]]), ref = input$ref)

    tab <- table(meta[[cond]])
    validate(need(tab[[input$ref]] >= 2 && tab[[input$test]] >= 2, tr("m_min2")))

    batch <- input$batch
    use_batch <- !is.null(batch) && batch != "__none__" && batch != cond
    if (use_batch) meta[[batch]] <- factor(meta[[batch]])
    design <- if (use_batch) as.formula(paste("~", batch, "+", cond))
              else as.formula(paste("~", cond))

    if (input$datatype == "counts") {
      # ---- DESeq2 ----
      withProgress(message = tr("m_prog_deseq"), value = 0.2, {
        dds <- DESeqDataSetFromMatrix(countData = cts, colData = meta,
                                      design = design)
        dds <- dds[rowSums(counts(dds)) >= input$minc, ]
        validate(need(nrow(dds) > 0, tr("m_filter")))
        incProgress(0.3)
        dds <- DESeq(dds)
        incProgress(0.3)
        vsd <- if (nrow(dds) >= 1000) vst(dds, blind = FALSE)
               else varianceStabilizingTransformation(dds, blind = FALSE)
        incProgress(0.2)
      })
      rr <- as.data.frame(results(dds, contrast = c(cond, input$test, input$ref)))
      res <- data.frame(gene = rownames(rr), baseMean = rr$baseMean,
                        log2FoldChange = rr$log2FoldChange, padj = rr$padj,
                        stringsAsFactors = FALSE)
      expr <- assay(vsd)
    } else {
      # ---- limma on log2(TPM + 1) ----
      validate(
        need(requireNamespace("limma", quietly = TRUE), tr("m_nolimma")),
        need(!isTRUE(input$example), tr("m_airway"))
      )
      withProgress(message = tr("m_prog_limma"), value = 0.3, {
        cts <- cts[rowSums(cts) >= input$minc, , drop = FALSE]
        validate(need(nrow(cts) > 0, tr("m_filter")))
        y  <- log2(cts + 1)
        dm <- model.matrix(design, data = meta)
        coefname <- paste0(cond, input$test)
        validate(need(coefname %in% colnames(dm), tr("m_contrast")))
        fit <- limma::eBayes(limma::lmFit(y, dm))
        tt  <- limma::topTable(fit, coef = coefname, number = Inf,
                               sort.by = "none")
        incProgress(0.5)
      })
      res <- data.frame(gene = rownames(tt),
                        baseMean = rowMeans(cts)[rownames(tt)],
                        log2FoldChange = tt$logFC, padj = tt$adj.P.Val,
                        stringsAsFactors = FALSE)
      expr <- y
      dds <- NULL
    }

    list(type = input$datatype, dds = dds, expr = expr, res = res,
         meta = meta, cond = cond, ref = input$ref, test = input$test)
  })

  # ---------- Gene symbols ----------
  annot <- reactive({
    a <- analysis()
    ids <- rownames(a$expr)
    out <- setNames(ids, ids)

    # 1) symbols present in the file (text column)
    fs <- file_symbols()
    if (!is.null(fs)) {
      f <- unname(fs[ids])
      ok <- !is.na(f) & f != ""
      out[ok] <- f[ok]
    }
    if (input$orgdb == "none" || input$idtype == "SYMBOL") return(out)

    # 2) official symbols from org.*.eg.db (take priority)
    pkg <- c(human = "org.Hs.eg.db", mouse = "org.Mm.eg.db")[[input$orgdb]]
    if (!requireNamespace(pkg, quietly = TRUE)) {
      showNotification(tr_iso("m_nopkg", pkg, pkg), type = "error", duration = NULL)
      return(out)
    }
    db <- getExportedValue(pkg, pkg)
    keys <- if (input$idtype == "ENSEMBL") sub("\\.[0-9]+$", "", ids) else ids
    sym <- tryCatch(
      suppressMessages(AnnotationDbi::mapIds(db, keys = keys,
                                             keytype = input$idtype,
                                             column = "SYMBOL",
                                             multiVals = "first")),
      error = function(e) {
        showNotification(tr_iso("m_conv", conditionMessage(e)),
                         type = "error", duration = NULL)
        NULL
      })
    if (is.null(sym)) return(out)
    sym <- unname(sym)
    ok <- !is.na(sym)
    if (!any(ok)) {
      showNotification(tr_iso("m_nosym"), type = "warning", duration = NULL)
    }
    out[ok] <- sym[ok]
    out
  })

  # ---------- Results ----------
  res_base <- reactive({
    r <- analysis()$res
    r$symbol <- unname(annot()[r$gene])
    r <- r[!is.na(r$padj), ]
    rownames(r) <- NULL
    r
  })

  res_df <- reactive({
    r <- res_base()
    r$status <- ifelse(r$padj < input$padj & r$log2FoldChange > input$lfc, "Up",
                ifelse(r$padj < input$padj & r$log2FoldChange < -input$lfc, "Down",
                       "NS"))
    r
  })

  gene_choices <- reactive({
    r <- res_base()
    r <- r[order(r$padj), ]
    lab <- ifelse(r$symbol == r$gene, r$gene, paste0(r$symbol, " (", r$gene, ")"))
    setNames(r$gene, lab)
  })

  observe({
    updateSelectizeInput(session, "gene", choices = gene_choices(),
                         server = TRUE)
  })

  # ---------- Interactive PCA ----------
  pca_data <- reactive({
    a <- analysis()
    mat <- a$expr
    v <- apply(mat, 1, var)
    top <- order(v, decreasing = TRUE)[seq_len(min(500, nrow(mat)))]
    pc <- prcomp(t(mat[top, , drop = FALSE]), center = TRUE)
    pv <- round(100 * pc$sdev^2 / sum(pc$sdev^2))
    list(df = data.frame(name = rownames(pc$x), PC1 = pc$x[, 1],
                         PC2 = pc$x[, 2], stringsAsFactors = FALSE),
         pv = pv)
  })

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
             legend = list(title = list(text = input$color)))
  })

  # ---------- Interactive volcano ----------
  output$volcano <- renderPlotly({
    d <- res_df()
    lab <- c(Up = tr("up"), Down = tr("down"), NS = tr("ns"))
    d$st <- factor(lab[d$status], levels = unname(lab[c("Up", "Down", "NS")]))
    cols <- setNames(c("red", "blue", "grey70"), unname(lab[c("Up", "Down", "NS")]))
    d$nlp <- -log10(pmax(d$padj, 1e-300))
    d$hover <- paste0("<b>", d$symbol, "</b><br>", tr("col_gene"), " : ", d$gene,
                      "<br>log2FC : ", round(d$log2FoldChange, 2),
                      "<br>padj : ", signif(d$padj, 3))
    plot_ly(d, x = ~log2FoldChange, y = ~nlp, color = ~st, colors = cols,
            type = "scattergl", mode = "markers",
            text = ~hover, hoverinfo = "text", key = ~gene,
            source = "volcano",
            marker = list(size = 6, opacity = 0.6)) |>
      layout(xaxis = list(title = "log2 Fold Change"),
             yaxis = list(title = "-log10(padj)"),
             shapes = list(vline(-input$lfc), vline(input$lfc),
                           hline(-log10(input$padj)))) |>
      event_register("plotly_click")
  })

  observeEvent(event_data("plotly_click", source = "volcano"), {
    ev <- event_data("plotly_click", source = "volcano")
    g <- ev$key[[1]]
    req(g)
    updateSelectizeInput(session, "gene", choices = gene_choices(),
                         selected = g, server = TRUE)
  })

  output$gene_info <- renderUI({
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
  })

  # ---------- Heatmap of top up / down genes ----------
  output$heatmap <- renderPlotly({
    a <- analysis()
    r <- res_df()
    n <- input$hm_n
    req(n, n >= 1)

    ordfun <- function(d) {
      if (identical(input$hm_rank, "padj"))
        d[order(d$padj, -abs(d$log2FoldChange)), , drop = FALSE]
      else
        d[order(-abs(d$log2FoldChange), d$padj), , drop = FALSE]
    }
    up <- head(ordfun(r[r$status == "Up", , drop = FALSE]), n)
    dn <- head(ordfun(r[r$status == "Down", , drop = FALSE]), n)
    up <- up[up$gene %in% rownames(a$expr), , drop = FALSE]
    dn <- dn[dn$gene %in% rownames(a$expr), , drop = FALSE]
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
             margin = list(l = 130, b = 110))
  })

  # ---------- Gene boxplot ----------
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

  # ---------- Significant genes table ----------
  output$table <- renderDT({
    d <- res_df()
    d <- d[d$status != "NS",
           c("gene", "symbol", "baseMean", "log2FoldChange", "padj", "status")]
    d <- d[order(d$padj), ]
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

  # ---------- TSV download ----------
  output$dl <- downloadHandler(
    filename = function() "results.tsv",
    content = function(file) {
      write.table(res_df(), file, sep = "\t", quote = FALSE,
                  row.names = FALSE)
    }
  )
}

shinyApp(ui, server)
