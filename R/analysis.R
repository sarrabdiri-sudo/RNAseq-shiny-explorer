# =====================================================================
# Analysis functions (no Shiny dependency, so they can be unit-tested)
# =====================================================================

# ---------- Input / output of tables ----------
read_table <- function(path, sep, check_names) {
  read.table(path, header = TRUE, sep = sep, row.names = 1,
             check.names = check_names, stringsAsFactors = FALSE,
             quote = "\"", comment.char = "")
}

load_airway <- function() {
  e <- new.env()
  utils::data("airway", package = "airway", envir = e)
  list(counts = as.data.frame(SummarizedExperiment::assay(e$airway)),
       meta = as.data.frame(SummarizedExperiment::colData(e$airway)))
}

# Split a data.frame read from a file into a numeric matrix, the names of the
# ignored text columns and the symbols found in the first text column.
split_matrix <- function(df, as_counts = FALSE) {
  num <- vapply(df, is.numeric, logical(1))
  if (!any(num)) return(list(error = "nonum"))
  m <- as.matrix(df[, num, drop = FALSE])
  if (anyNA(m)) return(list(error = "na"))
  if (as_counts) {
    m <- round(m)
    storage.mode(m) <- "integer"
  }
  syms <- if (any(!num)) {
    setNames(as.character(df[[which(!num)[1]]]), rownames(df))
  } else NULL
  list(matrix = m, ignored = colnames(df)[!num], symbols = syms)
}

# ---------- Model fitting ----------
# DESeq2 on raw counts. All samples are used for the fit; any pairwise
# comparison can then be extracted with contrast_deseq().
fit_deseq <- function(cts, meta, cond, ref, batch = NULL, min_count = 10) {
  meta[[cond]] <- relevel(factor(meta[[cond]]), ref = ref)
  use_batch <- !is.null(batch) && batch != "__none__" && batch != cond
  if (use_batch) meta[[batch]] <- factor(meta[[batch]])
  design <- if (use_batch) stats::as.formula(paste("~", batch, "+", cond))
            else stats::as.formula(paste("~", cond))
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = cts, colData = meta,
                                        design = design)
  dds <- dds[rowSums(DESeq2::counts(dds)) >= min_count, ]
  if (nrow(dds) == 0) stop("nofilter", call. = FALSE)
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  vsd <- if (nrow(dds) >= 1000) DESeq2::vst(dds, blind = FALSE)
         else DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
  list(type = "counts", dds = dds, expr = SummarizedExperiment::assay(vsd),
       meta = meta, cond = cond, batch = if (use_batch) batch else NULL,
       cts_all = cts)
}

contrast_deseq <- function(fit, test, ref, shrink = FALSE) {
  dds <- fit$dds
  cond <- fit$cond
  rr <- DESeq2::results(dds, contrast = c(cond, test, ref))
  lfc_raw <- rr$log2FoldChange
  note <- NULL
  if (isTRUE(shrink)) {
    coef <- paste0(cond, "_", test, "_vs_", ref)
    sh <- tryCatch({
      if (coef %in% DESeq2::resultsNames(dds) &&
          requireNamespace("apeglm", quietly = TRUE)) {
        DESeq2::lfcShrink(dds, coef = coef, res = rr, type = "apeglm", quiet = TRUE)
      } else if (requireNamespace("ashr", quietly = TRUE)) {
        DESeq2::lfcShrink(dds, contrast = c(cond, test, ref), res = rr,
                          type = "ashr", quiet = TRUE)
      } else stop("apeglm / ashr not installed")
    }, error = function(e) { note <<- conditionMessage(e); NULL })
    if (!is.null(sh)) rr$log2FoldChange <- sh$log2FoldChange
  }
  rr <- as.data.frame(rr)
  list(res = data.frame(gene = rownames(rr), baseMean = rr$baseMean,
                        log2FoldChange = rr$log2FoldChange,
                        lfc_unshrunk = lfc_raw, padj = rr$padj,
                        stringsAsFactors = FALSE),
       note = note)
}

# limma on log2(TPM + 1). A cell-means model (~0 + group) is fitted once;
# any pairwise comparison is then extracted with contrasts.fit().
fit_limma <- function(cts, meta, cond, ref = NULL, batch = NULL, min_count = 10) {
  use_batch <- !is.null(batch) && batch != "__none__" && batch != cond
  meta[[cond]] <- if (is.null(ref)) factor(meta[[cond]])
                  else relevel(factor(meta[[cond]]), ref = ref)
  cts_all <- cts
  cts <- cts[rowSums(cts) >= min_count, , drop = FALSE]
  if (nrow(cts) == 0) stop("nofilter", call. = FALSE)
  d <- data.frame(g = factor(meta[[cond]]), row.names = rownames(meta))
  if (use_batch) d$b <- factor(meta[[batch]])
  dm <- stats::model.matrix(if (use_batch) ~ 0 + g + b else ~ 0 + g, data = d)
  y <- log2(cts + 1)
  list(type = "tpm", fit = limma::lmFit(y, dm), dm = dm, expr = y, cts = cts,
       meta = meta, cond = cond, batch = if (use_batch) batch else NULL,
       cts_all = cts_all)
}

contrast_limma <- function(fit, test, ref, trend = TRUE) {
  dm <- fit$dm
  ct <- paste0("g", c(test, ref))
  if (!all(ct %in% colnames(dm))) stop("contrast", call. = FALSE)
  cm <- matrix(0, nrow = ncol(dm), ncol = 1,
               dimnames = list(colnames(dm), "cmp"))
  cm[ct[1], 1] <- 1
  cm[ct[2], 1] <- -1
  f2 <- limma::eBayes(limma::contrasts.fit(fit$fit, cm), trend = isTRUE(trend))
  tt <- limma::topTable(f2, coef = 1, number = Inf, sort.by = "none")
  list(res = data.frame(gene = rownames(tt),
                        baseMean = rowMeans(fit$cts)[rownames(tt)],
                        log2FoldChange = tt$logFC, lfc_unshrunk = tt$logFC,
                        padj = tt$adj.P.Val, stringsAsFactors = FALSE),
       note = NULL)
}

# ---------- Result helpers ----------
org_pkg <- function(orgdb) {
  c(human = "org.Hs.eg.db", mouse = "org.Mm.eg.db")[[orgdb]]
}

# Symbols: first those found in the file, then official ones from org.*.eg.db.
# Problems are returned in `issues` (the caller decides how to display them).
map_symbols <- function(ids, file_symbols = NULL, orgdb = "none",
                        idtype = "ENSEMBL") {
  out <- setNames(ids, ids)
  issues <- list()
  if (!is.null(file_symbols)) {
    f <- unname(file_symbols[ids])
    ok <- !is.na(f) & f != ""
    out[ok] <- f[ok]
  }
  if (orgdb == "none" || idtype == "SYMBOL") return(list(symbols = out, issues = issues))

  pkg <- org_pkg(orgdb)
  if (!requireNamespace(pkg, quietly = TRUE)) {
    issues$nopkg <- pkg
    return(list(symbols = out, issues = issues))
  }
  db <- getExportedValue(pkg, pkg)
  keys <- if (idtype == "ENSEMBL") sub("\\.[0-9]+$", "", ids) else ids
  sym <- tryCatch(
    suppressMessages(AnnotationDbi::mapIds(db, keys = keys, keytype = idtype,
                                           column = "SYMBOL", multiVals = "first")),
    error = function(e) { issues$conv <<- conditionMessage(e); NULL })
  if (is.null(sym)) return(list(symbols = out, issues = issues))
  sym <- unname(sym)
  ok <- !is.na(sym)
  if (!any(ok)) issues$nosym <- TRUE
  out[ok] <- sym[ok]
  list(symbols = out, issues = issues)
}

classify_status <- function(res, padj_cut, lfc_cut) {
  res$status <- ifelse(res$padj < padj_cut & res$log2FoldChange > lfc_cut, "Up",
                ifelse(res$padj < padj_cut & res$log2FoldChange < -lfc_cut, "Down",
                       "NS"))
  res
}

# Top n up and top n down genes, ranked by |log2FC| or by padj.
top_genes <- function(res, n, rank = c("lfc", "padj")) {
  rank <- match.arg(rank)
  ordfun <- function(d) {
    if (rank == "padj") d[order(d$padj, -abs(d$log2FoldChange)), , drop = FALSE]
    else d[order(-abs(d$log2FoldChange), d$padj), , drop = FALSE]
  }
  list(up   = utils::head(ordfun(res[res$status == "Up", , drop = FALSE]), n),
       down = utils::head(ordfun(res[res$status == "Down", , drop = FALSE]), n))
}

# Samples of the two compared groups: counts per level
group_sizes <- function(meta, cond) table(factor(meta[[cond]]))

# ---------- Quality control ----------
sample_dist_matrix <- function(expr) {
  as.matrix(stats::dist(t(expr)))
}

pca_scores <- function(expr, n_top = 500) {
  v <- apply(expr, 1, stats::var)
  top <- order(v, decreasing = TRUE)[seq_len(min(n_top, nrow(expr)))]
  pc <- stats::prcomp(t(expr[top, , drop = FALSE]), center = TRUE)
  list(df = data.frame(name = rownames(pc$x), PC1 = pc$x[, 1], PC2 = pc$x[, 2],
                       stringsAsFactors = FALSE),
       pv = round(100 * pc$sdev^2 / sum(pc$sdev^2)))
}

# ---------- GO / KEGG enrichment (clusterProfiler) ----------
to_entrez <- function(ids, orgdb, idtype) {
  if (idtype == "ENTREZID") return(setNames(as.character(ids), ids))
  pkg <- org_pkg(orgdb)
  db <- getExportedValue(pkg, pkg)
  keys <- if (idtype == "ENSEMBL") sub("\\.[0-9]+$", "", ids) else ids
  m <- suppressMessages(AnnotationDbi::mapIds(db, keys = keys, keytype = idtype,
                                              column = "ENTREZID",
                                              multiVals = "first"))
  setNames(unname(m), ids)
}

empty_enrichment <- function() {
  data.frame(ID = character(), Description = character(),
             GeneRatio = character(), BgRatio = character(),
             pvalue = numeric(), p.adjust = numeric(), qvalue = numeric(),
             geneID = character(), Count = integer(), stringsAsFactors = FALSE)
}

# gene_ids / universe_ids use the identifiers of the expression matrix.
run_enrichment <- function(gene_ids, universe_ids, orgdb, idtype,
                           db = c("GO", "KEGG"), ont = "BP", p_cut = 0.05) {
  db <- match.arg(db)
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) stop("nopkg", call. = FALSE)
  map <- to_entrez(unique(c(gene_ids, universe_ids)), orgdb, idtype)
  g <- unique(stats::na.omit(unname(map[gene_ids])))
  u <- unique(stats::na.omit(unname(map[universe_ids])))
  if (length(g) < 3) stop(paste0("few:", length(g)), call. = FALSE)
  pkg <- org_pkg(orgdb)
  x <- if (db == "GO") {
    clusterProfiler::enrichGO(gene = g, universe = u, OrgDb = pkg,
                              keyType = "ENTREZID", ont = ont,
                              pAdjustMethod = "BH", pvalueCutoff = p_cut,
                              qvalueCutoff = 1, readable = TRUE)
  } else {
    k <- clusterProfiler::enrichKEGG(gene = g, universe = u,
                                     organism = c(human = "hsa", mouse = "mmu")[[orgdb]],
                                     pvalueCutoff = p_cut, qvalueCutoff = 1)
    if (!is.null(k) && nrow(k@result) > 0)
      clusterProfiler::setReadable(k, OrgDb = pkg, keyType = "ENTREZID") else k
  }
  if (is.null(x)) return(empty_enrichment())
  out <- as.data.frame(x@result, stringsAsFactors = FALSE)
  out <- out[!is.na(out$p.adjust) & out$p.adjust <= p_cut, , drop = FALSE]
  rownames(out) <- NULL
  out[order(out$p.adjust), , drop = FALSE]
}

# "12/340" -> 0.0353
ratio_to_num <- function(x) {
  vapply(strsplit(x, "/", fixed = TRUE),
         function(p) as.numeric(p[1]) / as.numeric(p[2]), numeric(1))
}
