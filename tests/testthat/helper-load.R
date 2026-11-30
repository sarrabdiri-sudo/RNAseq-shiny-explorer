# Load the functions of R/ so they can be tested without starting the app
suppressPackageStartupMessages({
  library(shiny)
  library(DESeq2)
  library(SummarizedExperiment)
})
root <- normalizePath(file.path("..", ".."), mustWork = TRUE)
for (f in list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE))
  source(f, encoding = "UTF-8")

example_counts <- function() read_table(file.path(root, "example_data", "counts.tsv"), "\t", FALSE)
example_meta   <- function() read_table(file.path(root, "example_data", "metadata.tsv"), "\t", TRUE)
