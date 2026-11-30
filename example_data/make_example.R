# Generates the small SIMULATED dataset used to test the app (not real data).
# Run from the project root:  Rscript example_data/make_example.R
set.seed(2026)
n_genes <- 800
samples <- paste0("S", 1:8)
group   <- rep(c("control", "treated"), each = 4)
batch   <- rep(c("A", "B"), times = 4)

base_mean <- rlnorm(n_genes, meanlog = 5, sdlog = 1.4)
lfc <- rep(0, n_genes)
de  <- sample(n_genes, 80)
lfc[de] <- sample(c(-1, 1), 80, TRUE) * runif(80, 1.2, 3)

mu <- outer(base_mean, ifelse(group == "treated", 1, 0), function(b, t) b)
for (j in seq_along(samples)) {
  mu[, j] <- base_mean * 2^(lfc * (group[j] == "treated")) *
             rlnorm(1, 0, 0.1) * ifelse(batch[j] == "B", 1.1, 1)
}
counts <- matrix(rnbinom(length(mu), mu = mu, size = 20),
                 nrow = n_genes, dimnames = list(sprintf("GENE%04d", 1:n_genes), samples))

out <- data.frame(gene = rownames(counts), gene_name = sprintf("Sim%03d", 1:n_genes),
                  counts, check.names = FALSE)
write.table(out, "example_data/counts.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

meta <- data.frame(sample = samples, group = group, batch = batch)
write.table(meta, "example_data/metadata.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
