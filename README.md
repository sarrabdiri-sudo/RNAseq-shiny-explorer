# RNA-seq Explorer (R Shiny)

[English](#english) | [Français](#français)

---

## English

An interactive **R Shiny** app for differential expression analysis of RNA-seq data. Upload your files, choose the groups to compare, click **Run analysis**, and explore the results. The interface can be switched between **English** and **French** with the language selector at the top right.

<!-- Live demo: add your shinyapps.io link here once deployed -->

### Features

- Upload an expression matrix and a metadata file (TSV, TXT or CSV)
- Two analysis modes:
  - **Raw counts** with [DESeq2](https://bioconductor.org/packages/DESeq2), with optional **log2FC shrinkage** (apeglm or ashr)
  - **TPM / normalized values** with [limma](https://bioconductor.org/packages/limma) on `log2(TPM + 1)` (limma-trend option)
- Optional batch / covariate correction
- **Any pair of groups** can be compared after one fit (**Apply comparison** does not refit the model)
- **Quality control**: library sizes, per-sample distributions, sample distance heatmap
- **Interactive PCA** (hover to identify samples)
- **Interactive volcano plot** and **MA plot** (hover for gene name, click for gene profile and boxplot)
- **Heatmap of the top N up- and down-regulated genes** (default 10 each, ranked by fold change or adjusted p-value, optional z-score)
- **GO / KEGG enrichment** with [clusterProfiler](https://bioconductor.org/packages/clusterProfiler) (human and mouse)
- Table of significant genes with official gene symbols and GeneCards links
- Exports: full results, significant genes, normalized matrix, enrichment (TSV), plots (PNG from the plot toolbar) and a standalone **HTML report**
- Built-in example dataset (`airway`) and a small simulated dataset in `example_data/`

### Installation

In R:

```r
install.packages(c("shiny", "ggplot2", "DT", "plotly", "rmarkdown", "BiocManager"))
BiocManager::install(c("DESeq2", "SummarizedExperiment", "limma",
                       "apeglm", "ashr", "clusterProfiler",
                       "airway", "org.Hs.eg.db", "org.Mm.eg.db"))
```

On Ubuntu, you may first need system libraries:

```bash
sudo apt install build-essential libcurl4-openssl-dev libssl-dev libxml2-dev \
  libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
  libpng-dev libtiff-dev libjpeg-dev
```

To pin package versions for reproducibility, run from the project folder (not from your home directory):

```r
renv::init(bioconductor = TRUE)
```

### Run

```r
shiny::runApp("path/to/RNAseq-shiny-explorer")
```

### Input files

**Expression matrix**: one row per gene, one column per sample. The first column holds gene identifiers. A text column such as `gene_name` is allowed: it is ignored in the analysis and used as gene symbol.

```
gene	sample1	sample2	sample3	sample4
GeneA	120	98	450	512
GeneB	0	3	10	8
```

**Metadata**: one row per sample, one column per variable. Sample names must be identical to the matrix column names.

```
sample	group	batch
sample1	control	A
sample2	control	B
sample3	treated	A
sample4	treated	B
```

Notes:

- Use **raw integer counts** for DESeq2, or choose the TPM mode for normalized values.
- At least **2 samples per group** are required (3 or more recommended).
- Pick the right organism and identifier type (Ensembl, Entrez or symbols) to get official gene symbols and to run the enrichment.
- `example_data/counts.tsv` and `example_data/metadata.tsv` are **simulated** (not real data) and are meant to try the upload.

### Usage

1. Choose the data type, load both files (or tick the example dataset).
2. Choose the variable to compare, the reference group and the group to compare.
3. Click **Run analysis**.
4. To compare another pair of groups, change the groups and click **Apply comparison**.
5. Explore the tabs: data overview, quality control, PCA, volcano plot, MA plot, heatmap, significant genes, gene boxplot, enrichment.
6. Download the tables and the HTML report from the sidebar.

### Tests

```r
setwd("path/to/RNAseq-shiny-explorer")
testthat::test_dir("tests/testthat")
```

The tests cover the analysis functions (DESeq2, limma, contrasts, shrinkage, QC), the translations (every key used in the interface exists in both languages) and the server logic. The GO / KEGG enrichment needs `clusterProfiler` and the organism annotation package, and KEGG needs an internet connection.

### Deployment (shinyapps.io)

See `deploy.R`. Create a free account on [shinyapps.io](https://www.shinyapps.io), register your token with `rsconnect::setAccountInfo()` and run the script from the project folder.

### Project structure

```
RNAseq-shiny-explorer/
├── app.R                 # user interface and server
├── R/
│   ├── i18n.R            # translations (fr / en)
│   ├── analysis.R        # analysis functions
│   └── plots.R           # plot helpers
├── report/report.Rmd     # HTML report template
├── example_data/         # small simulated dataset
├── tests/                # testthat tests
├── deploy.R              # shinyapps.io deployment
├── README.md
├── LICENSE
└── .gitignore
```

---

## Français

Une application **R Shiny** interactive pour l'analyse d'expression différentielle de données RNA-seq. Charge tes fichiers, choisis les groupes à comparer, clique sur **Lancer l'analyse** et explore les résultats. L'interface passe de l'**anglais** au **français** avec le sélecteur de langue en haut à droite.

<!-- Démo en ligne : ajoute ici ton lien shinyapps.io une fois l'application déployée -->

### Fonctionnalités

- Upload d'une matrice d'expression et d'un fichier de métadonnées (TSV, TXT ou CSV)
- Deux modes d'analyse :
  - **Comptages bruts** avec [DESeq2](https://bioconductor.org/packages/DESeq2), avec **réduction (shrinkage) des log2FC** optionnelle (apeglm ou ashr)
  - **TPM / valeurs normalisées** avec [limma](https://bioconductor.org/packages/limma) sur `log2(TPM + 1)` (option limma-trend)
- Correction optionnelle d'un effet batch / d'une covariable
- **N'importe quelle paire de groupes** peut être comparée après un seul ajustement (**Appliquer la comparaison** ne recalcule pas le modèle)
- **Contrôle qualité** : tailles des librairies, distributions par échantillon, heatmap des distances entre échantillons
- **PCA interactive** (survol pour identifier les échantillons)
- **Volcano plot** et **MA plot** interactifs (survol pour le nom du gène, clic pour sa fiche et son boxplot)
- **Heatmap des N gènes les plus sur- et sous-exprimés** (10 de chaque par défaut, classés par fold change ou p-value ajustée, z-score optionnel)
- **Enrichissement GO / KEGG** avec [clusterProfiler](https://bioconductor.org/packages/clusterProfiler) (humain et souris)
- Tableau des gènes significatifs avec symboles officiels et liens GeneCards
- Exports : résultats complets, gènes significatifs, matrice normalisée, enrichissement (TSV), graphiques (PNG via la barre d'outils) et **rapport HTML** autonome
- Jeu de données d'exemple intégré (`airway`) et petit jeu simulé dans `example_data/`

### Installation

Dans R :

```r
install.packages(c("shiny", "ggplot2", "DT", "plotly", "rmarkdown", "BiocManager"))
BiocManager::install(c("DESeq2", "SummarizedExperiment", "limma",
                       "apeglm", "ashr", "clusterProfiler",
                       "airway", "org.Hs.eg.db", "org.Mm.eg.db"))
```

Sous Ubuntu, il faut parfois installer d'abord des bibliothèques système :

```bash
sudo apt install build-essential libcurl4-openssl-dev libssl-dev libxml2-dev \
  libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
  libpng-dev libtiff-dev libjpeg-dev
```

Pour figer les versions des packages (reproductibilité), lance depuis le dossier du projet (pas depuis ton dossier personnel) :

```r
renv::init(bioconductor = TRUE)
```

### Lancer l'application

```r
shiny::runApp("chemin/vers/RNAseq-shiny-explorer")
```

### Fichiers d'entrée

**Matrice d'expression** : une ligne par gène, une colonne par échantillon. La première colonne contient les identifiants de gènes. Une colonne texte comme `gene_name` est acceptée : elle est ignorée dans l'analyse et utilisée comme symbole de gène.

**Métadonnées** : une ligne par échantillon, une colonne par variable. Les noms d'échantillons doivent être identiques aux noms de colonnes de la matrice.

Remarques :

- Utilise des **comptages bruts entiers** pour DESeq2, ou le mode TPM pour des valeurs normalisées.
- Il faut au moins **2 échantillons par groupe** (3 ou plus recommandé).
- Choisis le bon organisme et le bon type d'identifiant (Ensembl, Entrez ou symboles) pour obtenir les symboles officiels et lancer l'enrichissement.
- `example_data/counts.tsv` et `example_data/metadata.tsv` sont **simulés** (pas des données réelles) et servent à essayer l'upload.

### Utilisation

1. Choisis le type de données, charge les deux fichiers (ou coche le jeu d'exemple).
2. Choisis la variable à comparer, le groupe de référence et le groupe à comparer.
3. Clique sur **Lancer l'analyse**.
4. Pour comparer une autre paire de groupes, change les groupes et clique sur **Appliquer la comparaison**.
5. Explore les onglets : aperçu des données, contrôle qualité, PCA, volcano plot, MA plot, heatmap, gènes significatifs, boxplot d'un gène, enrichissement.
6. Télécharge les tableaux et le rapport HTML depuis la barre latérale.

### Tests

```r
setwd("chemin/vers/RNAseq-shiny-explorer")
testthat::test_dir("tests/testthat")
```

Les tests couvrent les fonctions d'analyse (DESeq2, limma, contrastes, shrinkage, QC), les traductions (chaque clé utilisée dans l'interface existe dans les deux langues) et la logique du serveur. L'enrichissement GO / KEGG nécessite `clusterProfiler` et le package d'annotation de l'organisme, et KEGG nécessite une connexion internet.

### Déploiement (shinyapps.io)

Voir `deploy.R`. Crée un compte gratuit sur [shinyapps.io](https://www.shinyapps.io), enregistre ton token avec `rsconnect::setAccountInfo()` puis lance le script depuis le dossier du projet.

---

## License / Licence

MIT, see [LICENSE](LICENSE).

## Author / Auteur

[sarrabdiri-sudo](https://github.com/sarrabdiri-sudo)
