# RNA-seq Explorer (R Shiny)

[English](#english) | [Français](#français)

---

## English

An interactive **R Shiny** app for differential expression analysis of RNA-seq data. Upload your files, choose the groups to compare, click **Run analysis**, and explore the results. The interface can be switched between **English** and **French** with the language selector at the top right.

### Features

- Upload an expression matrix and a metadata file (TSV, TXT or CSV)
- Two analysis modes:
  - **Raw counts** with [DESeq2](https://bioconductor.org/packages/DESeq2)
  - **TPM / normalized values** with [limma](https://bioconductor.org/packages/limma) on `log2(TPM + 1)`
- **Interactive PCA** (hover to identify samples)
- **Interactive volcano plot** (hover for gene name, click for gene profile and boxplot)
- **Heatmap of the top N up- and down-regulated genes** (default 10 each, ranked by fold change or adjusted p-value, optional z-score)
- Table of significant genes with official gene symbols and GeneCards links
- Export of results as TSV
- Built-in example dataset (`airway`)

### Installation

In R:

```r
install.packages(c("shiny", "ggplot2", "DT", "plotly", "BiocManager"))
BiocManager::install(c("DESeq2", "SummarizedExperiment", "limma",
                       "airway", "org.Hs.eg.db", "org.Mm.eg.db"))
```

On Ubuntu, you may first need system libraries:

```bash
sudo apt install build-essential libcurl4-openssl-dev libssl-dev libxml2-dev \
  libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
  libpng-dev libtiff-dev libjpeg-dev
```

### Run

```r
shiny::runApp("path/to/rnaseq-shiny-explorer")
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
- Pick the right organism and identifier type (Ensembl, Entrez or symbols) to get official gene symbols.

### Usage

1. Choose the data type, load both files (or tick the example dataset).
2. Choose the variable to compare, the reference group and the group to compare.
3. Click **Run analysis**.
4. Explore the tabs: data overview, PCA, volcano plot, heatmap, significant genes, gene boxplot.

### Project structure

```
rnaseq-shiny-explorer/
├── app.R
├── README.md
└── .gitignore
```

---

## Français

Une application **R Shiny** interactive pour l'analyse d'expression différentielle de données RNA-seq. Charge tes fichiers, choisis les groupes à comparer, clique sur **Lancer l'analyse** et explore les résultats. L'interface passe de l'**anglais** au **français** avec le sélecteur de langue en haut à droite.

### Fonctionnalités

- Upload d'une matrice d'expression et d'un fichier de métadonnées (TSV, TXT ou CSV)
- Deux modes d'analyse :
  - **Comptages bruts** avec [DESeq2](https://bioconductor.org/packages/DESeq2)
  - **TPM / valeurs normalisées** avec [limma](https://bioconductor.org/packages/limma) sur `log2(TPM + 1)`
- **PCA interactive** (survol pour identifier les échantillons)
- **Volcano plot interactif** (survol pour le nom du gène, clic pour sa fiche et son boxplot)
- **Heatmap des N gènes les plus sur- et sous-exprimés** (10 de chaque par défaut, classés par fold change ou p-value ajustée, z-score optionnel)
- Tableau des gènes significatifs avec symboles officiels et liens GeneCards
- Export des résultats en TSV
- Jeu de données d'exemple intégré (`airway`)

### Installation

Dans R :

```r
install.packages(c("shiny", "ggplot2", "DT", "plotly", "BiocManager"))
BiocManager::install(c("DESeq2", "SummarizedExperiment", "limma",
                       "airway", "org.Hs.eg.db", "org.Mm.eg.db"))
```

Sous Ubuntu, il faut parfois installer d'abord des bibliothèques système :

```bash
sudo apt install build-essential libcurl4-openssl-dev libssl-dev libxml2-dev \
  libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
  libpng-dev libtiff-dev libjpeg-dev
```

### Lancer l'application

```r
shiny::runApp("chemin/vers/rnaseq-shiny-explorer")
```

### Fichiers d'entrée

**Matrice d'expression** : une ligne par gène, une colonne par échantillon. La première colonne contient les identifiants de gènes. Une colonne texte comme `gene_name` est acceptée : elle est ignorée dans l'analyse et utilisée comme symbole de gène.

**Métadonnées** : une ligne par échantillon, une colonne par variable. Les noms d'échantillons doivent être identiques aux noms de colonnes de la matrice.

Remarques :

- Utilise des **comptages bruts entiers** pour DESeq2, ou le mode TPM pour des valeurs normalisées.
- Il faut au moins **2 échantillons par groupe** (3 ou plus recommandé).
- Choisis le bon organisme et le bon type d'identifiant (Ensembl, Entrez ou symboles) pour obtenir les symboles officiels.

### Utilisation

1. Choisis le type de données, charge les deux fichiers (ou coche le jeu d'exemple).
2. Choisis la variable à comparer, le groupe de référence et le groupe à comparer.
3. Clique sur **Lancer l'analyse**.
4. Explore les onglets : aperçu des données, PCA, volcano plot, heatmap, gènes significatifs, boxplot d'un gène.

---

## Author / Auteur

[sarrabdiri-sudo](https://github.com/sarrabdiri-sudo)
