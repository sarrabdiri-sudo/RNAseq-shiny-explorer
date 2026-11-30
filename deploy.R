# Deploy the app to shinyapps.io (free account: https://www.shinyapps.io)
# Run once from the project root, after creating an account:
#
#   rsconnect::setAccountInfo(name = "<account>", token = "<token>", secret = "<secret>")
#
# (the token and secret are in shinyapps.io > Account > Tokens; never commit them)

if (!requireNamespace("rsconnect", quietly = TRUE)) install.packages("rsconnect")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

# Bioconductor packages must be resolved from the Bioconductor repositories
options(repos = BiocManager::repositories())

rsconnect::deployApp(
  appDir = ".",
  appName = "rnaseq-shiny-explorer",
  appFiles = c("app.R", "R", "report", "example_data"),
  forceUpdate = TRUE
)
