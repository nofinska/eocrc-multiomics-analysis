options(repos = c(CRAN = "https://cloud.r-project.org"))

if (!requireNamespace("renv", quietly = TRUE)) {
  install.packages("renv")
}

renv::activate()

# Bioconductor lock for R 4.4.x
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install(version = "3.20", ask = FALSE)

# Ensure renv uses CRAN cloud (avoid RSPM drift)
renv::settings$repos(c(CRAN = "https://cloud.r-project.org"))
renv::settings$bioconductor.version("3.20")

# Restore project packages from lockfile
renv::restore(prompt = FALSE)

cat("\n✅ renv restore complete.\n")
