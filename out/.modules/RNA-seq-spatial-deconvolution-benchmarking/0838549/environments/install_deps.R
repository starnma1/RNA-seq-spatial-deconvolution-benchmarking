# Installs the R packages conda can't provide into the ACTIVE env.
# Safe to run any number of times: it only installs what's missing.
#   Run:  Rscript environments/install_deps.R
# (Later, an omnibenchmark module can call this at the top of its run.R.)

options(repos = BiocManager::repositories())
has <- function(p) requireNamespace(p, quietly = TRUE)

# 1. CRAN / Bioconductor packages without conda builds on Apple Silicon
pkgs <- c("EBImage", "NMF", "wrMisc", "RcppML")
miss <- pkgs[!vapply(pkgs, has, logical(1))]
if (length(miss)) BiocManager::install(miss, update = FALSE, ask = FALSE)

# 2. CARD: repo ships prebuilt binaries and asks for C++11 (RcppArmadillo needs >= C++14)
if (!has("CARD")) {
  tmp <- tempfile("card"); dir.create(tmp)
  tgz <- file.path(tmp, "card.tar.gz")
  download.file("https://github.com/YMa-lab/CARD/archive/HEAD.tar.gz", tgz, quiet = TRUE)
  untar(tgz, exdir = tmp)
  src <- list.dirs(tmp, recursive = FALSE)[1]
  unlink(list.files(file.path(src, "src"), pattern = "\\.(o|so|dll)$", full.names = TRUE))
  for (f in list.files(file.path(src, "src"), pattern = "^Makevars", full.names = TRUE))
    writeLines(gsub("CXX11", "CXX17", readLines(f)), f)
  install.packages(src, repos = NULL, type = "source", INSTALL_opts = "--preclean")
}

# 3. GitHub-only packages (MuSiC is loaded inside CARD)
gh <- c(SPADE = "anlingUA/SPADE", presto = "immunogenomics/presto", MuSiC = "xuranw/MuSiC")
miss <- gh[!vapply(names(gh), has, logical(1))]
if (length(miss)) remotes::install_github(unname(miss), upgrade = "never")

# 4. Check
all_pkgs <- c(pkgs, "CARD", names(gh), "Seurat", "SpatialExperiment")
bad <- all_pkgs[!vapply(all_pkgs, has, logical(1))]
if (length(bad)) {
  message("\n*** FAILED to install: ", paste(bad, collapse = ", "), " ***")
  quit(status = 1)
}
message("\n*** ALL R PACKAGES OK ***")
