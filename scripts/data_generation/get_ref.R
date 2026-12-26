# Download the processed scRNA-seq reference from Zenodo

# path to dataset
url <- "https://zenodo.org/records/25532835/files/tumour_counts.rds?download=1"

# used in sanity check for proper download (checksums stores integrity of a file)*
md5 <- "f917cb971253e0b49acfed5f1ad9ff5e"   

# Omnibenchmark passes "--output ref.counts=<path>"; the path ends in tumour_counts.rds
args <- commandArgs(trailingOnly = TRUE)
out  <- sub(".*ref\\.counts=", "", grep("ref.counts=", args, fixed = TRUE, value = TRUE))

# sanity check
stopifnot(length(out) == 1)

# create directory 
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)


# default time for download is 60s; too short for dataset of size ~400Mb
options(timeout = 3600)  
download.file(url, out, mode = "wb")

# Sanity check: the downloaded file must be identical to the uploaded one*
if (!identical(unname(tools::md5sum(out)), md5)) stop("Checksum mismatch: ", out)