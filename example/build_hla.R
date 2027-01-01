# Rebuild from the local IPD-IMGT/HLA 3.66.0 release.
folder <- local({
  files <- unlist(lapply(sys.frames(), function(f) f$ofile))
  file <- if (length(files)) tail(files, 1L) else
    sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
  if (!file.exists(file) && file.exists(basename(file))) file <- basename(file)
  dirname(normalizePath(file, mustWork = TRUE))
})
path <- commandArgs(trailingOnly = TRUE)
if (!length(path)) path <- file.path(folder, "..", "database", "IMGTHLA-3660", "fasta", "B_prot.fasta")
stopifnot(length(path) == 1L, file.exists(path))
lines <- readLines(path, warn = FALSE)
headers <- which(startsWith(lines, ">"))
fields <- strsplit(lines[headers], " ", fixed = TRUE)
accessions <- sub("^>HLA:", "", vapply(fields, "[", "", 1L))
alleles <- vapply(fields, "[", "", 2L)
# Longer allele names can change between releases; select stable accessions.
ids <- c("HLA00225", "HLA00230", "HLA00223", "HLA00227", "HLA00221", "HLA00222", "HLA00228")
indices <- match(ids, accessions)
if (anyNA(indices)) stop("Missing records: ", paste(ids[is.na(indices)], collapse = ", "))
chosen <- alleles[indices]
end <- c(headers[-1] - 1L, length(lines))
protein <- vapply(indices, function(i) paste0(lines[(headers[i]+1):end[i]], collapse = ""), "")
# These seven records are complete, ungapped and share a 24-residue leader.
stopifnot(all(nchar(protein) == 362L), all(substr(protein, 25, 31) == "GSHSMRY"))
mature <- substring(protein, 25)
aa <- do.call(rbind, strsplit(mature, "", fixed = TRUE))
sites <- which(colSums(aa != aa[rep(1L, nrow(aa)), ]) > 0)
out <- data.frame(allele = paste0("HLA-", substr(chosen, 1, 7)), record = chosen,
                  accession = accessions[indices])
out[paste0("pos", sites)] <- as.data.frame(aa[, sites, drop = FALSE])
write.csv(out, file.path(folder, "hla.csv"), row.names = FALSE, quote = FALSE)
