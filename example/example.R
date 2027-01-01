# Run with source("example/example.R") or Rscript example/example.R.
example_dir <- local({
  files <- unlist(lapply(sys.frames(), function(f) f$ofile))
  file <- if (length(files)) tail(files, 1L) else
    sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
  if (!file.exists(file) && file.exists(basename(file))) file <- basename(file)
  dirname(normalizePath(file, mustWork = TRUE))
})
root <- dirname(example_dir)
source(file.path(root, "row_plots", "tcr_rows.R"))
source(file.path(root, "row_plots", "bcr_rows.R"))
source(file.path(root, "row_plots", "hla_rows.R"))
source(file.path(root, "row_plots", "peptide_rows.R"))

# TCR
tcr <- read.csv(file.path(example_dir, "tcr.csv"), stringsAsFactors = FALSE)
tcr$group <- tcr$epitope_species
p_tcr <- plot_tcr_rows(tcr, group_gap = 1)

# BCR
bcr <- read.csv(file.path(example_dir, "bcr.csv"), stringsAsFactors = FALSE)
p_bcr <- plot_bcr_rows(bcr, mode = "both")

# HLA
hla <- read.csv(file.path(example_dir, "hla.csv"), stringsAsFactors = FALSE)
ref <- "HLA-B*27:05"
hla_diff <- plot_hla_rows(hla, reference = ref, title = "A   Differences")
hla_all <- plot_hla_rows(hla, reference = ref, mode = "all", title = "B   All residues")
focus <- subset(hla, allele %in% paste0("HLA-B*27:", c("05", "09", "04", "06")))
hla_focus <- plot_hla_rows(focus, positions = c(77, 114, 116, 152, 211),
                           reference = ref, title = "C   Selected sites")
p_hla <- combine_hla_rows(hla_diff, hla_all, hla_focus)

# Peptide
peptide <- read.csv(file.path(example_dir, "peptide.csv"), stringsAsFactors = FALSE)
peptide_all <- plot_peptide_rows(peptide, id_title = "PDB", title = "A   Peptides by structure")
peptide_diff <- plot_peptide_rows(subset(peptide, source == "HIV-1"), mode = "differences",
                                  reference = "4G8G", id_title = "PDB",
                                  title = "B   KK10 variants relative to 4G8G",
                                  bar_colour = "#C4982F")
p_peptide <- combine_peptide_rows(peptide_all, peptide_diff)

# Save the figures next to their input tables.
for (ext in c("png", "pdf")) {
  save_tcr_rows(p_tcr, file.path(example_dir, paste0("tcr.", ext)), width = 7.5)
  save_bcr_rows(p_bcr, file.path(example_dir, paste0("bcr.", ext)), width = 7.5)
  save_hla_rows(p_hla, file.path(example_dir, paste0("hla.", ext)), width = 6)
  save_peptide_rows(p_peptide, file.path(example_dir, paste0("peptide.", ext)), width = 6)
}

# Show the same twenty residues in every palette.
palettes <- tcr_palettes()
aa <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]
key <- do.call(rbind, lapply(names(palettes), function(scheme) {
  fill <- unname(palettes[[scheme]][aa])
  data.frame(scheme, aa, pos = seq_along(aa), fill, ink = .tcr_contrast(fill))
}))
key$scheme <- factor(key$scheme, levels = rev(names(palettes)))
swatches <- ggplot2::ggplot(key, ggplot2::aes(pos, scheme)) +
  ggplot2::geom_tile(ggplot2::aes(fill = fill), height = .85) +
  ggplot2::geom_text(ggplot2::aes(label = aa, colour = ink), size = 4.5) +
  ggplot2::scale_fill_identity() + ggplot2::scale_colour_identity() +
  ggplot2::scale_x_continuous(expand = ggplot2::expansion(add = 1)) +
  ggplot2::coord_fixed(ratio = 1.3) +
  ggplot2::theme_void() +
  ggplot2::theme(axis.text.y = ggplot2::element_text(size = 12, hjust = 1),
                 plot.margin = ggplot2::margin(6, 6, 6, 14))
.tcr_ggsave(file.path(example_dir, "palettes.png"), swatches, width = 8,
            height = .45 * length(palettes) + .1, dpi = 150, bg = "white")

if (interactive()) {
  print(p_tcr)
  print(p_bcr)
  print(p_hla)
  print(p_peptide)
}
