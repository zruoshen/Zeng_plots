# Rscript tests/run.R
root <- local({
  files <- unlist(lapply(sys.frames(), function(f) f$ofile))
  file <- if (length(files)) tail(files, 1L) else
    sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
  if (!file.exists(file) && file.exists(basename(file))) file <- basename(file)
  dirname(dirname(normalizePath(file, mustWork = TRUE)))
})
options(warn = 2)
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

# TCR
source(file.path(root, "row_plots", "tcr_rows.R"))
local({
  dat <- read.csv(file.path(root, "example", "tcr.csv"), stringsAsFactors = FALSE)
  aa <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]
  stopifnot(identical(plot_tcr_rows(dat)$data, plot_tcr_rows(dat, palette = "rasmol")$data))
  for (key in names(tcr_palettes())) {
    pal <- tcr_palettes()[[key]]
    stopifnot(setequal(names(pal), aa), length(pal) == 20)
    p <- plot_tcr_rows(dat, palette = key)
    stopifnot(inherits(p, "ggplot"), nrow(p$data) == sum(nchar(dat$cdr3a) + nchar(dat$cdr3b)),
              identical(p$data$fill[1], unname(pal["C"])))
    save_tcr_rows(p, tempfile(fileext = ".pdf"))
  }

  one <- data.frame(id = "clone", cdr3b = "aW-.x")
  p <- plot_tcr_rows(one, palette = c(A = "green", W = "blue"))
  stopifnot(identical(p$data$fill, c("green", "blue", "white", "white", "#F3F3F3")))
  save_tcr_rows(p, tempfile(fileext = ".png"), dpi = 120)
  partial <- data.frame(id = c("one", "two", "three"), cdr3a = c("C", NA, "CAT"),
                        cdr3b = c(NA, "Q", "QF"), group = c(1, 1, 2))
  p <- plot_tcr_rows(partial, marks = data.frame(region = "cdr3a", row = 1, pos = 1))
  stopifnot(nrow(p$data) == 7, p$data$xmin[1] == p$data$xmin[2],
            p$data$xmin[5] == p$data$xmin[6], p$data$ymin[1] - p$data$ymin[2] > 2)
  save_tcr_rows(p, tempfile(fileext = ".pdf"))
  header <- list(a = c(v = "TRAV21", cdr1 = "DSAIYN", cdr2 = "IQSSQRE"))
  alpha <- subset(dat, trav == "TRAV21", select = c(id, trav, cdr3a, traj))
  p <- plot_tcr_rows(alpha, header,
                     short_genes = FALSE, marks = data.frame(region = "cdr1a", pos = 5))
  stopifnot(nrow(p$data) == sum(nchar(alpha$cdr3a)) + 13 + 3)
  save_tcr_rows(p, tempfile(fileext = ".pdf"))

  stopifnot(fails(plot_tcr_rows(dat, palette = "unknown")),
            fails(plot_tcr_rows(one, marks = data.frame(region = "cdr3b", row = 1, pos = 6))),
            fails(plot_tcr_rows(data.frame(id = "A", cdr3a = NA))),
            fails(plot_tcr_rows(data.frame(id = "A", cdr3a = "CA12"))))
  message("All tcr_rows checks passed.")
})

# BCR
source(file.path(root, "row_plots", "bcr_rows.R"))
local({
  dat <- read.csv(file.path(root, "example", "bcr.csv"), stringsAsFactors = FALSE)
  stopifnot(identical(names(bcr_palettes()), c("rasmol", "zappo", "taylor", "pastel", "okabe_ito")))
  compact <- plot_bcr_rows(dat)
  full <- plot_bcr_rows(dat, mode = "all")
  both <- plot_bcr_rows(dat, mode = "both")
  n3 <- sum(nchar(dat$cdr3h) + nchar(dat$cdr3l))
  n_all <- sum(nchar(unlist(dat[grep("^cdr", names(dat))])))
  stopifnot(inherits(compact, "ggplot"), nrow(compact$data) == n3 + 2L,
            nrow(full$data) == n_all + 2L, nrow(both$data) == n3 + n_all + 4L,
            identical(compact$data, plot_bcr_rows(dat, palette = "rasmol")$data),
            identical(.bcr_light(rep("", 4), dat$v_light, dat$j_light),
                      c("Kappa", "Kappa", "Kappa", "Lambda")))
  for (pal in names(bcr_palettes())) {
    p <- plot_bcr_rows(dat, palette = pal, show_alleles = TRUE)
    stopifnot(p$data$fill[1] == bcr_palettes()[[pal]]["S"])
    save_bcr_rows(p, tempfile(fileext = ".pdf"))
  }
  one <- data.frame(id = "A", cdr3h = "aW-.x", ighd = "IGHD1-1", isotype = "IgG")
  p <- plot_bcr_rows(one, palette = c(A = "gold", W = "blue"))
  stopifnot(identical(p$data$fill[1:5], c("gold", "blue", "white", "white", "#F3F3F3")))
  save_bcr_rows(p, tempfile(fileext = ".png"), dpi = 120)
  light <- plot_bcr_rows(dat, chains = "L", mode = "all", show_genes = FALSE)
  stopifnot(nrow(light$data) == sum(nchar(unlist(dat[c("cdr1l","cdr2l","cdr3l")]))) + 1L)
  partial <- data.frame(id = c("x", "y", "z"), group = c(1, 1, 2),
                        cdr3h = c("SY", NA, "F"), cdr3l = c(NA, "AG", "Q"))
  p <- plot_bcr_rows(partial, marks = data.frame(region = "cdr3h", row = 1, pos = 2))
  stopifnot(nrow(p$data) == 8, p$data$xmin[1] == p$data$xmin[3],
            p$data$xmin[5] == p$data$xmin[7])
  marked <- plot_bcr_rows(dat, "both", marks = data.frame(region = c("cdr1h","cdr3l"),
                                                          row = c(2, 4), pos = c(3, 1)))
  save_bcr_rows(marked, tempfile(fileext = ".pdf"))
  stopifnot(fails(plot_bcr_rows(dat, palette = "unknown")),
            fails(plot_bcr_rows(transform(dat, light_type = "IGK"))),
            fails(plot_bcr_rows(one, "all")),
            fails(plot_bcr_rows(one, marks = data.frame(region = "cdr3h", row = 1, pos = 6))),
            fails(plot_bcr_rows(data.frame(id = "a", cdr3l = NA))),
            fails(plot_bcr_rows(data.frame(id = "a", cdr3l = "G2"))))
  message("All bcr_rows checks passed.")
})

# HLA
source(file.path(root, "row_plots", "hla_rows.R"))
local({
  d <- read.csv(file.path(root, "example", "hla.csv"), stringsAsFactors = FALSE)
  stopifnot(nrow(d) == 7L, d$pos116[1] == "D", d$pos116[2] == "H",
            identical(d$pos114[3:4], c("H", "D")), identical(d$pos116[3:4], c("D", "Y")))
  p <- plot_hla_rows(d, positions = c(77, 114, 116, 152))
  stopifnot(inherits(p, "ggplot"), nrow(p$data) == 7*4 + 2,
            identical(rowSums(matrix(p$data$fill[1:28] != "#F2F3F5", 7)),
                      c(4, 1, 2, 4, 1, 0, 2)))
  full <- plot_hla_rows(d)
  stopifnot(identical(full$data, plot_hla_rows(d, palette = "rasmol")$data))
  stopifnot(identical(full$data$fill[71:77], c("#C8C8C8", "#F2F3F5", "#EBEBEB",
             "#EBEBEB", rep("#F2F3F5", 3))))
  stack <- combine_hla_rows(full, plot_hla_rows(d, mode = "all"), p)
  stopifnot(length(stack$layers) == 3L)
  save_hla_rows(stack, tempfile(fileext = ".pdf"))
  for (key in names(hla_palettes())) {
    p <- plot_hla_rows(d, reference = "HLA-B*27:09", positions = 116, palette = key)
    stopifnot(p$data$fill[1] == hla_palettes()[[key]]["H"], p$data$fill[2] == hla_palettes()[[key]]["D"])
    save_hla_rows(p, tempfile(fileext = ".pdf"))
  }
  p <- plot_hla_rows(d, mode = "all", palette = c(Y = "gold"))
  stopifnot(p$data$fill[1] == "gold", nrow(p$data) == 7*11 + 3)
  save_hla_rows(p, tempfile(fileext = ".png"), dpi = 120)
  unknown <- data.frame(allele = c("ref", "a", "b"), pos116 = c("d", "X", NA))
  p <- plot_hla_rows(unknown, domains = FALSE)
  stopifnot(identical(p$data$fill, c("#E60A0A", "white", "white")))
  stopifnot(fails(plot_hla_rows(d, reference = "unknown")),
            fails(plot_hla_rows(d, positions = c(77, 77))),
            fails(plot_hla_rows(d, positions = 150)),
            fails(plot_hla_rows(unknown, reference = "a")),
            fails(plot_hla_rows(rbind(d, d))))
  message("All hla_rows checks passed.")
})

# PEPTIDE
source(file.path(root, "row_plots", "peptide_rows.R"))
local({
  d <- read.csv(file.path(root, "example", "peptide.csv"), stringsAsFactors = FALSE)
  p <- plot_peptide_rows(d)
  stopifnot(sum(p$layers[[2]]$geom_params$grob$labels$label == "HLA-B*27:05") == 4L,
            identical(.peptide_hla(c("HLA-B*27:05", "B*27:05:02:01", "HLA-B2705", "B2705")),
                      rep("HLA-B*27:05", 4)),
            identical(.peptide_hla(c("A*02:01", "C*07:02", "HLA-B*27:09", "A*02:101", "")),
                      c("HLA-A*02:01", "HLA-C*07:02", "HLA-B*27:09", "HLA-A*02:101", "")))
  stopifnot(inherits(p, "ggplot"), nrow(p$data) == 39L,
            identical(p$data, plot_peptide_rows(d, palette = "rasmol")$data))
  for (key in names(peptide_palettes())) {
    dp <- plot_peptide_rows(d[1:2, ], "differences", reference = "4G8G", palette = key)
    pal <- peptide_palettes()[[key]]
    stopifnot(dp$data$fill[6] == pal["L"], dp$data$fill[16] == pal["M"],
              sum(dp$data$fill == "#F2F3F5") == 9)
  }
  revp <- plot_peptide_rows(d[1:2, ], "differences", reference = "4G9F",
                            marks = data.frame(row = 1, pos = 6))
  stopifnot(revp$data$fill[6] == "#E6E600")
  letters <- revp$layers[[2]]$geom_params$grob$labels
  stopifnot(letters$x[letters$label == "*"] == revp$data$x[16],
            letters$y[letters$label == "*"] > revp$data$y[16])
  for (align in c("N","C","both")) {
    pp <- plot_peptide_rows(d, align = align)
    x <- pp$data$x
    stopifnot((x[1] == x[21]) == (align != "C"), (x[10] == x[29]) == (align != "N"))
    if (align == "both") stopifnot(!x[6] %in% x[21:29])
  }
  single <- data.frame(id = "one", peptide = "a -x.F")
  m <- plot_peptide_rows(single, palette = c(A = "red", F = "gold"), marks = data.frame(row = 1, pos = 3))
  stopifnot(identical(m$data$fill[1:5], c("red","white","#E0E4EA","white","gold")))
  z <- m$layers[[2]]$geom_params$grob$labels
  stopifnot(z$x[z$label == "*"] == m$data$x[5], "3" %in% z$label)
  alt <- data.frame(id = d$id, epitope = d$peptide, epitope_species = d$source, mhc_a = d$hla, group = d$group)
  stopifnot(identical(plot_peptide_rows(alt)$data, p$data))
  combo <- combine_peptide_rows(p, revp, m)
  save_peptide_rows(combo, tempfile(fileext = ".pdf"))
  save_peptide_rows(combo, tempfile(fileext = ".png"), dpi = 120)
  stopifnot(fails(plot_peptide_rows(d, "differences")),
            fails(plot_peptide_rows(transform(d, hla = "HLA-B*27"))),
            fails(plot_peptide_rows(transform(alt, mhc_a = "HLA-B27"))),
            fails(plot_peptide_rows(d[1:2, ], "differences", reference = "missing")),
            fails(plot_peptide_rows(d, marks = data.frame(row = 3, pos = 10))),
            fails(plot_peptide_rows(single, palette = "no such palette")),
            fails(plot_peptide_rows(transform(single, peptide = "A2"))),
            fails(plot_peptide_rows(transform(single, peptide = NA))))
  message("All peptide_rows checks passed.")
})

stopifnot(identical(tcr_palettes(), bcr_palettes()),
          identical(tcr_palettes(), hla_palettes()),
          identical(tcr_palettes(), peptide_palettes()))
