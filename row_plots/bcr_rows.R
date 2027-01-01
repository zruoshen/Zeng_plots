# Paired immunoglobulin CDRs. Reuse the TCR palette, label sizing and export
# helpers without attaching the TCR interface to the user's workspace.
.bcr_style <- local({
  files <- unlist(lapply(sys.frames(), function(f) f$ofile))
  root <- if (length(files)) dirname(normalizePath(tail(files, 1))) else "."
  shared <- file.path(root, "tcr_rows.R")
  if (!file.exists(shared)) stop("Keep tcr_rows.R next to bcr_rows.R.")
  env <- new.env()
  sys.source(shared, envir = env)
  env
})
bcr_palettes <- .bcr_style$tcr_palettes
makeContent.bcr_letters <- .bcr_style$makeContent.tcr_letters

# A light chain can be kappa or lambda. Check explicit annotations against
# the gene prefixes, but leave an unannotated light chain unclassified.
.bcr_light <- function(type, v, j) {
  type <- toupper(type)
  type[type %in% c("K", "KAPPA", "Κ")] <- "IGK"
  type[type %in% c("L", "LAMBDA", "Λ")] <- "IGL"
  if (!all(type %in% c("", "IGK", "IGL"))) stop("light_type must be IGK or IGL.")
  for (gene in list(v, j)) {
    prefix <- toupper(substr(gene, 1, 3))
    known <- prefix %in% c("IGK", "IGL")
    conflict <- which(known & nzchar(type) & prefix != type)
    if (length(conflict)) stop("Conflicting kappa/lambda annotations at row ", conflict[1])
    type[known] <- prefix[known]
  }
  ifelse(type == "IGK", "Kappa", ifelse(type == "IGL", "Lambda", ""))
}

plot_bcr_rows <- function(data, mode = c("cdr3", "all", "both"), chains = NULL,
                          palette = "rasmol", show_genes = TRUE, show_alleles = FALSE,
                          marks = NULL, group_gap = 1, row_gap = .16,
                          family = "sans", text_colour = NULL,
                          bar_colours = c(h = "#C4982F", l = "#2698B6")) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Please install ggplot2.")
  mode <- match.arg(mode)
  if (!is.data.frame(data) || !nrow(data) || !"id" %in% names(data))
    stop("Supply a non-empty data.frame with an id column.")
  n <- nrow(data)
  field <- function(key) {
    x <- data[[key]]
    if (is.null(x)) return(rep("", n))
    x <- trimws(as.character(x))
    x[is.na(x)] <- ""
    x
  }
  ids <- field("id")
  if (any(!nzchar(ids))) stop("Each antibody needs an id.")
  if (is.null(chains)) chains <- c("h", "l")[c("cdr3h", "cdr3l") %in% names(data)]
  chains <- tolower(chains)
  if (!length(chains) || anyDuplicated(chains) || !all(chains %in% c("h", "l")))
    stop("Supply cdr3h and/or cdr3l and select chains with 'h' or 'l'.")
  if (!all(chains %in% names(bar_colours))) stop("Name bar_colours by chain (h, l).")
  for (gap in list(group_gap, row_gap))
    if (!is.numeric(gap) || length(gap) != 1L || !is.finite(gap) || gap < 0)
      stop("Gaps must be finite, non-negative numbers.")
  pal <- .bcr_style$.tcr_palette(palette)
  loops <- if (mode == "cdr3") 3L else 1:3
  seqs <- list()
  for (ch in chains) {
    for (k in loops) {
      key <- paste0("cdr", k, ch)
      if (!key %in% names(data)) stop("Missing column: ", key)
      s <- toupper(gsub("[[:space:]]", "", field(key)))
      bad <- which(grepl("[^A-Z.*-]", s))
      if (length(bad)) stop("Invalid sequence in ", key, " at row ", bad[1])
      seqs[[key]] <- s
    }
  }
  observed <- lapply(paste0("cdr3", chains), function(k) nzchar(seqs[[k]]))
  if (any(!Reduce(`|`, observed))) stop("Each row needs at least one selected CDR3.")
  light <- if ("l" %in% chains)
    .bcr_light(field("light_type"), field("v_light"), field("j_light"))
  gene <- function(key) {
    g <- field(key)
    if (!show_alleles) g <- sub("\\*[0-9]+$", "", g)
    g
  }

  # Position counts include supplied gaps. Each CDR belongs to one row.
  group <- field("group")
  gaps <- c((group[-1L] != group[-n]) * group_gap, 0)
  if ("gap_after" %in% names(data)) {
    extra <- data[["gap_after"]]
    if (!is.numeric(extra) || any(!is.na(extra) & (!is.finite(extra) | extra < 0)))
      stop("gap_after must contain non-negative numbers or NA.")
    gaps[!is.na(extra)] <- extra[!is.na(extra)]
  }
  if (!is.null(marks)) {
    if (!is.data.frame(marks) || !all(c("region", "row", "pos") %in% names(marks)))
      stop("marks needs region, row and pos columns.")
    marks$region <- tolower(as.character(marks$region))
    if (!all(marks$region %in% names(seqs))) stop("Mark region is not displayed.")
    for (v in list(marks$row, marks$pos))
      if (!is.numeric(v) || any(!is.finite(v) | v < 1 | v != floor(v)))
        stop("Mark rows and positions must be positive integers.")
    if (!"label" %in% names(marks)) marks$label <- rep("*", nrow(marks))
    for (i in seq_len(nrow(marks))) {
      r <- marks$row[i]
      if (r > n || marks$pos[i] > nchar(seqs[[marks$region[i]]][r]))
        stop("Mark outside sequence at mark ", i)
    }
  }

  labels <- tiles <- list()
  label <- function(x, y, text, size = 1.04, just = .5, ink = "black", face = 1L) {
    labels[[length(labels) + 1L]] <<- data.frame(
      x, y, label = as.character(text), size, hjust = just, colour = ink, face)
  }
  block <- function(left, y, width, height, fill) {
    tiles[[length(tiles) + 1L]] <<- data.frame(xmin = left, xmax = left + width,
      ymin = -y - height / 2, ymax = -y + height / 2, fill = unname(fill))
  }
  # A compact view puts H3 and L3 side by side. The full view gives each
  # chain its own panel, since the first two CDRs also vary by antibody.
  panels <- if (mode == "cdr3") list(chains) else as.list(chains)
  if (mode == "both" && length(chains) == 2L) panels <- c(list(chains), panels)
  top <- 0
  width <- 0
  for (panel in panels) {
    displayed <- if (length(panel) == 2L) 3L else loops
    heading <- top + 1.05
    padding <- gaps
    if (!is.null(marks)) {
      keys <- as.vector(outer(paste0("cdr", displayed), panel, paste0))
      rows <- marks$row[marks$region %in% keys]
      padding[rows] <- pmax(padding[rows], 1.1)
    }
    y <- heading + 1.72 + c(0, cumsum((1.07 + row_gap + padding)[-n]))
    cursor <- .72
    column <- function(title, values, size = 1, required = FALSE) {
      if (!required && !any(nzchar(values))) return()
      span <- max(.bcr_style$.tcr_widths(c(title, values))) * max(1, size) / 1.18
      label(cursor, heading, title, .94, 0, face = 2L)
      label(cursor, y, values, size, 0)
      cursor <<- cursor + span + 1
    }
    name <- if (length(panel) == 2) "Antibody" else if (panel == "h") "Heavy chain" else "Light chain"
    column(name, ids, 1.08, TRUE)
    column("Isotype", field("isotype"))
    for (ch in panel) {
      heavy <- ch == "h"
      suffix <- toupper(ch)
      start <- cursor
      if (!heavy) column("Type", light)
      if (show_genes) {
        column(paste0("V", suffix), gene(if (heavy) "ighv" else "v_light"))
        if (heavy) column("DH", gene("ighd"))
      }
      for (k in displayed) {
        key <- paste0("cdr", k, ch)
        s <- seqs[[key]]
        len <- nchar(s)
        span <- max(4, len)
        label(cursor + span / 2, heading, paste0("CDR-", suffix, k), .94, face = 2L)
        if (sum(len)) {
          aa <- unlist(strsplit(s, "", fixed = TRUE), use.names = FALSE)
          x <- cursor + sequence(len) - 1
          yy <- rep(y, len)
          fill <- unname(pal[aa])
          fill[is.na(fill)] <- "#F3F3F3"
          fill[aa %in% c("-", ".")] <- "white"
          ink <- if (is.null(text_colour)) .bcr_style$.tcr_contrast(fill) else text_colour
          block(x, yy, 1, 1.07, fill)
          label(x + .5, yy + .018, aa, ifelse(aa == "W", .96, 1.04), ink = ink)
        }
        for (i in which(marks$region == key))
          label(cursor + marks$pos[i] - .5, y[marks$row[i]] + 1.25, marks$label[i], 1.45)
        cursor <- cursor + span + .85
      }
      if (show_genes) column(paste0("J", suffix), gene(if (heavy) "ighj" else "j_light"))
      block(start, heading + .77, cursor - start - .85, .105, bar_colours[[ch]])
      cursor <- cursor + .55
    }
    width <- max(width, cursor - .65)
    top <- y[n] + padding[n] + 1.55
  }
  height <- top - .30
  letters <- grid::gTree(labels = do.call(rbind, labels), family = family,
                         columns = width, rows = height, cl = "bcr_letters")
  p <- ggplot2::ggplot(do.call(rbind, tiles)) +
    ggplot2::geom_rect(ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin,
                                    ymax = ymax, fill = fill), colour = NA) +
    ggplot2::scale_fill_identity() +
    ggplot2::annotation_custom(letters) +
    ggplot2::coord_fixed(xlim = c(0, width), ylim = c(-height, 0), expand = FALSE) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
  attr(p, "bcr_size") <- c(width, height)
  p
}

save_bcr_rows <- function(plot, file, width = NULL, dpi = 300, ...) {
  size <- attr(plot, "bcr_size")
  if (is.null(size)) stop("Expected a plot from plot_bcr_rows().")
  if (is.null(width)) width <- size[1] * .14
  .bcr_style$.tcr_ggsave(file, plot = plot, width = width, height = width * size[2] / size[1],
                         units = "in", dpi = dpi, bg = "white", ...)
}
