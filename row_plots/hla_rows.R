# Site-by-site comparisons of HLA residues. Reuse the TCR colours and
# text metrics without loading TCR functions into the caller's workspace.
.hla_style <- local({
  files <- unlist(lapply(sys.frames(), function(frame) frame$ofile))
  root <- if (length(files)) dirname(normalizePath(tail(files, 1))) else "."
  shared <- file.path(root, "tcr_rows.R")
  if (!file.exists(shared)) stop("Keep tcr_rows.R next to hla_rows.R.")
  env <- new.env()
  sys.source(shared, envir = env)
  env
})
hla_palettes <- .hla_style$tcr_palettes

# Font sizes follow the fixed panel at render time, including when resized.
makeContent.hla_labels <- function(x) {
  pt <- grid::convertWidth(grid::unit(1 / x$width, "npc"), "bigpts", valueOnly = TRUE)
  z <- x$labels
  txt <- grid::textGrob(z$text, x = z$x / x$width, y = 1 - z$y / x$height,
                        hjust = z$just, gp = grid::gpar(fontsize = z$size * pt,
                        fontface = z$face, fontfamily = x$family, col = z$ink))
  children <- grid::gList(txt)
  if (length(x$domains)) {
    # Plotmath keeps Greek labels portable on the standard R PDF device.
    titles <- expression(alpha[1], alpha[2], alpha[3])
    dom <- grid::textGrob(titles[x$domains], x = x$centers / x$width,
                          y = 1 - .85 / x$height,
                          gp = grid::gpar(fontsize = pt * 1.12, col = "#222222"))
    children <- grid::gList(txt, dom)
  }
  grid::setChildren(x, children)
}

plot_hla_rows <- function(data, positions = NULL, reference = NULL,
                          mode = c("differences", "all"), palette = "rasmol",
                          domains = TRUE, row_gap = .16, family = "sans",
                          text_colour = NULL, title = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Please install ggplot2.")
  mode <- match.arg(mode)
  if (!is.data.frame(data) || !nrow(data) || !"allele" %in% names(data))
    stop("Supply a non-empty data.frame with an allele column.")
  alleles <- trimws(as.character(data$allele))
  if (anyNA(alleles) || any(!nzchar(alleles)) || anyDuplicated(alleles))
    stop("Allele names must be non-empty and unique.")
  if (is.null(reference)) reference <- alleles[1]
  if (length(reference) != 1L || !reference %in% alleles)
    stop("The reference must match an allele in the table.")
  if (!is.numeric(row_gap) || length(row_gap) != 1L || !is.finite(row_gap) || row_gap < 0)
    stop("row_gap must be a non-negative number.")
  available <- grep("^pos[1-9][0-9]*$", names(data), value = TRUE)
  if (is.null(positions)) positions <- sort(as.integer(sub("^pos", "", available)))
  if (!is.numeric(positions) || !length(positions) || any(!is.finite(positions)) ||
      any(positions < 1 | positions != floor(positions)) || any(diff(positions) <= 0))
    stop("Supply increasing, unique positive positions or columns named pos59, pos77, etc.")
  cols <- paste0("pos", positions)
  if (!all(cols %in% available)) stop("Missing columns: ", paste(setdiff(cols, available), collapse = ", "))
  if (domains && max(positions) > 274) stop("For sites outside 1-274, use domains = FALSE.")

  # Compare in matrix form before flattening the columns for ggplot.
  ref <- match(reference, alleles)
  rows <- c(ref, setdiff(seq_along(alleles), ref))
  alleles <- alleles[rows]
  residues <- as.matrix(data[rows, cols, drop = FALSE])
  residues[] <- toupper(trimws(residues))
  residues[is.na(residues) | residues == ""] <- "?"
  if (any(!grepl("^[A-Z?-]$", residues))) stop("Each site must be a single amino acid, gap or unknown.")
  n <- nrow(residues)
  m <- ncol(residues)
  aa <- as.vector(residues)
  known <- !aa %in% c("?", "X")
  if (mode == "differences" && any(residues[1, ] %in% c("?", "X")))
    stop("Unknown residue in the reference. Choose a different reference or mode = 'all'.")
  changed <- known & aa != rep(residues[1, ], each = n)
  is_ref <- rep(seq_len(n) == 1L, m)
  coloured <- known & (is_ref | changed | mode == "all")
  pal <- .hla_style$.tcr_palette(palette)
  fill <- unname(pal[aa])
  fill[is.na(fill)] <- "#E0E4EA"
  fill[!coloured] <- "#F2F3F5"
  fill[!known] <- "white"
  ink <- .hla_style$.tcr_contrast(fill)
  if (!is.null(text_colour)) ink[] <- text_colour
  if (is.null(text_colour)) ink[!coloured & !is_ref] <- "#68707A"

  # The coordinates are mature class I heavy-chain positions, not FASTA offsets.
  domain <- if (domains) 1L + (positions > 90) + (positions > 182) else rep(1L, m)
  site_w <- max(1.38, .48 + .36 * max(nchar(positions)))
  start <- max(.hla_style$.tcr_widths(c(alleles, "Allele"))) * .98 + 2.22
  if (!is.null(title)) start <- max(start, .hla_style$.tcr_widths(title) * .88 + 1.2)
  x <- start + (seq_len(m) - .5) * site_w + .48 * (match(domain, unique(domain)) - 1)
  title_y <- if (domains || !is.null(title)) 2.08 else .84
  y <- title_y + 1.28 + (seq_len(n) - 1) * (1.18 + row_gap)
  if (mode == "differences" && n > 1) y[-1] <- y[-1] + .22
  width <- max(x) + site_w / 2 + .68
  height <- max(y) + 1.19

  boxes <- data.frame(x = rep(x, each = n), y = rep(y, m), w = site_w - .045,
                      h = 1.18, fill = fill)
  # Very pale residues (e.g. G at 211) need an edge against matching grey cells.
  outline <- mode == "differences" & changed & colMeans(grDevices::col2rgb(fill)) > 225
  ids <- if (domains) unique(domain) else integer()
  centers <- numeric()
  for (i in ids) {
    span <- range(x[domain == i])
    centers <- c(centers, mean(span))
    boxes <- rbind(boxes, data.frame(x = mean(span), y = 1.48,
                   w = diff(span) + site_w - .045, h = .10,
                   fill = c("#C4982F", "#2698B6", "#7369A8")[i]))
  }
  label <- function(x, y, text, size, ink = "#20242A", face = 1L, just = .5)
    data.frame(x, y, text = as.character(text), size, ink, face, just)
  row_face <- ifelse(seq_len(n) == 1L & mode == "differences", 2L, 1L)
  labels <- rbind(
    label(.64, title_y, "Allele", .78, just = 0),
    label(.64, y, alleles, 1.02, face = row_face, just = 0),
    label(x, title_y, positions, .79),
    label(rep(x, each = n), rep(y, m), aa, 1.02, ink,
          ifelse(mode == "differences" & (changed | is_ref), 2L, 1L))
  )
  if (mode == "differences")
    labels <- rbind(labels, label(start - 1.2, y[1], "Ref.", .63, "#545E69"))
  if (!is.null(title))
    labels <- rbind(labels, label(.64, .85, title, .91, face = 2L, just = 0))
  lettering <- grid::gTree(labels = labels, domains = ids, centers = centers,
                            width = width, height = height, family = family, cl = "hla_labels")
  p <- ggplot2::ggplot(boxes) +
    ggplot2::geom_tile(ggplot2::aes(x = x, y = -y, width = w, height = h, fill = fill)) +
    ggplot2::scale_fill_identity()
  if (any(outline)) {
    p <- p + ggplot2::geom_tile(data = boxes[which(outline), ],
      ggplot2::aes(x = x, y = -y, width = w, height = h),
      fill = NA, colour = "#707781", linewidth = .26)
  }
  p <- p +
    ggplot2::annotation_custom(lettering) +
    ggplot2::coord_fixed(xlim = c(0, width), ylim = c(-height, 0), expand = FALSE) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
  attr(p, "hla_size") <- c(width, height)
  p
}

combine_hla_rows <- function(...) .hla_style$.combine_row_plots("hla_size", ...)

save_hla_rows <- function(plot, file, width = NULL, dpi = 300, ...) {
  size <- attr(plot, "hla_size")
  if (is.null(size)) stop("Expected a plot from plot_hla_rows().")
  if (is.null(width)) width <- size[1] * .23
  .hla_style$.tcr_ggsave(file, plot = plot, width = width, height = width * size[2] / size[1],
                  units = "in", dpi = dpi, bg = "white", ...)
}
