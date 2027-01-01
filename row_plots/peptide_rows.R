# Peptide rows share the TCR colour scales, sizing, and export helpers.
.peptide_style <- local({
  files <- unlist(lapply(sys.frames(), function(f) f$ofile))
  root <- if (length(files)) dirname(normalizePath(tail(files, 1))) else "."
  shared <- file.path(root, "tcr_rows.R")
  if (!file.exists(shared)) stop("Keep tcr_rows.R next to peptide_rows.R.")
  env <- new.env()
  sys.source(shared, envir = env)
  env
})
peptide_palettes <- .peptide_style$tcr_palettes
makeContent.peptide_letters <- .peptide_style$makeContent.tcr_letters

# Display the first two fields in standard HLA notation, including for compact input.
.peptide_hla <- function(x) {
  vapply(seq_along(x), function(i) {
    if (!nzchar(x[i])) return("")
    allele <- sub("^HLA-", "", toupper(x[i]))
    locus <- "(D[PQR][AB][1-9]|[A-Z]+)"
    fields <- regmatches(allele, regexec(paste0("^", locus,
      "\\*?([0-9]{2,}):([0-9]{2,})(:[0-9]{2,}){0,2}$"), allele))[[1]]
    if (!length(fields)) {
      fields <- regmatches(allele, regexec(paste0("^", locus,
        "\\*?([0-9]{2})([0-9]{2})$"), allele))[[1]]
    }
    if (!length(fields)) stop("Provide a two-field HLA subtype at row ", i, " (e.g. HLA-B*27:05).")
    paste0("HLA-", fields[2], "*", fields[3], ":", fields[4])
  }, character(1))
}

# Display padding is distinct from an explicit gap in the input.
.peptide_columns <- function(len, align) {
  span <- max(len)
  pos <- sequence(len)
  size <- rep(len, len)
  offset <- switch(align, N = 0L, C = span - size,
                   both = (pos > ceiling(size / 2)) * (span - size))
  i <- seq_len(span)
  from_c <- ifelse(i == span, "C", paste0("C-", span - i))
  heading <- switch(align, N = paste0("P", i), C = from_c,
                    both = ifelse(i <= ceiling(span / 2), paste0("P", i), from_c))
  list(index = pos + offset, heading = heading)
}

plot_peptide_rows <- function(data, mode = c("all", "differences"), reference = NULL,
                              align = c("N", "C", "both"), palette = "rasmol",
                              marks = NULL, group_gap = .8, row_gap = .18,
                              show_length = TRUE, show_positions = TRUE,
                              title = NULL, id_title = "ID", family = "sans",
                              text_colour = NULL, bar_colour = "#2698B6") {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Please install ggplot2.")
  mode <- match.arg(mode)
  align <- match.arg(align)
  if (!is.data.frame(data) || !nrow(data) || !"id" %in% names(data))
    stop("Supply a non-empty data.frame with id and peptide columns.")
  n <- nrow(data)
  field <- function(key, fallback = NULL) {
    x <- data[[key]]
    if (is.null(x) && !is.null(fallback)) x <- data[[fallback]]
    if (is.null(x)) return(rep("", n))
    x <- trimws(as.character(x))
    x[is.na(x)] <- ""
    x
  }
  ids <- field("id")
  if (any(!nzchar(ids))) stop("Each peptide needs an id.")
  seqs <- toupper(gsub("[[:space:]]", "", field("peptide", "epitope")))
  bad <- which(!grepl("[A-Z]", seqs) | grepl("[^A-Z.-]", seqs))
  if (length(bad)) stop("Missing or invalid peptide at row ", bad[1])
  for (gap in list(group_gap, row_gap))
    if (!is.numeric(gap) || length(gap) != 1L || !is.finite(gap) || gap < 0)
      stop("Gaps must be finite, non-negative numbers.")
  pal <- .peptide_style$.tcr_palette(palette)
  diff_mode <- mode == "differences"
  rows <- seq_len(n)
  if (diff_mode) {
    if (length(unique(nchar(seqs))) > 1L)
      stop("Differences require equal widths. Supply aligned peptides with explicit '-' gaps.")
    if (!is.null(reference)) {
      if (length(reference) != 1L || sum(ids %in% reference) != 1L)
        stop("The reference must identify exactly one row.")
      ref <- match(reference, ids)
      rows <- c(ref, rows[-ref])
    }
  }
  seqs <- seqs[rows]
  ids <- ids[rows]
  len <- nchar(seqs)
  lengths_aa <- nchar(gsub("[-.]", "", seqs))
  cols <- .peptide_columns(len, align)
  aa <- unlist(strsplit(seqs, "", fixed = TRUE), use.names = FALSE)
  row <- rep(seq_len(n), len)
  gap <- aa %in% c("-", ".")
  if (any(gap)) cols$heading <- as.character(seq_len(max(len)))
  fill <- unname(pal[aa])
  fill[is.na(fill)] <- "#E0E4EA"
  fill[gap] <- "white"
  bold <- rep(FALSE, length(aa))
  if (diff_mode) {
    ref_aa <- aa[cols$index]
    known <- !aa %in% c("X","B","Z","J") & !ref_aa %in% c("X","B","Z","J")
    equal <- (aa == ref_aa | (gap & ref_aa %in% c("-", "."))) & row != 1L
    bold <- row == 1L | (known & !equal)
    fill[equal & !gap] <- "#F2F3F5"
    fill[!known & !gap & !bold] <- "#E0E4EA"
  }
  ink <- .peptide_style$.tcr_contrast(fill)
  if (diff_mode) ink[!bold] <- "#68707A"
  if (!is.null(text_colour)) ink[] <- text_colour

  group <- field("group")[rows]
  space <- c((group[-1L] != group[-n]) * group_gap, 0)
  if ("gap_after" %in% names(data)) {
    override <- data[["gap_after"]][rows]
    if (!is.numeric(override) || any(!is.na(override) & (!is.finite(override) | override < 0)))
      stop("gap_after must contain non-negative numbers or NA.")
    space[!is.na(override)] <- override[!is.na(override)]
  }
  # Mark positions are one-based residue indices on the original peptide.
  if (!is.null(marks)) {
    if (!is.data.frame(marks) || !all(c("row", "pos") %in% names(marks)))
      stop("marks needs row and pos columns.")
    for (v in list(marks$row, marks$pos))
      if (!is.numeric(v) || any(!is.finite(v) | v < 1 | v != floor(v)))
        stop("Mark rows and positions must be positive integers.")
    mr <- match(marks$row, rows)
    if (anyNA(mr) || any(marks$pos > lengths_aa[mr])) stop("Mark outside peptide.")
    marked <- which(!gap)[c(0, cumsum(lengths_aa))[mr] + marks$pos]
    if (!"label" %in% names(marks)) marks$label <- rep("*", nrow(marks))
    space[mr] <- pmax(space[mr], 1.1)
  }

  labels <- list()
  label <- function(x, y, value, size = 1, just = .5, colour = "#20242A", face = 1L) {
    labels[[length(labels) + 1L]] <<- data.frame(
      x, y, label = as.character(value), size, hjust = just, colour, face)
  }
  heading <- if (is.null(title)) 1 else 2.42
  y <- heading + 1.68 + c(0, cumsum((1.12 + row_gap + space)[-n]))
  height <- y[n] + space[n] + 1.2
  cursor <- .72
  if (!is.null(title)) label(cursor, .88, title, 1.05, 0, face = 2L)
  column <- function(name, values, is_id = FALSE) {
    if (!any(nzchar(values))) return()
    label(cursor, heading, name, .86, 0, face = 2L)
    face <- ifelse(is_id & diff_mode & seq_len(n) == 1L, 2L, 1L)
    label(cursor, y, values, 1, 0, face = face)
    span <- max(.peptide_style$.tcr_widths(c(name, values))) / 1.18
    cursor <<- cursor + span + 1.12
  }
  column(id_title, ids, TRUE)
  column("Source", field("source", "epitope_species")[rows])
  column("HLA", .peptide_hla(field("hla", "mhc_a"))[rows])
  step <- if (show_positions) max(1.29, .44 * max(nchar(cols$heading)) + .24) else 1.05
  centers <- cursor + (seq_len(max(len)) - .5) * step
  x <- centers[cols$index]
  end <- cursor + max(len) * step
  if (show_positions) label(centers, heading, cols$heading, .76, face = 2L)
  else label(mean(centers), heading, "Peptide", .86, face = 2L)
  label(x, y[row] + .015, aa, 1.03, colour = ink, face = ifelse(bold, 2L, 1L))
  if (!is.null(marks) && nrow(marks))
    label(x[marked], y[mr] + 1.25, marks$label, 1.45)
  width <- end + .72
  if (show_length) {
    label(end + 2.1, heading, "Length", .86, face = 2L)
    label(end + 2.1, y, lengths_aa)
    width <- end + 4.1
  }
  if (!is.null(title)) width <- max(width, .peptide_style$.tcr_widths(title) + 1.44)
  boxes <- data.frame(x, y = y[row], w = step - .032, h = 1.12, fill)
  boxes <- rbind(boxes, data.frame(x = mean(centers), y = heading + .71,
                                   w = end - cursor - .032, h = .095, fill = bar_colour))
  letters <- grid::gTree(labels = do.call(rbind, labels), family = family,
                         columns = width, rows = height, cl = "peptide_letters")
  p <- ggplot2::ggplot(boxes) +
    ggplot2::geom_tile(ggplot2::aes(x = x, y = -y, width = w, height = h, fill = fill)) +
    ggplot2::scale_fill_identity() +
    ggplot2::annotation_custom(letters) +
    ggplot2::coord_fixed(xlim = c(0, width), ylim = c(-height, 0), expand = FALSE) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
  attr(p, "peptide_size") <- c(width, height)
  p
}

combine_peptide_rows <- function(...) .peptide_style$.combine_row_plots("peptide_size", ...)

save_peptide_rows <- function(plot, file, width = NULL, dpi = 300, ...) {
  size <- attr(plot, "peptide_size")
  if (is.null(size)) stop("Expected a plot from plot_peptide_rows().")
  if (is.null(width)) width <- size[1] * .18
  .peptide_style$.tcr_ggsave(file, plot = plot, width = width, height = width * size[2] / size[1],
                             units = "in", dpi = dpi, bg = "white", ...)
}
