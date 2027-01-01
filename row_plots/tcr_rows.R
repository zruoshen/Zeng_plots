# Paired TCR sequence rows. Source this file, then call plot_tcr_rows().
# Coordinates and type sizes are expressed in units of one residue width.

tcr_palettes <- function() {
  grouped <- function(...) {
    groups <- c(...)
    residues <- strsplit(names(groups), "", fixed = TRUE)
    setNames(rep(unname(groups), lengths(residues)), unlist(residues))
  }
  list(
    rasmol = grouped(DE="#E60A0A", KR="#145AFF", CM="#E6E600", ST="#FA9600",
                     FY="#3232AA", NQ="#00DCDC", G="#EBEBEB", LVI="#0F820F",
                     A="#C8C8C8", W="#B45AB4", H="#8282D2", P="#DC9682"),
    zappo = grouped(ILVAM="#FFAFAF", FWY="#FFC800", KRH="#6464FF", DE="#FF0000",
                    STNQ="#00FF00", PG="#FF00FF", C="#FFFF00"),
    taylor = grouped(A="#CCFF00", C="#FFFF00", D="#FF0000", E="#FF0066",
                     F="#00FF66", G="#FF9900", H="#0066FF", I="#66FF00",
                     K="#6600FF", L="#33FF00", M="#00FF00", N="#CC00FF",
                     P="#FFCC00", Q="#FF00CC", R="#0000FF", S="#FF3300",
                     T="#FF6600", V="#99FF00", W="#00CCFF", Y="#00FFCC"),
    pastel = grouped(DE="#FAA49C", KR="#98B9F4", CM="#F7DF7B", ST="#FFC683",
                     FY="#ADB0E8", NQ="#81E2DE", G="#F2F2F2", LVI="#88D19D",
                     A="#D2D4D8", W="#DC9DD4", H="#CCB9EB", P="#EDBCA4"),
    okabe_ito = grouped(ILVAM="#009E73", FWY="#E69F00", KRH="#0072B2",
                        DE="#D55E00", STNQ="#56B4E9", PG="#CC79A7", C="#F0E442")
  )
}

.tcr_palette <- function(palette) {
  if (is.character(palette) && length(palette) == 1L && is.null(names(palette))) {
    choices <- tcr_palettes()
    key <- tolower(palette)
    if (!key %in% names(choices))
      stop("Unknown palette. Choose from ", paste(names(choices), collapse = ", "))
    return(choices[[key]])
  }
  if (!is.character(palette) || !length(palette) || is.null(names(palette)) ||
      anyNA(palette) || anyNA(names(palette)) || any(nchar(names(palette)) != 1L) ||
      anyDuplicated(toupper(names(palette))))
    stop("Use a named colour vector with one unique letter per colour.")
  names(palette) <- toupper(names(palette))
  grDevices::col2rgb(palette)
  palette
}

.tcr_contrast <- function(fill) {
  rgb <- grDevices::col2rgb(fill) / 255
  linear <- ifelse(rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055)^2.4)
  ifelse(drop(c(.2126, .7152, .0722) %*% linear) > .179, "black", "white")
}

# Measure Latin labels using Helvetica metrics, without opening a display.
.tcr_widths <- function(labels) {
  grDevices::pdf(NULL, family = "Helvetica", pointsize = 12)
  on.exit(grDevices::dev.off())
  ascii <- iconv(labels, to = "ASCII", sub = NA)
  w <- nchar(labels, type = "width")
  ok <- !is.na(ascii)
  w[ok] <- graphics::strwidth(ascii[ok], units = "inches") * 6
  w * 1.18
}

# Resolve the font size on the target device so zooming never detaches
# the letters from their tiles. The viewport covers the entire fixed panel.
makeContent.tcr_letters <- function(x) {
  pt <- grid::convertWidth(grid::unit(1 / x$columns, "npc"), "bigpts", valueOnly = TRUE)
  z <- x$labels
  letters <- grid::textGrob(
    z$label, x = z$x / x$columns, y = 1 - z$y / x$rows, hjust = z$hjust,
    gp = grid::gpar(fontfamily = x$family, fontface = z$face,
                    fontsize = pt * z$size, col = z$colour)
  )
  grid::setChildren(x, grid::gList(letters))
}

plot_tcr_rows <- function(data, header = NULL, palette = "rasmol", marks = NULL,
                          panel = NULL, group_gap = 2, row_gap = .15,
                          short_genes = TRUE, family = "sans", text_colour = NULL,
                          bar_colours = c(a = "#C4982F", b = "#2698B6")) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Please install ggplot2.")
  if (!is.data.frame(data) || !nrow(data) || !"id" %in% names(data))
    stop("Provide a non-empty data.frame with an id column.")
  chains <- c("a", "b")[c("cdr3a", "cdr3b") %in% names(data)]
  if (!length(chains)) stop("Provide cdr3a, cdr3b or both.")
  for (gap in list(group_gap, row_gap))
    if (!is.numeric(gap) || length(gap) != 1L || !is.finite(gap) || gap < 0)
      stop("Gaps must be finite non-negative numbers.")
  if (!all(chains %in% names(bar_colours))) stop("Name bar_colours by chain (a, b).")
  pal <- .tcr_palette(palette)

  n <- nrow(data)
  field <- function(name) {
    values <- data[[name]]
    if (is.null(values)) return(rep("", n))
    values <- trimws(as.character(values))
    values[is.na(values)] <- ""
    values
  }
  ids <- field("id")
  if (any(!nzchar(ids))) stop("Each row needs an id.")
  clean_seq <- function(x, name) {
    x <- toupper(gsub("[[:space:]]", "", x))
    bad <- which(is.na(x) | grepl("[^A-Z.*-]", x))
    if (length(bad)) stop("Invalid sequence in ", name, " at row ", bad[1])
    x
  }
  gene <- function(chain, segment) {
    g <- field(paste0("tr", chain, segment))
    if (short_genes) g <- sub("^TR([AB][VJ])", "\\1", g)
    ifelse(!nzchar(g), "", if (segment == "v") paste0(g, "-") else paste0("-", g))
  }

  # header is a named list, e.g. list(a = c(v="TRAV21", cdr1="...", cdr2="...")).
  if (length(header) && (!is.list(header) || is.null(names(header)) ||
                         anyDuplicated(names(header)) || !all(names(header) %in% chains)))
    stop("Header names must match supplied chains: ", paste(chains, collapse = ", "))
  seqs <- list()
  for (ch in chains) {
    name <- paste0("cdr3", ch)
    seqs[[name]] <- clean_seq(field(name), name)
    h <- header[[ch]]
    if (is.null(h)) next
    if (!all(c("v", "cdr1", "cdr2") %in% names(h))) stop("Header needs v, cdr1 and cdr2.")
    for (key in c("v", "cdr1", "cdr2")) {
      if (length(h[[key]]) != 1L || is.na(h[[key]]) || !nzchar(trimws(h[[key]])))
        stop("Empty or invalid header field: ", key)
      if (key != "v") seqs[[paste0(key, ch)]] <- clean_seq(h[[key]], key)
    }
  }
  if (any(Reduce(`&`, lapply(paste0("cdr3", chains), function(k) !nzchar(seqs[[k]])))))
    stop("Every row needs at least one CDR3 sequence.")

  # Marks use a one-based displayed column, including explicit alignment gaps.
  marked <- rep(FALSE, n)
  if (!is.null(marks)) {
    if (!is.data.frame(marks) || !all(c("region", "pos") %in% names(marks)))
      stop("marks needs region and pos columns.")
    if (is.null(marks$row)) marks$row <- rep(NA_integer_, nrow(marks))
    if (is.null(marks$label)) marks$label <- rep("*", nrow(marks))
    marks$region <- tolower(as.character(marks$region))
    for (i in seq_len(nrow(marks))) {
      key <- marks$region[i]
      if (!key %in% names(seqs)) stop("Unknown mark region: ", key)
      r <- if (startsWith(key, "cdr3")) marks$row[i] else 1L
      if (!is.numeric(r) || !is.finite(r) || r < 1 || r > n || r != floor(r))
        stop("CDR3 marks need a valid row number.")
      pos <- marks$pos[i]
      if (!is.numeric(pos) || !is.finite(pos) || pos < 1 || pos != floor(pos) ||
          pos > nchar(seqs[[key]][r])) stop("Mark outside sequence: ", key)
      if (startsWith(key, "cdr3")) marked[r] <- TRUE
    }
  }

  tile_h <- 1.07
  pitch <- tile_h + row_gap
  group <- field("group")
  gaps <- c((group[-1L] != group[-n]) * group_gap, 0)
  if (!is.null(data[["gap_after"]])) {
    override <- data[["gap_after"]]
    if (!is.numeric(override) || any(!is.na(override) & (!is.finite(override) | override < 0)))
      stop("gap_after must contain non-negative numbers or NA.")
    gaps[!is.na(override)] <- override[!is.na(override)]
  }
  gaps <- pmax(gaps, as.numeric(marked) * 1.1)
  top <- if (length(header)) 2.95 else 0
  title_y <- if (length(header)) 5.24 else 1.1
  y <- title_y + 1.45 + c(0, cumsum((pitch + gaps)[-n]))
  height <- y[n] + tile_h / 2 + gaps[n] + .75

  labels <- tiles <- list()
  label <- function(x, y, value, size = 1.18, just = .5, colour = "black", face = 1L) {
    labels[[length(labels) + 1L]] <<- data.frame(
      x = x, y = y, label = as.character(value), size = size, hjust = just,
      colour = colour, face = face, stringsAsFactors = FALSE)
  }
  block <- function(left, center, width, fill) {
    tiles[[length(tiles) + 1L]] <<- data.frame(
      xmin = left, xmax = left + width, ymin = -center - tile_h / 2,
      ymax = -center + tile_h / 2, fill = unname(fill))
  }
  residues <- function(key, left, center) {
    strings <- seqs[[key]]
    len <- nchar(strings)
    if (!sum(len)) return()
    aa <- unlist(strsplit(strings, "", fixed = TRUE), use.names = FALSE)
    x <- left + sequence(len) - 1
    yy <- rep(center, len)
    fills <- unname(pal[aa])
    fills[is.na(fills)] <- "#F3F3F3"
    fills[aa %in% c("-", ".")] <- "white"
    block(x, yy, 1, fills)
    ink <- if (is.null(text_colour)) .tcr_contrast(fills) else text_colour
    label(x + .5, yy + .018, aa, ifelse(aa == "W", .96, 1.04), colour = ink)
    if (!is.null(marks)) {
      for (i in which(marks$region == key)) {
        r <- if (startsWith(key, "cdr3")) marks$row[i] else 1L
        label(left + marks$pos[i] - .5, center[r] + 1.27, marks$label[i], 1.50)
      }
    }
  }

  if (!is.null(panel)) label(.64, if (top > 0) 1.52 else title_y, panel, 1.72, 0, face = 2L)
  id_x <- if (is.null(panel)) .8 else .95 + .tcr_widths(panel) * 1.6
  label(id_x, y, ids, just = 0)
  cursor <- id_x + max(.tcr_widths(ids)) + .95
  header_end <- id_x - 1
  for (ch in chains) {
    v <- gene(ch, "v")
    j <- gene(ch, "j")
    j_width <- max(.tcr_widths(j))
    key <- paste0("cdr3", ch)
    span <- max(4, nchar(seqs[[key]]))
    left <- cursor + max(.tcr_widths(v)) + .07
    h <- header[[ch]]
    if (!is.null(h)) {
      keys <- paste0(c("cdr1", "cdr2"), ch)
      lens <- vapply(seqs[keys], nchar, integer(1))
      # Keep headings separate even for unusually short loops.
      side <- max(1.8, (span + 2 - sum(lens) - 3) / 2)
      mid <- max(3, 5 - sum(lens) / 2)
      bar_width <- 2 * side + mid + sum(lens)
      min_x <- max(header_end + 1, cursor - 5.2)
      start <- max(min_x + .tcr_widths(h[["v"]]) + 1.1, left + span + .25 - bar_width)
      label(start - 1.1, top, h[["v"]], just = 1)
      offset <- start + c(side, side + lens[1] + mid)
      block(c(start, offset + lens), top, c(side, mid, side), bar_colours[[ch]])
      for (i in 1:2) {
        label(offset[i] + lens[i] / 2, top - 1.38, paste0("CDR", i))
        residues(keys[i], offset[i], top)
      }
      header_end <- start + bar_width
      left <- max(left, header_end - span - j_width - .25)
    }
    label(left + span / 2, title_y, "CDR3")
    label(left - .07, y, v, just = 1)
    residues(key, left, y)
    label(left + span + .14, y, j, just = 0)
    cursor <- left + span + .14 + j_width + 1.1
  }
  width <- cursor + .1
  lettering <- grid::gTree(labels = do.call(rbind, labels), family = family,
                            columns = width, rows = height, cl = "tcr_letters")
  p <- ggplot2::ggplot(do.call(rbind, tiles)) +
    ggplot2::geom_rect(ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin,
                                    ymax = ymax, fill = fill), colour = NA) +
    ggplot2::scale_fill_identity() +
    ggplot2::annotation_custom(lettering) +
    ggplot2::coord_fixed(xlim = c(0, width), ylim = c(-height, 0), expand = FALSE) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
  attr(p, "tcr_size") <- c(width = width, height = height)
  p
}

# Quartz converts RGB values to the display profile. Keep PNG colours literal.
.tcr_ggsave <- function(file, ...) {
  if (grepl("\\.png$", file, ignore.case = TRUE) &&
      identical(getOption("bitmapType"), "quartz") && capabilities("cairo")) {
    old <- options(bitmapType = "cairo")
    on.exit(options(old))
  }
  ggplot2::ggsave(file, ...)
}

save_tcr_rows <- function(plot, file, width = NULL, dpi = 300, ...) {
  size <- attr(plot, "tcr_size")
  if (is.null(size)) stop("Expected a plot from plot_tcr_rows().")
  if (is.null(width)) width <- unname(size[1]) * .14
  .tcr_ggsave(file, plot = plot, width = width, height = width * size[2] / size[1],
                  units = "in", dpi = dpi, bg = "white", ...)
}

# Stack panels at the same residue scale, including narrower site selections.
.combine_row_plots <- function(size_attr, ...) {
  plots <- list(...)
  sizes <- lapply(plots, attr, size_attr)
  if (!length(plots) || any(lengths(sizes) != 2L)) stop("Supply row plots of the same type.")
  # ggplotGrob needs a device for measuring text. Avoid creating Rplots.pdf.
  if (grDevices::dev.cur() == 1L) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
  }
  widths <- vapply(sizes, "[", 0, 1)
  heights <- vapply(sizes, "[", 0, 2)
  top <- c(0, head(cumsum(heights + .76), -1))
  size <- c(max(widths), max(top + heights))
  p <- ggplot2::ggplot() +
    ggplot2::coord_fixed(xlim = c(0, size[1]), ylim = c(-size[2], 0), expand = FALSE) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
  for (i in seq_along(plots)) {
    p <- p + ggplot2::annotation_custom(ggplot2::ggplotGrob(plots[[i]]),
      xmin = 0, xmax = widths[i], ymin = -top[i] - heights[i], ymax = -top[i])
  }
  attr(p, size_attr) <- size
  p
}
