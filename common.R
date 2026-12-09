# Shared helpers for the main-figure scripts.
# Source this file from a figure script; do not paste it line by line.

pkgs <- c("readxl", "dplyr", "tidyr", "ggplot2", "gridExtra")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  install.packages(missing, repos = "https://cloud.r-project.org")
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "))
}
suppressPackageStartupMessages(for (p in pkgs) library(p, character.only = TRUE))

# Locate the folder that contains this script (works with source() or RStudio "Source")
.SRC <- local({
  cand <- c(Sys.getenv("FIG_SRC", unset = ""), getwd())
  for (f in sys.frames()) {
    of <- tryCatch(f$ofile, error = function(x) NULL)
    if (!is.null(of) && length(of) && nzchar(of)) cand <- c(dirname(normalizePath(of)), cand)
  }
  of <- tryCatch(rstudioapi::getActiveDocumentContext()$path, error = function(x) "")
  if (length(of) && nzchar(of)) cand <- c(dirname(normalizePath(of)), cand)
  hit <- cand[vapply(cand, function(d)
    nzchar(d) && file.exists(file.path(d, "common.R")), logical(1))]
  if (length(hit)) hit[1] else getwd()
})

DATA <- Sys.getenv("SUPP_DATA_11", unset = "")
if (!nzchar(DATA)) {
  FN <- "Supplementary Data 11.xlsx"
  cand <- c(file.path(.SRC, "..", "data", FN),   # <repo>/R/../data/
            file.path(.SRC, "data", FN),         # <repo>/R/data/
            file.path(getwd(), "data", FN),      # <repo>/data/
            file.path(getwd(), "..", "data", FN),
            file.path(getwd(), FN))              # workbook in cwd
  cand <- cand[file.exists(cand)]
  DATA <- if (length(cand)) cand[1] else ""
}
if (!nzchar(DATA)) {
  stop("Supplementary Data 11.xlsx not found. Set SUPP_DATA_11 to its full path, e.g. Sys.setenv(SUPP_DATA_11='.../Supplementary Data 11.xlsx').")
}
OUT  <- Sys.getenv("FIG_OUT", unset = "figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

GREY_STRIP <- "#d9d9d9"

GRP  <- c("EG", "NC", "SC", "UP")
COL  <- c(EG = "#9ecae1", NC = "#c7e9c0", SC = "#31a354", UP = "#fb9a99")
GRP5 <- c("Disease", "Healthy")
COL5 <- c(Disease = "#fb9a99", Healthy = "#7fcdbb")
GRP7 <- c("PE26", "PE23", "PE44", "PE73", "PE76",
          "PE26PE26", "PE26PE23", "PE26PE44", "PE26PE73", "PE26PE76")
COL7 <- setNames(c("#9ecae1", "#c7e9c0", "#a6dba0", "#7bccc4", "#b2df8a",
                   "#fb9a99", "#fdae6b", "#e78ac3", "#bcbddc", "#fdbf6f"), GRP7)

read_sheet <- function(sheet, ...) readxl::read_excel(DATA, sheet = sheet, ...)

num <- function(x) suppressWarnings(as.numeric(as.character(x)))

num_cols <- function(df, cols) {
  for (c in cols) if (c %in% names(df)) df[[c]] <- num(df[[c]])
  df
}

read_dist <- function(sheet) {
  m <- read_sheet(sheet, col_names = FALSE)
  smp <- as.character(unlist(m[1, -1]))
  mat <- as.matrix(m[-1, -1])
  storage.mode(mat) <- "double"
  dimnames(mat) <- list(smp, smp)
  mat
}

dist_long <- function(dist, smap, order) {
  idx <- which(upper.tri(dist), arr.ind = TRUE)
  grp <- unname(vapply(colnames(dist)[idx[, 2]],
                       function(s) if (s %in% names(smap)) smap[[s]] else NA_character_,
                       character(1)))
  out <- data.frame(Group = grp, distance = as.numeric(dist[idx]))
  out <- out[!is.na(out$Group), , drop = FALSE]
  out$Group <- factor(out$Group, levels = order)
  out
}

theme_plot <- theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(),
        axis.text = element_text(colour = "black"),
        strip.background = element_rect(fill = GREY_STRIP, colour = "black"),
        strip.text = element_text(face = "bold", colour = "black"))

add_letters <- function(p, z, override, value, group, facet = NULL, ymax = 1.05) {
  if (is.null(override)) return(p)
  L <- if (is.data.frame(override)) override else {
    data.frame(group = names(override), letters = as.character(unlist(override)),
               stringsAsFactors = FALSE)
  }
  if (!is.null(facet) && !(facet %in% names(L))) {
    flev <- as.character(unique(z[[facet]]))
    L <- do.call(rbind, lapply(flev, function(fl) {
      tmp <- L; tmp[[facet]] <- fl; tmp
    }))
  }
  if (!("ypos" %in% names(L))) {
    if (!is.null(facet) && facet %in% names(z)) {
      tops <- tapply(num(z[[value]]), z[[facet]], max, na.rm = TRUE) * ymax
      L$ypos <- as.numeric(tops[as.character(L[[facet]])])
    } else {
      L$ypos <- max(num(z[[value]]), na.rm = TRUE) * ymax
    }
  }
  p + geom_text(data = L,
                aes(x = .data[["group"]], y = .data[["ypos"]],
                    label = .data[["letters"]]),
                inherit.aes = FALSE, fontface = "bold", size = 3.5,
                vjust = 0, na.rm = TRUE)
}

violin_gg <- function(df, value = "value", group = "Group", order = GRP,
                      colors = COL, ymax = 1.05, letter_override = NULL,
                      facet = NULL, ncol = 2, ylab_text = NULL) {
  lev <- order[order %in% unique(df[[group]])]
  z <- df[df[[group]] %in% lev, , drop = FALSE]
  z[[group]] <- factor(z[[group]], levels = lev)
  p <- ggplot(z, aes(x = .data[[group]], y = .data[[value]],
                     fill = .data[[group]], colour = .data[[group]])) +
    geom_violin(width = 0.85, alpha = 0.85, linewidth = 0.5,
                show.legend = FALSE) +
    scale_fill_manual(values = colors[lev], guide = "none") +
    scale_colour_manual(values = colors[lev], guide = "none") +
    theme_plot +
    theme(axis.text.x = element_text(angle = 55, hjust = 1, size = 10))
  p <- add_letters(p, z, letter_override, value, group, facet, ymax)
  if (!is.null(facet)) {
    p <- p + facet_wrap(as.formula(paste("~", facet)), ncol = ncol,
                        scales = "free_y")
  }
  if (!is.null(ylab_text)) p <- p + labs(y = ylab_text)
  p
}

box_jitter_gg <- function(df, value = "value", group = "Group", order = GRP,
                          colors = COL, seed = 0, jitter = 0.12,
                          ymax = 1.04, letter_override = NULL,
                          facet = NULL, ncol = 2, mean_line = TRUE,
                          ylab_text = NULL) {
  lev <- order[order %in% unique(df[[group]])]
  z <- df[df[[group]] %in% lev, , drop = FALSE]
  z[[group]] <- factor(z[[group]], levels = lev)
  set.seed(seed)
  p <- ggplot(z, aes(x = .data[[group]], y = .data[[value]])) +
    geom_boxplot(aes(fill = .data[[group]], colour = .data[[group]]),
                 width = 0.55, alpha = 0.30, linewidth = 0.6,
                 outlier.shape = NA, show.legend = FALSE) +
    geom_jitter(aes(colour = .data[[group]]), width = jitter * 2,
                height = 0, size = 1.5, alpha = 0.6, shape = 16,
                show.legend = FALSE) +
    scale_fill_manual(values = colors[lev], guide = "none") +
    scale_colour_manual(values = colors[lev], guide = "none") +
    theme_plot +
    theme(axis.text.x = element_text(angle = 55, hjust = 1, size = 10))
  if (isTRUE(mean_line)) {
    p <- p +
      stat_summary(fun = mean, geom = "line", aes(group = 1),
                   colour = "black", linewidth = 0.8) +
      stat_summary(fun = mean, geom = "point", aes(group = 1),
                   colour = "black", shape = 15, size = 2.5)
  }
  p <- add_letters(p, z, letter_override, value, group, facet, ymax)
  if (!is.null(facet)) {
    p <- p + facet_wrap(as.formula(paste("~", facet)), ncol = ncol,
                        scales = "free_y")
  }
  if (!is.null(ylab_text)) p <- p + labs(y = ylab_text)
  p
}

ellipse_poly <- function(dat, xcol, ycol, g, color, level = 0.95) {
  x <- num(dat[[xcol]]); y <- num(dat[[ycol]])
  ok <- !is.na(x) & !is.na(y)
  x <- x[ok]; y <- y[ok]
  if (length(x) < 4) return(NULL)
  cv <- cov(cbind(x, y))
  ev <- eigen(cv, symmetric = TRUE)
  if (any(ev$values <= 0)) return(NULL)
  ang <- atan2(ev$vectors[2, 1], ev$vectors[1, 1])
  w <- 2 * sqrt(ev$values[1] * qchisq(level, 2))
  h <- 2 * sqrt(ev$values[2] * qchisq(level, 2))
  th <- seq(0, 2 * pi, length.out = 100)
  data.frame(
    x = mean(x) + w / 2 * cos(th) * cos(ang) - h / 2 * sin(th) * sin(ang),
    y = mean(y) + w / 2 * cos(th) * sin(ang) + h / 2 * sin(th) * cos(ang),
    Group = g, colour = color, stringsAsFactors = FALSE)
}

pcoa_gg <- function(df, xcol, ycol, order, colors, title, xlabel, ylabel_text,
                    subtitle = NULL, legend = TRUE) {
  z <- df[df$Group %in% order, , drop = FALSE]
  z$Group <- factor(z$Group, levels = order)
  el <- do.call(rbind, lapply(order, function(g)
    if (sum(z$Group == g) >= 4)
      ellipse_poly(z[z$Group == g, , drop = FALSE], xcol, ycol, g, colors[[g]])
    else NULL))
  p <- ggplot(z, aes(x = .data[[xcol]], y = .data[[ycol]])) +
    {if (!is.null(el) && nrow(el) > 0)
      geom_polygon(data = el, aes(x = .data[["x"]], y = .data[["y"]],
                                  group = .data[["Group"]], fill = .data[["Group"]]),
                   alpha = 0.18, colour = NA, inherit.aes = FALSE)} +
    geom_point(aes(colour = Group), size = 2, alpha = 0.75, shape = 19) +
    geom_hline(yintercept = 0, linetype = "dotted", linewidth = 0.5) +
    geom_vline(xintercept = 0, linetype = "dotted", linewidth = 0.5) +
    scale_colour_manual(values = colors, name = "Group") +
    scale_fill_manual(values = colors, guide = "none") +
    labs(x = xlabel, y = ylabel_text, title = title, subtitle = subtitle) +
    theme_plot +
    theme(axis.title = element_text(face = "bold", size = 13),
          plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
          plot.subtitle = element_text(face = "italic", size = 10, hjust = 0.5),
          legend.position = if (legend) "right" else "none",
          legend.background = element_rect(colour = "black", fill = "white"),
          legend.title = element_text(size = 11),
          legend.text = element_text(size = 10))
  p
}

stacked_bar_gg <- function(df, x = "Group", value = "value", hue = "process",
                           x_order = NULL, hue_order = NULL, colors = NULL,
                           title = NULL, ylab_text = NULL, legend = TRUE) {
  tab <- stats::aggregate(df[[value]], by = list(Group = df[[x]], process = df[[hue]]),
                          FUN = sum, na.rm = TRUE)
  names(tab)[3] <- "value"
  if (!is.null(x_order)) tab$Group <- factor(tab$Group, levels = x_order)
  if (!is.null(hue_order)) {
    tab$process <- factor(tab$process, levels = hue_order[hue_order %in% tab$process])
  }
  p <- ggplot(tab, aes(x = .data[["Group"]], y = .data[["value"]],
                       fill = .data[["process"]])) +
    geom_bar(stat = "identity", width = 0.62, colour = "black", linewidth = 0.3) +
    scale_fill_manual(values = colors) +
    labs(x = NULL, y = ylab_text, title = title, fill = "Process") +
    theme_plot +
    theme(axis.text.x = element_text(angle = 55, hjust = 1),
          legend.position = if (legend) "right" else "none",
          legend.title = element_text(face = "bold", size = 12),
          legend.background = element_blank())
  p
}

get_legend <- function(p) {
  tmp <- ggplot_gtable(ggplot_build(p))
  leg <- which(vapply(tmp$grobs, function(x) x$name == "guide-box", logical(1)))
  if (length(leg)) tmp$grobs[[leg]] else NULL
}

save_plot <- function(p, name, width, height, dpi = 600) {
  ggplot2::ggsave(file.path(OUT, name), plot = p, width = width, height = height,
                  units = "in", dpi = dpi, limitsize = FALSE)
  message("written ", name)
}

save_grob <- function(g, name, width, height, dpi = 600) {
  grDevices::png(file.path(OUT, name), width = width, height = height,
                 units = "in", res = dpi)
  grid::grid.draw(g)
  grDevices::dev.off()
  message("written ", name)
}
