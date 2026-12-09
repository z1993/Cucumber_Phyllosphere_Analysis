# Figure 5: panels a-d.
# Locate folder containing common.R: FIG_SRC env var > source() frame > RStudio tab > cwd
SRC <- local({
  cand <- c(Sys.getenv("FIG_SRC", unset = ""), getwd())
  for (f in sys.frames()) {
    of <- tryCatch(f$ofile, error = function(x) NULL)
    if (!is.null(of) && length(of)) cand <- c(dirname(normalizePath(of)), cand)
  }
  of <- tryCatch(rstudioapi::getActiveDocumentContext()$path, error = function(x) "")
  if (length(of) && nzchar(of)) cand <- c(dirname(normalizePath(of)), cand)
  hit <- cand[vapply(cand, function(d)
    nzchar(d) && file.exists(file.path(d, "common.R")), logical(1))]
  if (length(hit)) hit[1] else ""
})
if (!nzchar(SRC)) stop("common.R not found. setwd() to the script folder or Sys.setenv(FIG_SRC='...').")
source(file.path(SRC, "common.R"), encoding = "UTF-8")

# (a) alpha diversity
a <- read_sheet("Figure 5a")
a <- num_cols(a, c("Chao1 for fungi", "Shannon for fungi",
                   "Pielou_J for fungi", "Pd_faith for fungi"))
a$Group <- factor(a$Group, levels = GRP5)
al <- tidyr::pivot_longer(a, cols = -c(ID, Group), names_to = "metric", values_to = "value")
al$kingdom <- ifelse(grepl("fungi", al$metric), "Fungi", "Bacteria")
al$metric <- factor(gsub(" for (bacteria|fungi)", "", al$metric),
                    levels = c("Chao1", "Pd_faith", "Pielou_J", "Shannon"))
for (king in c("Bacteria", "Fungi")) {
  p <- violin_gg(al[al$kingdom == king, ], order = GRP5, colors = COL5,
                 ymax = 1.05, letter_override = c(Disease = "a", Healthy = "b"),
                 facet = "metric", ncol = 2,
                 ylab_text = "Alpha diversity indices")
  save_plot(p, paste0("Figure 5a_", if (king == "Bacteria") "up" else "down", ".png"),
               4.32, 5.42)
}

# (b) PCoA
b <- num_cols(read_sheet("Figure 5b"),
              c("PC1 for bacteria", "PC2 for bacteria",
                "PC1 for fungi", "PC2 for fungi"))
b <- b[stats::complete.cases(b[, c("PC1 for bacteria", "PC2 for bacteria",
                                   "PC1 for fungi", "PC2 for fungi")]), ]
b$Group <- factor(b$Group, levels = GRP5)
for (s in list(
  list(x = "PC1 for bacteria", y = "PC2 for bacteria",
       title = "PCoA – Bacterial communities", xl = "PC1 (42%)", yl = "PC2 (17%)",
       file = "Figure 5b_up.png"),
  list(x = "PC1 for fungi", y = "PC2 for fungi",
       title = "PCoA – Fungal communities", xl = "PC1 (74%)", yl = "PC2 (7%)",
       file = "Figure 5b_down.png"))) {
  p <- pcoa_gg(b, s$x, s$y, GRP5, COL5, s$title, s$xl, s$yl)
  save_plot(p, s$file, 9.84, 7.2)
}

# (c) genera bars + forest plot
bac <- read_sheet("Figure 5c for   bacteria", skip = 1)[, 1:4]
names(bac) <- c("Podosphaera xanthii", "Alternaria", "Cladosporium", "Group")
bac <- num_cols(bac, names(bac)[1:3])
bac <- bac[!is.na(bac$Group), , drop = FALSE]
bac$Group <- factor(bac$Group, levels = GRP5)
bac_l <- tidyr::pivot_longer(bac, cols = tidyselect::all_of(names(bac)[1:3]),
                             names_to = "genus", values_to = "value")
fun <- read_sheet("Figure 5c for fungi")
fun <- num_cols(fun, setdiff(names(fun), "Group"))
fun$Group <- factor(fun$Group, levels = GRP5)
fun_l <- tidyr::pivot_longer(fun, cols = -Group, names_to = "genus", values_to = "value")
fr <- num_cols(read_sheet("Figure 5c  for right panels"),
               c("estimate", "conf.low", "conf.high", "p.value"))

draw_5c <- function(df, fname) {
  st <- tapply(df$value, list(df$genus, df$Group), mean, na.rm = TRUE)
  st <- st[, intersect(GRP5, colnames(st)), drop = FALSE]
  st[is.na(st)] <- 0
  grDevices::png(file.path(OUT, fname), width = 14.4, height = 7.76,
                 units = "in", res = 600)
  op <- graphics::par(no.readonly = TRUE)
  graphics::par(mfrow = c(1, 2), mar = c(4.5, 5.5, 3, 3), mgp = c(2.2, 0.6, 0))
  graphics::barplot(t(st), beside = TRUE, horiz = TRUE,
                    col = unname(COL5[colnames(st)]), names.arg = rownames(st),
                    las = 1, xlab = "Mean proportion", legend.text = colnames(st),
                    args.legend = list(x = "topright", bty = "n", cex = 0.85))
  y <- seq_len(nrow(fr))
  xlim <- range(c(fr$conf.low, fr$conf.high), na.rm = TRUE) * 1.15
  graphics::plot(NA, xlim = xlim, ylim = c(0.5, nrow(fr) + 0.5),
                 yaxt = "n", xlab = "Difference in mean proportions",
                 ylab = "", main = "95% confidence intervals")
  graphics::axis(2, at = y, labels = as.character(fr$var), las = 1, cex.axis = 0.7)
  graphics::abline(v = 0, lty = 2)
  for (i in y) {
    graphics::arrows(fr$conf.low[i], i, fr$conf.high[i], i,
                     code = 3, angle = 90, length = 0.04, col = "black")
  }
  graphics::points(fr$estimate, y, pch = 16, col = unname(COL5[fr$Group]), cex = 1.2)
  graphics::axis(4, at = y, labels = format.pval(fr$p.value, digits = 2),
                 las = 1, cex.axis = 0.7)
  graphics::mtext("P-value", side = 4, line = 2.6, font = 2)
  graphics::par(op)
  grDevices::dev.off()
  message("written ", fname)
}
draw_5c(bac_l, "Figure 5c_up.png")
draw_5c(fun_l, "Figure 5c_down.png")

# (d) ecological processes
PCOL <- c("Homogeneous selection" = "#74c4c0",
          "Heterogeneous selection" = "#ffffbf",
          "Homogenizing dispersal" = "#cab2d6",
          "Drift" = "#7ba6cf")
d <- read_sheet("Figure 5d")
d$Group <- factor(d$Group, levels = GRP5)
pd <- list()
for (typ in c("Bacteria", "Fungi")) {
  z <- d[d$Type == typ, ]
  keep <- names(PCOL)[names(PCOL) %in% unique(z$process)]
  pd[[length(pd) + 1L]] <- stacked_bar_gg(
    z, value = "perc", hue = "process", x_order = GRP5,
    hue_order = keep, colors = PCOL, title = typ,
    ylab_text = "Relative importance (%)",
    legend = (typ == "Bacteria"))
}
save_grob(gridExtra::arrangeGrob(grobs = pd, nrow = 2), "Figure 5d.png", 3.16, 8.64)

message("Figure 5 written to ", OUT)
