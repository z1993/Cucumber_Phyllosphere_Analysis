# Figure 8: composite panels a-j, plus each panel as a separate file.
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

add_tag <- function(p, tag) {
  p + annotate("text", x = -Inf, y = Inf, label = tag,
               hjust = -0.04, vjust = 1.05, fontface = "bold", size = 3)
}

# (a) fungal phyla
fa <- read_sheet("Figure 8f")
fa <- fa[!is.na(fa$Group), , drop = FALSE]
groups_a <- unique(as.character(fa$Group))
cols_a <- c("Ascomycota", "Basidiomycota", "Others")
fa_l <- stats::aggregate(fa[, cols_a], by = list(Group = fa$Group), FUN = mean, na.rm = TRUE)
fa_l <- tidyr::pivot_longer(fa_l, cols = tidyselect::all_of(cols_a),
                            names_to = "Phylum", values_to = "value")
fa_l$Phylum <- factor(fa_l$Phylum, levels = cols_a)
fa_l$x <- as.numeric(factor(fa_l$Group, levels = groups_a)) - 1
pA <- ggplot(fa_l, aes(x = .data[["x"]], y = .data[["value"]], fill = .data[["Phylum"]])) +
  geom_area(position = "stack") +
  scale_fill_manual(values = c("#9ecae1", "#3288bd", "#c7e9c0")) +
  scale_x_continuous(breaks = 0:(length(groups_a) - 1), labels = groups_a) +
  coord_cartesian(ylim = c(0, 1), xlim = c(0, length(groups_a) - 1)) +
  labs(x = NULL, y = "Relative abundance", fill = "Fungal phylum") +
  theme_plot +
  theme(axis.text.x = element_text(angle = 55, hjust = 1, size = 8),
        axis.title.y = element_text(face = "bold", size = 10),
        legend.position = "right", legend.title = element_text(size = 9),
        legend.text = element_text(size = 9))
pA <- add_tag(pA, "(a)")

# (b) alpha diversity across samples
SMP <- c("PE26", "PE26-2", "PE26-3", "PMT-2", "PMT-3")
b <- read_sheet("Figure 8a")
b$Samples <- factor(b$Samples, levels = SMP)
bl <- tidyr::pivot_longer(b, cols = -Samples, names_to = "metric", values_to = "value")
metric_map <- c("Chao1 for fungi" = "Chao1", "Shannon for fungi" = "Shannon",
                "Pielou_J for fungi" = "Pielou_J", "Pd_faith for fungi" = "Pd_faith")
bl$metric <- unname(metric_map[bl$metric])
pal <- setNames(c("#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3", "#a6d854"), SMP)
gB <- gridExtra::arrangeGrob(grobs = lapply(
  c("Chao1", "Pd_faith", "Pielou_J", "Shannon"), function(met) {
    violin_gg(bl[bl$metric == met, ], group = "Samples", order = SMP,
              colors = pal, ymax = 1.05) +
      labs(title = met) +
      theme(plot.title = element_text(face = "bold", size = 9, hjust = 0.5),
            axis.text.x = element_text(angle = 60, hjust = 1, size = 7))
  }), nrow = 2)

# (c)(d) PCoA
pg <- list()
for (s in list(
  list(sheet = "Figure 8b", r2 = "0.24", pv = "0.003",
       xp = "PC1 (63%)", yp = "PC2 (16%)", tag = "(c)", title = "PCoA (3 d)"),
  list(sheet = "Figure 8c", r2 = "0.65", pv = "0.001",
       xp = "PC1 (75%)", yp = "PC2 (19%)", tag = "(d)", title = "PCoA (21 d)"))) {
  df <- num_cols(read_sheet(s$sheet), c("PC1", "PC2"))
  df <- df[stats::complete.cases(df[, c("PC1", "PC2")]), , drop = FALSE]
  df$Group <- factor(df$group, levels = c("PE26", "PMT"))
  p <- pcoa_gg(df, "PC1", "PC2", c("PE26", "PMT"),
               c(PE26 = "#fb9a99", PMT = "#7fcdbb"),
               s$title, s$xp, s$yp, legend = FALSE)
  pg[[length(pg) + 1L]] <- p + annotate(
    "text", x = -Inf, y = Inf,
    label = paste0(s$tag, "\nR²=", s$r2, "\np=", s$pv),
    hjust = -0.03, vjust = 1.05, fontface = "bold", size = 2.4) +
    theme(plot.title = element_text(face = "bold", size = 8),
          axis.title = element_text(face = "bold", size = 8),
          axis.text = element_text(size = 8))
}

# (e)(f) Bray-Curtis
pef <- list()
for (k in seq_along(c("Figure 8d", "Figure 8e"))) {
  df <- read_sheet(c("Figure 8d", "Figure 8e")[k])
  names(df) <- c("value", "Group")
  df <- num_cols(df, "value")
  df <- df[!is.na(df$value) & !is.na(df$Group), , drop = FALSE]
  ord <- unique(as.character(df$Group))
  pal2 <- setNames(c("#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3", "#a6d854", "#ffd92f")[seq_along(ord)], ord)
  p <- box_jitter_gg(df, order = ord, colors = pal2, seed = 0,
                     ymax = 1.05, mean_line = FALSE) +
    labs(x = NULL, y = "Bray-Curtis distance") +
    theme(axis.title.y = element_text(face = "bold", size = 8),
          axis.text = element_text(size = 8))
  pef[[k]] <- add_tag(p, c("(e)", "(f)")[k])
}

# (g)(h)(i) Alternaria abundance
gm <- c(PE26 = "#9ecae1", PE23 = "#c7e9c0", PE44 = "#a6dba0",
        PE73 = "#7bccc4", PE76 = "#fb9a99")
pghi <- list()
for (k in seq_along(c("Figure 8g", "Figure 8h", "Figure 8i"))) {
  df <- read_sheet(c("Figure 8g", "Figure 8h", "Figure 8i")[k])
  names(df) <- c("Group", "value")
  df <- num_cols(df, "value")
  df <- df[!is.na(df$value) & !is.na(df$Group), , drop = FALSE]
  p <- box_jitter_gg(df, order = names(gm), colors = gm, seed = k,
                     ymax = 1.05, mean_line = FALSE) +
    labs(x = NULL, y = "Relative abundance of Alternaria sp.(%)") +
    theme(axis.title.y = element_text(face = "bold", size = 8),
          axis.text = element_text(size = 8))
  pghi[[k]] <- add_tag(p, c("(g)", "(h)", "(i)")[k])
}

# (j) Alternaria vs white spot ratio
j <- read_sheet("Figure 8j")
names(j) <- c("White_spot_ratio", "Alternaria", "Group")
j <- num_cols(j, c("White_spot_ratio", "Alternaria"))
j <- j[stats::complete.cases(j[, c("White_spot_ratio", "Alternaria")]), , drop = FALSE]
fit <- stats::lm(j$White_spot_ratio ~ j$Alternaria)
xx <- seq(min(j$Alternaria), max(j$Alternaria), length.out = 100)
pred <- coef(fit)[1] + coef(fit)[2] * xx
pJ <- ggplot(j, aes(x = .data[["Alternaria"]], y = .data[["White_spot_ratio"]])) +
  geom_point(aes(colour = Group), size = 2, alpha = 0.85, shape = 16) +
  geom_line(data = data.frame(x = xx, y = pred),
            aes(x = .data[["x"]], y = .data[["y"]]),
            inherit.aes = FALSE, colour = "#2E6FB7", linewidth = 1.0) +
  annotate("text", x = -Inf, y = Inf, label = "R = -0.82,  p = 2.1e-13",
           hjust = -0.05, vjust = 1.1, fontface = "bold", size = 3.2) +
  labs(x = "Relative abundance of Alternaria sp.(%)",
       y = "White spot ratio (%)") +
  theme_plot +
  theme(axis.title = element_text(face = "bold", size = 10),
        legend.position = "right", legend.title = element_text(size = 9),
        legend.text = element_text(size = 8))
pJ <- add_tag(pJ, "(j)")

# Individual panels
save_plot(pA, "Figure 8a.png", 6.0, 4.2)
save_grob(gB, "Figure 8b.png", 5.2, 5.0)
for (k in seq_along(pg)) save_plot(pg[[k]], paste0("Figure 8", c("c", "d")[k], ".png"), 5.0, 4.6)
for (k in seq_along(pef)) save_plot(pef[[k]], paste0("Figure 8", c("e", "f")[k], ".png"), 5.0, 4.6)
for (k in seq_along(pghi)) save_plot(pghi[[k]], paste0("Figure 8", c("g", "h", "i")[k], ".png"), 5.0, 4.6)
save_plot(pJ, "Figure 8j.png", 6.0, 4.8)

# Composite
lay <- rbind(c(1, 1, 1, 1, 1, 1),
             c(2, 2, 3, 4, 5, 6),
             c(7, 8, 9, 10, 10, 10))
g <- gridExtra::arrangeGrob(
  grobs = list(pA, gB, pg[[1]], pg[[2]], pef[[1]], pef[[2]],
               pghi[[1]], pghi[[2]], pghi[[3]], pJ),
  layout_matrix = lay, widths = rep(1, 6), heights = c(0.55, 1, 1.1))
save_grob(g, "Figure 8.png", 8.93, 12.63)

message("Figure 8 written to ", OUT)
