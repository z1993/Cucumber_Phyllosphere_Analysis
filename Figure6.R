# Figure 6: panels a, c and d (merged from the old separate scripts).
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

DISEASE <- "#F8766D"; HEALTHY <- "#00BFC4"; FIT <- "#2E6FB7"
OFFSET <- 0.01; XMAX <- 0.52

p_fmt <- function(p) {
  if (p < 1e-15) return("p < 2.2e-16")
  if (p < 1e-4) return(sprintf("p = %.2e", p))
  sprintf("p = %.3f", p)
}

fit_panel <- function(df, col) {
  x <- log(num(df[["White spot ratio"]]) + OFFSET)
  y <- num(df[[col]])
  fit <- stats::lm(y ~ x)
  list(fit = fit, rsq = summary(fit)$r.squared,
       p = summary(fit)$coefficients[2, 4], x = x, y = y)
}

scatter_panel <- function(df, spec, tag_y = NULL) {
  f <- fit_panel(df, spec$col)
  xx <- seq(-0.002, XMAX, length.out = 300)
  line <- data.frame(x = xx, y = coef(f$fit)[1] + coef(f$fit)[2] * log(xx + OFFSET))
  dat <- data.frame(x = num(df[["White spot ratio"]]), y = f$y, Group = df$Group)
  lab <- paste0("R² = ", sprintf("%.2f", f$rsq), "\n", p_fmt(f$p))
  ytext <- if (is.null(tag_y)) Inf else spec$ylim[1] + tag_y * diff(spec$ylim)
  ggplot(dat, aes(x = .data[["x"]], y = .data[["y"]])) +
    geom_point(aes(colour = Group), size = 1.6, alpha = 0.85, shape = 16,
               show.legend = FALSE) +
    geom_line(data = line, aes(x = .data[["x"]], y = .data[["y"]]),
              inherit.aes = FALSE, colour = FIT, linewidth = 1.0) +
    scale_colour_manual(values = c(Disease = DISEASE, Healthy = HEALTHY), guide = "none") +
    annotate("text", x = Inf, y = ytext, label = lab,
             hjust = 1.05, vjust = if (is.null(tag_y)) 1.15 else 1.0,
             fontface = "bold", size = 3.4) +
    scale_y_continuous(breaks = spec$breaks) +
    coord_cartesian(xlim = c(-0.015, XMAX), ylim = spec$ylim) +
    labs(x = spec$xlab, y = spec$ylab, title = spec$title) +
    theme_plot +
    theme(axis.title = element_text(face = "bold", size = 10),
          axis.text = element_text(size = 8),
          plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8))
}

group_legend <- function() {
  p <- ggplot(data.frame(Group = c("Disease", "Healthy")),
              aes(x = 1, y = 1, colour = Group)) +
    geom_point(size = 3.2) +
    scale_colour_manual(values = c(Disease = DISEASE, Healthy = HEALTHY)) +
    theme_void() + theme(legend.position = "right",
                         legend.background = element_blank(),
                         legend.text = element_text(size = 10)) +
    labs(colour = NULL)
  get_legend(p)
}

# ------------------------------------------------------------------ (a) ------
a <- read_sheet("Figure 6a")
need <- c("White spot ratio", "Group", "Bacterial_Chao1", "Fungal_Chao1",
          "Bacterial_beta_structure", "Fungal_beta_structure")
a <- num_cols(a, setdiff(need, "Group"))
a <- a[stats::complete.cases(a[, need]), , drop = FALSE]

spec_a <- list(
  list(ylab = "Bacterial Chao1", col = "Bacterial_Chao1",
       ylim = c(0, 2600), breaks = c(0, 500, 1000, 1500, 2000, 2500)),
  list(ylab = "Bacterial structure", col = "Bacterial_beta_structure",
       ylim = c(0.45, 1.45), breaks = c(0.5, 0.75, 1.0, 1.25)),
  list(ylab = "Fungal Chao1", col = "Fungal_Chao1",
       ylim = c(350, 1600), breaks = c(400, 800, 1200, 1600)),
  list(ylab = "Fungal structure", col = "Fungal_beta_structure",
       ylim = c(0.45, 1.50), breaks = c(0.5, 0.75, 1.0, 1.25, 1.5)))
for (i in seq_along(spec_a)) {
  spec_a[[i]]$xlab <- if (i > 2) "White spot ratio" else NULL
}
plots_a <- lapply(spec_a, function(s) scatter_panel(a, s))
g_a <- gridExtra::arrangeGrob(
  grobs = c(plots_a, list(group_legend())),
  layout_matrix = matrix(c(1, 2, 5, 3, 4, 5), nrow = 2, byrow = TRUE),
  widths = c(1, 1, 0.42))
save_grob(g_a, "Figure 6a.png", 7.2, 5.6)

# ------------------------------------------------------------------ (c) ------
GENUS <- c("Alternaria", "Cercospora", "Golubevia", "Irpex",
           "Leptosphaeria", "Rhizoctonia", "Schizophyllum", "Septoriella",
           "Leptospora", "Limonomyces", "Peniophora", "Phaeosphaeria",
           "Plectosphaerella", "Tilletiopsis", "Podosphaera")
GCOL <- setNames(c("#b2cfe1", "#e5b054", "#7db8e0", "#63a88c",
                   "#ebe279", "#a0d084", "#8b6b55", "#6c8ec4",
                   "#5987b9", "#d78146", "#cd91b5", "#ae6558",
                   "#f26aa8", "#cf5959", "#8e74b1"), GENUS)

c <- read_sheet("Figure 6c")
c$Fungal_genus <- factor(as.character(c$Fungal_genus), levels = GENUS)
c$Percent <- num(c[["Percent(%)"]])
pies <- lapply(c("Module_1", "Module_2", "Module_3"), function(mod) {
  z <- c[c$Module == mod, , drop = FALSE]
  ggplot(z, aes(x = "", y = Percent, fill = Fungal_genus)) +
    geom_bar(stat = "identity", width = 1, colour = "white", linewidth = 0.6) +
    scale_fill_manual(values = GCOL, guide = "none") +
    coord_polar(theta = "y", start = 0, direction = 1) +
    theme_void() + theme(legend.position = "none")
})
make_leg <- function(gs) {
  d <- data.frame(y = seq_along(gs), g = factor(gs, levels = gs))
  ggplot(d, aes(x = 1, y = y, colour = g)) +
    geom_point(size = 3.1, shape = 15) +
    scale_colour_manual(values = GCOL[gs], guide = "legend", name = NULL) +
    theme_void() + theme(legend.position = "right",
                         legend.background = element_blank(),
                         legend.text = element_text(size = 9),
                         legend.key.size = unit(0.11, "in"),
                         legend.margin = margin(0, 0, 0, 0))
}
leg_col <- gridExtra::arrangeGrob(
  grid::textGrob("Fungal genus", gp = grid::gpar(fontface = "bold", fontsize = 13)),
  gridExtra::arrangeGrob(get_legend(make_leg(GENUS[1:8])),
                         get_legend(make_leg(GENUS[9:15])), ncol = 2),
  ncol = 1, heights = c(0.14, 0.86))
g_c <- gridExtra::arrangeGrob(
  grobs = c(pies, list(leg_col)),
  layout_matrix = matrix(c(1, 2, 3, 4), nrow = 1),
  widths = c(1, 1, 1, 1.15))
save_grob(g_c, "Figure 6c.png", 9.6, 3.5)

# ------------------------------------------------------------------ (d) ------
d <- read_sheet("Figure 6d")
nd <- c("White spot ratio", "Group", "Module_1_relative_abundance",
        "Module_2_relative_abundance", "Module_3_relative_abundance")
d <- num_cols(d, setdiff(nd, "Group"))
d <- d[stats::complete.cases(d[, nd]), , drop = FALSE]
spec_d <- list(
  list(title = "Ecological cluster #1", col = "Module_1_relative_abundance",
       ylim = c(0, 0.78), breaks = c(0, 0.2, 0.4, 0.6), ylab = "Relative abundance",
       xlab = NULL, ty = 0.94),
  list(title = "Ecological cluster #2", col = "Module_2_relative_abundance",
       ylim = c(0, 0.14), breaks = c(0, 0.05, 0.10), ylab = NULL,
       xlab = "White spot ratio", ty = 0.94),
  list(title = "Ecological cluster #3", col = "Module_3_relative_abundance",
       ylim = c(0, 1.05), breaks = c(0, 0.25, 0.50, 0.75, 1.00), ylab = NULL,
       xlab = NULL, ty = 0.55))
plots_d <- lapply(spec_d, function(s) scatter_panel(d, s, tag_y = s$ty))
g_d <- gridExtra::arrangeGrob(
  grobs = c(plots_d, list(group_legend())),
  layout_matrix = matrix(c(1, 2, 3, 4), nrow = 1),
  widths = c(1, 1, 1, 0.42))
save_grob(g_d, "Figure 6d.png", 10.4, 3.9)

message("Figure 6 written to ", OUT)
