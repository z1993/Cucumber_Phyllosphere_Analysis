# Figure 2: panels a-e.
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
a <- read_sheet("Figure 2a")
a <- num_cols(a, c("Chao1 for fungi", "Shannon for fungi",
                   "Pielou_J for fungi", "Pd_faith for fungi"))
a$Group <- factor(a$Group, levels = GRP)
al <- tidyr::pivot_longer(a, cols = -Group, names_to = "metric", values_to = "value")
al$kingdom <- ifelse(grepl("fungi", al$metric), "Fungi", "Bacteria")
al$metric <- factor(gsub(" for (bacteria|fungi)", "", al$metric),
                    levels = c("Chao1", "Pd_faith", "Pielou_J", "Shannon"))

LET_A <- list(
  Bacteria = setNames(rep("a", 4), GRP),
  Fungi = c(EG = "a", NC = "ab", SC = "a", UP = "b"))

for (king in c("Bacteria", "Fungi")) {
  z <- al[al$kingdom == king, ]
  p <- violin_gg(z, ymax = 1.05, letter_override = LET_A[[king]],
                 facet = "metric", ncol = 2,
                 ylab_text = "Alpha diversity indices")
  save_plot(p, paste0("Figure 2a_", if (king == "Bacteria") "up" else "down", ".png"),
               7.2, 4.7)
}

# (b) PCoA
b <- read_sheet("Figure 2b")
nm <- names(b)
i1 <- which(grepl("^PC1", nm)); i2 <- which(grepl("^PC2", nm))
names(b)[i1[1]] <- "PC1_bac"; names(b)[i1[2]] <- "PC1_fun"
names(b)[i2[1]] <- "PC2_bac"; names(b)[i2[2]] <- "PC2_fun"
b <- num_cols(b, c("PC1_bac", "PC2_bac", "PC1_fun", "PC2_fun"))
b <- b[stats::complete.cases(b[, c("PC1_bac", "PC2_bac", "PC1_fun", "PC2_fun")]), ]
b$Group <- factor(b$Group, levels = GRP)

for (s in list(
  list(x = "PC1_bac", y = "PC2_bac", title = "PCoA – Bacterial communities",
       xl = "PC1 (46%)", yl = "PC2 (19%)", file = "Figure 2b_up.png"),
  list(x = "PC1_fun", y = "PC2_fun", title = "PCoA – Fungal communities",
       xl = "PC1 (61%)", yl = "PC2 (9%)", file = "Figure 2b_down.png"))) {
  p <- pcoa_gg(b, s$x, s$y, GRP, COL, s$title, s$xl, s$yl)
  save_plot(p, s$file, 9.0, 7.2)
}

# (c) Bray-Curtis distance
d2d <- read_sheet("Figure 2d")
smap <- setNames(as.character(d2d$Group), as.character(d2d$ID))
for (s in list(
  list(sheet = "Figure 2c for bacteria", file = "Figure 2c_up.png",
       ov = c(EG = "a", NC = "bc", SC = "b", UP = "c")),
  list(sheet = "Figure 2c for fungi", file = "Figure 2c_down.png",
       ov = c(EG = "a", NC = "abc", SC = "b", UP = "c")))) {
  m <- dist_long(read_dist(s$sheet), smap, GRP)
  p <- box_jitter_gg(m, value = "distance", ymax = 1.04,
                     letter_override = s$ov) +
    labs(y = "Bray–Curtis distance")
  save_plot(p, s$file, 4.1, 4.12)
}

# (d) Specpool
for (s in list(
  list(col = "Specpool for bacteria", file = "Figure 2d_left.png",
       ov = c(EG = "a", NC = "b", SC = "c", UP = "a")),
  list(col = "Specpool for fungi", file = "Figure 2d_right.png",
       ov = c(EG = "a", NC = "b", SC = "a", UP = "a")))) {
  z <- d2d[, c(s$col, "Group")]
  names(z)[1] <- "value"
  z$Group <- factor(z$Group, levels = GRP)
  p <- violin_gg(z, ymax = 1.06, letter_override = s$ov) +
    labs(y = "Specpool (chao)")
  save_plot(p, s$file, 4.1, 3.84)
}

# (e) alpha/beta contribution
LE <- list(
  bacteria = data.frame(
    fraction = rep(c("Alpha", "Beta"), each = 4), group = rep(GRP, 2),
    letters = c("ab", "ab", "a", "b", "ab", "ab", "a", "b")),
  fungi = data.frame(
    fraction = rep(c("Alpha", "Beta"), each = 4), group = rep(GRP, 2),
    letters = c("a", "b", "b", "b", "a", "b", "b", "b")))

for (s in list(
  list(sheet = "Figure 2e for bacteria", file = "Figure 2e_left.png", ov = LE$bacteria),
  list(sheet = "Figure 2e for fungi", file = "Figure 2e_right.png", ov = LE$fungi))) {
  x <- num_cols(read_sheet(s$sheet), c("Q.alpha.st", "Q.Beta.st"))
  x$Group <- factor(x$Group, levels = GRP)
  long <- tidyr::pivot_longer(x, cols = c(Q.alpha.st, Q.Beta.st),
                              names_to = "fraction", values_to = "value")
  long$fraction <- c(Q.alpha.st = "Alpha", Q.Beta.st = "Beta")[long$fraction]
  long$value <- long$value * 100
  ov <- s$ov
  tops <- tapply(long$value, long$fraction, max, na.rm = TRUE) * 1.06
  ov$ypos <- as.numeric(tops[ov$fraction])
  p <- box_jitter_gg(long, seed = 1, ymax = 1.06, letter_override = ov) +
    facet_grid(fraction ~ ., scales = "free_y") +
    labs(y = "Contribution (%) to gamma diversity") +
    theme(strip.text.y = element_text(angle = 90, face = "bold", size = 12),
          strip.placement = "inside")
  save_plot(p, s$file, 4.32, 4.98)
}

message("Figure 2 written to ", OUT)
