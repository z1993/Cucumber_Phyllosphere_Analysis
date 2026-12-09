# Figure 4: panels 4b and 4d (other panels have no numerical source data).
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

d2d <- read_sheet("Figure 2d")
map_group <- setNames(as.character(d2d$Group),
                      sub("-.*$", "", as.character(d2d$ID)))
have_venn <- requireNamespace("VennDiagram", quietly = TRUE)

for (k in seq_along(c("Figure 4b for bacteria", "Figure 4b for fungi"))) {
  sheet <- c("Figure 4b for bacteria", "Figure 4b for fungi")[k]
  fname <- c("Figure 4b_bacteria.png", "Figure 4b_fungi.png")[k]
  ptab <- read_sheet(sheet)
  key <- sub("-.*$", "", as.character(ptab$Group))
  ptab$Group <- unname(map_group[key])
  ptab <- ptab[!is.na(ptab$Group) & !is.na(ptab$OTU), , drop = FALSE]
  sets <- lapply(GRP, function(g) unique(as.character(ptab$OTU[ptab$Group == g])))
  names(sets) <- GRP

  if (have_venn) {
    g <- VennDiagram::venn.diagram(
      sets, filename = NULL, category.names = GRP,
      fill = unname(COL[GRP]), alpha = 0.45,
      cex = 1, cat.cex = 1, cat.fontface = "bold", margin = 0.08)
    save_grob(g, fname, 6, 6)
  } else {
    rows <- list()
    for (r in 1:4) {
      for (cmb in utils::combn(GRP, r, simplify = FALSE)) {
        s <- Reduce(intersect, sets[cmb])
        if (length(s)) rows[[length(rows) + 1L]] <-
          data.frame(combo = paste(cmb, collapse = "+"), n = length(s))
      }
    }
    fb <- do.call(rbind, rows)
    fb <- fb[order(-fb$n), ]
    fb$combo <- factor(fb$combo, levels = rev(fb$combo))
    p <- ggplot(fb, aes(x = n, y = combo)) +
      geom_bar(stat = "identity", fill = "#9ecae1", colour = "black") +
      labs(x = "Number of OTUs", y = NULL,
           title = paste0(sub(".png$", "", fname), " (UpSet-style)")) +
      theme_plot
    save_plot(p, fname, 6, 6)
  }
}

tax <- read_sheet("Figure 4d")
cnt <- table(as.character(tax$Genus))
palette <- c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
             "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf", "#aec7e8")
grDevices::png(file.path(OUT, "Figure 4d.png"), width = 7, height = 7,
               units = "in", res = 600)
graphics::par(mar = c(0, 0, 0, 0))
graphics::pie(as.integer(cnt),
              labels = paste0(names(cnt), " (", as.integer(cnt), ")"),
              col = rep(palette, length.out = length(cnt)),
              cex = 0.85, label.pos = 0.68)
grDevices::dev.off()
message("written Figure 4d.png")

message("Figure 4 written to ", OUT)
