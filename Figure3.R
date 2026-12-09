# Figure 3: panels a-c.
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

# (a) phylum-level stacked area
BAC_STACK <- c("Others", "Spirochaetes", "Chloroflexi", "Acidobacteria",
               "Cyanobacteria", "Deinococcus-Thermus", "Firmicutes",
               "Bacteroidetes", "Proteobacteria", "Actinobacteria")
BAC_COL <- c(Actinobacteria = "#aacde3", Proteobacteria = "#448fb6",
             Bacteroidetes = "#a6d682", Firmicutes = "#f88c80",
             `Deinococcus-Thermus` = "#8768b4", Cyanobacteria = "#f6bb6d",
             Spirochaetes = "#c994c7", Others = "#b56740",
             Acidobacteria = "#c7e9c0", Chloroflexi = "#dadaeb")
FUN_STACK <- c("Others", "Basidiomycota", "Ascomycota")
FUN_COL <- c(Ascomycota = "#aacde3", Basidiomycota = "#448fb6",
             Others = "#a6d682")

stacked_area_gg <- function(df, phyla, colors, title) {
  parts <- list(); sid <- 0L
  for (gi in seq_along(GRP)) {
    z <- df[df$Group == GRP[gi], , drop = FALSE]
    if (nrow(z) == 0L) next
    xs <- (gi - 1) * 1.18 + seq(0, 1, length.out = nrow(z))
    for (p in phyla) {
      parts[[length(parts) + 1L]] <- data.frame(
        sid = seq_len(nrow(z)) + sid, x = xs, Phylum = p,
        value = num(z[[p]]), stringsAsFactors = FALSE)
    }
    sid <- sid + nrow(z)
  }
  d <- do.call(rbind, parts)
  d <- d[order(d$sid, match(d$Phylum, phyla)), ]
  d$ymax <- ave(d$value, d$sid, FUN = cumsum)
  d$ymin <- d$ymax - d$value
  d$Phylum <- factor(d$Phylum, levels = rev(phyla))
  ggplot(d, aes(x = .data[["x"]], ymin = .data[["ymin"]],
                ymax = .data[["ymax"]], fill = .data[["Phylum"]])) +
    geom_ribbon(colour = NA) +
    scale_fill_manual(values = colors) +
    scale_x_continuous(breaks = (seq_along(GRP) - 1) * 1.18 + 0.5, labels = GRP) +
    coord_cartesian(xlim = c(-0.06, 3 * 1.18 + 1.06), ylim = c(0, 100)) +
    labs(x = NULL, y = "Relative abundance", title = title, fill = NULL) +
    theme_plot +
    theme(axis.text = element_text(size = 9, colour = "black"),
          axis.title.y = element_text(face = "bold", size = 11),
          plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
          legend.position = "right", legend.title = element_text(face = "bold"),
          legend.text = element_text(size = 9),
          panel.border = element_rect(fill = NA, colour = "black"),
          axis.line = element_blank())
}

d2d <- read_sheet("Figure 2d")
smap <- setNames(as.character(d2d$Group), as.character(d2d$ID))
ba <- read_sheet("Figure 3a for bacteria")
names(ba)[names(ba) == "Phylum"] <- "ID"
ba$ID <- as.character(ba$ID)
ba$Group <- smap[ba$ID]
ba <- ba[!is.na(ba$Group), , drop = FALSE]
fu <- read_sheet("Figure 3a for fungi")[, 1:4]
names(fu)[names(fu) == "Groups"] <- "Group"
fu$Group <- factor(fu$Group, levels = GRP)

gA <- gridExtra::arrangeGrob(
  stacked_area_gg(ba, BAC_STACK, BAC_COL, "Bacteria"),
  stacked_area_gg(fu, FUN_STACK, FUN_COL, "Fungal"),
  nrow = 2, heights = c(1, 1))
save_grob(gA, "Figure 3a.png", 9.6, 4.8)

# (b) genus abundance
genera <- c("Sphingomonas", "Methylobacterium", "Pseudomonas",
            "Phyllobacterium", "Stenotrophomonas", "Neorhizobium",
            "Alternaria sp.", "Cladosporium sp.", "P. xanthii")
raw <- c("Sphingomonas", "Methylobacterium", "Pseudomonas",
         "Phyllobacterium", "Stenotrophomonas", "Neorhizobium",
         "Alternaria sp.", "Cladosporium sp.", "Podosphaera xanthii")
b <- num_cols(read_sheet("Figure 3b"), raw)
b$Group <- factor(b$Group, levels = GRP)
names(b)[names(b) == "Podosphaera xanthii"] <- "P. xanthii"
bl <- tidyr::pivot_longer(b, cols = tidyselect::all_of(genera),
                          names_to = "Genus", values_to = "value")
LET <- data.frame(
  Genus = rep(genera, each = 4), group = rep(GRP, 9),
  letters = c("ab","a","ab","b", "ab","a","b","b", "a","a","a","a",
              "ab","ab","a","b", "a","ab","ab","b", "a","a","a","a",
              "a","b","ab","ab", "a","b","ab","b", "a","b","ab","b"))
p <- box_jitter_gg(bl, ymax = 1.05, letter_override = LET,
                   facet = "Genus", ncol = 3, mean_line = FALSE) +
  labs(y = "Relative abundance (%)")
save_plot(p, "Figure 3b.png", 12.24, 8.64)

# (c) ecological processes
PCOL <- c("Homogeneous selection" = "#ffec3d",
          "Heterogeneous selection" = "#009e79",
          "Homogenizing dispersal" = "#56b4e9",
          "Drift" = "#b30000")
c3 <- read_sheet("Figure 3c")
c3$Group <- factor(c3$Group, levels = GRP)
for (typ in c("Bacteria", "Fungi")) {
  z <- c3[c3$Type == typ, ]
  keep <- names(PCOL)[names(PCOL) %in% unique(z$process)]
  p <- stacked_bar_gg(z, value = "perc", hue = "process", x_order = GRP,
                      hue_order = keep, colors = PCOL,
                      ylab_text = "Percent of site pairs")
  save_plot(p, paste0("Figure 3c_", if (typ == "Bacteria") "up" else "down", ".png"),
               8.06, 3.94)
}

message("Figure 3 written to ", OUT)
