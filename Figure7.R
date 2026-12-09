# Figure 7: panels d and e (a-c are photographs).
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

for (s in list(
  list(sheet = "Figure 7d", col = "White spot ration/%",
       file = "Figure 7d.png", ylab = "White spot ratio (%)"),
  list(sheet = "Figure 7e", col = "Disease incidence(100%)",
       file = "Figure 7e.png", ylab = "Disease incidence (%)"))) {
  df <- read_sheet(s$sheet)
  names(df)[names(df) == s$col] <- "value"
  df <- num_cols(df, "value")
  df <- df[!is.na(df$value) & !is.na(df$Samples), , drop = FALSE]
  df$Samples <- factor(df$Samples, levels = GRP7)
  p <- box_jitter_gg(df, group = "Samples", order = GRP7, colors = COL7,
                     seed = 0, ymax = 1.04, mean_line = FALSE) +
    labs(x = NULL, y = s$ylab)
  save_plot(p, s$file, 10, 5)
}

message("Figure 7 written to ", OUT)
