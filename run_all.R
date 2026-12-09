# Run all main-figure scripts in this folder.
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

for (s in c("Figure2.R", "Figure3.R", "Figure4.R", "Figure5.R",
            "Figure6.R", "Figure7.R", "Figure8.R")) {
  message("\n===== ", s, " =====")
  source(file.path(SRC, s), encoding = "UTF-8")
}

message("\nAll figures written to ", Sys.getenv("FIG_OUT", unset = "figures"))
