# Regenerate the serum metal-ion values of PMC11208470 in base R: set.seed(123) and rnorm().
#
# The paper says its statistics were run in "R software (v3.6.3)" (Methods, 2.6). This script
# needs no extra packages and gives the same numbers as replay.py (which rebuilds R's stream in
# NumPy). Tested with R 4.3.3.
#
# Recipe, per metal (the seed is restarted for each metal):
#   set.seed(123); bpe <- rnorm(211, mean_bpe, sd_bpe); mpe <- rnorm(211, mean_mpe, sd_mpe)
#   mpe <- c(mpe, mpe[k:(k + 5)])     # the last six MPE rows repeat six earlier MPE values
# Calcium and copper have an MPE column; magnesium and zinc are reproduced only for BPE. The
# magnesium MPE and zinc MPE columns are not reproduced (see README.md, "Not explained").
#
# Run:  Rscript replay.R     (exits non-zero if any claimed cell fails to reproduce)

d <- read.csv("serum_metals.csv", encoding = "UTF-8", colClasses = "character", check.names = FALSE)

# sheet, BPE (mean, sd), MPE (mean, sd) or NULL, first repeated MPE row (1-based), digits the sheet keeps (significant or decimals)
sheets <- list(
  list("Serum Calcium (mg dL)",  c(11.4, 0.88), c(12.5, 1.81), 107, c('sig', 15)),
  list("Serum Magnesium (mEq L)", c(2.2, 0.58), NULL,           NA,   c('dp', 6)),
  list("Serum Copper (μg dL)",   c(150, 14),    c(160, 28),     70,  c('sig', 15)),
  list("Serum Zn (µmol L)",      c(12, 2.1),    NULL,           NA,   c('sig', 7)))

spacing <- function(x) .Machine$double.eps * 2^floor(log2(abs(x)))
ok <- 0; n <- 0
for (s in sheets) {
  set.seed(123)
  bpe <- rnorm(211, s[[2]][1], s[[2]][2])
  cols <- list(bpe); names(cols) <- paste(s[[1]], "BPE")
  if (!is.null(s[[3]])) {
    mpe <- rnorm(211, s[[3]][1], s[[3]][2])
    cols[[paste(s[[1]], "MPE")]] <- c(mpe, mpe[s[[4]]:(s[[4]] + 5)])
  }
  for (col in names(cols)) {
    pub <- as.numeric(d[[col]][d[[col]] != ""])
    g <- cols[[col]]
    # digits the cell keeps: magnesium BPE 6 decimals; zinc BPE 7 significant digits; calcium and copper up
    # to 15 significant digits, capped by the decimals the cell shows (trailing digits can be dropped)
    kind <- s[[5]][1]; kept <- as.numeric(s[[5]][2])
    txt <- d[[col]][d[[col]] != ""]
    dec <- if (kind == "dp") kept else kept - 1 - floor(log10(abs(pub)))
    if (kind == "sig" && kept == 15) dec <- pmin(dec, nchar(sub("^[^.]*\\.?", "", txt)))
    hit <- abs(pub - g) <= 0.5 * 10^-dec + 4 * spacing(pub)
    cat(sprintf("%s: %d of %d cells reproduced\n", col, sum(hit), length(pub)))
    ok <- ok + sum(hit); n <- n + length(pub)
  }
}
cat(sprintf("\n%d of %d claimed cells reproduced in R (rnorm after set.seed(123)).\n", ok, n))
quit(status = if (ok == n) 0 else 1)
