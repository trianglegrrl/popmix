#!/usr/bin/env Rscript
# Q3: admixtools2's side of the f-statistics sweep (hardening/sweep_fstats.py).
#
# Usage: Rscript hardening/sweep_fstats.R CASES.json OUT_DIR WORKER N_WORKERS
#
# For each case of CASES.json this worker owns (case i with i %% N == WORKER),
# runs f2_from_geno with the case's populations and filters, then f2(),
# f3() and f4() of every combination and fst() on the genotypes, and writes
# OUT_DIR/<case>.R.json: the block lengths, every pair's f2 blocks and those
# tables, or the error.

suppressPackageStartupMessages({
  library(admixtools)
  library(jsonlite)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
cases <- fromJSON(args[1], simplifyVector = FALSE)
out_dir <- args[2]
worker <- as.integer(args[3])
n_workers <- as.integer(args[4])

for (i in seq_along(cases)) {
  if ((i - 1) %% n_workers != worker) next
  case <- cases[[i]]
  dest <- file.path(out_dir, paste0(case$name, ".R.json"))
  if (file.exists(dest)) next
  pops <- unlist(case$pops)
  filters <- list(blgsize = case$blgsize, maxmiss = case$maxmiss, minmaf = case$minmaf, maxmaf = case$maxmaf,
                  transitions = case$transitions, transversions = case$transversions, auto_only = case$auto_only,
                  adjust_pseudohaploid = TRUE)
  poly <- if (isTRUE(case$poly_only)) "f2" else FALSE
  started <- Sys.time()
  result <- tryCatch({
    f2_blocks <- do.call(f2_from_geno, c(list(case$prefix, pops = pops, poly_only = poly, apply_corr = TRUE,
                                              verbose = FALSE), filters))
    block_lengths <- readr::parse_number(dimnames(f2_blocks)[[3]])
    blocks <- list()
    for (a in seq_along(pops)) for (b in seq_along(pops)) if (a < b) {
      blocks[[paste(pops[a], pops[b], sep = "|")]] <- unname(f2_blocks[pops[a], pops[b], ])
    }
    # fst() stops where no block has every pair's FST (pseudo-haploid samples alone): the rest still compares
    fst_stats <- tryCatch(select(do.call(fst, c(list(case$prefix, pop1 = pops, poly_only = poly, verbose = FALSE),
                                                filters)), pop1, pop2, est, se),
                          error = function(e) list(error = conditionMessage(e)))
    list(block_lengths = block_lengths, f2_blocks = blocks,
         f2 = select(f2(f2_blocks), pop1, pop2, est, se),
         f3 = select(f3(f2_blocks), pop1, pop2, pop3, est, se),
         f4 = select(f4(f2_blocks), pop1, pop2, pop3, pop4, est, se),
         fst = fst_stats)
  }, error = function(e) list(error = conditionMessage(e)))
  result$seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  write_json(result, dest, digits = I(17), auto_unbox = TRUE)
  cat(sprintf("%s %s %.0fs\n", case$name, if (is.null(result$error)) "ok" else "error", result$seconds))
}
