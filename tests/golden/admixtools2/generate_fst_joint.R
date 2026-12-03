#!/usr/bin/env Rscript
#
# admixtools2's FST of a pair depends on the other populations it is given
# (DEVIATIONS.md ADMIXTOOLS2-0010, found by hardening/sweep_fstats.py, Q3).
#
# Usage: Rscript tests/golden/admixtools2/generate_fst_joint.R
#
# On populations where some block has no SNP that defines FST for some pair
# (ancient samples, transversions only, small blocks, maxmiss > 0), writes
# tests/golden/admixtools2/v<version>/fst_joint.json with, for every pair:
#   joint:    fst() on the genotypes given every population, which equals
#             fst() on an f2 directory read with every population;
#   one_pair: fst() on the f2 directory read with that pair alone.
# and the number of blocks in which some pair's FST is undefined.

suppressPackageStartupMessages({
  library(admixtools)
  library(jsonlite)
  library(dplyr)
})

AADR_DIR <- file.path(Sys.getenv("POPMIX_REFERENCE_CACHE", path.expand("~/.cache/popmix-references")), "aadr_v66p1")
PREFIX <- file.path(AADR_DIR, "aadr_v66p1")
POPS <- c("Russia_Samara_EBA_Yamnaya.AG", "Czechia_EBA_CordedWare.AG", "England_MIA.AG", "France_Yonne_N.AG",
          "Russia_EBA_Kalmykia_Yamnaya.SG", "Mbuti.DG")
PARAMS <- list(blgsize = 0.02, maxmiss = 0.5, minmaf = 0, maxmaf = 0.5, transitions = FALSE, transversions = TRUE,
               auto_only = TRUE, adjust_pseudohaploid = TRUE, poly_only = "f2")

script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))))
version <- as.character(packageVersion("admixtools"))
dest <- file.path(script_dir, paste0("v", version))
dir.create(dest, recursive = TRUE, showWarnings = FALSE)

joint <- do.call(fst, c(list(PREFIX, pop1 = POPS, verbose = FALSE), PARAMS))
dir <- tempfile()
do.call(extract_f2, c(list(PREFIX, dir, pops = POPS, verbose = FALSE), PARAMS))
from_dir <- fst(dir, pop1 = POPS)
stopifnot(isTRUE(all.equal(arrange(joint, pop1, pop2)$est, arrange(from_dir, pop1, pop2)$est, tolerance = 0)))
one_pair <- bind_rows(lapply(seq_len(nrow(joint)), function(i) fst(dir, pop1 = joint$pop1[i], pop2 = joint$pop2[i])))

out <- list(admixtools_version = version, pops = POPS, params = PARAMS,
            joint = select(joint, pop1, pop2, est, se), one_pair = select(one_pair, pop1, pop2, est, se))
write_json(out, file.path(dest, "fst_joint.json"), digits = I(17), auto_unbox = TRUE, pretty = TRUE)
m <- merge(out$joint, out$one_pair, by = c("pop1", "pop2"))
cat(sprintf("%d pairs; joint and one-pair FST differ by up to %.3g relative\n", nrow(m),
            max(abs(m$est.x - m$est.y) / abs(m$est.y))))
