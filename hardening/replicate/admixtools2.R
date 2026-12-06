# The qpAdm models of replicate.py in admixtools2 (qpadm(prefix, ...): each f4 from the genotypes on the SNPs
# every population of the model has data for), on the files popmix read.
# Usage: Rscript admixtools2.R models.json out.json
suppressMessages(library(admixtools))
suppressMessages(library(jsonlite))
args <- commandArgs(trailingOnly = TRUE)
models <- fromJSON(args[1], simplifyVector = FALSE)
dir <- dirname(args[1])
out <- lapply(models, function(m) {
  fit <- qpadm(file.path(dir, m$data), left = unlist(m$left), right = unlist(m$right), target = m$target,
               verbose = FALSE)
  w <- fit$weights
  list(target = m$target, weights = as.list(setNames(w$weight, w$left)), se = as.list(setNames(w$se, w$left)),
       p = fit$popdrop$p[1])
})
write_json(out, args[2], auto_unbox = TRUE, digits = NA, pretty = TRUE)
