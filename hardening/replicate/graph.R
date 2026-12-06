# The Fig. S4.11 graph of replicate.py in admixtools2 qpgraph, on the file popmix fitted; prints one JSON line.
# Usage: Rscript graph.R PREFIX GRAPHFILE
suppressMessages(library(admixtools))
suppressMessages(library(jsonlite))
args <- commandArgs(trailingOnly = TRUE)
leaves <- c("Mbuti", "Mota", "Ust_Ishim", "Kostenki14", "MA1", "WHG", "EHG", "Natufian", "Iran_N")
f2 <- f2_from_geno(args[1], pops = leaves, verbose = FALSE)
edges <- as.matrix(read.table(args[2], stringsAsFactors = FALSE))
fit <- qpgraph(f2, edges, numstart = 10, verbose = FALSE)
adm <- fit$edges[fit$edges$type == "admix", ]
cat(toJSON(list(score = fit$score, worst_z = max(abs(fit$f3$z)),
                admix = as.list(setNames(adm$weight, paste0(adm$from, ">", adm$to)))),
           auto_unbox = TRUE, digits = NA), "\n")
