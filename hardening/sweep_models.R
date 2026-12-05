#!/usr/bin/env Rscript
# Q3: admixtools2's side of the qpAdm and qpGraph sweep (hardening/sweep_models.py).
#
# Usage: Rscript hardening/sweep_models.R CONFIGS.json OUT_DIR WORKER N_WORKERS
#
# For each configuration this worker owns, f2_from_geno on its populations
# (admixtools2's defaults), then:
# - each qpAdm model: weights and SEs, popdrop and rankdrop;
# - each random graph (random_admixturegraph on the leaves given, seeded):
#   its edge list ordered so the path to the first leaf comes first (as
#   tests/golden/admixtools2/generate_all_graphs.R does), qpgraph() score at
#   seed 1, and the best admixture weights, one per admixture node (the
#   incoming edge whose source vertex comes first);
# written to OUT_DIR/<config>.R.json, each model or graph its error if it
# fails.

suppressPackageStartupMessages({
  library(admixtools)
  library(jsonlite)
  library(igraph)
})

# admixtools2 2.0.10 qpgraph() with igraph >= 2 (as in generate_all_graphs.R)
# where admixtools2 imports get.edge.ids
local({
  imports <- parent.env(asNamespace("admixtools"))
  if (exists("get.edge.ids", envir = imports, inherits = FALSE)) {
    shim <- function(graph, vp, ...) igraph::get_edge_ids(graph, as.vector(vp), ...)
    unlockBinding("get.edge.ids", imports)
    assign("get.edge.ids", shim, envir = imports)
    lockBinding("get.edge.ids", imports)
  }
})

base_first <- function(graph, base) {
  el <- as_edgelist(graph)
  root <- names(which(degree(graph, mode = "in") == 0))
  p <- names(shortest_paths(graph, root, base, mode = "out")$vpath[[1]])
  on_path <- match(paste(head(p, -1), p[-1]), paste(el[, 1], el[, 2]))
  el[c(on_path, setdiff(seq_len(nrow(el)), on_path)), , drop = FALSE]
}

args <- commandArgs(trailingOnly = TRUE)
configs <- fromJSON(args[1], simplifyVector = FALSE)
out_dir <- args[2]
worker <- as.integer(args[3])
n_workers <- as.integer(args[4])

for (i in seq_along(configs)) {
  if ((i - 1) %% n_workers != worker) next
  cfg <- configs[[i]]
  dest <- file.path(out_dir, paste0(cfg$name, ".R.json"))
  if (file.exists(dest)) next
  pops <- unlist(cfg$pops)
  maxmiss <- if (is.null(cfg$maxmiss)) 0 else cfg$maxmiss
  f2_blocks <- tryCatch(suppressWarnings(f2_from_geno(cfg$prefix, pops = pops, maxmiss = maxmiss,
                                                      adjust_pseudohaploid = TRUE, verbose = FALSE)),
                        error = function(e) conditionMessage(e))
  if (is.character(f2_blocks)) {  # no SNP passes maxmiss
    write_json(list(error = f2_blocks), dest, auto_unbox = TRUE)
    cat(sprintf("%s: f2 error\n", cfg$name))
    next
  }
  models <- lapply(cfg$models, function(m) tryCatch({
    q <- qpadm(f2_blocks, unlist(m$left), unlist(m$right), m$target, verbose = FALSE)
    list(weights = q$weights[, c("left", "weight", "se")],
         popdrop = q$popdrop[, c("pat", "f4rank", "dof", "chisq", "p", "feasible")],
         rankdrop = q$rankdrop[, c("f4rank", "dof", "chisq", "p")])
  }, error = function(e) list(error = conditionMessage(e))))
  graphs <- lapply(cfg$graphs, function(g) tryCatch({
    set.seed(g$seed)
    graph <- random_admixturegraph(unlist(g$leaves), numadmix = g$nadmix)
    el <- base_first(graph, unlist(g$leaves)[1])
    fit <- qpgraph(f2_blocks, el, seed = 1)
    gr <- graph_from_edgelist(el)
    admixnodes <- which(degree(gr, mode = "in") == 2)
    first_in <- vapply(admixnodes, function(v) {
      rows <- which(el[, 2] == names(V(gr))[v])
      rows[which.min(match(el[rows, 1], names(V(gr))))]
    }, 1L)
    list(edges = el, score = fit$score, weights = I(fit$edges$weight[first_in]))
  }, error = function(e) list(error = conditionMessage(e))))
  write_json(list(models = models, graphs = graphs), dest, digits = I(17), auto_unbox = TRUE)
  cat(sprintf("%s: %d models, %d graphs\n", cfg$name, length(models), length(graphs)))
}
