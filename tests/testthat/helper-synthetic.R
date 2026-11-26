quiet <- function(expr){
  sink_file <- tempfile()
  sink(sink_file)
  on.exit({sink(); unlink(sink_file)})
  suppressWarnings(suppressMessages(force(expr)))
}

write_gmt <- function(sets, file = tempfile(fileext = ".gmt")){
  writeLines(vapply(names(sets), function(n) paste(c(n, "na", sets[[n]]), collapse = "\t"), ""), file)
  file
}

synthetic_data <- function(n_genes = 300, n_per_group = 60, groups = c("alpha", "beta cell_1", "gamma+"),
                           n_null_sets = 10, set_size = 20, fold = 3, seed = 1){
  scMetabCombnR:::.with_seed(seed, {
    n_cells <- n_per_group * length(groups)
    labels <- rep(groups, each = n_per_group)
    mu <- stats::rgamma(n_genes, shape = 0.8, rate = 0.6) + 0.05
    lambda <- matrix(mu, n_genes, n_cells)
    planted <- seq_len(set_size)
    lambda[planted, labels == groups[1]] <- lambda[planted, labels == groups[1]] * fold
    counts <- matrix(stats::rpois(n_genes * n_cells, lambda), n_genes, n_cells,
                     dimnames = list(paste0("GENE", seq_len(n_genes)),
                                     paste0("s", rep(1:3, length.out = n_cells), "_CELL", seq_len(n_cells), "-1")))
    sets <- c(list(PLANTED_SET = rownames(counts)[planted]),
              stats::setNames(lapply(seq_len(n_null_sets), function(i){
                rownames(counts)[sample((set_size + 1):n_genes, set_size)]
              }), paste0("NULL_SET_", seq_len(n_null_sets))),
              list("Name, with comma" = rownames(counts)[sample((set_size + 1):n_genes, set_size)],
                   ONE_GENE = rownames(counts)[n_genes],
                   ABSENT = c("NOT_A_GENE_1", "NOT_A_GENE_2", "NOT_A_GENE_3")))
  })
  list(counts = methods::as(counts, "CsparseMatrix"), labels = labels, groups = groups, sets = sets,
       gmt = write_gmt(sets))
}

synthetic_seurat <- function(data){
  obj <- SeuratObject::CreateSeuratObject(counts = data$counts)
  SeuratObject::Idents(obj) <- data$labels
  obj
}

reference_activity <- function(x, labels, sets, filtered){
  x <- as.matrix(x)
  groups <- unique(labels)
  in_matrix <- lapply(sets, intersect, rownames(x))
  sets_per_gene <- table(unlist(in_matrix))
  group_means <- function(m, lab) sapply(groups, function(k) rowMeans(m[, lab == k, drop = FALSE]))
  activity <- matrix(NA_real_, length(sets), length(groups), dimnames = list(names(sets), groups))
  matrices <- list()
  weights <- list()
  for(s in names(sets)){
    genes <- in_matrix[[s]]
    if(length(genes) < 2){next}
    m <- x[genes, , drop = FALSE]
    m <- m[rowSums(m) > 0, , drop = FALSE]
    if(nrow(m) < 2){next}
    means <- group_means(m, labels)
    if(filtered){
      detected <- apply(means > 0.001, 1, all)
      if(sum(detected) < 2){next}
      m <- m[detected, , drop = FALSE]
      m <- t(apply(m, 1, function(v){v[v <= 0] <- min(v[v > 0]); v}))
      means <- group_means(m, labels)
      ratio <- means / rowMeans(means)
      low <- apply(ratio, 2, stats::quantile, 0.25) / 3
      high <- apply(ratio, 2, stats::quantile, 0.75) * 3
      outlier <- apply(ratio, 1, function(v) any(v < low | v > high))
      if(sum(!outlier) < 2){next}
      m <- m[!outlier, , drop = FALSE]
      means <- group_means(m, labels)
    }
    ratio <- means / rowMeans(means)
    w <- 1 / as.numeric(sets_per_gene[rownames(m)])
    w <- w / sum(w)
    activity[s, ] <- colSums(ratio * w)
    matrices[[s]] <- m
    weights[[s]] <- w
  }
  list(activity = activity, matrices = matrices, weights = weights, groups = groups, group_means = group_means)
}

reference_pvalues <- function(reference, labels, seeds){
  n <- length(labels)
  greater <- less <- reference$activity * 0
  for(seed in seeds){
    permuted <- scMetabCombnR:::.with_seed(seed, labels[sample.int(n)])
    for(s in names(reference$matrices)){
      means <- reference$group_means(reference$matrices[[s]], permuted)
      value <- colSums(means / rowMeans(means) * reference$weights[[s]])
      greater[s, ] <- greater[s, ] + (value > reference$activity[s, ])
      less[s, ] <- less[s, ] + (value < reference$activity[s, ])
    }
  }
  ifelse(reference$activity > 1, greater, less) / length(seeds)
}
