quiet <- function(expr){
  sink_file <- tempfile()
  sink(sink_file)
  on.exit({sink(); unlink(sink_file)})
  suppressWarnings(suppressMessages(force(expr)))
}

caught_warnings <- function(expr){
  seen <- character()
  sink_file <- tempfile()
  sink(sink_file)
  on.exit({sink(); unlink(sink_file)})
  withCallingHandlers(suppressMessages(force(expr)), warning = function(w){
    seen <<- c(seen, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  seen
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

reference_vision <- function(counts, sets){
  x <- as.matrix(counts)
  library_size <- colSums(x)
  logged <- log2(t(t(x) / library_size) * stats::median(library_size) + 1)
  z <- t((t(logged) - colMeans(logged)) / apply(logged, 2, stats::sd))
  t(vapply(sets, function(genes) colMeans(z[intersect(genes, rownames(z)), , drop = FALSE]), numeric(ncol(z))))
}

reference_ucell <- function(counts, sets, maxRank){
  x <- as.matrix(counts)
  ranks <- apply(x, 2, function(v) pmin(rank(-v, ties.method = "average"), maxRank))
  t(vapply(sets, function(genes){
    n <- length(genes)
    present <- intersect(genes, rownames(x))
    rank_sum <- colSums(ranks[present, , drop = FALSE]) + (n - length(present)) * maxRank
    1 - (rank_sum - n * (n + 1) / 2) / (n * maxRank - n * (n + 1) / 2)
  }, numeric(ncol(x))))
}

reference_gene_scores <- function(x, variance){
  x <- as.matrix(x)
  x <- x[rowSums(x) > 0, , drop = FALSE]
  pca <- stats::prcomp(t(x))
  share <- pca$sdev^2 / sum(pca$sdev^2)
  kept <- which(cumsum(share) > variance)[1]
  rowSums(abs(pca$rotation[, seq_len(kept), drop = FALSE]))
}

reference_activity <- function(x, labels, sets, filtered, min_genes = 2, min_filtered = 2){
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
    if(length(genes) < min_genes){next}
    m <- x[genes, , drop = FALSE]
    m <- m[rowSums(m) > 0, , drop = FALSE]
    if(nrow(m) < min_filtered){next}
    means <- group_means(m, labels)
    if(filtered){
      detected <- apply(means > 0.001, 1, all)
      if(sum(detected) < min_filtered){next}
      m <- m[detected, , drop = FALSE]
      m <- t(apply(m, 1, function(v){v[v <= 0] <- min(v[v > 0]); v}))
      means <- group_means(m, labels)
      ratio <- means / rowMeans(means)
      low <- apply(ratio, 2, stats::quantile, 0.25) / 3
      high <- apply(ratio, 2, stats::quantile, 0.75) * 3
      outlier <- apply(ratio, 1, function(v) any(v < low | v > high))
      if(sum(!outlier) < min_filtered){next}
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

reference_pvalues <- function(reference, labels, seeds, alternative = "two.sided"){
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
  at_least <- length(seeds) - less
  at_most <- length(seeds) - greater
  if(alternative == "two.sided"){
    p <- 2 * pmin(at_least + 1, at_most + 1) / (length(seeds) + 1)
    p[!is.na(p) & p > 1] <- 1
    p
  } else {
    (ifelse(reference$activity > 1, at_least, at_most) + 1) / (length(seeds) + 1)
  }
}

synthetic_scores <- function(n_sets = 30, samples_per_condition = 3, cells_per_sample = 80,
                             cell_types = c("typeA", "typeB"), seed = 1){
  scMetabCombnR:::.with_seed(seed, {
    samples <- paste0("sample", seq_len(2 * samples_per_condition))
    design <- expand.grid(cell = seq_len(cells_per_sample), cell_type = cell_types, sample = samples,
                          stringsAsFactors = FALSE)
    design$condition <- ifelse(design$sample %in% samples[seq_len(samples_per_condition)], "control", "treated")
    design$donor <- paste0("donor", (match(design$sample, samples) - 1) %% samples_per_condition + 1)
    scores <- matrix(stats::rnorm(n_sets * nrow(design)), n_sets, nrow(design),
                     dimnames = list(paste0("SET_", seq_len(n_sets)), paste0("cell", seq_len(nrow(design)))))
    in_a <- design$cell_type == "typeA"
    scores["SET_1", in_a & design$condition == "treated"] <- scores["SET_1", in_a & design$condition == "treated"] + 1.5
    sample_shift <- stats::setNames(c(1.6, -0.4, -0.4, -0.9, 0.5, -0.4, 0.7, -0.6)[seq_along(samples)], samples)
    scores["SET_2", ] <- scores["SET_2", ] + sample_shift[design$sample]
    scores["SET_3", in_a] <- scores["SET_3", in_a] + 1
  })
  list(scores = scores, cells = design)
}

synthetic_design_counts <- function(n_genes = 300, samples_per_condition = 3, cells_per_sample = 60,
                                    cell_types = c("typeA", "typeB"), n_sets = 12, set_size = 20, seed = 11){
  scMetabCombnR:::.with_seed(seed, {
    samples <- paste0("sample", seq_len(2 * samples_per_condition))
    cells <- expand.grid(cell = seq_len(cells_per_sample), cell_type = cell_types, sample = samples,
                         stringsAsFactors = FALSE)
    cells$condition <- ifelse(cells$sample %in% samples[seq_len(samples_per_condition)], "control", "treated")
    cells$donor <- paste0("donor", (match(cells$sample, samples) - 1) %% samples_per_condition + 1)
    mu <- stats::rgamma(n_genes, shape = 0.8, rate = 0.3) + 0.2
    depth <- stats::setNames(stats::runif(length(samples), 0.7, 1.4), samples)
    lambda <- outer(mu, depth[cells$sample])
    genes <- paste0("GENE", seq_len(n_genes))
    sets <- stats::setNames(lapply(seq_len(n_sets), function(i) genes[(i - 1) * set_size + seq_len(set_size)]),
                            paste0("SET_", seq_len(n_sets)))
    planted <- cells$cell_type == "typeA" & cells$condition == "treated"
    lambda[match(sets$SET_1, genes), planted] <- lambda[match(sets$SET_1, genes), planted] * 2.5
    one_sample <- cells$sample == "sample1"
    lambda[match(sets$SET_2, genes), one_sample] <- lambda[match(sets$SET_2, genes), one_sample] * 2.5
    counts <- matrix(stats::rpois(length(lambda), lambda), n_genes, nrow(cells),
                     dimnames = list(genes, paste0("cell", seq_len(nrow(cells)))))
  })
  list(counts = methods::as(counts, "CsparseMatrix"), cells = cells, sets = sets)
}
