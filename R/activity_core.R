.group_codes <- function(labels){
  labels <- as.character(labels)
  if(anyNA(labels)){stop("The cell labels contain missing values.", call. = FALSE)}
  groups <- unique(labels)
  codes <- match(labels, groups)
  list(codes = codes, groups = groups, size = tabulate(codes, length(groups)))
}

.indicator <- function(codes, n_groups){
  Matrix::sparseMatrix(i = seq_along(codes), j = codes, x = 1, dims = c(length(codes), n_groups))
}

.group_sums <- function(X, codes, n_groups){
  as.matrix(X %*% .indicator(codes, n_groups))
}

.group_means <- function(X, labels){
  grp <- .group_codes(labels)
  out <- .group_sums(X, grp$codes, length(grp$groups)) / rep(grp$size, each = nrow(X))
  dimnames(out) <- list(rownames(X), grp$groups)
  out
}

.row_min_positive <- function(X){
  out <- rep(Inf, nrow(X))
  by_value <- order(X@x, decreasing = TRUE)
  out[X@i[by_value] + 1L] <- X@x[by_value]
  out[is.infinite(out)] <- NA_real_
  out
}

.weighted_activity <- function(W, R){
  if(anyNA(R)){
    present <- !is.na(R)
    R[!present] <- 0
    return(as.matrix(W %*% R) / as.matrix(W %*% (present * 1)))
  }
  as.matrix(W %*% R)
}

.genes_per_set <- function(gene_sets, universe){
  lapply(gene_sets, function(genes) intersect(genes, universe))
}

.sets_per_gene <- function(in_matrix){
  all_genes <- unlist(in_matrix, use.names = FALSE)
  genes <- unique(all_genes)
  setNames(tabulate(match(all_genes, genes), length(genes)), genes)
}

.activity_test <- function(X, labels, gene_sets, n_perm = 1000, cores = 1, filtered = TRUE,
                           min_genes = 2, min_genes_filtered = 2, detection = 0.001, outlier_fold = 3){
  if(is.null(names(gene_sets)) || anyDuplicated(names(gene_sets))){
    stop("The gene sets need unique names.", call. = FALSE)
  }
  if(is.null(rownames(X))){stop("The expression matrix needs gene names as row names.", call. = FALSE)}
  grp <- .group_codes(labels)
  if(length(grp$codes) != ncol(X)){
    stop("There are ", length(grp$codes), " cell labels for ", ncol(X), " cells.", call. = FALSE)
  }
  n_groups <- length(grp$groups)
  n_cells <- length(grp$codes)

  in_matrix <- .genes_per_set(gene_sets, rownames(X))
  sets_per_gene <- .sets_per_gene(in_matrix)
  X <- .as_sparse(X[names(sets_per_gene), , drop = FALSE])
  if(anyNA(X@x)){stop("Missing values in the expression matrix are not supported.", call. = FALSE)}

  keep <- Matrix::rowSums(X) > 0
  if(filtered){
    means <- .group_sums(X, grp$codes, n_groups) / rep(grp$size, each = nrow(X))
    keep <- keep & rowSums(means > detection) == n_groups
  }
  X <- X[keep, , drop = FALSE]
  group_size <- rep(grp$size, each = nrow(X))

  P <- NULL
  min_pos <- NULL
  if(filtered){
    if(any(X@x <= 0)){
      X@x[X@x < 0] <- 0
      X <- Matrix::drop0(X)
    }
    P <- X
    P@x <- rep(1, length(P@x))
    min_pos <- .row_min_positive(X)
  }

  group_mean <- function(codes){
    Z <- .indicator(codes, n_groups)
    sums <- as.matrix(X %*% Z)
    if(!is.null(P)){sums <- sums + min_pos * (group_size - as.matrix(P %*% Z))}
    sums / group_size
  }

  M <- group_mean(grp$codes)
  R <- M / rowMeans(M)
  dimnames(R) <- list(rownames(X), grp$groups)

  pick <- function(genes){
    if(length(genes) < min_genes){return(character())}
    genes <- genes[genes %in% rownames(R)]
    if(length(genes) < min_genes_filtered){return(character())}
    if(filtered){
      ratios <- R[genes, , drop = FALSE]
      quartiles <- apply(ratios, 2, stats::quantile, probs = c(0.25, 0.75), na.rm = TRUE)
      low <- rep(quartiles[1, ] / outlier_fold, each = nrow(ratios))
      high <- rep(quartiles[2, ] * outlier_fold, each = nrow(ratios))
      genes <- genes[rowSums(ratios < low | ratios > high) == 0]
      if(length(genes) < min_genes_filtered){return(character())}
    }
    genes
  }
  used <- lapply(in_matrix, pick)
  valid <- lengths(used) > 0

  activity <- matrix(NA_real_, length(gene_sets), n_groups, dimnames = list(names(gene_sets), grp$groups))
  greater <- less <- matrix(NA_integer_, length(gene_sets), n_groups, dimnames = dimnames(activity))
  result <- list(activity = activity, greater = greater, less = less, n_perm = n_perm,
                 genes_used = used, groups = grp$groups)
  if(!any(valid)){return(result)}

  weights <- lapply(used[valid], function(genes){
    w <- 1 / sets_per_gene[genes]
    w <- w / sum(w, na.rm = TRUE)
    w[is.na(w)] <- 0
    w
  })
  W <- Matrix::sparseMatrix(i = rep(seq_along(weights), lengths(weights)),
                            j = match(unlist(used[valid], use.names = FALSE), rownames(R)),
                            x = unlist(weights, use.names = FALSE),
                            dims = c(length(weights), nrow(R)))
  observed <- .weighted_activity(W, R)
  result$activity[valid, ] <- observed
  if(n_perm < 1){return(result)}

  seeds <- sample.int(.Machine$integer.max, n_perm)
  worker <- function(index){
    gt <- lt <- matrix(0L, nrow(observed), n_groups)
    for(k in index){
      codes <- .with_seed(seeds[k], grp$codes[sample.int(n_cells)])
      Mp <- group_mean(codes)
      A <- .weighted_activity(W, Mp / rowMeans(Mp))
      gt <- gt + (A > observed)
      lt <- lt + (A < observed)
    }
    list(gt, lt)
  }
  cores <- .safe_cores(cores)
  chunks <- parallel::splitIndices(n_perm, min(n_perm, cores * 4L))
  out <- if(cores > 1L){
    parallel::mclapply(chunks, worker, mc.cores = cores)
  } else {
    lapply(chunks, worker)
  }
  failed <- !vapply(out, is.list, logical(1))
  if(any(failed)){
    stop("The permutations failed in ", sum(failed), " of ", length(out), " parallel jobs: ",
         paste(utils::head(unique(unlist(lapply(out[failed], as.character))), 1), collapse = ""),
         call. = FALSE)
  }
  result$greater[valid, ] <- Reduce(`+`, lapply(out, `[[`, 1))
  result$less[valid, ] <- Reduce(`+`, lapply(out, `[[`, 2))
  result
}

.perm_pvalue <- function(test){
  counts <- ifelse(test$activity > 1, test$greater, test$less)
  p <- counts / test$n_perm
  p[!is.na(test$activity) & test$activity == 1] <- 1
  dimnames(p) <- dimnames(test$activity)
  p
}
