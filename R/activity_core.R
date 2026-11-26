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
    total <- total_sq <- matrix(0, nrow(observed), n_groups)
    for(k in index){
      codes <- .with_seed(seeds[k], grp$codes[sample.int(n_cells)])
      Mp <- group_mean(codes)
      A <- .weighted_activity(W, Mp / rowMeans(Mp))
      gt <- gt + (A > observed)
      lt <- lt + (A < observed)
      total <- total + A
      total_sq <- total_sq + A^2
    }
    list(gt, lt, total, total_sq)
  }
  out <- .run_chunks(n_perm, worker, cores)
  result$greater[valid, ] <- Reduce(`+`, lapply(out, `[[`, 1))
  result$less[valid, ] <- Reduce(`+`, lapply(out, `[[`, 2))
  null_mean <- Reduce(`+`, lapply(out, `[[`, 3)) / n_perm
  null_sd <- sqrt(pmax(Reduce(`+`, lapply(out, `[[`, 4)) / n_perm - null_mean^2, 0) * n_perm / max(n_perm - 1, 1))
  result$z <- result$activity
  result$z[valid, ] <- ifelse(null_sd > 0, (observed - null_mean) / null_sd, NA_real_)
  result
}

.perm_pvalue <- function(test, alternative = c("two.sided", "observed.direction")){
  alternative <- match.arg(alternative)
  at_least <- test$n_perm - test$less
  at_most <- test$n_perm - test$greater
  if(alternative == "two.sided"){
    p <- 2 * pmin(at_least + 1, at_most + 1) / (test$n_perm + 1)
    p[!is.na(p) & p > 1] <- 1
  } else {
    center <- if(is.null(test$center)) 1 else test$center
    p <- (ifelse(test$activity > center, at_least, at_most) + 1) / (test$n_perm + 1)
  }
  dimnames(p) <- dimnames(test$activity)
  p
}

.adjust_by_column <- function(p){
  out <- apply(p, 2, stats::p.adjust, method = "BH")
  dim(out) <- dim(p)
  dimnames(out) <- dimnames(p)
  out
}

.score_test <- function(S, labels, n_perm = 1000, cores = 1){
  grp <- .group_codes(labels)
  if(length(grp$codes) != ncol(S)){
    stop("There are ", length(grp$codes), " cell labels for ", ncol(S), " cells.", call. = FALSE)
  }
  n_groups <- length(grp$groups)
  n_cells <- ncol(S)
  St <- t(S)
  group_mean <- function(codes){
    sums <- matrix(0, n_groups, ncol(St))
    present <- rowsum(St, codes, reorder = TRUE)
    sums[as.integer(rownames(present)), ] <- present
    t(sums / grp$size)
  }
  observed <- group_mean(grp$codes)
  dimnames(observed) <- list(rownames(S), grp$groups)

  total <- rowSums(S)
  total_sq <- rowSums(S^2)
  group_sum <- observed * rep(grp$size, each = nrow(S))
  group_sq <- t(rowsum(St^2, grp$codes, reorder = TRUE))
  rest_n <- rep(n_cells - grp$size, each = nrow(S))
  group_n <- rep(grp$size, each = nrow(S))
  rest_mean <- (total - group_sum) / rest_n
  group_var <- (group_sq - group_n * observed^2) / pmax(group_n - 1, 1)
  rest_var <- ((total_sq - group_sq) - rest_n * rest_mean^2) / pmax(rest_n - 1, 1)
  pooled <- sqrt(pmax(((group_n - 1) * group_var + (rest_n - 1) * rest_var) / pmax(group_n + rest_n - 2, 1), 0))
  effect <- (observed - rest_mean) / pooled
  effect[!is.finite(effect)] <- NA_real_
  dimnames(effect) <- dimnames(observed)

  overall_mean <- total / n_cells
  population_var <- pmax(total_sq - n_cells * overall_mean^2, 0) / max(n_cells - 1, 1)
  null_sd <- sqrt(population_var / group_n * (1 - group_n / n_cells))
  z <- (observed - overall_mean) / null_sd
  z[!is.finite(z)] <- NA_real_

  result <- list(activity = observed, effect = effect, z = z, center = matrix(overall_mean, nrow(S), n_groups),
                 greater = NULL, less = NULL, n_perm = n_perm, groups = grp$groups)
  if(n_perm < 1){return(result)}

  seeds <- sample.int(.Machine$integer.max, n_perm)
  worker <- function(index){
    gt <- lt <- matrix(0L, nrow(observed), n_groups)
    for(k in index){
      permuted <- group_mean(.with_seed(seeds[k], grp$codes[sample.int(n_cells)]))
      gt <- gt + (permuted > observed)
      lt <- lt + (permuted < observed)
    }
    list(gt, lt)
  }
  out <- .run_chunks(n_perm, worker, cores)
  result$greater <- Reduce(`+`, lapply(out, `[[`, 1))
  result$less <- Reduce(`+`, lapply(out, `[[`, 2))
  dimnames(result$greater) <- dimnames(result$less) <- dimnames(observed)
  result
}

.run_chunks <- function(n_perm, worker, cores){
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
  out
}
