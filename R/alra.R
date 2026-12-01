#' Randomized SVD used by ALRA
#'
#' Taken from ALRA (Linderman, Zhao and Kluger,
#' <https://github.com/KlugerLab/ALRA>) as distributed with scMetabolism.
#'
#' @param A Numeric matrix.
#' @param K Number of singular values to compute.
#' @param q Number of additional power iterations.
#' @param method `"rsvd"` or `"rsvd-mkl"` (the latter needs the fastRPCA
#'   package).
#' @param mkl.seed Seed for the MKL implementation.
#' @return A list with `u`, `d` and `v`.
#' @keywords internal
randomized.svd <- function(A,K, q, method = 'rsvd', mkl.seed = -1) {
  out <- setNames(vector("list", 3), c("u", "d", "v"))
  if (method == 'rsvd') {
    .need("rsvd", "for the randomized SVD of ALRA")
    out <- rsvd::rsvd(A,K,q=q)
  }else if (method == 'rsvd-mkl') {
    .need("fastRPCA", "for method = 'rsvd-mkl' (https://github.com/KlugerLab/rpca-mkl)")
    fastPCAOut <- getExportedValue("fastRPCA", "fastPCA")(A, k=K, its=q, l=(K+10), seed=mkl.seed)
    out$u <- fastPCAOut$U
    out$v <- fastPCAOut$V
    out$d <- diag(fastPCAOut$S)
  }else{
    stop('Method not recognized')
  }
  return(out)
}

#' Library-size and log normalisation used by ALRA
#'
#' Taken from ALRA (Linderman, Zhao and Kluger).
#'
#' @param A Count matrix with cells in rows and genes in columns.
#' @return The normalised matrix.
#' @keywords internal
normalize_data <- function (A) {
  #  Simple convenience function to library and log normalize a matrix

  totalUMIPerCell <- rowSums(A);
  if (any(totalUMIPerCell == 0)) {
    toRemove <- which(totalUMIPerCell == 0)
    A <- A[-toRemove,]
    totalUMIPerCell <- totalUMIPerCell[-toRemove]
    cat(sprintf("Removed %d cells which did not express any genes\n", length(toRemove)))
  }

  A_norm <- sweep(A, 1, totalUMIPerCell, '/');
  A_norm <- A_norm * 10E3
  A_norm <- log(A_norm +1);
}

#' Choose the rank of the ALRA approximation
#'
#' Taken from ALRA (Linderman, Zhao and Kluger).
#'
#' @param A_norm Normalised expression matrix with cells in rows and genes in
#'   columns.
#' @param K Number of singular values to compute.
#' @param thresh Number of standard deviations above the noise spacings for a
#'   singular value to count as signal.
#' @param noise_start Index from which singular values are treated as noise.
#' @param q Number of additional power iterations.
#' @param use.mkl Use the Intel MKL randomized SVD.
#' @param mkl.seed Seed for the MKL implementation.
#' @return A list with the chosen `k`, `num_of_sds` and the singular values
#'   `d`.
#' @keywords internal
choose_k <- function (A_norm,K=100, thresh=6, noise_start=80,q=2,use.mkl=F, mkl.seed =-1) {
  #  Heuristic for choosing rank k for the low rank approximation based on
  #  statistics of the spacings between consecutive singular values. Finds
  #  the smallest singular value \sigma_i such that $\sigma_i - \sigma_{i-1}
  #  is significantly different than spacings in the tail of the singular values.
  #
  #
  # Args:
  #   A_norm: The log-transformed expression matrix of cells (rows) vs. genes (columns)
  #   K: Number of singular values to compute. Must be less than the
  #   smallest dimension of the matrix.
  #   thresh: Number of standard deviations away from the ``noise'' singular
  #   values which you consider to be signal
  #   noise_start : Index for which all smaller singular values are
  #   considered noise
  #   q : Number of additional power iterations
  #   use.mkl : Use the Intel MKL based implementation of SVD. Needs to be
  #             installed from https://github.com/KlugerLab/rpca-mkl.
  #   mkl.seed : Only relevant if use.mkl=T. Set the seed for the random
  #   generator for the Intel MKL implementation of SVD. Any number <0 will
  #   use the current timestamp. If use.mkl=F, set the seed using
  #   set.seed() function as usual.
  # Returns:
  #   A list with three items
  #       1) Chosen k
  #       2) P values of each possible k
  #       3) Singular values of the matrix A_norm

  if (K > min(dim(A_norm))) {
    stop("For an m by n matrix, K must be smaller than the min(m,n).\n")
  }
  if (noise_start >K-5) {
    stop("There need to be at least 5 singular values considered noise.\n")
  }
  noise_svals <- noise_start:K
  if (!use.mkl) {
    rsvd_out <- randomized.svd(A_norm,K,q=q)
  }else {
    rsvd_out <- randomized.svd(A_norm,K,q=q, method='rsvd-mkl', mkl.seed=mkl.seed)
  }
  diffs <- rsvd_out$d[1:(length(rsvd_out$d)-1)] - rsvd_out$d[2:length(rsvd_out$d)]
  mu <- mean(diffs[noise_svals-1])
  sigma <- sd(diffs[noise_svals-1])
  num_of_sds <- (diffs-mu)/sigma
  k <- max (which(num_of_sds > thresh))
  return (list( k=k,num_of_sds = num_of_sds,d=rsvd_out$d))
}

#' Zero-preserving imputation by adaptively thresholded low-rank approximation
#'
#' ALRA (Linderman, Zhao and Kluger) as distributed with scMetabolism.
#'
#' @param A_norm Numeric matrix.
#' @param k Rank of the approximation; `0` chooses it with [choose_k()].
#' @param q Number of additional power iterations.
#' @param quantile.prob Quantile used to threshold each column.
#' @param use.mkl Use the Intel MKL randomized SVD.
#' @param mkl.seed Seed for the MKL implementation.
#' @return A list with the rank-k approximation, the thresholded
#'   approximation, and the thresholded and rescaled approximation.
#' @keywords internal
alra <- function (A_norm, k = 0, q = 10, quantile.prob = 0.001, use.mkl = F, mkl.seed = -1){
    cat(sprintf("Read matrix with %d genes and %d cells\n", nrow(A_norm), 
        ncol(A_norm)))
    if(class(A_norm)[1] !=  "matrix"){
        stop(sprintf("A_norm is of class %s, but it should be of class matrix. Did you forget to run as.matrix()?", 
            class(A_norm)))
    }
    if(k == 0){
        k_choice <- choose_k(A_norm)
        k <- k_choice$k
        cat(sprintf("Chose k = %d\n", k))
    }
    cat("Getting nonzeros\n")
    originally_nonzero <- A_norm > 0
    cat("Randomized SVD\n")
    if(!use.mkl){
        fastDecomp_noc <- randomized.svd(A_norm, k, q = q)
    }
    else {
        fastDecomp_noc <- randomized.svd(A_norm, k, q = q, method = "rsvd-mkl", 
            mkl.seed = mkl.seed)
    }
    A_norm_rank_k <- fastDecomp_noc$u[, 1:k] %*% diag(fastDecomp_noc$d[1:k]) %*% 
        t(fastDecomp_noc$v[, 1:k])
    cat(sprintf("Find the %f quantile of each gene\n", quantile.prob))
    A_norm_rank_k_mins <- abs(apply(A_norm_rank_k, 2, FUN = function(x) quantile(x, 
        quantile.prob)))
    cat("Sweep\n")
    A_norm_rank_k_cor <- replace(A_norm_rank_k, A_norm_rank_k <=  
        A_norm_rank_k_mins[col(A_norm_rank_k)], 0)
    sd_nonzero <- function(x) sd(x[!x == 0])
    sigma_1 <- apply(A_norm_rank_k_cor, 2, sd_nonzero)
    sigma_2 <- apply(A_norm, 2, sd_nonzero)
    mu_1 <- colSums(A_norm_rank_k_cor)/colSums(!!A_norm_rank_k_cor)
    mu_2 <- colSums(A_norm)/colSums(!!A_norm)
    toscale <- !is.na(sigma_1) & !is.na(sigma_2) & !(sigma_1 == 
        0 & sigma_2 == 0) & !(sigma_1 == 0)
    cat(sprintf("Scaling all except for %d columns\n", sum(!toscale)))
    sigma_1_2 <- sigma_2/sigma_1
    toadd <- -1 * mu_1 * sigma_2/sigma_1 + mu_2
    A_norm_rank_k_temp <- A_norm_rank_k_cor[, toscale]
    A_norm_rank_k_temp <- sweep(A_norm_rank_k_temp, 2, sigma_1_2[toscale], 
        FUN = "*")
    A_norm_rank_k_temp <- sweep(A_norm_rank_k_temp, 2, toadd[toscale], 
        FUN = "+")
    A_norm_rank_k_cor_sc <- A_norm_rank_k_cor
    A_norm_rank_k_cor_sc[, toscale] <- A_norm_rank_k_temp
    A_norm_rank_k_cor_sc[A_norm_rank_k_cor == 0] = 0
    lt0 <- A_norm_rank_k_cor_sc < 0
    A_norm_rank_k_cor_sc[lt0] <- 0
    cat(sprintf("%.2f%% of the values became negative in the scaling process and were set to zero\n", 
        100 * sum(lt0)/(nrow(A_norm) * ncol(A_norm))))
    A_norm_rank_k_cor_sc[originally_nonzero & A_norm_rank_k_cor_sc == 
        0] <- A_norm[originally_nonzero & A_norm_rank_k_cor_sc == 
        0]
    colnames(A_norm_rank_k_cor) <- colnames(A_norm)
    colnames(A_norm_rank_k_cor_sc) <- colnames(A_norm)
    colnames(A_norm_rank_k) <- colnames(A_norm)
    original_nz <- sum(A_norm > 0)/(nrow(A_norm) * ncol(A_norm))
    completed_nz <- sum(A_norm_rank_k_cor_sc > 0)/(nrow(A_norm) * 
        ncol(A_norm))
    cat(sprintf("The matrix went from %.2f%% nonzero to %.2f%% nonzero\n", 
        100 * original_nz, 100 * completed_nz))
    list(A_norm_rank_k = A_norm_rank_k, A_norm_rank_k_cor = A_norm_rank_k_cor, 
        A_norm_rank_k_cor_sc = A_norm_rank_k_cor_sc)
}
