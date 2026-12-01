.need <- function(pkg, why){
  if(!requireNamespace(pkg, quietly = TRUE)){
    stop("Package '", pkg, "' is needed ", why, " and is not installed.", call. = FALSE)
  }
  invisible(TRUE)
}

.timed <- function(expr, label){
  gc(reset = TRUE, verbose = FALSE)
  start <- proc.time()[["elapsed"]]
  value <- force(expr)
  mem <- gc(verbose = FALSE)
  message(sprintf("--- Resources used %s ---\nPeak memory: %.2f GB\nElapsed time: %.3f hours",
                  label, sum(mem[, ncol(mem)]) / 1024, (proc.time()[["elapsed"]] - start) / 3600))
  value
}

.with_seed <- function(seed, expr){
  env <- globalenv()
  had <- exists(".Random.seed", envir = env, inherits = FALSE)
  old <- if(had) get(".Random.seed", envir = env, inherits = FALSE)
  on.exit({
    if(had){
      assign(".Random.seed", old, envir = env)
    } else if(exists(".Random.seed", envir = env, inherits = FALSE)){
      rm(".Random.seed", envir = env)
    }
  })
  set.seed(seed)
  expr
}

.as_sparse <- function(x){
  if(inherits(x, "dgCMatrix")){return(x)}
  if(is.data.frame(x)){x <- as.matrix(x)}
  if(is.matrix(x)){
    block <- max(1L, floor((2^31 - 1) / max(1L, nrow(x))))
    if(ncol(x) > block){
      starts <- seq(1L, ncol(x), by = block)
      x <- do.call(cbind, lapply(starts, function(s){
        methods::as(x[, s:min(ncol(x), s + block - 1L), drop = FALSE], "CsparseMatrix")
      }))
    } else {
      x <- methods::as(x, "CsparseMatrix")
    }
  }
  methods::as(methods::as(methods::as(x, "dMatrix"), "generalMatrix"), "CsparseMatrix")
}

.warn_if_log <- function(x, caller){
  if(is.data.frame(x)){x <- as.matrix(x)}
  values <- if(is.matrix(x)) x else if(isS4(x) && methods::.hasSlot(x, "x")) x@x else NULL
  if(!is.numeric(values) || length(values) == 0){return(invisible(FALSE))}
  picked <- values[unique(round(seq(1, length(values), length.out = min(length(values), 1e6))))]
  picked <- picked[is.finite(picked)]
  if(length(picked) == 0 || all(picked == round(picked))){return(invisible(FALSE))}
  largest <- max(values, na.rm = TRUE)
  if(!is.finite(largest) || largest >= 20){return(invisible(FALSE))}
  warning(sprintf(paste0("The expression values are not whole numbers and the largest is %.1f, as in log-transformed ",
                         "data. %s expects counts or values on the linear scale (TPM, or counts divided by a size ",
                         "factor); transform them back first, for example with expm1() or 2^x - 1."),
                  largest, caller), call. = FALSE)
  invisible(TRUE)
}

.save_environment <- function(env, file){
  save(list = ls(env), envir = env, file = file)
  invisible(file)
}

.write_table <- function(x, file, row.names = TRUE){
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(x = as.data.frame(x, check.names = FALSE, stringsAsFactors = FALSE), file = file,
                     nThread = 1, row.names = row.names, quote = "auto", dateTimeAs = "write.csv")
  invisible(file)
}

.read_table <- function(file){
  as.data.frame(data.table::fread(file, nThread = 1), check.names = FALSE)
}

.write_xlsx <- function(x, file, row.names = TRUE){
  .need("openxlsx", "to write .xlsx files")
  openxlsx::write.xlsx(as.data.frame(x, check.names = FALSE, stringsAsFactors = FALSE), file, rowNames = row.names)
  invisible(file)
}

.safe_cores <- function(cores){
  cores <- max(1L, as.integer(cores))
  if(.Platform$OS.type == "windows"){cores <- 1L}
  cores
}
