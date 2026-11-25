.onLoad <- function(libname, pkgname){
  if(is.null(getOption("Matrix.warnDeprecatedCoerce"))){
    options(Matrix.warnDeprecatedCoerce = 0)
  }
}
