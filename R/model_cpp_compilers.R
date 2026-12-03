#######################################################
# COMPILE RCPP DRIFT DIFFUSION ETC FUNCTIONS
#######################################################
compile_rcpp_functions = function(self, private){

  # if(!private$algo.settings$silent) message("Compiling function pointers...")

  # Read lines from inst/include template
  txt <- readLines(system.file("include/template_user_functions.h", package="ctsmTMB"))

  # Insert our created system function strings
  txt[which(txt %in% "// INSERT F_CONST")] <- private$model$rcpp.function.strings$f_const
  txt[which(txt %in% "// INSERT DFDX_CONST")] <- private$model$rcpp.function.strings$dfdx_const
  txt[which(txt %in% "// INSERT G_CONST")] <- private$model$rcpp.function.strings$g_const
  txt[which(txt %in% "// INSERT H_CONST")] <- private$model$rcpp.function.strings$h_const
  txt[which(txt %in% "// INSERT DHDX_CONST")] <- private$model$rcpp.function.strings$dhdx_const
  txt[which(txt %in% "// INSERT HVAR_CONST")] <- private$model$rcpp.function.strings$hvar_const
  txt[which(txt %in% "// INSERT HVAR_ARRAY_CONST")] <- private$model$rcpp.function.strings$hvar_array_const
  txt[which(txt %in% "// INSERT DFDU_CONST")] <- private$model$rcpp.function.strings$dfdu_const

  # We use sourceCpp now instead of RcppXptrUtils - faster, only one compilation
  # We compile using 'code' over 'file' in sourceCpp. This is better because:
  # 1. The caching is automatically handled, so second call is much faster
  # 2. Prevents Rstudio from entering "Source Cpp" tab automatically (annoying for users)
  Rcpp::sourceCpp(code=paste(txt, collapse=" \n "))
  private$model$rcpp_function_ptr <- get_sysfun_cpp_function_ptrs()

  # return
  return(invisible(self))

}

