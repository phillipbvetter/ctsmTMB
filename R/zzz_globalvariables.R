
# Hacks to solve issues with R CMD check
# Prevent 'no visible binding for global variables'

# ggplot2 aes() columns and the .data pronoun (NSE in plot methods)
utils::globalVariables(
  c(
    ".data",
    "e0",
    "e.norm",
    "name",
    "u",
    "x.sd",
    "y",
    "level"
  )
)

# C++ function from Rcpp::sourceCpp()
utils::globalVariables(
  "get_sysfun_cpp_function_ptrs"
)
