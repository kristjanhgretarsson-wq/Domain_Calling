#!/usr/bin/env Rscript
# Runs histoneHMM's own histoneHMM_call_regions.R (path in the environment
# variable HISTONEHMM_SCRIPT, same arguments) with one bug fixed for this run.
# The installed package is not changed.
#
# histoneHMM fits three components: "zero" (empty bins), unmodified, modified.
# If no bin has a count of 0 (deep data, gapless genome, MAPQ 0 reads kept), the
# proportion of the zero component becomes NaN instead of 0 and histoneHMM stops:
#   Error in if (beta < 0 || beta > 1) : missing value where TRUE/FALSE needed
#   Calls: run.univariate.hmm ... EMPosterior -> ... -> dzinba
# Here that NaN is set to 0. Data with empty bins give the same result as before.

script <- Sys.getenv("HISTONEHMM_SCRIPT")
if (!file.exists(script)) stop("HISTONEHMM_SCRIPT is not a file: '", script, "'")

fun <- "threecomponent.to.zinba.mixture"
if (exists(fun, envir = asNamespace("histoneHMM"), inherits = FALSE)) {
  original <- get(fun, envir = asNamespace("histoneHMM"))
  utils::assignInNamespace(fun, function(trunc.mix) {
    if (is.nan(trunc.mix@proportions[1])) {
      cat("No bins with a count of 0: proportion of the zero component set to 0\n")
      trunc.mix@proportions[1] <- 0
    }
    original(trunc.mix)
  }, ns = "histoneHMM")
} else {
  cat("histoneHMM has no function", fun, "- running it without the empty-bin fix\n")
}

source(script)
