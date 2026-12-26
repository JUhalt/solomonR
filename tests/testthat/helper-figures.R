# Helpers for the figures of issue #198.

# The layers of `p` with the observed means of plot_sensitization(), drawn as
# crosses.
cross_layers <- function(p) {
  Filter(function(l) identical(l$aes_params$shape, 4), p$layers)
}

# The caption of plot_sensitization() reduced to what the captions of every
# version say: the center of the adjusted means, the level, the reference
# distribution, and the inference. Issue #198 changed the words around them,
# and the means' own df are given where "contrast-specific df" was. `x` is
# returned as it is when it is no such caption.
sensitization_caption_facts <- function(x) {
  if (!is.character(x) || length(x) != 1L ||
      !grepl("^(Adjusted means: |Means from the fitted model)", x)) {
    return(x)
  }
  x <- gsub("\\s+", " ", gsub("\u2212", "-", x))
  part <- function(pattern) {
    found <- regmatches(x, regexec(pattern, x, perl = TRUE))[[1]]
    if (length(found) < 2L) NA_character_ else found[2]
  }
  inference <- part("Inference: (.*?)\\.( |$)")
  if (is.na(inference)) inference <- part("% intervals: (.*?); (?:t|normal) reference")
  c(center = part("^(.*?)\\. [0-9.]+% (?:confidence )?intervals"),
    level = part("\\. ([0-9.]+)% (?:confidence )?intervals"),
    reference = part("((?:t|normal) reference(?:, [0-9.]+ df)?)"), inference = inference)
}
