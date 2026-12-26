# Local addition to causewise (not in the official package).

# How far from the estimate the extended search goes, in RMS of the daily effects
EXTENDED_SEARCH_LIMIT <- 50

# Continue the search for the ends of a conformal interval beyond its grid
#
# ConfIntervals() tests effects within 6 RMS (root mean square of the daily
# effects) of the estimate. If the outermost effect is not rejected, the
# interval would end there only because the search did. In that case the search
# goes on, on that side, until an effect is rejected. Each step is larger than
# the one before, so that the resolution relative to the distance from the
# estimate stays that of the grid at its edge. If an effect EXTENDED_SEARCH_LIMIT
# RMS away is still not rejected, the data don't limit the interval on that
# side, and its end is -Inf or Inf.
#
# @param effects 0 followed by the increasing grid of effects
# @param pvalues Their p-values
# @param centre Middle of the grid: the average effect
# @param rms Root mean square of the daily effects
# @param alpha Significance level
# @param p_at Function that returns the p-value of an effect
# @param sides Sides to search: "lower", "upper" or both
# @return List with the effects and p-values, including the added ones
# @noRd
extend_search <- function(effects, pvalues, centre, rms, alpha, p_at,
                          sides = c("lower", "upper")) {
  n <- length(effects)
  if (n < 3 || !is.finite(rms) || rms <= 0) {
    return(list(effects = effects, pvalues = pvalues))
  }
  growth <- 1 + (effects[3] - effects[2]) / (6 * rms)
  for (side in c(lower = -1, upper = 1)[sides]) {
    p <- pvalues[if (side < 0) 2 else n]
    if (p < alpha) next
    if (p_at(centre + side * EXTENDED_SEARCH_LIMIT * rms) >= alpha) {
      effects <- c(effects, side * Inf)
      pvalues <- c(pvalues, p)
      next
    }
    distance <- 6 * growth
    while (p >= alpha && distance < EXTENDED_SEARCH_LIMIT) {
      p <- p_at(centre + side * distance * rms)
      effects <- c(effects, centre + side * distance * rms)
      pvalues <- c(pvalues, p)
      distance <- distance * growth
    }
  }
  list(effects = effects, pvalues = pvalues)
}
