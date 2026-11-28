#!/usr/bin/env Rscript 

## ------------------------------------------------------------
## elbow / knee detection for score distributions
## ------------------------------------------------------------
find_knee <- function(scores,
                      decreasing   = TRUE,
                      plot         = TRUE,
                      min_n        = 20,
                      smooth_dist  = TRUE,
                      smooth_k     = 5,
                      trim_prop    = 0.05) {
  # scores: numeric vector of per-cell scores (e.g. C15_pos UCell)
  # decreasing = TRUE: assumes "active" = right-hand tail (large scores)
  # min_n: minimum number of non-NA scores required
  # smooth_dist: whether to robustly smooth the distance curve
  # smooth_k: window size for runmed smoothing (odd, will be adjusted)
  # trim_prop: proportion of points to trim from each end (0-0.5)
  
  if (!is.numeric(scores)) {
    scores <- as.numeric(scores)
    warning("scores coerced to numeric.")
  }
  
  # Drop NAs for threshold estimation (but we will keep them in labeling)
  ok <- !is.na(scores)
  scores_clean <- scores[ok]
  
  if (length(scores_clean) < min_n) {
    stop("Not enough non-NA observations for stable knee detection.")
  }
  
  # Order scores
  ord <- order(scores_clean, decreasing = decreasing)
  s_sorted <- scores_clean[ord]
  n <- length(s_sorted)
  x <- seq_len(n)
  
  # Normalize x and y to [0, 1]
  x_norm <- (x - min(x)) / (max(x) - min(x))
  y_norm <- (s_sorted - min(s_sorted)) / (max(s_sorted) - min(s_sorted))
  
  # Line between endpoints
  p1 <- c(x_norm[1], y_norm[1])
  p2 <- c(x_norm[n], y_norm[n])
  v  <- p2 - p1
  
  # Perpendicular unit vector
  v_perp <- c(-v[2], v[1])
  v_perp <- v_perp / sqrt(sum(v_perp^2))
  
  # Distances from each point to the line
  d_raw <- abs((x_norm - p1[1]) * v_perp[1] + (y_norm - p1[2]) * v_perp[2])
  
  # Optionally smooth distances (robust to single extreme points)
  if (smooth_dist && n >= 3) {
    # Ensure odd window, not larger than n
    if (smooth_k >= n) {
      smooth_k <- if (n %% 2 == 1) n else n - 1
    }
    if (smooth_k < 3) {
      d_smooth <- d_raw
    } else {
      if (smooth_k %% 2 == 0) smooth_k <- smooth_k + 1L
      d_smooth <- stats::runmed(d_raw, k = smooth_k)
    }
  } else {
    d_smooth <- d_raw
  }
  
  # Trim edges: avoid picking a knee at the very start/end
  if (!is.numeric(trim_prop) || trim_prop < 0 || trim_prop >= 0.5) {
    stop("trim_prop must be in [0, 0.5).")
  }
  
  lo <- max(1L, floor(trim_prop * n))
  hi <- min(n, ceiling((1 - trim_prop) * n))
  if (lo >= hi) {
    lo <- 1L
    hi <- n
  }
  idx_range <- lo:hi
  
  # Knee index = max distance within trimmed range
  knee_idx_sorted <- idx_range[which.max(d_smooth[idx_range])]
  threshold       <- s_sorted[knee_idx_sorted]
  knee_idx_clean  <- ord[knee_idx_sorted]          # index in scores_clean
  knee_idx_global <- which(ok)[knee_idx_clean]     
  
  # Optional diagnostic plots
  if (plot) {
    op <- par(mfrow = c(1, 3))
    
    # (a) Raw scores (unsorted) with threshold
    plot(scores, pch = 16, cex = 0.5,
         main = "Raw scores with knee threshold",
         xlab = "Index", ylab = "Score")
    abline(h = threshold, col = "red", lwd = 2)
    
    # (b) Sorted scores with knee
    plot(x, s_sorted, type = "l",
         main = "Sorted scores & knee",
         xlab = "Rank (sorted)", ylab = "Score")
    abline(v = knee_idx_sorted, col = "blue", lty = 2, lwd = 2)
    abline(h = threshold,      col = "red",  lty = 2, lwd = 2)
    points(knee_idx_sorted, threshold, pch = 19, col = "red")
    
    # (c) Distance curve (raw vs smoothed)
    plot(x, d_raw, type = "l",
         main = "Distance to line (raw & smoothed)",
         xlab = "Rank (sorted)", ylab = "Distance")
    lines(x, d_smooth, lty = 2)
    abline(v = knee_idx_sorted, col = "blue", lty = 2, lwd = 2)
    
    par(op)
  }
  
  list(
    threshold          = threshold,
    knee_idx_sorted    = knee_idx_sorted,
    knee_idx_original  = knee_idx_global,
    scores_sorted      = s_sorted,
    order_clean        = ord,        # order within non-NA scores
    idx_nonNA          = which(ok),  # mapping back to original
    distances_raw      = d_raw,
    distances_smooth   = d_smooth,
    params             = list(
      decreasing  = decreasing,
      smooth_dist = smooth_dist,
      smooth_k    = smooth_k,
      trim_prop   = trim_prop
    )
  )
}

