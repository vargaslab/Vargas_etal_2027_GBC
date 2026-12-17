# Isolated scientific helpers. No production files are read or written here.
explicit_climate_grid <- function() {
  terra::rast(nrows = 360, ncols = 720, xmin = -180, xmax = 180,
              ymin = -90, ymax = 90, crs = "EPSG:4326")
}

assert_climate_grid <- function(r) {
  stopifnot(terra::compareGeom(r[[1]], explicit_climate_grid(), stopOnError = FALSE))
  invisible(TRUE)
}

legacy_inverse <- function(S) {
  S <- (S + t(S)) / 2
  solve(S + diag(max(diag(S)) * 1e-6, nrow(S)))
}

standardized_inverse <- function(S, lambda = 1e-6, zero_variance_reference = NULL) {
  # S = D C D. A dimensionless ridge on the correlation matrix preserves
  # invariance to the physical units of temperature, precipitation and VPD.
  stopifnot(is.finite(lambda), lambda >= 0, all(is.finite(S)))
  S <- (S + t(S)) / 2
  s <- sqrt(diag(S))
  if (any(!is.finite(s)) || any(diag(S) < 0)) stop("Invalid variance")
  if (any(s == 0)) {
    # Explicit validation policy, not an accepted production-domain decision:
    # use the global historical SD only for exactly zero local variances.
    if (is.null(zero_variance_reference) || any(zero_variance_reference <= 0)) {
      stop("Zero variance requires a positive reference variance")
    }
    s[s == 0] <- sqrt(zero_variance_reference[s == 0])
  }
  C <- S / outer(s, s)
  ev <- eigen(C, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) < -1e-7) stop("Covariance is not positive semidefinite")
  C <- C + diag(lambda, nrow(C))
  inv <- solve(C) / outer(s, s)
  (inv + t(inv)) / 2
}

screen_transform <- function(M, inverse) {
  as.matrix(M) %*% t(chol(inverse))
}

distance_squared <- function(reference, focal, inverse) {
  d <- sweep(reference, 2, focal, "-")
  pmax(0, rowSums((d %*% inverse) * d))
}

sigma_equivalent <- function(d2) {
  # Survival probabilities avoid cancellation in extreme chi-square tails.
  log_p <- stats::pchisq(pmax(0, d2), df = 3, lower.tail = FALSE, log.p = TRUE)
  stats::qnorm(log_p - log(2), lower.tail = FALSE, log.p = TRUE)
}

nearest_analog_exact <- function(reference, focal, inverse) {
  # Enumerate all historical candidates. Transform differences rather than
  # separately transformed large coordinates to avoid subtractive cancellation.
  d <- sweep(reference, 2, focal, "-")
  z <- screen_transform(d, inverse)
  d2 <- rowSums(z*z)
  i <- which.min(d2)
  list(index=i,d2=d2[i])
}

focal_covariance <- function(x, i) {
  matrix(c(x$MAT_historical_var[i], x$MAT_PPT_historical_cov[i], x$MAT_VPD_historical_cov[i],
           x$MAT_PPT_historical_cov[i], x$PPT_historical_var[i], x$PPT_VPD_historical_cov[i],
           x$MAT_VPD_historical_cov[i], x$PPT_VPD_historical_cov[i], x$VPD_historical_var[i]), 3, 3)
}
