# Normalization functions 

rsm.normalize.Z <- function(Z, G, W) {
	# compute normalization factors
	adj.G <- t( c(G) * W )
	# normalize
	Z <- .diag.mul.r( Z, 1. / adj.G )

	return (Z)
}

.diag.mul.r <- function(A, d) {
	for (i in seq_len(nrow(A)))
		A[i, ] <- A[i, ] * d
	return (A)
}
