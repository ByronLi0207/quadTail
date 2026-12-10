\name{quad_weights}
\alias{quad_weights}
\title{Compute chi-square weights after a null-model projection}
\usage{
quad_weights(kernel = NULL, design = NULL, null_design = NULL, tol = NULL)
}
\arguments{
  \item{kernel}{Finite, real, symmetric numeric matrix with one row and
  column per observation. Its restriction to the residual space must be
  positive semidefinite. Supply exactly one of \code{kernel} and \code{design}.}
  \item{design}{Finite, real numeric matrix \eqn{G}, with one row per observation.
  Its kernel is \eqn{GG^T}. Apply any desired feature scaling before calling.}
  \item{null_design}{Finite, real numeric matrix of fixed-effect covariates,
  with rows in the same observation order. For a model with an intercept,
  the column space must contain the constant direction. \code{NULL} uses
  the identity projection.}
  \item{tol}{Relative numerical tolerance, strictly between zero and one.
  The default is the largest dimension of the supplied kernel or design
  times machine epsilon.}
}
\description{
  Compute the positive eigenvalues of the kernel projected onto the
  orthogonal complement of the null-model column space.
}
\details{
  Let \eqn{P} be the residual projection. For a fixed-design Gaussian
  null model with independent errors of known variance \eqn{\sigma^2},
  use the statistic \eqn{(Py)^T K (Py) / \sigma^2} with one degree of
  freedom per returned weight. Keep the statistic and kernel on the same
  scale. This projection applies to a homoskedastic linear null model.

  If the covariates include a nonzero constant column, the varying columns
  are centered before rescaling. If the intercept is implicit, centering
  is used when it recovers a direction in the column space. A QR
  decomposition handles redundant columns using the default rank tolerance
  of \code{qr()}. For a supplied
  kernel, the function diagonalizes \eqn{PKP} in residual coordinates. For
  a supplied design, it squares the singular values of \eqn{PG}.
  Eigenvalues with absolute value at most \code{tol} times the larger
  of the maximum absolute kernel entry and the largest absolute
  projected eigenvalue are treated as zero. Larger negative eigenvalues
  cause an error. The kernel symmetry check uses \code{tol} relative to
  the maximum absolute kernel entry.
}
\value{
  A numeric vector of positive weights in decreasing order. A degenerate
  projected kernel returns \code{numeric(0)}. The corresponding statistic
  has a point mass at zero.
}
\seealso{\code{\link{quad_tail}}, \code{\link{quad_pvalue}}}
\examples{
G <- cbind(c(0, 1, 0, 2), c(0, 0, 1, 1))
X <- matrix(1, nrow(G), 1)
y <- c(0.2, 0.6, -0.4, 1.1)
w <- quad_weights(design = G, null_design = X)
q <- sum(crossprod(G, qr.resid(qr(X), y))^2) # Known null variance of one.
quad_pvalue(q, w)
}
