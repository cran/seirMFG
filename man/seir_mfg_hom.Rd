\name{seir_mfg_hom}
\alias{seir_mfg_hom}
\title{Solve the homogeneous-network SEIR mean-field game}
\description{
Computes the Nash equilibrium contact policy and epidemic trajectory for the
SEIR mean-field game on a homogeneous network where all nodes have degree
\eqn{k} and the effective per-contact transmission rate \code{beta_k} is fixed.
}
\usage{
seir_mfg_hom(k = 8, sigma = 2, beta_k = 4, gamma = 1, r_I = 50,
             n_min = 0.1, eps = 1, C_E = 0, C_I = 0, S0 = 0.98,
             E0 = 0.01, I0 = 0.01, T_end = 30, dt = 0.05,
             omega = 0.3, tol = 1e-7, max_iter = 2000, verbose = TRUE)
}
\arguments{
  \item{k}{Integer. Node degree. Default 8.}
  \item{sigma}{Numeric. Incubation rate. Default 2.}
  \item{beta_k}{Numeric. Effective transmission rate \eqn{\beta k}. Default 4.}
  \item{gamma}{Numeric. Recovery rate. Default 1.}
  \item{r_I}{Numeric. One-time infection cost. Default 50.}
  \item{n_min}{Numeric. Minimum contact effort. Default 0.1.}
  \item{eps}{Integer. Isolation cost exponent. Default 1.}
  \item{C_E}{Numeric. Health cost in state E. Default 0.}
  \item{C_I}{Numeric. Health cost in state I. Default 0.}
  \item{S0}{Numeric. Initial susceptible fraction. Default 0.98.}
  \item{E0}{Numeric. Initial exposed fraction. Default 0.01.}
  \item{I0}{Numeric. Initial infectious fraction. Default 0.01.}
  \item{T_end}{Numeric. Time horizon. Default 30.}
  \item{dt}{Numeric. Time step. Default 0.05.}
  \item{omega}{Numeric. FBS relaxation parameter. Default 0.3.}
  \item{tol}{Numeric. Convergence tolerance. Default 1e-7.}
  \item{max_iter}{Integer. Maximum FBS iterations. Default 2000.}
  \item{verbose}{Logical. Print convergence info. Default TRUE.}
}
\value{
A list with components:
\describe{
  \item{S, E, I, R}{Numeric vectors of length \eqn{M+1}: compartment fractions.}
  \item{nS}{Numeric vector: equilibrium effort \eqn{n^{S*}(t)}.}
  \item{t_grid}{Numeric vector of time points.}
  \item{converged}{Logical.}
  \item{n_iter}{Integer. Iterations used.}
}
}
\references{
Wang, W. (2026). Learning contact policies for SEIR epidemics on networks:
A mean-field game approach. \doi{10.5281/zenodo.19381052}.
}
\examples{
\donttest{
# Full FBS solve (slow: ~40 iterations)
res <- seir_mfg_hom(k = 8, sigma = 2, beta_k = 4, verbose = FALSE)
plot(res$t_grid, res$I, type = "l", xlab = "Time", ylab = "I(t)")
lines(res$t_grid, res$nS, col = "red", lty = 2)
legend("topright", c("I(t)", "nS*(t)"),
       col = c("black", "red"), lty = 1:2)
}
}
