\name{seir_mfg_het}
\alias{seir_mfg_het}
\title{Solve the heterogeneous-network SEIR mean-field game}
\description{
Computes the Nash equilibrium contact policy and epidemic trajectory for the
SEIR mean-field game on an uncorrelated heterogeneous network using the
iterative forward-backward sweep (FBS) algorithm (Section 6.1 of Wang, 2026).
}
\usage{
seir_mfg_het(network, sigma = 2, gamma = 1, r_I = 50, n_min = 0.1,
             eps = 1, C_E = 0, C_I = 0, S0 = 0.98, E0 = 0.01,
             I0 = 0.01, T_end = 30, dt = 0.05, omega = 0.3,
             tol = 1e-7, max_iter = 2000, verbose = TRUE)
}
\arguments{
  \item{network}{A list returned by \code{\link{make_poisson_network}}.}
  \item{sigma}{Numeric. Incubation rate. Default 2.}
  \item{gamma}{Numeric. Recovery rate. Default 1.}
  \item{r_I}{Numeric. One-time infection cost. Default 50.}
  \item{n_min}{Numeric. Minimum contact effort in (0,1). Default 0.1.}
  \item{eps}{Integer. Isolation cost exponent; \eqn{f_k(n)=k^\epsilon(1/n-1)}. Default 1.}
  \item{C_E}{Numeric. Health cost in state E. Default 0.}
  \item{C_I}{Numeric. Health cost in state I. Default 0.}
  \item{S0}{Numeric. Initial susceptible fraction. Default 0.98.}
  \item{E0}{Numeric. Initial exposed fraction. Default 0.01.}
  \item{I0}{Numeric. Initial infectious fraction. Default 0.01.}
  \item{T_end}{Numeric. Time horizon. Default 30.}
  \item{dt}{Numeric. Time step. Default 0.05.}
  \item{omega}{Numeric. FBS relaxation parameter in (0,1]. Default 0.3.}
  \item{tol}{Numeric. Convergence tolerance. Default 1e-7.}
  \item{max_iter}{Integer. Maximum FBS iterations. Default 2000.}
  \item{verbose}{Logical. Print convergence info. Default TRUE.}
}
\value{
A list with components:
\describe{
  \item{S, E, I, R}{Matrices of shape \eqn{K \times (M+1)}: compartment fractions.}
  \item{nS}{Matrix of shape \eqn{K \times (M+1)}: equilibrium effort \eqn{n_k^{S*}(t)}.}
  \item{I_agg}{Numeric vector: aggregate infectious fraction \eqn{\sum_k P(k)I_k(t)}.}
  \item{t_grid}{Numeric vector of time points.}
  \item{converged}{Logical. Whether FBS converged.}
  \item{n_iter}{Integer. FBS iterations used.}
}
}
\references{
Wang, W. (2026). Learning contact policies for SEIR epidemics on networks:
A mean-field game approach. \doi{10.5281/zenodo.19381052}.
}
\examples{
# Simple network setup (fast)
net <- make_poisson_network(mu = 8, k_max = 25, R0 = 4)

\donttest{
# Full FBS solve (slow: ~40 iterations x 25 degree classes)
res <- seir_mfg_het(network = net, sigma = 2, verbose = FALSE)
plot(res$t_grid, res$I_agg, type = "l", col = "red",
     xlab = "Time", ylab = "Aggregate I(t)")
}
}
