\name{sir_mfg_het}
\alias{sir_mfg_het}
\title{Solve the heterogeneous-network SIR mean-field game}
\description{
Computes the SIR-MFG Nash equilibrium on an uncorrelated heterogeneous network.
This corresponds to the limit \eqn{\sigma \to \infty} of \code{\link{seir_mfg_het}}
(Lemma 5.7 of Wang, 2026). The initial infectious seed absorbs the exposed
compartment: \eqn{I_0^{\mathrm{SIR}} = I_0 + E_0}.
}
\usage{
sir_mfg_het(network, gamma = 1, r_I = 50, n_min = 0.1, eps = 1,
            C_I = 0, S0 = 0.98, I0_sir = 0.02, T_end = 30,
            dt = 0.05, omega = 0.3, tol = 1e-7,
            max_iter = 2000, verbose = TRUE)
}
\arguments{
  \item{network}{A list returned by \code{\link{make_poisson_network}}.}
  \item{gamma}{Numeric. Recovery rate. Default 1.}
  \item{r_I}{Numeric. One-time infection cost. Default 50.}
  \item{n_min}{Numeric. Minimum contact effort. Default 0.1.}
  \item{eps}{Integer. Isolation cost exponent. Default 1.}
  \item{C_I}{Numeric. Health cost in state I. Default 0.}
  \item{S0}{Numeric. Initial susceptible fraction. Default 0.98.}
  \item{I0_sir}{Numeric. Initial infectious fraction (absorbs exposed seed). Default 0.02.}
  \item{T_end}{Numeric. Time horizon. Default 30.}
  \item{dt}{Numeric. Time step. Default 0.05.}
  \item{omega}{Numeric. FBS relaxation parameter. Default 0.3.}
  \item{tol}{Numeric. Convergence tolerance. Default 1e-7.}
  \item{max_iter}{Integer. Maximum FBS iterations. Default 2000.}
  \item{verbose}{Logical. Print convergence info. Default TRUE.}
}
\value{
A list with components \code{S}, \code{I}, \code{R}, \code{nS},
\code{I_agg}, \code{t_grid}, \code{converged}, \code{n_iter}.
}
\references{
Wang, W. (2026). Learning contact policies for SEIR epidemics on networks:
A mean-field game approach. \doi{10.5281/zenodo.19381052}.
}
\examples{
# Simple network setup (fast)
net <- make_poisson_network()

\donttest{
# Full FBS solve (slow)
res <- sir_mfg_het(network = net, verbose = FALSE)
plot(res$t_grid, res$I_agg, type = "l", col = "blue",
     xlab = "Time", ylab = "Aggregate I(t)")
}
}
