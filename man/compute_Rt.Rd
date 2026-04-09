\name{compute_Rt}
\alias{compute_Rt}
\title{Compute the time-varying effective reproduction number Rt}
\description{
Computes \eqn{R_t} for the heterogeneous-network SEIR-MFG equilibrium using
the next-generation spectral radius formula (Theorem 3.6 of Wang, 2026):
\deqn{R_t = \frac{\beta}{\gamma \langle k \rangle}
      \sum_k k^2 P(k) n_k^{S*}(t) S_k(t).}
This scalar formula holds for uncorrelated networks.
}
\usage{
compute_Rt(result, network, gamma = 1)
}
\arguments{
  \item{result}{A list returned by \code{\link{seir_mfg_het}} or
    \code{\link{sir_mfg_het}}, containing matrices \code{S} and \code{nS}.}
  \item{network}{A list returned by \code{\link{make_poisson_network}}.}
  \item{gamma}{Numeric. Recovery rate. Default 1.}
}
\value{
A numeric vector of length \eqn{M+1} giving \eqn{R_t} at each time step.
}
\references{
Wang, W. (2026). Learning contact policies for SEIR epidemics on networks:
A mean-field game approach. \doi{10.5281/zenodo.19381052}.
}
\examples{
# Simple network setup (fast)
net <- make_poisson_network()

\donttest{
# Full solve then compute Rt (slow)
res <- seir_mfg_het(network = net, sigma = 2, verbose = FALSE)
Rt  <- compute_Rt(res, net)
plot(res$t_grid, Rt, type = "l", xlab = "Time", ylab = "Rt")
}
}
