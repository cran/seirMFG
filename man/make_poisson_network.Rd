\name{make_poisson_network}
\alias{make_poisson_network}
\title{Build a truncated Poisson degree distribution}
\description{
Constructs the degree distribution \eqn{P(k)} for an uncorrelated Markovian
network with a truncated Poisson degree distribution, and computes the
transmission rate \eqn{\beta} required to achieve a target basic reproduction
number \eqn{R_0 = \beta \langle k^2 \rangle / (\gamma \langle k \rangle)}.
}
\usage{
make_poisson_network(mu = 8, k_max = 25, R0 = 4, gamma = 1)
}
\arguments{
  \item{mu}{Numeric. Mean degree of the Poisson distribution. Default 8.}
  \item{k_max}{Integer. Maximum degree (truncation point). Default 25.}
  \item{R0}{Numeric. Target basic reproduction number. Default 4.}
  \item{gamma}{Numeric. Recovery rate. Default 1.}
}
\value{
A list with components:
\describe{
  \item{k_vals}{Integer vector of degree values \eqn{1, \ldots, k\_max}.}
  \item{PK}{Numeric vector of probabilities \eqn{P(k)}, summing to 1.}
  \item{K_bar}{Mean degree \eqn{\langle k \rangle}.}
  \item{K_bar2}{Second moment \eqn{\langle k^2 \rangle}.}
  \item{beta}{Transmission rate achieving the target \eqn{R_0}.}
  \item{R0}{The target \eqn{R_0}.}
}
}
\references{
Wang, W. (2026). Learning contact policies for SEIR epidemics on networks:
A mean-field game approach. \doi{10.5281/zenodo.19381052}.
}
\examples{
net <- make_poisson_network(mu = 8, k_max = 25, R0 = 4, gamma = 1)
net$beta   # approximately 0.4444
net$K_bar  # approximately 8
}
