#' Build a truncated Poisson degree distribution
#'
#' Constructs the degree distribution \eqn{P(k)} for an uncorrelated Markovian
#' network with a truncated Poisson degree distribution, and computes the
#' transmission rate \eqn{\beta} required to achieve a target basic reproduction
#' number \eqn{R_0 = \beta \langle k^2 \rangle / (\gamma \langle k \rangle)}.
#'
#' @param mu Numeric. Mean degree of the Poisson distribution. Default 8.
#' @param k_max Integer. Maximum degree (truncation point). Default 25.
#' @param R0 Numeric. Target basic reproduction number. Default 4.
#' @param gamma Numeric. Recovery rate. Default 1.
#'
#' @return A list with components:
#' \describe{
#'   \item{k_vals}{Integer vector of degree values \eqn{1, \ldots, k\_max}.}
#'   \item{PK}{Numeric vector of probabilities \eqn{P(k)}, summing to 1.}
#'   \item{K_bar}{Mean degree \eqn{\langle k \rangle}.}
#'   \item{K_bar2}{Second moment \eqn{\langle k^2 \rangle}.}
#'   \item{beta}{Transmission rate achieving the target \eqn{R_0}.}
#'   \item{R0}{The target \eqn{R_0} (same as input).}
#' }
#'
#' @examples
#' net <- make_poisson_network(mu = 8, k_max = 25, R0 = 4, gamma = 1)
#' net$beta   # approximately 0.4444
#' net$K_bar  # approximately 8
#'
#' @export
make_poisson_network <- function(mu = 8, k_max = 25, R0 = 4, gamma = 1) {
  k_vals <- seq_len(k_max)
  raw_pk <- dpois(k_vals, mu)
  PK     <- raw_pk / sum(raw_pk)
  K_bar  <- sum(k_vals * PK)
  K_bar2 <- sum(k_vals^2 * PK)
  beta   <- R0 * gamma / (K_bar2 / K_bar)
  list(k_vals = k_vals, PK = PK, K_bar = K_bar,
       K_bar2 = K_bar2, beta = beta, R0 = R0)
}


#' Compute the time-varying effective reproduction number Rt
#'
#' Computes \eqn{R_t} for the heterogeneous-network SEIR-MFG equilibrium using
#' the next-generation spectral radius formula (Theorem 3.6 of Wang, 2026):
#' \deqn{R_t = \frac{\beta}{\gamma \langle k \rangle}
#'       \sum_k k^2 P(k) n_k^{S*}(t) S_k(t).}
#' This scalar formula holds for uncorrelated networks.
#'
#' @param result A list returned by \code{\link{seir_mfg_het}} or
#'   \code{\link{sir_mfg_het}}, containing matrices \code{S} and \code{nS}.
#' @param network A list returned by \code{\link{make_poisson_network}}.
#' @param gamma Numeric. Recovery rate. Default 1.
#'
#' @return A numeric vector of length \eqn{M+1} giving \eqn{R_t} at each time
#'   step.
#'
#' @examples
#' net <- make_poisson_network()
#' res <- seir_mfg_het(network = net, sigma = 2, verbose = FALSE)
#' Rt  <- compute_Rt(res, net)
#' plot(Rt, type = "l", xlab = "Time step", ylab = expression(R[t]))
#'
#' @export
compute_Rt <- function(result, network, gamma = 1) {
  S  <- result$S
  nS <- result$nS
  k2Pk <- network$k_vals^2 * network$PK
  Rt <- apply(S * nS, 2, function(col) {
    network$beta / (gamma * network$K_bar) * sum(k2Pk * col)
  })
  Rt
}
