#' Solve the heterogeneous-network SEIR mean-field game
#'
#' Computes the Nash equilibrium contact policy and epidemic trajectory for the
#' SEIR mean-field game on an uncorrelated heterogeneous network using the
#' iterative forward-backward sweep (FBS) algorithm (Section 6.1 of Wang, 2026).
#'
#' At Nash equilibrium, each susceptible agent of degree \eqn{k} chooses effort
#' \deqn{n_k^{S*}(t) = \mathrm{clip}\!\left(
#'   \sqrt{\frac{k^\epsilon}{\beta k \Theta(t) \Delta U_k(t)}},\,
#'   n_{\min}, 1\right),}
#' where \eqn{\Delta U_k = r_I + U_k^E - U_k^S} is the value gap and
#' \eqn{\Theta(t) = \langle k \rangle^{-1} \sum_{k'} k' P(k') I_{k'}(t)}.
#' Exposed agents set \eqn{n_k^{E*} = 1} (Remark 3.5).
#'
#' @param network A list returned by \code{\link{make_poisson_network}},
#'   providing \code{k_vals}, \code{PK}, \code{K_bar}, and \code{beta}.
#' @param sigma Numeric. Incubation rate \eqn{\sigma} (inverse mean latent
#'   period). Default 2.
#' @param gamma Numeric. Recovery rate \eqn{\gamma}. Default 1.
#' @param r_I Numeric. One-time infection cost \eqn{r_I}. Default 50.
#' @param n_min Numeric. Minimum contact effort \eqn{n_{\min} \in (0,1)}.
#'   Default 0.1.
#' @param eps Integer. Isolation cost exponent \eqn{\epsilon \in \{0,1\}};
#'   \eqn{f_k(n) = k^\epsilon(1/n - 1)}. Default 1.
#' @param C_E Numeric. Health cost in state E. Default 0.
#' @param C_I Numeric. Health cost in state I. Default 0.
#' @param S0 Numeric. Initial susceptible fraction. Default 0.98.
#' @param E0 Numeric. Initial exposed fraction. Default 0.01.
#' @param I0 Numeric. Initial infectious fraction. Default 0.01.
#' @param T_end Numeric. Time horizon \eqn{T}. Default 30.
#' @param dt Numeric. Time step \eqn{\Delta t}. Default 0.05.
#' @param omega Numeric. FBS relaxation parameter \eqn{\omega \in (0,1]}.
#'   Default 0.3.
#' @param tol Numeric. Convergence tolerance. Default 1e-7.
#' @param max_iter Integer. Maximum FBS iterations. Default 2000.
#' @param verbose Logical. Print convergence information. Default TRUE.
#'
#' @return A list with components:
#' \describe{
#'   \item{S, E, I, R}{Matrices of shape \eqn{K \times (M+1)} giving the
#'     fraction of each degree class in each compartment over time.}
#'   \item{nS}{Matrix of shape \eqn{K \times (M+1)}: equilibrium susceptible
#'     contact effort \eqn{n_k^{S*}(t)}.}
#'   \item{I_agg}{Numeric vector of length \eqn{M+1}: population-aggregate
#'     infectious fraction \eqn{I_{\rm agg}(t) = \sum_k P(k) I_k(t)}.}
#'   \item{t_grid}{Numeric vector of time points.}
#'   \item{converged}{Logical. Whether FBS converged within \code{max_iter}.}
#'   \item{n_iter}{Integer. Number of FBS iterations used.}
#' }
#'
#' @references
#' Wang, W. (2026). Learning contact policies for SEIR epidemics on networks:
#' A mean-field game approach. \doi{10.5281/zenodo.19381052}.
#'
#' @examples
#' net <- make_poisson_network(mu = 8, k_max = 25, R0 = 4)
#' res <- seir_mfg_het(network = net, sigma = 2, verbose = FALSE)
#' plot(res$t_grid, res$I_agg, type = "l", col = "red",
#'      xlab = "Time", ylab = "Aggregate I(t)")
#'
#' @export
seir_mfg_het <- function(network,
                          sigma    = 2,
                          gamma    = 1,
                          r_I      = 50,
                          n_min    = 0.1,
                          eps      = 1,
                          C_E      = 0,
                          C_I      = 0,
                          S0       = 0.98,
                          E0       = 0.01,
                          I0       = 0.01,
                          T_end    = 30,
                          dt       = 0.05,
                          omega    = 0.3,
                          tol      = 1e-7,
                          max_iter = 2000,
                          verbose  = TRUE) {

  k_vals <- network$k_vals
  PK     <- network$PK
  K_bar  <- network$K_bar
  beta   <- network$beta
  K      <- length(k_vals)
  fk     <- k_vals^eps
  M      <- as.integer(round(T_end / dt))
  t_grid <- seq(0, T_end, length.out = M + 1)

  nS <- matrix(1.0, nrow = K, ncol = M + 1)
  converged <- FALSE
  n_iter    <- max_iter

  for (iter in seq_len(max_iter)) {

    # Forward pass
    S_ <- matrix(0, K, M + 1); E_ <- matrix(0, K, M + 1)
    I_ <- matrix(0, K, M + 1); R_ <- matrix(0, K, M + 1)
    S_[, 1] <- S0; E_[, 1] <- E0; I_[, 1] <- I0

    for (i in seq_len(M)) {
      Theta <- sum(k_vals * PK * I_[, i]) / K_bar
      lam   <- beta * k_vals * nS[, i] * Theta
      S_[, i+1] <- pmax(0, S_[, i] + dt * (-lam * S_[, i]))
      E_[, i+1] <- pmax(0, E_[, i] + dt * (lam * S_[, i] - sigma * E_[, i]))
      I_[, i+1] <- pmax(0, I_[, i] + dt * (sigma * E_[, i] - gamma * I_[, i]))
      R_[, i+1] <- pmax(0, R_[, i] + dt * (gamma * I_[, i]))
    }

    # Backward pass (HJB)
    US <- matrix(0, K, M + 1); UE <- matrix(0, K, M + 1)
    UI <- matrix(0, K, M + 1)

    for (i in M:1) {
      Theta <- sum(k_vals * PK * I_[, i + 1]) / K_bar
      DU    <- r_I + UE[, i + 1] - US[, i + 1]
      UI[, i] <- UI[, i+1] + dt * (gamma * (-UI[, i+1]) + C_I)
      UE[, i] <- UE[, i+1] + dt * (sigma * (UI[, i+1] - UE[, i+1]) + C_E)
      H_S <- numeric(K)
      mask <- (DU > 0) & (Theta > 1e-12)
      if (any(mask)) {
        lam_eff   <- beta * k_vals[mask] * Theta
        z         <- lam_eff * DU[mask] / fk[mask]
        nS_opt    <- pmin(1, pmax(n_min, z^(-0.5)))
        H_S[mask] <- lam_eff * nS_opt * DU[mask] + fk[mask] * (1/nS_opt - 1)
      }
      US[, i] <- US[, i+1] + dt * H_S
    }

    # Policy update
    nS_new <- matrix(1.0, K, M + 1)
    for (i in seq_len(M + 1)) {
      Theta <- sum(k_vals * PK * I_[, i]) / K_bar
      DU    <- r_I + UE[, i] - US[, i]
      mask  <- (DU > 0) & (Theta > 1e-12)
      if (any(mask)) {
        z <- beta * k_vals[mask] * Theta * DU[mask] / fk[mask]
        nS_new[mask, i] <- pmin(1, pmax(n_min, z^(-0.5)))
      }
    }

    nS_up <- (1 - omega) * nS + omega * nS_new
    err   <- max(abs(nS_up - nS))
    nS    <- nS_up

    if (err < tol) {
      converged <- TRUE
      n_iter    <- iter
      if (verbose)
        message(sprintf("seir_mfg_het: sigma=%.1f converged in %d iterations.",
                        sigma, iter))
      break
    }
  }

  if (!converged && verbose)
    warning(sprintf("seir_mfg_het: sigma=%.1f did not converge in %d iterations.",
                    sigma, max_iter))

  I_agg <- as.numeric(PK %*% I_)
  list(S = S_, E = E_, I = I_, R = R_, nS = nS,
       I_agg = I_agg, t_grid = t_grid,
       converged = converged, n_iter = n_iter)
}


#' Solve the heterogeneous-network SIR mean-field game (sigma -> infinity limit)
#'
#' Computes the SIR-MFG Nash equilibrium on an uncorrelated heterogeneous
#' network. This corresponds to the limit \eqn{\sigma \to \infty} of
#' \code{\link{seir_mfg_het}} (Lemma 5.7 of Wang, 2026). The initial infectious
#' seed absorbs the exposed compartment: \eqn{I_0^{\rm SIR} = I_0 + E_0}.
#'
#' @inheritParams seir_mfg_het
#' @param I0_sir Numeric. Initial infectious fraction for SIR. Defaults to
#'   \code{I0 + E0 = 0.02} (absorbs exposed seed).
#'
#' @return A list with components \code{S}, \code{I}, \code{R}, \code{nS},
#'   \code{I_agg}, \code{t_grid}, \code{converged}, \code{n_iter}.
#'
#' @references
#' Wang, W. (2026). \doi{10.5281/zenodo.19381052}.
#'
#' @examples
#' net <- make_poisson_network()
#' res <- sir_mfg_het(network = net, verbose = FALSE)
#' plot(res$t_grid, res$I_agg, type = "l", col = "blue",
#'      xlab = "Time", ylab = "Aggregate I(t)")
#'
#' @export
sir_mfg_het <- function(network,
                         gamma    = 1,
                         r_I      = 50,
                         n_min    = 0.1,
                         eps      = 1,
                         C_I      = 0,
                         S0       = 0.98,
                         I0_sir   = 0.02,
                         T_end    = 30,
                         dt       = 0.05,
                         omega    = 0.3,
                         tol      = 1e-7,
                         max_iter = 2000,
                         verbose  = TRUE) {

  k_vals <- network$k_vals
  PK     <- network$PK
  K_bar  <- network$K_bar
  beta   <- network$beta
  K      <- length(k_vals)
  fk     <- k_vals^eps
  M      <- as.integer(round(T_end / dt))
  t_grid <- seq(0, T_end, length.out = M + 1)

  nS <- matrix(1.0, K, M + 1)
  converged <- FALSE
  n_iter    <- max_iter

  for (iter in seq_len(max_iter)) {

    S_ <- matrix(0, K, M + 1)
    I_ <- matrix(0, K, M + 1)
    R_ <- matrix(0, K, M + 1)
    S_[, 1] <- S0; I_[, 1] <- I0_sir

    for (i in seq_len(M)) {
      Theta <- sum(k_vals * PK * I_[, i]) / K_bar
      lam   <- beta * k_vals * nS[, i] * Theta
      S_[, i+1] <- pmax(0, S_[, i] + dt * (-lam * S_[, i]))
      I_[, i+1] <- pmax(0, I_[, i] + dt * (lam * S_[, i] - gamma * I_[, i]))
      R_[, i+1] <- pmax(0, R_[, i] + dt * (gamma * I_[, i]))
    }

    US <- matrix(0, K, M + 1)
    UI <- matrix(0, K, M + 1)

    for (i in M:1) {
      Theta <- sum(k_vals * PK * I_[, i + 1]) / K_bar
      DU    <- r_I + UI[, i + 1] - US[, i + 1]
      UI[, i] <- UI[, i+1] + dt * (gamma * (-UI[, i+1]) + C_I)
      H_S <- numeric(K)
      mask <- (DU > 0) & (Theta > 1e-12)
      if (any(mask)) {
        lam_eff   <- beta * k_vals[mask] * Theta
        z         <- lam_eff * DU[mask] / fk[mask]
        nS_opt    <- pmin(1, pmax(n_min, z^(-0.5)))
        H_S[mask] <- lam_eff * nS_opt * DU[mask] + fk[mask] * (1/nS_opt - 1)
      }
      US[, i] <- US[, i+1] + dt * H_S
    }

    nS_new <- matrix(1.0, K, M + 1)
    for (i in seq_len(M + 1)) {
      Theta <- sum(k_vals * PK * I_[, i]) / K_bar
      DU    <- r_I + UI[, i] - US[, i]
      mask  <- (DU > 0) & (Theta > 1e-12)
      if (any(mask)) {
        z <- beta * k_vals[mask] * Theta * DU[mask] / fk[mask]
        nS_new[mask, i] <- pmin(1, pmax(n_min, z^(-0.5)))
      }
    }

    nS_up <- (1 - omega) * nS + omega * nS_new
    err   <- max(abs(nS_up - nS))
    nS    <- nS_up

    if (err < tol) {
      converged <- TRUE
      n_iter    <- iter
      if (verbose)
        message(sprintf("sir_mfg_het: converged in %d iterations.", iter))
      break
    }
  }

  if (!converged && verbose)
    warning(sprintf("sir_mfg_het: did not converge in %d iterations.", max_iter))

  I_agg <- as.numeric(PK %*% I_)
  list(S = S_, I = I_, R = R_, nS = nS,
       I_agg = I_agg, t_grid = t_grid,
       converged = converged, n_iter = n_iter)
}
