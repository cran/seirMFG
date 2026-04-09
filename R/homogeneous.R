#' Solve the homogeneous-network SEIR mean-field game
#'
#' Computes the Nash equilibrium contact policy and epidemic trajectory for the
#' SEIR mean-field game on a homogeneous network where all nodes have degree
#' \eqn{k} and the effective per-contact transmission rate is \code{beta_k}
#' (i.e., \eqn{\beta k = \texttt{beta\_k}} is held fixed).
#'
#' This corresponds to the secondary illustrations in Section 6.2 of Wang (2026),
#' where fixing \eqn{\beta k = 4} isolates the effect of the isolation cost
#' \eqn{f_k(n) = k^\epsilon(1/n - 1)} across degree classes.
#'
#' @param k Integer. Node degree. Default 8.
#' @param sigma Numeric. Incubation rate. Default 2.
#' @param beta_k Numeric. Effective transmission rate \eqn{\beta k}. Default 4.
#' @param gamma Numeric. Recovery rate. Default 1.
#' @param r_I Numeric. One-time infection cost. Default 50.
#' @param n_min Numeric. Minimum contact effort. Default 0.1.
#' @param eps Integer. Isolation cost exponent. Default 1.
#' @param C_E Numeric. Health cost in E. Default 0.
#' @param C_I Numeric. Health cost in I. Default 0.
#' @param S0 Numeric. Initial susceptible fraction. Default 0.98.
#' @param E0 Numeric. Initial exposed fraction. Default 0.01.
#' @param I0 Numeric. Initial infectious fraction. Default 0.01.
#' @param T_end Numeric. Time horizon. Default 30.
#' @param dt Numeric. Time step. Default 0.05.
#' @param omega Numeric. FBS relaxation parameter. Default 0.3.
#' @param tol Numeric. Convergence tolerance. Default 1e-7.
#' @param max_iter Integer. Maximum FBS iterations. Default 2000.
#' @param verbose Logical. Print convergence info. Default TRUE.
#'
#' @return A list with components:
#' \describe{
#'   \item{S, E, I, R}{Numeric vectors of length \eqn{M+1} for compartment
#'     fractions over time.}
#'   \item{nS}{Numeric vector: equilibrium susceptible effort \eqn{n^{S*}(t)}.}
#'   \item{t_grid}{Numeric vector of time points.}
#'   \item{converged}{Logical.}
#'   \item{n_iter}{Integer. Iterations used.}
#' }
#'
#' @references
#' Wang, W. (2026). \doi{10.5281/zenodo.19381052}.
#'
#' @examples
#' res <- seir_mfg_hom(k = 8, sigma = 2, beta_k = 4, verbose = FALSE)
#' plot(res$t_grid, res$I, type = "l", xlab = "Time", ylab = "I(t)")
#' lines(res$t_grid, res$nS, col = "red", lty = 2)
#' legend("topright", c("I(t)", "n^S*(t)"), col = c("black","red"), lty = 1:2)
#'
#' @export
seir_mfg_hom <- function(k        = 8,
                          sigma    = 2,
                          beta_k   = 4,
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

  fk     <- k^eps
  M      <- as.integer(round(T_end / dt))
  t_grid <- seq(0, T_end, length.out = M + 1)
  nS     <- rep(1.0, M + 1)
  converged <- FALSE
  n_iter    <- max_iter

  for (iter in seq_len(max_iter)) {

    S <- numeric(M+1); E <- numeric(M+1)
    I <- numeric(M+1); R <- numeric(M+1)
    S[1] <- S0; E[1] <- E0; I[1] <- I0

    for (i in seq_len(M)) {
      lam    <- beta_k * nS[i] * I[i]
      S[i+1] <- max(0, S[i] + dt * (-lam * S[i]))
      E[i+1] <- max(0, E[i] + dt * (lam * S[i] - sigma * E[i]))
      I[i+1] <- max(0, I[i] + dt * (sigma * E[i] - gamma * I[i]))
      R[i+1] <- max(0, R[i] + dt * (gamma * I[i]))
    }

    US <- numeric(M+1); UE <- numeric(M+1); UI <- numeric(M+1)

    for (i in M:1) {
      Th <- I[i+1]
      DU <- r_I + UE[i+1] - US[i+1]
      UI[i] <- UI[i+1] + dt * (gamma * (-UI[i+1]) + C_I)
      UE[i] <- UE[i+1] + dt * (sigma * (UI[i+1] - UE[i+1]) + C_E)
      if (DU > 0 && Th > 1e-12) {
        z      <- beta_k * Th * DU / fk
        nS_opt <- min(1, max(n_min, z^(-0.5)))
        lam_   <- beta_k * nS_opt * Th
        H_S    <- lam_ * DU + fk * (1/nS_opt - 1)
      } else {
        H_S <- 0
      }
      US[i] <- US[i+1] + dt * H_S
    }

    nS_new <- rep(1.0, M + 1)
    for (i in seq_len(M + 1)) {
      DU <- r_I + UE[i] - US[i]
      if (DU > 0 && I[i] > 1e-12) {
        z         <- beta_k * I[i] * DU / fk
        nS_new[i] <- min(1, max(n_min, z^(-0.5)))
      }
    }

    nS_up <- (1 - omega) * nS + omega * nS_new
    err   <- max(abs(nS_up - nS))
    nS    <- nS_up

    if (err < tol) {
      converged <- TRUE
      n_iter    <- iter
      if (verbose)
        message(sprintf("seir_mfg_hom: k=%d sigma=%.1f converged in %d iterations.",
                        k, sigma, iter))
      break
    }
  }

  if (!converged && verbose)
    warning(sprintf("seir_mfg_hom: k=%d did not converge in %d iterations.",
                    k, max_iter))

  list(S = S, E = E, I = I, R = R, nS = nS,
       t_grid = t_grid, converged = converged, n_iter = n_iter)
}


#' Solve the homogeneous-network SIR mean-field game
#'
#' Computes the SIR-MFG Nash equilibrium on a homogeneous network. The initial
#' infectious seed absorbs the exposed compartment:
#' \eqn{I_0^{\rm SIR} = I_0 + E_0}.
#'
#' @inheritParams seir_mfg_hom
#' @param I0_sir Numeric. Initial infectious fraction. Defaults to 0.02.
#'
#' @return A list with components \code{S}, \code{I}, \code{R}, \code{nS},
#'   \code{t_grid}, \code{converged}, \code{n_iter}.
#'
#' @references
#' Wang, W. (2026). \doi{10.5281/zenodo.19381052}.
#'
#' @examples
#' res <- sir_mfg_hom(k = 8, beta_k = 4, verbose = FALSE)
#' plot(res$t_grid, res$I, type = "l", col = "blue",
#'      xlab = "Time", ylab = "I(t)")
#'
#' @export
sir_mfg_hom <- function(k        = 8,
                         beta_k   = 4,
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

  fk     <- k^eps
  M      <- as.integer(round(T_end / dt))
  t_grid <- seq(0, T_end, length.out = M + 1)
  nS     <- rep(1.0, M + 1)
  converged <- FALSE
  n_iter    <- max_iter

  for (iter in seq_len(max_iter)) {

    S <- numeric(M+1); I <- numeric(M+1); R <- numeric(M+1)
    S[1] <- S0; I[1] <- I0_sir

    for (i in seq_len(M)) {
      lam    <- beta_k * nS[i] * I[i]
      S[i+1] <- max(0, S[i] + dt * (-lam * S[i]))
      I[i+1] <- max(0, I[i] + dt * (lam * S[i] - gamma * I[i]))
      R[i+1] <- max(0, R[i] + dt * (gamma * I[i]))
    }

    US <- numeric(M+1); UI <- numeric(M+1)

    for (i in M:1) {
      Th <- I[i+1]
      DU <- r_I + UI[i+1] - US[i+1]
      UI[i] <- UI[i+1] + dt * (gamma * (-UI[i+1]) + C_I)
      if (DU > 0 && Th > 1e-12) {
        z      <- beta_k * Th * DU / fk
        nS_opt <- min(1, max(n_min, z^(-0.5)))
        lam_   <- beta_k * nS_opt * Th
        H_S    <- lam_ * DU + fk * (1/nS_opt - 1)
      } else {
        H_S <- 0
      }
      US[i] <- US[i+1] + dt * H_S
    }

    nS_new <- rep(1.0, M + 1)
    for (i in seq_len(M + 1)) {
      DU <- r_I + UI[i] - US[i]
      if (DU > 0 && I[i] > 1e-12) {
        z         <- beta_k * I[i] * DU / fk
        nS_new[i] <- min(1, max(n_min, z^(-0.5)))
      }
    }

    nS_up <- (1 - omega) * nS + omega * nS_new
    err   <- max(abs(nS_up - nS))
    nS    <- nS_up

    if (err < tol) {
      converged <- TRUE
      n_iter    <- iter
      if (verbose)
        message(sprintf("sir_mfg_hom: k=%d converged in %d iterations.", k, iter))
      break
    }
  }

  if (!converged && verbose)
    warning(sprintf("sir_mfg_hom: k=%d did not converge in %d iterations.",
                    k, max_iter))

  list(S = S, I = I, R = R, nS = nS,
       t_grid = t_grid, converged = converged, n_iter = n_iter)
}
