#' seirMFG: Mean-Field Game Equilibrium for SEIR Epidemics on Networks
#'
#' Implements the forward-backward sweep algorithm for computing Nash equilibrium
#' contact policies in SEIR epidemic mean-field games on heterogeneous contact
#' networks, as described in Wang (2026).
#'
#' @section Main functions:
#' \describe{
#'   \item{\code{\link{make_poisson_network}}}{Build a truncated Poisson degree
#'     distribution and compute the transmission rate for a target \eqn{R_0}.}
#'   \item{\code{\link{seir_mfg_het}}}{SEIR-MFG on a heterogeneous network.}
#'   \item{\code{\link{sir_mfg_het}}}{SIR-MFG on a heterogeneous network
#'     (\eqn{\sigma \to \infty} limit).}
#'   \item{\code{\link{seir_mfg_hom}}}{SEIR-MFG on a homogeneous network.}
#'   \item{\code{\link{sir_mfg_hom}}}{SIR-MFG on a homogeneous network.}
#'   \item{\code{\link{compute_Rt}}}{Time-varying effective reproduction number.}
#' }
#'
#' @references
#' Wang, W. (2026). Learning contact policies for SEIR epidemics on networks:
#' A mean-field game approach. \doi{10.5281/zenodo.19381052}.
#'
#' @docType package
#' @name seirMFG-package
"_PACKAGE"
