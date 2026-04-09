test_that("make_poisson_network returns correct structure", {
  net <- make_poisson_network(mu = 8, k_max = 25, R0 = 4, gamma = 1)
  expect_equal(length(net$k_vals), 25)
  expect_equal(net$k_vals[1], 1)
  expect_equal(net$k_vals[25], 25)
  expect_equal(sum(net$PK), 1, tolerance = 1e-10)
  expect_equal(net$beta * net$K_bar2 / net$K_bar / 1, 4, tolerance = 1e-6)
})

test_that("seir_mfg_hom converges and reproduces Table 2 for k=8", {
  res <- seir_mfg_hom(k = 8, sigma = 2, beta_k = 4, verbose = FALSE)
  expect_true(res$converged)
  # Table 2: t_peak = 3.750, R(inf) = 0.9752
  t_peak <- res$t_grid[which.max(res$I)]
  R_inf  <- res$R[length(res$R)]
  expect_equal(t_peak, 3.75, tolerance = 0.1)
  expect_equal(R_inf, 0.9752, tolerance = 0.002)
})

test_that("sir_mfg_hom converges and reproduces Table 2 SIR for k=8", {
  res <- sir_mfg_hom(k = 8, beta_k = 4, verbose = FALSE)
  expect_true(res$converged)
  # Table 2: t_peak = 1.750, R(inf) = 0.9695
  t_peak <- res$t_grid[which.max(res$I)]
  R_inf  <- res$R[length(res$R)]
  expect_equal(t_peak, 1.75, tolerance = 0.1)
  expect_equal(R_inf, 0.9695, tolerance = 0.002)
})

test_that("seir_mfg_het converges and reproduces Table 1 for sigma=2", {
  net <- make_poisson_network()
  res <- seir_mfg_het(network = net, sigma = 2, verbose = FALSE)
  expect_true(res$converged)
  # Table 1: tpeak = 3.750, max_I = 0.2384, R_inf = 0.9167
  t_peak <- res$t_grid[which.max(res$I_agg)]
  max_I  <- max(res$I_agg)
  R_inf  <- 1 - sum(net$PK * res$S[, ncol(res$S)])
  expect_equal(t_peak, 3.75,   tolerance = 0.1)
  expect_equal(max_I,  0.2384, tolerance = 0.002)
  expect_equal(R_inf,  0.9167, tolerance = 0.002)
})

test_that("compute_Rt returns vector of correct length", {
  net <- make_poisson_network()
  res <- seir_mfg_het(network = net, sigma = 2, verbose = FALSE)
  Rt  <- compute_Rt(res, net)
  expect_equal(length(Rt), length(res$t_grid))
  # At t=0, Rt should be close to R0 = 4
  expect_equal(Rt[1], 4, tolerance = 0.05)
})

test_that("nS effort is always in [n_min, 1]", {
  res <- seir_mfg_hom(k = 6, sigma = 2, verbose = FALSE)
  expect_true(all(res$nS >= 0.1 - 1e-10))
  expect_true(all(res$nS <= 1 + 1e-10))
})

test_that("SEIR peak is later than SIR peak on homogeneous network", {
  seir <- seir_mfg_hom(k = 6, sigma = 2, verbose = FALSE)
  sir  <- sir_mfg_hom(k = 6, verbose = FALSE)
  t_seir <- seir$t_grid[which.max(seir$I)]
  t_sir  <- sir$t_grid[which.max(sir$I)]
  expect_gt(t_seir, t_sir)
})
