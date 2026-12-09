data <- usmacro_growth[,c("GDPC1", "CPIAUCSL", "FEDFUNDS")]
prior_sigma_f <- specify_prior_sigma(data, type = "factor", quiet = TRUE)
prior_sigma_cl <- specify_prior_sigma(data, type = "cholesky", quiet = TRUE)
mod <- bvar(data, draws = 50L, burnin = 0L, prior_sigma = prior_sigma_f,
            sv_keep = "all", quiet = TRUE)
mod_lightweight <- bvar(data, draws = 50L, burnin = 0L, prior_sigma = prior_sigma_f,
                        sv_keep = "last", quiet = TRUE)
stable_mod <- stable_bvar(mod, quiet = TRUE)
mod_cl <- bvar(data, draws = 50L, burnin = 0L, prior_sigma = prior_sigma_cl,
               sv_keep = "all", quiet = TRUE)

test_that("print.bayesianVARs_bvar", {
  expect_invisible(print(mod))
  expect_false(isTRUE(all.equal(print(mod), print(stable_mod))))
})

test_that("summary.bayesianVARs_bvar", {
  expect_s3_class(summary(mod), "summary.bayesianVARs_bvar")
  expect_no_condition(summary(mod))
  expect_no_condition(summary(mod_cl))
  expect_error(summary(mod, digits = -1))
})

test_that("print.summary.bayesianVARs_bvar",{
  expect_invisible(print(summary(mod)))
  expect_false(isTRUE(all.equal(print(summary(mod)), print(summary(mod_cl)))))
})

coef_mod <- coef(mod)
test_that("coef.bayesianVARs_bvar", {
  expect_s3_class(coef_mod, c("bayesianVARs_coef", "bayesianVARs_draws"))
})

vcov_mod <- vcov(mod)
test_that("vcov.bayesianVARs_bvar", {
  expect_s3_class(vcov_mod, "bayesianVARs_draws")
  expect_no_condition(vcov_mod)
  expect_no_condition(vcov(mod_cl))
  expect_no_condition(vcov(mod_lightweight))
  data2 <- data
  # rownames which cannot be transformed to an object of class "Date"
  rownames(data2) <- paste0("t", 1:nrow(data2))
  expect_error(as.Date(rownames(data2)))
  mod2 <- bvar(data2, draws = 5L, burnin = 0L, sv_keep = "all",
               quiet = TRUE)
  expect_no_error(vcov(mod2))
})

test_that("summary.bayesianVARs_draws", {
  expect_s3_class(summary(vcov_mod), "bayesianVARs_draws_summary")
  expect_s3_class(summary(coef_mod), "bayesianVARs_draws_summary")
})

test_that("fitted.bayesianVARs_bvar", {
  error_term <- c(FALSE, TRUE)
  for(et in error_term){
    for(type in c("factor", "cholesky")){
      themod <- if(type == "facor") mod else mod_cl
      thefit <- fitted(themod, error_term = et)
      expect_s3_class(thefit, "bayesianVARs_fitted")
    }
  }
  expect_warning(fitted(mod_lightweight, error_term = TRUE))
})

test_that("residuals.bayesianVARs_bvar", {
  expect_s3_class(residuals(mod), "bayesianVARs_residuals")
})

test_that("specify_prior_sigma", {
  expect_error(specify_prior_sigma())
  expect_error(specify_prior_sigma(M=1))
  expect_error(specify_prior_sigma(M=.99))
  expect_warning(specify_prior_sigma(data = data, M = ncol(data) + 1L, quiet = TRUE))
  expect_error(specify_prior_sigma(M=3L, type = "tomato"))
})

test_that("specify_prior_sigma (factor)", {
  M <- 10L
  factors <- 3L
  ngcol <- specify_prior_sigma(M = M, type = "factor", factor_factors = factors,
                               factor_priorfacloadtype = "colwiseng",
                               quiet = TRUE)
  expect_true(ngcol$prior_sigma_cpp$factor_columnwise)
  expect_true(ngcol$prior_sigma_cpp$factor_ngprior)
  expect_true(all(ngcol$prior_sigma_cpp$factor_restrinv==1L))
  expect_equal(ngcol$prior_sigma_cpp$factor_factors, factors)
  
  ngrow_upper <- specify_prior_sigma(M = M, type = "factor", factor_factors = factors,
                                     factor_priorfacloadtype = "rowwiseng",
                                     factor_restrict = "upper", quiet = TRUE)
  upper_ind <- upper.tri(ngrow_upper$prior_sigma_cpp$factor_restrinv)
  expect_true(all(ngrow_upper$prior_sigma_cpp$factor_restrinv[upper_ind])==0L)
  expect_true(all(ngrow_upper$prior_sigma_cpp$factor_restrinv[!upper_ind])==1L)
  
  heteroscedastic <- specify_prior_sigma(M = M, type = "factor", factor_factors = factors,
                                         factor_heteroskedastic = TRUE,
                                         quiet = TRUE)
  expect_identical(length(heteroscedastic$prior_sigma_cpp$sv_heteroscedastic), M+factors)
  expect_true(all(heteroscedastic$prior_sigma_cpp$sv_heteroscedastic==TRUE))
  
  homoscedastic <- specify_prior_sigma(M = M, type = "factor", factor_factors = factors,
                                       factor_heteroskedastic = FALSE,
                                       quiet = TRUE)
  expect_identical(length(homoscedastic$prior_sigma_cpp$sv_heteroscedastic), M+factors)
  expect_true(all(homoscedastic$prior_sigma_cpp$sv_heteroscedastic==FALSE))
  
  idisv_fachomo <- specify_prior_sigma(M = M, type = "factor", factor_factors = factors,
                                       factor_heteroskedastic = c(TRUE,FALSE),
                                       quiet = TRUE)
  expect_identical(length(idisv_fachomo$prior_sigma_cpp$sv_heteroscedastic), M+factors)
  expect_true(all(idisv_fachomo$prior_sigma_cpp$sv_heteroscedastic[-c(1:M)]==FALSE))
  expect_true(all(idisv_fachomo$prior_sigma_cpp$sv_heteroscedastic[c(1:M)]==TRUE))
  
  idihomo_facsv <- specify_prior_sigma(M = M, type = "factor", factor_factors = factors,
                                       factor_heteroskedastic = c(FALSE, TRUE),
                                       quiet = TRUE)
  expect_identical(length(idihomo_facsv$prior_sigma_cpp$sv_heteroscedastic), M+factors)
  expect_true(all(idihomo_facsv$prior_sigma_cpp$sv_heteroscedastic[-c(1:M)]==TRUE))
  expect_true(all(idihomo_facsv$prior_sigma_cpp$sv_heteroscedastic[c(1:M)]==FALSE))
  
  heter <- rep_len(c(TRUE,FALSE), M + factors)
  svmix <- specify_prior_sigma(M = M, type = "factor", factor_factors = factors,
                               factor_heteroskedastic = heter,
                               quiet = TRUE)
  expect_equal(svmix$prior_sigma_cpp$sv_heteroscedastic, heter)
})

test_that("specify_prior_sigma (cholesky)", {
  M <- 3L
  a_fix <- 0.2
  sup <- seq(.1,1,.1)
  a_mat <- cbind(sup, dexp(sup))
  b_fix <- 0.4
  c_fix <- 0.8
  crela <- "0.3*a"
  
  # check hetero/homoscedasticity settings
  heter <- specify_prior_sigma(M = M, type = "cholesky", cholesky_heteroscedastic = TRUE,
                               quiet = TRUE)
  expect_equal(heter$prior_sigma_cpp$sv_heteroscedastic, rep(TRUE, M))
  homo <- specify_prior_sigma(M = M, type = "cholesky", cholesky_heteroscedastic = FALSE,
                              quiet = TRUE)
  expect_equal(homo$prior_sigma_cpp$sv_heteroscedastic, rep(FALSE, M))
  expect_identical(dim(homo$prior_sigma_cpp$cholesky_priorhomoscedastic), c(M, 2L))
  
  # DL
  dl <- specify_prior_sigma(M = M, type = "cholesky", cholesky_U_prior = "DL",
                            cholesky_DL_a = a_fix,
                            quiet = TRUE)
  expect_equal(dl$prior_sigma_cpp$cholesky_a, a_fix)
  expect_false(dl$prior_sigma_cpp$cholesky_a_hyper)
  
  dl_a <- specify_prior_sigma(M = M, type = "cholesky", cholesky_U_prior = "DL",
                              cholesky_DL_a = a_mat,
                              quiet = TRUE)
  expect_equal(dl_a$prior_sigma_cpp$cholesky_a_vec, a_mat[,1])
  expect_equal(dl_a$prior_sigma_cpp$cholesky_a_weight, a_mat[,2])
  expect_true(dl_a$prior_sigma_cpp$cholesky_a_hyper)
  
  # R2D2
  r2d2 <- specify_prior_sigma(M = M, type = "cholesky", cholesky_U_prior = "R2D2",
                              cholesky_R2D2_a = a_fix, cholesky_R2D2_b = b_fix,
                              quiet = TRUE)
  expect_equal(r2d2$prior_sigma_cpp$cholesky_a, a_fix)
  expect_equal(r2d2$prior_sigma_cpp$cholesky_b, b_fix)
  expect_equal(r2d2$prior_sigma_cpp$cholesky_c, 0.5*a_fix)
  expect_false(r2d2$prior_sigma_cpp$cholesky_a_hyper)
  expect_true(r2d2$prior_sigma_cpp$cholesky_c_rel_a)
  expect_equal(r2d2$prior_sigma_cpp$cholesky_GT_priorkernel, "exponential")
  expect_equal(r2d2$prior_sigma_cpp$cholesky_GT_vs, 0.5)
  
  r2d2_a <- specify_prior_sigma(M = M, type = "cholesky", cholesky_U_prior = "R2D2",
                                cholesky_R2D2_a = a_mat, cholesky_R2D2_b = b_fix,
                                quiet = TRUE)
  expect_equal(r2d2_a$prior_sigma_cpp$cholesky_b, b_fix)
  expect_equal(r2d2_a$prior_sigma_cpp$cholesky_c, 0.5*r2d2_a$prior_sigma_cpp$cholesky_a)
  expect_equal(r2d2_a$prior_sigma_cpp$cholesky_c_vec, 0.5*r2d2_a$prior_sigma_cpp$cholesky_a_vec)
  expect_true(r2d2_a$prior_sigma_cpp$cholesky_a_hyper)
  expect_true(r2d2_a$prior_sigma_cpp$cholesky_c_rel_a)
  expect_equal(r2d2_a$prior_sigma_cpp$cholesky_GT_priorkernel, "exponential")
  expect_equal(r2d2_a$prior_sigma_cpp$cholesky_GT_vs, 0.5)
  
  # NG
  ng <- specify_prior_sigma(M = M, type = "cholesky", cholesky_U_prior = "NG",
                            cholesky_NG_a = a_fix, cholesky_NG_b = b_fix,
                            cholesky_NG_c = c_fix,
                            quiet = TRUE)
  expect_equal(ng$prior_sigma_cpp$cholesky_a, a_fix)
  expect_equal(ng$prior_sigma_cpp$cholesky_b, b_fix)
  expect_equal(ng$prior_sigma_cpp$cholesky_c, c_fix)
  expect_false(ng$prior_sigma_cpp$cholesky_a_hyper)
  expect_false(ng$prior_sigma_cpp$cholesky_c_rel_a)
  expect_equal(ng$prior_sigma_cpp$cholesky_GT_priorkernel, "normal")
  expect_equal(ng$prior_sigma_cpp$cholesky_GT_vs, 1)
  
  ng_a <- specify_prior_sigma(M = M, type = "cholesky", cholesky_U_prior = "NG",
                              cholesky_NG_a = a_mat, cholesky_NG_b = b_fix,
                              cholesky_NG_c = c_fix,
                              quiet = TRUE)
  expect_equal(ng_a$prior_sigma_cpp$cholesky_a_vec, a_mat[,1])
  expect_equal(ng_a$prior_sigma_cpp$cholesky_a_weight, a_mat[,2])
  expect_equal(ng_a$prior_sigma_cpp$cholesky_b, b_fix)
  expect_equal(ng_a$prior_sigma_cpp$cholesky_c, c_fix)
  expect_true(ng_a$prior_sigma_cpp$cholesky_a_hyper)
  expect_false(ng_a$prior_sigma_cpp$cholesky_c_rel_a)
  expect_equal(ng_a$prior_sigma_cpp$cholesky_GT_priorkernel, "normal")
  expect_equal(ng_a$prior_sigma_cpp$cholesky_GT_vs, 1)
  
  ng_a_c <- specify_prior_sigma(M = M, type = "cholesky", cholesky_U_prior = "NG",
                                cholesky_NG_a = a_mat, cholesky_NG_b = b_fix,
                                cholesky_NG_c = crela,
                                quiet = TRUE)
  q <- as.numeric(strsplit(crela, "\\*")[[1]][1])
  expect_equal(ng_a_c$prior_sigma_cpp$cholesky_a_vec, a_mat[,1])
  expect_equal(ng_a_c$prior_sigma_cpp$cholesky_a_weight, a_mat[,2])
  expect_equal(ng_a_c$prior_sigma_cpp$cholesky_b, b_fix)
  expect_equal(ng_a_c$prior_sigma_cpp$cholesky_c, q*ng_a_c$prior_sigma_cpp$cholesky_a)
  expect_equal(ng_a_c$prior_sigma_cpp$cholesky_c_vec, q*ng_a_c$prior_sigma_cpp$cholesky_a_vec)
  expect_true(ng_a_c$prior_sigma_cpp$cholesky_a_hyper)
  expect_true(ng_a_c$prior_sigma_cpp$cholesky_c_rel_a)
  expect_equal(ng_a_c$prior_sigma_cpp$cholesky_GT_priorkernel, "normal")
  expect_equal(ng_a_c$prior_sigma_cpp$cholesky_GT_vs, 1)
})

test_that("specify_prior_phi (R2D2)", {
  M <-  3L
  lags <- 2L
  sup <- seq(.1,1,.1)
  a_fix <- 0.1
  b_fix <- 0.4
  a_mat <- cbind(sup, dexp(sup))
  
  # R2D2, a fixed, global
  r2d2_afix_global <- specify_prior_phi(M = M, lags = lags, prior = "R2D2",
                                        R2D2_a = a_fix, R2D2_b = b_fix,
                                        global_grouping = "global")
  n_groups_afix_global <- length(r2d2_afix_global[["prior_phi_cpp"]][["groups"]])
  # R2D2, a random, global
  r2d2_ah_global <- specify_prior_phi(M = M, lags = lags, prior = "R2D2",
                                      R2D2_a = a_mat, R2D2_b = b_fix,
                                      global_grouping = "global")
  n_groups_ah_global <- length(r2d2_ah_global[["prior_phi_cpp"]][["groups"]])
  # R2D2, a fixed, semi_global
  r2d2_afix_semiglobal <- specify_prior_phi(M = M, lags = lags, prior = "R2D2",
                                            R2D2_a = a_fix, R2D2_b = b_fix,
                                            global_grouping = "olcl-lagwise")
  n_groups_afix_semi <- length(r2d2_afix_semiglobal[["prior_phi_cpp"]][["groups"]])
  # R2D2, a random, semi-global
  r2d2_ah_semiglobal <- specify_prior_phi(M = M, lags = lags, prior = "R2D2",
                                          R2D2_a = a_mat, R2D2_b = b_fix,
                                          global_grouping = "olcl-lagwise")
  n_groups_ah_semi <- length(r2d2_ah_semiglobal[["prior_phi_cpp"]][["groups"]])
  
  # GT_vs == 1/2
  expect_equal(r2d2_afix_global[["prior_phi_cpp"]][["GT_vs"]], 1/2)
  expect_equal(r2d2_afix_semiglobal[["prior_phi_cpp"]][["GT_vs"]], 1/2)
  expect_equal(r2d2_ah_global[["prior_phi_cpp"]][["GT_vs"]], 1/2)
  expect_equal(r2d2_ah_semiglobal[["prior_phi_cpp"]][["GT_vs"]], 1/2)
  # GT_priorkernel == "exponential"
  expect_identical(r2d2_afix_global[["prior_phi_cpp"]][["GT_priorkernel"]], "exponential")
  expect_identical(r2d2_afix_semiglobal[["prior_phi_cpp"]][["GT_priorkernel"]], "exponential")
  expect_identical(r2d2_ah_global[["prior_phi_cpp"]][["GT_priorkernel"]], "exponential")
  expect_identical(r2d2_ah_semiglobal[["prior_phi_cpp"]][["GT_priorkernel"]], "exponential")
  # a = a_fix
  expect_equal(r2d2_afix_global[["prior_phi_cpp"]][["a"]], a_fix)
  expect_equal(r2d2_afix_semiglobal[["prior_phi_cpp"]][["a"]], rep(a_fix,n_groups_afix_semi))
  # b = b_fix
  expect_equal(r2d2_afix_global[["prior_phi_cpp"]][["b"]], b_fix)
  expect_equal(r2d2_afix_semiglobal[["prior_phi_cpp"]][["b"]], rep(b_fix,n_groups_afix_semi))
  expect_equal(r2d2_afix_global[["prior_phi_cpp"]][["b"]], b_fix)
  expect_equal(r2d2_afix_semiglobal[["prior_phi_cpp"]][["b"]], rep(b_fix,n_groups_afix_semi))
  # c_rel_a == TRUE
  expect_true(r2d2_afix_global[["prior_phi_cpp"]][["c_rel_a"]])
  expect_true(r2d2_afix_semiglobal[["prior_phi_cpp"]][["c_rel_a"]])
  expect_true(r2d2_ah_global[["prior_phi_cpp"]][["c_rel_a"]])
  expect_true(r2d2_ah_semiglobal[["prior_phi_cpp"]][["c_rel_a"]])
  # c == 0.5*a
  expect_equal(2*r2d2_afix_global[["prior_phi_cpp"]][["c"]], r2d2_afix_global[["prior_phi_cpp"]][["a"]])
  expect_equal(2*r2d2_afix_semiglobal[["prior_phi_cpp"]][["c"]], r2d2_afix_semiglobal[["prior_phi_cpp"]][["a"]])
  expect_equal(2*r2d2_ah_global[["prior_phi_cpp"]][["c"]], r2d2_ah_global[["prior_phi_cpp"]][["a"]])
  expect_equal(2*r2d2_ah_semiglobal[["prior_phi_cpp"]][["c"]], r2d2_ah_semiglobal[["prior_phi_cpp"]][["a"]])
  # c_vec = 0.5*a_vec (only for "a" random)
  expect_equal(2*r2d2_ah_global[["prior_phi_cpp"]][["c_vec"]], r2d2_ah_global[["prior_phi_cpp"]][["a_vec"]])
  expect_equal(2*r2d2_ah_semiglobal[["prior_phi_cpp"]][["c_vec"]], r2d2_ah_semiglobal[["prior_phi_cpp"]][["a_vec"]])
  # a,b,c for each group
  expect_equal(n_groups_afix_semi, length(unique(as.vector(r2d2_afix_semiglobal[["prior_phi_cpp"]][["i_mat"]]))))
  expect_equal(length(r2d2_afix_global[["prior_phi_cpp"]][["a"]]), n_groups_afix_global)
  expect_equal(length(r2d2_afix_semiglobal[["prior_phi_cpp"]][["a"]]), n_groups_afix_semi)
  expect_equal(length(r2d2_ah_global[["prior_phi_cpp"]][["a"]]), n_groups_ah_global)
  expect_equal(length(r2d2_ah_semiglobal[["prior_phi_cpp"]][["a"]]), n_groups_ah_semi)
  expect_equal(length(r2d2_afix_global[["prior_phi_cpp"]][["b"]]), n_groups_afix_global)
  expect_equal(length(r2d2_afix_semiglobal[["prior_phi_cpp"]][["b"]]), n_groups_afix_semi)
  expect_equal(length(r2d2_ah_global[["prior_phi_cpp"]][["b"]]), n_groups_ah_global)
  expect_equal(length(r2d2_ah_semiglobal[["prior_phi_cpp"]][["b"]]), n_groups_ah_semi)
  expect_equal(length(r2d2_afix_global[["prior_phi_cpp"]][["c"]]), n_groups_afix_global)
  expect_equal(length(r2d2_afix_semiglobal[["prior_phi_cpp"]][["c"]]), n_groups_afix_semi)
  expect_equal(length(r2d2_ah_global[["prior_phi_cpp"]][["c"]]), n_groups_ah_global)
  expect_equal(length(r2d2_ah_semiglobal[["prior_phi_cpp"]][["c"]]), n_groups_ah_semi)
  # GT_hyper
  expect_true(r2d2_ah_global[["prior_phi_cpp"]][["a_hyper"]])
  expect_true(r2d2_ah_semiglobal[["prior_phi_cpp"]][["a_hyper"]])
  expect_false(r2d2_afix_global[["prior_phi_cpp"]][["a_hyper"]])
  expect_false(r2d2_afix_semiglobal[["prior_phi_cpp"]][["a_hyper"]])
})

test_that("specify_prior_phi (NG)", {
  M <-  3L
  lags <- 2L
  sup <- seq(.1,1,.1)
  a_fix <- 0.1
  b_fix <- 0.4
  c_fix <- 0.2
  c_rel_a <- "0.3*a"
  a_mat <- cbind(sup, dexp(sup))
  
  # NG, a fixed, global
  ng_afix_global <- specify_prior_phi(M = M, lags = lags, prior = "NG",
                                      NG_a = a_fix, NG_b = b_fix, NG_c = c_fix,
                                      global_grouping = "global")
  n_groups_afix_global <- length(ng_afix_global[["prior_phi_cpp"]][["groups"]])
  
  # NG, a random, global
  ng_ah_global <- specify_prior_phi(M = M, lags = lags, prior = "NG",
                                    NG_a = a_mat, NG_b = b_fix, NG_c = c_fix,
                                    global_grouping = "global")
  n_groups_ah_global <- length(ng_ah_global[["prior_phi_cpp"]][["groups"]])
  
  # NG, a fixed, semi_global
  ng_afix_semiglobal <- specify_prior_phi(M = M, lags = lags, prior = "NG",
                                          NG_a = a_fix, NG_b = b_fix, NG_c = c_fix,
                                          global_grouping = "olcl-lagwise")
  n_groups_afix_semiglobal <- length(ng_afix_semiglobal[["prior_phi_cpp"]][["groups"]])
  
  # NG, a random, semi-global
  ng_ah_semiglobal <- specify_prior_phi(M = M, lags = lags, prior = "NG",
                                        NG_a = a_mat, NG_b = b_fix, NG_c = c_fix,
                                        global_grouping = "olcl-lagwise")
  n_groups_ah_semiglobal <- length(ng_ah_semiglobal[["prior_phi_cpp"]][["groups"]])
  
  # NG, a fixed, global, c_rel_a
  ng_afix_global_crela <- specify_prior_phi(M = M, lags = lags, prior = "NG",
                                            NG_a = a_fix, NG_b = b_fix, NG_c = c_rel_a,
                                            global_grouping = "global")
  n_groups_afix_global_crela <- length(ng_afix_global_crela[["prior_phi_cpp"]][["groups"]])
  
  # NG, a random, global, c_rel_a
  ng_ah_global_crela <- specify_prior_phi(M = M, lags = lags, prior = "NG",
                                          NG_a = a_mat, NG_b = b_fix, NG_c = c_rel_a,
                                          global_grouping = "global")
  n_groups_ah_global_crela <- length(ng_ah_global_crela[["prior_phi_cpp"]][["groups"]])
  
  # NG, a fixed, semi_global, c_rel_a
  ng_afix_semiglobal_crela <- specify_prior_phi(M = M, lags = lags, prior = "NG",
                                                NG_a = a_fix, NG_b = b_fix, NG_c = c_rel_a,
                                                global_grouping = "olcl-lagwise")
  n_groups_afix_semiglobal_crela <- length(ng_afix_semiglobal_crela[["prior_phi_cpp"]][["groups"]])
  
  # NG, a random, semi-global, c_rel_a
  ng_ah_semiglobal_c_rel_a <- specify_prior_phi(M = M, lags = lags, prior = "NG",
                                                NG_a = a_mat, NG_b = b_fix, NG_c = c_rel_a,
                                                global_grouping = "olcl-lagwise")
  n_groups_ah_semiglobal_c_rel_a <- length(ng_ah_semiglobal_c_rel_a[["prior_phi_cpp"]][["groups"]])
  
  # GT_vs == 1
  expect_equal(ng_afix_global[["prior_phi_cpp"]][["GT_vs"]], 1)
  expect_equal(ng_afix_semiglobal[["prior_phi_cpp"]][["GT_vs"]], 1)
  expect_equal(ng_ah_global[["prior_phi_cpp"]][["GT_vs"]], 1)
  expect_equal(ng_ah_semiglobal[["prior_phi_cpp"]][["GT_vs"]], 1)
  expect_equal(ng_afix_global_crela[["prior_phi_cpp"]][["GT_vs"]], 1)
  expect_equal(ng_afix_semiglobal_crela[["prior_phi_cpp"]][["GT_vs"]], 1)
  expect_equal(ng_ah_global_crela[["prior_phi_cpp"]][["GT_vs"]], 1)
  expect_equal(ng_ah_semiglobal_c_rel_a[["prior_phi_cpp"]][["GT_vs"]], 1)
  # GT_priorkernel == "normal"
  expect_identical(ng_afix_global[["prior_phi_cpp"]][["GT_priorkernel"]], "normal")
  expect_identical(ng_afix_semiglobal[["prior_phi_cpp"]][["GT_priorkernel"]], "normal")
  expect_identical(ng_ah_global[["prior_phi_cpp"]][["GT_priorkernel"]], "normal")
  expect_identical(ng_ah_semiglobal[["prior_phi_cpp"]][["GT_priorkernel"]], "normal")
  expect_identical(ng_afix_global_crela[["prior_phi_cpp"]][["GT_priorkernel"]], "normal")
  expect_identical(ng_afix_semiglobal_crela[["prior_phi_cpp"]][["GT_priorkernel"]], "normal")
  expect_identical(ng_ah_global_crela[["prior_phi_cpp"]][["GT_priorkernel"]], "normal")
  expect_identical(ng_ah_semiglobal_c_rel_a[["prior_phi_cpp"]][["GT_priorkernel"]], "normal")
  # a = a_fix
  expect_equal(ng_afix_global[["prior_phi_cpp"]][["a"]], a_fix)
  expect_equal(ng_afix_semiglobal[["prior_phi_cpp"]][["a"]], rep(a_fix,n_groups_afix_semiglobal))
  expect_equal(ng_afix_global_crela[["prior_phi_cpp"]][["a"]], a_fix)
  expect_equal(ng_afix_semiglobal_crela[["prior_phi_cpp"]][["a"]], rep(a_fix,n_groups_afix_semiglobal_crela))
  # b = b_fix
  expect_equal(ng_afix_global[["prior_phi_cpp"]][["b"]], b_fix)
  expect_equal(ng_afix_semiglobal[["prior_phi_cpp"]][["b"]], rep(b_fix,n_groups_afix_semiglobal))
  expect_equal(ng_afix_global[["prior_phi_cpp"]][["b"]], b_fix)
  expect_equal(ng_afix_semiglobal[["prior_phi_cpp"]][["b"]], rep(b_fix,n_groups_afix_semiglobal))
  expect_equal(ng_afix_global_crela[["prior_phi_cpp"]][["b"]], b_fix)
  expect_equal(ng_afix_semiglobal_crela[["prior_phi_cpp"]][["b"]], rep(b_fix,n_groups_afix_semiglobal_crela))
  expect_equal(ng_afix_global_crela[["prior_phi_cpp"]][["b"]], b_fix)
  expect_equal(ng_afix_semiglobal_crela[["prior_phi_cpp"]][["b"]], rep(b_fix,n_groups_afix_semiglobal_crela))
  # c_rel_a == TRUE
  expect_false(ng_afix_global[["prior_phi_cpp"]][["c_rel_a"]])
  expect_false(ng_afix_semiglobal[["prior_phi_cpp"]][["c_rel_a"]])
  expect_false(ng_ah_global[["prior_phi_cpp"]][["c_rel_a"]])
  expect_false(ng_ah_semiglobal[["prior_phi_cpp"]][["c_rel_a"]])
  expect_true(ng_afix_global_crela[["prior_phi_cpp"]][["c_rel_a"]])
  expect_true(ng_afix_semiglobal_crela[["prior_phi_cpp"]][["c_rel_a"]])
  expect_true(ng_ah_global_crela[["prior_phi_cpp"]][["c_rel_a"]])
  expect_true(ng_ah_semiglobal_c_rel_a[["prior_phi_cpp"]][["c_rel_a"]])
  # c == c_rel_a
  q <- as.numeric(strsplit(c_rel_a, "\\*")[[1]][1])
  expect_equal(ng_afix_global_crela[["prior_phi_cpp"]][["c"]], q*ng_afix_global_crela[["prior_phi_cpp"]][["a"]])
  expect_equal(ng_afix_semiglobal_crela[["prior_phi_cpp"]][["c"]], q*ng_afix_semiglobal_crela[["prior_phi_cpp"]][["a"]])
  expect_equal(ng_ah_global_crela[["prior_phi_cpp"]][["c"]], q*ng_ah_global_crela[["prior_phi_cpp"]][["a"]])
  expect_equal(ng_ah_semiglobal_c_rel_a[["prior_phi_cpp"]][["c"]], q*ng_ah_semiglobal_c_rel_a[["prior_phi_cpp"]][["a"]])
  # c_vec = q*a_vec (only for "a" random)
  expect_equal(ng_ah_global_crela[["prior_phi_cpp"]][["c_vec"]], q*ng_ah_global_crela[["prior_phi_cpp"]][["a_vec"]])
  expect_equal(ng_ah_semiglobal_c_rel_a[["prior_phi_cpp"]][["c_vec"]], q*ng_ah_semiglobal_c_rel_a[["prior_phi_cpp"]][["a_vec"]])
  # a,b,c for each group
  expect_equal(n_groups_afix_global, 1L)
  expect_equal(n_groups_afix_semiglobal, length(ng_afix_semiglobal[["prior_phi_cpp"]][["groups"]]))
  expect_equal(n_groups_afix_semiglobal, length(unique(as.vector(ng_afix_semiglobal[["prior_phi_cpp"]][["i_mat"]]))))
  expect_equal(length(ng_afix_global[["prior_phi_cpp"]][["a"]]), n_groups_afix_global)
  expect_equal(length(ng_afix_semiglobal[["prior_phi_cpp"]][["a"]]), n_groups_afix_semiglobal)
  expect_equal(length(ng_ah_global[["prior_phi_cpp"]][["a"]]), n_groups_ah_global)
  expect_equal(length(ng_ah_semiglobal[["prior_phi_cpp"]][["a"]]), n_groups_ah_semiglobal)
  expect_equal(length(ng_afix_global[["prior_phi_cpp"]][["b"]]), n_groups_afix_global)
  expect_equal(length(ng_afix_semiglobal[["prior_phi_cpp"]][["b"]]), n_groups_afix_semiglobal)
  expect_equal(length(ng_ah_global[["prior_phi_cpp"]][["b"]]), n_groups_ah_global)
  expect_equal(length(ng_ah_semiglobal[["prior_phi_cpp"]][["b"]]), n_groups_ah_semiglobal)
  expect_equal(length(ng_afix_global[["prior_phi_cpp"]][["c"]]), n_groups_afix_global)
  expect_equal(length(ng_afix_semiglobal[["prior_phi_cpp"]][["c"]]), n_groups_afix_semiglobal)
  expect_equal(length(ng_ah_global[["prior_phi_cpp"]][["c"]]), n_groups_ah_global)
  expect_equal(length(ng_ah_semiglobal[["prior_phi_cpp"]][["c"]]), n_groups_ah_semiglobal)
  
  expect_equal(length(ng_afix_global_crela[["prior_phi_cpp"]][["a"]]), n_groups_afix_global_crela)
  expect_equal(length(ng_afix_semiglobal_crela[["prior_phi_cpp"]][["a"]]), n_groups_afix_semiglobal_crela)
  expect_equal(length(ng_ah_global_crela[["prior_phi_cpp"]][["a"]]), n_groups_ah_global_crela)
  expect_equal(length(ng_ah_semiglobal_c_rel_a[["prior_phi_cpp"]][["a"]]), n_groups_ah_semiglobal_c_rel_a)
  expect_equal(length(ng_afix_global_crela[["prior_phi_cpp"]][["b"]]), n_groups_afix_global_crela)
  expect_equal(length(ng_afix_semiglobal_crela[["prior_phi_cpp"]][["b"]]), n_groups_afix_semiglobal_crela)
  expect_equal(length(ng_ah_global_crela[["prior_phi_cpp"]][["b"]]), n_groups_ah_global_crela)
  expect_equal(length(ng_ah_semiglobal_c_rel_a[["prior_phi_cpp"]][["b"]]), n_groups_ah_semiglobal_c_rel_a)
  expect_equal(length(ng_afix_global_crela[["prior_phi_cpp"]][["c"]]), n_groups_afix_global_crela)
  expect_equal(length(ng_afix_semiglobal_crela[["prior_phi_cpp"]][["c"]]), n_groups_afix_semiglobal_crela)
  expect_equal(length(ng_ah_global_crela[["prior_phi_cpp"]][["c"]]), n_groups_ah_global_crela)
  expect_equal(length(ng_ah_semiglobal_c_rel_a[["prior_phi_cpp"]][["c"]]), n_groups_ah_semiglobal_c_rel_a)
  #GT_hyper
  expect_true(ng_ah_global[["prior_phi_cpp"]][["a_hyper"]])
  expect_true(ng_ah_global_crela[["prior_phi_cpp"]][["a_hyper"]])
  expect_true(ng_ah_semiglobal[["prior_phi_cpp"]][["a_hyper"]])
  expect_true(ng_ah_semiglobal_c_rel_a[["prior_phi_cpp"]][["a_hyper"]])
  expect_false(ng_afix_global[["prior_phi_cpp"]][["a_hyper"]])
  expect_false(ng_afix_global_crela[["prior_phi_cpp"]][["a_hyper"]])
  expect_false(ng_afix_semiglobal[["prior_phi_cpp"]][["a_hyper"]])
  expect_false(ng_afix_semiglobal_crela[["prior_phi_cpp"]][["a_hyper"]])
})

test_that("specify_prior_phi (DL)", {
  M <- 3L
  lags <- 2L
  a_fix1 <- 0.2
  a_fix2 <- "1/n"
  a_fix3 <- "1/K"
  sup <- seq(.1,1,.1)
  a_mat <- cbind(sup, dexp(sup))
  
  # a fixed, global
  dl <- specify_prior_phi(M = M, lags = lags, prior = "DL",
                          DL_a = a_fix1,
                          global_grouping = "global")
  dl2 <- specify_prior_phi(M = M, lags = lags, prior = "DL",
                           DL_a = a_fix2,
                           global_grouping = "global")
  dl3 <- specify_prior_phi(M = M, lags = lags, prior = "DL",
                           DL_a = a_fix3,
                           global_grouping = "global")
  # a fixed, semi-global
  dl_semiglobal <- specify_prior_phi(M = M, lags = lags, prior = "DL",
                                     DL_a = a_fix1,
                                     global_grouping = "olcl-lagwise")
  n_groups_dl_semi <- length(dl_semiglobal[["prior_phi_cpp"]][["groups"]])
  
  dl2_semiglobal <- specify_prior_phi(M = M, lags = lags, prior = "DL",
                                      DL_a = a_fix2,
                                      global_grouping = "olcl-lagwise")
  n_groups_dl2_semi <- length(dl2_semiglobal[["prior_phi_cpp"]][["groups"]])
  
  dl3_semiglobal <- specify_prior_phi(M = M, lags = lags, prior = "DL",
                                      DL_a = a_fix3,
                                      global_grouping = "olcl-lagwise")
  n_groups_dl3_semi <- length(dl3_semiglobal[["prior_phi_cpp"]][["groups"]])
  
  # a random, global
  dl_a <- specify_prior_phi(M = M, lags = lags, prior = "DL",
                            DL_a = a_mat,
                            global_grouping = "global")
  n_groups_dl_a <- length(dl_a[["prior_phi_cpp"]][["groups"]])
  
  # a random, semi-global
  dl_a_semi <- specify_prior_phi(M = M, lags = lags, prior = "DL",
                                 DL_a = a_mat,
                                 global_grouping = "olcl-lagwise")
  n_groups_dl_a_semi <- length(dl_a_semi[["prior_phi_cpp"]][["groups"]])
  
  # a == a_fix, and n_groups (implicitly)
  K <- M*lags
  n <- K*M
  expect_equal(dl$prior_phi_cpp$a, a_fix1)
  expect_equal(dl2$prior_phi_cpp$a, 1/n)
  expect_equal(dl3$prior_phi_cpp$a, 1/K)
  expect_equal(dl_semiglobal$prior_phi_cpp$a, rep(a_fix1, n_groups_dl_semi))
  expect_equal(dl2_semiglobal$prior_phi_cpp$a, rep(1/n, n_groups_dl2_semi))
  expect_equal(dl3_semiglobal$prior_phi_cpp$a, rep(1/K, n_groups_dl3_semi))
  # check support points and weights
  expect_equal(dl_a$prior_phi_cpp$a_vec, a_mat[,1])
  expect_equal(dl_a$prior_phi_cpp$a_weight, a_mat[,2])
  expect_equal(dl_a_semi$prior_phi_cpp$a_vec, a_mat[,1])
  expect_equal(dl_a_semi$prior_phi_cpp$a_weight, a_mat[,2])
  # check n_groups for a random
  expect_equal(n_groups_dl_a, length(dl_a$prior_phi_cpp$a))
  expect_equal(n_groups_dl_a_semi, length(dl_a_semi$prior_phi_cpp$a))
  #DL_hyper
  expect_true(dl_a$prior_phi_cpp$a_hyper)
  expect_true(dl_a_semi$prior_phi_cpp$a_hyper)
  expect_false(dl$prior_phi_cpp$a_hyper)
  expect_false(dl2$prior_phi_cpp$a_hyper)
  expect_false(dl3$prior_phi_cpp$a_hyper)
  expect_false(dl2_semiglobal$prior_phi_cpp$a_hyper)
  expect_false(dl3_semiglobal$prior_phi_cpp$a_hyper)
})

pred_mod <- predict(mod)
test_that("predict.bayesianVARs_bvar (plus print, summary)", {
  # test default settings
  expect_s3_class(pred_mod, "bayesianVARs_predict")
  
  # test remaining settings
  # Split data in train and test
  train <- data[1:(nrow(data)-4),]
  test <- data[-c(1:(nrow(data)-4)),]
  
  draws <- 10L
  error_type <- c("factor", "cholesky")
  ahead <- c(1L, 3L)
  each <- c(1L, 3L)
  stable <- c(FALSE, TRUE)
  stable_lim <- c(1, 0.99)
  simulate_predictive <- c(FALSE, TRUE)
  LPL <- c(FALSE, TRUE)
  const <- c(FALSE, TRUE)
  trend <- c(FALSE, TRUE)
  seas <- c(FALSE, TRUE)
  
  for(et in error_type){
    for(intercept in const) {
      for(tre in trend) {
        for(sea in seas) {
          season <- if(!sea) NULL else 3L
          prior_season <- if(!sea) FALSE else 10
          prior_trend <- if(!tre) tre else 10
          prior_intercept <- if(!intercept) intercept else 10
          ps <- specify_prior_sigma(train, type = et, quiet = TRUE)
          mod_train <- bvar(train, draws = draws, burnin = 0L, prior_sigma = ps,
                            quiet = TRUE, prior_intercept = prior_intercept,
                            prior_trend = prior_trend, season = season,
                            prior_season = prior_season)
          nsd <- rep(as.integer(NA), length(stable_lim))
          names(nsd) <- as.character(stable_lim)
          for(sl in seq_along(stable_lim)){
            # somehow we have to get number of stable draws for later
            mod_train_stable <- stable_bvar(mod_train, lim = stable_lim[sl], quiet = TRUE)
            nsd[sl] <- dim(mod_train_stable[["PHI"]])[3]
          }
          
          for(h in ahead){
            for(e in each){
              for(s in stable){
                for(sp in simulate_predictive){
                  for(l in LPL){
                    if(l | sp){
                      stable_lim_use <- if(s) stable_lim else 1
                      for(sl in stable_lim_use){
                        thepred <- predict(mod_train, ahead = h, e, stable = s, stable_lim = sl,
                                           simulate_predictive = sp, LPL = l, Y_obs = test[h,],
                                           LPL_VoI = c(1L,3L), quiet = TRUE)
                        expect_s3_class(thepred, "bayesianVARs_predict")
                        expect_invisible(print(thepred))
                        thepred_summary <- summary(thepred)
                        expect_s3_class(thepred_summary, "summary.bayesianVARs_predict")
                        expect_invisible(print(thepred_summary))
                        n_stable_draws <- if(s) nsd[as.character(sl)] else draws
                        if(l){
                          expect_equal(length(thepred[["LPL"]]), length(h))
                          expect_equal(dim(thepred[["LPL_draws"]]), c(length(h), as.integer(n_stable_draws*e)))
                        }else{
                          expect_equal(length(thepred[["LPL"]]), 0L)
                        }
                        if(sp){
                          expect_equal(dim(thepred[["predictions"]]), c(length(h), ncol(train), as.integer(n_stable_draws*e)))
                        }else{
                          expect_equal(dim(thepred[["predictions"]]), c(0L,0L,0L))
                        }
                      }
                    }
                  }
                }
              }
            }
          }
        }
      }
    }
  }
  # test case where ahead is a vector
  ahead <- 1:3
  thepred <- predict(mod, ahead = ahead, LPL = TRUE, Y_obs = test[ahead,], quiet = TRUE)
  expect_equal(length(thepred[["LPL"]]), length(ahead))
  expect_equal(nrow(thepred[["predictions"]]), length(ahead))
})

test_that("predict_old", {
  # Split data in train and test
  train <- data[1:(nrow(data)-4),]
  test <- data[-c(1:(nrow(data)-4)),]
  
  draws <- 10L
  error_type <- c("factor", "cholesky")
  ahead <- c(1L, 3L)
  stable <- c(FALSE, TRUE)
  LPL <- c(FALSE, TRUE)
  
  for(et in error_type){
    ps <- specify_prior_sigma(train, type = et, quiet = TRUE)
    mod_train <- bvar(train, draws = draws, burnin = 0L, prior_sigma = ps,
                      quiet = TRUE)
    # somehow we have to get number of stable draws for later
    mod_train_stable <- stable_bvar(mod_train, quiet = TRUE)
    nsd <- dim(mod_train_stable[["PHI"]])[3]
    
    for(h in ahead){
      for(s in stable){
        for(l in LPL){
          thepred <- bayesianVARs:::predict_old(mod_train, n.ahead = h, e, stable = s,
                                                simulate_predictive = sp, LPL = l, Y_obs = test[1:h,],
                                                LPL_VoI = c(1L,3L))
          n_stable_draws <- if(s) nsd else draws
          if(l){
            expect_equal(length(thepred[["LPL"]]), h)
            expect_equal(dim(thepred[["LPL_draws"]]), c(as.integer(n_stable_draws), h))
          }else{
            expect_null(thepred[["LPL"]])
          }
          expect_equal(dim(thepred[["predictions"]]), c(as.integer(n_stable_draws), h, ncol(train)))
        }
      }
    }
  }
})
