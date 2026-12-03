library(testthat)

test_fit_gbtree <- function() {
    set.seed(123)
    n <- 100
    Fsp3 <- rnorm(n)
    nSmallRings <- rnorm(n)
    nAromRings <- rnorm(n)
    noise <- rnorm(n)
    RT <- Fsp3^2 + sin(nSmallRings) + noise

    df <- data.frame(RT, Fsp3, nSmallRings, nAromRings)
    X <- df[, c("Fsp3", "nSmallRings", "nAromRings")]
    y <- df$RT

    # Perform test. Use fully qualified function names, so we can run this in a
    # separate R process.
    result <- FastRet:::fit_gbtree(X, y, verbose = 0)
    testthat::expect_true(inherits(result, "xgb.Booster"))
}

test_that("fit_gbtree works", {
    test_fit_gbtree()
})

test_that("find_params_best returns the CV results and best parameters", {
    # Regression test: with xgboost >= 3 the best iteration was read from an
    # element that no longer exists, so no RMSE was recorded, `best_params` was
    # empty and the final model was silently trained with default parameters.
    df <- preprocess_data(RP[1:60, ], 1, FALSE, 0, 1, TRUE, TRUE)
    X <- as.matrix(df[, colnames(df) %in% CDFeatures])
    res <- find_params_best(X, df$RT, "tiny", nfolds = 3, nw = 1, nthread = 1, verbose = 0, seed = 42)
    expect_equal(colnames(res$cv_results), c("niter", "nbest", "rmse", "sd"))
    expect_equal(nrow(res$cv_results), nrow(res$param_grid))
    expect_true(all(is.finite(res$cv_results$rmse)))
    expect_true(res$best_params[["eta"]] %in% res$param_grid$eta)
})

test_that("models trained with xgboost < 3 give a clear error", {
    frm <- train_frm(RP[1:40, ], method = "gbtree", nfolds = 2, do_cv = FALSE, verbose = 0, seed = 1)
    frm$model <- structure(list(handle = NULL, raw = raw(1)), class = "xgb.Booster")
    expect_error(predict(frm, RP[1:3, ]), "trained with xgboost < 3")
})
