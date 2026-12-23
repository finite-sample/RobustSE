test_that("the quick diagnostic orders observations by time", {
    series <- data.frame(mtcars, year = 1981:2012)
    fit <- glm(mpg ~ wt, data = series)
    expected <- sqrt(diag(sandwich::vcovHAC(fit)))
    shuffled <- series[order(series$wt), ]
    model <- glm(mpg ~ wt, data = shuffled)
    expect_false(isTRUE(all.equal(expected, sqrt(diag(sandwich::vcovHAC(model))))))
    result <- GIM(model, full = FALSE, time = shuffled$year)
    expect_equal(result$Coefficients[, "Robust Std. Err."], expected)
    ratio <- max(expected / sqrt(diag(vcov(fit))))
    expect_equal(result[["Rule of Thumb"]], round(ratio, 3))
})

test_that("time needs one distinct value per fitted row and a supported design", {
    fit <- glm(mpg ~ wt, data = mtcars)
    index <- seq_len(nrow(mtcars))
    for (bad in list(1, index[-1], rep(1:2, 16), replace(index, 2, NA))) {
        expect_error(GIM(fit, full = FALSE, time = bad), "per fitted row")
    }
    expect_error(GIM(fit, time = index), "full = FALSE")
    expect_error(GIM(fit, full = FALSE, time = index, cluster = mtcars$cyl),
                 "cluster")
})
