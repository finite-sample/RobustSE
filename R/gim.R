#' GIM
#'
#' Takes in glm output, performs GIM test, returns estimated coefficients,
#'   classic standard errors, robust standard errors, rule of thumb for
#'   misspecified model, GIM test statistic and p-value.
#'
#' @param out : Output from glm function
#' @param full : TRUE if you want to perform the full GIM test, FALSE if you want to
#' quickly check if your model is misspecified
#' @param B : Number of new datasets to test
#' @param B2 : Number of bootstraps for each new dataset
#' @param cluster : For clustered data
#' @param time For a single time series with \code{full = FALSE}, supply one
#'   distinct, finite numeric time value per fitted row in model order. The
#'   diagnostic uses \code{sandwich::vcovHAC} with its default settings.
#'   Only the ordering matters. Gaps do not change the lag between adjacent
#'   observations. Cannot be combined with \code{cluster}.
#'
#' @examples
#' # estimate ols model
#' # install.packages("Ecdat")
#' library(Ecdat)
#' data(Fatality)
#'
#' # ols modeling traffic fatality rate
#' ols <- glm(mrall ~ beertax + factor(year), data=Fatality)
#'
#' # Quick rule of thumb for model misspecification
#' GIM(ols, full = FALSE)
#'
#' # Full GIM test for model misspecification
#' GIM(ols, full = TRUE, B = 30, B2 = 25)
#'
#' # Quick rule of thumb for model misspecification; data clustered by state
#' GIM(ols, full = FALSE, cluster = Fatality$state)
#'
#' # Full GIM test for model misspecification; data clustered by state
#' GIM(ols, full = TRUE, B = 30, B2 = 25, cluster = Fatality$state)
#'
#' @importFrom stats family vcov
#'
#' @export

GIM <- function(out, full=TRUE, B, B2, cluster = NA, time = NA){

    has.time <- !is.null(time) && !(length(time) == 1L && is.na(time))
    if (has.time) {
        if (full)
            stop("time is supported only with full = FALSE.", call. = FALSE)
        if (length(cluster) >= 2L)
            stop("Cannot combine time and cluster.", call. = FALSE)
        if (!is.numeric(time) || !is.null(dim(time)) ||
            length(time) != nrow(model.matrix(out)) ||
            any(!is.finite(time)) || anyDuplicated(time) > 0L)
            stop("Supply one distinct finite numeric time value per fitted row.",
                 call. = FALSE)
    }

    # check for glm
    if(!"glm" %in% class(out))
    {
        stop('glm object required for estimation',
             call. = FALSE)
    }

    if(full==TRUE){
        if(family(out)$family == 'gaussian')
        {
            gim.out <- bootstrapIM.gaussian(out, B, B2, cluster=cluster, time=time)
        }
        else if(family(out)$family == 'binomial' & family(out)$link == "logit")
        {
            gim.out <- bootstrapIM.logit(out, B, B2, cluster=cluster, time=time)
        }
        else if(family(out)$family == 'binomial' & family(out)$link == "probit")
        {
            gim.out <- bootstrapIM.probit(out, B, B2, cluster=cluster, time=time)
        }
        else if(family(out)$family == 'poisson')
        {
            gim.out <- bootstrapIM.poisson(out, B, B2, cluster=cluster, time=time)
        }
        else if(grepl("Negative Binomial", family(out)$family) == TRUE)
        {
            gim.out <- bootstrapIM.negbin(out, B, B2, cluster=cluster, time=time)
        }
    }

    covariance <- if (has.time) {
        sandwich::vcovHAC(out, order.by = time)
    } else if (length(cluster) >= 2L) {
        clust.robust(out, cluster)
    } else {
        sandwich::vcovHC(out)
    }
    robust.model <- lmtest::coeftest(out, vcov. = covariance)
    classic.se <- sqrt(diag(vcov(out)))
    robust.se <- robust.model[, 2]
    ests <- cbind(out$coefficients, classic.se, robust.se,
                  robust.model[, 3], robust.model[, 4])
    colnames(ests) <- c("Estimate", "Std. Err.", "Robust Std. Err.",
                        "z value", "Pr(>|z|)")
    ROT <- max(robust.se / classic.se)

    if (!full){
        if(ROT >= 1.5){
            print(paste("Max ratio of robust to classic standard errors is", round(ROT,3),sep = " "))
            if (has.time)
                print("Rule of thumb suggests your model is misspecified")
            else
                print("Rule of thumb suggests your model is misspecified, it is suggested that you run the full GIM test")
        }

        else{
            print(paste("Max ratio of robust to classic standard errors is", round(ROT,3),sep = " "))
            print("Rule of thumb suggests your model is NOT misspecified")
        }

        return(list("Coefficients" = ests, "Rule of Thumb" = round(ROT,3)))
    }

    else{
        return(list("Coefficients" = ests, "Rule of Thumb" = round(ROT,3), "GIM test statistic" = gim.out$stat, "GIM pval" = gim.out$pval))
    }

}


