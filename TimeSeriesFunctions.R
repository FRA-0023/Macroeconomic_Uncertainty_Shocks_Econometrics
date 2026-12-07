# Shared course helpers, 2026-2027. Identical in examples and case files.
# For ARMA residuals fitdf = p + q (exclude the mean and variance).
# This ARMA adjustment is not a general regression diagnostic; use
# lmtest::bgtest for regressions with lagged dependent variables/regressors.
LjungBox <- function(object, nlag, fitdf = 0) {
  if (length(nlag) != 1L || !is.finite(nlag) || nlag < 1 || nlag != floor(nlag))
    stop("nlag must be a positive integer")
  if (length(fitdf) != 1L || !is.finite(fitdf) || fitdf < 0 || fitdf != floor(fitdf))
    stop("fitdf must be a nonnegative integer")
  x <- if (is.numeric(object)) as.numeric(object) else as.numeric(residuals(object))
  if (!length(x) || any(!is.finite(x))) stop("Residuals must be finite; handle missing observations explicitly")
  if (nlag >= length(x)) stop("nlag must be smaller than the sample size")
  stat <- vapply(seq_len(nlag), function(m)
    unname(stats::Box.test(x, lag = m, type = "Ljung-Box")$statistic), numeric(1))
  pval <- rep(NA_real_, nlag)
  for (m in seq_len(nlag)) if (m > fitdf)
    pval[m] <- stats::Box.test(x, lag = m, type = "Ljung-Box", fitdf = fitdf)$p.value
  data.frame(lag = seq_len(nlag), `Ljung-Box` = stat, `p-value` = pval, check.names = FALSE)
}

####################################################################
##################         IC tables (robust version)      #########
####################################################################
# Estimation method: CSS-ML
aic_table <- function(data, P, Q) {
  table <- matrix(NA, nrow = P + 1, ncol = Q + 1)
  for (p in 0:P) {
    for (q in 0:Q) {
      result <- tryCatch({
        tmp <- arima(data,
                     order = c(p, 0, q),
                     method = "CSS-ML",
                     include.mean = TRUE,
                     transform.pars = FALSE)
        AIC(tmp)
      }, error = function(e) NA)
      table[p + 1, q + 1] <- result
    }
  }
  dimnames(table) <- list(paste0("AR", 0:P), paste0("MA", 0:Q))
  table
}

bic_table <- function(data, P, Q) {
  table <- matrix(NA, nrow = P + 1, ncol = Q + 1)
  for (p in 0:P) {
    for (q in 0:Q) {
      result <- tryCatch({
        tmp <- arima(data,
                     order = c(p, 0, q),
                     method = "CSS-ML",
                     include.mean = TRUE,
                     transform.pars = FALSE)
        BIC(tmp)
      }, error = function(e) NA)
      table[p + 1, q + 1] <- result
    }
  }
  dimnames(table) <- list(paste0("AR", 0:P), paste0("MA", 0:Q))
  table
}

# Conditional Gaussian criteria: a common conditioning window for all models.
# These are not exact ML AIC/BIC and must not be compared with ML tables.
# CSS does not require a stationary AR part, so these tables can also be used for
# AR models in levels of a (possibly) nonstationary series, e.g. to select the lag
# length of an ADF test. Optional xreg adds regressors, e.g. a linear trend:
#   aic_table_css(y, P = 12, Q = 0, xreg = 1:length(y))
.css_ic_table <- function(data, P, Q, criterion, xreg = NULL) {
  if (any(!is.finite(data))) stop("CSS tables require complete data")
  if (!is.null(xreg) && NROW(xreg) != length(data)) stop("xreg must have one row per observation")
  n <- length(data) - P
  if (n <= 0) stop("Conditioning window leaves no observations")
  tab <- matrix(NA_real_, P + 1, Q + 1,
                dimnames = list(paste0("AR", 0:P), paste0("MA", 0:Q)))
  for (p in 0:P) for (q in 0:Q) {
    tab[p+1, q+1] <- tryCatch({
      fit <- stats::arima(data, order=c(p,0,q), method="CSS",
                          include.mean=TRUE, transform.pars=FALSE, n.cond=P,
                          xreg=xreg)
      rss <- sum(as.numeric(residuals(fit))[(P+1):length(data)]^2)
      k <- length(coef(fit)) + 1L # includes xreg coefficients and innovation variance
      n * (log(2*pi) + 1 + log(rss/n)) +
        if (criterion == "AIC") 2*k else log(n)*k
    }, error=function(e) NA_real_)
  }
  tab
}
aic_table_css <- function(data, P, Q, xreg = NULL) .css_ic_table(data, P, Q, "AIC", xreg)
bic_table_css <- function(data, P, Q, xreg = NULL) .css_ic_table(data, P, Q, "BIC", xreg)

# Pick (p, q) that minimizes an IC table produced by aic_table()/bic_table()
opt_from_ic <- function(ic_mat) {
  if (!is.matrix(ic_mat)) stop("ic_mat must be a matrix.")
  if (all(!is.finite(ic_mat))) stop("No finite IC values found.")
  idx <- which(ic_mat == min(ic_mat, na.rm = TRUE), arr.ind = TRUE)[1, , drop = FALSE]
  p <- idx[1, 1] - 1L  # rows are AR0..ARp
  q <- idx[1, 2] - 1L  # cols are MA0..MAq
  list(p = p, q = q, value = ic_mat[idx])
}


####################################################################
##################   AIC, BIC and RSS for NLS     ##################
####################################################################
IC <- function(model) {
  ll <- tryCatch(stats::logLik(model), error=function(e) NULL)
  if (is.null(ll) || !is.finite(as.numeric(ll)))
    stop("IC requires a fitted likelihood (use ML or CSS-ML for ARIMA, not CSS)")
  list(AIC = as.numeric(stats::AIC(model)), BIC = as.numeric(stats::BIC(model)),
       LogLik = as.numeric(ll), RSS = sum(residuals(model)^2))
}

##########################################################################
###############     Select order of ARMA based on IC     #################
##########################################################################
selectARIMA = function(data, p.max, d, q.max){
  # Table to capture AIC & BIC
  AIC.table =  array(dim = c(p.max+1,q.max+1))
  BIC.table =  array(dim = c(p.max+1,q.max+1))
  
  # Load AIC & BIC in table
  for (i in 0:p.max) {
    for (j in 0:q.max) {
      AIC.table[i + 1,j + 1] = IC(arima(data, order = c(i,d, j)))$AIC
      BIC.table[i + 1,j + 1] = IC(arima(data, order = c(i,d, j)))$BIC
    }
  }
  
  # 10%-quantile for the AIC table
  AICQ10 = quantile(AIC.table, 0.1, na.rm= TRUE)
  BICQ10 = quantile(BIC.table, 0.1, na.rm= TRUE)       
  
  # Show results for the 10% best
  for (i in 0:p.max) {
    for (j in 0:q.max) {         
      if (AIC.table[i + 1,j + 1] < AICQ10 || BIC.table[i + 1,j + 1] < BICQ10) { 
        cat("Model (p,d,q) : ",i ,d, j, ":  nb param: ", i+j, "    AIC:", AIC.table[i + 1,j + 1], "    BIC:", BIC.table[i + 1,j + 1],  "\n") } }
    
  }
}

####################################################################
######     Impulse response functions for ARIMA-models     #########
####################################################################
compute_irf_arma = function(object, length) {
  IRF    = rep(as.numeric(object$coef["intercept"]), length)
  IRF[5] = IRF[5] + 1 # shock
  if(!isEmpty(object$model$phi) && isEmpty(object$model$theta)) {
    AR   = object$model$phi
    P    = length(AR)
    
    for (i in 1:(length - 5)) {
      for (p in 1:P) {
        if(i >= p) {
          IRF[5 + i] = IRF[5 + i] + t(AR[p])*(IRF[5 + i - p] - IRF[4])
          #IRF[5 + i] = IRF[5 + i] + t(AR[p]^(i - p + 1))
          #IRF[5 + i] = IRF[5 + i] + t(AR[p])*(IRF[4 + i] - IRF[4])
        }
      }
    }
    return(ts(IRF, start = -4))   # shock hits at t = 0 (the 5th element)
  }
  if(isEmpty(object$model$phi) && !isEmpty(object$model$theta)) {
    MA   = object$model$theta
    Q    = length(MA)
    
    IRF[6:(6 + Q - 1)] = IRF[6:(6 + Q - 1)] + MA[1:Q]
    return(ts(IRF, start = -4))   # shock hits at t = 0 (the 5th element)
  }
  if(!isEmpty(object$model$phi) && !isEmpty(object$model$theta)) {
    AR   = object$model$phi
    MA   = object$model$theta
    P    = length(AR)
    Q    = length(MA)
    
    IRF[6:(6 + Q - 1)] = IRF[6:(6 + Q - 1)] + MA[1:Q]
    
    for (i in 1:(length - 5)) {
      for (p in 1:P) {
        if(i >= p) {
          IRF[5 + i] = IRF[5 + i] + t(AR[p])*(IRF[5 + i - p] - IRF[4])
          #IRF[5 + i] = IRF[5 + i] + t(AR[p])*(IRF[5 + i - p] - IRF[5 + i])
          #IRF[5 + i] = IRF[5 + i] + t(AR[p]^(i - p + 1))
        }
      }
    }
    return(ts(IRF, start = -4))   # shock hits at t = 0 (the 5th element)
  }
}



#########################################################################
###############     Select order of ADL based on IC     #################
#########################################################################

selectADL <- function(y, X, kmax, top_q = 0.10, verbose = TRUE) {
  stopifnot(is.ts(y))
  if (!is.list(X) || length(X) == 0L) stop("X must be a non-empty named list of ts.")
  if (is.null(names(X))) names(X) <- paste0("x", seq_along(X))
  if (length(kmax) != (1L + length(X))) stop("kmax must be c(ky, kx1, ..., kxJ).")
  if (!all(sapply(X, is.ts))) stop("All regressors in X must be ts objects.")

  # Enforce a COMMON estimation window across all candidate lag orders
  # so that AIC/BIC comparisons are on the same sample: every model starts at t0,
  # the first period for which all lags up to maxlag are available. The full series
  # are passed to dynlm (with start = t0), so the lags at t0 come from earlier data.
  maxlag <- max(kmax)
  t0     <- max(sapply(c(list(y), X), function(s) time(s)[maxlag + 1L]))

  y_name  <- deparse(substitute(y))
  x_names <- names(X)

  grids   <- c(list(ky = 0:kmax[1]), setNames(lapply(kmax[-1], function(k) 0:k), x_names))
  grid_df <- do.call(expand.grid, c(grids, stringsAsFactors = FALSE))

  dims    <- sapply(grids, length)
  AIC_arr <- array(NA_real_, dim = dims)
  BIC_arr <- array(NA_real_, dim = dims)

  for (row in seq_len(nrow(grid_df))) {
    ky <- grid_df$ky[row]
    kx <- as.list(grid_df[row, x_names, drop = FALSE])

    rhs_terms <- character(0)
    if (ky > 0) rhs_terms <- c(rhs_terms, sprintf("L(%s, %s)", y_name, paste0("1:", ky)))
    for (xn in x_names) {
      kj <- as.integer(kx[[xn]])
      rhs_terms <- c(rhs_terms, sprintf("L(%s, %s)", xn, if (kj == 0) "0" else paste0("0:", kj)))
    }

    fml       <- as.formula(paste(y_name, "~", paste(rhs_terms, collapse = " + ")))
    data_list <- do.call(ts.union, c(setNames(list(y), y_name), X))   # aligned by date

    fit <- tryCatch(dynlm::dynlm(fml, data = data_list, start = t0, na.action = na.omit),
                    error = function(e) NULL)
    if (is.null(fit)) next

    # IMPORTANT: when indexing arrays with multiple dimensions,
    # do NOT use AIC_arr[idx] where idx is a vector; that triggers linear indexing.
    idx <- as.integer(grid_df[row, , drop = TRUE]) + 1L
    idx_list <- as.list(idx)

    AIC_arr <- do.call("[<-", c(list(AIC_arr), idx_list, list(value = as.numeric(AIC(fit)))))
    BIC_arr <- do.call("[<-", c(list(BIC_arr), idx_list, list(value = as.numeric(BIC(fit)))))
  }

  AIC_q <- quantile(AIC_arr, probs = top_q, na.rm = TRUE)
  BIC_q <- quantile(BIC_arr, probs = top_q, na.rm = TRUE)

  if (verbose) {
    # Collect AIC/BIC for all models into a data.frame
    out <- grid_df
    out$AIC <- NA_real_
    out$BIC <- NA_real_
    
    for (row in seq_len(nrow(grid_df))) {
      idx <- as.integer(grid_df[row, , drop = TRUE]) + 1L
      idx_list <- as.list(idx)
      
      out$AIC[row] <- do.call("[", c(list(AIC_arr), idx_list, list(drop = TRUE)))
      out$BIC[row] <- do.call("[", c(list(BIC_arr), idx_list, list(drop = TRUE)))
    }
    
    # Determine cutoffs
    AIC_q <- quantile(out$AIC, probs = top_q, na.rm = TRUE)
    BIC_q <- quantile(out$BIC, probs = top_q, na.rm = TRUE)
    
    # Keep top_q by AIC or BIC (same logic as before)
    keep <- is.finite(out$AIC) & is.finite(out$BIC) & (out$AIC <= AIC_q | out$BIC <= BIC_q)
    out_keep <- out[keep, , drop = FALSE]
    
    # Sort for display (pick one)
    # Option 1 (recommended): show TWO ranked lists
    out_aic <- out_keep[order(out_keep$AIC, out_keep$BIC), , drop = FALSE]
    out_bic <- out_keep[order(out_keep$BIC, out_keep$AIC), , drop = FALSE]
    
    cat("\n--- Top models (ranked by AIC) ---\n")
    for (row in seq_len(nrow(out_aic))) {
      cat("Model:",
          paste(names(grid_df), unlist(out_aic[row, names(grid_df), drop = TRUE]), sep = "=", collapse = ", "),
          "  AIC:", round(out_aic$AIC[row], 4),
          "  BIC:", round(out_aic$BIC[row], 4), "\n")
    }
    
    cat("\n--- Top models (ranked by BIC) ---\n")
    for (row in seq_len(nrow(out_bic))) {
      cat("Model:",
          paste(names(grid_df), unlist(out_bic[row, names(grid_df), drop = TRUE]), sep = "=", collapse = ", "),
          "  AIC:", round(out_bic$AIC[row], 4),
          "  BIC:", round(out_bic$BIC[row], 4), "\n")
    }
  }
  
  invisible(list(AIC = AIC_arr, BIC = BIC_arr, grid = grid_df, start_time = t0))
}





#########################################################################
###############       Compute IRF from  ADL model       #################
#########################################################################
# fit : dynlm model where y depends on its own lags and lags of regressors via L(var, k)
# H   : maximum horizon (integer, >= 0)
# vars: character vector of regressor base names to compute IRFs for (default: all except y)
# shock: size of the one-time change at t=0 (default 1)
compute_irf_adl <- function(fit, H = 20, vars = NULL, shock = 1) {
  stopifnot(inherits(fit, "dynlm"))
  cf <- coef(fit)
  cn <- names(cf)
  
  # robust LHS extraction
  y_name <- deparse(formula(fit)[[2L]])
  
  # normalize coef names (strip spaces)
  cn <- gsub("\\s+", "", cn)

  # Parse every "L(var, spec)[suffix]" coefficient name into (term, var, lag).
  # dynlm supports both individual lags -- L(x,3), named exactly "L(x,3)" -- and
  # vector-lag shorthand -- L(x,1:3) or L(x,c(1,3)), whose *columns* are named
  # "L(x,1:3)1".."L(x,1:3)3" (the trailing digits are the true lag, in whatever
  # order the spec was given -- confirmed empirically, not just for sorted
  # ranges). Both forms are handled here via a single regex: variable name up
  # to the first comma, then the lag-spec, then an optional trailing-digit
  # suffix. When there's no suffix (individual form, or a collapsed
  # single-element range like L(x,2:2)) the spec itself is evaluated to get
  # the lag -- eval() is safe here since it only ever sees fragments of a
  # formula the caller already built and dynlm already evaluated.
  # `idx` records each hit's position in cn/cf (same order, same length) --
  # coefficient names are matched by *position*, not by re-matching the
  # (whitespace-stripped) term string against names(cf), which still has the
  # original spacing and would silently fail to match.
  parse_lag_terms <- function(cn) {
    m <- regmatches(cn, regexec("^L\\(([^,()]+),(.*)\\)(\\d*)$", cn))
    rows <- lapply(seq_along(cn), function(i) {
      mi <- m[[i]]
      if (!length(mi)) return(NULL)
      var <- mi[2]; spec <- mi[3]; suffix <- mi[4]
      lag <- if (nzchar(suffix)) as.integer(suffix)
             else suppressWarnings(as.integer(eval(parse(text = spec))))
      if (is.na(lag)) return(NULL)
      data.frame(term = cn[i], var = var, lag = lag, idx = i, stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
  }
  parsed <- parse_lag_terms(cn)

  # flag any L(...) term that didn't parse (e.g. a wrapped expression like
  # L(diff(y), 1:3), where the inner parentheses break the [^,()]+ variable
  # match) instead of silently dropping it from the IRF.
  all_L <- grep("^L\\(", cn, value = TRUE)
  unparsed <- if (is.null(parsed)) all_L else setdiff(all_L, parsed$term)
  if (length(unparsed)) {
    stop("compute_irf_adl(): could not parse this model term: '", unparsed[1],
         "'. Supported forms are L(x,k), L(x,a:b) and L(x,c(...)) where x is a ",
         "plain variable name (no nested function calls). Refit using ",
         "individual lag terms, L(x,1) + L(x,2) + ..., instead.")
  }

  # grab AR phi_m from L(y, m)
  get_phi <- function(parsed, cf, y) {
    if (is.null(parsed)) return(numeric(0))
    hit <- parsed[parsed$var == y, , drop = FALSE]
    if (!nrow(hit)) return(numeric(0))
    phi <- numeric(max(hit$lag))
    phi[hit$lag] <- unname(cf[hit$idx])
    phi
  }
  phi <- get_phi(parsed, cf, y_name)

  # list all base regressors (excluding y and intercept)
  bases_L <- if (is.null(parsed)) character(0) else unique(parsed$var)
  bases_0 <- cn[!(cn %in% c("(Intercept)", y_name)) & !grepl("^L\\(", cn)]
  base_regs <- sort(unique(c(bases_L, bases_0)))
  base_regs <- setdiff(base_regs, y_name)

  if (is.null(vars)) vars <- base_regs
  vars <- intersect(vars, base_regs)
  if (!length(vars)) stop("No matching regressors found in the model.")

  # get b_x(h) for h = 0..H
  get_b_seq <- function(x, H, cn, cf, parsed) {
    b <- numeric(H + 1)
    # h=0: plain "x" (L(x,0) and the lag-0 column of a vector-lag term such as
    # L(x,0:3) -- named "L(x,0:3)0" -- are picked up from `parsed` below)
    idx0 <- which(cn == x)
    if (length(idx0)) b[1] <- unname(cf[idx0[1]])
    # h>=0: "L(x,k)" (individual or vector-lag form, already parsed above).
    # Lag 0 must be included here: selectADL() writes lag-0 regressors as
    # L(x,0:k), and dropping lag 0 would silently remove the impact effect.
    if (!is.null(parsed)) {
      hit <- parsed[parsed$var == x & parsed$lag >= 0 & parsed$lag <= H, , drop = FALSE]
      if (nrow(hit)) b[hit$lag + 1] <- unname(cf[hit$idx])
    }
    b
  }
  
  compute_irf_one <- function(b, phi, H, shock) {
    psi <- numeric(H + 1)
    psi[1] <- shock * b[1]
    if (H == 0) return(psi)
    for (h in 1:H) {
      ar_part <- 0
      if (length(phi)) {
        m <- seq_len(min(h, length(phi)))
        ar_part <- sum(phi[m] * psi[h - m + 1L])
      }
      psi[h + 1] <- ar_part + shock * b[h + 1]
    }
    psi
  }
  
  irf_mat <- sapply(vars, function(x) {
    bseq <- get_b_seq(x, H, cn, cf, parsed)
    compute_irf_one(bseq, phi, H, shock)
  })
  if (is.null(dim(irf_mat))) irf_mat <- matrix(irf_mat, ncol = 1, dimnames = list(NULL, vars))
  
  list(
    phi = phi,
    vars = vars,
    irf_matrix = irf_mat,
    irf_df = data.frame(h = 0:H, irf_mat, check.names = FALSE)
  )
}


#########################################################################
#########   Bootstrap confidence bands for IRF of ADL model    ##########
#########################################################################
# Residual bootstrap: resample the residuals, rebuild y recursively from the
# estimated model (regressors x kept fixed), re-estimate and recompute the IRF.
# fit  : dynlm ADL model (as for compute_irf_adl)
# data : ts object with the dependent variable and all regressors, columns named
#        as in the formula, e.g. ts.union(dlnC, dlnY, dlnZ)
# H, vars, shock: as in compute_irf_adl
# B    : number of bootstrap replications;  level: coverage of the bands
# Returns list(irf, cirf, draws): irf[[x]] and cirf[[x]] are data frames with
# columns h, estimate, lower, upper (IRF and cumulative IRF for regressor x)
boot_irf_adl <- function(fit, data, H = 20, vars = NULL, shock = 1, B = 999, level = 0.95) {
  stopifnot(inherits(fit, "dynlm"))
  y_name <- deparse(formula(fit)[[2L]])
  if (!y_name %in% colnames(data)) stop("data must contain a column named '", y_name, "'")
  # Drop leading/trailing rows with NAs (e.g. ts.union() of a differenced series
  # and a level series): refitting dynlm on data with leading NAs garbles the
  # coefficient names of vector-lag terms and breaks compute_irf_adl().
  data <- stats::na.omit(data)
  X <- model.matrix(fit); b <- coef(fit); e <- residuals(fit); n <- length(e)

  # AR columns L(y, k), also in vector-lag form L(y, 1:p)k
  cn <- gsub("\\s+", "", colnames(X))
  m <- regmatches(cn, regexec(paste0("^L\\(", y_name, ",(.*)\\)(\\d*)$"), cn))
  ar <- which(lengths(m) > 0)
  lags <- vapply(m[ar], function(mi) if (nzchar(mi[3])) as.integer(mi[3])
                 else as.integer(eval(parse(text = mi[2]))), integer(1))
  p <- if (length(ar)) max(lags) else 0L
  phi <- numeric(p); phi[lags] <- b[ar]
  rest <- if (length(ar)) drop(X[, -ar, drop = FALSE] %*% b[-ar]) else drop(X %*% b)

  # positions of the estimation sample (and presample values of y) in data
  fq <- frequency(data)
  pos <- match(round(time(e) * fq), round(time(data) * fq))
  if (anyNA(pos) || (p > 0 && pos[1] <= p)) stop("data must cover the estimation sample and its lags")
  y_obs <- as.numeric(data[, y_name])
  pre <- if (p > 0) y_obs[(pos[1] - p):(pos[1] - 1)] else numeric(0)

  point <- compute_irf_adl(fit, H = H, vars = vars, shock = shock)
  vars <- point$vars
  draws <- array(NA_real_, c(B, H + 1, length(vars)), dimnames = list(NULL, 0:H, vars))
  for (r in seq_len(B)) {
    es <- sample(e, replace = TRUE)
    ys <- c(pre, numeric(n))
    for (t in seq_len(n))
      ys[p + t] <- rest[t] + (if (p > 0) sum(phi * ys[p + t - seq_len(p)]) else 0) + es[t]
    d_star <- data
    d_star[pos, y_name] <- ys[p + seq_len(n)]
    f <- do.call(dynlm::dynlm, list(formula = formula(fit), data = d_star, start = start(e), end = end(e)))
    draws[r, , ] <- compute_irf_adl(f, H = H, vars = vars, shock = shock)$irf_matrix
  }

  a <- (1 - level) / 2
  band <- function(est, d) data.frame(h = 0:H, estimate = est,
                                      lower = apply(d, 2, quantile, a), upper = apply(d, 2, quantile, 1 - a))
  irf  <- lapply(setNames(vars, vars), function(x) band(point$irf_matrix[, x], draws[, , x, drop = FALSE][, , 1]))
  cirf <- lapply(setNames(vars, vars), function(x) band(cumsum(point$irf_matrix[, x]),
                                                         t(apply(draws[, , x, drop = FALSE][, , 1], 1, cumsum))))
  list(irf = irf, cirf = cirf, draws = draws)
}


#########################################################################
#########   Long-run multipliers of ADL model (delta method)   ##########
#########################################################################
# theta_x = beta_x(1) / alpha(1) = (b_x0 + ... + b_xq) / (1 - a_1 - ... - a_p)
# Delta method: Var(theta) = G V G', with G the gradient of theta w.r.t. the coefficients:
#   d theta_x / d b_xj = 1 / alpha(1),   d theta_x / d a_j = beta_x(1) / alpha(1)^2
# fit : dynlm ADL model (as for compute_irf_adl)
# x   : character vector of regressor names, e.g. c("dlnY", "dlnZ")
# Returns list(table, vcov): table has columns estimate, se; vcov is the joint covariance
# matrix of the multipliers (needed to test restrictions involving several of them)
long_run_adl <- function(fit, x) {
  stopifnot(inherits(fit, "dynlm"))
  y_name <- deparse(formula(fit)[[2L]])
  b <- coef(fit); V <- vcov(fit); nm <- gsub("\\s+", "", names(b))
  ia <- grep(paste0("^L\\(", y_name, ","), nm)                       # lags of y
  alpha1 <- 1 - sum(b[ia])
  G <- matrix(0, length(x), length(b), dimnames = list(x, names(b)))
  theta <- setNames(numeric(length(x)), x)
  for (v in x) {
    ib <- which(nm == v | grepl(paste0("^L\\(", v, ","), nm))       # x and its lags
    if (!length(ib)) stop("no coefficients found for '", v, "'")
    theta[v] <- sum(b[ib]) / alpha1
    G[v, ib] <- 1 / alpha1
    G[v, ia] <- sum(b[ib]) / alpha1^2
  }
  Vt <- G %*% V %*% t(G)
  list(table = data.frame(estimate = theta, se = sqrt(diag(Vt))), vcov = Vt)
}


#########################################################################
###############          Select ECM based on IC         #################
#########################################################################
selectECM <- function(y, X, staticResid, kmax, top_q = 0.10,
                              verbose = TRUE, rank_by = c("AIC", "BIC")) {
  rank_by <- match.arg(rank_by)
  stopifnot(is.ts(y), is.ts(staticResid))
  if (!is.list(X) || length(X) == 0L) stop("X must be a non-empty named list of ts.")
  if (is.null(names(X))) names(X) <- paste0("x", seq_along(X))
  if (!all(sapply(X, is.ts))) stop("All regressors in X must be ts objects.")
  if (length(kmax) != (1L + length(X))) stop("kmax must be c(ky, kx1, ..., kxJ).")
  
  y_name  <- deparse(substitute(y))
  sr_name <- deparse(substitute(staticResid))
  x_names <- names(X)
  
  # ---- Common estimation window across all candidate models ----
  # Need max lag across y-lags, X-lags, and ECT lag (1). Every model starts at t0;
  # the full series are passed to dynlm (with start = t0), so the lags at t0 come
  # from earlier data and all models use exactly the same observations.
  maxlag <- max(c(kmax, 1L))
  t0 <- max(sapply(c(list(y), X, list(staticResid)), function(s) time(s)[maxlag + 1L]))
  
  # ---- Grid of lag orders ----
  grids   <- c(list(ky = 0:kmax[1]),
               setNames(lapply(kmax[-1], function(k) 0:k), x_names))
  grid_df <- do.call(expand.grid, c(grids, stringsAsFactors = FALSE))
  
  dims    <- sapply(grids, length)
  AIC_arr <- array(NA_real_, dim = dims)
  BIC_arr <- array(NA_real_, dim = dims)
  
  # ---- Loop over candidates ----
  for (row in seq_len(nrow(grid_df))) {
    ky <- grid_df$ky[row]
    kx <- as.list(grid_df[row, x_names, drop = FALSE])
    
    rhs_terms <- character(0)
    
    # short-run dynamics in y (typically Δy lags)
    if (ky > 0) {
      rhs_terms <- c(rhs_terms,
                     sprintf("L(%s, %s)", y_name, paste0("1:", ky)))
    }
    
    # regressors (typically Δx_j with contemporaneous + lags)
    for (xn in x_names) {
      kj <- as.integer(kx[[xn]])
      rhs_terms <- c(rhs_terms,
                     sprintf("L(%s, %s)",
                             xn,
                             if (kj == 0) "0" else paste0("0:", kj)))
    }
    
    # error-correction term (lagged cointegration residual)
    rhs_terms <- c(rhs_terms, sprintf("L(%s, 1)", sr_name))
    
    fml <- as.formula(paste(y_name, "~", paste(rhs_terms, collapse = " + ")))
    
    data_list <- do.call(ts.union, c(setNames(list(y), y_name),      # aligned by date
                                     X,
                                     setNames(list(staticResid), sr_name)))

    fit <- tryCatch(
      dynlm::dynlm(fml, data = data_list, start = t0, na.action = na.omit),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    
    # Correct multi-dimensional array indexing
    idx <- as.integer(grid_df[row, , drop = TRUE]) + 1L
    idx_list <- as.list(idx)
    
    AIC_arr <- do.call("[<-", c(list(AIC_arr), idx_list,
                                list(value = as.numeric(AIC(fit)))))
    BIC_arr <- do.call("[<-", c(list(BIC_arr), idx_list,
                                list(value = as.numeric(BIC(fit)))))
  }
  
  # ---- Reporting ----
  if (verbose) {
    out <- grid_df
    out$AIC <- NA_real_
    out$BIC <- NA_real_
    
    for (row in seq_len(nrow(grid_df))) {
      idx <- as.integer(grid_df[row, , drop = TRUE]) + 1L
      idx_list <- as.list(idx)
      out$AIC[row] <- do.call("[", c(list(AIC_arr), idx_list, list(drop = TRUE)))
      out$BIC[row] <- do.call("[", c(list(BIC_arr), idx_list, list(drop = TRUE)))
    }
    
    AIC_q <- quantile(out$AIC, probs = top_q, na.rm = TRUE)
    BIC_q <- quantile(out$BIC, probs = top_q, na.rm = TRUE)
    
    keep <- is.finite(out$AIC) & is.finite(out$BIC) & (out$AIC <= AIC_q | out$BIC <= BIC_q)
    out_keep <- out[keep, , drop = FALSE]
    
    # sort output for readability
    if (rank_by == "AIC") out_keep <- out_keep[order(out_keep$AIC, out_keep$BIC), , drop = FALSE]
    if (rank_by == "BIC") out_keep <- out_keep[order(out_keep$BIC, out_keep$AIC), , drop = FALSE]
    
    cat(sprintf("\n--- Top %.0f%% ECMs (ranked by %s) ---\n", 100*top_q, rank_by))
    for (row in seq_len(nrow(out_keep))) {
      cat("Model:",
          paste(names(grid_df), unlist(out_keep[row, names(grid_df), drop = TRUE]),
                sep = "=", collapse = ", "),
          "  AIC:", round(out_keep$AIC[row], 4),
          "  BIC:", round(out_keep$BIC[row], 4), "\n")
    }
  }
  
  invisible(list(AIC = AIC_arr, BIC = BIC_arr, grid = grid_df, start_time = t0))
}





####################################################################
##################  Check whether object is empty  #################
####################################################################
isEmpty <- function(x) {
  return(ifelse(length(x)==0 || all(x==0), TRUE, FALSE))
}


####################################################################
##################       Static forecast       #####################
####################################################################
staticforecast = function(data.ts, order, forecastLength){
  n         = length(data.ts)
  Pred      = rep(NA,n)
  startTime = time(data.ts)[1]
  freqTime  = frequency(time(data.ts))
  
  for(i in (n - forecastLength - 1):n){
    ts.part    = data.ts[1:(i-1)]
    tmp.model  = arima(ts.part, order = order)
    Pred[i]    = predict(tmp.model, n.ahead = 1)$pred[1]
  }
  tspred = ts(Pred, start = startTime, frequency = freqTime)
  
  return(tspred)
}


####################################################################
#######    Portmanteau, adjusted Portmanteau and BG-lm    ##########
####################################################################
serialcorrelation = function (VARmodel, nlag) 
{
  PTasympStat = numeric(nlag)
  PTadjTest   = numeric(nlag)
  LMstat      = numeric(nlag)
  
  PTasympPval = numeric(nlag)
  PTadjPval   = numeric(nlag)
  LMpval      = numeric(nlag)
  for (i in 1:nlag) {
    tempPTasymp    = serial.test(VARmodel, lags.pt = i, type = "PT.asymptotic")$serial
    tempPTadj      = serial.test(VARmodel, lags.pt = i, type = "PT.adjusted")$serial
    tempLM         = serial.test(VARmodel, lags.bg = i, type = "BG")$serial
    
    PTasympStat[i] = round(tempPTasymp$statistic, 4)
    PTadjTest[i]   = round(tempPTadj$statistic, 4)
    LMstat[i]      = round(tempLM$statistic, 4)
    
    PTasympPval[i] = round(tempPTasymp$p.value, 4)
    PTadjPval[i]   = round(tempPTadj$p.value, 4)
    LMpval[i]      = round(tempLM$p.value, 4)
    
    if(i<1+VARmodel$p) {PTasympPval[i] = "NaN"} #else {{if(PTasympPval[i] < 0.0001) PTasympPval[i] = "<0.0001"}}
    if(i<1+VARmodel$p) PTadjPval[i] = "NaN"
  }
  output           = data.frame(seq(1,nlag,1), PTasympStat, PTasympPval, PTadjTest, PTadjPval, LMstat, LMpval)
  names(output)    = c("lag","Portm. stat","Portm. p-value",
                       "adj Portm. stat", "adj Portm. p-value", 
                       "BG-LM stat", "BG LM-p-value")
  return(output)
}

####################################################################
#######    Long-run and short-run restriction matrix      ##########
####################################################################
# NOTE: PsiMat[1,2:3] <- 0; PsiMat[2,3] <- 0 imposes a specific triangular
# long-run zero-restriction pattern (Blanchard-Quah-style) on the FIRST THREE
# variables of VARmodel. This was written for a particular 3-variable case and
# is NOT a generic restriction -- adapt it to the ordering/identification you
# actually want before reusing this function.
responseMatrix = function(VARmodel)
{
  Amats = Acoef(VARmodel)
  P     = VARmodel$p
  Ik    = diag(VARmodel$K)
  PsiMat  = matrix(0, VARmodel$K, VARmodel$K)

  for (i in 1:P) {
    PsiMat = PsiMat - Amats[[i]]
  }
  PsiMat  = Ik + PsiMat
  PsiMat  = solve(PsiMat)

  PsiMat[1,2:3] = 0
  PsiMat[2,3] = 0

  df             = summary(VARmodel$varresult[[1]])$df[2]
  SigmaU         = crossprod(resid(VARmodel))/df
  LRIM           = solve(PsiMat) %*% SigmaU %*% solve(t(PsiMat))
  colnames(LRIM) = colnames(VARmodel$y)
  rownames(LRIM) = colnames(LRIM)
  SRIM           = PsiMat%*%LRIM           # still needs to be multiplied by restricted LRIM
  colnames(SRIM) = colnames(LRIM)
  rownames(SRIM) = colnames(LRIM)

  result         = list(A = Ik, B = SRIM, lrim = LRIM, Sigma.U = SigmaU * 100)
  return(result)
}
# Compatibility with older lecture scripts.
IRFarma <- compute_irf_arma
