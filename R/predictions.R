#'@importFrom ggplot2 aes facet_wrap geom_line ggplot labs
#'@importFrom dplyr rowwise
#'@importFrom rlang .data .env
#'
NULL

#' Compute TVA processing rates
#'
#' Computes processing rates \code{v} for given stimulus (\code{S}), distractor (\code{D}),
#' and exposure durations (\code{T}) using a fitted TVA model.
#'
#' @param tva_data TVA data for which to calculate the processing rates.
#' @param tva_model TVA model object.
#' @param tva_fit Point estimates returned by \code{optimizing()} with \code{as_vector = TRUE} (the default). Posterior fits are not supported.
#'
#' @return A matrix of processing rates for shown items in display order, padded with \code{NA} for shorter trials.
#' @export
tva_processing_rates <- function(tva_data, tva_model, tva_fit) {
  calc <- .tva_trial_function("calculate_v", tva_data, tva_model, tva_fit)
  nS <- rowSums(tva_data$S)
  ret <- matrix(NA_real_, nrow(tva_data), max(c(0L, nS)))
  for(i in seq_len(nrow(tva_data))) ret[i, seq_len(nS[i])] <- calc(i)
  ret
}

# Bind the generated function's data and parameter arguments once per call.
.tva_trial_function <- function(name, tva_data, tva_model, tva_fit,
                                extra = character()) {
  fun <- tva_model@initializers[[name]]
  if(!is.function(fun)) stop("Recreate the model with stantva_model() to use this prediction helper.", call. = FALSE)
  if(!is.list(tva_fit) || !is.numeric(tva_fit$par)) stop("`tva_fit` must contain a parameter vector from optimizing().", call. = FALSE)

  args <- setdiff(names(formals(fun)), c("pstream__", "base_rng__", extra))
  data_args <- intersect(args, c("S", "D", "R", "T", "nS"))
  missing_data <- setdiff(data_args, c(names(tva_data), "nS"))
  if(length(missing_data)) stop("Missing trial data: ", paste(missing_data, collapse = ", "), call. = FALSE)

  values <- as.list(tva_data[intersect(data_args, names(tva_data))])
  if("nS" %in% data_args) values$nS <- rowSums(tva_data$S)
  par_args <- setdiff(args, data_args)
  values <- c(values, predict.stantvafit(tva_fit, newdata = tva_data,
                                        variables = par_args, model = tva_model))
  function(i, ...) {
    trial <- lapply(values, function(x) if(is.matrix(x)) x[i, ] else x[i])
    do.call(fun, c(trial, list(...)))
  }
}

#' Predict expected score
#'
#' Computes the expected score based on TVA score probabilities.
#'
#' @inheritParams tva_processing_rates
#' @param scores Scores to include in the expectation.
#'
#' @return Numeric vector of expected scores.
#' @export
tva_predict_score <- function(tva_data, tva_model, tva_fit, scores = 1:tva_model@code@config$locations) {
  as.vector(tva_score_prob(tva_data,tva_model,tva_fit,scores,FALSE) %*% scores)
}

#' Predict expected score
#'
#' Compute the expected score for all combinations of \code{tva_data} and \code{Tlist}.
#'
#' @param Tlist A list indexed by condition, with numeric exposure durations
#'   (optionally nested in lists). Use \code{NULL} or an empty vector to skip a condition.
#' @inheritParams tva_processing_rates
#'
#' @return Predicted scores as a data frame
#'
#' @export
tva_predict_score_by_list <- function(Tlist, tva_data, tva_model, tva_fit) {
  config <- tva_model@code@config
  predictors <- unique(unlist(lapply(config$formula, function(f) all.vars(f[[3L]]))))
  if(config$task == "wr") tva_data$D <- 0L * tva_data$S

  durations <- lapply(Tlist, function(x) {
    x <- unlist(x, use.names = FALSE)
    if(is.null(x)) return(numeric())
    if(!is.numeric(x)) stop("`Tlist` must contain numeric exposure durations.", call. = FALSE)
    x
  })
  times <- tibble(condition = rep(seq_along(durations), lengths(durations)),
                  T = as.numeric(unlist(durations, use.names = FALSE)))

  # Keep the model covariates when constructing hypothetical trials.
  predicted <- tva_data %>%
    select(dplyr::all_of(unique(c("condition", "is_masked", "S", "D", setdiff(predictors, "T"))))) %>%
    dplyr::distinct() %>%
    mutate(
      nS = rowSums(.data$S),
      nD = rowSums(.data$D),
      Display = sprintf("%dT%dD", .data$nS - .data$nD, .data$nD)
    ) %>%
    dplyr::inner_join(times, by = "condition", relationship = "many-to-many")
  predicted$score <- tva_predict_score(predicted, tva_model, tva_fit)
  predicted %>%
    group_by(.data$condition, .data$is_masked, .data$Display, .data$T) %>%
    summarize(score = mean(.data$score), .groups = "drop")
}

#' Flatten matrix columns
#'
#' Collapse all rows of \code{mat} into single character strings, with columns separated by \code{collapse}. \code{NA}s can be replaced by \code{na_string}.
#'
#' @param mat A character matrix
#' @param collapse String to use for collapsing elements (default: \code{,})
#' @param na_string String to use instead of \code{NA} values
#'
#' @return Character vector of concatenated rows
#' @export
flatten_matrix_col <- function(mat, collapse = ",", na_string = "") {
  mat[is.na(mat)] <- na_string
  apply(mat, 1, paste, collapse = collapse)
}

#' Compute score probabilities
#'
#' Calculates the probability of observing specific scores.
#'
#' @inheritParams tva_processing_rates
#' @param score Integer vector of scores.
#' @param log_p Logical; return log-probabilities if TRUE.
#'
#' @return Matrix of probabilities (or log-probabilities).
#' @export
tva_score_prob <- function(tva_data, tva_model, tva_fit, score = 0:ncol(tva_data$S), log_p = FALSE) {
  calc <- .tva_trial_function("score_log_single", tva_data, tva_model, tva_fit, extra = "score")
  ret <- matrix(NA_real_, nrow(tva_data), length(score), dimnames = list(NULL, sprintf("score=%d", score)))
  for(i in seq_len(nrow(tva_data))) ret[i, ] <- vapply(score, function(s) calc(i, score = s), numeric(1))
  if(!isTRUE(log_p)) exp(ret) else ret
}

#' Simulate TVA response
#'
#' Simulates trial-wise TVA responses.
#'
#' @inheritParams tva_processing_rates
#' @param seed Random seed.
#'
#' @return Matrix of simulated responses.
#' @export
tva_simulate_response <- function(tva_data, tva_model, tva_fit, seed = sample.int(.Machine$integer.max, 1)) {
  calc <- .tva_trial_function("response_single_rng", tva_data, tva_model, tva_fit)
  rng <- get_rng(seed)
  ret <- matrix(0L, nrow(tva_data), ncol(tva_data$S))
  for(i in seq_len(nrow(tva_data))) ret[i, ] <- calc(i, base_rng__ = rng)
  ret
}

#' Simulate TVA score
#'
#' Simulates scores by summing simulated responses.
#'
#' @inheritParams tva_simulate_response
#'
#' @return Numeric vector of simulated scores.
#' @export
tva_simulate_score <- function(tva_data, tva_model, tva_fit, seed = sample.int(.Machine$integer.max, 1)) {
  rowSums(tva_simulate_response(tva_data,tva_model,tva_fit,seed))
}

#' Compute response probability
#'
#' Computes the probability of a response pattern \code{R}.
#'
#' The observed response patterns are read from the matrix column \code{tva_data$R}.
#' @inheritParams tva_processing_rates
#' @param log_p Logical; return log-probabilities if TRUE.
#'
#' @return Numeric vector of probabilities.
#' @export
tva_response_prob <- function(tva_data, tva_model, tva_fit, log_p = FALSE) {
  calc <- .tva_trial_function("log_lik_single", tva_data, tva_model, tva_fit)
  ret <- vapply(seq_len(nrow(tva_data)), calc, numeric(1))
  if(isTRUE(log_p)) ret else exp(ret)
}

tva_generate_matrix <- function(n, k) {
  t(combn(n, k, FUN = function(i) {
    r <- integer(n)
    r[i] <- 1L
    r
  }))
}

tva_generate_matrices <- function(locations, nS, nD) {
  stopifnot(all(nS <= locations), all(nD <= nS), length(nS) == length(nD))
  lapply(seq_along(nS), function(i) {
    S <- tva_generate_matrix(locations, nS[i])
    D <- tva_generate_matrix(nS[i], nD[i])
    crossing(S, D) %>% rowwise() %>% mutate(D = {
      L <- integer(locations)
      L[which(as.logical(as.vector(S)))[as.logical(D)]] <- 1L
      t(L)
    })
  }) %>% bind_rows()
}

#' Integrate TVA function over configurations
#'
#' Applies a function over all stimulus/distractor configurations and averages results.
#'
#' @param fun Function to evaluate.
#' @param locations Number of locations.
#' @param nS Number of stimuli.
#' @param nD Number of distractors.
#' @param T Exposure durations.
#' @param ... Additional arguments passed to \code{fun}.
#'
#' @return Numeric vector or matrix of averaged values.
#' @export
tva_integrate <- function(fun, locations = max(conditions$nS), conditions, T, ...) t(Vectorize(function(fun, locations, condition, T, ...) {
  M <- tva_generate_matrices(locations, condition$nS, condition$nD)
  #str(S = M$S, D = M$D, T = T, condition)
  Y <- fun(tva_data = tibble(S = M$S, D = M$D, T = T, as_tibble(condition)), ...)
  if(is.matrix(Y)) colMeans(Y) else mean(Y)
}, c("condition","T"))(fun, locations, lapply(seq_len(nrow(conditions)), function(i) as.list(conditions[i,])), T, ...))


#' Compute item-level probabilities
#'
#' Computes the marginal probability of reporting each requested target location,
#' summing over all possible target response patterns. Unshown items and
#' distractors have probability zero. No observed responses are needed.
#' The number of response patterns grows exponentially with the number of targets.
#'
#' @inheritParams tva_processing_rates
#' @param item Integer location indices to evaluate.
#' @param log_p Logical; return log-probabilities if TRUE.
#'
#' @return Matrix of probabilities.
#' @export
tva_item_prob <- function(tva_data, tva_model, tva_fit, item = seq_len(ncol(tva_data$S)), log_p = FALSE) {
  locations <- ncol(tva_data$S)
  if(!is.numeric(item) || anyNA(item) || any(!item %in% seq_len(locations))) {
    stop("`item` must contain valid display location indices.", call. = FALSE)
  }
  calc <- .tva_trial_function("log_lik_single", tva_data, tva_model, tva_fit, extra = "R")
  ret <- matrix(-Inf, nrow(tva_data), length(item), dimnames = list(NULL, sprintf("Location %d", item)))
  for(i in seq_len(nrow(tva_data))) {
    targets <- as.logical(tva_data$S[i, ])
    if(tva_model@code@config$task == "pr") targets <- targets & !tva_data$D[i, ]
    requested <- targets[item]
    if(!any(requested)) next
    patterns <- as.matrix(expand.grid(rep(list(0:1), sum(targets))))
    reported <- patterns[, match(item[requested], which(targets)), drop = FALSE] == 1L
    for(j in which(rowSums(reported) > 0L)) {
      R <- integer(locations)
      R[targets] <- patterns[j, ]
      lp <- calc(i, R = R)
      cols <- which(requested)[reported[j, ]]
      hi <- pmax(ret[i, cols], lp)
      lo <- pmin(ret[i, cols], lp)
      ret[i, cols] <- ifelse(hi == -Inf, -Inf, hi + log1p(exp(lo - hi)))
    }
  }
  if(isTRUE(log_p)) ret else exp(ret)
}


#' Plot score densities
#'
#' Visualizes score probability densities across exposure durations.
#'
#' @param nS Number of stimuli.
#' @param nD Number of distractors.
#' @param tva_model TVA model.
#' @param tva_fit Fitted parameters.
#' @param locations Number of locations.
#' @param scores Scores to plot.
#' @param xlim Range of exposure durations.
#' @param n Number of grid points.
#'
#' @return A ggplot object.
#' @export
tva_plot_score_densities <- function(panels, tva_model, tva_fit, scores = 0:tva_model@code@config$locations, xlim = c(0,200), n = 101) {
  T <- seq(xlim[1], xlim[2], length.out = n)
  P_scores <- bind_rows(lapply(seq_len(nrow(panels)), function(j) {
    P <- tva_integrate(fun=tva_score_prob,locations=tva_model@code@config$locations,conditions=panels[j,],T=T,tva_model=tva_model,tva_fit=tva_fit,score=scores)
    bind_cols(panels[j,], T = rep(T,length(scores)), Score = ordered(rep(scores, each=length(T))), y = as.vector(P))
  }))
  ggplot(P_scores) +
    geom_line(aes(x=.data$T,y=.data$y,color=.data$Score,group=.data$Score)) +
    facet_wrap(~sprintf("%dT%dD",.data$nS-.data$nD,.data$nD)) +
    labs(x = "Exposure duration", y = "Probability density")
}


#' Plot expected scores
#'
#' Visualizes expected score as a function of exposure duration.
#'
#' @inheritParams tva_plot_score_densities
#'
#' @return A ggplot object.
#' @export
tva_plot_predicted_score <- function(panels, tva_model, tva_fit, scores = 1:tva_model@code@config$locations, xlim = c(0,200), n = 101) {
  T <- seq(xlim[1], xlim[2], length.out = n)
  P_scores <- bind_rows(lapply(seq_len(nrow(panels)), function(j) {
    P <- tva_integrate(fun=tva_predict_score,locations=tva_model@code@config$locations,scores=scores,conditions=panels[j,],T=T,tva_model=tva_model,tva_fit=tva_fit)
    bind_cols(panels[j,], T = T, y = as.vector(P))
  })) %>% mutate(Display = sprintf("%dT%dD",.data$nS-.data$nD,.data$nD))
  ggplot(P_scores) +
    geom_line(aes(x=.data$T,y=.data$y,color=.data$Display,group=.data$Display)) +
    labs(x = "Exposure duration", y = "Expected score")
}
