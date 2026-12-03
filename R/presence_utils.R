#' get_intervals()
#'
#' Returns the inter-event intervals that [import_user_STb()] will use for a
#' given `event_data`. Interval boundaries are the learning events plus, when
#' `event_data` has `t_in` and/or `t_out` columns, the times at which individuals
#' enter or leave the population. Use this table as the reference for building
#' dynamic networks, time-varying ILVs (`ILV_tv`) or dynamic transmission weights
#' (`t_weights`): when `t_in`/`t_out` are supplied, these inputs must have one
#' `time` value per interval in each trial (`time` can be the interval number or
#' any value that sorts in the same order, such as `interval_end`).
#'
#' Intervals are left-open and right-closed, (interval_start, interval_end].
#' An individual with `t_in = 2.5` is at risk from the interval that starts at
#' 2.5; an individual with `t_out = 7` is at risk up to and including the
#' interval that ends at 7.
#'
#' @param event_data dataframe with columns id, trial, time, t_end, and
#'   optionally t_in and t_out (see [import_user_STb()]).
#' @param high_res Boolean, same as in [import_user_STb()]. Only used to check
#'   that t_in/t_out are whole numbers for high-resolution data.
#'
#' @return dataframe with columns trial, interval, interval_start, interval_end
#'   and duration.
#' @export
#'
#' @examples
#' event_data <- data.frame(
#'     trial = 1,
#'     id = LETTERS[1:5],
#'     time = c(0, 2, 5, 9, 11),
#'     t_end = 10,
#'     t_in = c(0, 0, 1, 3, 0),
#'     t_out = c(10, 10, 10, 10, 6)
#' )
#' get_intervals(event_data)
get_intervals <- function(event_data, high_res = FALSE) {
    if (!inherits(event_data, "data.frame")) {
        stop("\U0001F614 Please feed me a dataframe for the event_data argument.")
    }
    check_required_cols(event_data, required_cols = c("id", "trial", "time", "t_end"), df_name = "event_data")
    event_data <- suppressMessages(standardize_nonlearner_times(event_data))
    trial_factor <- as.factor(event_data$trial)
    event_data$trial_numeric <- as.numeric(trial_factor)
    presence <- get_presence_df(event_data)
    if (!is.null(presence)) check_presence(event_data, presence, high_res = high_res)
    grid <- build_intervals(event_data, presence)
    out <- data.frame(
        trial = levels(trial_factor)[grid$intervals$trial_numeric],
        interval = grid$intervals$interval,
        interval_start = grid$intervals$interval_start,
        interval_end = grid$intervals$interval_end,
        duration = grid$intervals$duration
    )
    if (is.numeric(event_data$trial)) out$trial <- as.numeric(out$trial)
    out
}

#' @noRd
has_presence_cols <- function(df) {
    any(c("t_in", "t_out") %in% names(df))
}

#' get_presence_df()
#'
#' Returns NULL if event_data has neither t_in nor t_out. Otherwise returns a
#' dataframe aligned row-wise with event_data with t_in/t_out filled in with
#' defaults (0 and t_end) where missing.
#' @noRd
get_presence_df <- function(event_data) {
    if (!has_presence_cols(event_data)) {
        return(NULL)
    }
    t_in <- if ("t_in" %in% names(event_data)) event_data$t_in else rep(NA_real_, nrow(event_data))
    t_out <- if ("t_out" %in% names(event_data)) event_data$t_out else rep(NA_real_, nrow(event_data))
    if (!is.numeric(t_in) && !all(is.na(t_in))) stop("\U0001F614 event_data$t_in must be numeric.")
    if (!is.numeric(t_out) && !all(is.na(t_out))) stop("\U0001F614 event_data$t_out must be numeric.")
    t_in <- as.numeric(t_in)
    t_out <- as.numeric(t_out)
    t_in[is.na(t_in)] <- 0
    t_out[is.na(t_out)] <- event_data$t_end[is.na(t_out)]
    data.frame(t_in = t_in, t_out = t_out)
}

#' check_presence()
#'
#' Validates t_in/t_out against time and t_end.
#' @noRd
check_presence <- function(event_data, presence, high_res = FALSE) {
    fail <- function(rows, msg) {
        if (any(rows)) {
            ids <- paste(utils::head(unique(paste0(event_data$id[rows], " (trial ", event_data$trial[rows], ")")), 10), collapse = ", ")
            stop(paste0("\U0001F614 ", msg, " Offending individuals: ", ids), call. = FALSE)
        }
    }
    t_in <- presence$t_in
    t_out <- presence$t_out
    time <- event_data$time
    t_end <- event_data$t_end
    learner <- time > 0 & time <= t_end

    fail(t_in >= t_out, "t_in must be smaller than t_out.")
    fail(t_in >= t_end, "t_in must be smaller than t_end (individual must be present during the observation period).")
    fail(t_out <= 0, "t_out must be greater than 0 (individual must be present during the observation period).")
    fail(learner & time <= t_in, "Individuals must enter before they learn (t_in < time).")
    fail(learner & time > t_out, "Individuals cannot learn after they leave (time <= t_out).")
    if (high_res) {
        inside <- function(x) x > 0 & x < t_end
        fail(
            (inside(t_in) & t_in != round(t_in)) | (inside(t_out) & t_out != round(t_out)),
            "With high_res = TRUE, t_in and t_out must be whole numbers on the same time steps as the networks."
        )
    }
    invisible(TRUE)
}

#' build_intervals()
#'
#' Single source of truth for the interval grid. Without presence, this
#' reproduces the inter-event intervals used by STbayes before t_in/t_out
#' existed. Expects non-learners to have time = t_end + 1
#' (see standardize_nonlearner_times()). With presence, entry and exit times
#' strictly inside a trial's observed range are added as extra cutpoints.
#'
#' @param event_data dataframe with trial_numeric, time, t_end
#' @param presence NULL or output of get_presence_df()
#' @return list with intervals (trial_numeric, interval, interval_start,
#'   interval_end, duration), discrete_time (new interval index for each row of
#'   event_data, 0 for seeds), T (intervals per trial) and t_end (per trial).
#' @noRd
build_intervals <- function(event_data, presence = NULL) {
    ed <- event_data
    # legacy discrete time: rank of time among non-zero times within each trial
    ed$legacy_dt <- 0
    nz <- ed$time != 0
    ed$legacy_dt[nz] <- with(ed[nz, ], ave(time, trial_numeric, FUN = function(x) as.numeric(as.factor(x))))
    ed$time_capped <- ifelse(ed$time > ed$t_end, ed$t_end, ed$time)

    base <- unique(ed[ed$time_capped != 0, c("trial_numeric", "time_capped", "legacy_dt")])
    base <- base[order(base$trial_numeric, base$time_capped, base$legacy_dt), ]

    trials <- sort(unique(ed$trial_numeric))
    t_end_trial <- vapply(trials, function(k) max(ed$t_end[ed$trial_numeric == k]), numeric(1))

    if (!is.null(presence)) {
        extra <- do.call(rbind, lapply(trials, function(k) {
            last_cut <- max(base$time_capped[base$trial_numeric == k], 0)
            rows <- ed$trial_numeric == k
            cuts <- unique(c(presence$t_in[rows], presence$t_out[rows]))
            # only cutpoints strictly inside the range where someone can be at risk
            cuts <- cuts[cuts > 0 & cuts < last_cut]
            cuts <- setdiff(cuts, base$time_capped[base$trial_numeric == k])
            if (length(cuts) == 0) {
                return(NULL)
            }
            data.frame(trial_numeric = k, time_capped = sort(cuts), legacy_dt = NA_real_)
        }))
        if (!is.null(extra)) {
            base <- rbind(base, extra)
            base <- base[order(base$trial_numeric, base$time_capped, base$legacy_dt, na.last = TRUE), ]
        }
    }

    base$interval <- with(base, ave(time_capped, trial_numeric, FUN = seq_along))
    base$interval_end <- base$time_capped
    base$interval_start <- with(base, ave(time_capped, trial_numeric, FUN = function(x) c(0, utils::head(x, -1))))
    base$duration <- base$interval_end - base$interval_start
    rownames(base) <- NULL

    # map each row of event_data to its new interval index
    key_base <- paste(base$trial_numeric, base$legacy_dt)
    discrete_time <- rep(0, nrow(ed))
    discrete_time[nz] <- base$interval[match(paste(ed$trial_numeric[nz], ed$legacy_dt[nz]), key_base)]

    T_trial <- vapply(trials, function(k) sum(base$trial_numeric == k), numeric(1))

    list(
        intervals = base[, c("trial_numeric", "interval", "interval_start", "interval_end", "duration")],
        discrete_time = discrete_time,
        T = T_trial,
        t_end = t_end_trial
    )
}

#' default_presence()
#'
#' Presence arrays where everyone is present for the whole observation period.
#' @noRd
default_presence <- function(K, P, T_vec, T_max) {
    entry_idx <- matrix(1L, nrow = K, ncol = P)
    exit_idx <- matrix(as.integer(rep(T_vec, times = P)), nrow = K, ncol = P)
    Pres <- array(1, dim = c(K, T_max, P))
    list(entry_idx = entry_idx, exit_idx = exit_idx, Pres = Pres)
}

#' presence_from_indices()
#'
#' Fills in Pres from entry/exit indices. Pres is 0 outside [entry, exit] within
#' 1..T[k] and left at 1 in padding beyond T[k] (never read by Stan).
#' @noRd
presence_from_indices <- function(entry_idx, exit_idx, T_vec, T_max) {
    K <- nrow(entry_idx)
    P <- ncol(entry_idx)
    Pres <- array(1, dim = c(K, T_max, P))
    for (k in seq_len(K)) {
        steps <- seq_len(T_vec[k])
        for (i in seq_len(P)) {
            absent <- steps < entry_idx[k, i] | steps > exit_idx[k, i]
            if (any(absent)) Pres[k, steps[absent], i] <- 0
        }
    }
    Pres
}

#' presence_indices()
#'
#' Converts t_in/t_out into interval indices and a presence array.
#' @param event_data dataframe with trial_numeric, id_numeric
#' @param presence output of get_presence_df(), row-aligned with event_data
#' @param grid output of build_intervals()
#' @noRd
presence_indices <- function(event_data, presence, grid, K, P, T_max) {
    out <- default_presence(K, P, grid$T, T_max)
    if (is.null(presence)) {
        return(out)
    }
    ints <- grid$intervals
    for (r in seq_len(nrow(event_data))) {
        k <- event_data$trial_numeric[r]
        i <- event_data$id_numeric[r]
        ik <- ints[ints$trial_numeric == k, ]
        T_k <- grid$T[k]
        t_in <- presence$t_in[r]
        t_out <- presence$t_out[r]
        entry <- if (t_in <= 0) 1L else {
            m <- which(ik$interval_start >= t_in)
            if (length(m) == 0) as.integer(T_k + 1) else as.integer(m[1])
        }
        exit <- if (t_out >= grid$t_end[k]) as.integer(T_k) else {
            m <- which(ik$interval_end <= t_out)
            if (length(m) == 0) 0L else as.integer(max(m))
        }
        out$entry_idx[k, i] <- entry
        out$exit_idx[k, i] <- exit
    }
    out$Pres <- presence_from_indices(out$entry_idx, out$exit_idx, grid$T, T_max)
    out
}

#' check_tv_grid()
#'
#' When t_in/t_out are supplied, time-varying inputs must be on the full
#' interval grid (one time value per interval per trial).
#' @noRd
check_tv_grid <- function(df, T_vec, name) {
    if (is.null(df) || !inherits(df, "data.frame") || !"time" %in% names(df)) {
        return(invisible(TRUE))
    }
    trial_numeric <- as.numeric(as.factor(df$trial))
    n_times <- tapply(df$time, trial_numeric, function(x) length(unique(x)))
    expected <- T_vec[as.numeric(names(n_times))]
    bad <- which(n_times != expected)
    if (length(bad) > 0) {
        stop(paste0(
            "\U0001F614 ", name, " has ", paste(n_times[bad], collapse = ", "),
            " time value(s) in trial(s) ", paste(names(n_times)[bad], collapse = ", "),
            ", but there are ", paste(expected[bad], collapse = ", "),
            " intervals once t_in/t_out are included. Entries and exits split inter-event intervals, ",
            "so time-varying inputs must have one value per interval. Use get_intervals(event_data) to see the intervals."
        ), call. = FALSE)
    }
    invisible(TRUE)
}

#' add_default_presence()
#'
#' Fills in entry_idx/exit_idx/Pres for data lists that predate t_in/t_out or
#' come from importers that do not create them.
#' @noRd
add_default_presence <- function(data_list) {
    if (is.null(data_list$entry_idx) || is.null(data_list$exit_idx) || is.null(data_list$Pres)) {
        T_vec <- as.vector(data_list$T)
        d <- default_presence(data_list$K, data_list$P, T_vec, data_list$T_max)
        if (is.null(data_list$entry_idx)) data_list$entry_idx <- d$entry_idx
        if (is.null(data_list$exit_idx)) data_list$exit_idx <- d$exit_idx
        if (is.null(data_list$Pres)) data_list$Pres <- d$Pres
    }
    data_list
}

#' stop_if_presence()
#' @noRd
stop_if_presence <- function(event_data, fn_name) {
    if (inherits(event_data, "data.frame") && has_presence_cols(event_data)) {
        stop(paste0("\U0001F614 ", fn_name, " does not yet support t_in/t_out columns in event_data."), call. = FALSE)
    }
    invisible(TRUE)
}

#' presence_from_nbda()
#'
#' Maps an NBDA presenceMatrix (individuals x acquisition events) onto STbayes
#' intervals. Columns of tied events must agree. The interval after the last
#' acquisition (censoring period up to endTime) uses the last column.
#' @noRd
presence_from_nbda <- function(nbda_object, event_data, data_list) {
    K <- data_list$K
    P <- data_list$P
    T_vec <- as.vector(data_list$T)
    out <- default_presence(K, P, T_vec, data_list$T_max)
    out$has_absence <- FALSE
    pm <- tryCatch(nbda_object@presenceMatrix, error = function(e) NULL)
    if (is.null(pm) || length(pm) == 0 || all(pm == 1)) {
        return(out)
    }
    pm <- as.matrix(pm)
    if (nrow(pm) != P) {
        stop("\U0001F614 presenceMatrix must have one row per individual.")
    }
    T_k <- T_vec[1]
    learners <- nbda_object@orderAcq
    ev_int <- event_data$discrete_time[match(learners, event_data$id)]
    pres_int <- matrix(NA_real_, nrow = P, ncol = T_k)
    for (e in seq_along(learners)) {
        m <- ev_int[e]
        if (m < 1 || e > ncol(pm)) next
        if (all(is.na(pres_int[, m]))) {
            pres_int[, m] <- pm[, e]
        } else if (!identical(as.numeric(pres_int[, m]), as.numeric(pm[, e]))) {
            stop("\U0001F614 presenceMatrix columns of tied acquisition events must be identical.")
        }
    }
    # carry presence forward into intervals without an acquisition column
    for (m in seq_len(T_k)) {
        if (all(is.na(pres_int[, m]))) {
            pres_int[, m] <- if (m == 1) pm[, 1] else pres_int[, m - 1]
        }
    }
    for (i in seq_len(P)) {
        present <- which(pres_int[i, ] == 1)
        if (length(present) == 0) {
            out$entry_idx[1, i] <- as.integer(T_k + 1)
            out$exit_idx[1, i] <- as.integer(T_k)
            next
        }
        if (any(diff(present) != 1)) {
            stop(paste0(
                "\U0001F614 Individual ", i, " leaves and re-enters in presenceMatrix. ",
                "STbayes supports one presence interval per individual."
            ))
        }
        out$entry_idx[1, i] <- as.integer(min(present))
        out$exit_idx[1, i] <- as.integer(max(present))
    }
    learn_int <- event_data$discrete_time[match(seq_len(P), event_data$id_numeric)]
    is_learner <- learn_int > 0 & learn_int <= T_k & seq_len(P) %in% learners
    bad <- which(is_learner & (learn_int < out$entry_idx[1, ] | learn_int > out$exit_idx[1, ]))
    if (length(bad) > 0) {
        stop(paste0("\U0001F614 presenceMatrix marks individual(s) ", paste(bad, collapse = ", "), " absent when they learned."))
    }
    out$Pres <- presence_from_indices(out$entry_idx, out$exit_idx, T_vec, data_list$T_max)
    out$has_absence <- TRUE
    out
}
