#' Import user data
#'
#' First step of analysis pipeline: create STbayes data object from user
#' supplied data to be used for generating and fitting models.
#'
#' @param event_data dataframe with columns id, trial, time, t_end. Times are
#' measured from the start of the observation period, which is time 0, and
#' t_end is the end of the observation period. `time = 0` marks a demonstrator
#' (already informed when observation began; not a learning event), `time > t_end`
#' marks an individual that did not learn (right-censored; recoded to t_end + 1).
#' The distinct learning times t_1 < t_2 < ... define the intervals (0, t_1],
#' (t_1, t_2], ..., plus (t_M, t_end] if any individual is censored and the last
#' learning time is before t_end (see [get_intervals()]). The optional columns
#' t_in and t_out give the times at which each individual enters and leaves the
#' population (e.g. births and deaths), on the same scale as time and t_end.
#' Each individual is
#' present during (t_in, t_out], and a learner must have t_in < time <= t_out.
#' Individuals only contribute to the likelihood, the social information of
#' others, and the OADA risk set while present. Individuals who leave before
#' learning are censored at t_out. If the columns are absent (or NA for an
#' individual), the individual is assumed present during (0, t_end]. Entries and exits split inter-event intervals,
#' so dynamic networks, ILV_tv and t_weights must then be supplied for every
#' interval returned by [get_intervals()].
#' @param networks Either a dataframe, a bisonr/STRAND fit, a posterior-draw
#' array, or a list of bisonr/STRAND fits or posterior-draw arrays. If
#' dataframe: with columns trial, focal, other, and one or more columns of edge
#' weights named descriptively. Edge weights describe the influence that other
#' has on focal. Optionally an integer time column can be provided for dynamic
#' network analysis, although networks must be provided for each inter-event
#' interval. If array: user-supplied posterior draws must be on the logit scale.
#' Arrays must have named dimensions of either ```[draw, focal_ID, other_ID]```,
#' ```[trial, draw, focal_ID, other_ID]``` or ```[trial, time, draw, focal_ID, other_ID]```,
#' depending on the level of detail users have regarding the networks. If trial
#' or time is not provided, the same network is used for all trials and/or times respectively.
#' To create a multi-network NBDA with posterior arrays, provide a list of arrays, one for each network.
#' @param network_type "undirected" or "directed".
#' @param ILV_c optional dataframe with columns id, and any constant
#' individual-level variables. Variables can be binary, categorical or continuous.
#' Categorical variables must be factors.
#' @param ILV_tv optional dataframe with columns trial, id, time and any
#' time-varying variables. Variable values should summarize the variable for
#' each interval: rows with `time = m` summarize interval m (see [get_intervals()]).
#' @param ILVi Optional character vector of column names from ILV metadata to be
#' considered when estimating intrinsic rate. If not specified, all ILV are
#' applied to both.
#' @param ILVs Optional character vector of column names from ILV metadata to be
#'  considered when estimating social transmission rate. If not specified,
#'  all ILV are applied to both.
#' @param ILVm Optional character vector of column names from ILV metadata to be
#' considered in a multiplicative model.
#' @param t_weights Optional dataframe with columns trial, id, time and t_weight.
#' Transmission rates represent rates of production/relevant cues per interval:
#' rows with `time = m` give the rate during interval m (see [get_intervals()]).
#' @param high_res Boolean indicating whether or not user is providing networks
#' and transmission weights per period duration=1
#'
#' @return A list object containing properly formatted data to run social transmission models.
#' @importFrom Rcpp evalCpp
#' @importFrom stats qlogis median cov aggregate
#' @export
#'
#' @examples
#' # very mock data
#' event_data <- data.frame(
#'     trial = rep(1:2, each = 3),
#'     id = LETTERS[1:6],
#'     time = c(0, 1, 2, 0, 1, 4),
#'     t_end = c(3, 3, 3, 4, 4, 4)
#' )
#' networks <- data.frame(
#'     trial = rep(1:2, each = 3),
#'     focal = c("A", "A", "B", "D", "D", "E"),
#'     other = c("B", "C", "C", "E", "F", "F"),
#'     kin = c(1, 0, 1, 0, 1, 1),
#'     inverse_distance = c(0, 1, .5, .25, .1, 0)
#' )
#' ILV_c <- data.frame(
#'     id = LETTERS[1:6],
#'     age = c(-1, -2, 0, 1, 2, 0), # continuous variables should be normalized
#'     sex = c(0, 1, 1, 0, 1, 0), # Factor ILVs must be input as numeric
#'     weight = c(0.5, .25, .3, 0, -.2, -.4)
#' )
#' # A and D are demonstrators (time = 0), so they do not create intervals.
#' # Each trial has 2 intervals: (0, t_1] and (t_1, t_2]
#' get_intervals(event_data)
#' ILV_tv <- data.frame(
#'     trial = rep(1:2, each = 6),
#'     id = rep(LETTERS[1:6], each = 2),
#'     # time = 1 is interval (0, t_1], time = 2 is interval (t_1, t_2]
#'     time = rep(1:2, times = 6),
#'     # each value summarizes the variable over that interval
#'     dist_from_task = rnorm(12)
#' )
#' t_weights <- data.frame(
#'     trial = rep(1:2, each = 6),
#'     id = rep(LETTERS[1:6], each = 2),
#'     time = rep(1:2, times = 6),
#'     t_weight = exp(rnorm(12))
#' )
#' imported_data <- import_user_STb(
#'     event_data = event_data,
#'     networks = networks,
#'     ILV_c = ILV_c,
#'     ILV_tv = ILV_tv,
#'     # Use 'age' and time-varying ILV 'dist_from_task' for asocial learning
#'     ILVi = c("age", "dist_from_task"),
#'     # Use only 'sex' for social learning
#'     ILVs = c("sex"),
#'     # Use weight for multiplicative effect on asocial and social learning
#'     ILVm = c("weight")
#' )
import_user_STb <- function(event_data,
                            networks,
                            network_type = c("undirected", "directed"),
                            ILV_c = NULL,
                            ILV_tv = NULL,
                            ILVi = NULL,
                            ILVs = NULL,
                            ILVm = NULL,
                            t_weights = NULL,
                            high_res = FALSE) {
    if (inherits(event_data, "data.frame")) {
        check_required_cols(event_data, required_cols = c("id", "trial", "time", "t_end"), df_name = "event_data")
        event_data <- standardize_nonlearner_times(event_data)
    } else {
        stop("\U0001F614 Please feed me a dataframe for the event_data argument.")
    }

    if (inherits(networks, "data.frame")) {
        networks <- check_network_colnames(networks)
        check_required_cols(networks, required_cols = c("trial", "focal", "other"), df_name = "networks")
    }

    # other warnings
    if (inherits(networks, "data.frame")) {
        message("User supplied edge weights as point estimates \U0001F4CD")
        is_distribution <- FALSE
    } else if (inherits(networks, "bison_model") || inherits(networks, "STRAND Results Object") || inherits(networks, "array")) {
        message("User supplied edge weights as posterior distributions \U0001F308")
        networks <- list(networks)
        is_distribution <- TRUE
    } else if (is.list(networks) && all(sapply(networks, function(x) inherits(x, "bison_model") || inherits(x, "STRAND Results Object") || inherits(x, "array")))) {
        message("User supplied a list of Bayesian network fits [\U0001F308 , \U0001F308] ")
        is_distribution <- TRUE
    } else {
        stop("\U0001F614 For the networks argument, please provide i) a dataframe of edgeweights (point estimates), ii) an array of posterior draws with named structure, iii) a bisonR/STRAND model fit, or iv) a list of fits or arrays.")
    }

    if (all(is.null(ILVi), is.null(ILVs), is.null(ILVm)) & (!is.null(ILV_c) | !is.null(ILV_tv))) {
        message("\U0001F914 You have provided ILVs, yet did not specify whether they should be additive or multiplicative (missing arguments ILVi, ILVs, ILVm). They will not be included in the model.")
    }

    check_trials(event_data, networks, ILV_tv, t_weights)
    id_check <- standardize_ids(networks, event_data, ILV_c, ILV_tv, t_weights)
    if (inherits(networks, "data.frame")) {
        networks$focal <- id_check$id_map$id_numeric[match(as.character(networks$focal), id_check$id_map$id)]
        networks$other <- id_check$id_map$id_numeric[match(as.character(networks$other), id_check$id_map$id)]
    }
    event_data <- id_check$event_data
    ILV_c <- id_check$ILV_c
    ILV_tv <- id_check$ILV_tv
    t_weights <- id_check$t_weights

    network_type <- match.arg(network_type)


    #### event_data ####
    # event_data should be in format id, trial, time, t_end
    # if time==0, assume to be trained demonstrator, if time>t_end, assume to be censored
    # create numeric variables in case user has supplied strings
    event_data$trial_numeric <- as.numeric(as.factor(event_data$trial))
    # order in case user has not, assign indexes per trial
    event_data <- event_data[order(event_data$trial_numeric, event_data$time), ]

    event_data$index <- with(event_data, ave(trial_numeric, trial_numeric, FUN = seq_along))

    # optional presence windows (t_in, t_out); NULL if not supplied
    presence <- get_presence_df(event_data)
    if (!is.null(presence)) {
        check_presence(event_data, presence, high_res = high_res)
        message("\U0001F41D Presence windows (t_in/t_out) supplied: individuals only count while present. Entries and exits add interval cutpoints, see get_intervals().")
    }

    # build interval grid (events + entries/exits) and discrete time
    # (discrete_time is 0 if ID was a demo/seed)
    interval_grid <- build_intervals(event_data, presence)
    event_data$discrete_time <- interval_grid$discrete_time

    # not using these now but just in case..
    event_data$tie <- with(event_data, ave(time, interaction(trial_numeric, time), FUN = function(x) length(x) > 1))
    event_data$seed <- ifelse(event_data$time == 0, 1, 0)

    # summarize censored/uncensored for each trial
    event_data$censored <- ifelse(event_data$time <= event_data$t_end, 0, 1)
    N_data <- do.call(rbind, lapply(split(event_data, event_data$trial_numeric), function(df) {
        data.frame(
            trial_numeric = unique(df$trial_numeric),
            num_uncensored = nrow(df) - sum(df$censored),
            num_censored = sum(df$censored),
            max_periods = interval_grid$T[unique(df$trial_numeric)]
        )
    }))

    # create matrix of where rows = trial and columns = discrete_time, and values = duration
    D_data <- data.frame(
        trial_numeric = interval_grid$intervals$trial_numeric,
        time = interval_grid$intervals$interval_end,
        discrete_time = interval_grid$intervals$interval,
        duration = interval_grid$intervals$duration
    )

    # with presence windows, time-varying inputs must be on the full interval grid
    if (!is.null(presence) && !high_res) {
        if (inherits(networks, "data.frame")) check_tv_grid(networks, interval_grid$T, "networks")
        check_tv_grid(ILV_tv, interval_grid$T, "ILV_tv")
        check_tv_grid(t_weights, interval_grid$T, "t_weights")
    }
    # multiply the networks and transmission weights
    if (high_res) {
        message("\u26A0\uFE0F I will pre-process high-res data for standard transmission models. For complex transmission, please use import_user_STb2().")
        full_networks <- grid_networks(event_data, networks)
        networks_processed <- process_networks_x_weights_hires(event_data, t_weights, full_networks, D_data)
        networks <- networks_processed
    }

    D_data <- D_data[, !(names(D_data) %in% "time")]

    # pivot wider
    D_data_real <- with(D_data, tapply(duration, list(trial_numeric, discrete_time), FUN = max, default = 0))
    D_data_int <- with(D_data, tapply(duration, list(trial_numeric, as.integer(discrete_time)), FUN = max, default = 0))
    dim(D_data_int) <- dim(D_data_real)
    dimnames(D_data_real) <- NULL
    dimnames(D_data_int) <- NULL

    # create a matrix where rows are trial_numeric, columns are id_numeric, and values are discrete_time
    t_data <- with(event_data, tapply(discrete_time, list(trial_numeric, id_numeric), FUN = max, default = -1))
    # create a matrix where rows are trial_numeric, columns are id_numeric, and values are actual time measurements
    time_data <- with(event_data, tapply(time, list(trial_numeric, id_numeric), FUN = max, default = -1))
    # gets the end of obs period of each trial
    time_max <- with(event_data, tapply(t_end, list(trial_numeric), FUN = max, default = -1))

    # create a matrix where rows are trial_numeric, columns are N + N_c, and values are id_numeric
    # values are then left aligned such that individuals who were in each trial will appear in the first indices
    # i know this is a really weird way of doing a ragged list, in case there are differing numbers of individuals in each trial... but should work fine
    id_data <- with(event_data, tapply(id_numeric, list(trial_numeric, index), FUN = max, default = NA))
    id_data <- t(apply(id_data, 1, function(row) c(stats::na.omit(row), rep(-1, sum(is.na(row))))))

    data_list <- list(
        K = length(unique(event_data$trial_numeric)),
        P = length(unique(event_data$id_numeric)),
        N = structure(N_data$num_uncensored, dim = length(N_data$num_uncensored)),
        N_c = structure(N_data$num_censored, dim = length(N_data$num_censored)),
        T = structure(N_data$max_periods, dim = length(N_data$max_periods)),
        t = t_data,
        T_max = max(N_data$max_periods),
        time = time_data,
        time_max = time_max,
        Q = max(event_data$index),
        D = D_data_real,
        D_int = D_data_int,
        ind_id = id_data,
        Zn = create_Z_matrix(event_data, high_res),
        Z = create_Z_matrix(event_data, high_res),
        high_res = high_res,
        directed = if (network_type == "directed") T else F
    )

    # create attribute for returned object
    attr(data_list, "df_event_data") <- event_data

    dim(data_list$D) <- c(data_list$K, data_list$T_max)
    dim(data_list$D_int) <- c(data_list$K, data_list$T_max)

    if (!is.null(t_weights) & !high_res) {
        data_list$W <- create_W_matrix(t_weights, data_list$T_max)
        if (!all(dim(data_list$Z) == dim(data_list$W))) {
            stop(paste0(
                "Dimensions of Z (",
                paste(dim(data_list$Z), collapse = ","),
                ") do not match W (",
                paste(dim(data_list$W), collapse = ","), "). Check that the number of timesteps are equivalent between event_data and t_weights."
            ))
        }
        data_list$Z <- data_list$Z * data_list$W
        # data_list$Z <- data_list$W
    }

    # presence: interval indices of entry/exit and presence mask. Absent
    # individuals provide no social information (Z, Zn set to 0).
    pres <- presence_indices(event_data, presence, interval_grid, data_list$K, data_list$P, data_list$T_max)
    data_list$entry_idx <- pres$entry_idx
    data_list$exit_idx <- pres$exit_idx
    data_list$Pres <- pres$Pres
    if (!is.null(presence)) {
        data_list$Z <- data_list$Z * data_list$Pres
        data_list$Zn <- data_list$Zn * data_list$Pres
    }

    # create attribute for returned object
    attr(data_list, "df_t_weights") <- t_weights

    # ILV processing BEGINS HERE
    ILV_datatypes <- c()
    ILV_names <- c()
    ILV_n_levels <- c()
    ILV_timevarying <- c()
    #### Constant ILV ####
    if (!is.null(ILV_c)) {
        message("Constant ILV supplied.")
        # ILV_c$id_numeric <- as.numeric(as.factor(ILV_c$id))
        # order in case user has not
        ILV_c <- ILV_c[order(ILV_c$id_numeric), ]
        rownames(ILV_c) <- NULL

        # get column names
        exclude_cols <- c("id", "id_numeric")
        ILV_cols <- setdiff(names(ILV_c), exclude_cols)
        ILV_names <- append(ILV_names, ILV_cols)
        # loop through each ILV_c column and add to datalist
        for (col in ILV_cols) {
            # get datatype
            datatype <- detect_ILV_datatype(ILV_c[[col]])
            ILV_datatypes[[paste0("ILV_", col)]] <- datatype
            # note that its constant
            ILV_timevarying[[paste0("ILV_", col)]] <- FALSE
            # get number of unique levels
            if (datatype != "continuous") {
                ILV_c[[col]] <- as.numeric(as.factor(ILV_c[[col]]))
                n_levels <- length(unique(ILV_c[[col]]))
                ILV_n_levels[[paste0("ILV_", col)]] <- n_levels
                data_list[[paste0("ILV_", col)]] <- generate_X_matrix(ILV_c[[col]], col, n_levels)
            } else {
                data_list[[paste0("ILV_", col)]] <- ILV_c[[col]]
            }
        }
    }

    attr(data_list, "df_ILV_c") <- ILV_c

    #### Time-varying ILV ####
    if (!is.null(ILV_tv)) {
        message("Time-varying ILV supplied.")

        ILV_tv$trial_numeric <- as.numeric(as.factor(ILV_tv$trial))
        ILV_tv$id_numeric <- as.numeric(as.factor(ILV_tv$id))

        # assign discrete time index per trial
        ILV_tv$discrete_time <- with(
            ILV_tv, ave(time, trial_numeric, FUN = function(x) as.numeric(as.factor(x)))
        )

        rownames(ILV_tv) <- NULL

        exclude_cols <- c("id", "id_numeric", "time", "discrete_time", "trial", "trial_numeric")
        ILV_cols <- setdiff(names(ILV_tv), exclude_cols)
        ILV_names <- append(ILV_names, ILV_cols)

        N_trials <- max(ILV_tv$trial_numeric)
        P <- max(ILV_tv$id_numeric)
        T_max <- max(ILV_tv$discrete_time)

        # create attribute for returned object
        attr(data_list, "df_ILV_tv") <- ILV_tv

        for (col in ILV_cols) {
            datatype <- detect_ILV_datatype(ILV_tv[[col]])
            ILV_datatypes[[paste0("ILV_", col)]] <- datatype
            ILV_timevarying[[paste0("ILV_", col)]] <- TRUE

            if (datatype == "continuous") {
                mat <- array(0, dim = c(N_trials, T_max, P))
                for (i in seq_len(nrow(ILV_tv))) {
                    tr <- ILV_tv$trial_numeric[i]
                    t <- ILV_tv$discrete_time[i]
                    id <- ILV_tv$id_numeric[i]
                    mat[tr, t, id] <- ILV_tv[[col]][i]
                }
                data_list[[paste0("ILV_", col)]] <- mat
            } else {
                ILV_tv[[col]] <- as.numeric(as.factor(ILV_tv[[col]]))
                n_levels <- length(unique(ILV_tv[[col]]))
                ILV_n_levels[[paste0("ILV_", col)]] <- n_levels
                X_array <- array(0, dim = c(N_trials, T_max, P, n_levels - 1)) # one level dropped

                # split by trial and timestep (each group is a data.frame)
                split_groups <- split(ILV_tv, list(ILV_tv$trial_numeric, ILV_tv$discrete_time), drop = TRUE)

                for (g in split_groups) {
                    # arrange by id_numeric
                    g <- g[order(g$id_numeric), ]
                    # get trials and times
                    tr <- unique(g$trial_numeric)
                    t <- unique(g$discrete_time)
                    # create x matrix
                    X_t <- generate_X_matrix(ilv_vector = g[[col]], ilv_name = col, n_levels = n_levels)

                    if (ncol(X_t) == 0) next
                    ids <- g$id_numeric
                    for (l in seq_len(ncol(X_t))) {
                        X_array[tr, t, ids, l] <- X_t[, l]
                    }
                }
                # store in data_list
                data_list[[paste0("ILV_", col)]] <- X_array
            }
        }
    }
    # write names
    if (!is.null(ILV_c) | !is.null(ILV_tv)) {
        if (is.null(ILVi)) {
            data_list$ILVi_names <- "ILVabsent"
        } else {
            data_list$ILVi_names <- as.character(ILVi)
        }
        if (is.null(ILVs)) {
            data_list$ILVs_names <- "ILVabsent"
        } else {
            data_list$ILVs_names <- as.character(ILVs)
        }
        if (is.null(ILVm)) {
            data_list$ILVm_names <- "ILVabsent"
        } else {
            data_list$ILVm_names <- as.character(ILVm)
        }
        # write datatypes
        data_list$ILV_datatypes <- ILV_datatypes
        # write n_levels
        data_list$ILV_n_levels <- ILV_n_levels
        # write tv boolean
        data_list$ILV_timevarying <- ILV_timevarying
    } else {
        message("No ILV supplied.")
        data_list$ILVi_names <- "ILVabsent"
        data_list$ILVs_names <- "ILVabsent"
        data_list$ILVm_names <- "ILVabsent"
    }

    #### NETWORKS ####
    if (!is_distribution) {
        if (data_list$P != length(unique(c(networks$focal, networks$other)))) {
            stop("\U0001F614 Networks and event data do not contain the same number of unique individuals. If individuals did not experience an event, please include them with column time = t_end+1.")
        }
        if (data_list$K != length(unique(networks$trial))) {
            stop("\U0001F614 Networks do not contain the same number of trials as the event data.")
        }
        is_dynamic <- "time" %in% names(networks)
        if (!is_dynamic) {
            message("User input indicates static network(s). If dynamic, include 'time' column.")
            networks$time <- 1
        }
        exclude_cols <- c("trial", "time", "focal", "other", "focal_numeric", "other_numeric", "trial_numeric", "discrete_time")
        network_cols <- setdiff(names(networks), exclude_cols)

        temp_names <- data.frame(
            name = sort(unique(c(networks$focal, networks$other))),
            numeric = seq_along(sort(unique(c(networks$focal, networks$other))))
        )
        networks$focal_numeric <- temp_names$numeric[match(networks$focal, temp_names$name)]
        networks$other_numeric <- temp_names$numeric[match(networks$other, temp_names$name)]
        networks$trial_numeric <- as.numeric(as.factor(networks$trial))

        networks$discrete_time <- with(networks, ave(time, trial_numeric, FUN = function(x) as.numeric(as.factor(x))))

        # create attribute for returned object
        attr(data_list, "df_networks") <- networks

        # Undirected networks are always symmetrized. fill_array mirrors
        # non-destructively (max), so this is idempotent on truly symmetric
        # input and correctly recovers a one-directionally stored edge list.
        symmetrize <- (network_type == "undirected")
        max_timesteps <- max(data_list$T)

        dims <- c(length(network_cols), data_list$K, max_timesteps, data_list$P, data_list$P)
        A_array <- array(0, dim = dims)

        # flatten
        A_flat <- as.numeric(aperm(A_array, c(1, 2, 3, 4, 5)))
        # for undirected networks, also assemble a directed (non-mirrored) copy
        # so we can warn when the user-supplied edges are actually asymmetric.
        A_flat_raw <- if (symmetrize) numeric(length(A_flat)) else NULL

        # fill in-place
        for (n in seq_along(network_cols)) {
            column <- network_cols[n]
            for (k in 1:data_list$K) {
                temp_df <- networks[networks$trial_numeric == k, ]
                focal <- temp_df$focal_numeric
                other <- temp_df$other_numeric
                time <- temp_df$discrete_time
                value <- temp_df[[column]]

                fill_array(
                    A_flat, dims,
                    focal, other, time, value,
                    n - 1, k - 1,
                    symmetrize
                )
                if (symmetrize) {
                    fill_array(
                        A_flat_raw, dims,
                        focal, other, time, value,
                        n - 1, k - 1,
                        FALSE
                    )
                }
            }
        }

        # reshape after all fill_array calls
        A_array <- aperm(array(A_flat, dim = dims), c(1, 2, 3, 4, 5))

        # warn (once per network column) if an undirected network was supplied
        # with asymmetric edges, e.g. stored in only one direction
        if (symmetrize) {
            A_array_raw <- aperm(array(A_flat_raw, dim = dims), c(1, 2, 3, 4, 5))
            for (n in seq_along(network_cols)) {
                asymmetric <- FALSE
                for (k in 1:data_list$K) {
                    for (t in 1:max_timesteps) {
                        slice <- matrix(A_array_raw[n, k, t, , ], data_list$P, data_list$P)
                        if (!isTRUE(all.equal(slice, t(slice), check.attributes = FALSE))) {
                            asymmetric <- TRUE
                            break
                        }
                    }
                    if (asymmetric) break
                }
                if (asymmetric) {
                    message(sprintf(
                        "⚠️ Undirected network '%s' was supplied with asymmetric edge weights. This network will be made symmetrical, please ensure this network is intended to be undirected.",
                        network_cols[n]
                    ))
                }
            }
        }

        # replicate across time for static networks
        if (!is_dynamic) {
            for (n in seq_along(network_cols)) {
                for (k in 1:data_list$K) {
                    A_array[n, k, , , ] <- A_array[n, k, rep(1, dim(A_array)[3]), , ]
                }
            }
        }

        # zero out diagonals
        for (n in seq_along(network_cols)) {
            for (k in 1:data_list$K) {
                for (t in 1:max(data_list$T)) {
                    diag(A_array[n, k, t, , ]) <- 0
                }
            }
        }
        if (min(A_array) < 0) stop("\U0001F614 Edgeweights below zero detected. Rescale so that 0 = no connection.")
        data_list$A <- A_array
        data_list$network_names <- network_cols
        data_list$N_networks <- length(network_cols)
    }
    # IF DISTRIBUTION
    else {
        is_array_net <- vapply(networks, inherits, logical(1), what = "array")
        is_external_net <- vapply(
            networks,
            function(x) inherits(x, "bison_model") || inherits(x, "STRAND Results Object"),
            logical(1)
        )
        if (any(is_array_net) && any(is_external_net)) {
            stop("\U0001F614 Please do not mix user-supplied posterior arrays with bisonR/STRAND fits in the same multi-network model.")
        }

        N_networks <- length(networks)
        data_list$focal_ID <- c()
        data_list$other_ID <- c()

        data_list$network_is_distribution <- TRUE

        edge_mu_list <- list()
        edge_L_list <- list()
        edge_set_count <- 0L
        N_dyad <- NULL

        edge_set_idx <- array(
            NA_integer_,
            dim = c(N_networks, data_list$K, data_list$T_max)
        )

        add_edge_set <- function(edges) {
            if (is.null(N_dyad)) {
                N_dyad <<- ncol(edges)
            } else if (ncol(edges) != N_dyad) {
                stop("\U0001F614 All posterior network inputs must contain the same number of dyads.")
            }

            edge_set_count <<- edge_set_count + 1L

            mu <- colMeans(edges)
            edge_mu_list[[edge_set_count]] <<- mu

            centered <- sweep(edges, 2, mu)
            svd_result <- svd(centered, nu = 0)
            keep <- svd_result$d > max(svd_result$d) * 1e-10
            d_scaled <- svd_result$d[keep] / sqrt(nrow(edges) - 1)
            L <- svd_result$v[, keep, drop = FALSE] %*% diag(d_scaled, nrow = length(d_scaled))
            edge_L_list[[edge_set_count]] <<- L

            edge_set_count
        }

        for (i in 1:N_networks) {
            net_obj <- networks[[i]]

            if (inherits(net_obj, "array")) {
                validate_posterior_array(
                    net_obj = net_obj,
                    network_index = i,
                    K = data_list$K,
                    T_max = data_list$T_max,
                    P = data_list$P
                )

                if (i == 1) {
                    dyads <- get_full_dyad_ids(data_list$P)
                    data_list$focal_ID <- dyads$focal_ID
                    data_list$other_ID <- dyads$other_ID
                }

                nd <- length(dim(net_obj))

                if (nd == 3) {
                    edges <- array_to_edge_matrix(net_obj)
                    edge_set <- add_edge_set(edges)

                    edge_set_idx[i, , ] <- edge_set
                } else if (nd == 4) {
                    for (trial in 1:data_list$K) {
                        edges <- array_to_edge_matrix(net_obj, trial = trial)
                        edge_set <- add_edge_set(edges)

                        edge_set_idx[i, trial, ] <- edge_set
                    }
                } else if (nd == 5) {
                    for (trial in 1:data_list$K) {
                        for (time in 1:data_list$T_max) {
                            edges <- array_to_edge_matrix(net_obj, trial = trial, time = time)
                            edge_set <- add_edge_set(edges)

                            edge_set_idx[i, trial, time] <- edge_set
                        }
                    }
                }
            } else if (inherits(net_obj, "bison_model") || inherits(net_obj, "STRAND Results Object")) {
                ext <- get_external_edges(net_obj)
                edges <- ext$edges

                if (i == 1) {
                    data_list$focal_ID <- ext$focal_ID
                    data_list$other_ID <- ext$other_ID
                }

                edge_set <- add_edge_set(edges)
                edge_set_idx[i, , ] <- edge_set
            } else {
                stop("\U0001F614 Unrecognized network object.")
            }
        }

        logit_edge_mu <- do.call(rbind, edge_mu_list)

        edge_rank <- max(vapply(edge_L_list, ncol, integer(1)))

        edge_L <- array(0, dim = c(edge_set_count, N_dyad, edge_rank))
        for (edge_set in 1:edge_set_count) {
            L_i <- edge_L_list[[edge_set]]
            edge_L[edge_set, , seq_len(ncol(L_i))] <- L_i
        }

        data_list$logit_edge_mu <- logit_edge_mu
        data_list$edge_L <- edge_L
        data_list$edge_rank <- edge_rank
        data_list$edge_set_idx <- edge_set_idx
        data_list$N_edge_sets <- edge_set_count
        data_list$N_dyad <- N_dyad
        data_list$network_names <- paste0("net", seq_len(N_networks))
        data_list$N_networks <- N_networks
    }

    ## Final sanity check and return ##
    dl_sanity_check(data_list = data_list)
    return(data_list)
}
