presence_events <- function() {
    data.frame(
        trial = 1,
        id = c("A", "B", "C", "D", "E", "F", "G"),
        time = c(0, 2, 5, 9, 11, 11, 8),
        t_end = 10,
        t_in = c(0, 0, 1.5, 3, 0, 4.5, 0),
        t_out = c(6, 10, 10, 10, 7, 10, 8)
    )
}
presence_network <- function(ids = LETTERS[1:7]) {
    pairs <- t(utils::combn(ids, 2))
    data.frame(trial = 1, focal = pairs[, 1], other = pairs[, 2], w = 1)
}

test_that("get_intervals adds entry and exit cutpoints", {
    ints <- get_intervals(presence_events())
    expect_equal(ints$interval_end, c(1.5, 2, 3, 4.5, 5, 6, 7, 8, 9, 10))
    expect_equal(ints$interval_start, c(0, 1.5, 2, 3, 4.5, 5, 6, 7, 8, 9))
    expect_equal(ints$interval, 1:10)
    expect_equal(ints$duration, ints$interval_end - ints$interval_start)
})

test_that("get_intervals without presence matches inter-event intervals", {
    ev <- presence_events()[, c("trial", "id", "time", "t_end")]
    ints <- get_intervals(ev)
    expect_equal(ints$interval_end, c(2, 5, 8, 9, 10))
})

test_that("cutpoints are merged with events and ignored outside the observed range", {
    ev <- data.frame(
        trial = 1, id = c("A", "B", "C"), time = c(1, 3, 4), t_end = 4,
        t_in = c(0, 1, 0), # 1 coincides with an event
        t_out = c(4, 4, 6) # beyond t_end
    )
    ints <- get_intervals(ev)
    expect_equal(ints$interval_end, c(1, 3, 4))
})

test_that("get_intervals matches the D used by import_user_STb", {
    ev <- presence_events()
    dl <- suppressMessages(import_user_STb(ev, presence_network()))
    ints <- get_intervals(ev)
    expect_equal(as.vector(dl$D[1, ]), ints$duration)
    expect_equal(as.vector(dl$T), nrow(ints))
})

test_that("presence indices, Pres and masked Z are correct", {
    ev <- presence_events()
    dl <- suppressMessages(import_user_STb(ev, presence_network()))
    idn <- function(x) match(x, LETTERS[1:7])
    # intervals: (0,1.5] (1.5,2] (2,3] (3,4.5] (4.5,5] (5,6] (6,7] (7,8] (8,9] (9,10]
    expect_equal(dl$entry_idx[1, idn(c("A", "C", "D", "F"))], c(1L, 2L, 4L, 5L))
    expect_equal(dl$exit_idx[1, idn(c("A", "B", "E", "G"))], c(6L, 10L, 7L, 8L))
    expect_equal(dl$Pres[1, , idn("D")], c(0, 0, 0, rep(1, 7)))
    # seed A is informed but leaves at 6: no social information afterwards
    expect_equal(dl$Z[1, , idn("A")], c(rep(1, 6), rep(0, 4)))
    expect_equal(dl$Zn[1, , idn("A")], c(rep(1, 6), rep(0, 4)))
    # B learns at 2 (interval 2) and is informed from interval 3
    expect_equal(dl$t[1, idn("B")], 2)
    expect_equal(dl$Z[1, , idn("B")], c(0, 0, rep(1, 8)))
})

test_that("missing or NA presence values default to the full observation period", {
    ev <- presence_events()
    ev$t_in <- NA
    ev$t_out <- NULL
    dl_na <- suppressMessages(import_user_STb(ev, presence_network()))
    ev0 <- ev[, c("trial", "id", "time", "t_end")]
    dl_0 <- suppressMessages(import_user_STb(ev0, presence_network()))
    for (nm in names(dl_0)) expect_identical(dl_na[[nm]], dl_0[[nm]], label = nm)
})

test_that("presence validation errors are informative", {
    net <- presence_network()
    ev <- presence_events()
    bad <- ev
    bad$t_in[2] <- 2 # learns at entry
    expect_error(suppressMessages(import_user_STb(bad, net)), "enter before they learn")
    bad <- ev
    bad$t_out[3] <- 4 # learns at 5 after leaving
    expect_error(suppressMessages(import_user_STb(bad, net)), "cannot learn after they leave")
    bad <- ev
    bad$t_in[5] <- 8
    bad$t_out[5] <- 8
    expect_error(suppressMessages(import_user_STb(bad, net)), "t_in must be smaller than t_out")
    bad <- ev
    bad$t_in[6] <- 10
    bad$t_out[6] <- 12
    expect_error(suppressMessages(import_user_STb(bad, net)), "smaller than t_end")
    bad <- ev
    bad$t_in[3] <- 1.5
    expect_error(get_intervals(bad, high_res = TRUE), "whole numbers")
})

test_that("time-varying inputs must be on the full interval grid when presence is supplied", {
    ev <- presence_events()
    net <- presence_network()
    # ILV_tv on the 5 inter-event intervals, but there are 10 intervals
    ILV_tv <- expand.grid(trial = 1, id = LETTERS[1:7], time = 1:5)
    ILV_tv$x <- rnorm(nrow(ILV_tv))
    expect_error(
        suppressMessages(import_user_STb(ev, net, ILV_tv = ILV_tv, ILVi = "x")),
        "get_intervals"
    )
    ILV_tv <- expand.grid(trial = 1, id = LETTERS[1:7], time = 1:10)
    ILV_tv$x <- rnorm(nrow(ILV_tv))
    dl <- suppressMessages(import_user_STb(ev, net, ILV_tv = ILV_tv, ILVi = "x"))
    expect_equal(dim(dl$ILV_x), c(1, 10, 7))

    dyn_net <- do.call(rbind, lapply(1:5, function(t) transform(net, time = t)))
    expect_error(suppressMessages(import_user_STb(ev, dyn_net)), "get_intervals")
    dyn_net <- do.call(rbind, lapply(1:10, function(t) transform(net, time = t)))
    dl <- suppressMessages(import_user_STb(ev, dyn_net))
    expect_equal(dim(dl$A), c(1, 1, 10, 7, 7))

    tw <- expand.grid(trial = 1, id = LETTERS[1:7], time = 1:5)
    tw$t_weight <- 1
    expect_error(suppressMessages(import_user_STb(ev, net, t_weights = tw)), "get_intervals")
})

test_that("importers without presence support stop clearly", {
    expect_error(
        suppressMessages(import_user_STb2(presence_events(), presence_network())),
        "does not yet support t_in/t_out"
    )
})

test_that("fit_STb helper fills default presence for older data lists", {
    dl <- suppressMessages(import_user_STb(
        presence_events()[, c("trial", "id", "time", "t_end")], presence_network()
    ))
    old <- dl
    old$entry_idx <- old$exit_idx <- old$Pres <- NULL
    filled <- add_default_presence(old)
    expect_identical(filled$entry_idx, dl$entry_idx)
    expect_identical(filled$exit_idx, dl$exit_idx)
    expect_identical(filled$Pres, dl$Pres)
})

test_that("NBDA presenceMatrix maps onto intervals", {
    skip_if_not_installed("NBDA")
    adj <- matrix(1, 5, 5)
    diag(adj) <- 0
    dim(adj) <- c(5, 5, 1)
    pm <- matrix(1, 5, 3)
    pm[1, 1] <- 0 # individual 1 enters after the first event
    pm[5, 3] <- 0 # individual 5 leaves before the last event
    nb <- suppressMessages(NBDA::nbdaData("x",
        assMatrix = adj, orderAcq = c(2, 3, 4),
        timeAcq = c(1, 3, 5), endTime = 6, presenceMatrix = pm
    ))
    dl <- suppressMessages(import_NBDA_STb(nb, network_names = "assoc"))
    # intervals: (0,1] (1,3] (3,5] (5,6]
    expect_equal(dl$entry_idx[1, ], c(2L, 1L, 1L, 1L, 1L))
    expect_equal(dl$exit_idx[1, ], c(4L, 4L, 4L, 4L, 2L))
    expect_equal(dl$Pres[1, , 5], c(1, 1, 0, 0))

    pm_gap <- matrix(1, 5, 3)
    pm_gap[1, 2] <- 0
    nb_gap <- suppressMessages(NBDA::nbdaData("x",
        assMatrix = adj, orderAcq = c(2, 3, 4),
        timeAcq = c(1, 3, 5), endTime = 6, presenceMatrix = pm_gap
    ))
    expect_error(suppressMessages(import_NBDA_STb(nb_gap, network_names = "assoc")), "re-enters")
})

test_that("OADA risk set uses knowledge state, not transmission-weighted Z", {
    ev <- presence_events()
    ints <- get_intervals(ev)
    tw <- expand.grid(trial = 1, id = ev$id, time = ints$interval, stringsAsFactors = FALSE)
    tw$t_weight <- 2.5
    dl <- suppressMessages(import_user_STb(ev, presence_network(), t_weights = tw))
    # Z carries the weights, Zn stays 0/1
    expect_true(max(dl$Z) == 2.5)
    expect_true(all(dl$Zn %in% c(0, 1)))
    code <- suppressMessages(generate_STb_model(dl, data_type = "order"))
    expect_false(grepl("1-Z[trial]", code, fixed = TRUE))
    expect_equal(lengths(regmatches(code, gregexpr(
        "j_lambda * (Pres[trial][learn_time, j] - Zn[trial][learn_time, j])",
        code,
        fixed = TRUE
    ))), 2)
})

test_that("models with presence compile", {
    skip_on_cran()
    dl <- suppressMessages(import_user_STb(presence_events(), presence_network()))
    for (dt in c("continuous_time", "discrete_time", "order")) {
        for (tf in c("standard", "freqdep_f", "freqdep_k")) {
            stan_code <- suppressMessages(generate_STb_model(dl, data_type = dt, transmission_func = tf))
            tmp_stan_path <- cmdstanr::write_stan_file(stan_code)
            expect_error(
                cmdstanr::cmdstan_model(tmp_stan_path, compile = TRUE),
                regexp = NA
            )
        }
    }
})
