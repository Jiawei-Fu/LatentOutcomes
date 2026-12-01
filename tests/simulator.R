# Public generator contracts and fixtures frozen from the published simulation
# generators (sd5_generate and sct_generate; seed 260408681, n = 8, theta = .06).
# The fixtures are self-contained; tests do not access the replication tree.
library(LatentOutcomes)
local({
  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  })
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  expect_error <- function(expr, pattern) {
    err <- tryCatch({ force(expr); NULL }, error = identity)
    stopifnot(inherits(err, "error"), grepl(pattern, conditionMessage(err)))
  }
  close <- function(actual, expected, tolerance = 1e-12) {
    stopifnot(isTRUE(all.equal(actual, expected, tolerance = tolerance,
      check.attributes = FALSE)))
  }
  categorical <- list(
    Z = c(1L, 1L, 1L, 0L, 0L, 1L, 0L, 0L),
    X = c(0L, 1L, 0L, 1L, 0L, 0L, 0L, 0L),
    Y1 = c(.5, .5, 0, .75, .5, .75, .25, .75),
    Y2 = c(2L, 3L, 0L, 2L, 2L, 3L, 0L, 2L),
    Y3 = c(2L, 1L, 0L, 2L, 2L, 3L, 0L, 2L))
  continuous <- list(
    Z = c(1L, 1L, 1L, 0L, 0L, 1L, 0L, 0L),
    X = c(-.49135359989725, -1.41755126791714, -1.54998139617284,
      -.978277372524786, .0731570966262669, -.793046761564623,
      .521772516176332, -2.15746290833203),
    Y1 = c(.306992528463531, .447875045029571, .215069566818666,
      .651590939210942, .3855318514726, .784357716814851,
      -.0324184678952248, .338394391118144),
    Y2 = c(2.26106191339559, 2.18846210329982, 1.8396776877574,
      2.49901902676514, 2.46220519909727, 2.26669468166843,
      1.04495338501482, 2.32387357809697),
    Y3 = c(-.736098453579851, -.701451600021163, -.771355966459349,
      -.765505196564974, -.698458957216622, -.551879269991464,
      -.969003612656071, -.910353627872538))
  for (design in c("categorical", "continuous")) {
    dat <- simulate_nsi(8L, .06, design, seed = 260408681)
    close(as.list(dat), get(design))
    stopifnot(identical(attr(dat, "target"), .06),
      identical(attr(dat, "assignment_prob"), .5),
      identical(attr(dat, "measurement_types"), c(Y2 = design, Y3 = design)),
      identical(names(dat), c("Z", "X", "Y1", "Y2", "Y3")),
      all(is.finite(as.matrix(dat))))
    set.seed(91L)
    saved <- .Random.seed
    seeded <- simulate_nsi(20L, .06, design, seed = 123L)
    stopifnot(identical(.Random.seed, saved),
      identical(seeded, simulate_nsi(20L, .06, design, seed = 123L)))
    unseeded <- simulate_nsi(20L, .06, design)
    stopifnot(!identical(.Random.seed, saved))
    set.seed(91L)
    stopifnot(identical(unseeded, simulate_nsi(20L, .06, design)))
    rm(".Random.seed", envir = .GlobalEnv)
    invisible(simulate_nsi(2L, .06, design, seed = 123L))
    stopifnot(!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  }
  # Published inverse bridges recover the same treatment shift on all scales.
  d0 <- simulate_nsi(50L, effect = 0, design = "continuous", seed = 321L)
  d1 <- simulate_nsi(50L, effect = .06, design = "continuous", seed = 321L)
  shift <- .06 * (d0$Z - .5)
  close(d1$Y1 - d0$Y1, shift)
  close(asinh((d1$Y2 - 1) / 2 - .5) - asinh((d0$Y2 - 1) / 2 - .5), shift)
  close(asinh(2 * (d1$Y3 + 1) - .5) - asinh(2 * (d0$Y3 + 1) - .5), shift)
  for (bad_n in list(0, 1, 2.5, NA_real_, Inf, c(2, 3)))
    expect_error(simulate_nsi(bad_n), "n must")
  for (bad_effect in list(NA_real_, NaN, Inf, c(0, .06)))
    expect_error(simulate_nsi(5L, bad_effect), "effect must")
  for (bad_effect in c(-.22, .22, -1, 1))
    expect_error(simulate_nsi(5L, bad_effect), "less than 0.22")
  for (bad_seed in list(-1, 1.5, NA_real_, Inf, .Machine$integer.max + 1))
    expect_error(simulate_nsi(5L, seed = bad_seed), "seed must")
  expect_error(simulate_nsi(5L, design = "unknown"), "arg")
  # Both sides of the strict positivity boundary remain allowed.
  for (effect in c(-.21999, .21999)) {
    dat <- simulate_nsi(20L, effect, seed = 7L)
    stopifnot(all(dat$Y1 %in% ((0:4) / 4)), all(dat$Y2 %in% 0:4),
      all(dat$Y3 %in% 0:4))
  }
})
message("Simulator tests passed: published fixtures, bridge scales, RNG contract, and invalid inputs.")
