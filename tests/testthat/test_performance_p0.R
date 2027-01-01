test_that("cached nominations match full sums across active-set changes and near ties", {
  peaks <- get(".cb_peaks", envir = environment(colocboost))
  r <- list(c(.8, .1), c(-.1, .8), c(.1, -.1), c(.2, .2), c(.3, .3), c(.4, .4))
  check <- function(active, changed, cache) {
    z <- peaks(r[active], active, changed, cache)
    a <- abs(do.call(cbind, r[active]))
    expect_identical(z$jk, which.max(rowSums(a)))
    expect_identical(z$peaks, apply(a, 2, which.max))
    z
  }
  z <- check(1:5, integer(), NULL)
  r[[1]][1] <- .8 - 1e-13
  z <- check(1:5, 1L, z)
  expect_identical(z$age, 1L)
  expect_identical(z$jk, 2L)
  r[[1]][1] <- .8
  z <- check(1:5, 1L, z)
  expect_identical(z$jk, 1L)
  r[[2]] <- c(1, 0)
  z <- check(c(1L, 3:6), 2L, z)
  z$age <- 1000L
  expect_identical(check(c(1L, 3:6), integer(), z)$age, 0L)
})

test_that("independent histories preserve every row and column across two expansions", {
  append_step <- get(".cb_append_update_history", envir = environment(colocboost))
  trim <- get(".cb_trim_update_history", envir = environment(colocboost))
  p <- list(L = 3L, update_status = NULL, jk = NULL, real_update_jk = NULL)
  other <- append_step(p, 1:4, c(1, 1, 0), c(1, 1, NA))
  original <- names(p)
  for (i in seq_len(257)) {
    p <- append_step(p, c(i, i + 1, i, NA), c(-1, 0, 0), c(i + 1, NA, NA))
  }
  p <- trim(p)
  expect_identical(attributes(p), list(names = original))
  i <- as.double(seq_len(257))
  expect_identical(p$update_status, matrix(c(-1, 0, 0), 3, 257))
  expect_identical(p$jk, unname(cbind(i, i + 1, i, NA)))
  expect_identical(p$real_update_jk, unname(cbind(i + 1, NA, NA)))
  expect_identical(trim(other)$jk, matrix(as.double(1:4), 1))
})

test_that("compact output keeps both joint and single events without diagnostic caches", {
  assemble <- get("colocboost_assemble", envir = environment(colocboost))
  local_mocked_bindings(
    colocboost_assemble = function(cb_obj, ..., output_level) {
      cached <- vapply(cb_obj$cb_model, function(m) length(m$ld_jk), integer(1))
      if (output_level == 3) expect_true(all(cached > 0L)) else expect_true(all(cached == 0L))
      assemble(cb_obj, ..., output_level = output_level)
    },
    .package = "colocboost"
  )
  id <- paste0("chr2:", 100 + rev(1:100), ":G:A")
  ld <- diag(100)
  dimnames(ld) <- list(id, id)
  ss <- lapply(c(5, 5, 34), function(j) data.frame(variant = id, z = 9 * (1:100 == j), n = 1000))
  fit <- function(level, M = 100) {
    set.seed(7)
    suppressMessages(colocboost(sumstat = ss, LD = ld, M = M, stop_thresh = 1e-4, output_level = level))
  }
  for (level in 1:3) invisible(fit(level, M = 1))
  basic <- fit(1)
  full <- fit(3)
  compact <- fit(2)
  expect_identical(unclass(basic), full[names(basic)])
  expect_null(compact$diagnostic_details)
  expect_identical(unclass(compact), full[names(compact)])
  expect_equal(nrow(compact$cos_summary), 1L)
  expect_identical(unname(unlist(compact$ucos_details$ucos$ucos_variables)), id[34])
  d <- full$diagnostic_details
  expect_true(all(vapply(d$cb_model, function(m) length(m$ld_jk) > 0L, logical(1))))
  expect_null(attr(d$cb_model_para, "peak_cache"))
  expect_null(attr(d$cb_model_para, "update_history"))
  expect_true(any(d$cb_model_para$update_status == -1))
  expect_true(any(colSums(d$cb_model_para$update_status) == 2))
  format_output <- get("get_full_output", envir = environment(colocboost))
  reversed <- format_output(d, variables = rev(id))
  compact_model <- format_output(d, variables = rev(id), diagnostics = FALSE)
  expect_identical(compact_model$cb_model, d$cb_model)
  expect_identical(reversed$cb_model[[1]]$weights_path, d$cb_model[[1]]$weights_path[, 100:1])
  expect_identical(reversed$cb_model[[1]]$ld_jk[[1]], rev(d$cb_model[[1]]$ld_jk[[1]]))
})
