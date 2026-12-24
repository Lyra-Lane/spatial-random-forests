# 空间随机森林模拟实验 | 李曼瑶
# Rscript --vanilla RFGLS_simulation.R
# --check 每种情形仅取第 2 轮，--reuse 读取原实验目录中的逐轮记录。
# 依赖 randomForest、spmodel、RandomForestsGLS 和 BRISC。

args <- commandArgs(trailingOnly = TRUE)
stopifnot(all(args %in% c("--check", "--reuse", "--simulation")))
check <- "--check" %in% args
reuse <- "--reuse" %in% args
stopifnot(!(check && reuse))
mode <- if (check) "check" else if (reuse) "replay" else "full"
out <- file.path("rfgls_output", mode, "simulation")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

write_table <- function(x, name) {
  write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)
}

check_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("请先安装或检查以下 R 包：", paste(missing, collapse = ", "))
}

# BRISC 1.0.6 提示参数顺序变更，RF-GLS 已按名称传入 x 和 y。
with_gls <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (startsWith(conditionMessage(w), "The ordering of inputs x (covariates) and y (response) in BRISC_estimation")) {
      invokeRestart("muffleWarning")
    }
  })
}

dir.create(file.path(out, "runs"), recursive = TRUE, showWarnings = FALSE)
nworker <- as.integer(Sys.getenv("N_WORKERS", "1"))
if (.Platform$OS.type == "windows" || reuse) nworker <- 1L
stopifnot(is.finite(nworker), nworker >= 1)
if (!reuse) check_packages(c("randomForest", "spmodel", "RandomForestsGLS", "BRISC"))

# 1. 实验一为 A、B、C，实验二为 D、B、E。B 仅生成一次。
design <- data.frame(scenario = LETTERS[1:5], alpha = c(0L, 1L, 2L, 1L, 1L), phi = c(5, 5, 5, 20, 2))
reps <- if (check) 2L else 1:100
plan <- design[rep(seq_len(nrow(design)), each = length(reps)), ]
plan$rep_id <- rep(reps, times = nrow(design))
plan$key <- sprintf("%s_%03d", plan$scenario, plan$rep_id)
first_seed <- c(A = 27010010L, B = 27010020L, C = 27010030L, D = 27020010L, E = 27020030L)
plan$seed <- unname(first_seed[plan$scenario]) + 30L * (plan$rep_id - 1L)
plan$RF_seed <- plan$seed + 1L
plan$GLS_seed <- plan$seed + 2L
stopifnot(!anyDuplicated(unlist(plan[c("seed", "RF_seed", "GLS_seed")])))
write_table(plan, "seeds")
models <- c("RF", "Spatial LMM", "RF-GLS")

mu <- function(x, a) {
  linear <- sqrt(3) * x[, 1]
  quadratic <- sqrt(5) * (3 * x[, 2]^2 - 1) / 2
  (linear + a * quadratic) / sqrt(1 + a^2)
}

simulate_data <- function(p) {
  set.seed(p$seed)
  S <- matrix(runif(1000), 500, 2, dimnames = list(NULL, c("sx", "sy")))
  X <- matrix(runif(1000, -1, 1), 500, 2, dimnames = list(NULL, c("x1", "x2")))
  K <- exp(-p$phi * as.matrix(dist(S)))
  # chol 返回上三角矩阵。先联合生成空间场，再随机留出同一区域的 100 个位置。
  w <- drop(t(chol(K)) %*% rnorm(500))
  y <- mu(X, p$alpha) + w + rnorm(500, sd = sqrt(0.1))
  te <- sample.int(500, 100)
  X0 <- matrix(runif(4000, -1, 1), 2000, 2, dimnames = list(NULL, colnames(X)))
  list(S = S, X = X, y = y, w = w, tr = setdiff(1:500, te), te = te, X0 = X0, m0 = mu(X0, p$alpha))
}

# 2. 只向拟合函数传训练数据。计时包含模型内部估参，不含预测。
fit <- function(X, S, y, seed) {
  dat <- data.frame(y = y, X, S)
  set.seed(seed + 1L)
  t0 <- proc.time()[["elapsed"]]
  rf <- randomForest::randomForest(X, y, ntree = 50L, mtry = 1L, nodesize = 20L)
  t1 <- proc.time()[["elapsed"]]
  lmsp <- spmodel::splm(y ~ x1 + x2,
    data = dat, xcoord = "sx", ycoord = "sy",
    spcov_type = "exponential", estmethod = "reml", local = FALSE
  )
  t2 <- proc.time()[["elapsed"]]
  stopifnot(lmsp$optim$convergence == 0, all(is.finite(coef(lmsp, type = "spcov"))))
  set.seed(seed + 2L)
  t3 <- proc.time()[["elapsed"]]
  gls <- RandomForestsGLS::RFGLS_estimate_spatial(
    coords = S, y = y, X = X, ntree = 50L, mtry = 1L, nthsize = 20L, n.neighbors = 15L,
    cov.model = "exponential", param_estimate = TRUE, h = 1L, n_omp = 1L, verbose = FALSE
  )
  t4 <- proc.time()[["elapsed"]]
  stopifnot(rf$ntree == 50L, ncol(gls$predicted_matrix) == 50L)
  list(rf = rf, lmsp = lmsp, gls = gls, seconds = c(t1 - t0, t2 - t1, t4 - t3))
}

predict_mean <- function(f, x) {
  b <- coef(f$lmsp, type = "fixed")
  z <- model.matrix(~ x1 + x2, data = as.data.frame(x))
  stopifnot(identical(colnames(z), names(b)))
  cbind(
    RF = predict(f$rf, x), "Spatial LMM" = drop(z %*% b),
    "RF-GLS" = RandomForestsGLS::RFGLS_predict(f$gls, Xtest = x, h = 1L)$predicted
  )
}

run_one <- function(p) {
  d <- simulate_data(p)
  tr <- d$tr
  te <- d$te
  f <- fit(d$X[tr, ], d$S[tr, ], d$y[tr], p$seed)
  x <- d$X[te, ]
  s <- d$S[te, ]
  # 测试响应允许空间校正。独立评价点只估计均值，不传入空间位置。
  test_mean <- predict_mean(f, x)
  yhat <- cbind(
    RF = test_mean[, "RF"],
    "Spatial LMM" = predict(f$lmsp, newdata = data.frame(x, s), type = "response", local = FALSE),
    "RF-GLS" = RandomForestsGLS::RFGLS_predict_spatial(
      f$gls,
      coords.0 = s, Xtest = x, h = 1L
    )$prediction
  )
  mhat <- predict_mean(f, d$X0)
  grid <- cbind(x1 = 0, x2 = seq(-1, 1, length.out = 301))
  slice <- cbind(grid, truth = mu(grid, p$alpha), predict_mean(f, grid))
  list(
    cfg = as.list(p), data = d, yhat = yhat, mhat = mhat, test_mean = test_mean, slice = slice,
    lmm_beta = coef(f$lmsp, type = "fixed"), seconds = f$seconds
  )
}

get_one <- function(p) {
  folder <- out
  if (reuse) folder <- if (p$scenario %in% c("D", "E")) "RFGLS_experiment2" else "RFGLS_experiment1"
  file <- file.path(folder, "runs", paste0(p$key, ".rds"))
  if (reuse || file.exists(file)) {
    z <- readRDS(file)
    if (reuse) z$seconds <- z$metrics$fit_sec
  } else {
    z <- with_gls(run_one(p))
    tmp <- paste0(file, ".tmp")
    saveRDS(z, tmp, compress = FALSE)
    stopifnot(file.rename(tmp, file))
  }
  stopifnot(z$cfg$seed == p$seed, z$cfg$phi == p$phi, z$cfg$alpha == p$alpha, z$cfg$scenario == p$scenario)
  z
}

# 3. 由逐点预测复算指标。每一轮先取 RMSE，ISE 则在 2000 个评价点上取均值。
evaluate <- function(i) {
  p <- plan[i, ]
  z <- get_one(p)
  d <- z$data
  stopifnot(
    identical(sort(c(d$te, d$tr)), 1:500), length(d$te) == 100,
    all(dim(z$yhat) == c(100, 3)), all(dim(z$mhat) == c(2000, 3)),
    identical(colnames(z$yhat), models), identical(colnames(z$mhat), models),
    max(abs(d$m0 - mu(d$X0, p$alpha))) < 1e-10
  )
  rmse <- function(pred) sqrt(colMeans((pred - d$y[d$te])^2))
  e <- z$mhat - d$m0
  offset <- colMeans(e)
  shape <- colMeans(sweep(e, 2, offset, "-")^2)
  # 空间场均值、曲面偏移和解析积分误差均仅用于事后诊断。
  b <- unname(z$lmm_beta)
  exact <- p$alpha^2 / (1 + p$alpha^2) + b[1]^2 + ((b[2] - sqrt(3 / (1 + p$alpha^2)))^2 + b[3]^2) / 3
  r <- data.frame(
    scenario = p$scenario, alpha = p$alpha, phi = p$phi, rep_id = p$rep_id, seed = p$seed,
    model = models, RMSE = rmse(z$yhat), ISE = colMeans(e^2), fit_s = z$seconds,
    mean_only = rmse(z$test_mean), offset = offset, shape = shape, wbar = mean(d$w[d$tr]),
    LMM_exact = ifelse(models == "Spatial LMM", exact, NA_real_), row.names = NULL
  )
  r$gain <- r$mean_only - r$RMSE
  stopifnot(
    all(is.finite(as.matrix(r[, c("RMSE", "ISE", "fit_s", "mean_only", "gain")]))),
    max(abs(r$ISE - offset^2 - shape)) < 1e-9, all(is.finite(z$slice))
  )
  if (reuse) stopifnot(max(abs(r$RMSE - z$metrics$RMSE), abs(r$ISE - z$metrics$ISE)) < 1e-9)
  list(rows = r, slice = z$slice)
}

run_job <- function(i) {
  tryCatch(evaluate(i), error = function(e) list(error = paste(plan$key[i], conditionMessage(e))))
}
jobs <- parallel::mclapply(
  seq_len(nrow(plan)), run_job, mc.cores = nworker, mc.set.seed = FALSE
)
bad <- which(vapply(jobs, function(z) !is.list(z) || is.null(z$rows), logical(1)))
if (length(bad)) {
  print(head(jobs[bad], 5))
  stop("模拟未完成，未汇总。修复后可续跑。")
}
r <- do.call(rbind, lapply(jobs, "[[", "rows"))
stopifnot(all(table(r$scenario, r$model) == length(reps)), !anyDuplicated(r[c("seed", "model")]))
write_table(r, "per_run")
writeLines(c(paste("workers", nworker), capture.output(sessionInfo())), file.path(out, "environment.txt"))

# 4. 在同轮内部做配对。正差值表示 RF-GLS 的误差更小。
mcse <- function(x) sd(x) / sqrt(length(x))

summarise_runs <- function() {
  stats <- pairs <- curves <- list()
  for (s in design$scenario) {
    dat <- r[r$scenario == s, ]
    ref <- dat[dat$model == "RF-GLS", ]
    a <- simplify2array(lapply(jobs[plan$scenario == s], "[[", "slice"))
    curves[[s]] <- data.frame(
      scenario = s, x2 = a[, 2, 1], truth = a[, 3, 1],
      apply(a[, 4:6, ], 1:2, mean), check.names = FALSE
    )
    for (m in models) {
      x <- dat[dat$model == m, ]
      stopifnot(nrow(x) == length(reps), identical(x$seed, ref$seed))
      stats[[length(stats) + 1]] <- data.frame(
        scenario = s, alpha = x$alpha[1], phi = x$phi[1], model = m, n = nrow(x),
        RMSE = mean(x$RMSE), RMSE_MCSE = mcse(x$RMSE), MISE = mean(x$ISE), MISE_MCSE = mcse(x$ISE),
        fit_s = mean(x$fit_s), fit_MCSE = mcse(x$fit_s), mean_only = mean(x$mean_only),
        gain = mean(x$gain), gain_MCSE = mcse(x$gain), gain_wins = sum(x$gain > 0),
        offset_sq = mean(x$offset^2), shape = mean(x$shape), offset_share = mean(x$offset^2) / mean(x$ISE),
        corr = cor(x$wbar, x$offset), LMM_exact = mean(x$LMM_exact), median_ISE = median(x$ISE)
      )
      if (m == "RF-GLS") next
      for (v in c("RMSE", "ISE")) {
        d <- x[[v]] - ref[[v]]
        se <- mcse(d)
        pairs[[length(pairs) + 1]] <- data.frame(
          scenario = s, baseline = m, metric = v,
          gap = mean(d), MCSE = se, lo = mean(d) - 1.96 * se, hi = mean(d) + 1.96 * se,
          wins = sum(d > 0), ties = sum(d == 0), reduction_pct = 100 * mean(d) / mean(x[[v]])
        )
      }
    }
  }
  # 不同情形独立，比较其均值时将方差相加。
  g <- r[r$model == "RF-GLS", ]
  changes <- do.call(rbind, lapply(list(c("B", "C"), c("D", "E")), function(ab) {
    do.call(rbind, lapply(c("RMSE", "ISE"), function(v) {
      x <- g[g$scenario == ab[1], v]
      y <- g[g$scenario == ab[2], v]
      d <- mean(y) - mean(x)
      se <- sqrt(mcse(x)^2 + mcse(y)^2)
      data.frame(from = ab[1], to = ab[2], metric = v, change = d, MCSE = se, lo = d - 1.96 * se, hi = d + 1.96 * se)
    }))
  }))
  list(
    summary = do.call(rbind, stats), paired = do.call(rbind, pairs), curves = do.call(rbind, curves),
    changes = changes
  )
}

# 5. 图 2、4 的误差线为均值 ± 1.96 MCSE，横轴按情形等距排列。
col3 <- c("#345DA5", "#BA501D", "#007365")
symbols3 <- c(16, 17, 15)

device <- function(id, n = 2, h = 2.9) {
  png(file.path(out, paste0("fig", id, ".png")),
    width = 7.4, height = h, units = "in", res = 360,
    pointsize = 11, bg = "white"
  )
  par(
    mfrow = c(1, n), mar = c(2.5, 3.0, 1.8, .65), oma = c(.25, .1, .15, .1), mgp = c(1.65, .45, 0),
    tcl = -.22, las = 1, cex = 1, cex.axis = .88, cex.main = 1, fg = "#344553", col.axis = "#344553",
    col.main = "#172F43", bty = "l", family = "sans"
  )
}

method_key <- function() {
  par(oma = rep(0, 4), fig = c(0, 1, 0, 1), mar = rep(0, 4), new = TRUE)
  plot.new()
  legend("bottom",
    inset = -.005, legend = models, pch = symbols3, col = col3, lty = 1:3, lwd = 2,
    horiz = TRUE, cex = .91, bty = "n", x.intersp = 1.2
  )
}

draw <- function(res) {
  s <- res$summary
  device(1, h = 2.7)
  x <- seq(-1, 1, length.out = 301)
  plot(x, x,
    type = "n", xlab = expression(X[2]), ylab = "", main = expression(m[alpha](0, X[2])),
    ylim = c(-1.2, 2.15)
  )
  abline(h = 0, col = "grey80")
  for (j in 1:3) lines(x, mu(cbind(0, x), j - 1), lwd = 2, col = col3[j], lty = j)
  legend("top",
    legend = expression(alpha == 0, alpha == 1, alpha == 2), col = col3, lwd = 2,
    lty = 1:3, cex = .79, bty = "n", horiz = TRUE, seg.len = 1.3
  )
  h <- seq(0, .5, length.out = 301)
  plot(h, h, type = "n", xlab = "h", ylab = "", main = expression(rho(h) == exp(-phi * h)), ylim = c(0, 1))
  for (j in 1:3) lines(h, exp(-c(20, 5, 2)[j] * h), col = col3[j], lwd = 2, lty = j)
  legend("topright",
    legend = expression(phi == 20, phi == 5, phi == 2), col = col3, lwd = 2,
    lty = 1:3, cex = .83, bty = "n", y.intersp = .95
  )
  dev.off()
  for (id in c(2, 4)) {
    sc <- if (id == 2) c("A", "B", "C") else c("D", "B", "E")
    device(id, h = 2.95)
    par(oma = c(1.88, .1, .2, .25), mar = c(1.6, 2.7, 1.8, .5))
    for (k in c("RMSE", "MISE")) {
      yy <- if (k == "RMSE") c(.4, 1.2) else c(0, 1.04)
      sub <- s[s$scenario %in% sc, ]
      err <- 1.96 * sub[[paste0(k, "_MCSE")]]
      yy <- range(yy, sub[[k]] - err, sub[[k]] + err)
      plot(1:3, 1:3, type = "n", ylim = yy, xlim = c(.85, 3.15), xaxt = "n", xlab = "", ylab = "", main = k)
      abline(h = axTicks(2), col = "#D5DFE6")
      axis(1, 1:3, sc, tick = FALSE)
      for (j in 1:3) {
        z <- s[s$model == models[j], ]
        z <- z[match(sc, z$scenario), ]
        y <- z[[k]]
        e <- 1.96 * z[[paste0(k, "_MCSE")]]
        pos <- 1:3 + (j - 2) * .042
        lines(pos, y, lty = j, col = col3[j], lwd = 2)
        arrows(pos, y - e, pos, y + e, code = 3, angle = 90, length = .045, col = col3[j], lwd = 1.25)
        points(pos, y, pch = symbols3[j], col = col3[j], cex = .88)
      }
    }
    method_key()
    dev.off()
  }
  device(3, 3, 2.92)
  par(mar = c(2.8, 2.4, 1.7, .4), oma = c(1.88, .1, .1, .15))
  for (a in 0:2) {
    z <- res$curves[res$curves$scenario == LETTERS[a + 1], ]
    plot(z$x2, z$truth,
      type = "n", ylim = c(-1.12, 2.1), ylab = "", xlab = expression(X[2]),
      main = bquote(.(LETTERS[a + 1]) ~ ~ alpha == .(a))
    )
    abline(h = 0, col = "grey83")
    for (j in 1:3) lines(z$x2, z[[models[j]]], lwd = 2, lty = j, col = col3[j])
    lines(z$x2, z$truth, col = "black", lwd = 1.5, lty = 5)
  }
  method_key()
  dev.off()
  device(5, 3, 2.65)
  par(mar = c(2.5, 2.4, 1.8, .5), oma = c(.25, 1.3, .1, .15))
  for (sc in c("D", "B", "E")) {
    z <- r[r$scenario == sc & r$model == "RF-GLS", ]
    lim <- ceiling(max(abs(c(z$offset, z$wbar))) * 2) / 2
    plot(z$wbar, z$offset,
      xlim = c(-lim, lim), ylim = c(-lim, lim), pch = 16,
      col = adjustcolor(col3[3], .63), cex = .82, main = sprintf("%s     r = %.3f", sc, cor(z$wbar, z$offset)),
      ylab = "", xlab = expression(bar(w)[train])
    )
    abline(0, 1, lty = 2, col = "#394B5C", lwd = 1.4)
  }
  mtext(expression(bar(e)), side = 2, outer = TRUE, line = .2, las = 1)
  dev.off()
}

if (check) {
  print(r[, c("scenario", "model", "RMSE", "ISE", "fit_s")], row.names = FALSE)
} else {
  res <- summarise_runs()
  for (nm in names(res)) write_table(res[[nm]], nm)
  draw(res)
  print(res$summary[, 1:10], digits = 5, row.names = FALSE)
}
message("结果目录  ", normalizePath(out))
