###############################################################################
# NMF under a Frobenius OR a Kullback-Leibler loss (Frobenius: MU, HALS, GCD, PQN;
# KL: MU, CCD),
# repeated random restarts, and rank selection by the Unit Invariant Knee
# (UIK) method (R package `inflection`).
# Applied to Breast_Liver_data.RData (380 samples x 96 substitution classes).
#
# Model:   V (n x p)  ~  W (n x r) %*% H (r x p),   W, H >= 0     (r = rank)
#   Frobenius:  D(V, WH) = 0.5 * ||V - WH||_F^2          (RSS = 2 * D)
#   KL:         D(V, WH) = sum_ij [ V_ij log(V_ij/(WH)_ij) - V_ij + (WH)_ij ]
#
# Orientation = the original data matrix (no transpose):
#   V: 380 samples (rows) x 96 channels (columns)
#   W: 380 x r  -> weight of each component in each sample ("exposures")
#   H: r  x 96  -> each row is a candidate "signature" over the 96 channels
#
# UPDATE RULES (what each name means; see the section "Update rules" below)
#   Frobenius loss
#     MU   Lee & Seung multiplicative update
#     HALS Fast HALS, Cichocki & Phan (2009), Algorithm 2
#     GCD  Greedy coordinate descent, Hsieh & Dhillon (2011), Algorithm 1
#          (row-based variable selection, inner stopping rule (17), eps = 0.001)
#     PQN  Projected (quasi-)Newton, own implementation (no reference checked)
#   KL loss (only the two rules treated in the project)
#     MU   Lee & Seung multiplicative update for KL
#     CCD  Cyclic coordinate descent with Newton steps, Hsieh & Dhillon (2011),
#          Section 3 / Algorithm 2 (the paper's KL method; it has no greedy
#          variant, so there is no "GCD" for KL)
#
# Workflow
#   Stage A (rank selection): for every r in r_range, run `n_restarts_rank`
#     random starts with ONE update rule (rank_method), keep the best error(r),
#     and choose r with UIK on the curve (r, error(r)).
#   Stage B (method comparison): at the chosen r, run `n_restarts_final` random
#     starts for EVERY update rule (same starts for all rules) and compare them.
#
# STOPPING CRITERIA - identical for every update rule (a run stops at the first
# one met; they are evaluated on the error e(t) = D(V, W^(t) H^(t))):
#   (1) iteration count reaches max_iter
#   (2) relative decrease of the error in ONE iteration < tol
#   (3) |e(t - T) - e(t)| <= delta * e(t)   (T = win_T, delta = win_delta)
# (GCD and CCD additionally contain inner loops, with the inner stopping rules
#  of their papers; these are part of the update rule itself.)
#
# Requires the CRAN package `inflection` (installed automatically if missing).
###############################################################################

## ---- Settings --------------------------------------------------------------
data_path <- "H:/AAU - Uni/Projects/P7 Non-Negative Matrix Factorization/Application/Breast_Liver_data.RData"   # path to the .RData file
loss_type <- "frobenius"                 # "frobenius" or "kl"
normalize <- "none"                      # "none" = raw counts, "proportion" = each sample sums to 1
seed      <- 1
eps       <- 1e-12                       # small positive floor / division guard
methods   <- NULL                      # NULL = Frobenius: MU, HALS, GCD, PQN;  KL: MU, CCD

# rank selection (Stage A)
r_range         <- 1:5                  # candidate ranks (UIK needs at least 5 values)
rank_method     <- NULL                  # NULL = "HALS" (Frobenius) / "CCD" (KL)
n_restarts_rank <- 2                    # random starts per r in the scan
r_manual        <- 4                  # set e.g. r_manual <- 4 to override the UIK choice

# method comparison (Stage B)
n_restarts_final <- 10                   # random starts per update rule at the chosen r

# stopping criteria (same for all methods)
max_iter  <- 500    # (1) maximum number of iterations (one W + one H update each)
tol       <- 1e-9   # (2) stop if relative error decrease in a single iteration < tol
win_T     <- 10     # (3) window length T ...
win_delta <- 1e-5   #     ... stop if |e(t-T) - e(t)| <= win_delta * e(t)

stopifnot(loss_type %in% c("frobenius", "kl"))
outf <- function(f) paste0(loss_type, "_", f)   # output files are prefixed with the loss
if (is.null(methods)) {
  methods <- if (loss_type == "frobenius") c("MU", "HALS", "GCD", "PQN") else c("MU", "CCD")
}
if (is.null(rank_method)) {
  rank_method <- if (loss_type == "frobenius") "HALS" else "CCD"
}
if (!requireNamespace("inflection", quietly = TRUE)) install.packages("inflection")
library(inflection)

## ---- Load and prepare data -------------------------------------------------
load(data_path)                          # creates the object `data`
stopifnot(exists("data"), is.data.frame(data) || is.matrix(data))
V <- as.matrix(data)                     # 380 samples x 96 channels
storage.mode(V) <- "double"
cohort <- ifelse(startsWith(rownames(V), "P_BRCA"), "BRCA", "LIVER")
if (normalize == "proportion") V <- sweep(V, 1, rowSums(V), "/")
Vt <- t(V)
n <- nrow(V); p <- ncol(V)
pos <- V > 0                             # entries with V > 0 (for 0*log(0) = 0 in the KL loss)
cat(sprintf("V: %d samples x %d channels | cohorts: %s | loss: %s\n", n, p,
            paste(names(table(cohort)), table(cohort), collapse = ", "), loss_type))

###############################################################################
# UPDATE RULES
###############################################################################
# Two kinds of functions:
#  * factor-wise rules  f(Vx, X, Y): update ONE factor X for the subproblem
#       min_{X >= 0} D(Vx, X Y')
#    (update W:  Vx = V, X = W, Y = t(H);   update H:  Vx = t(V), X = t(H), Y = W)
#    They are turned into a full iteration (W, then H) by alt_iter().
#  * iteration rules f(V, W, H) -> list(W, H): rules whose papers prescribe
#    their own order of updates / normalisation (Fast HALS, beta-HALS).

alt_iter <- function(upd) function(V, W, H) {
  W <- upd(V,  W,    t(H))                   # update W with H fixed
  H <- t(upd(Vt, t(H), W))                   # update H with W fixed
  list(W = W, H = H)
}

## ---- Frobenius -------------------------------------------------------------
fro_MU <- function(Vx, X, Y) {
  # Lee & Seung multiplicative update:  X <- X .* (Vx Y) ./ (X Y'Y)
  P <- Vx %*% Y
  Q <- crossprod(Y)
  X * P / (X %*% Q + eps)
}

fro_HALS_iter <- function(V, W, H) {
  # Fast HALS, Cichocki & Phan (2009), Algorithm 2, for Y ~ A B':
  #   A = W (n x r) has columns of unit 2-norm, B = t(H) (p x r) carries the scale.
  #   1. Update B:  W' = Y'A, V' = A'A;  for j = 1..r:  b_j <- [b_j + w_j - B v_j]_+
  #   2. Update A:  P = Y B,  Q = B'B;   for j = 1..r:  a_j <- [a_j q_jj + p_j - A q_j]_+
  #                                                   a_j <- a_j / ||a_j||_2
  # (Paper's notation: w_j, v_j, p_j, q_j are the j-th columns of the matrices.)
  # [.]_+ is implemented as max(eps, .) to avoid exact zeros / division by zero.
  A <- W; B <- t(H)
  Wm <- crossprod(V, A)                      # Y'A  (p x r)
  Vm <- crossprod(A)                         # A'A  (r x r), unit diagonal
  for (j in seq_len(ncol(A))) {
    B[, j] <- pmax(eps, B[, j] + Wm[, j] - drop(B %*% Vm[, j]))
  }
  P <- V %*% B                               # Y B  (n x r)
  Q <- crossprod(B)                          # B'B  (r x r)
  for (j in seq_len(ncol(A))) {
    a <- pmax(eps, A[, j] * Q[j, j] + P[, j] - drop(A %*% Q[, j]))
    A[, j] <- a / max(sqrt(sum(a^2)), eps)
  }
  list(W = A, H = t(B))
}

fro_GCD <- function(Vx, X, Y, eps_in = 1e-3, max_inner = 1000) {
  # Hsieh & Dhillon (2011), Algorithm 1 (GCD), row-based variable selection.
  # For row x of X and Q = Y'Y, P = Vx Y:  G = x Q - p (gradient), and per coordinate
  #   S_ir = max(X_ir - G_ir / Q_rr, 0) - X_ir                (Eq. 8: exact 1-D step)
  #   D_ir = -G_ir S_ir - 0.5 Q_rr S_ir^2                     (Eq. 12: decrease)
  # p_init = max_i max_r D_ir is fixed at the start of the update (Eq. 15). Row i is
  # updated by repeatedly choosing q_i = argmax_r D_ir, X_{i,q_i} += S_{i,q_i},
  # G_i <- G_i + S_{i,q_i} Q_{q_i,}  (Eq. 13), until max_r D_ir < eps_in * p_init
  # (Eq. 17), with eps_in = 0.001 as in the paper. Rows are independent, so all
  # still-active rows are processed together (vectorised). max_inner only guards
  # against endless loops from rounding errors.
  P <- Vx %*% Y
  Q <- crossprod(Y)
  dQ <- pmax(diag(Q), eps)
  rows <- seq_len(nrow(X))
  G <- X %*% Q - P
  S <- pmax(X - sweep(G, 2, dQ, "/"), 0) - X
  D <- -G * S - 0.5 * sweep(S^2, 2, dQ, "*")
  qi <- max.col(D, ties.method = "first")
  Dmax <- D[cbind(rows, qi)]
  p_init <- max(Dmax)
  active <- which(Dmax >= eps_in * p_init & Dmax > 0)
  it <- 0
  while (length(active) > 0 && it < max_inner) {
    it <- it + 1
    a   <- active
    idx <- qi[a]
    s   <- S[cbind(a, idx)]
    X[cbind(a, idx)] <- X[cbind(a, idx)] + s
    Ga <- G[a, , drop = FALSE] + s * Q[idx, , drop = FALSE]
    Xa <- X[a, , drop = FALSE]
    Sa <- pmax(Xa - sweep(Ga, 2, dQ, "/"), 0) - Xa
    Da <- -Ga * Sa - 0.5 * sweep(Sa^2, 2, dQ, "*")
    G[a, ] <- Ga; S[a, ] <- Sa; D[a, ] <- Da
    qa <- max.col(Da, ties.method = "first")
    qi[a] <- qa
    Dmax[a] <- Da[cbind(seq_along(a), qa)]
    active <- a[Dmax[a] >= eps_in * p_init & Dmax[a] > 0]
  }
  X
}

fro_PQN <- function(Vx, X, Y, sigma = 0.01, beta = 0.5, max_ls = 20) {
  # Projected (quasi-)Newton step, one per row of X. OWN IMPLEMENTATION (the
  # scheme follows the general projected-Newton idea; not checked against a
  # specific paper). For row x the subproblem is the quadratic
  #   f(x) = 0.5 x Q x' - p x',  x >= 0,   gradient g = Q x - p,  Hessian Q.
  # 1. Active set A = {j : x_j ~ 0 and g_j > 0}; free set F = the rest.
  # 2. Newton direction on the free variables, d_F = -(Q_FF + lambda I)^-1 g_F,
  #    d_A = 0 (lambda: small Levenberg-Marquardt damping).
  # 3. Projected backtracking line search (Armijo rule along the projection arc):
  #    accept x(a) = max(0, x + a d) for the first a in {1, beta, beta^2, ...}
  #    with  f(x) - f(x(a)) >= sigma * g'(x - x(a)).
  P <- Vx %*% Y
  Q <- crossprod(Y)
  rk <- ncol(X)
  dQ  <- pmax(diag(Q), eps)
  lam <- 1e-10 * max(dQ)
  for (i in seq_len(nrow(X))) {
    x <- X[i, ]; pi_ <- P[i, ]
    Qx <- drop(Q %*% x)
    g  <- Qx - pi_
    F  <- which(!(x <= 1e-12 & g > 0))      # free variables
    if (length(F) == 0) next                # KKT point: nothing to do
    d <- numeric(rk)
    d[F] <- -tryCatch(
      solve(Q[F, F, drop = FALSE] + lam * diag(length(F)), g[F]),
      error = function(e) g[F] / dQ[F])     # fallback: diagonally scaled gradient step
    f0 <- 0.5 * sum(x * Qx) - sum(pi_ * x)
    a <- 1
    for (ls in seq_len(max_ls)) {
      xn <- pmax(0, x + a * d)
      fn <- 0.5 * sum(xn * drop(Q %*% xn)) - sum(pi_ * xn)
      if (f0 - fn >= sigma * sum(g * (x - xn))) { X[i, ] <- xn; break }
      a <- a * beta
    }
  }
  X
}

## ---- Kullback-Leibler ------------------------------------------------------
kl_MU <- function(Vx, X, Y) {
  # Lee & Seung KL update:  X <- X .* ((Vx ./ (X Y')) Y) ./ (1 colSums(Y))
  Z <- X %*% t(Y) + eps
  sweep(X * ((Vx / Z) %*% Y), 2, colSums(Y) + eps, "/")
}

kl_CCD <- function(Vx, X, Y, eps_newton = 0.5, max_newton = 100) {
  # Hsieh & Dhillon (2011), Section 3 / Algorithm 2 (CCD for KL-NMF).
  # One-variable subproblem for entry X_ir (Z = X Y' are the fitted values):
  #   h'(s)  = sum_q Y_qr (1 - Vx_iq / Z_iq),   h''(s) = sum_q Y_qr^2 Vx_iq / Z_iq^2
  # Newton step (Eq. 19) without line search: X_ir <- max(0, X_ir - h'/h'') (a tiny
  # positive floor stands in for 0, as in the paper's "small positive value" reset).
  # Newton steps are repeated for the same coordinate until |s| <= eps_newton * X_ir(old)
  # (eps_newton = 0.5 as in Algorithm 2), then the next component r is treated;
  # after every step the fitted values are updated (Eq. 22). Components are visited
  # cyclically. Rows of X do not interact, so all rows are processed together:
  # this equals the paper's row-by-row order. If h'' = 0 the coordinate is left unchanged.
  Z <- pmax(X %*% t(Y), eps)
  for (j in seq_len(ncol(X))) {
    yj <- Y[, j]; yj2 <- yj^2
    if (all(yj <= 0)) next
    act <- seq_len(nrow(X))
    for (nt in seq_len(max_newton)) {
      Za <- Z[act, , drop = FALSE]; Va <- Vx[act, , drop = FALSE]
      g <- drop((1 - Va / Za) %*% yj)
      h <- drop((Va / Za^2) %*% yj2)
      wold <- X[act, j]
      wnew <- ifelse(h > 0, pmax(eps, wold - g / h), wold)
      s <- wnew - wold
      X[act, j] <- wnew
      Z[act, ] <- pmax(Za + outer(s, yj), eps)
      act <- act[abs(s) > eps_newton * wold]
      if (length(act) == 0) break
    }
  }
  X
}

update_fun <- list(
  frobenius = list(MU = alt_iter(fro_MU), HALS = fro_HALS_iter,
                   GCD = alt_iter(fro_GCD), PQN = alt_iter(fro_PQN)),
  kl        = list(MU = alt_iter(kl_MU), CCD = alt_iter(kl_CCD)))[[loss_type]]
stopifnot(all(methods %in% names(update_fun)), rank_method %in% names(update_fun))

## ---- Error measure D(V, W H) ----------------------------------------------
loss <- function(V, W, H) {
  Z <- W %*% H
  if (loss_type == "frobenius") {
    0.5 * sum((V - Z)^2)
  } else {
    Z <- pmax(Z, eps)
    sum(V[pos] * log(V[pos] / Z[pos])) - sum(V) + sum(Z)
  }
}
# Error plotted over the rank: RSS = 2 * loss for Frobenius, D_KL for KL
err_value <- function(l) if (loss_type == "frobenius") 2 * l else l

## ---- Generic NMF driver (one run from one initialization) ------------------
nmf_fit <- function(V, method, W0, H0, max_iter, tol, win_T, win_delta) {
  iter <- update_fun[[method]]
  W <- W0; H <- H0
  if (loss_type == "frobenius" && method == "HALS") {
    # Fast HALS, Algorithm 2, step 2: unit-norm columns of A = W (the scale moves
    # into H, so W %*% H and hence the starting error are unchanged).
    nrm <- pmax(sqrt(colSums(W^2)), eps)
    W <- sweep(W, 2, nrm, "/"); H <- sweep(H, 1, nrm, "*")
  }
  hist_loss <- numeric(max_iter + 1)       # hist_loss[j + 1] = e(j), error after iteration j
  hist_time <- numeric(max_iter + 1)
  hist_loss[1] <- loss(V, W, H)
  elapsed <- 0
  iters <- 0
  reason <- "max_iter"
  for (it in seq_len(max_iter)) {
    t0 <- proc.time()[["elapsed"]]
    out <- iter(V, W, H)                   # one full iteration (W and H)
    W <- out$W; H <- out$H
    elapsed <- elapsed + (proc.time()[["elapsed"]] - t0)   # time excludes loss evaluation
    hist_loss[it + 1] <- loss(V, W, H)
    hist_time[it + 1] <- elapsed
    iters <- it

    # (2) relative decrease in a single iteration
    rel <- (hist_loss[it] - hist_loss[it + 1]) / max(hist_loss[it], eps)
    if (is.finite(rel) && rel < tol) { reason <- "tol"; break }

    # (3) |e(t - T) - e(t)| <= delta * e(t)
    if (it >= win_T) {
      e_old <- hist_loss[it + 1 - win_T]   # e(t - T)
      e_now <- hist_loss[it + 1]           # e(t)
      if (abs(e_old - e_now) <= win_delta * e_now) { reason <- "window"; break }
    }
  }
  list(W = W, H = H, method = method, iters = iters, stop_reason = reason,
       loss = hist_loss[seq_len(iters + 1)],
       time = hist_time[seq_len(iters + 1)],
       final_loss = hist_loss[iters + 1],
       rel_error_fro = sqrt(sum((V - W %*% H)^2)) / sqrt(sum(V^2)))
}

## ---- Random restarts -------------------------------------------------------
# A start is a pair (W0, H0) with uniform random entries, scaled so that
# mean(W0 H0) ~ mean(V). make_inits() draws `n_starts` starts for rank rk; the
# SAME list is passed to every update rule so that methods are compared from
# identical initializations.
make_inits <- function(n_starts, rk, seed) {
  set.seed(seed)
  sc <- sqrt(mean(V) / rk)
  lapply(seq_len(n_starts), function(i)
    list(W0 = matrix(runif(n * rk), n, rk) * sc,
         H0 = matrix(runif(rk * p), rk, p) * sc))
}

# Run one update rule from every start; keep the best run (lowest final error)
# and per-restart diagnostics.
run_restarts <- function(method, inits) {
  runs <- lapply(inits, function(s)
    nmf_fit(V, method, s$W0, s$H0, max_iter, tol, win_T, win_delta))
  fl <- sapply(runs, `[[`, "final_loss")
  list(best = runs[[which.min(fl)]],
       sigs = lapply(runs, function(x) x$H / pmax(rowSums(x$H), eps)),   # signatures, rows sum to 1
       final_loss = fl,
       iters   = sapply(runs, `[[`, "iters"),
       seconds = sapply(runs, function(x) tail(x$time, 1)),
       reasons = sapply(runs, `[[`, "stop_reason"))
}

## ---- Signature similarity (used for restart stability and method comparison) --
# Cosine similarity between signatures (rows of H), matched greedily (reference = first method).
cosine <- function(A, B) {                 # A, B: p x r matrices of signatures
  An <- sweep(A, 2, sqrt(colSums(A^2)), "/")
  Bn <- sweep(B, 2, sqrt(colSums(B^2)), "/")
  crossprod(An, Bn)
}
greedy_match <- function(S) {              # S: r x r similarity matrix
  nc <- nrow(S); match <- integer(nc); S2 <- S
  for (i in seq_len(nc)) {
    ij <- which(S2 == max(S2), arr.ind = TRUE)[1, ]
    match[ij[1]] <- ij[2]
    S2[ij[1], ] <- -Inf; S2[, ij[2]] <- -Inf
  }
  match
}

###############################################################################
# STAGE A: rank selection with repeated restarts + UIK
###############################################################################
cat(sprintf("\nStage A: rank scan r = %d..%d, %d restarts per r, update rule = %s\n",
            min(r_range), max(r_range), n_restarts_rank, rank_method))
t_scan <- proc.time()[["elapsed"]]
rank_runs <- lapply(r_range, function(rk) {
  rr <- run_restarts(rank_method, make_inits(n_restarts_rank, rk, seed + 1000 * rk))
  err <- err_value(rr$final_loss)                    # error of every restart
  ib  <- which.min(err)
  near <- setdiff(which(err <= 1.01 * min(err)), ib) # other restarts within 1% of the best error
  # signature stability: for each near-best restart, the WORST matched cosine similarity
  # of its signatures to those of the best restart
  stab <- if (rk == 1 || length(near) == 0) rep(NA_real_, 1) else sapply(near, function(i) {
    S <- cosine(t(rr$sigs[[ib]]), t(rr$sigs[[i]]))
    min(S[cbind(seq_len(rk), greedy_match(S))])
  })
  list(r = rk, err_all = err, frac_near = mean(err <= 1.01 * min(err)),
       stab_median = median(stab), stab_min = suppressWarnings(min(stab)))
})
rank_tab <- data.frame(
  r          = r_range,
  err_best   = sapply(rank_runs, function(x) min(x$err_all)),
  err_median = sapply(rank_runs, function(x) median(x$err_all)),
  err_worst  = sapply(rank_runs, function(x) max(x$err_all)),
  frac_within_1pct = sapply(rank_runs, `[[`, "frac_near"),    # share of restarts within 1% of the best error
  sig_stab_median  = sapply(rank_runs, `[[`, "stab_median"),  # signature agreement among those restarts
  sig_stab_min     = sapply(rank_runs, `[[`, "stab_min")      #   (worst matched cosine; median / minimum)
)
err_name <- if (loss_type == "frobenius") "RSS" else "KL divergence"
cat(sprintf("Scan finished in %.1f s. Columns: %s over restarts (best / median / worst);\n", proc.time()[["elapsed"]] - t_scan, err_name))
cat("frac_within_1pct = share of restarts within 1% of the best error; sig_stab_* = worst matched\n")
cat("signature cosine similarity between those restarts and the best one (median / minimum)\n")
print(format(rank_tab, digits = 5, scientific = FALSE), row.names = FALSE)

# UIK: Christopoulos' unit invariant knee, as implemented by inflection::uik().
# Applied to the best-of-restarts error curve. uik() returns the value of x
# (here: the rank r) at the knee of the curve.
r_uik  <- inflection::uik(rank_tab$r, rank_tab$err_best)
# uik() first classifies the curve (convex / concave / ...) with check_curve() and
# picks the knee accordingly. An error-vs-rank curve should be classified "convex";
# any other class means the package used a different branch (see the printout).
ctype <- inflection::check_curve(rank_tab$r, rank_tab$err_best)$ctype
cat(sprintf("Curve type detected by inflection::check_curve: %s%s\n", ctype,
            if (ctype != "convex") "  <-- not 'convex': treat the UIK result with caution" else ""))
r_star <- if (is.null(r_manual)) r_uik else r_manual
cat(sprintf("\nUIK knee: r = %d%s\n", r_uik,
            if (!is.null(r_manual)) sprintf("  (overridden by r_manual = %d)", r_manual) else ""))

# Sensitivity: the knee depends on the range of r (the method compares the curve
# with the line from its first to its last point), so show it for shorter ranges.
if (length(r_range) >= 5) {
  sens <- sapply(5:length(r_range), function(m)
    inflection::uik(rank_tab$r[1:m], rank_tab$err_best[1:m]))
  cat("UIK knee when the curve ends at r_max =",
      paste(sprintf("%d -> %d", rank_tab$r[5:length(r_range)], sens), collapse = ";  "), "\n")
}

# ---- Plot: error over rank, chosen r highlighted ----
plot_rank <- function() {
  par(mar = c(4.8, 5.6, 3.5, 1.5))
  yr <- range(rank_tab$err_best)
  u  <- if (max(yr) < 1e4) 1 else 10^(3 * floor((log10(max(yr)) - 1) / 3))
  unit_lab <- switch(as.character(log10(u)), "0" = "", "3" = "(thousands)",
                     "6" = "(millions)", "9" = "(billions)", sprintf("(x %g)", u))
  ylab_txt <- if (loss_type == "frobenius")
    bquote(RSS(r) == group("||", V - WH, "||")[F]^2 ~ .(unit_lab))
  else
    bquote(D[KL](X, WH) ~ .(unit_lab))
  plot(rank_tab$r, rank_tab$err_best, type = "n", xlim = range(r_range), ylim = yr,
       xlab = "Rank r", ylab = "", xaxt = "n", yaxt = "n",
       main = "Reconstruction error over rank r")
  axis(1, at = r_range)
  yt <- pretty(yr)
  axis(2, at = yt, labels = format(yt / u, big.mark = ",", trim = TRUE), las = 1)
  mtext(ylab_txt, side = 2, line = 3.6)
  grid(col = "grey90", lty = 1)
  # chord from first to last point, which the UIK construction is based on
  segments(rank_tab$r[1], rank_tab$err_best[1],
           tail(rank_tab$r, 1), tail(rank_tab$err_best, 1), lty = 3, col = "grey40")
  lines(rank_tab$r, rank_tab$err_best, type = "b", pch = 19, lwd = 2, col = "#1f4e79")
  # highlight the chosen rank
  abline(v = r_star, lty = 2, col = "#c00000", lwd = 2)
  ys <- rank_tab$err_best[rank_tab$r == r_star]
  points(r_star, ys, pch = 21, cex = 2.6, lwd = 3, col = "#c00000", bg = "#ffd9d9")
  text(r_star, ys, sprintf("  r = %d", r_star), col = "#c00000", font = 2, adj = c(0, -1.2), cex = 1.2)
  legend("topright", bty = "n", cex = 0.85,
         legend = c("best of restarts", "line first-to-last point",
                    sprintf("%s rank r = %d", if (is.null(r_manual)) "UIK" else "chosen", r_star)),
         col = c("#1f4e79", "grey40", "#c00000"),
         lty = c(1, 3, 2), pch = c(19, NA, NA), lwd = c(2, 1, 2))
}
pdf(outf("rank_selection.pdf"), width = 7.5, height = 5); plot_rank(); dev.off()
write.csv(rank_tab, outf("rank_curve.csv"), row.names = FALSE)

###############################################################################
# STAGE B: compare the update rules at the chosen rank, with restarts
###############################################################################
r <- r_star
cat(sprintf("\nStage B: r = %d, %d restarts per update rule (identical starts for all rules)\n",
            r, n_restarts_final))
inits <- make_inits(n_restarts_final, r, seed)
res <- lapply(methods, function(mt) run_restarts(mt, inits))
names(res) <- methods
fits <- lapply(res, `[[`, "best")                 # best restart of each rule

summary_tab <- data.frame(
  method        = methods,
  best_loss     = signif(sapply(res, function(x) min(x$final_loss)), 6),
  median_loss   = signif(sapply(res, function(x) median(x$final_loss)), 6),
  worst_loss    = signif(sapply(res, function(x) max(x$final_loss)), 6),
  rel_err_fro   = round(sapply(fits, `[[`, "rel_error_fro"), 5),
  mean_iters    = round(sapply(res, function(x) mean(x$iters)), 1),
  mean_seconds  = round(sapply(res, function(x) mean(x$seconds)), 3),
  stopped_by    = sapply(res, function(x)
    paste(names(table(x$reasons)), table(x$reasons), sep = ":", collapse = " ")),
  row.names = NULL
)
cat(sprintf("\nResults over restarts (r = %d, loss = %s, normalize = %s)\n", r, loss_type, normalize))
cat("loss columns: ", if (loss_type == "frobenius") "0.5 * RSS" else "KL divergence",
    "; rel_err_fro = ||V - WH||_F / ||V||_F of the best run\n", sep = "")
print(summary_tab, row.names = FALSE)

## ---- Rescale factors for interpretation ------------------------------------
# NMF has a scale ambiguity (W D, D^-1 H). Put each signature (row of H) on a
# sum-to-one scale and move the scale into the columns of W, so W holds the
# mutation counts (or proportions) attributed to each component per sample.
rescale_factors <- function(W, H) {
  s <- rowSums(H)
  list(W = sweep(W, 2, s, "*"), H = sweep(H, 1, s, "/"))
}
fits <- lapply(fits, function(f) { rf <- rescale_factors(f$W, f$H); f$W <- rf$W; f$H <- rf$H; f })

## ---- Compare the decompositions across methods -----------------------------
ref <- fits[[1]]
cat("\nMatched cosine similarity of the best-run signatures to", ref$method, ":\n")
for (mt in methods[-1]) {
  S  <- cosine(t(ref$H), t(fits[[mt]]$H))
  mi <- greedy_match(S)
  cat(sprintf("  %-5s: %s\n", mt,
              paste(sprintf("%.3f", S[cbind(seq_len(r), mi)]), collapse = "  ")))
}

## ---- Plots for Stage B -----------------------------------------------------
cols_m <- c(MU = "#1b9e77", HALS = "#d95f02", GCD = "#7570b3", CCD = "#7570b3", PQN = "#e7298a")
loss_lab <- if (loss_type == "frobenius") "0.5 * RSS" else "KL divergence"
pdf(outf("nmf_comparison.pdf"), width = 10, height = 7)

# (0) Spread of the final error over restarts, per update rule
par(mfrow = c(1, 1), mar = c(4.5, 5, 3, 1))
fl <- lapply(res, `[[`, "final_loss")
boxplot(fl, col = adjustcolor(cols_m[methods], 0.5), border = cols_m[methods],
        ylab = paste("Final error over restarts:", loss_lab),
        main = sprintf("Spread over %d restarts (r = %d, %s loss)", n_restarts_final, r, loss_type))
for (i in seq_along(methods)) stripchart(fl[[i]], at = i, add = TRUE, vertical = TRUE,
                                         method = "jitter", pch = 16, cex = 0.7)

# (1) Convergence of the best restart: error vs iteration and vs time
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
ymin <- min(sapply(fits, `[[`, "final_loss"))
off  <- function(l) pmax(l - ymin, 0) + 1e-3 * ymin
yl   <- range(unlist(lapply(fits, function(f) off(f$loss))))
xmax <- max(sapply(fits, `[[`, "iters"))
plot(NA, xlim = c(0, xmax), ylim = yl, log = "y",
     xlab = "Iteration", ylab = "error - best final error (log scale, offset)",
     main = "Convergence per iteration (best restart)")
for (mt in methods) lines(0:fits[[mt]]$iters, off(fits[[mt]]$loss), col = cols_m[mt], lwd = 2)
legend("topright", methods, col = cols_m[methods], lwd = 2, bty = "n")
tmax <- max(sapply(fits, function(f) tail(f$time, 1)))
plot(NA, xlim = c(0, tmax), ylim = yl, log = "y",
     xlab = "Seconds (update time only)", ylab = "error - best final error (log scale, offset)",
     main = "Convergence per second (best restart)")
for (mt in methods) lines(fits[[mt]]$time, off(fits[[mt]]$loss), col = cols_m[mt], lwd = 2)

# (2) Signatures (rows of H) for each method, channels grouped by substitution
chan   <- colnames(V)
sub    <- sub(".*\\[(.>.)\\].*", "\\1", chan)
five   <- substr(chan, 1, 1)
three  <- substr(chan, nchar(chan), nchar(chan))
ord    <- order(factor(sub, levels = c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")), five, three)
sub_col <- c("C>A" = "#03BCEE", "C>G" = "#010101", "C>T" = "#E32926",
             "T>A" = "#999999", "T>C" = "#A1CE63", "T>G" = "#EBC6C4")
for (mt in methods) {
  par(mfrow = c(r, 1), mar = c(2, 4, 1.5, 1), oma = c(0, 0, 2, 0))
  for (j in seq_len(r)) {
    barplot(fits[[mt]]$H[j, ord], col = sub_col[sub[ord]], border = NA,
            names.arg = NA, ylab = paste("Comp.", j))
  }
  mtext(sprintf("%s: signatures (rows of H), channels grouped by substitution type", mt),
        outer = TRUE, font = 2)
  legend("topright", names(sub_col), fill = sub_col, horiz = TRUE, bty = "n", cex = 0.8)
}

# (3) Average share of each component per cohort (rows of W)
par(mfrow = c(1, 1), mar = c(4.5, 4.5, 3, 1), oma = c(0, 0, 0, 0))
for (mt in methods) {
  Ws <- sweep(fits[[mt]]$W, 1, rowSums(fits[[mt]]$W), "/")
  share <- sapply(c("BRCA", "LIVER"), function(g) colMeans(Ws[cohort == g, , drop = FALSE]))
  barplot(share, beside = TRUE, col = seq_len(r) + 1, ylim = c(0, 1),
          ylab = "Mean share of sample's mutations",
          main = sprintf("%s: mean component share per cohort", mt))
  legend("topright", paste("Comp.", seq_len(r)), fill = seq_len(r) + 1, bty = "n")
}
dev.off()

## ---- Save results ----------------------------------------------------------
saveRDS(list(settings = list(loss_type = loss_type, normalize = normalize, seed = seed,
                             methods = methods, r_range = r_range, rank_method = rank_method,
                             n_restarts_rank = n_restarts_rank,
                             n_restarts_final = n_restarts_final, r_uik = r_uik,
                             r_used = r_star, max_iter = max_iter, tol = tol,
                             win_T = win_T, win_delta = win_delta),
             rank_curve = rank_tab, summary = summary_tab, fits = fits, restarts = res),
        outf("nmf_results.rds"))
write.csv(summary_tab, outf("nmf_summary.csv"), row.names = FALSE)
cat("\nSaved (prefix ", loss_type, "_): rank_selection.pdf, rank_curve.csv, nmf_comparison.pdf, nmf_results.rds, nmf_summary.csv\n", sep = "")
