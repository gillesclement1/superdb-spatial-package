# The reference values of spatial.p_adjust and spatial.gi_star_perm, computed by R from the test data of this
# directory (pvals.jsonl, hex.jsonl).
# usage: Rscript validation/hotspots/reference.R validation/hotspots > validation/hotspots/expected-r.jsonl
# Optional: validate.sh compares the package with the file this writes, which is in the repository.  Needs R with
# spdep (1.4-3), e1071 and jsonlite.
# Each line is a JSON record {t, key, ...}: t the test.  Numbers with 17 significant digits.
#
# Two kinds of checks for the permutations, as for spatial.lisa_perm (validation/geostat/reference2.R).  "exact": R
# applies localG_perm's statistic to the draws of the package's generator (written again here another way), so
# every number must agree; "mc": spdep's own localG_perm with R's generator, whose p-values differ from the
# package's by the Monte Carlo error only.
# The neighbours of the hexagons are found here from the distances between their centres (within K columns, K <= 6),
# not from their c and r as spatial.weights_hex does.
suppressMessages({ library(spdep); library(jsonlite) })
args <- commandArgs(trailingOnly = TRUE)
d <- if (length(args) > 0) args[1] else "validation/hotspots"
num <- function(x) if (is.null(x) || length(x) == 0 || is.na(x)) "null" else if (is.character(x)) toJSON(x, auto_unbox = TRUE) else if (!is.finite(x)) "null" else sprintf("%.17g", x)
out <- function(...) {
  l <- list(...)
  cat("{", paste(sprintf("\"%s\":%s", names(l), sapply(l, num)), collapse = ","), "}\n", sep = "")
}
rd <- function(f) stream_in(file(file.path(d, f)), verbose = FALSE, simplifyVector = FALSE)

# ---------------------------------------------------------------- p.adjust
pv <- rd("pvals.jsonl")
sets <- unique(sapply(pv, function(r) r$set))
for (s in sets) {
  rs <- Filter(function(r) r$set == s, pv)
  p <- sapply(rs, function(r) if (is.null(r$p)) NA_real_ else r$p)
  for (m in c("BH", "fdr", "holm")) {
    q <- p.adjust(p, m)
    for (i in seq_along(q)) out(t = "p_adjust", key = paste(s, m, rs[[i]]$i), p_adj = q[i])
  }
}

# ---------------------------------------------------------------- the generator, one stream per seed
# x * y mod m for x, y < m < 2^31, exact in doubles (y in halves)
mm <- function(x, y, m) { yh <- y %/% 65536; yl <- y %% 65536; ((x * yh) %% m * 65536 %% m + x * yl %% m) %% m }
powm <- function(a, e, m) { r <- 1; while (e > 0) { if (e %% 2 == 1) r <- mm(r, a, m); a <- mm(a, a, m); e <- e %/% 2 }; r }
M1 <- 2147483563; M2 <- 2147483399
stream <- function(seed) {
  j1 <- 40014; j2 <- 40692
  for (t in 1:40) { j1 <- mm(j1, j1, M1); j2 <- mm(j2, j2, M2) }
  c(mm(powm(j1, seed, M1), 12345, M1), mm(powm(j2, seed, M2), 12345, M2))
}
draws <- function(st, d0, len) {
  s1 <- mm(st[1], powm(40014, d0, M1), M1); s2 <- mm(st[2], powm(40692, d0, M2), M2)
  u <- numeric(len)
  for (t in 1:len) {
    s1 <- mm(40014, s1, M1); s2 <- mm(40692, s2, M2)
    z <- (s1 - s2) %% 2147483562; if (z == 0) z <- 2147483562
    u[t] <- z / 2147483563
  }
  u
}
snap <- function(s, o) ifelse(abs(s - o) <= 1e-12 * pmax(abs(s), abs(o)), o, s)

# ---------------------------------------------------------------- the hexagons and their neighbours
hx <- rd("hex.jsonl")
ids <- sapply(hx, function(r) r$id)
stopifnot(!is.unsorted(ids))
cc <- sapply(hx, function(r) r$c); rr <- sapply(hx, function(r) r$r); cnt <- sapply(hx, function(r) r$n)
n <- length(ids)
# centres of hexagons of side 1: columns sqrt(3) apart, rows 1.5 apart, odd rows shifted by half a column
cx <- cc * sqrt(3) + ifelse(abs(rr %% 2) == 1, sqrt(3) / 2, 0); cy <- 1.5 * rr
nbk <- function(k) {
  nb <- lapply(1:n, function(i) {
    j <- which(sqrt((cx - cx[i])^2 + (cy - cy[i])^2) <= k * sqrt(3) + 1e-9)
    j <- j[j != i]
    if (length(j) == 0) 0L else as.integer(sort(j))
  })
  class(nb) <- "nb"; attr(nb, "region.id") <- as.character(ids)
  nb
}
nb1 <- nbk(1); nb2 <- nbk(2)
lws <- list(h1 = nb2listw(include.self(nb1), style = "B", zero.policy = TRUE),
            h2 = nb2listw(include.self(nb2), style = "B", zero.policy = TRUE),
            h2w = nb2listw(include.self(nb2), style = "W", zero.policy = TRUE))
for (w in names(lws)) out(t = "weights", key = w, pairs = sum(card(lws[[w]]$neighbours)))

# ---------------------------------------------------------------- localG_perm
# exact: simulation p of unit k (from 0) keeps its own value and draws its C_k other neighbours' values from the
# other units, slot s from draw (k nsim + p) Cmax + s; the other neighbours in increasing order
gstar_perm_exact <- function(x, lw, nsim, seed) {
  st <- stream(seed)
  nb <- lw$neighbours
  others <- lapply(1:n, function(i) nb[[i]][nb[[i]] != i])
  crd <- sapply(others, length); cmax <- max(crd)
  xs <- sum(x)
  r <- matrix(NA, n, 9)
  for (i in 1:n) {
    wi <- lw$weights[[i]]; wii <- wi[nb[[i]] == i]; wo <- wi[nb[[i]] != i]
    g <- (wii * x[i] + sum(wo * x[others[[i]]])) / xs
    r[i, 1] <- g
    if (crd[i] == 0) next
    x_i <- x[-i]
    res_p <- sapply(0:(nsim - 1), function(p) {
      u <- draws(st, ((i - 1) * nsim + p) * cmax, crd[i])
      (wii * x[i] + sum(wo * x_i[floor(u * (n - 1)) + 1])) / xs
    })
    sn <- snap(res_p, g)
    xrank <- rank(c(sn, g))[nsim + 1]
    rnk0 <- sum(sn >= g); rnk <- min(rnk0, nsim - rnk0)
    gr <- punif((1:(nsim + 1)) / (nsim + 1), 0, 1, lower.tail = FALSE); ts <- pmin(gr, rev(gr)) * 2
    z <- (g - mean(res_p)) / sqrt(var(res_p))
    r[i, 2:9] <- c(mean(res_p), var(res_p), z, 2 * pnorm(abs(z), lower.tail = FALSE), ts[as.integer(xrank)],
                   (rnk + 1) / (nsim + 1), e1071::skewness(res_p), e1071::kurtosis(res_p))
  }
  r
}
for (w in names(lws)) {
  for (f in c("n", "l")) {
    x <- if (f == "n") cnt * 1.0 else log(1 + cnt)
    r <- gstar_perm_exact(x, lws[[w]], 199, 7)
    for (i in 1:n) out(t = "gi_star_perm", key = paste(w, f, ids[i]), g = r[i, 1], e_g = r[i, 2], var_g = r[i, 3],
                       z = r[i, 4], p = r[i, 5], p_sim = r[i, 6], p_folded = r[i, 7], skewness = r[i, 8], kurtosis = r[i, 9])
    # mc: spdep's localG_perm with R's generator, 9999 simulations (an island has none here: left out)
    set.seed(20261229)
    lg <- attr(localG_perm(x, lws[[w]], nsim = 9999, zero.policy = TRUE), "internals")
    for (i in 1:n) if (card(nb1)[i] > 0) out(t = "gi_star_perm_r", key = paste(w, f, ids[i]), g = lg[i, 1], e_g = lg[i, 2],
                                             var_g = lg[i, 3], p_folded = lg[i, 7])
  }
}
