############################################################
## Indego departure-time clustering with MFM_MN.R
## Each observation = one unit's 24 (hour) x 7 (day) matrix
############################################################
library(data.table)
source("C:/Users/bdoc1/Downloads/MFM_MN.R")          # your uploaded file (keep it in the working dir)

## ---------- 1. EDIT THESE ----------
trips_file <- "C:/Users/bdoc1/OneDrive/Classwork/Temple F2/Optimization/indego_merged.csv"   # the merged CSV exported from Python
time_col   <- "start_time"          # departure timestamp column
unit_col   <- "start_station"       # what you are clustering (station, bike_id, ...)
min_trips  <- 4000                   # drop units with too few trips (noisy matrices)
tz         <- "America/New_York"
## -----------------------------------

trips <- fread(trips_file)
trips[, ts   := as.POSIXct(get(time_col), tz = tz)]
trips <- trips[!is.na(ts)]
trips[, hour := hour(ts) + 1L]                 # 1..24  -> rows
trips[, dow  := (wday(ts) + 5L) %% 7L + 1L]    # Mon=1 ... Sun=7 -> columns
trips[, unit := get(unit_col)]

## ---------- 2. Build the 24 x 7 x n array ----------
counts <- trips[, .N, by = .(unit, hour, dow)]
tot    <- counts[, .(total = sum(N)), by = unit][total >= min_trips]
counts <- counts[unit %in% tot$unit]
units  <- sort(tot$unit)
n <- length(units); p <- 24; q <- 7
cat("Number of observations (n):", n, "\n")
if (n > 400) warning("MFM_MxN_general hardcodes tmax = 400+10 for VN; raise it in the function.")

data <- array(0, dim = c(p, q, n))
for (r in seq_len(nrow(counts))) {
  k <- match(counts$unit[r], units)
  data[counts$hour[r], counts$dow[r], k] <- counts$N[r]
}

## Matrix normal is a continuous model, so don't feed it raw counts.
## Option A (shape only): share of each unit's trips falling in each hour/day cell,
## then square-root to stabilise variance. Clusters = "when" not "how much".
for (k in 1:n) data[, , k] <- sqrt(data[, , k] / sum(data[, , k]))
## Option B (shape + volume): data[,,k] <- sqrt(data[,,k]) instead.

## Centre/scale so the priors below are sensible
mu <- mean(data); s <- sd(data)
data <- (data - mu) / s

## ---------- 3. Hyperparameters (dimensions matter!) ----------
## alpha, psi are scalars; beta must be p x p and rho q x q, because the code does
## riwish(2*alpha, 2*beta) and  matrix(0,p,p) + 2*beta.
## riwish needs df > dim - 1:  2*alpha > 23   and   2*psi > 6.
alpha <- 15; beta <- diag(p)       # U ~ IW(2*alpha, 2*beta)   (24 x 24, hours)
psi   <- 5;  rho  <- diag(q)       # V ~ IW(2*psi,  2*rho)     (7 x 7, days)
GAMMA <- 1
M0     <- apply(data, c(1, 2), mean)       # 24 x 7  (≈ 0 after centering)
## Smooth-in-time prior on hours (AR(1)-type) and a simple one for days:
Sigma0 <- 0.5^abs(outer(1:p, 1:p, "-"))    # 24 x 24
Omega0 <- 0.5^abs(outer(1:q, 1:q, "-"))    # 7 x 7  (use diag(q) if you prefer no day-to-day smoothing)

## ---------- 4. Fit ----------
set.seed(3)
## Start with the equal-covariance version: clusters differ in their MEAN pattern
## (commuter vs. leisure etc.) but share U and V. Much cheaper than the general one.
fit <- MFM_MxN_equal_cov(data, niterations = 200, alpha = alpha, beta = beta,
                         psi = psi, rho = rho, GAMMA = GAMMA,
                         M0 = M0, Sigma0 = Sigma0, Omega0 = Omega0,
                         initNClusters = 8, MLE.initial = FALSE)

## General version (each cluster gets its own U, V) -- slower:
# fit <- MFM_MxN_general(data, 200, alpha, beta, psi, rho, GAMMA, M0, Sigma0, Omega0,
#                        initNClusters = 5, VN = 0, m = 5)   # VN is recomputed inside

## ---------- 5. Summarise ----------
burn  <- 100
dahl  <- getDahl(fit, burn)
z     <- dahl$zout
M_hat <- dahl$Mout
table(z)

## Number of clusters over iterations (trace plot)
k_trace <- sapply(fit$Iterates, function(x) length(unique(x$zout)))
plot(k_trace, type = "l", xlab = "iteration", ylab = "# clusters")

## Cluster-mean heatmaps (back on the original scale)
par(mfrow = c(2, ceiling(dim(M_hat)[3] / 2)))
for (r in seq_len(dim(M_hat)[3])) {
  image(t(M_hat[, , r][24:1, ]) * s + mu, axes = FALSE,
        main = paste0("Cluster ", r, " (n=", sum(z == r), ")"))
  axis(1, at = seq(0, 1, length.out = 7), labels = c("M","T","W","Th","F","Sa","Su"))
  axis(2, at = seq(0, 1, length.out = 4), labels = c(23, 16, 8, 0), las = 1)
}

## Total departures per station (computed from all trips, before the min_trips filter)
all_tot <- trips[, .(rides_started = .N), by = unit]

## Cluster assignments
out <- data.table(unit = units, cluster = z)
out <- merge(all_tot, out, by = "unit", all.x = TRUE)   # keeps excluded stations, cluster = NA
out[, included := !is.na(cluster)]
setorder(out, cluster, -rides_started)
fwrite(out, "indego_clusters8.csv")
tot[order(total)][30:50]                     # lowest-volume stations
summary(tot$total)                          # overall distribution
tot[unit %in% out[cluster != names(which.max(table(z))), unit], total]   
set.seed(1)
trips[, half := sample(1:2, .N, replace = TRUE)]
rel <- trips[unit %in% tot$unit, {
  m <- dcast(.SD[, .N, by = .(hour, dow, half)], hour + dow ~ half, value.var = "N", fill = 0)
  .(r = cor(sqrt(m[["1"]]), sqrt(m[["2"]])), total = .N)
}, by = unit]
plot(rel$total, rel$r, log = "x", xlab = "trips", ylab = "split-half correlation")
