suppressMessages({ library(INLA); library(spdep); library(parallel) })

dat <- read.csv("index_data.csv", colClasses = c(geoid = "character"))
nbt <- read.csv("county_neighbors.csv", colClasses = "character")
wd <- getwd()

geoids <- unique(dat$geoid)
nb <- structure(lapply(geoids, function(g) {
  i <- match(nbt$neighbor[nbt$geoid == g], geoids)
  if (length(i)) sort(i) else 0L
}), class = "nb", region.id = geoids)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
g <- inla.read.graph(as(nb2mat(nb, style = "B", zero.policy = TRUE), "sparseMatrix"))

indices <- c("all", "dabbling", "diving", "seaduck", "geese")
seasons <- c("Spring", "Summer", "Fall", "Winter")
flocks <- c("Commercial", "Backyard")
tasks <- expand.grid(index = indices, season = seasons, flock = flocks,
                     outcome = c("count", "presence"), stringsAsFactors = FALSE)

fit_task <- function(i) {
  tk <- tasks[i, ]
  d <- dat[dat$flock == tk$flock & dat$season == tk$season, ]
  d <- d[match(geoids, d$geoid), ]
  d$lfarm <- as.numeric(scale(log(d$farms)))
  d$x <- as.numeric(scale(d[[paste0(tk$index, "_mean")]]))
  inr <- d[[paste0(tk$index, "_mean_anyrange")]] %in% c(TRUE, "TRUE")
  d$y <- if (tk$outcome == "count") d$count else as.integer(d$count > 0)
  d$sid <- as.integer(factor(d$state))
  d$cid <- seq_len(nrow(d))
  pc_prec <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)))
  bym_hyper <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)),
                    phi = list(prior = "pc", param = c(0.5, 2 / 3)))
  f <- y ~ x + lfarm + f(sid, model = "iid", hyper = pc_prec) +
    f(cid, model = "bym2", graph = g, scale.model = TRUE, constr = TRUE, hyper = bym_hyper)
  fam <- if (tk$outcome == "count") "nbinomial" else "binomial"
  m <- inla(f, data = d, family = fam, Ntrials = if (fam == "binomial") rep(1, nrow(d)) else NULL,
            control.predictor = list(compute = TRUE, link = 1))
  fx <- m$summary.fixed["x", ]
  hp <- m$summary.hyperpar
  mu <- m$summary.fitted.values$`0.5quant`[seq_len(nrow(d))]
  v <- if (fam == "binomial") mu * (1 - mu) else mu + mu^2 / hp[grep("size", rownames(hp)), "0.5quant"]
  r <- (d$y - mu) / sqrt(v)
  set.seed(42)
  mc <- moran.mc(r, lw, nsim = 999, zero.policy = TRUE)
  data.frame(tk, N_counties = nrow(d), n_outbreak_counties = sum(d$count > 0),
             n_outbreak_counties_in_range = sum(d$count > 0 & inr), n_outbreaks = sum(d$count),
             estimate = fx$mean, sd = fx$sd, CrI_low = fx$`0.025quant`, CrI_high = fx$`0.975quant`,
             P_pos = 1 - inla.pmarginal(0, m$marginals.fixed$x),
             moran_I_resid = unname(mc$statistic), moran_p_resid = mc$p.value,
             phi = hp[grep("Phi for cid", rownames(hp)), "0.5quant"],
             sd_county = 1 / sqrt(hp[grep("Precision for cid", rownames(hp)), "0.5quant"]),
             sd_state = 1 / sqrt(hp[grep("Precision for sid", rownames(hp)), "0.5quant"]))
}

setwd(tempdir())
cl <- makeCluster(min(10, detectCores()))
clusterExport(cl, c("tasks", "dat", "geoids", "g", "lw"))
invisible(clusterEvalQ(cl, {
  suppressMessages({ library(INLA); library(spdep) })
  setwd(tempdir())
  inla.setOption(num.threads = "2:1")
  NULL
}))
res <- do.call(rbind, parLapplyLB(cl, seq_len(nrow(tasks)), fit_task))
stopCluster(cl)
setwd(wd)

res$insufficient_data <- res$n_outbreak_counties_in_range < 5
res$credible <- res$CrI_low > 0 | res$CrI_high < 0
res$RR_or_OR <- exp(res$estimate)
res$RR_or_OR_low <- exp(res$CrI_low)
res$RR_or_OR_high <- exp(res$CrI_high)
res <- res[order(res$outcome, res$flock, match(res$season, seasons), match(res$index, indices)), ]
write.csv(res, "bym2_coefficients.csv", row.names = FALSE)
