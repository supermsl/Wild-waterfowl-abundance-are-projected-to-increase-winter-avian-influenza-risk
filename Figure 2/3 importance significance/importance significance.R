suppressMessages({ library(ranger); library(parallel) })

y <- read.csv("index_data.csv", colClasses = c(geoid = "character"))
clim <- read.csv("county_climate.csv", colClasses = c(geoid = "character"))
lu <- read.csv("county_landcover.csv", colClasses = c(geoid = "character"))
hp_all <- read.csv("rf_hyperparameters.csv")
obs <- read.csv("rf_oob_importance.csv")

y <- y[!duplicated(y[c("geoid", "season")]), ]
geoids <- unique(y$geoid)
clim_vars <- c("tmax", "tmin", "rmax", "rmin", "ppt", "ppt_prev")
lu_vars <- c("water", "developed", "forest", "shrub_grass", "pasture", "crops", "wetland")
preds <- c(clim_vars, lu_vars)
groups <- c(setNames(as.list(clim_vars), clim_vars),
            list(Temperature = c("tmax", "tmin"), Humidity = c("rmax", "rmin"), Precipitation = c("ppt", "ppt_prev"),
                 `Land cover` = lu_vars))
oob_vars <- names(groups)
indices <- c("all", "dabbling", "diving", "seaduck", "geese")
seasons <- c("Spring", "Summer", "Fall", "Winter")
n_null <- 100

model_data <- function(index, season) {
  ys <- y[y$season == season, ]
  cs <- clim[clim$season == season, ]
  d <- data.frame(geoid = geoids, y = ys[[paste0(index, "_mean")]][match(geoids, ys$geoid)],
                  cs[match(geoids, cs$geoid), clim_vars], lu[match(geoids, lu$geoid), lu_vars])
  rownames(d) <- NULL
  d
}
null_rep <- function(r, d, hp, seed) {
  set.seed(seed + r)
  d$y <- d$y[sample(nrow(d))]
  m <- ranger::ranger(x = d[preds], y = d$y, num.trees = 1000, mtry = hp$mtry, min.node.size = hp$min.node.size,
                      seed = seed + r, keep.inbag = TRUE, num.threads = 2)
  oob <- do.call(cbind, m$inbag.counts) == 0
  oob_pred <- function(x) rowSums(predict(m, x, predict.all = TRUE, num.threads = 2)$predictions * oob) / rowSums(oob)
  mse0 <- mean((d$y - oob_pred(d[preds]))^2)
  sapply(oob_vars, function(v) {
    g <- groups[[v]]
    mse <- replicate(10, {
      x <- d[preds]
      x[g] <- x[sample(nrow(x)), g, drop = FALSE]
      mean((d$y - oob_pred(x))^2)
    })
    mean(100 * (mse - mse0) / mse0)
  })
}

cl <- makeCluster(min(10, detectCores()))
clusterExport(cl, c("preds", "groups", "oob_vars"))
nul <- list()
for (ix in indices) for (se in seasons) {
  d <- model_data(ix, se)
  hp <- as.list(hp_all[hp_all$index == ix & hp_all$season == se, c("mtry", "min.node.size")])
  seed <- 1000 * match(ix, indices) + 100 * match(se, seasons)
  r <- parLapply(cl, seq_len(n_null), null_rep, d = d, hp = hp, seed = seed)
  nul[[length(nul) + 1]] <- do.call(rbind, lapply(seq_along(r), function(k)
    data.frame(index = ix, season = se, rep = k, var = oob_vars, pct_inc_mse = unname(r[[k]]))))
}
stopCluster(cl)
nul <- do.call(rbind, nul)
write.csv(nul, "rf_importance_null.csv", row.names = FALSE)

obs$p <- mapply(function(ix, se, v, x) {
  z <- nul$pct_inc_mse[nul$index == ix & nul$season == se & nul$var == v]
  (1 + sum(z >= x)) / (1 + length(z))
}, obs$index, obs$season, obs$var, obs$pct_inc_mse)
write.csv(obs, "rf_importance_pvalue.csv", row.names = FALSE)
