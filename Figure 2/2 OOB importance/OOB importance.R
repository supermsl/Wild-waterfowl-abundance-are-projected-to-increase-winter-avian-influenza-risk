suppressMessages(library(ranger))

y <- read.csv("index_data.csv", colClasses = c(geoid = "character"))
clim <- read.csv("county_climate.csv", colClasses = c(geoid = "character"))
lu <- read.csv("county_landcover.csv", colClasses = c(geoid = "character"))
hp_all <- read.csv("rf_hyperparameters.csv")

y <- y[!duplicated(y[c("geoid", "season")]), ]
geoids <- unique(y$geoid)
clim_vars <- c("tmax", "tmin", "rmax", "rmin", "ppt", "ppt_prev")
lu_vars <- c("water", "developed", "forest", "shrub_grass", "pasture", "crops", "wetland")
preds <- c(clim_vars, lu_vars)
groups <- c(setNames(as.list(clim_vars), clim_vars),
            list(Temperature = c("tmax", "tmin"), Humidity = c("rmax", "rmin"), Precipitation = c("ppt", "ppt_prev"),
                 `Land cover` = lu_vars))
indices <- c("all", "dabbling", "diving", "seaduck", "geese")
seasons <- c("Spring", "Summer", "Fall", "Winter")

model_data <- function(index, season) {
  ys <- y[y$season == season, ]
  cs <- clim[clim$season == season, ]
  d <- data.frame(geoid = geoids, y = ys[[paste0(index, "_mean")]][match(geoids, ys$geoid)],
                  cs[match(geoids, cs$geoid), clim_vars], lu[match(geoids, lu$geoid), lu_vars])
  rownames(d) <- NULL
  d
}
oob_pred <- function(m, x, oob) {
  p <- predict(m, x, predict.all = TRUE)$predictions
  rowSums(p * oob) / rowSums(oob)
}

res <- list()
for (ix in indices) for (se in seasons) {
  set.seed(2023)
  d <- model_data(ix, se)
  hp <- hp_all[hp_all$index == ix & hp_all$season == se, ]
  m <- ranger(x = d[preds], y = d$y, num.trees = 1000, mtry = hp$mtry, min.node.size = hp$min.node.size,
              seed = 1, keep.inbag = TRUE)
  oob <- do.call(cbind, m$inbag.counts) == 0
  mse0 <- mean((d$y - oob_pred(m, d[preds], oob))^2)
  res[[length(res) + 1]] <- do.call(rbind, lapply(names(groups), function(v) {
    g <- groups[[v]]
    mse <- replicate(10, {
      x <- d[preds]
      x[g] <- x[sample(nrow(x)), g, drop = FALSE]
      mean((d$y - oob_pred(m, x, oob))^2)
    })
    v100 <- 100 * (mse - mse0) / mse0
    data.frame(index = ix, season = se, var = v, pct_inc_mse = mean(v100), lo = min(v100), hi = max(v100))
  }))
}

write.csv(do.call(rbind, res), "rf_oob_importance.csv", row.names = FALSE)
