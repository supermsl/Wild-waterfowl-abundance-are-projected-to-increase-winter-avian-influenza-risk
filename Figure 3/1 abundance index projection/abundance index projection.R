suppressMessages(library(ranger))

y <- read.csv("index_data.csv", colClasses = c(geoid = "character"))
clim <- read.csv("county_climate.csv", colClasses = c(geoid = "character"))
lu <- read.csv("county_landcover.csv", colClasses = c(geoid = "character"))
hp_all <- read.csv("rf_hyperparameters.csv")
maca <- read.csv("maca_county_seasonal.csv", colClasses = c(geoid = "character"))

y <- y[!duplicated(y[c("geoid", "season")]), ]
geoids <- unique(y$geoid)
clim_vars <- c("tmax", "tmin", "rmax", "rmin", "ppt", "ppt_prev")
lu_vars <- c("water", "developed", "forest", "shrub_grass", "pasture", "crops", "wetland")
preds <- c(clim_vars, lu_vars)
seasons <- c("Spring", "Summer", "Fall", "Winter")

b <- maca[maca$period == "base", ]
fut <- maca[maca$period != "base", ]
bs <- b[match(paste(fut$gcm, fut$rcp, fut$season, fut$geoid), paste(b$gcm, b$rcp, b$season, b$geoid)), ]
o <- clim[match(paste(fut$season, fut$geoid), paste(clim$season, clim$geoid)), ]
dl <- fut
for (v in c("tmax", "tmin")) dl[[v]] <- o[[v]] + fut[[v]] - bs[[v]]
for (v in c("rmax", "rmin")) dl[[v]] <- pmin(100, pmax(0, o[[v]] + fut[[v]] - bs[[v]]))
for (v in c("ppt", "ppt_prev")) {
  add <- bs[[v]] < 1
  dl[[v]] <- ifelse(add, pmax(0, o[[v]] + fut[[v]] - bs[[v]]), o[[v]] * pmin(5, fut[[v]] / pmax(bs[[v]], 1)))
}

model_data <- function(index, season) {
  ys <- y[y$season == season, ]
  cs <- clim[clim$season == season, ]
  d <- data.frame(geoid = geoids, y = ys[[paste0(index, "_mean")]][match(geoids, ys$geoid)],
                  cs[match(geoids, cs$geoid), clim_vars], lu[match(geoids, lu$geoid), lu_vars])
  rownames(d) <- NULL
  d
}

out <- list()
for (se in seasons) {
  d <- model_data("all", se)
  hp <- hp_all[hp_all$index == "all" & hp_all$season == se, ]
  set.seed(2023)
  m <- ranger(x = d[preds], y = d$y, num.trees = 1000, mtry = hp$mtry, min.node.size = hp$min.node.size,
              seed = 1, keep.inbag = TRUE)
  inb <- do.call(cbind, m$inbag.counts) == 0
  pred_oob <- function(x, rows) {
    p <- predict(m, x, predict.all = TRUE)$predictions
    rowSums(p * inb[rows, ]) / rowSums(inb[rows, ])
  }
  p_obs <- pred_oob(d[preds], seq_len(nrow(d)))
  X <- dl[dl$season == se, ]
  rownames(X) <- NULL
  r <- match(X$geoid, d$geoid)
  nd <- cbind(X[clim_vars], d[r, lu_vars])[preds]
  rownames(nd) <- NULL
  X$pred <- NA_real_
  for (ss in split(seq_len(nrow(X)), paste(X$gcm, X$rcp, X$period))) X$pred[ss] <- pred_oob(nd[ss, ], r[ss])
  out[[se]] <- data.frame(season = se, X[c("gcm", "rcp", "period", "geoid")],
                          dz = signif((X$pred - p_obs[r]) / sd(d$y), 10))
}

write.csv(do.call(rbind, out), "index_change_gcm.csv", row.names = FALSE)
