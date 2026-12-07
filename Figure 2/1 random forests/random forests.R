suppressMessages({ library(ranger); library(spdep) })

y <- read.csv("index_data.csv", colClasses = c(geoid = "character"))
clim <- read.csv("county_climate.csv", colClasses = c(geoid = "character"))
lu <- read.csv("county_landcover.csv", colClasses = c(geoid = "character"))
fold <- read.csv("spatial_folds.csv", colClasses = c(geoid = "character"))
nbt <- read.csv("county_neighbors.csv", colClasses = "character")

y <- y[!duplicated(y[c("geoid", "season")]), ]
geoids <- unique(y$geoid)
stopifnot(identical(fold$geoid, geoids))
fold <- fold$fold

clim_vars <- c("tmax", "tmin", "rmax", "rmin", "ppt", "ppt_prev")
lu_vars <- c("water", "developed", "forest", "shrub_grass", "pasture", "crops", "wetland")
preds <- c(clim_vars, lu_vars)
groups <- c(setNames(as.list(preds), preds),
            list(Temperature = c("tmax", "tmin"), Humidity = c("rmax", "rmin"), Precipitation = c("ppt", "ppt_prev"),
                 Climate = clim_vars, `Land cover` = lu_vars))
indices <- c("all", "dabbling", "diving", "seaduck", "geese")
seasons <- c("Spring", "Summer", "Fall", "Winter")
grid <- expand.grid(mtry = c(2, 4, 7, 10, 13), min.node.size = c(5, 10, 20, 40))

nb <- structure(lapply(geoids, function(g) {
  i <- match(nbt$neighbor[nbt$geoid == g], geoids)
  if (length(i)) sort(i) else 0L
}), class = "nb", region.id = geoids)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

model_data <- function(index, season) {
  ys <- y[y$season == season, ]
  cs <- clim[clim$season == season, ]
  d <- data.frame(geoid = geoids, y = ys[[paste0(index, "_mean")]][match(geoids, ys$geoid)],
                  cs[match(geoids, cs$geoid), clim_vars], lu[match(geoids, lu$geoid), lu_vars])
  rownames(d) <- NULL
  d
}
fit_rf <- function(d, hp, trees = 500, ...)
  ranger(x = d[preds], y = d$y, num.trees = trees, mtry = hp$mtry, min.node.size = hp$min.node.size, seed = 1, ...)
cv_pred <- function(d, f, hp) {
  p <- numeric(nrow(d))
  for (k in unique(f)) p[f == k] <- predict(fit_rf(d[f != k, ], hp), d[f == k, preds])$predictions
  p
}
tune <- function(d, f) {
  rmse <- apply(grid, 1, function(g) sqrt(mean((d$y - cv_pred(d, f, as.list(g)))^2)))
  as.list(grid[which.min(rmse), ])
}
perf <- function(obs, pred) c(R2 = 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2),
                              RMSE = sqrt(mean((obs - pred)^2)), MAE = mean(abs(obs - pred)),
                              rho = cor(obs, pred, method = "spearman"))
perm_imp <- function(m, test, nperm = 10) {
  mse0 <- mean((test$y - predict(m, test[preds])$predictions)^2)
  sapply(groups, function(g) {
    mse <- replicate(nperm, {
      t2 <- test
      t2[g] <- t2[sample(nrow(t2)), g, drop = FALSE]
      mean((test$y - predict(m, t2[preds])$predictions)^2)
    })
    100 * (mean(mse) - mse0) / mse0
  })
}
mi <- function(r) {
  t <- moran.test(r, lw, zero.policy = TRUE)
  c(I = unname(t$estimate[1]), p = t$p.value)
}

res <- list()
for (s in seasons) for (ix in indices) {
  set.seed(2023)
  d <- model_data(ix, s)
  pred_sp <- numeric(nrow(d))
  hp_outer <- list()
  imp <- list()
  for (k in sort(unique(fold))) {
    tr <- fold != k
    hp <- tune(d[tr, ], fold[tr])
    m <- fit_rf(d[tr, ], hp)
    pred_sp[!tr] <- predict(m, d[!tr, preds])$predictions
    hp_outer[[k]] <- data.frame(fold = k, hp)
    imp[[k]] <- data.frame(fold = k, var = names(groups), pct_inc_mse = perm_imp(m, d[!tr, ]))
  }
  fold_r2 <- sapply(sort(unique(fold)), function(k) perf(d$y[fold == k], pred_sp[fold == k])["R2"])
  hp <- tune(d, fold)
  final <- fit_rf(d, hp, trees = 1000, importance = "permutation", quantreg = TRUE)
  rfold <- sample(rep(1:5, length.out = nrow(d)))
  pred_rn <- cv_pred(d, rfold, hp)
  te <- sample(nrow(d), round(nrow(d) / 5))
  pred_41 <- predict(fit_rf(d[-te, ], hp), d[te, preds])$predictions
  tag <- data.frame(index = ix, season = s)
  res[[length(res) + 1]] <- list(
    hp_final = data.frame(tag, hp),
    hp_outer = data.frame(tag, do.call(rbind, hp_outer)),
    cv = data.frame(tag, rbind(
      data.frame(cv = "spatial block 5-fold (nested)", t(perf(d$y, pred_sp)), R2_fold_mean = mean(fold_r2), R2_fold_sd = sd(fold_r2)),
      data.frame(cv = "random 5-fold", t(perf(d$y, pred_rn)), R2_fold_mean = NA, R2_fold_sd = NA),
      data.frame(cv = "random 4:1 split", t(perf(d$y[te], pred_41)), R2_fold_mean = NA, R2_fold_sd = NA),
      data.frame(cv = "OOB (final model)", t(perf(d$y, final$predictions)), R2_fold_mean = NA, R2_fold_sd = NA))),
    imp_cv = data.frame(tag, do.call(rbind, imp)),
    moran = data.frame(tag, rbind(data.frame(resid = "spatial CV", t(mi(d$y - pred_sp))),
                                  data.frame(resid = "OOB (final model)", t(mi(d$y - final$predictions))))),
    pred = data.frame(tag, geoid = d$geoid, fold = fold, y = d$y, pred_spatial_cv = pred_sp, pred_oob = final$predictions))
}

out <- c(hp_final = "rf_hyperparameters.csv", hp_outer = "rf_hyperparameters_outer_folds.csv",
         cv = "rf_cv_performance.csv", imp_cv = "rf_spatial_cv_importance.csv",
         moran = "rf_residual_moran.csv", pred = "rf_predictions.csv")
for (p in names(out)) write.csv(do.call(rbind, lapply(res, `[[`, p)), out[[p]], row.names = FALSE)
