dz <- read.csv("index_change_gcm.csv", colClasses = c(geoid = "character"))
cf <- read.csv("bym2_coefficients.csv")

cf <- cf[cf$index == "all" & cf$outcome == "count", ]
gcms <- unique(dz$gcm)
geoids <- unique(dz$geoid)
scn <- unique(dz[c("rcp", "period")])

county <- list()
for (k in seq_len(nrow(cf))) for (s in seq_len(nrow(scn))) {
  x <- dz[dz$season == cf$season[k] & dz$rcp == scn$rcp[s] & dz$period == scn$period[s], ]
  Z <- matrix(NA_real_, length(geoids), length(gcms), dimnames = list(geoids, gcms))
  Z[cbind(match(x$geoid, geoids), match(x$gcm, gcms))] <- x$dz
  L <- cf$estimate[k] * Z
  med <- apply(L, 1, median)
  n_agree <- ifelse(med > 0, rowSums(L > 0), ifelse(med < 0, rowSums(L < 0), 0L))
  change_pct <- 100 * expm1(med)
  robust <- n_agree >= 15 & abs(change_pct) >= 5
  county[[length(county) + 1]] <- data.frame(
    flock = cf$flock[k], season = cf$season[k], rcp = scn$rcp[s], period = scn$period[s], geoid = geoids,
    beta = cf$estimate[k], credible = cf$credible[k], L_median = med, change_pct = change_pct, n_agree = n_agree,
    class = ifelse(robust, ifelse(med > 0, "increase", "decrease"), "no robust change"), row.names = NULL)
}
county <- do.call(rbind, county)

counts <- aggregate(cbind(n_increase = class == "increase", n_decrease = class == "decrease") ~
                      flock + season + rcp + period + beta + credible, county, sum)

write.csv(county, "outbreak_change_county.csv", row.names = FALSE)
write.csv(counts, "outbreak_change_counts.csv", row.names = FALSE)
