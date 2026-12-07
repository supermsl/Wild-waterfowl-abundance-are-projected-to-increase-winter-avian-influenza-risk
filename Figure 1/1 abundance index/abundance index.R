md <- read.csv("model_data.csv", colClasses = c(geoid = "character"))
sg <- read.csv("species_groups.csv", na.strings = "")

seasons <- c("Spring", "Summer", "Fall", "Winter")
groups <- list(all = sg$code,
               dabbling = sg$code[sg$group %in% "dabbling"],
               diving = sg$code[sg$group %in% "diving"],
               seaduck = sg$code[sg$group %in% "seaduck"],
               geese = sg$code[sg$group %in% "geese"])

out <- NULL
for (s in seasons) {
  base_rows <- md[md$season == s, c("geoid", "state", "county", "flock", "season", "count", "farms")]
  d1 <- md[md$flock == "Commercial" & md$season == s, ]
  scores <- data.frame(geoid = d1$geoid)
  for (ix in names(groups)) {
    A <- as.matrix(d1[, paste0(groups[[ix]], "_mean")])
    A1 <- A[, apply(A, 2, sd) > 0, drop = FALSE]
    scores[[paste0(ix, "_mean")]] <- rowMeans(log1p(A1))
    scores[[paste0(ix, "_mean_anyrange")]] <- rowSums(A > 0) > 0
  }
  out <- rbind(out, merge(base_rows, scores, by = "geoid", sort = FALSE))
}

write.csv(out, "index_data.csv", row.names = FALSE)
