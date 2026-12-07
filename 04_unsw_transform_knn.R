library(tidyverse)
library(caret)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("models", showWarnings = FALSE)

train <- readRDS("data/processed/unsw_train.rds")
test  <- readRDS("data/processed/unsw_test.rds")
targets   <- c("label", "attack_cat")
drop_cols <- c("stcpb", "dtcpb")                     # random TCP sequence numbers

skewness <- function(x) { s <- sd(x); if (is.na(s) || s == 0) return(0); mean((x - mean(x))^3) / s^3 }
construct <- function(d) d %>% mutate(
  bytes_ratio = sbytes / (dbytes + 1), pkts_ratio = spkts / (dpkts + 1),   # +1 avoids division by 0
  total_bytes = sbytes + dbytes,       total_pkts = spkts + dpkts)

# 1. Selection + 2. Construction
train <- construct(select(train, -all_of(drop_cols))); test <- construct(select(test, -all_of(drop_cols)))
cat("Dropped:", paste(drop_cols, collapse = ", "), "| Constructed: bytes_ratio, pkts_ratio, total_bytes, total_pkts\n")

feat      <- setdiff(names(train), targets)
num_cols  <- feat[sapply(train[feat], is.numeric)]
bin_cols  <- num_cols[sapply(train[num_cols], function(x) n_distinct(x) <= 2)]
cont_cols <- setdiff(num_cols, bin_cols)
fac_cols  <- feat[sapply(train[feat], is.factor)]
cat("Continuous:", length(cont_cols), "| Binary:", length(bin_cols), "| Nominal:", length(fac_cols), "\n")
raw_plot <- train$sbytes

# 3. Log transform of skewed attributes (skewness > 1, learned on train)
sk <- sapply(train[cont_cols], skewness)
log_cols <- cont_cols[sk > 1 & sapply(train[cont_cols], min) >= 0]
train[log_cols] <- lapply(train[log_cols], log1p)
test[log_cols]  <- lapply(test[log_cols], function(v) log1p(pmax(v, 0)))
cat("Log-transformed:", length(log_cols), "of", length(cont_cols), "\n")
log_plot <- train$sbytes

# 4. IQR capping (bounds learned on train; skipped when IQR = 0)
caps <- list(); n_capped <- setNames(rep(0, length(cont_cols)), cont_cols)
for (col in cont_cols) {
  q <- unname(quantile(train[[col]], c(0.25, 0.75))); iqr <- q[2] - q[1]
  if (iqr == 0) next
  lo <- q[1] - 1.5 * iqr; hi <- q[2] + 1.5 * iqr
  n_capped[col] <- sum(train[[col]] < lo | train[[col]] > hi)
  train[[col]] <- pmin(pmax(train[[col]], lo), hi); test[[col]] <- pmin(pmax(test[[col]], lo), hi)
  caps[[col]] <- c(lo = lo, hi = hi)
}
cat("Capped values:", sum(n_capped), "in", sum(n_capped > 0), "attributes | skipped (IQR = 0):",
    length(cont_cols) - length(caps), "\n")

# 5. Min-max normalization (lecture formula, min/max learned on train)
scale_cols <- c(cont_cols, bin_cols)
mins <- sapply(train[scale_cols], min); maxs <- sapply(train[scale_cols], max)
for (col in scale_cols) {
  mn <- mins[col]; mx <- maxs[col]
  f <- function(v) if (mx > mn) pmin(pmax((v - mn) / (mx - mn), 0), 1) else v * 0
  train[[col]] <- f(train[[col]]); test[[col]] <- f(test[[col]])
}

# 6. One-hot encoding of nominal attributes
dv <- dummyVars(~ ., data = train[fac_cols], fullRank = FALSE)
num_train <- bind_cols(train[setdiff(feat, fac_cols)], as_tibble(predict(dv, train[fac_cols])), train[targets])
num_test  <- bind_cols(test[setdiff(feat, fac_cols)],  as_tibble(predict(dv, test[fac_cols])),  test[targets])
cat("KNN-ready data:", nrow(num_train), "x", ncol(num_train), "| NA:", sum(is.na(num_train)) + sum(is.na(num_test)), "\n")

saveRDS(num_train, "data/processed/unsw_train_num.rds")
saveRDS(num_test,  "data/processed/unsw_test_num.rds")
saveRDS(list(drop_cols = drop_cols, log_cols = log_cols, caps = caps, mins = mins, maxs = maxs, dummy = dv),
        "models/unsw_preprocess_params.rds")
write_csv(tibble(attribute = cont_cols, skewness = round(sk, 2), log = cont_cols %in% log_cols, n_capped = n_capped),
          "results/tables/transform_summary_unsw.csv")

fig <- tibble(`1. raw` = raw_plot, `2. log(1+x)` = log_plot, `3. log + capped + min-max` = train$sbytes) %>%
  pivot_longer(everything()) %>%
  ggplot(aes(value)) + geom_histogram(bins = 50, fill = "steelblue") + facet_wrap(~ name, scales = "free") +
  labs(title = "UNSW-NB15: effect of the KNN transformation on 'sbytes'", x = NULL, y = "count") + theme_minimal()
ggsave("results/figures/transform_unsw_sbytes.png", fig, width = 10, height = 3.5)
cat("Saved KNN data, models/unsw_preprocess_params.rds, summary table and figure\n")