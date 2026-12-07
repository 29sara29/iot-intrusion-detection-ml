library(tidyverse)
library(caret)

set.seed(42)
N_PER_CLASS <- 3000
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

files <- list.files("data/nbaiot", pattern = "\\.csv$", full.names = TRUE)
cat("Files found:", length(files), "(expected 11)\n")
inspect <- list(); samples <- list()

# ---------- 1. Inspect + clean each file, then sample (one file at a time) ----------
for (f in files) {
  cls <- sub("^[0-9]+\\.", "", sub("\\.csv$", "", basename(f)))
  d <- read_csv(f, show_col_types = FALSE)
  n_raw <- nrow(d)
  n_na  <- sum(!complete.cases(d))
  n_inf <- sum(apply(as.matrix(d), 1, function(r) any(is.infinite(r))))
  d <- d[complete.cases(d), ]
  d <- d[!apply(as.matrix(d), 1, function(r) any(is.infinite(r))), ]
  n_before_dup <- nrow(d)
  d <- distinct(d)
  n_dup <- n_before_dup - nrow(d)
  
  s <- d[sample(nrow(d), min(N_PER_CLASS, nrow(d))), ]
  s$class  <- cls
  s$botnet <- sub("\\..*$", "", cls)                       # benign / gafgyt / mirai
  s$label  <- ifelse(cls == "benign", "normal", "attack")
  samples[[cls]] <- s
  
  inspect[[cls]] <- tibble(class = cls, raw_rows = n_raw, rows_with_NA = n_na,
                           rows_with_inf = n_inf, duplicates = n_dup,
                           clean_rows = nrow(d), sampled = nrow(s))
  cat(sprintf("%-15s raw %7d | NA %d | inf %d | duplicates %6d | clean %7d | sampled %d\n",
              cls, n_raw, n_na, n_inf, n_dup, nrow(d), nrow(s)))
  rm(d); invisible(gc())
}
inspect <- bind_rows(inspect)
write_csv(inspect, "results/tables/nb_inspection.csv")

# ---------- 2. Combine and remove cross-class conflicts ----------
nb <- bind_rows(samples)
feat <- setdiff(names(nb), c("class", "botnet", "label"))
key  <- do.call(paste, c(nb[feat], sep = "|"))
conflict_keys <- tibble(key, class = nb$class) %>% distinct() %>%
  count(key) %>% filter(n > 1) %>% pull(key)
nb <- nb[!key %in% conflict_keys, ]
nb <- nb[!duplicated(do.call(paste, c(nb[feat], sep = "|"))), ]   # duplicates across files
cat("\nCombined sample:", nrow(nb), "rows | conflicting feature vectors removed:", length(conflict_keys), "\n")

# ---------- 3. Constant columns ----------
const <- feat[sapply(nb[feat], function(x) n_distinct(x) == 1)]
nb <- select(nb, -all_of(const)); feat <- setdiff(feat, const)
cat("Constant columns removed:", length(const), if (length(const)) paste0("(", paste(const, collapse = ", "), ")"), "\n")

# ---------- 4. Facts that guide the transformation ----------
skew <- function(x) { s <- sd(x); if (s == 0) 0 else mean((x - mean(x))^3) / s^3 }
sk   <- sapply(nb[feat], skew)
negs <- feat[sapply(nb[feat], function(x) min(x) < 0)]
cm   <- cor(nb[feat]); n_high <- sum(abs(cm[upper.tri(cm)]) > 0.95)
cat("Attributes:", length(feat),
    "| with negative values:", length(negs),
    "| strongly skewed (|skew| > 1):", sum(abs(sk) > 1),
    "| pairs with |r| > 0.95:", n_high, "of", length(feat) * (length(feat) - 1) / 2, "\n")
cat("Attribute families with negatives:", paste(unique(sub("^.*_", "", negs)), collapse = ", "), "\n")

# ---------- 5. Stratified 70/30 split ----------
idx <- createDataPartition(nb$class, p = 0.7, list = FALSE)
train <- nb[idx, ]; test <- nb[-idx, ]
cat("\nTrain:", nrow(train), "| Test:", nrow(test), "\n")
cat("\nRows per class (train / test):\n")
print(full_join(count(train, class, name = "train"), count(test, class, name = "test"), by = "class"), n = Inf)

saveRDS(train, "data/processed/nb_train.rds")
saveRDS(test,  "data/processed/nb_test.rds")
cat("\nSaved data/processed/nb_train.rds, nb_test.rds and results/tables/nb_inspection.csv\n")