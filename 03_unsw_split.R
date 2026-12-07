library(tidyverse)
library(caret)
set.seed(42)

unsw <- readRDS("data/processed/unsw_clean.rds")
N_SAMPLE <- 30000; TRAIN_RATIO <- 0.7
class_pct <- function(x) round(100 * prop.table(table(x)), 2)

idx_s  <- createDataPartition(unsw$attack_cat, p = N_SAMPLE / nrow(unsw), list = FALSE)   # stratified sample
sample <- unsw[idx_s, ]
idx_t  <- createDataPartition(sample$attack_cat, p = TRAIN_RATIO, list = FALSE)          # stratified holdout
train  <- sample[idx_t, ]; test <- sample[-idx_t, ]
cat("Full:", nrow(unsw), "| Sample:", nrow(sample), "| Train:", nrow(train), "| Test:", nrow(test), "\n")

check <- tibble(class  = names(class_pct(unsw$attack_cat)),
                full   = as.numeric(class_pct(unsw$attack_cat)),
                sample = as.numeric(class_pct(sample$attack_cat)),
                train  = as.numeric(class_pct(train$attack_cat)),
                test   = as.numeric(class_pct(test$attack_cat)))
cat("\nClass proportions (%):\n"); print(check, n = Inf)
cat("\nBinary label (%) train:\n"); print(class_pct(train$label))
cat("Binary label (%) test:\n");    print(class_pct(test$label))

write_csv(check, "results/tables/split_check_unsw.csv")
saveRDS(train, "data/processed/unsw_train.rds")
saveRDS(test,  "data/processed/unsw_test.rds")
cat("\nSaved data/processed/unsw_train.rds and unsw_test.rds\n")