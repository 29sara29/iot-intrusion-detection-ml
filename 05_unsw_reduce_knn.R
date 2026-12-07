library(tidyverse)
library(caret)
library(corrplot)
library(FSelectorRcpp)

IG_MIN <- 0.01; COR_MAX <- 0.95
targets <- c("label", "attack_cat")
num_train <- readRDS("data/processed/unsw_train_num.rds")
num_test  <- readRDS("data/processed/unsw_test_num.rds")

feats <- setdiff(names(num_train), targets)
cat("Start:", length(feats), "attributes\n")

# A1. Near-zero variance
nzv <- feats[nearZeroVar(num_train[feats])]; feats <- setdiff(feats, nzv)
cat("A1. Near-zero variance removed:", length(nzv), "->", length(feats), "\n    ", paste(nzv, collapse = ", "), "\n")

# A2. Correlation matrix (|r| > 0.95)
cm <- cor(num_train[feats]); cm[is.na(cm)] <- 0
png("results/figures/corr_unsw.png", width = 1600, height = 1600, res = 150)
corrplot(cm, method = "color", type = "upper", tl.cex = 0.45, tl.col = "black",
         title = "UNSW-NB15 - correlation matrix (train)", mar = c(0, 0, 2, 0)); dev.off()
pairs <- which(abs(cm) > COR_MAX & upper.tri(cm), arr.ind = TRUE)
cat("A2. Highly correlated pairs:\n")
for (i in seq_len(nrow(pairs)))
  cat(sprintf("     %-22s ~ %-22s r = %.3f\n", rownames(cm)[pairs[i, 1]], colnames(cm)[pairs[i, 2]], cm[pairs[i, 1], pairs[i, 2]]))
high_cor <- findCorrelation(cm, cutoff = COR_MAX, names = TRUE); feats <- setdiff(feats, high_cor)
cat("    Removed:", length(high_cor), "->", length(feats), ":", paste(high_cor, collapse = ", "), "\n")

# A3. Information gain on the binary label (supervised selection, for KNN only)
ig <- information_gain(label ~ ., data = num_train[c(feats, "label")]) %>% arrange(desc(importance))
low_ig <- ig$attributes[ig$importance < IG_MIN]; feats <- setdiff(feats, low_ig)
cat("A3. Low information gain removed:", length(low_ig), "->", length(feats), "\n"); print(head(ig, 10))
write_csv(ig, "results/tables/info_gain_unsw.csv")
fig <- ig %>% head(20) %>% ggplot(aes(reorder(attributes, importance), importance)) +
  geom_col(fill = "steelblue") + coord_flip() +
  labs(title = "UNSW-NB15 - top 20 attributes by information gain", x = NULL, y = "information gain") + theme_minimal()
ggsave("results/figures/info_gain_unsw.png", fig, width = 7, height = 5)

saveRDS(num_train[c(feats, targets)], "data/processed/unsw_train_final.rds")
saveRDS(num_test[c(feats, targets)],  "data/processed/unsw_test_final.rds")
params <- readRDS("models/unsw_preprocess_params.rds"); params$num_features <- feats
saveRDS(params, "models/unsw_preprocess_params.rds")
cat("FINAL KNN data:", length(feats), "attributes. Saved.\n")