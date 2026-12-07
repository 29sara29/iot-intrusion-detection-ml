library(tidyverse)
library(corrplot)

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("models", showWarnings = FALSE)

train <- readRDS("data/processed/nb_train.rds")
test  <- readRDS("data/processed/nb_test.rds")
meta  <- c("class", "botnet", "label")
feat  <- setdiff(names(train), meta)

skew <- function(x) { s <- sd(x); if (s == 0) 0 else mean((x - mean(x))^3) / s^3 }
slog <- function(x) sign(x) * log1p(abs(x))        # signed log: works with negative values

Xtr <- as.matrix(train[feat]); Xte <- as.matrix(test[feat])

# ---------- 1. Signed log ----------
sk_before <- apply(Xtr, 2, skew)
Xtr <- slog(Xtr); Xte <- slog(Xte)
sk_after <- apply(Xtr, 2, skew)
cat("Strongly skewed attributes (|skew| > 1): before", sum(abs(sk_before) > 1),
    "-> after signed log", sum(abs(sk_after) > 1), "\n")
cat("Median |skewness|: before", round(median(abs(sk_before)), 2),
    "-> after", round(median(abs(sk_after)), 2), "\n")

# ---------- 2. z-score standardization (train mean / sd) ----------
mu  <- colMeans(Xtr); sdv <- apply(Xtr, 2, sd)
keep <- sdv > 0
cat("Attributes with zero variance on train (dropped):", sum(!keep), "\n")
Ztr <- scale(Xtr[, keep], center = mu[keep], scale = sdv[keep])
Zte <- scale(Xte[, keep], center = mu[keep], scale = sdv[keep])

# ---------- 3. Correlation matrix ----------
cm <- cor(Ztr)
cat("Pairs with |r| > 0.95 after transformation:", sum(abs(cm[upper.tri(cm)]) > 0.95), "\n")
png("results/figures/nb_corr.png", width = 1600, height = 1600, res = 150)
corrplot(cm, method = "color", type = "upper", tl.pos = "n",
         title = "N-BaIoT - correlation of the 115 attributes (train)", mar = c(0, 0, 2, 0))
dev.off()

# ---------- 4. PCA (unsupervised, fitted on train) ----------
pca <- prcomp(Ztr, center = FALSE, scale. = FALSE)
var_exp <- pca$sdev^2 / sum(pca$sdev^2); cum <- cumsum(var_exp)
for (t in c(0.80, 0.90, 0.95, 0.99))
  cat(sprintf("Components needed for %2.0f%% of variance: %d\n", 100 * t, which(cum >= t)[1]))
n_pc <- which(cum >= 0.95)[1]
cat("Kept:", n_pc, "components (95% of variance) instead of", sum(keep), "attributes\n")

cat("\nTop 5 attributes per component (absolute loading):\n")
for (j in 1:3) {
  top <- sort(abs(pca$rotation[, j]), decreasing = TRUE)[1:5]
  cat(sprintf("  PC%d (%.1f%%): %s\n", j, 100 * var_exp[j], paste(names(top), collapse = ", ")))
}

Ptr <- pca$x[, 1:n_pc]
Pte <- (Zte %*% pca$rotation)[, 1:n_pc]

# ---------- Figures ----------
scree <- tibble(pc = 1:20, var = var_exp[1:20], cum = cum[1:20])
fig1 <- ggplot(scree, aes(pc)) +
  geom_col(aes(y = var), fill = "steelblue") +
  geom_line(aes(y = cum), colour = "darkred") + geom_point(aes(y = cum), colour = "darkred") +
  geom_hline(yintercept = 0.95, linetype = "dashed") +
  geom_vline(xintercept = n_pc, linetype = "dashed", colour = "red") +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "N-BaIoT - PCA: variance per component (bars) and cumulative (line)",
       x = "principal component", y = "variance explained") + theme_minimal()
ggsave("results/figures/nb_pca_scree.png", fig1, width = 8, height = 4)

set.seed(42); s <- sample(nrow(Ptr), 5000)
fig2 <- tibble(PC1 = Ptr[s, 1], PC2 = Ptr[s, 2], botnet = train$botnet[s]) %>%
  ggplot(aes(PC1, PC2, colour = botnet)) + geom_point(size = 0.6, alpha = 0.6) +
  labs(title = "N-BaIoT - first two principal components (train sample, coloured by true botnet)") +
  theme_minimal()
ggsave("results/figures/nb_pca_2d.png", fig2, width = 8, height = 5)

# ---------- Save ----------
saveRDS(bind_cols(as_tibble(Ptr), train[meta]), "data/processed/nb_train_pca.rds")
saveRDS(bind_cols(as_tibble(Pte), test[meta]),  "data/processed/nb_test_pca.rds")
saveRDS(list(feat = feat, keep = keep, mu = mu, sdv = sdv,
             rotation = pca$rotation[, 1:n_pc], n_pc = n_pc, var_exp = var_exp),
        "models/nb_preprocess_params.rds")
write_csv(tibble(attribute = feat, skew_before = round(sk_before, 2), skew_after = round(sk_after, 2)),
          "results/tables/nb_skewness.csv")
cat("\nSaved nb_train_pca.rds, nb_test_pca.rds, models/nb_preprocess_params.rds and 3 figures\n")