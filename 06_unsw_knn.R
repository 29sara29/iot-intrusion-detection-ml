library(tidyverse)
library(caret)
library(class)
set.seed(42)
K_VALUES <- c(1, 3, 5, 7, 9, 11, 15, 21, 31); N_FOLDS <- 5

tr <- readRDS("data/processed/unsw_train_final.rds")
te <- readRDS("data/processed/unsw_test_final.rds")
X_tr <- as.matrix(select(tr, -label, -attack_cat)); y_tr <- tr$label
X_te <- as.matrix(select(te, -label, -attack_cat)); y_te <- te$label

f1_attack <- function(p, t) { tp <- sum(p == "attack" & t == "attack")
if (tp == 0) return(0); 2 * tp / (2 * tp + sum(p == "attack" & t == "normal") + sum(p == "normal" & t == "attack")) }

# Choose k with stratified 5-fold CV on train (F1 of 'attack'); odd k avoids tied votes
cat("KNN - 5-fold cross-validation:\n")
folds <- createFolds(y_tr, k = N_FOLDS)
cv <- map_dfr(K_VALUES, function(k) {
  f1s <- map_dbl(folds, function(idx) f1_attack(knn(X_tr[-idx, ], X_tr[idx, ], y_tr[-idx], k = k), y_tr[idx]))
  cat(sprintf("   k = %2d | CV F1 = %.4f (sd %.4f)\n", k, mean(f1s), sd(f1s)))
  tibble(k = k, f1_mean = mean(f1s), f1_sd = sd(f1s))
})
best_k <- cv$k[which.max(cv$f1_mean)]; cat("Best k =", best_k, "\n")
write_csv(cv, "results/tables/knn_cv_unsw.csv")
fig <- ggplot(cv, aes(k, f1_mean)) + geom_line(colour = "steelblue") + geom_point(size = 2) +
  geom_errorbar(aes(ymin = f1_mean - f1_sd, ymax = f1_mean + f1_sd), width = 0.6) +
  geom_vline(xintercept = best_k, linetype = "dashed", colour = "red") +
  labs(title = "UNSW-NB15 - KNN: choosing k by 5-fold CV", x = "k (number of neighbours)", y = "mean F1 (attack)") +
  theme_minimal()
ggsave("results/figures/knn_k_unsw.png", fig, width = 7, height = 4)

# Final evaluation on the untouched test set
t_knn <- system.time(pred <- knn(X_tr, X_te, y_tr, k = best_k))[["elapsed"]]
cm <- confusionMatrix(factor(pred, levels = levels(y_te)), y_te, positive = "attack", mode = "everything")
cat("\nConfusion matrix (rows = predicted, cols = real):\n"); print(cm$table)
res <- tibble(dataset = "unsw", model = "KNN", parameter = paste0("k = ", best_k),
              accuracy = cm$overall[["Accuracy"]], precision = cm$byClass[["Precision"]],
              recall = cm$byClass[["Recall"]], specificity = cm$byClass[["Specificity"]],
              f1 = cm$byClass[["F1"]], time_s = round(t_knn, 2)) %>% mutate(across(accuracy:f1, ~ round(.x, 4)))
cat("\nTest-set results:\n"); print(res, width = Inf)
by_type <- tibble(class = te$attack_cat, pred = pred) %>% group_by(class) %>%
  summarise(n = n(), KNN_pct_attack = round(100 * mean(pred == "attack"), 1), .groups = "drop")
print(by_type, n = Inf)

write_csv(res, "results/tables/supervised_unsw.csv")
write_csv(by_type, "results/tables/detection_by_type_unsw.csv")
saveRDS(list(X = X_tr, y = y_tr, k = best_k), "models/unsw_knn.rds")
cat("\nSaved KNN results and models/unsw_knn.rds\n")