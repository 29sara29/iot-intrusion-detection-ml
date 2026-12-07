library(tidyverse)
library(caret)
library(rpart)
library(rpart.plot)
set.seed(42)

# Same train/test split as KNN (cleaned data, before any transformation)
tr <- readRDS("data/processed/unsw_train.rds")
te <- readRDS("data/processed/unsw_test.rds")

# Tree-appropriate preprocessing: selection + construction only
prep_tree <- function(d) d %>%
  select(-stcpb, -dtcpb) %>%
  mutate(bytes_ratio = sbytes / (dbytes + 1), pkts_ratio = spkts / (dpkts + 1),
         total_bytes = sbytes + dbytes,       total_pkts = spkts + dpkts)
tr <- prep_tree(tr); te <- prep_tree(te)
tree_data <- select(tr, -attack_cat)
cat("Tree data:", nrow(tree_data), "rows x", ncol(tree_data) - 1,
    "attributes (no scaling, no log, no one-hot, no discretization)\n")

# Information-gain splits, then 5-fold CV pruning with the 1-SE rule
t_tree <- system.time({
  tree_full <- rpart(label ~ ., data = tree_data, method = "class",
                     parms = list(split = "information"),
                     control = rpart.control(cp = 0.0001, xval = 5))
  cpt  <- tree_full$cptable
  best <- which.min(cpt[, "xerror"])
  cp_1se <- cpt[which(cpt[, "xerror"] <= cpt[best, "xerror"] + cpt[best, "xstd"])[1], "CP"]
  tree <- prune(tree_full, cp = cp_1se)
})[["elapsed"]]
n_full <- sum(tree_full$frame$var == "<leaf>"); n_leaves <- sum(tree$frame$var == "<leaf>")
cat("Full tree:", n_full, "leaves -> pruned (1-SE):", n_leaves, "leaves, cp =", signif(cp_1se, 3), "\n")

# Test-set evaluation
pred <- predict(tree, select(te, -attack_cat), type = "class")
cm <- confusionMatrix(pred, te$label, positive = "attack", mode = "everything")
cat("\nConfusion matrix (rows = predicted, cols = real):\n"); print(cm$table)
res <- tibble(dataset = "unsw", model = "Decision tree", parameter = paste0(n_leaves, " leaves"),
              accuracy = cm$overall[["Accuracy"]], precision = cm$byClass[["Precision"]],
              recall = cm$byClass[["Recall"]], specificity = cm$byClass[["Specificity"]],
              f1 = cm$byClass[["F1"]], time_s = round(t_tree, 2)) %>%
  mutate(across(accuracy:f1, ~ round(.x, 4)))
cat("\nTest-set results:\n"); print(res, width = Inf)

imp <- round(head(sort(tree$variable.importance, decreasing = TRUE), 10), 1)
cat("\nTop 10 attributes used by the tree:\n"); print(imp)

by_type <- tibble(class = te$attack_cat, pred = pred) %>% group_by(class) %>%
  summarise(n = n(), Tree_pct_attack = round(100 * mean(pred == "attack"), 1), .groups = "drop")
cat("\nPredicted as attack (%) per real class:\n"); print(by_type, n = Inf)

# Figures
png("results/figures/tree_cp_unsw.png", width = 1000, height = 600, res = 120)
plotcp(tree_full); dev.off()
tree_small <- rpart(label ~ ., data = tree_data, method = "class", parms = list(split = "information"),
                    control = rpart.control(maxdepth = 3, cp = 0))
png("results/figures/tree_unsw.png", width = 1600, height = 900, res = 150)
rpart.plot(tree_small, type = 2, extra = 104, fallen.leaves = TRUE,
           main = "UNSW-NB15 - decision tree (top 3 levels, raw attribute values)"); dev.off()

# Add the tree to the result tables (next to KNN) and save the model
sup <- read_csv("results/tables/supervised_unsw.csv", show_col_types = FALSE) %>%
  filter(model != "Decision tree") %>% bind_rows(res)
write_csv(sup, "results/tables/supervised_unsw.csv")
det <- read_csv("results/tables/detection_by_type_unsw.csv", show_col_types = FALSE) %>%
  select(-any_of("Tree_pct_attack")) %>%
  left_join(by_type %>% mutate(class = as.character(class)) %>% select(class, Tree_pct_attack), by = "class")
write_csv(det, "results/tables/detection_by_type_unsw.csv")
saveRDS(tree, "models/unsw_tree.rds")
cat("\nUpdated supervised_unsw.csv, detection_by_type_unsw.csv, tree figures and models/unsw_tree.rds\n")