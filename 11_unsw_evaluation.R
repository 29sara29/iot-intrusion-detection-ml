# 11_unsw_evaluation.R
# Lecture chapter 5 - every evaluation method applied to KNN and the decision tree:
#   holdout (already in 06/07), random sampling (repeated holdout), k-fold CV, leave-one-out,
#   over/underfitting check (train vs test), and project item 5: with vs without preprocessing.
# Each split re-learns its own preprocessing on its own train part (no leakage).
library(tidyverse)
library(caret)
library(class)
library(rpart)
set.seed(42)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

tr0 <- readRDS("data/processed/unsw_train.rds")     # same split as scripts 06 and 07
te0 <- readRDS("data/processed/unsw_test.rds")
P   <- readRDS("models/unsw_preprocess_params.rds")
FEATS  <- P$num_features                            # the 32 attributes kept by script 05
K_BEST <- readRDS("models/unsw_knn.rds")$k           # 11
targets <- c("label", "attack_cat")

# ---------------- helpers ----------------
skewness <- function(x) { s <- sd(x); if (is.na(s) || s == 0) return(0); mean((x - mean(x))^3) / s^3 }
construct <- function(d) d %>% select(-stcpb, -dtcpb) %>%
  mutate(bytes_ratio = sbytes / (dbytes + 1), pkts_ratio = spkts / (dpkts + 1),
         total_bytes = sbytes + dbytes,       total_pkts = spkts + dpkts)
metrics <- function(pred, real) {
  cm <- confusionMatrix(factor(pred, levels = levels(real)), real, positive = "attack")
  tibble(accuracy = cm$overall[["Accuracy"]], error = 1 - cm$overall[["Accuracy"]],
         precision = cm$byClass[["Precision"]], recall = cm$byClass[["Recall"]],
         specificity = cm$byClass[["Specificity"]], f1 = cm$byClass[["F1"]])
}

# KNN preprocessing learned on `train` only; steps can be switched off for the comparison
fit_knn_prep <- function(train, log = TRUE, cap = TRUE, scale = TRUE, feats = FEATS) {
  train <- construct(train)
  feat <- setdiff(names(train), targets)
  num  <- feat[sapply(train[feat], is.numeric)]
  bin  <- num[sapply(train[num], function(x) n_distinct(x) <= 2)]
  cont <- setdiff(num, bin); fac <- feat[sapply(train[feat], is.factor)]
  logc <- if (log) cont[sapply(train[cont], skewness) > 1 & sapply(train[cont], min) >= 0] else character(0)
  train[logc] <- lapply(train[logc], log1p)
  caps <- list()
  if (cap) for (col in cont) {
    q <- unname(quantile(train[[col]], c(.25, .75))); iqr <- q[2] - q[1]
    if (iqr > 0) caps[[col]] <- c(q[1] - 1.5 * iqr, q[2] + 1.5 * iqr)
  }
  for (col in names(caps)) train[[col]] <- pmin(pmax(train[[col]], caps[[col]][1]), caps[[col]][2])
  sc <- c(cont, bin); mins <- sapply(train[sc], min); maxs <- sapply(train[sc], max)
  dv <- dummyVars(~ ., data = train[fac])
  function(d) {
    d <- construct(d)
    d[logc] <- lapply(d[logc], function(v) log1p(pmax(v, 0)))
    for (col in names(caps)) d[[col]] <- pmin(pmax(d[[col]], caps[[col]][1]), caps[[col]][2])
    if (scale) for (col in sc) {
      mn <- mins[[col]]; mx <- maxs[[col]]
      d[[col]] <- if (mx > mn) pmin(pmax((d[[col]] - mn) / (mx - mn), 0), 1) else d[[col]] * 0
    }
    X <- cbind(as.matrix(d[setdiff(feat, fac)]), predict(dv, d[fac]))
    if (is.null(feats)) X else X[, feats]
  }
}
run_knn <- function(train, test, k = K_BEST, ...) {
  prep <- fit_knn_prep(train, ...)
  knn(prep(train), prep(test), train$label, k = k)
}
fit_tree <- function(train, cp = NULL) {
  d <- select(construct(train), -attack_cat)
  set.seed(42)                                       # same CV folds for pruning as script 07
  if (!is.null(cp)) return(rpart(label ~ ., d, method = "class", parms = list(split = "information"),
                                 control = rpart.control(cp = cp, xval = 0)))
  full <- rpart(label ~ ., d, method = "class", parms = list(split = "information"),
                control = rpart.control(cp = 0.0001, xval = 5))
  t <- full$cptable; b <- which.min(t[, "xerror"])
  prune(full, cp = t[which(t[, "xerror"] <= t[b, "xerror"] + t[b, "xstd"])[1], "CP"])
}
run_tree <- function(train, test, ...) predict(fit_tree(train, ...), construct(test), type = "class")

# ============ 1. Holdout (reference = scripts 06 / 07) ============
set.seed(42); pred_knn0 <- run_knn(tr0, te0)
holdout <- bind_rows(metrics(pred_knn0, te0$label) %>% mutate(model = "KNN"),
                     metrics(run_tree(tr0, te0), te0$label) %>% mutate(model = "Decision tree")) %>%
  mutate(method = "Holdout 70/30")
cat("1. Holdout:\n"); print(holdout)

# ============ 2. Random sampling: 10 repeated stratified holdouts ============
pool <- bind_rows(tr0, te0); N_REP <- 10
cat("\n2. Random sampling (", N_REP, "repeated 70/30 holdouts)\n")
rep_res <- map_dfr(1:N_REP, function(r) {
  set.seed(100 + r); i <- createDataPartition(pool$attack_cat, p = 0.7, list = FALSE)
  a <- pool[i, ]; b <- pool[-i, ]
  out <- bind_rows(metrics(run_knn(a, b), b$label) %>% mutate(model = "KNN"),
                   metrics(run_tree(a, b), b$label) %>% mutate(model = "Decision tree")) %>% mutate(rep = r)
  cat(sprintf("   rep %2d | KNN F1 %.4f | Tree F1 %.4f\n", r, out$f1[1], out$f1[2])); out
})

# ============ 3. 10-fold cross-validation (pipeline re-learned in every fold) ============
cat("\n3. 10-fold cross-validation\n")
set.seed(42); folds <- createFolds(pool$attack_cat, k = 10)
cv_res <- map_dfr(seq_along(folds), function(f) {
  a <- pool[-folds[[f]], ]; b <- pool[folds[[f]], ]
  bind_rows(metrics(run_knn(a, b), b$label) %>% mutate(model = "KNN"),
            metrics(run_tree(a, b), b$label) %>% mutate(model = "Decision tree")) %>% mutate(fold = f)
})

# ============ 4. Leave-one-out ============
# KNN: exact LOO on the whole train set with class::knn.cv (each flow predicted by all the others).
# Tree: LOO needs one tree per row, so it is run on a stratified 2,000-flow subsample,
#       next to 10-fold CV on the same subsample to show both estimates agree.
cat("\n4. Leave-one-out\n")
prep0 <- fit_knn_prep(tr0); Xtr0 <- prep0(tr0)
t_loo_knn <- system.time(loo_knn <- knn.cv(Xtr0, tr0$label, k = K_BEST))[["elapsed"]]
set.seed(7); sub <- tr0[createDataPartition(tr0$attack_cat, p = 2000 / nrow(tr0), list = FALSE), ]
cp_sub <- { m <- fit_tree(sub); m$cptable[nrow(m$cptable), "CP"] }       # pruning level chosen once
t_loo_tree <- system.time(loo_tree <- map_chr(seq_len(nrow(sub)), function(i)
  as.character(run_tree(sub[-i, ], sub[i, ], cp = cp_sub))))[["elapsed"]]
set.seed(7); fs <- createFolds(sub$label, k = 10)
cv_sub_tree <- map_dfr(fs, function(i) metrics(run_tree(sub[-i, ], sub[i, ], cp = cp_sub), sub$label[i]))
loo <- bind_rows(
  metrics(loo_knn, tr0$label) %>% mutate(model = "KNN", method = "Leave-one-out (21,007 train flows)", time_s = t_loo_knn),
  metrics(factor(loo_tree, levels = levels(sub$label)), sub$label) %>%
    mutate(model = "Decision tree", method = "Leave-one-out (2,000-flow subsample)", time_s = t_loo_tree),
  cv_sub_tree %>% summarise(across(everything(), mean)) %>%
    mutate(model = "Decision tree", method = "10-fold CV (same 2,000-flow subsample)"))
print(loo, width = Inf)

summ <- function(d, label) d %>% group_by(model) %>%
  summarise(across(accuracy:f1, list(mean = mean, sd = sd)), .groups = "drop") %>% mutate(method = label)
protocols <- bind_rows(
  holdout %>% rename_with(~ paste0(.x, "_mean"), accuracy:f1),
  summ(rep_res, paste0("Random sampling (", N_REP, " repeated holdouts)")),
  summ(cv_res, "10-fold cross-validation"),
  loo %>% rename_with(~ paste0(.x, "_mean"), accuracy:f1)) %>%
  select(model, method, starts_with("accuracy"), starts_with("error"), starts_with("f1"),
         starts_with("precision"), starts_with("recall"), starts_with("specificity"), any_of("time_s")) %>%
  mutate(across(where(is.double), ~ round(.x, 4)))
cat("\nAll protocols:\n"); print(protocols, width = Inf, n = Inf)
write_csv(protocols, "results/tables/unsw_eval_protocols.csv")
write_csv(bind_rows(rep_res %>% mutate(protocol = "repeated holdout", run = rep),
                    cv_res %>% mutate(protocol = "10-fold CV", run = fold)) %>% select(-rep, -fold),
          "results/tables/unsw_eval_runs.csv")

# ============ 5. Overfitting / underfitting: train error vs test error ============
cat("\n5. Over/underfitting\n")
Xte0 <- prep0(te0)
knn_fit <- map_dfr(c(1, 3, 5, 11, 21, 31, 51, 101), function(k) tibble(
  model = "KNN", complexity = k,
  train_error = 1 - mean(knn(Xtr0, Xtr0, tr0$label, k = k) == tr0$label),   # resubstitution
  test_error  = 1 - mean(knn(Xtr0, Xte0, tr0$label, k = k) == te0$label)))
dtr <- select(construct(tr0), -attack_cat)
set.seed(42); big <- rpart(label ~ ., dtr, method = "class", parms = list(split = "information"),
                           control = rpart.control(cp = 0.0001, xval = 5))
tree_fit <- map_dfr(seq_len(nrow(big$cptable)), function(j) {
  m <- prune(big, cp = big$cptable[j, "CP"])
  tibble(model = "Decision tree", complexity = sum(m$frame$var == "<leaf>"),
         train_error = 1 - mean(predict(m, dtr, type = "class") == tr0$label),
         test_error  = 1 - mean(predict(m, construct(te0), type = "class") == te0$label),
         cv_error = big$cptable[j, "xerror"] * min(prop.table(table(tr0$label))))
})
fit_curve <- bind_rows(knn_fit, tree_fit) %>% mutate(across(where(is.double), ~ round(.x, 4)))
print(fit_curve, n = Inf)
write_csv(fit_curve, "results/tables/unsw_fit_curve.csv")

# ============ 6. With vs without preprocessing (project item 5) ============
cat("\n6. With vs without preprocessing (same holdout)\n")
pre <- bind_rows(
  metrics(run_knn(tr0, te0, log = FALSE, cap = FALSE, scale = FALSE, feats = NULL), te0$label) %>%
    mutate(model = "KNN", variant = "A. raw values (one-hot only)"),
  metrics(run_knn(tr0, te0, log = FALSE, cap = FALSE, scale = TRUE, feats = NULL), te0$label) %>%
    mutate(model = "KNN", variant = "B. + min-max"),
  metrics(run_knn(tr0, te0, log = TRUE, cap = TRUE, scale = TRUE, feats = NULL), te0$label) %>%
    mutate(model = "KNN", variant = "C. + log + IQR capping"),
  metrics(pred_knn0, te0$label) %>% mutate(model = "KNN", variant = "D. + reduction to 32 attributes (final)"),
  metrics(predict(rpart(label ~ ., select(tr0, -attack_cat, -stcpb, -dtcpb), method = "class",
                        parms = list(split = "information"), control = rpart.control(cp = big$cptable[
                          which(big$cptable[, "xerror"] <= min(big$cptable[, "xerror"]) +
                                  big$cptable[which.min(big$cptable[, "xerror"]), "xstd"])[1], "CP"])),
                  te0, type = "class"), te0$label) %>%
    mutate(model = "Decision tree", variant = "A. without constructed ratios"),
  metrics(run_tree(tr0, te0), te0$label) %>% mutate(model = "Decision tree", variant = "B. with constructed ratios (final)"),
  {  # tree trained on the KNN pipeline output: splits are rank-based, scaling should change nothing
    a <- as_tibble(Xtr0) %>% mutate(label = tr0$label); b <- as_tibble(Xte0)
    set.seed(42); m <- rpart(label ~ ., a, method = "class", parms = list(split = "information"),
                             control = rpart.control(cp = 0.0001, xval = 5))
    t <- m$cptable; bb <- which.min(t[, "xerror"])
    m <- prune(m, cp = t[which(t[, "xerror"] <= t[bb, "xerror"] + t[bb, "xstd"])[1], "CP"])
    metrics(predict(m, b, type = "class"), te0$label) %>% mutate(model = "Decision tree", variant = "C. on the KNN pipeline (scaled + reduced)")
  }) %>% select(model, variant, everything()) %>% mutate(across(where(is.double), ~ round(.x, 4)))
print(pre, width = Inf)
write_csv(pre, "results/tables/unsw_with_without_preprocessing.csv")

# ---------------- figures ----------------
fig1 <- bind_rows(rep_res %>% mutate(protocol = "Random sampling (10 holdouts)"),
                  cv_res %>% mutate(protocol = "10-fold CV")) %>%
  ggplot(aes(model, f1, colour = model)) + geom_boxplot(outlier.shape = NA) + geom_jitter(width = .1, size = 1.5) +
  facet_wrap(~ protocol) + labs(title = "UNSW-NB15 - F1 (attack) over repeated evaluations", x = NULL, y = "F1") +
  theme_minimal() + theme(legend.position = "none")
ggsave("results/figures/unsw_eval_protocols.png", fig1, width = 8, height = 4)
fig2 <- fit_curve %>% pivot_longer(c(train_error, test_error)) %>%
  ggplot(aes(complexity, value, colour = name)) + geom_line() + geom_point() +
  facet_wrap(~ model, scales = "free_x") + scale_x_log10() +
  labs(title = "Train vs test error (KNN: k, tree: number of leaves)", x = "complexity (log scale)", y = "error rate", colour = NULL) +
  theme_minimal()
ggsave("results/figures/unsw_fit_curve.png", fig2, width = 9, height = 4)
cat("\nSaved unsw_eval_protocols.csv, unsw_eval_runs.csv, unsw_fit_curve.csv, unsw_with_without_preprocessing.csv + 2 figures\n")