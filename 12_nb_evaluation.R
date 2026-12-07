# 12_nb_evaluation.R
# Lecture chapter 5 (clustering) applied to K-means and DBSCAN:
#   tightness Tk of every cluster, distances between centroids, Davies-Bouldin from those two
#   (lecture formula), and project item 5: the same methods with vs without preprocessing.
library(tidyverse)
library(dbscan)
set.seed(42)

tr  <- readRDS("data/processed/nb_train_pca.rds"); te  <- readRDS("data/processed/nb_test_pca.rds")
trr <- readRDS("data/processed/nb_train.rds");     ter <- readRDS("data/processed/nb_test.rds")
KM <- readRDS("models/nb_kmeans.rds"); DB <- readRDS("models/nb_dbscan.rds")
meta <- c("class", "botnet", "label")
Xtr <- as.matrix(select(tr, -all_of(meta))); Xte <- as.matrix(select(te, -all_of(meta)))

ari <- function(a, b) { t <- table(a, b); n <- sum(t)
sc <- sum(choose(t, 2)); sa <- sum(choose(rowSums(t), 2)); sb <- sum(choose(colSums(t), 2))
e <- sa * sb / choose(n, 2); (sc - e) / ((sa + sb) / 2 - e) }
purity    <- function(cl, cls) { t <- table(cl, cls); sum(apply(t, 1, max)) / sum(t) }
majority  <- function(v) names(which.max(table(v)))
f1_attack <- function(p, t) { tp <- sum(p == "attack" & t == "attack")
2 * tp / (2 * tp + sum(p == "attack" & t == "normal") + sum(p == "normal" & t == "attack")) }
assign_km <- function(X, C) max.col(-(outer(rowSums(X^2), rowSums(C^2), "+") - 2 * X %*% t(C)))

# ---- Lecture measures: Tk = mean distance of a cluster's objects to its centroid ----
shape <- function(X, cl, data) {
  ids <- sort(setdiff(unique(cl), 0))                                   # 0 = DBSCAN noise
  C   <- t(sapply(ids, function(k) colMeans(X[cl == k, , drop = FALSE])))
  Tk  <- sapply(seq_along(ids), function(j) mean(sqrt(rowSums(sweep(X[cl == ids[j], , drop = FALSE], 2, C[j, ])^2))))
  D   <- as.matrix(dist(C)); dimnames(D) <- list(ids, ids)
  R   <- outer(Tk, Tk, "+") / D; diag(R) <- NA                          # (Tk + Tl) / d(ck, cl)
  list(clusters = tibble(cluster = ids, n = as.vector(table(cl[cl != 0])[as.character(ids)]), Tk = Tk,
                         nearest = ids[apply(D + diag(Inf, length(ids)), 1, which.min)],
                         dist_nearest = apply(D + diag(Inf, length(ids)), 1, min),
                         top_class = sapply(ids, function(k) majority(data$class[cl == k])),
                         pct_attack = sapply(ids, function(k) 100 * mean(data$label[cl == k] == "attack"))),
       D = D,
       summary = tibble(n_clusters = length(ids), mean_Tk = mean(Tk), max_Tk = max(Tk),
                        mean_between = mean(D[upper.tri(D)]), min_between = min(D[upper.tri(D)]),
                        DB_lecture = mean(apply(R, 1, max, na.rm = TRUE))))
}

cat("1-2. Tightness and separation (train, 13 PCA dimensions)\n")
km_cl <- assign_km(Xtr, KM$centers)
s_km <- shape(Xtr, km_cl, tr); s_db <- shape(Xtr, DB$model$cluster, tr)
print(s_km$clusters, n = Inf); print(s_db$clusters, n = Inf)
shape_sum <- bind_rows(s_km$summary %>% mutate(method = "K-means (k = 14)"),
                       s_db$summary %>% mutate(method = "DBSCAN (eps = 1.135, minPts = 26)")) %>%
  select(method, everything()) %>% mutate(across(where(is.double), ~ round(.x, 3)))
print(shape_sum, width = Inf)
write_csv(bind_rows(s_km$clusters %>% mutate(method = "K-means"), s_db$clusters %>% mutate(method = "DBSCAN")) %>%
            mutate(across(where(is.double), ~ round(.x, 3))), "results/tables/nb_cluster_shape.csv")
write_csv(shape_sum, "results/tables/nb_shape_summary.csv")
write.csv(round(s_km$D, 2), "results/tables/nb_kmeans_centroid_distances.csv")

# ---- 3. With vs without preprocessing: same k, same eps rule, evaluated on the test set ----
cat("\n3. With vs without preprocessing\n")
P <- readRDS("models/nb_preprocess_params.rds")
feat <- P$feat; slog <- function(x) sign(x) * log1p(abs(x))
Rtr <- as.matrix(trr[feat]); Rte <- as.matrix(ter[feat])
zfit <- function(A, B) { k <- apply(A, 2, sd) > 0; m <- colMeans(A[, k]); s <- apply(A[, k], 2, sd)
list(scale(A[, k], m, s), scale(B[, k], m, s)) }
variants <- list(
  "A. raw values (115 attributes)"          = list(Rtr, Rte),
  "B. z-score only (115)"                   = zfit(Rtr, Rte),
  "C. signed log + z-score (115)"           = zfit(slog(Rtr), slog(Rte)),
  "D. signed log + z-score + PCA (13, final)" = list(Xtr, Xte))
knee <- function(y) { x <- seq_along(y); n <- length(y)
which.max(abs((y[n] - y[1]) * x - (n - 1) * y + n * y[1] - y[n]) / sqrt((y[n] - y[1])^2 + (n - 1)^2)) }
EPS_FACTOR <- DB$eps / { k <- sort(kNNdist(Xtr, k = DB$minPts - 1)); k[knee(k)] }   # 0.35 in script 10

pre <- imap_dfr(variants, function(v, name) {
  A <- v[[1]]; B <- v[[2]]
  set.seed(42)
  if (startsWith(name, "D.")) {                     # the final model from script 10 (same k, nstart = 50)
    t1 <- system.time(kmeans(A, centers = KM$k, nstart = 50, iter.max = 300))[["elapsed"]]   # timing only
    km <- list(centers = KM$centers, cluster = km_cl)
  } else t1 <- system.time(km <- kmeans(A, centers = KM$k, nstart = 50, iter.max = 300))[["elapsed"]]
  kt <- assign_km(B, km$centers); kp <- unname(tapply(trr$label, km$cluster, majority)[as.character(kt)])
  out <- tibble(method = "K-means", variant = name, dims = ncol(A), parameter = paste0("k = ", KM$k),
                ari_test = ari(kt, ter$class), purity_class = purity(kt, ter$class),
                purity_botnet = purity(kt, ter$botnet), f1_attack = f1_attack(kp, ter$label),
                noise_pct = 0, time_s = t1)
  if (!startsWith(name, "A.")) {                    # raw values: distances meaningless for eps, skipped
    mp <- 2 * ncol(A); kd <- sort(kNNdist(A, k = mp - 1)); eps <- kd[knee(kd)] * EPS_FACTOR
    t2 <- system.time(db <- dbscan(A, eps = eps, minPts = mp))[["elapsed"]]
    dt <- as.integer(predict(db, newdata = B, data = A))
    dp <- unname(tapply(trr$label, db$cluster, majority)[as.character(dt)]); nn <- dt != 0
    out <- bind_rows(out, tibble(method = "DBSCAN", variant = name, dims = ncol(A),
                                 parameter = sprintf("eps = %.3f, minPts = %d (%d clusters)", eps, mp, max(db$cluster)),
                                 ari_test = ari(dt, ter$class), purity_class = purity(dt[nn], ter$class[nn]),
                                 purity_botnet = purity(dt[nn], ter$botnet[nn]), f1_attack = f1_attack(dp, ter$label),
                                 noise_pct = 100 * mean(!nn), time_s = t2))
  }
  print(out, width = Inf); out
}) %>% mutate(across(where(is.double), ~ round(.x, 3)))
write_csv(pre, "results/tables/nb_with_without_preprocessing.csv")

fig <- ggplot(s_km$clusters, aes(y = reorder(paste0("C", cluster, " ", top_class, " (n = ", n, ")"), Tk))) +
  geom_segment(aes(x = Tk, xend = dist_nearest, yend = reorder(paste0("C", cluster, " ", top_class, " (n = ", n, ")"), Tk)),
               colour = "grey70") +
  geom_point(aes(x = Tk), colour = "steelblue", size = 3) + geom_point(aes(x = dist_nearest), colour = "red", size = 3) +
  scale_x_log10() +                                  # log scale: values go from 0.007 to 314
  labs(title = "K-means clusters: tightness Tk (blue) vs nearest other centroid (red)",
       subtitle = "A long grey line = a tight cluster far from the others (well separated)",
       x = "distance in PCA space (log scale)", y = NULL) + theme_minimal()
ggsave("results/figures/nb_cluster_shape.png", fig, width = 9, height = 5)
cat("\nSaved nb_cluster_shape.csv, nb_shape_summary.csv, nb_kmeans_centroid_distances.csv,",
    "nb_with_without_preprocessing.csv and nb_cluster_shape.png\n")