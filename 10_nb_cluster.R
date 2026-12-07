library(tidyverse)
library(cluster)
library(clusterSim)
library(dbscan)
library(gridExtra)
select <- dplyr::select            # MASS (loaded by clusterSim) hides dplyr's select()

set.seed(42)
K_RANGE <- 2:15
SIL_N   <- 5000

tr <- readRDS("data/processed/nb_train_pca.rds")
te <- readRDS("data/processed/nb_test_pca.rds")
meta <- c("class", "botnet", "label")
Xtr <- as.matrix(select(tr, -all_of(meta))); Xte <- as.matrix(select(te, -all_of(meta)))
dims <- ncol(Xtr)
idx  <- sample(nrow(Xtr), SIL_N); d_s <- dist(Xtr[idx, ])
cat("Clustering", nrow(Xtr), "train flows in", dims, "PCA dimensions (labels not used)\n")

# ---------- Helpers ----------
ari <- function(a, b) {                               # Adjusted Rand Index
  t <- table(a, b); n <- sum(t)
  sc <- sum(choose(t, 2)); sa <- sum(choose(rowSums(t), 2)); sb <- sum(choose(colSums(t), 2))
  e <- sa * sb / choose(n, 2); (sc - e) / ((sa + sb) / 2 - e)
}
purity   <- function(cl, cls) { t <- table(cl, cls); sum(apply(t, 1, max)) / sum(t) }
sil_mean <- function(cl, d) if (length(unique(cl)) < 2) NA else mean(silhouette(cl, d)[, 3])
knee     <- function(y) {                             # point farthest from the chord
  x <- seq_along(y); n <- length(y)
  d <- abs((y[n] - y[1]) * x - (n - 1) * y + n * y[1] - y[n] * 1) / sqrt((y[n] - y[1])^2 + (n - 1)^2)
  which.max(d)
}
assign_km <- function(X, C) max.col(-(outer(rowSums(X^2), rowSums(C^2), "+") - 2 * X %*% t(C)))
majority  <- function(v) names(which.max(table(v)))
f1_attack <- function(p, t) { tp <- sum(p == "attack" & t == "attack")
2 * tp / (2 * tp + sum(p == "attack" & t == "normal") + sum(p == "normal" & t == "attack")) }
profile <- function(cl, d) tibble(cluster = cl, label = d$label, class = d$class) %>%
  group_by(cluster) %>%
  summarise(n = n(), pct_attack = round(100 * mean(label == "attack"), 1),
            top_class = majority(class), top_pct = round(100 * max(table(class)) / n(), 1),
            .groups = "drop")

# ===================== K-MEANS =====================
cat("\nK-means:  k |     SSE    | silhouette | Davies-Bouldin | ARI vs 11 classes (train)\n")
km_fits <- list()
km_grid <- map_dfr(K_RANGE, function(k) {
  km <- kmeans(Xtr, centers = k, nstart = 50, iter.max = 300)   # 50 starts: avoid local optima
  km_fits[[as.character(k)]] <<- km
  r <- tibble(k = k, sse = km$tot.withinss, silhouette = sil_mean(km$cluster[idx], d_s),
              davies_bouldin = index.DB(Xtr, km$cluster)$DB, ari_train = ari(km$cluster, tr$class))
  cat(sprintf("          %2d | %10.0f | %.3f      | %.3f          | %.3f\n",
              k, r$sse, r$silhouette, r$davies_bouldin, r$ari_train))
  r
})
cat("SSE decreases at every k:", all(diff(km_grid$sse) < 0), "\n")
k_sil   <- km_grid$k[which.max(km_grid$silhouette)]
k_db    <- km_grid$k[which.min(km_grid$davies_bouldin)]
k_elbow <- K_RANGE[knee(km_grid$sse)]
k_ari   <- km_grid$k[which.max(km_grid$ari_train)]
cat(sprintf("\nChosen k (silhouette) = %d | elbow = %d | Davies-Bouldin = %d | k that best matches true classes (ARI) = %d\n",
            k_sil, k_elbow, k_db, k_ari))
write_csv(km_grid, "results/tables/nb_kmeans_grid.csv")

fig_k <- km_grid %>%
  select(k, `SSE (elbow)` = sse, `Silhouette (higher = better)` = silhouette,
         `Davies-Bouldin (lower = better)` = davies_bouldin, `ARI vs true classes (check)` = ari_train) %>%
  pivot_longer(-k) %>%
  ggplot(aes(k, value)) + geom_line(colour = "steelblue") + geom_point() +
  geom_vline(xintercept = k_sil, linetype = "dashed", colour = "red") +
  facet_wrap(~ name, scales = "free_y", ncol = 4) + scale_x_continuous(breaks = K_RANGE) +
  labs(title = paste0("N-BaIoT - K-means: choosing k (red = chosen k = ", k_sil, ")"), y = NULL) +
  theme_minimal()
ggsave("results/figures/nb_kmeans_k.png", fig_k, width = 14, height = 3.8)

km <- km_fits[[as.character(k_sil)]]
km_map  <- tapply(tr$label, km$cluster, majority)                # cluster -> label (from train)
km_te   <- assign_km(Xte, km$centers)
km_pred <- unname(km_map[as.character(km_te)])
cat("\nK-means test-set composition (rows = cluster, cols = true class):\n")
print(table(cluster = km_te, class = te$class))
write.csv(as.data.frame.matrix(table(km_te, te$class)), "results/tables/nb_kmeans_composition_test.csv")

# ===================== DBSCAN =====================
mp  <- 2 * dims
knd <- sort(kNNdist(Xtr, k = mp - 1))
eps0 <- knd[knee(knd)]
cat(sprintf("\nDBSCAN: minPts = %d | eps at the knee of the k-NN distance curve = %.4f\n", mp, eps0))

cat("Sensitivity: eps factor | eps | clusters | noise % | silhouette | DB | ARI (train)\n")
db_runs <- list()
db_grid <- map_dfr(c(0.25, 0.35, 0.5, 0.6, 0.75, 1, 1.25, 1.5), function(m) {
  db <- dbscan(Xtr, eps = eps0 * m, minPts = mp); cl <- db$cluster
  db_runs[[as.character(m)]] <<- db
  n_cl <- length(setdiff(unique(cl), 0)); nn <- idx[cl[idx] != 0]
  sil <- if (length(unique(cl[nn])) >= 2) mean(silhouette(cl[nn], dist(Xtr[nn, ]))[, 3]) else NA
  dbi <- if (n_cl >= 2) index.DB(Xtr[cl != 0, ], cl[cl != 0])$DB else NA
  r <- tibble(eps_factor = m, eps = eps0 * m, n_clusters = n_cl, noise_pct = 100 * mean(cl == 0),
              silhouette = sil, davies_bouldin = dbi, ari_train = ari(cl, tr$class))
  cat(sprintf("   %.2f | %.4f | %3d | %5.1f | %s | %s | %.3f\n", m, r$eps, n_cl, r$noise_pct,
              format(round(sil, 3)), format(round(dbi, 3)), r$ari_train))
  r
})
write_csv(db_grid, "results/tables/nb_dbscan_grid.csv")

# Same rule as K-means: highest silhouette (internal, no labels), at most 10% noise
ok <- db_grid %>% filter(noise_pct <= 10, n_clusters >= 2)
chosen_m <- ok$eps_factor[which.max(ok$silhouette)]
db <- db_runs[[as.character(chosen_m)]]
cat(sprintf("Chosen eps factor: %.2f -> eps = %.4f\n", chosen_m, db$eps))

fig_eps <- ggplot(tibble(i = seq_along(knd), d = knd), aes(i, d)) + geom_line(colour = "steelblue") +
  geom_hline(yintercept = eps0, linetype = "dotted", colour = "grey40") +
  geom_hline(yintercept = db$eps, linetype = "dashed", colour = "red") +
  labs(title = sprintf("N-BaIoT - k-NN distance curve (k = %d): knee = %.3f (dotted), chosen eps = %.3f (red)",
                       mp - 1, eps0, db$eps),
       x = "train flows sorted by distance", y = "distance to k-th neighbour") + theme_minimal()
ggsave("results/figures/nb_dbscan_eps.png", fig_eps, width = 9, height = 4)

db_map  <- tapply(tr$label, db$cluster, majority)               # includes noise (cluster 0)
db_te   <- as.integer(predict(db, newdata = Xte, data = Xtr))
db_pred <- unname(db_map[as.character(db_te)])
cat("\nDBSCAN test-set composition (0 = noise):\n")
print(table(cluster = db_te, class = te$class))
write.csv(as.data.frame.matrix(table(db_te, te$class)), "results/tables/nb_dbscan_composition_test.csv")

# ===================== Summary (test set) =====================
nn_te <- db_te != 0
summary <- tibble(
  method = c("K-means", "DBSCAN"),
  parameters = c(paste0("k = ", k_sil), sprintf("eps = %.3f, minPts = %d", db$eps, mp)),
  n_clusters = c(k_sil, max(db$cluster)),
  noise_pct_test = c(0, 100 * mean(!nn_te)),
  silhouette_train = c(km_grid$silhouette[km_grid$k == k_sil], db_grid$silhouette[db_grid$eps_factor == chosen_m]),
  davies_bouldin_train = c(km_grid$davies_bouldin[km_grid$k == k_sil], db_grid$davies_bouldin[db_grid$eps_factor == chosen_m]),
  ari_test = c(ari(km_te, te$class), ari(db_te, te$class)),
  purity_class_test = c(purity(km_te, te$class), purity(db_te[nn_te], te$class[nn_te])),
  purity_botnet_test = c(purity(km_te, te$botnet), purity(db_te[nn_te], te$botnet[nn_te])),
  f1_attack_test = c(f1_attack(km_pred, te$label), f1_attack(db_pred, te$label))
) %>% mutate(across(where(is.double), ~ round(.x, 3)))
cat("\nSummary (evaluated on the unseen test set):\n"); print(summary, width = Inf)
write_csv(summary, "results/tables/nb_unsupervised.csv")
cat(sprintf("DBSCAN noise on test: %d flows, %.1f%% of them attacks\n",
            sum(!nn_te), 100 * mean(te$label[!nn_te] == "attack")))

# ---------- PCA view of the test set ----------
s <- sample(nrow(Xte), min(5000, nrow(Xte)))
pdat <- tibble(PC1 = Xte[s, 1], PC2 = Xte[s, 2], true = te$class[s],
               kmeans = factor(km_te[s]), dbscan = factor(ifelse(db_te[s] == 0, "noise", db_te[s])))
p <- function(col, ttl) ggplot(pdat, aes(PC1, PC2, colour = .data[[col]])) +
  geom_point(size = 0.6, alpha = 0.6) + labs(title = ttl, colour = NULL) + theme_minimal()
g <- arrangeGrob(p("true", "True class"), p("kmeans", paste0("K-means (k = ", k_sil, ")")),
                 p("dbscan", "DBSCAN"), ncol = 3)
ggsave("results/figures/nb_clusters_pca.png", g, width = 16, height = 4.8)

# ---------- Save models (for the app) ----------
saveRDS(list(centers = km$centers, k = k_sil, map = km_map, profile = profile(km$cluster, tr)),
        "models/nb_kmeans.rds")
saveRDS(list(model = db, X = Xtr, eps = db$eps, minPts = mp, map = db_map,
             profile = profile(db$cluster, tr)), "models/nb_dbscan.rds")
cat("\nSaved tables, figures and models/nb_kmeans.rds, models/nb_dbscan.rds\n")