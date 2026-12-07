library(shiny)
library(bslib)
library(tidyverse)
library(caret)
library(class)
library(rpart)
library(dbscan)
select <- dplyr::select
p      <- shiny::p        # protects the app from objects left in the R session by the analysis scripts

options(shiny.maxRequestSize = 400 * 1024^2)          # raw N-BaIoT files can be large

# ======================= Paths, constants =======================
ROOT <- if (dir.exists("models")) "." else ".."
path_to <- function(...) file.path(ROOT, ...)
MAX_ROWS <- 5000
U_FIELDS <- c("dur", "sbytes", "dbytes", "spkts", "dpkts", "sttl", "dttl")
N_FIELDS <- c("MI_dir_L5_weight", "MI_dir_L5_mean", "HH_L5_weight", "HH_L5_magnitude", "HpHp_L1_std")

read_tab <- function(fname) {
  f <- path_to("results", "tables", fname)
  if (file.exists(f)) read_csv(f, show_col_types = FALSE) else NULL
}

# ======================= Models =======================
U <- list(params = readRDS(path_to("models", "unsw_preprocess_params.rds")),
          knn    = readRDS(path_to("models", "unsw_knn.rds")),
          tree   = readRDS(path_to("models", "unsw_tree.rds")),
          test   = readRDS(path_to("data", "processed", "unsw_test.rds")))
N <- list(params = readRDS(path_to("models", "nb_preprocess_params.rds")),
          km     = readRDS(path_to("models", "nb_kmeans.rds")),
          db     = readRDS(path_to("models", "nb_dbscan.rds")),
          test   = readRDS(path_to("data", "processed", "nb_test.rds")))
SUP <- read_tab("supervised_unsw.csv")
UNS <- read_tab("nb_unsupervised.csv")
sup_f1  <- function(m) SUP$f1[SUP$model == m]
uns_f1  <- function(m) UNS$f1_attack_test[UNS$method == m]
uns_par <- function(m) UNS$parameters[UNS$method == m]

# ======================= UNSW pipeline (supervised) =======================
fit_levels <- function(df, lvls) {
  for (v in names(lvls)) {
    lv <- lvls[[v]]; x <- as.character(df[[v]])
    x[is.na(x) | !x %in% lv] <- if ("other" %in% lv) "other" else lv[1]
    df[[v]] <- factor(x, levels = lv)
  }
  df
}

unsw_base <- function(df) {                         # cleaning + selection + construction
  P <- U$params
  df <- as_tibble(df) %>% select(-any_of("id"))
  if ("service" %in% names(df))
    df$service <- ifelse(as.character(df$service) == "-", "none", as.character(df$service))
  if ("is_ftp_login" %in% names(df))
    df$is_ftp_login <- as.integer(as.numeric(as.character(df$is_ftp_login)) > 0)
  df <- select(df, -any_of(P$drop_cols))
  num <- intersect(c(names(P$mins), U_FIELDS), names(df))
  df[num] <- lapply(df[num], function(v) as.numeric(as.character(v)))
  miss <- setdiff(c("sbytes", "dbytes", "spkts", "dpkts"), names(df))
  if (length(miss)) stop("Missing UNSW-NB15 columns: ", paste(miss, collapse = ", "))
  df %>% mutate(bytes_ratio = sbytes / (dbytes + 1), pkts_ratio = spkts / (dpkts + 1),
                total_bytes = sbytes + dbytes,       total_pkts = spkts + dpkts)
}

unsw_knn_matrix <- function(df) {                   # log, capping, min-max, one-hot, selection
  P <- U$params
  for (col in P$log_cols) df[[col]] <- log1p(pmax(df[[col]], 0))
  for (col in names(P$caps))
    df[[col]] <- pmin(pmax(df[[col]], P$caps[[col]][["lo"]]), P$caps[[col]][["hi"]])
  for (col in names(P$mins)) {
    mn <- P$mins[[col]]; mx <- P$maxs[[col]]
    df[[col]] <- if (mx > mn) pmin(pmax((df[[col]] - mn) / (mx - mn), 0), 1) else 0
  }
  fac <- names(P$dummy$lvls)
  df  <- fit_levels(df, P$dummy$lvls)
  all <- bind_cols(df[setdiff(names(df), fac)], as_tibble(predict(P$dummy, df[fac])))
  miss <- setdiff(P$num_features, names(all))
  if (length(miss)) stop("Missing columns: ", paste(miss, collapse = ", "))
  X <- as.matrix(all[P$num_features])
  if (anyNA(X)) stop("Some required values are missing or not numeric.")
  X
}

predict_unsw <- function(df) {
  base <- unsw_base(df)
  kp <- knn(U$knn$X, unsw_knn_matrix(base), U$knn$y, k = U$knn$k, prob = TRUE)
  tp <- predict(U$tree, as.data.frame(fit_levels(base, attr(U$tree, "xlevels"))), type = "prob")
  tibble(knn = as.character(kp), knn_vote = round(100 * attr(kp, "prob"), 1),
         tree = colnames(tp)[max.col(tp, ties.method = "first")],
         tree_conf = round(100 * apply(tp, 1, max), 1))
}

# ======================= N-BaIoT pipeline (unsupervised) =======================
assign_km <- function(X, C) max.col(-(outer(rowSums(X^2), rowSums(C^2), "+") - 2 * X %*% t(C)))

predict_nb <- function(df) {
  P <- N$params
  miss <- setdiff(P$feat, names(df))
  if (length(miss)) stop("Missing N-BaIoT columns (", length(miss), "), e.g. ",
                         paste(head(miss, 3), collapse = ", "))
  X <- do.call(cbind, lapply(df[P$feat], function(v) as.numeric(as.character(v))))
  if (anyNA(X)) stop("Some N-BaIoT values are missing or not numeric.")
  X  <- sign(X) * log1p(abs(X))                                                         # signed log
  Z  <- sweep(sweep(X[, P$keep, drop = FALSE], 2, P$mu[P$keep]), 2, P$sdv[P$keep], "/") # z-score
  Xp <- Z %*% P$rotation                                                                # PCA
  km_cl <- assign_km(Xp, N$km$centers)
  db_cl <- as.integer(predict(N$db$model, newdata = Xp, data = N$db$X))
  tibble(kmeans_cluster = km_cl, kmeans = unname(as.character(N$km$map[as.character(km_cl)])),
         dbscan_cluster = db_cl, dbscan = unname(as.character(N$db$map[as.character(db_cl)])))
}

# ======================= Design =======================
theme <- bs_theme(
  version = 5, bg = "#FFFFFF", fg = "#1E2A38",
  primary = "#1F3A5F", secondary = "#5B6B7F", success = "#2E7D5B",
  danger = "#B03A2E", warning = "#C9822B", info = "#2F6690",
  base_font    = font_collection("Segoe UI", "Roboto", "Helvetica Neue", "Arial", "sans-serif"),
  heading_font = font_collection("Segoe UI Semibold", "Segoe UI", "Arial", "sans-serif"),
  "border-radius" = "0.7rem")

css <- tags$style(HTML("
  body { background: #F4F6F9; }
  .navbar { background: #1F3A5F !important; }
  .navbar .navbar-brand, .navbar .nav-link { color: #E8EEF5 !important; }
  .navbar .nav-link.active, .navbar .show > .nav-link { color: #FFFFFF !important; border-bottom: 2px solid #F2C14E; }
  .dropdown-menu .dropdown-item.active { background: #1F3A5F; }
  .card { border: 1px solid #E3E8EF; box-shadow: 0 1px 3px rgba(16,24,40,.05); }
  .kicker { font-size: .72rem; text-transform: uppercase; letter-spacing: .09em; color: #6B7A8F; }
  .muted { color: #5B6B7F; font-size: .9rem; }
  .pred { font-size: 1.7rem; font-weight: 650; letter-spacing: .03em; margin-bottom: .3rem; }
  .pred-attack { color: #B03A2E; } .pred-normal { color: #2E7D5B; }
  .pill { display: inline-block; padding: .25rem .75rem; border-radius: 999px; font-size: .8rem; font-weight: 600; }
  .pill-ok { background: #E3F1EA; color: #2E7D5B; } .pill-bad { background: #F7E4E1; color: #B03A2E; }
  .section-title { font-size: .8rem; text-transform: uppercase; letter-spacing: .1em; color: #1F3A5F;
                   font-weight: 700; margin: 1.2rem 0 .6rem; }
  .placeholder { padding: 4rem 1rem; text-align: center; color: #6B7A8F; }
  .family-banner { padding: .9rem 1.2rem; border-radius: .7rem; margin-bottom: 1rem; color: #fff; }
  .family-sup { background: linear-gradient(90deg, #1F3A5F, #2F6690); }
  .family-uns { background: linear-gradient(90deg, #2E5D4B, #2E7D5B); }
  .family-banner .kicker { color: #DCE6F2; }
  table { font-size: .88rem; }
"))

# ---------- UI helpers ----------
method_card <- function(name, family, pred, truth, detail) {
  ok <- pred == truth
  card(
    card_header(div(class = "d-flex justify-content-between align-items-center",
                    div(div(class = "kicker", family), h5(name, class = "mb-0")),
                    span(class = paste("pill", if (ok) "pill-ok" else "pill-bad"),
                         icon(if (ok) "check" else "xmark"), if (ok) " Correct" else " Wrong"))),
    card_body(div(class = paste("pred", paste0("pred-", pred)), toupper(pred)),
              div(class = "muted", detail)))
}
fig_card <- function(title, id) card(card_header(title), imageOutput(id, height = "auto"))
tab_card <- function(title, id) card(card_header(title), div(style = "overflow-x:auto", tableOutput(id)))
placeholder <- function(ic, title, text) card(div(class = "placeholder", icon(ic, class = "fa-2x mb-3"), h4(title), p(text)))
banner <- function(fam, title, text) div(class = paste("family-banner", if (fam == "sup") "family-sup" else "family-uns"),
                                         div(class = "kicker", if (fam == "sup") "Supervised learning" else "Unsupervised learning"),
                                         h4(title, class = "mb-1"), div(text))

detector_panel <- function(id, fam, dataset_text) nav_panel("Detector", value = paste0(id, "_det"), icon = icon("magnifying-glass"),
                                                            layout_sidebar(
                                                              sidebar = sidebar(width = 330, title = "Input flow",
                                                                                div(class = "kicker", dataset_text),
                                                                                actionButton(paste0(id, "_rand"), "Load a random test flow", icon = icon("shuffle"),
                                                                                             class = "btn-outline-primary w-100"),
                                                                                div(class = "muted", "Flows come from the held-out test set. Edit values to see how the methods react."),
                                                                                uiOutput(paste0(id, "_fields")),
                                                                                actionButton(paste0(id, "_go"), "Analyse flow", icon = icon("magnifying-glass-chart"),
                                                                                             class = "btn-primary w-100")),
                                                              uiOutput(paste0(id, "_out"))))

batch_panel <- function(id, fam, help) nav_panel("Batch analysis", value = paste0(id, "_batch"), icon = icon("file-csv"),
                                                 layout_sidebar(
                                                   sidebar = sidebar(width = 330, title = "Upload flows",
                                                                     fileInput(paste0(id, "_file"), "CSV of raw flows (original dataset columns)", accept = ".csv"),
                                                                     selectInput(paste0(id, "_truth"), "True class of the whole file (if it has no label column)",
                                                                                 c("Unknown" = "none", "All normal" = "normal", "All attack" = "attack")),
                                                                     div(class = "muted", help),
                                                                     div(class = "muted", paste("At most", MAX_ROWS, "rows are analysed.")),
                                                                     downloadButton(paste0(id, "_dl"), "Download predictions", class = "btn-outline-primary w-100")),
                                                   uiOutput(paste0(id, "_bsum")),
                                                   tab_card("Predictions (first 30 rows)", paste0(id, "_btable"))))

# ======================= UI =======================
ui <- page_navbar(
  title = "IoT & Network Intrusion Detection",
  theme = theme, header = css, fillable = FALSE,
  
  # ---------- Overview ----------
  nav_panel("Overview", value = "overview", icon = icon("house"),
            div(class = "container-fluid py-3",
                h3("One dataset per family of methods", class = "mb-3"),
                uiOutput("ov_boxes"),
                layout_column_wrap(width = 1/2,
                                   banner("sup", "UNSW-NB15 → KNN + decision tree",
                                          "Labelled network flows with hard attack classes: the right data to train classifiers and to show why the choice of k matters."),
                                   banner("uns", "N-BaIoT (Danmini Doorbell) → K-means + DBSCAN",
                                          "115 continuous traffic statistics from a real infected IoT device, with 11 known behaviours to verify the clusters found without labels.")),
                tab_card("Which dataset for which method, and why", "t_choice"),
                layout_column_wrap(width = 1/2,
                                   fig_card("Rejected: TON_IoT for supervised (flat k curve, iteration 1)", "f_knn_ton"),
                                   fig_card("Rejected: UNSW-NB15 for clustering (mixed clusters, iteration 1)", "f_old_clusters")),
                tab_card("Final results of the four methods (test sets)", "t_summary"),
                div(class = "muted px-2 pb-3",
                    "Supervised: trained with labels on UNSW-NB15, evaluated on its held-out test set. ",
                    "Unsupervised: fitted without labels on N-BaIoT; each cluster's label is its training majority, evaluated on unseen test flows."))),
  
  # ---------- Supervised ----------
  nav_menu("Supervised · UNSW-NB15", icon = icon("shield-halved"),
           detector_panel("su", "sup", "UNSW-NB15 · KNN + decision tree"),
           batch_panel("su", "sup", "Upload rows of a UNSW-NB15 CSV (e.g. data/unsw/unsw_test.csv); its 'label' column is used automatically."),
           nav_panel("Evaluation", value = "su_eval", icon = icon("chart-line"),
                     div(class = "container-fluid py-3",
                         banner("sup", "Supervised evaluation · UNSW-NB15", "KNN (distance-based) and decision tree (rule-based), each with its own preprocessing."),
                         uiOutput("su_boxes"),
                         navset_card_underline(
                           nav_panel("1 · Data & cleaning",
                                     layout_column_wrap(width = 1/2,
                                                        tab_card("Cleaning log (rows / columns after each step)", "t_su_clean"),
                                                        tab_card("Stratified sample and split check (% per class)", "t_su_split"))),
                           nav_panel("2 · Preprocessing for KNN",
                                     fig_card("Transformation (raw → log → capped + min-max), attribute 'sbytes'", "f_su_transform"),
                                     layout_column_wrap(width = 1/2,
                                                        fig_card("Correlation matrix (train)", "f_su_corr"),
                                                        fig_card("Information gain, top 20", "f_su_ig")),
                                     tab_card("Per-attribute transformation summary", "t_su_transform")),
                           nav_panel("3 · KNN",
                                     layout_column_wrap(width = 1/2,
                                                        fig_card("Choosing k by 5-fold cross-validation", "f_su_knn"),
                                                        tab_card("Cross-validation results per k", "t_su_knn_cv")),
                                     tab_card("KNN on the test set", "t_su_knn")),
                           nav_panel("4 · Decision tree",
                                     fig_card("Decision tree (top 3 levels, raw attribute values)", "f_su_tree"),
                                     layout_column_wrap(width = 1/2,
                                                        fig_card("Pruning: CV error vs complexity (1-SE rule)", "f_su_cp"),
                                                        tab_card("Decision tree on the test set", "t_su_tree"))),
                           nav_panel("5 · KNN vs tree",
                                     tab_card("Test-set metrics", "t_su_all"),
                                     tab_card("Detection rate per class (% predicted attack; Normal row = false alarms)", "t_su_bytype")),
                           nav_panel("6 · Evaluation methods",
                                     layout_column_wrap(width = 1/2,
                                                        fig_card("F1 over 10 repeated holdouts and 10-fold CV", "f_su_proto"),
                                                        fig_card("Over/underfitting: train vs test error", "f_su_fit")),
                                     tab_card("Holdout, random sampling, 10-fold CV and leave-one-out (preprocessing re-learned in every split)", "t_su_proto")),
                           nav_panel("7 · With vs without preprocessing",
                                     tab_card("Same holdout, preprocessing steps added one at a time", "t_su_pre"),
                                     tab_card("Train vs test error per complexity (KNN: k · tree: leaves)", "t_su_fit")))))),
  
  # ---------- Unsupervised ----------
  nav_menu("Unsupervised · N-BaIoT", icon = icon("circle-nodes"),
           detector_panel("nb", "uns", "N-BaIoT (Danmini Doorbell) · K-means + DBSCAN"),
           batch_panel("nb", "uns", "Upload a raw N-BaIoT file (e.g. data/nbaiot/1.mirai.ack.csv) and say whether the whole file is normal or attack."),
           nav_panel("Evaluation", value = "nb_eval", icon = icon("chart-line"),
                     div(class = "container-fluid py-3",
                         banner("uns", "Unsupervised evaluation · N-BaIoT", "K-means (partitioning) and DBSCAN (density), fitted without labels; labels used only to check the clusters."),
                         uiOutput("nb_boxes"),
                         navset_card_underline(
                           nav_panel("1 · Data & cleaning",
                                     tab_card("Inspection and cleaning per class (balanced sample of 3,000 per class)", "t_nb_inspect")),
                           nav_panel("2 · Transformation & PCA",
                                     layout_column_wrap(width = 1/2,
                                                        fig_card("Correlation of the 115 attributes (train)", "f_nb_corr"),
                                                        fig_card("PCA: variance explained (13 components = 95%)", "f_nb_scree")),
                                     fig_card("First two principal components, coloured by true botnet", "f_nb_pca2d")),
                           nav_panel("3 · K-means",
                                     fig_card("Choosing k: SSE, silhouette, Davies-Bouldin, ARI", "f_nb_k"),
                                     layout_column_wrap(width = 1/2,
                                                        tab_card("K-means grid (train)", "t_nb_kgrid"),
                                                        tab_card("Clusters × true class (test)", "t_nb_kcomp"))),
                           nav_panel("4 · DBSCAN",
                                     fig_card("k-NN distance curve: knee and chosen eps", "f_nb_eps"),
                                     layout_column_wrap(width = 1/2,
                                                        tab_card("eps sensitivity (train)", "t_nb_dbgrid"),
                                                        tab_card("Clusters × true class (test, 0 = noise)", "t_nb_dbcomp"))),
                           nav_panel("5 · K-means vs DBSCAN",
                                     tab_card("Final results (test set)", "t_nb_uns"),
                                     fig_card("Test set: true class vs K-means vs DBSCAN", "f_nb_clusters")),
                           nav_panel("6 · Tightness & separation",
                                     tab_card("Lecture measures: mean tightness Tk, distances between centroids, Davies-Bouldin (lecture formula)", "t_nb_shape_sum"),
                                     layout_column_wrap(width = 1/2,
                                                        fig_card("K-means clusters: Tk vs distance to the nearest centroid", "f_nb_shape"),
                                                        tab_card("Every cluster (train): size, Tk, nearest cluster", "t_nb_shape"))),
                           nav_panel("7 · With vs without preprocessing",
                                     tab_card("Same k and eps rule, evaluated on the test set", "t_nb_pre")))))),
  
  nav_spacer(),
  nav_item(span(class = "kicker", style = "color:#C9D4E3", "ESI-SBA · ML & Data Mining"))
)

# ======================= Server =======================
server <- function(input, output, session) {
  
  fig <- function(fname) {
    f <- path_to("results", "figures", fname)
    validate(need(file.exists(f), paste("Figure not found:", fname)))
    list(src = f, width = "100%", contentType = "image/png", alt = fname)
  }
  tab  <- function(fname) { t <- read_tab(fname); validate(need(!is.null(t), paste("Table not found:", fname)))
  mutate(t, across(where(~ is.numeric(.x) && all(is.na(.x) | .x == round(.x))), as.integer)) }   # 115 not 115.000
  comp <- function(fname) tab(fname) %>% rename(cluster = 1)
  src_line <- function(s) paste0("Held-out test set · flow #", s$idx,
                                 if (s$edited) " · values edited, label refers to the original flow" else "")
  
  # ---------- generic detector ----------
  make_detector <- function(id, test, fields, predictor, render_fn, extra_cols = NULL) {
    st <- reactiveValues(idx = sample(nrow(test), 1))
    observeEvent(input[[paste0(id, "_rand")]], st$idx <- sample(nrow(test), 1))
    row <- reactive(test[st$idx, ])
    output[[paste0(id, "_fields")]] <- renderUI(lapply(fields, function(f)
      numericInput(paste0(id, "_f_", f), f, value = as.numeric(row()[[f]]))))
    res <- eventReactive(input[[paste0(id, "_go")]], {
      r <- row(); edited <- FALSE
      for (f in fields) {
        v <- input[[paste0(id, "_f_", f)]]; o <- as.numeric(r[[f]])
        if (!is.null(v) && !is.na(v) && abs(v - o) > 1e-9 * max(1, abs(o))) { r[[f]] <- v; edited <- TRUE }
      }
      list(row = r, idx = st$idx, edited = edited, res = tryCatch(predictor(r), error = function(e) e))
    })
    output[[paste0(id, "_out")]] <- renderUI({
      if (input[[paste0(id, "_go")]] == 0)
        return(placeholder("satellite-dish", "Load a flow, then click 'Analyse flow'",
                           "Both methods of this family analyse the same held-out test flow."))
      s <- res()
      if (inherits(s$res, "error")) return(div(class = "alert alert-danger", conditionMessage(s$res)))
      render_fn(s)
    })
    output[[paste0(id, "_table")]] <- renderTable({
      s <- res(); req(!inherits(s$res, "error"))
      s$row %>% select(any_of(c(fields, extra_cols))) %>% mutate(across(everything(), as.character))
    })
  }
  
  # ---------- generic batch ----------
  make_batch <- function(id, predictor, methods) {
    batch <- reactive({
      req(input[[paste0(id, "_file")]])
      df <- read_csv(input[[paste0(id, "_file")]]$datapath, show_col_types = FALSE)
      note <- if (nrow(df) > MAX_ROWS) paste0("first ", MAX_ROWS, " of ", nrow(df), " rows") else paste(nrow(df), "rows")
      df <- head(df, MAX_ROWS)
      tr <- input[[paste0(id, "_truth")]]
      truth <- if ("label" %in% names(df)) ifelse(as.character(df$label) %in% c("1", "attack"), "attack", "normal")
      else if (tr != "none") rep(tr, nrow(df)) else NULL
      list(df = df, note = note, truth = truth, res = tryCatch(predictor(df), error = function(e) e))
    })
    output[[paste0(id, "_bsum")]] <- renderUI({
      if (is.null(input[[paste0(id, "_file")]]))
        return(placeholder("file-csv", "Upload a CSV of raw flows", paste("Every row is analysed by", paste(names(methods), collapse = " and "), ".")))
      b <- batch()
      if (inherits(b$res, "error")) return(div(class = "alert alert-danger", conditionMessage(b$res)))
      m <- methods
      boxes <- layout_column_wrap(width = 1/3, fill = FALSE,
                                  value_box("Flows analysed", nrow(b$res), showcase = icon("database"), theme = "primary", p(b$note)),
                                  value_box(paste(names(m)[1], "· attacks"), sprintf("%.1f%%", 100 * mean(b$res[[m[1]]] == "attack")),
                                            showcase = icon("triangle-exclamation"), theme = "danger", p(paste(sum(b$res[[m[1]]] == "attack"), "flows"))),
                                  value_box(paste(names(m)[2], "· attacks"), sprintf("%.1f%%", 100 * mean(b$res[[m[2]]] == "attack")),
                                            showcase = icon("triangle-exclamation"), theme = "warning", p(paste(sum(b$res[[m[2]]] == "attack"), "flows"))))
      if (is.null(b$truth)) return(boxes)
      f1 <- function(pr, t) { tp <- sum(pr == "attack" & t == "attack"); den <- 2 * tp + sum(pr != t)
      if (den == 0) NA else 2 * tp / den }
      perf <- tibble(Method = names(m),
                     Accuracy = map_dbl(m, ~ mean(b$res[[.x]] == b$truth)),
                     `F1 (attack)` = map_dbl(m, ~ f1(b$res[[.x]], b$truth)))
      tagList(boxes, card(card_header("Performance against the true class"),
                          div(style = "padding: 0 1rem", renderTable(perf, digits = 3, na = "– (no attacks in file)"))))
    })
    output[[paste0(id, "_btable")]] <- renderTable({
      b <- batch(); req(!inherits(b$res, "error"))
      out <- b$res
      if (!is.null(b$truth)) out <- bind_cols(tibble(true = b$truth), out)
      head(out, 30)
    })
    output[[paste0(id, "_dl")]] <- downloadHandler(
      filename = function() paste0("predictions_", id, ".csv"),
      content  = function(f) { b <- batch(); write_csv(bind_cols(b$df, b$res), f) })
  }
  
  # =============== SUPERVISED (UNSW-NB15) ===============
  make_detector("su", U$test, U_FIELDS, predict_unsw, extra_cols = c("proto", "service", "state"),
                render_fn = function(s) {
                  r <- s$res; truth <- as.character(s$row$label); preds <- c(r$knn, r$tree)
                  tagList(
                    banner("sup", "Supervised detector · UNSW-NB15", "Two classifiers trained with labels analyse the same flow."),
                    layout_column_wrap(width = 1/3, fill = FALSE,
                                       value_box("Real label", toupper(truth), showcase = icon("tag"),
                                                 theme = if (truth == "attack") "danger" else "success",
                                                 p(paste("Attack category:", s$row$attack_cat)), p(src_line(s))),
                                       value_box("Methods correct", sprintf("%d / 2", sum(preds == truth)),
                                                 showcase = icon("list-check"), theme = "primary", p("KNN and decision tree")),
                                       value_box("Deployed model", "Decision tree", showcase = icon("trophy"), theme = "secondary",
                                                 p(sprintf("best test F1: %.3f (KNN %.3f)", sup_f1("Decision tree"), sup_f1("KNN"))))),
                    layout_column_wrap(width = 1/2, fill = FALSE,
                                       method_card("K-Nearest Neighbours", "Supervised · distance-based", r$knn, truth,
                                                   sprintf("%d of the %d nearest training flows vote '%s'. Model F1 on the test set: %.3f.",
                                                           round(r$knn_vote / 100 * U$knn$k), U$knn$k, r$knn, sup_f1("KNN"))),
                                       method_card("Decision tree", "Supervised · rule-based (deployed)", r$tree, truth,
                                                   sprintf("The flow reaches a leaf that is %.1f%% '%s' (pruned tree, %s). Model F1 on the test set: %.3f.",
                                                           r$tree_conf, r$tree, SUP$parameter[SUP$model == "Decision tree"], sup_f1("Decision tree")))),
                    div(class = "section-title", "Flow attributes"),
                    card(div(style = "overflow-x:auto", tableOutput("su_table"))))
                })
  make_batch("su", predict_unsw, c(KNN = "knn", `Decision tree` = "tree"))
  
  output$su_boxes <- renderUI(layout_column_wrap(width = 1/4, fill = FALSE,
                                                 value_box("KNN", sprintf("F1 %.3f", sup_f1("KNN")), showcase = icon("users"), theme = "primary",
                                                           p(SUP$parameter[SUP$model == "KNN"])),
                                                 value_box("Decision tree", sprintf("F1 %.3f", sup_f1("Decision tree")), showcase = icon("sitemap"), theme = "success",
                                                           p(paste(SUP$parameter[SUP$model == "Decision tree"], "· deployed"))),
                                                 value_box("Train / test flows", paste(format(length(U$knn$y), big.mark = ","), "/", format(nrow(U$test), big.mark = ",")),
                                                           showcase = icon("database"), theme = "secondary", p("stratified 70 / 30")),
                                                 value_box("KNN attributes", length(U$params$num_features), showcase = icon("filter"), theme = "info",
                                                           p("after correlation + information gain"))))
  
  output$t_su_clean     <- renderTable(tab("cleaning_log.csv") %>% select(-any_of("dataset")))
  output$t_su_split     <- renderTable(tab("split_check_unsw.csv"), digits = 2)
  output$f_su_transform <- renderImage(fig("transform_unsw_sbytes.png"), deleteFile = FALSE)
  output$f_su_corr      <- renderImage(fig("corr_unsw.png"), deleteFile = FALSE)
  output$f_su_ig        <- renderImage(fig("info_gain_unsw.png"), deleteFile = FALSE)
  output$t_su_transform <- renderTable(tab("transform_summary_unsw.csv"), digits = 2)
  output$f_su_knn       <- renderImage(fig("knn_k_unsw.png"), deleteFile = FALSE)
  output$t_su_knn_cv    <- renderTable(tab("knn_cv_unsw.csv"), digits = 4)
  output$t_su_knn       <- renderTable(tab("supervised_unsw.csv") %>% filter(model == "KNN") %>% select(-dataset), digits = 3)
  output$f_su_tree      <- renderImage(fig("tree_unsw.png"), deleteFile = FALSE)
  output$f_su_cp        <- renderImage(fig("tree_cp_unsw.png"), deleteFile = FALSE)
  output$t_su_tree      <- renderTable(tab("supervised_unsw.csv") %>% filter(model == "Decision tree") %>% select(-dataset), digits = 3)
  output$t_su_all       <- renderTable(tab("supervised_unsw.csv") %>% select(-dataset), digits = 3)
  output$t_su_bytype    <- renderTable(tab("detection_by_type_unsw.csv"), digits = 1)
  output$t_su_proto     <- renderTable(tab("unsw_eval_protocols.csv") %>%
                                         select(model, method, accuracy_mean, accuracy_sd, error_mean, error_sd, f1_mean, f1_sd), digits = 4, na = "–")
  output$f_su_proto     <- renderImage(fig("unsw_eval_protocols.png"), deleteFile = FALSE)
  output$f_su_fit       <- renderImage(fig("unsw_fit_curve.png"), deleteFile = FALSE)
  output$t_su_fit       <- renderTable(tab("unsw_fit_curve.csv") %>% select(-cv_error) %>%
                                         filter(model == "KNN" | complexity %in% c(1, 2, 4, 7, 11, 16, 22, 31, 42, 59, 100, 151, 209, 264, 302)), digits = 4)
  output$t_su_pre       <- renderTable(tab("unsw_with_without_preprocessing.csv"), digits = 3)
  
  # =============== UNSUPERVISED (N-BaIoT) ===============
  make_detector("nb", N$test, N_FIELDS, predict_nb,
                render_fn = function(s) {
                  r <- s$res; truth <- as.character(s$row$label); preds <- c(r$kmeans, r$dbscan)
                  kp <- N$km$profile %>% filter(cluster == r$kmeans_cluster)
                  dp <- N$db$profile %>% filter(cluster == r$dbscan_cluster)
                  prof <- function(pf) sprintf("In training: %s flows, %.1f%% attacks, mostly '%s' (%.1f%%).",
                                               format(pf$n, big.mark = ","), pf$pct_attack, pf$top_class, pf$top_pct)
                  tagList(
                    banner("uns", "Unsupervised detector · N-BaIoT", "Two clusterings fitted without labels place the same flow in a group."),
                    layout_column_wrap(width = 1/3, fill = FALSE,
                                       value_box("Real class", toupper(truth), showcase = icon("tag"),
                                                 theme = if (truth == "attack") "danger" else "success",
                                                 p(paste0("Class: ", s$row$class, " · botnet: ", s$row$botnet)), p(src_line(s))),
                                       value_box("Methods correct", sprintf("%d / 2", sum(preds == truth)),
                                                 showcase = icon("list-check"), theme = "primary", p("K-means and DBSCAN")),
                                       value_box("Behaviour group found (K-means)", kp$top_class, showcase = icon("circle-nodes"),
                                                 theme = "info", p(sprintf("cluster %d of %d, found without labels", r$kmeans_cluster, N$km$k)))),
                    layout_column_wrap(width = 1/2, fill = FALSE,
                                       method_card("K-means", "Unsupervised · partitioning", r$kmeans, truth,
                                                   paste(sprintf("Nearest centroid: cluster %d of %d. Prediction = majority label of that cluster.",
                                                                 r$kmeans_cluster, N$km$k), prof(kp), sprintf("Test F1: %.3f.", uns_f1("K-means")))),
                                       method_card("DBSCAN", "Unsupervised · density-based", r$dbscan, truth,
                                                   if (r$dbscan_cluster == 0)
                                                     sprintf("NOISE: not density-reachable from any group (eps = %.3f, minPts = %d). In training, %.1f%% of noise points were attacks. Test F1: %.3f.",
                                                             N$db$eps, N$db$minPts, dp$pct_attack, uns_f1("DBSCAN"))
                                                   else paste(sprintf("Inside dense group %d. Prediction = majority label of that group.", r$dbscan_cluster),
                                                              prof(dp), sprintf("Test F1: %.3f.", uns_f1("DBSCAN"))))),
                    div(class = "section-title", "Flow attributes (5 of the 115)"),
                    card(div(style = "overflow-x:auto", tableOutput("nb_table"))))
                })
  make_batch("nb", predict_nb, c(`K-means` = "kmeans", DBSCAN = "dbscan"))
  
  output$nb_boxes <- renderUI(layout_column_wrap(width = 1/4, fill = FALSE,
                                                 value_box("K-means", sprintf("F1 %.3f", uns_f1("K-means")), showcase = icon("circle-nodes"), theme = "info",
                                                           p(uns_par("K-means"))),
                                                 value_box("DBSCAN", sprintf("F1 %.3f", uns_f1("DBSCAN")), showcase = icon("braille"), theme = "success",
                                                           p(uns_par("DBSCAN"))),
                                                 value_box("PCA", paste(N$params$n_pc, "components"), showcase = icon("compress"), theme = "secondary",
                                                           p(paste("95% of the variance of", length(N$params$feat), "attributes"))),
                                                 value_box("ARI vs 11 classes", sprintf("%.3f / %.3f", UNS$ari_test[UNS$method == "K-means"], UNS$ari_test[UNS$method == "DBSCAN"]),
                                                           showcase = icon("scale-balanced"), theme = "primary", p("K-means / DBSCAN, test set"))))
  
  output$t_nb_inspect  <- renderTable(tab("nb_inspection.csv"))
  output$f_nb_corr     <- renderImage(fig("nb_corr.png"), deleteFile = FALSE)
  output$f_nb_scree    <- renderImage(fig("nb_pca_scree.png"), deleteFile = FALSE)
  output$f_nb_pca2d    <- renderImage(fig("nb_pca_2d.png"), deleteFile = FALSE)
  output$f_nb_k        <- renderImage(fig("nb_kmeans_k.png"), deleteFile = FALSE)
  output$t_nb_kgrid    <- renderTable(tab("nb_kmeans_grid.csv"), digits = 3)
  output$t_nb_kcomp    <- renderTable(comp("nb_kmeans_composition_test.csv"))
  output$f_nb_eps      <- renderImage(fig("nb_dbscan_eps.png"), deleteFile = FALSE)
  output$t_nb_dbgrid   <- renderTable(tab("nb_dbscan_grid.csv"), digits = 3)
  output$t_nb_dbcomp   <- renderTable(comp("nb_dbscan_composition_test.csv"))
  output$t_nb_uns      <- renderTable(tab("nb_unsupervised.csv"), digits = 3)
  output$f_nb_clusters <- renderImage(fig("nb_clusters_pca.png"), deleteFile = FALSE)
  output$t_nb_shape_sum <- renderTable(tab("nb_shape_summary.csv"), digits = 3)
  output$t_nb_shape     <- renderTable(tab("nb_cluster_shape.csv"), digits = 2)
  output$f_nb_shape     <- renderImage(fig("nb_cluster_shape.png"), deleteFile = FALSE)
  output$t_nb_pre       <- renderTable(tab("nb_with_without_preprocessing.csv"), digits = 3)
  
  # =============== OVERVIEW ===============
  output$ov_boxes <- renderUI(layout_column_wrap(width = 1/4, fill = FALSE,
                                                 value_box("KNN · supervised", sprintf("F1 %.3f", sup_f1("KNN")), showcase = icon("users"),
                                                           theme = "primary", p("UNSW-NB15 test set")),
                                                 value_box("Decision tree · supervised", sprintf("F1 %.3f", sup_f1("Decision tree")), showcase = icon("sitemap"),
                                                           theme = "primary", p("UNSW-NB15 test set · deployed")),
                                                 value_box("K-means · unsupervised", sprintf("F1 %.3f", uns_f1("K-means")), showcase = icon("circle-nodes"),
                                                           theme = "success", p("N-BaIoT test set")),
                                                 value_box("DBSCAN · unsupervised", sprintf("F1 %.3f", uns_f1("DBSCAN")), showcase = icon("braille"),
                                                           theme = "success", p("N-BaIoT test set"))))
  
  output$t_choice <- renderTable(tibble(
    Family   = c("Supervised", "Unsupervised", "Rejected", "Rejected"),
    Dataset  = c("UNSW-NB15", "N-BaIoT (Danmini Doorbell)", "TON_IoT", "UNSW-NB15 for clustering"),
    Methods  = c("KNN, decision tree", "K-means, DBSCAN", "–", "–"),
    Reason   = c("Labelled, realistic, hard classes; the choice of k matters",
                 "115 continuous attributes, no categorical columns, real infected IoT device, 11 known behaviours to verify k",
                 "Too easy to separate: cannot discriminate parameter choices",
                 "Mixed types and one-hot binary columns distort Euclidean distance"),
    Evidence = c("KNN CV F1 0.868 (k = 1) → 0.886 (k = 11)",
                 sprintf("Benign vs botnet F1 without labels: %.3f (K-means), %.3f (DBSCAN)", uns_f1("K-means"), uns_f1("DBSCAN")),
                 "KNN F1 0.996 at k = 1, flat k curve (iteration 1)",
                 "Purity 0.67–0.71, majority F1 0.82–0.85 (iteration 1)")))
  output$f_knn_ton      <- renderImage(fig("rejected/knn_k_ton.png"), deleteFile = FALSE)
  output$f_old_clusters <- renderImage(fig("rejected/clusters_pca_unsw.png"), deleteFile = FALSE)
  
  output$t_summary <- renderTable(bind_rows(
    tab("supervised_unsw.csv") %>%
      transmute(Family = "Supervised", Dataset = "UNSW-NB15", Method = model, Parameters = parameter,
                `F1 attack (test)` = f1, `Accuracy (test)` = accuracy, `ARI vs classes (test)` = NA_real_),
    tab("nb_unsupervised.csv") %>%
      transmute(Family = "Unsupervised", Dataset = "N-BaIoT", Method = method, Parameters = parameters,
                `F1 attack (test)` = f1_attack_test, `Accuracy (test)` = NA_real_, `ARI vs classes (test)` = ari_test)),
    digits = 3, na = "–")
}

shinyApp(ui, server)