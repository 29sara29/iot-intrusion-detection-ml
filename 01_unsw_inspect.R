library(tidyverse)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

unsw_train <- read_csv("data/unsw/unsw_train.csv", show_col_types = FALSE)
unsw_test  <- read_csv("data/unsw/unsw_test.csv",  show_col_types = FALSE)

inspect <- function(df, name, targets, ignore_for_dup = NULL) {
  cat("\n==================", name, "==================\n")
  cat("Rows:", nrow(df), "| Columns:", ncol(df), "\n")
  types <- sapply(df, function(x) class(x)[1])
  cat("\nColumn types:\n"); print(table(types))
  report <- tibble(
    column   = names(df), type = types,
    n_unique = sapply(df, n_distinct),
    n_NA     = colSums(is.na(df)),
    n_dash   = sapply(df, function(x) if (is.character(x)) sum(x == "-", na.rm = TRUE) else 0),
    n_inf    = sapply(df, function(x) if (is.numeric(x)) sum(is.infinite(x)) else 0)
  ) %>% mutate(pct_missing = round(100 * (n_NA + n_dash) / nrow(df), 1))
  write_csv(report, paste0("results/tables/inspect_", name, ".csv"))
  cat("\nColumns with missing values (NA or '-'):\n")
  print(report %>% filter(n_NA + n_dash > 0) %>% select(column, type, n_NA, n_dash, pct_missing), n = Inf)
  cat("\nInfinite values:", sum(report$n_inf), "\n")
  cat("Constant columns:", paste(report$column[report$n_unique == 1], collapse = ", "), "\n")
  cat("\nCategorical (text) columns and number of levels:\n")
  print(report %>% filter(type == "character") %>% select(column, n_unique), n = Inf)
  dup_df <- if (is.null(ignore_for_dup)) df else select(df, -all_of(ignore_for_dup))
  cat("\nDuplicated rows:", sum(duplicated(dup_df)), "\n")
  for (t in targets) {
    cat("\nClass distribution of", t, ":\n")
    print(df %>% count(.data[[t]], sort = TRUE) %>% mutate(pct = round(100 * n / sum(n), 2)), n = Inf)
  }
}

inspect(unsw_train, "unsw_train", c("label", "attack_cat"), ignore_for_dup = "id")
inspect(unsw_test,  "unsw_test",  c("label", "attack_cat"), ignore_for_dup = "id")