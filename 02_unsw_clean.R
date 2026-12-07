library(tidyverse)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

unsw_train <- read_csv("data/unsw/unsw_train.csv", show_col_types = FALSE)
unsw_test  <- read_csv("data/unsw/unsw_test.csv",  show_col_types = FALSE)

log_steps <- tibble(dataset = character(), step = character(), rows = integer(), cols = integer())
log_step <- function(df, dataset, step) {
  log_steps <<- add_row(log_steps, dataset = dataset, step = step, rows = nrow(df), cols = ncol(df))
  cat(sprintf("%-5s | %-45s | rows: %7d | cols: %3d\n", dataset, step, nrow(df), ncol(df)))
  df
}
# Same features, different label = erroneous record (exact duplicates already removed)
remove_conflicts <- function(df, label_cols) {
  key <- do.call(paste, c(df[setdiff(names(df), label_cols)], sep = "|"))
  bad <- unique(key[duplicated(key)])
  cat("   conflicting feature vectors found:", length(bad), "\n")
  df[!key %in% bad, ]
}

unsw <- bind_rows(unsw_train, unsw_test) %>% log_step("UNSW", "0. Integration (train + test merged)")
unsw <- unsw %>% select(-id) %>% log_step("UNSW", "1. Selection: drop identifier 'id'")
unsw <- unsw %>% mutate(service = if_else(service == "-", "none", service),
                        attack_cat = str_trim(attack_cat)) %>%
  log_step("UNSW", "2. Missing: '-' in service -> 'none'")
cat("   is_ftp_login values before fix:\n"); print(table(unsw$is_ftp_login))
unsw <- unsw %>% mutate(is_ftp_login = as.integer(is_ftp_login > 0)) %>%
  log_step("UNSW", "3. Erroneous: binary flag forced to 0/1")
unsw <- unsw %>% distinct() %>% log_step("UNSW", "4. Erroneous: remove exact duplicates")
unsw <- remove_conflicts(unsw, c("label", "attack_cat")) %>%
  log_step("UNSW", "5. Erroneous: remove conflicting labels")
unsw <- unsw %>%
  mutate(proto = fct_lump_prop(proto, prop = 0.01, other_level = "other"),
         state = fct_lump_prop(state, prop = 0.01, other_level = "other"),
         service = factor(service), attack_cat = factor(attack_cat),
         label = factor(label, levels = c(0, 1), labels = c("normal", "attack"))) %>%
  log_step("UNSW", "6. Typing: factors + rare levels -> 'other'")

cat("\nRemaining NA values:", sum(is.na(unsw)), "\n")
cat("\nClass distribution after cleaning:\n"); print(table(unsw$attack_cat)); print(table(unsw$label))
saveRDS(unsw, "data/processed/unsw_clean.rds")
write_csv(log_steps, "results/tables/cleaning_log.csv")
cat("\nSaved data/processed/unsw_clean.rds and results/tables/cleaning_log.csv\n")