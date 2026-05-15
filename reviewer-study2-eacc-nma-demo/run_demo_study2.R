suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
  library(purrr)
  library(MASS)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

cmd <- commandArgs(FALSE)
file_arg <- grep("^--file=", cmd, value = TRUE)
script_path <- if (length(file_arg)) {
  normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE)
} else {
  normalizePath(sys.frames()[[1]]$ofile %||% file.path(getwd(), "run_demo_study2.R"), winslash = "/", mustWork = FALSE)
}
repo_root <- dirname(script_path)
if (!file.exists(file.path(repo_root, "R", "core_methods.R"))) {
  repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}
options(reviewer_demo_root = repo_root)

source(file.path(repo_root, "R", "core_methods.R"))

data_files <- c(
  file.path(repo_root, "data", "demo_external_db1.csv"),
  file.path(repo_root, "data", "demo_external_db2.csv")
)
if (!all(file.exists(data_files))) source(file.path(repo_root, "data", "generate_demo_data.R"))

out_dir <- file.path(repo_root, "outputs_demo")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

db_map <- list(
  DB1 = readr::read_csv(data_files[1], show_col_types = FALSE),
  DB2 = readr::read_csv(data_files[2], show_col_types = FALSE)
)

trial_pool <- simulate_binary_database(
  n = 1800,
  probs = c(age65 = 0.52, htn = 0.46, male = 0.49, smoke = 0.29),
  cor_mat = matrix(
    c(
      1.00, 0.28, 0.10, -0.06,
      0.28, 1.00, 0.05,  0.03,
      0.10, 0.05, 1.00,  0.10,
     -0.06, 0.03, 0.10,  1.00
    ),
    nrow = 4,
    byrow = TRUE,
    dimnames = list(ALL_VARS, ALL_VARS)
  ),
  seed = 8001
)

targets_tbl <- tibble::tibble(
  target_id = 1:3,
  age65 = c(0.35, 0.50, 0.65),
  htn   = c(0.45, 0.50, 0.55),
  male  = c(0.45, 0.50, 0.55),
  smoke = c(0.25, 0.35, 0.45)
)

beta_pm <- c(male = 0.26, smoke = 0.30)
alpha0 <- qnorm(0.10) - 0.5 * sum(beta_pm)
tau <- c(A = 0, B = -0.20, C = -0.36)
em_list <- build_em("opposite")
truth_tab <- truth_bc(targets_tbl, tau = tau, em_list = em_list)

trial_specs <- tibble::tribble(
  ~Study, ~Edge, ~Trt1, ~Trt2, ~n_per_arm, ~kappa,
  "AB-1", "AB", "A",   "B",   120,        0.010,
  "AB-2", "AB", "A",   "B",   120,       -0.005,
  "AC-1", "AC", "A",   "C",   100,        0.005,
  "AC-2", "AC", "A",   "C",   100,       -0.010
)

REPS <- 3L
B_BOOT <- 5L
all_rows <- list()

for (rep_idx in seq_len(REPS)) {
  set.seed(9000 + rep_idx)
  ipd_trials <- lapply(seq_len(nrow(trial_specs)), function(i) {
    sp <- trial_specs[i, ]
    targets_trial <- c(
      age65 = 0.50,
      htn = 0.45 + 0.1 * runif(1),
      male = 0.45 + 0.1 * runif(1),
      smoke = 0.25 + 0.1 * runif(1)
    )
    generate_trial_ipd(
      trial_id = sp$Study,
      edge = sp$Edge,
      trt1 = sp$Trt1,
      trt2 = sp$Trt2,
      n_per_arm = sp$n_per_arm,
      pool_df = trial_pool,
      targets = targets_trial,
      tau = tau,
      em_list = em_list,
      beta_pm = beta_pm,
      alpha0 = alpha0,
      kappa = sp$kappa
    )
  })
  ipd_all <- dplyr::bind_rows(ipd_trials)
  agd_all <- ipd_all %>%
    dplyr::group_split(Study, .keep = TRUE) %>%
    lapply(make_agd9_for_trial) %>%
    dplyr::bind_rows()

  overall_only <- agd_all %>%
    dplyr::filter(type == "overall") %>%
    dplyr::transmute(Study, Edge, Trt1, Trt2, TE, se) %>%
    merge(data.frame(target_id = targets_tbl$target_id), by = NULL) %>%
    dplyr::rename(seTE = se)
  bc_nma <- run_fe_nma_by_target(overall_only, method = "NMA", truth_tab = truth_tab)

  for (db_name in names(db_map)) {
    external_df <- db_map[[db_name]]
    match_list <- lapply(split(agd_all, agd_all$Study), function(df_study) {
      overall <- df_study %>% dplyr::filter(type == "overall")
      targets_trial <- c(age65 = overall$age65[1], htn = overall$htn[1], male = overall$male[1], smoke = overall$smoke[1])
      obj <- match_external_moments(external_df, targets = targets_trial, n_match = 250)
      obj$targets <- targets_trial
      obj
    })

    agd_eacc <- dplyr::bind_rows(lapply(names(match_list), function(study_id) {
      blup_impute_agd4(
        agd_all %>% dplyr::filter(Study == study_id),
        mu = match_list[[study_id]]$mu,
        Sigma = match_list[[study_id]]$Sigma,
        random = FALSE
      )
    }))
    pred_eacc <- edge_trial_predictions(agd_eacc, targets_tbl, method = "EACC-NMA", use_nmi = FALSE)
    bc_eacc <- run_fe_nma_by_target(pred_eacc, method = "EACC-NMA", truth_tab = truth_tab)

    bc_full <- run_fullboot_generic(agd_all, match_list, targets_tbl = targets_tbl, B = B_BOOT, rematch = FALSE) %>%
      dplyr::mutate(method = "Fullboot-EACC-NMA") %>%
      dplyr::left_join(truth_tab, by = "target_id") %>%
      dplyr::mutate(bias = mean - BC_true, covered = lwr <= BC_true & BC_true <= upr)

    all_rows[[length(all_rows) + 1]] <- dplyr::bind_rows(
      dplyr::mutate(bc_nma, external_db = db_name, rep = rep_idx, .before = 1),
      dplyr::mutate(bc_eacc, external_db = db_name, rep = rep_idx, .before = 1),
      dplyr::mutate(bc_full, external_db = db_name, rep = rep_idx, .before = 1)
    )
  }
}

all_results <- dplyr::bind_rows(all_rows)
summary_results <- summarise_performance(all_results)

readr::write_csv(all_results, file.path(out_dir, "study2_all_reps.csv"))
readr::write_csv(summary_results, file.path(out_dir, "study2_summary.csv"))
message("Study 2 demo complete. Outputs written to: ", out_dir)
