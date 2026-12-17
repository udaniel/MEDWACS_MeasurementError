# reproduce_figures.R
#
# Reproduces Figures 2 to 5 of the paper on measurement error in the self-measured inputs of MEDWACS, from the cleaned
# data and the two models in this folder. Figure 1 is a diagram and has no code.
#   Figure 2  ROCAUC of MEDWACS and MEDWACS-6 without error, overall and in 19 subgroups of the internal test set
#   Figure 3  Change in calibration-in-the-large under systematic bias in height (A) and in upper leg length (ULL) and arm
#             circumference (AC) (B)
#   Figure 4  ROCAUC lost under random error in height and in ULL and AC
#   Figure 5  Decision curves without error and under ULL and AC error
#
# Run (from any working directory):  Rscript reproduce_figures.R            (run times are in README.md)
#                                    Rscript reproduce_figures.R --quick    (quick test)
# The script moves to its own folder, where data/ and models/ are. Each figure is saved to figures/ in that folder as PNG
# (300 dpi) and PDF; the quick test writes to figures_quick/ instead.


#### 1. Packages ####
# Versions used for the paper, with R 4.6.2. Missing packages are installed from CRAN. Other versions are used as they are,
# with a note, because a different version can change the numbers or the look of a figure.
PAPER_VERSIONS <- c(dplyr = "1.2.1", tidyr = "1.3.2", purrr = "1.2.2", ggplot2 = "4.0.3", patchwork = "1.3.2", ragg = "1.5.2",
                    caret = "7.0-1", nnet = "7.3-21", rsample = "1.3.2")
missing_pkgs <- names(PAPER_VERSIONS)[!vapply(names(PAPER_VERSIONS), requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
if (getRversion() != "4.6.2") message("Note: this is R ", getRversion(), "; the paper used R 4.6.2.")
for (pkg in names(PAPER_VERSIONS)) {
    if (packageVersion(pkg) != PAPER_VERSIONS[[pkg]])
        message("Note: ", pkg, " ", packageVersion(pkg), " is installed; the paper used ", PAPER_VERSIONS[[pkg]], ".")
}
suppressPackageStartupMessages({
    library(dplyr); library(tidyr); library(purrr); library(ggplot2); library(patchwork); library(caret); library(parallel)
})


#### 2. Settings ####
QUICK <- FALSE   # <<< QUICK TEST: TRUE (or `Rscript reproduce_figures.R --quick`) uses 20 resamples and 20 replicates and writes
                 #     to figures_quick/. It shows that everything runs; its numbers are noisy and are not the paper's.
if ("--quick" %in% commandArgs(trailingOnly = TRUE)) QUICK <- TRUE
N_BOOT <- if (QUICK) 20 else 1000   # bootstrap resamples (1,000 in the paper)
N_REPS <- if (QUICK) 20 else 1000   # replicates of random error per dataset (1,000 in the paper)
N_WORKERS <- max(1, min(16, parallel::detectCores() - 2))   # parallel R processes; the numbers do not depend on it
FIG_DIR <- if (QUICK) "figures_quick" else "figures"

# Seeds and error scenarios of the paper (changing them changes the numbers)
SEED_BOOT_TABLE <- 27              # bootstrap resamples: the seed of the original MEDWACS paper
SEED_MC_BASE <- 1e6                # ULL and AC random error on the same people (Figure 5): replicate r of dataset k uses set.seed(base + 10000 * k + r)
SEED_COMBINED_BASE <- 2e6          # ULL and AC random error on bootstrap resample b (Figure 4), set.seed(base + 10000 * k + b)
SEED_HEIGHT_COMBINED_BASE <- 6e6   # height random error on bootstrap resample b (Figure 4), set.seed(base + 10000 * k + b)
GRID_CM <- c(-5, -2, 0, 2, 5)      # systematic bias added to ULL and to AC, every combination (cm; Figure 3B)
NOISE_SD_CM <- 1:10                # SD of the random error added to ULL and AC (cm)
STRESS_BIAS_CM <- c(-5, 5)         # systematic bias on both ULL and AC in the decision curves (cm)
STRESS_NOISE_SD <- 5               # random error of the decision curves (cm)
DCA_THRESHOLDS <- seq(0, 0.99, by = 0.01)
BIAS_HEIGHT_CM <- c(-1, 1, 2, 3)   # systematic height bias (cm; Figure 3A)
NOISE_SD_HEIGHT_CM <- 1:5          # SD of the random height error (cm)


#### 3. Data and models ####
# data/, models/ and the figure folders sit next to this script, so the working directory becomes the folder of this script,
# wherever R was started. The folder is found when the script is run with Rscript or source(), and also when it is run line by
# line in RStudio or in VS Code (R extension): there the file of the active editor tab is used, through the rstudioapi package
# (a CRAN package, installed separately; the VS Code extension emulates it). The parallel workers started in section 5
# inherit the folder.
script_dir <- function() {
    file <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))   # Rscript
    if (!length(file)) file <- unlist(lapply(rev(sys.frames()), function(fr) fr$ofile))             # source()
    if (!length(file) && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())   # line by line
        file <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) NULL)
    if (length(file) && nzchar(file[1])) dirname(normalizePath(file[1])) else NA_character_
}
script_folder <- script_dir()
if (!is.na(script_folder)) setwd(script_folder)
if (!file.exists("data/analysis_data.rds"))
    stop("data/analysis_data.rds not found in ", getwd(), ". data/ and models/ must sit next to this script. ",
         if (is.na(script_folder)) paste0("The folder of this script could not be determined: set the working directory to it, ",
                                          "or install the rstudioapi package and keep the script open in the active editor tab."))
message("Working directory: ", getwd())
analysis_data <- readRDS("data/analysis_data.rds")
read_models <- function() list(p7 = readRDS("models/warning_system_all.rds"),       # MEDWACS, the published model (never retrained)
                               p6 = readRDS("models/warning_system_6param.rds"))    # MEDWACS-6: height instead of ULL and AC
models <- read_models()
DATASETS <- c(test = "Internal (test set)", nhanes2023 = "External #1 (NHANES 2021-2023)", knhanes2023 = "External #2 (KNHANES 2023)")
DS_INDEX <- setNames(seq_along(DATASETS), names(DATASETS))   # k in the seeds
MODEL_LABELS <- c(p7 = "MEDWACS (7-parameter)", p6 = "MEDWACS-6")
eval_sets <- analysis_data[names(DATASETS)]


#### 4. Helper functions (from the analysis code of the paper) ####
# ROCAUC from the Mann-Whitney statistic; ties get mid-ranks, so it equals the trapezoid ROCAUC. y is TRUE for the outcome.
auc_fast <- function(p, y) {
    r <- rank(p)
    n1 <- sum(y); n0 <- length(y) - n1
    (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Calibration-in-the-large: intercept of logit(observed) ~ 1 + offset(logit(predicted)); 0 is ideal
citl_fit <- function(p, y) {
    lp <- qlogis(pmin(pmax(p, 1e-8), 1 - 1e-8))
    yy <- as.numeric(y)
    unname(glm.fit(x = matrix(1, length(yy), 1), y = yy, offset = lp, family = binomial())$coefficients[1])
}

# Net benefit at threshold t when everyone with a predicted risk at or above t is positive (the definition of dcurves)
net_benefit <- function(p, y, thresholds = DCA_THRESHOLDS) {
    n <- length(y)
    vapply(thresholds, function(t) {
        flag <- p >= t
        sum(flag & y) / n - sum(flag & !y) / n * t / (1 - t)
    }, numeric(1))
}

predict_risk <- function(model, d) predict(model, d, type = "prob")$X1   # risk of prediabetes or diabetes

# The paper's bootstrap resamples: set.seed(27), then rsample::bootstraps(apparent = TRUE), keeping the first `times`
# (the apparent resample comes last)
boot_indices <- function(n, times = N_BOOT, seed = SEED_BOOT_TABLE) {
    set.seed(seed)
    bs <- rsample::bootstraps(data.frame(i = seq_len(n)), times = times, apparent = TRUE)
    lapply(bs$splits[seq_len(times)], function(s) s$in_id)
}
q <- function(x, p) unname(quantile(x, p))

# ULL and AC error. Systematic bias adds the same shift for everyone. Random error adds z * s with one z ~ N(0, 1) per person
# and measurement, reused for every SD s; all SDs go into one predict() call for speed.
FEAT7 <- c("RIDAGEYR", "RIAGENDR", "VNAVEBPXSY", "BMXARMC", "BMXBMI", "BMXLEG", "BMXWAIST")   # the inputs of MEDWACS
perturb <- function(d, shift_leg, shift_arm) {
    d$BMXLEG <- d$BMXLEG + shift_leg
    d$BMXARMC <- d$BMXARMC + shift_arm
    d
}
sim_stack <- function(model, d, z_leg, z_arm, s_values) {   # returns one column of predicted risks per SD
    n <- nrow(d); k <- length(s_values)
    big <- d[rep(seq_len(n), times = k), FEAT7]
    s_rep <- rep(s_values, each = n)
    big$BMXLEG <- big$BMXLEG + rep(z_leg, times = k) * s_rep
    big$BMXARMC <- big$BMXARMC + rep(z_arm, times = k) * s_rep
    matrix(predict_risk(model, big), nrow = n)
}

# Height error. People type their height and BMI is computed from the true weight (BMI x height^2 in the data) and the typed
# height, so MEDWACS sees the error through BMI and MEDWACS-6 through height and BMI. `shift` is one value or one per row (cm).
FEAT_ALL <- c(FEAT7, "BMXHT")
perturb_height <- function(d, shift) {
    w <- d$BMXBMI * (d$BMXHT / 100)^2
    d$BMXHT <- d$BMXHT + shift
    d$BMXBMI <- w / (d$BMXHT / 100)^2
    d
}
# Random height error, one column per SD (1 to 5 cm): z * s with one z per person
HEIGHT_SCENARIOS <- paste0("noise_", NOISE_SD_HEIGHT_CM)
stack_height <- function(model, d, shifts) {   # all scenarios in one predict() call; one column per scenario
    n <- nrow(d); k <- ncol(shifts)
    big <- perturb_height(d[rep(seq_len(n), times = k), FEAT_ALL], as.vector(shifts))
    matrix(predict_risk(model, big), nrow = n)
}

# Runs fun(dataset, r) for r = 1..R in each dataset on the parallel workers (started in section 5); r is a replicate or a
# bootstrap resample. Each run sets its own seed from (dataset, r), so the numbers do not depend on the number of workers.
run_parallel <- function(fun, R) {
    force(fun)   # the workers get the function itself; they do not know its name
    tasks <- expand.grid(r = seq_len(R), ds = names(DATASETS), stringsAsFactors = FALSE)
    parLapplyLB(workers, seq_len(nrow(tasks)), function(k) fun(tasks$ds[k], tasks$r[k]), chunk.size = 5)
}

# Look of the figures
theme_medwacs <- function(base = 12) {
    theme_bw(base_size = base) +
        theme(axis.title = element_text(face = "bold"),
              legend.title = element_text(face = "bold"),
              legend.position = "top",
              strip.background = element_rect(fill = "grey95"),
              strip.text = element_text(face = "bold"))
}
MODEL_COLS <- setNames(c("#0072B2", "#E69F00"), unname(MODEL_LABELS[c("p7", "p6")]))
SIZE_LEVELS <- c("realistic", "pessimistic", "stress")   # error size from the literature summary of the paper
SIZE_COLOURS <- c(realistic = "#E3F0DC", pessimistic = "#FDF0CC", stress = "#F6D9D9")
lab <- function(d) factor(DATASETS[d], levels = DATASETS)
save_figure <- function(plot, name, width, height) {
    ggsave(file.path(FIG_DIR, paste0(name, ".png")), plot, width = width, height = height, dpi = 300, device = ragg::agg_png)
    ggsave(file.path(FIG_DIR, paste0(name, ".pdf")), plot, width = width, height = height, device = cairo_pdf)
    message("Saved ", file.path(FIG_DIR, name), ".png and .pdf")
}


#### 5. Predictions without error, the paper's bootstrap resamples and the parallel workers ####
clean <- imap(eval_sets, function(d, ds)
    list(y = d$binarize_diab == "X1", p7 = predict_risk(models$p7, d), p6 = predict_risk(models$p6, d)))
idx_mat <- map(eval_sets, ~ do.call(cbind, boot_indices(nrow(.x))))   # one column per resample (Figures 3 and 4)
dir.create(FIG_DIR, showWarnings = FALSE)

# The workers get everything defined so far. They read the model files themselves, which is much faster than receiving
# the models, and they start before any figure exists, because sending the large plot objects would be slow.
workers <- makePSOCKcluster(N_WORKERS)
clusterExport(workers, setdiff(ls(), c("models", "workers")))
invisible(clusterEvalQ(workers, {
    suppressPackageStartupMessages({ library(dplyr); library(purrr); library(caret) })
    models <- read_models()
    NULL
}))


#### 6. Figure 2: ROCAUC of both models without error, overall and in 19 subgroups of the internal test set ####
tst <- eval_sets$test
female <- as.character(tst$RIAGENDR) == "2"
ethn <- as.integer(as.character(tst$RIDRETH1))
educ <- as.integer(as.character(tst$DMDEDUC2))
sg <- function(variable, subgroup, keep) list(variable = variable, subgroup = subgroup, keep = keep)
subgroup_defs <- list(   # the definitions of the original MEDWACS paper
    sg("All participants", "All participants", rep(TRUE, nrow(tst))),
    sg("Age", "Younger than 65", tst$RIDAGEYR < 65),
    sg("Age", "65 or older", tst$RIDAGEYR >= 65),
    sg("Gender", "Female", female),
    sg("Gender", "Male", !female),
    sg("Smoking (serum cotinine, ng/mL)", "Lower than 14", tst$LBXCOT < 14),
    sg("Smoking (serum cotinine, ng/mL)", "14 or higher", tst$LBXCOT >= 14),
    sg("Ethnicity", "Mexican American", ethn == 1),
    sg("Ethnicity", "Other Hispanic", ethn == 2),
    sg("Ethnicity", "Non-Hispanic White", ethn == 3),
    sg("Ethnicity", "Non-Hispanic Black", ethn == 4),
    sg("Ethnicity", "Other race, including multiracial", ethn == 5),
    sg("BMI (kg/m2)", "Lower than 30", tst$BMXBMI < 30),
    sg("BMI (kg/m2)", "30 or higher", tst$BMXBMI >= 30),
    sg("Income (poverty income ratio)", "Less than 1", tst$INDFMPIR < 1),
    sg("Income (poverty income ratio)", "1 to less than 2", tst$INDFMPIR >= 1 & tst$INDFMPIR < 2),
    sg("Income (poverty income ratio)", "2 to less than 4", tst$INDFMPIR >= 2 & tst$INDFMPIR < 4),
    sg("Income (poverty income ratio)", "4 or more", tst$INDFMPIR >= 4),
    sg("Education", "Up to high school graduation", educ %in% 1:3),
    sg("Education", "Higher education", educ %in% 4:5))

# Each subgroup is resampled on its own with seed 27 set first, as in the original code; both models use the same resamples
fig2_data <- map_dfr(subgroup_defs, function(g) {
    idx <- boot_indices(sum(g$keep))
    map_dfr(names(models), function(mod) {
        ps <- clean$test[[mod]][g$keep]; ys <- clean$test$y[g$keep]
        b <- vapply(idx, function(i) auc_fast(ps[i], ys[i]), numeric(1))
        tibble(variable = g$variable, subgroup = g$subgroup, model = mod, n = sum(g$keep),
               boot_mean = mean(b), lower = q(b, 0.025), upper = q(b, 0.975))
    })
})

d2 <- fig2_data %>%
    mutate(label = sprintf("%s (n=%s)", subgroup, format(n, big.mark = ",", trim = TRUE)),
           variable = factor(if_else(variable == "All participants", "Overall", variable),
                             levels = unique(if_else(variable == "All participants", "Overall", variable))),
           model = factor(MODEL_LABELS[model], levels = names(MODEL_COLS)))
d2$label <- factor(d2$label, levels = rev(unique(d2$label)))          # first subgroup at the top
overall <- d2 %>% filter(variable == "Overall")
figure2 <- ggplot(d2, aes(boot_mean, label, colour = model)) +
    geom_vline(data = select(overall, model, boot_mean), aes(xintercept = boot_mean, colour = model), linetype = "dotted", show.legend = FALSE) +
    geom_pointrange(aes(xmin = lower, xmax = upper), position = position_dodge(width = 0.6), size = 0.3) +
    facet_grid(variable ~ ., scales = "free_y", space = "free_y", switch = "y", labeller = label_wrap_gen(20)) +
    scale_colour_manual(values = MODEL_COLS, name = NULL) +
    labs(x = "ROCAUC (bootstrap mean and 95% interval)", y = NULL) +
    theme_medwacs() +
    theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1))
save_figure(figure2, "Figure2_subgroup_rocauc", width = 10, height = 9)


#### 7. Simulations for Figures 3 to 5 ####
# (a) Every combination of a bias on ULL and a bias on AC (Figure 3B): one prediction per combination on the full sample;
#     the change in CITL (error minus no error) is paired on the paper's resamples
citl0 <- imap(clean, function(cl, ds) apply(idx_mat[[ds]], 2, function(i) citl_fit(cl$p7[i], cl$y[i])))   # MEDWACS without error
grid_tasks <- expand_grid(ds = names(DATASETS), ull = GRID_CM, ac = GRID_CM) %>% filter(ull != 0 | ac != 0)   # 24 per dataset
grid_cell <- function(k) {
    g <- grid_tasks[k, ]; cl <- clean[[g$ds]]
    p <- predict_risk(models$p7, perturb(eval_sets[[g$ds]], g$ull, g$ac))
    dcitl <- apply(idx_mat[[g$ds]], 2, function(i) citl_fit(p[i], cl$y[i])) - citl0[[g$ds]]
    tibble(dataset = g$ds, ull = g$ull, ac = g$ac, mean = mean(dcitl))
}
clusterExport(workers, c("citl0", "grid_tasks"))
message("Figure 3: ", nrow(grid_tasks), " combinations of a bias on ULL and AC ...")
grid_dcitl <- bind_rows(parLapplyLB(workers, seq_len(nrow(grid_tasks)), grid_cell, chunk.size = 1))

# (b) Height error (Figures 3A and 4). The systematic biases are one prediction per bias on the full sample. Round b uses the
#     paper's bootstrap resample b: the biases on it, and the random errors with a fresh error for every resampled person.
#     ROCAUC and CITL of both models in every scenario ("none" = no error).
DET_SCENARIOS <- paste0("bias_", BIAS_HEIGHT_CM)
det_pred <- imap(eval_sets, function(d, ds) map(set_names(DET_SCENARIOS), function(sc) {
    dd <- perturb_height(d, as.numeric(sub("bias_", "", sc)))
    list(p7 = predict_risk(models$p7, dd), p6 = predict_risk(models$p6, dd))
}))
height_round <- function(ds, b) {
    d <- eval_sets[[ds]]; i <- idx_mat[[ds]][, b]; di <- d[i, ]; yb <- clean[[ds]]$y[i]
    set.seed(SEED_HEIGHT_COMBINED_BASE + 1e4 * DS_INDEX[[ds]] + b)
    S <- outer(rnorm(length(i)), NOISE_SD_HEIGHT_CM)
    map_dfr(names(models), function(mod) {
        P <- cbind(none = clean[[ds]][[mod]][i], sapply(det_pred[[ds]], function(x) x[[mod]][i]),
                   `colnames<-`(stack_height(models[[mod]], di, S), HEIGHT_SCENARIOS))
        auc <- apply(P, 2, auc_fast, y = yb); citl <- apply(P, 2, citl_fit, y = yb)
        tibble(dataset = ds, round = b, model = mod, scenario = colnames(P), auc = auc, citl = citl)
    })
}
clusterExport(workers, "det_pred")
message("Figures 3 and 4: ", N_BOOT, " bootstrap rounds with height error x 3 datasets ...")
height_rounds <- bind_rows(run_parallel(height_round, N_BOOT)) %>%
    group_by(dataset, model, round) %>%
    mutate(loss = auc[scenario == "none"] - auc, dcitl = citl - citl[scenario == "none"]) %>% ungroup()   # paired on the resample

# (c) Random error in ULL and AC on the paper's resamples (Figure 4): round b gives every resampled person a fresh error in ULL
#     and, independently, in AC
ullac_round <- function(ds, b) {
    d <- eval_sets[[ds]]; i <- idx_mat[[ds]][, b]; yb <- clean[[ds]]$y[i]; n <- nrow(d)
    set.seed(SEED_COMBINED_BASE + 1e4 * DS_INDEX[[ds]] + b)
    z_leg <- rnorm(n); z_arm <- rnorm(n)
    P <- sim_stack(models$p7, d[i, ], z_leg, z_arm, NOISE_SD_CM)
    tibble(dataset = ds, round = b, s = NOISE_SD_CM, loss = auc_fast(clean[[ds]]$p7[i], yb) - apply(P, 2, auc_fast, y = yb))
}
message("Figure 4: ", N_BOOT, " bootstrap rounds with ULL and AC error x 3 datasets ...")
ullac_rounds <- bind_rows(run_parallel(ullac_round, N_BOOT))

# (d) Random error of SD 5 cm in ULL and AC on the same people (Figure 5): replicate r gives every person a fresh error
dca_replicate <- function(ds, r) {
    d <- eval_sets[[ds]]; n <- nrow(d)
    set.seed(SEED_MC_BASE + 1e4 * DS_INDEX[[ds]] + r)
    z_leg <- rnorm(n); z_arm <- rnorm(n)
    list(ds = ds, r = r, nb = net_benefit(sim_stack(models$p7, d, z_leg, z_arm, STRESS_NOISE_SD)[, 1], clean[[ds]]$y))
}
message("Figure 5: ", N_REPS, " replicates of random ULL and AC error x 3 datasets ...")
dca_reps <- run_parallel(dca_replicate, N_REPS)
stopCluster(workers)


#### 8. Figure 3: change in calibration-in-the-large under systematic bias in height (A) and in ULL and AC (B) ####
signed_lab <- function(v) ifelse(v > 0, paste0("+", v), as.character(v))
theme_f <- theme_medwacs(11) + theme(plot.title = element_text(size = 11, face = "bold"))
ht <- height_rounds %>% filter(scenario %in% DET_SCENARIOS) %>% group_by(dataset, scenario, model) %>%
    summarise(mean = mean(dcitl), .groups = "drop") %>% mutate(x = as.numeric(sub("bias_", "", scenario))) %>%
    arrange(match(dataset, names(DATASETS)), match(scenario, DET_SCENARIOS), match(model, c("p7", "p6")))   # drawing order of the paper's figure (neighbouring tiles share their white border)
lim <- ceiling(max(abs(c(grid_dcitl$mean, ht$mean))) * 20) / 20       # symmetric colour limits, so 0 is the neutral midpoint
cell_txt <- function(v, none) { r <- round(v, 3); ifelse(none, "no\nerror", ifelse(r == 0, "0.000", sprintf("%+.3f", r))) }   # no "-0.000"
ink <- function(v) ifelse(abs(v) > 0.6 * lim, "white", "grey10")
heat_fill <- scale_fill_gradient2(low = "#2166AC", mid = "#EFEFEF", high = "#B2182B", midpoint = 0, limits = c(-lim, lim),
                                  name = "Change in calibration-in-the-large\n(error minus no error)")
heat_theme <- theme_f + theme(panel.grid = element_blank(), legend.position = "right")

HT_COLS <- sort(c(0, BIAS_HEIGHT_CM))
HT_ROWS <- c(p7 = "MEDWACS\n(via BMI only)", p6 = "MEDWACS-6\n(via height\nand BMI)")
heat_ht <- ht %>% select(dataset, model, x, v = mean) %>%
    bind_rows(crossing(dataset = names(DATASETS), model = names(HT_ROWS), x = 0, v = 0)) %>%
    mutate(dataset = lab(dataset), fx = factor(signed_lab(x), levels = signed_lab(HT_COLS)), fy = factor(HT_ROWS[model], levels = HT_ROWS),
           txt = cell_txt(v, x == 0), ink = ink(v))
real_ht <- range(which(HT_COLS %in% c(0, 1, 2)))                     # outline: no error and the realistic biases (+1 and +2 cm)
p_ht <- ggplot(heat_ht, aes(fx, fy, fill = v)) +
    geom_tile(colour = "white", linewidth = 1) +
    geom_text(aes(label = txt, colour = ink), size = 3.2, lineheight = 0.85) + scale_colour_identity() +
    annotate("rect", xmin = real_ht[1] - 0.5, xmax = real_ht[2] + 0.5, ymin = 0.5, ymax = 2.5, fill = NA, colour = "grey15", linewidth = 0.9) +
    heat_fill + facet_wrap(~dataset, nrow = 1) + coord_equal() +
    labs(x = "Systematic bias added to height (cm)", y = NULL, title = "A. Height error") + heat_theme

heat_ua <- grid_dcitl %>% select(dataset, ull, ac, v = mean) %>% bind_rows(tibble(dataset = names(DATASETS), ull = 0, ac = 0, v = 0)) %>%
    mutate(dataset = lab(dataset), fx = factor(signed_lab(ac), levels = signed_lab(GRID_CM)), fy = factor(signed_lab(ull), levels = signed_lab(GRID_CM)),
           txt = cell_txt(v, ull == 0 & ac == 0), ink = ink(v))
real_ua <- range(which(abs(GRID_CM) <= 2))                          # outline: realistic, both biases within +/-2 cm
p_ua <- ggplot(heat_ua, aes(fx, fy, fill = v)) +
    geom_tile(colour = "white", linewidth = 1) +
    geom_text(aes(label = txt, colour = ink), size = 3.2, lineheight = 0.85) + scale_colour_identity() +
    annotate("rect", xmin = real_ua[1] - 0.5, xmax = real_ua[2] + 0.5, ymin = real_ua[1] - 0.5, ymax = real_ua[2] + 0.5,
             fill = NA, colour = "grey15", linewidth = 0.9) +
    heat_fill + facet_wrap(~dataset, nrow = 1) + coord_equal() +
    labs(x = "Systematic bias added to AC (cm)", y = "Systematic bias added to ULL (cm)",
         title = "B. Upper leg length and arm circumference error (MEDWACS)") + heat_theme

# Legend title read top to bottom, to the right of the colour bar
figure3 <- p_ht / p_ua + plot_layout(heights = c(2, 5), guides = "collect") &
    theme(legend.title.position = "right", legend.title = element_text(angle = -90, hjust = 0.5),
          legend.key.height = unit(3, "lines"), legend.key.width = unit(0.8, "lines"))
save_figure(figure3, "Figure3_calibration_heatmap", width = 12, height = 6.6)


#### 9. Figure 4: ROCAUC lost under random error in height and in ULL and AC ####
# Height error reaches MEDWACS through BMI only; ULL and AC error does not reach MEDWACS-6, so its loss is 0 by construction
ROW <- c(height = "Height error", ullac = "ULL and AC error")
SERIES <- c(ullac = "MEDWACS: ULL and AC, independent errors", ht_p7 = "MEDWACS: height (reaches the model via BMI only)",
            ht_p6 = "MEDWACS-6: height (via height and BMI)", ullac_p6 = "MEDWACS-6: ULL and AC (not inputs, so no change)")
STYLE <- list(col = c(ullac = "#0072B2", ht_p7 = "#56B4E9", ht_p6 = "#E69F00", ullac_p6 = "#E69F00"),
              lty = c(ullac = "solid", ht_p7 = "solid", ht_p6 = "solid", ullac_p6 = "longdash"),
              shp = c(ullac = 16, ht_p7 = 1, ht_p6 = 16, ullac_p6 = NA))
sv <- function(k) setNames(STYLE[[k]][names(SERIES)], SERIES)
noise <- bind_rows(
    ullac_rounds %>% group_by(dataset, s) %>% summarise(mean = mean(loss), lower = q(loss, 0.025), upper = q(loss, 0.975), .groups = "drop") %>%
        transmute(dataset, route = "ullac", x = s, loss = mean, lo = lower, hi = upper),
    height_rounds %>% filter(scenario %in% HEIGHT_SCENARIOS) %>% group_by(dataset, scenario, model) %>%
        summarise(mean = mean(loss), lower = q(loss, 0.025), upper = q(loss, 0.975), .groups = "drop") %>%
        transmute(dataset, route = paste0("ht_", model), x = as.numeric(sub("noise_", "", scenario)), loss = mean, lo = lower, hi = upper))
noise <- bind_rows(noise, distinct(noise, dataset, route) %>% mutate(x = 0, loss = 0),
                   crossing(dataset = names(DATASETS), x = c(0, max(NOISE_SD_CM))) %>% mutate(route = "ullac_p6", loss = 0)) %>%
    mutate(dataset = lab(dataset), series = factor(SERIES[route], levels = SERIES),
           row = factor(if_else(grepl("^ht_", route), ROW[["height"]], ROW[["ullac"]]), levels = ROW))
bands <- bind_rows(   # background tints: error size; edges lie half way between simulated values
    tibble(row = ROW[["ullac"]], xmin = c(-Inf, 3.5, 5.5), xmax = c(3.5, 5.5, Inf), size = c("realistic", "pessimistic", "stress")),
    tibble(row = ROW[["height"]], xmin = c(-Inf, 3.5, 4.5), xmax = c(3.5, 4.5, max(NOISE_SD_HEIGHT_CM) + 0.5), size = c("realistic", "pessimistic", "stress"))) %>%
    mutate(row = factor(row, levels = ROW), size = factor(size, SIZE_LEVELS)) %>% crossing(dataset = lab(names(DATASETS)))
not_sim <- tibble(dataset = lab(names(DATASETS)), row = factor(ROW[["height"]], levels = ROW),
                  label = "Height simulated\nup to SD 5 cm")
dodge <- position_dodge(width = 0.45)
figure4 <- ggplot(noise, aes(x, loss, colour = series, linetype = series, shape = series, group = series)) +
    geom_rect(data = bands, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = size), inherit.aes = FALSE) +
    geom_hline(yintercept = 0, colour = "grey40") +
    geom_text(data = not_sim, aes(x = 8, y = Inf, label = label), vjust = 1.4, size = 2.8, colour = "grey45",
              fontface = "italic", lineheight = 0.9, inherit.aes = FALSE) +
    geom_line(position = dodge) +
    geom_pointrange(aes(ymin = lo, ymax = hi), position = dodge, size = 0.3, linetype = "solid", na.rm = TRUE) +
    facet_grid(row ~ dataset) + scale_x_continuous(breaks = 0:10) +
    scale_fill_manual(values = SIZE_COLOURS, limits = SIZE_LEVELS, name = "Error size", drop = FALSE) +
    scale_colour_manual(values = sv("col"), name = NULL) + scale_linetype_manual(values = sv("lty"), name = NULL) +
    scale_shape_manual(values = sv("shp"), name = NULL) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE), fill = guide_legend(order = 1)) +
    labs(x = "SD of random error added (cm)", y = "ROCAUC lost\n(no error minus error)") +
    theme_f + theme(legend.box = "vertical", legend.key.width = unit(1.6, "lines"))
save_figure(figure4, "Figure4_discrimination_random_error", width = 12, height = 7.2)


#### 10. Figure 5: decision curves without error and under ULL and AC error ####
# Systematic bias -5 and +5 cm on both ULL and AC (one value on the full sample) and random error SD 5 cm (net benefit of
# every replicate of section 7d, summarized as the mean and the 2.5th to 97.5th percentiles)
bias_pred <- imap(eval_sets, function(d, ds) map(set_names(STRESS_BIAS_CM), function(b) predict_risk(models$p7, perturb(d, b, b))))
SCEN <- c(all = "Treat all", none = "Treat none", p7 = "MEDWACS, no error", p6 = "MEDWACS-6, no error",
          bias_neg = "MEDWACS, systematic bias -5 cm (stress)", bias_pos = "MEDWACS, systematic bias +5 cm (stress)",
          noise = "MEDWACS, random error SD 5 cm (pessimistic)")
curves <- imap_dfr(clean, function(cl, ds) {
    t <- DCA_THRESHOLDS; prev <- mean(cl$y)
    nb7 <- net_benefit(cl$p7, cl$y)
    noise <- do.call(rbind, map(keep(dca_reps, ~ .x$ds == ds), "nb"))   # one row per replicate
    bind_rows(
        tibble(scenario = "all", threshold = t, nb = prev - (1 - prev) * t / (1 - t)),
        tibble(scenario = "none", threshold = t, nb = 0),
        tibble(scenario = "p6", threshold = t, nb = net_benefit(cl$p6, cl$y)),
        tibble(scenario = "p7", threshold = t, nb = nb7),
        tibble(scenario = "bias_neg", threshold = t, nb = net_benefit(bias_pred[[ds]][["-5"]], cl$y)),
        tibble(scenario = "bias_pos", threshold = t, nb = net_benefit(bias_pred[[ds]][["5"]], cl$y)),
        tibble(scenario = "noise", threshold = t, nb = colMeans(noise),
               lower = apply(noise, 2, q, 0.025), upper = apply(noise, 2, q, 0.975))) %>%
        mutate(dataset = ds, nb_vs_p7 = nb - rep(nb7, 7), lower_vs_p7 = lower - rep(nb7, 7), upper_vs_p7 = upper - rep(nb7, 7))
})

cols <- c(all = "grey60", none = "grey20", p6 = "#E69F00", p7 = "#0072B2", bias_neg = "#D55E00", bias_pos = "#CC79A7", noise = "#009E73")
ltys <- c(all = "solid", none = "solid", p6 = "solid", p7 = "solid", bias_neg = "dashed", bias_pos = "dashed", noise = "solid")
plot_df <- curves %>% mutate(dataset = lab(dataset), scenario = factor(scenario, levels = names(SCEN)))
plot_df$nb[plot_df$nb < -0.05] <- NA   # keeps the y axis readable where treat all falls steeply
dca_plot <- function(y, ylab, ribbon_lo, ribbon_hi, ylim, data = plot_df) {
    ggplot(data, aes(threshold, .data[[y]], colour = scenario, linetype = scenario)) +
        geom_ribbon(data = filter(data, scenario == "noise"), aes(ymin = .data[[ribbon_lo]], ymax = .data[[ribbon_hi]]),
                    fill = cols[["noise"]], alpha = 0.25, colour = NA, show.legend = FALSE) +
        geom_line(linewidth = 0.8, na.rm = TRUE) +
        facet_wrap(~dataset, nrow = 1) +
        scale_colour_manual(values = cols, labels = SCEN, name = NULL) +
        scale_linetype_manual(values = ltys, labels = SCEN, name = NULL) +
        coord_cartesian(xlim = c(0, 0.9), ylim = ylim) +
        labs(x = "Screen threshold probability", y = ylab) +
        theme_medwacs() + theme(legend.position = "top")
}
p5a <- dca_plot("nb", "Net benefit", "lower", "upper", c(-0.02, 0.7)) +
    guides(colour = guide_legend(nrow = 2, override.aes = list(linetype = unname(ltys))), linetype = "none")
# (B) differences from MEDWACS without error, because the curves in A lie almost on top of each other
p5b <- dca_plot("nb_vs_p7", "Net benefit minus\nMEDWACS without error", "lower_vs_p7", "upper_vs_p7", c(-0.05, 0.02),
                data = filter(plot_df, !scenario %in% c("all", "none"))) +
    geom_hline(yintercept = 0, colour = cols[["p7"]], linewidth = 0.5) +
    theme(legend.position = "none")
figure5 <- p5a / p5b + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold"))
save_figure(figure5, "Figure5_dca", width = 12, height = 8)
