##All simulations in manuscript
rm(list = ls())
library(ggplot2)
library(mcprogress)


source("~/Library/CloudStorage/OneDrive-JohnsHopkins/Spatial_assoc_test/ARShift/generate_data.R", echo = FALSE)
source("~/Library/CloudStorage/OneDrive-JohnsHopkins/Spatial_assoc_test/ARShift/main_fun.R", echo = FALSE)
#source("~/Library/CloudStorage/OneDrive-JohnsHopkins/Spatial_assoc_test/ARShift/main_fun_fast.R", echo = FALSE)


#Load Irregular window from MiSA package if needed
#remotes::install_github("liuruoqian/MiSA", build_vignettes = TRUE)
library(MiSA)
W <- example_window
W_new <- example_window

#Optional downscaling. Results in manuscript use downscaled version.
W_new$bdry[[1]]$x <- scale(W$bdry[[1]]$x, center = 0, scale = 6000)
W_new$bdry[[1]]$y <- scale(W$bdry[[1]]$y, center = 0, scale = 6000)
W_new$xrange <- range(W_new$bdry[[1]]$x)
W_new$yrange <- range(W_new$bdry[[1]]$y)

###################################
##Simulations in the manuscript
###################################
run_one_sim <- function(i) {

  tryCatch({

    withCallingHandlers({



      #S1
      #data <- generate_Thomas(win, kappa = c(12,10), mu = c(30, 20), scale = c(0.02, 0.01), dependant = FALSE)
      #S2
      #data <- generate_Thomas(win, kappa = c(12,10), mu = c(30, 20), scale = c(0.05, 0.04), dependant = FALSE)
      #S3
      #data <- generate_Thomas(win, kappa = c(12,10), mu = c(30, 20), scale = c(0.15, 0.1), dependant = FALSE)

      #S4
      #data <- generate_LGCP(win, corrfun = "gauss", mu = 4.5, scale = 0.1, dependant = FALSE)
      #S5
      #data <- generate_LGCP(win, corrfun = "gauss", mu = 4.5, scale = 0.3, dependant = FALSE)
      #S6
      #data <- generate_LGCP(win, corrfun = "gauss", mu = 4.5, scale = 0.5, dependant = FALSE)


      #S7
      #data <- generate_rCauchy(win = win, kappa = c(20, 15), mu = c(30, 20), scale = c(0.02, 0.01), dependant = FALSE)
      #S8
      #data <- generate_rCauchy(win = win, kappa = c(20, 15), mu = c(30, 20), scale = c(0.05, 0.04), dependant = FALSE)
      #S9
      #data <- generate_rCauchy(win = win, kappa = c(20, 15), mu = c(30, 20), scale = c(0.15, 0.1), dependant = FALSE)

      #S10
      # data <- generate_inhom_thomas(
      #   win,
      #   scale = c(0.05, 0.04),
      #   dependant = TRUE
      # )
      #S11
      #data <- generate_inhom_LGCP(win, mu = 6, corrfun = "matern", dependant = TRUE)
      #S12
      # data <- generate_inhom_cauchy(
      #   win,
      #     scale = c(0.05, 0.04),
      #     dependant = TRUE
      # )

      #P1
      #data <- generate_Thomas(win, kappa = c(12,10), mu = c(30, 20), scale = c(0.02, 0.01), dependant = TRUE)
      #P2
      #data <- generate_Thomas(win, kappa = c(12,10), mu = c(30, 20), scale = c(0.05, 0.04), dependant = TRUE)
      #P3
      #data <- generate_Thomas(win, kappa = c(12,10), mu = c(30, 20), scale = c(0.15, 0.1), dependant = TRUE)

      #P4
      #data <- generate_LGCP(win, corrfun = "gauss", mu = 4.5, scale = 0.1, dependant = TRUE)
      #P5
      #data <- generate_LGCP(win, corrfun = "gauss", mu = 4.5, scale = 0.3, dependant = TRUE)
      #P6
      #data <- generate_LGCP(win, corrfun = "gauss", mu = 4.5, scale = 0.5, dependant = TRUE)

      #P7
      #data <- generate_rCauchy(win = win, kappa = c(20, 15), mu = c(30, 20), scale = c(0.02, 0.01), dependant = TRUE)
      #P8
      #data <- generate_rCauchy(win = win, kappa = c(20, 15), mu = c(30, 20), scale = c(0.05, 0.04), dependant = TRUE)
      #P9
      #data <- generate_rCauchy(win = win, kappa = c(20, 15), mu = c(30, 20), scale = c(0.15, 0.1), dependant = TRUE)


      pvals <- test_spatial_association(
        data,
        base_taxa = 1,
        shift_taxa = 2,
        r = r,
        n_perm = n_perm,
        bw = "silverman",
        type = "hom", #type = "inhom"
        include_RL = TRUE
      )

      data.frame(
        iter = i,
        Kcross_tor_rej    = pvals$pval_Kcross_tor,
        Kcross_vc_rej     = pvals$pval_Kcross_vc,
        Kcross_area_rej   = pvals$pval_Kcross_area,
        Kcross_uncorr_rej = pvals$pval_Kcross_uncorr,
        Kcross_RL         = pvals$pval_RL,
        error             = NA_character_,
        stringsAsFactors  = FALSE
      )

    }, warning = function(w) {
      message(sprintf("Warning in iteration %s: %s", i, conditionMessage(w)))
      invokeRestart("muffleWarning")
    })

  }, error = function(e) {

    message(sprintf("Error in iteration %s: %s", i, conditionMessage(e)))

    data.frame(
      iter = i,
      Kcross_tor_rej    = NA_real_,
      Kcross_vc_rej     = NA_real_,
      Kcross_area_rej   = NA_real_,
      Kcross_uncorr_rej = NA_real_,
      Kcross_RL         = NA_real_,
      error             = conditionMessage(e),
      stringsAsFactors  = FALSE
    )
  })
}



n.cores <- max(1, parallel::detectCores() - 1)

res_list <- mcprogress::pmclapply(
  X = seq_len(n.sim),
  FUN = run_one_sim,
  mc.cores = n.cores,
  mc.set.seed = TRUE
)

res <- do.call(rbind, res_list)
Kcross_tor_rej    <- res$Kcross_tor_rej
Kcross_vc_rej     <- res$Kcross_vc_rej
Kcross_area_rej   <- res$Kcross_area_rej
Kcross_uncorr_rej <- res$Kcross_uncorr_rej
Kcross_RL         <- res$Kcross_RL
mean(Kcross_tor_rej <= 0.05, na.rm = TRUE)
mean(Kcross_vc_rej <= 0.05, na.rm = TRUE)
mean(Kcross_area_rej <= 0.05, na.rm = TRUE)
mean(Kcross_uncorr_rej<= 0.05, na.rm = TRUE)
mean(Kcross_RL <= 0.05, na.rm = TRUE)



###sequential simulation runs
library(mcprogress)  # provides pmclapply

# ---------------- Settings ----------------
n.sim   <- 1000      # number of simulations per scenario
n_perm  <- 499       # number of random shifts per simulation
#win = square(1)
win = W_new
rmax = 0.3*incircle(win)$r
r = seq(0, rmax, length.out = 50) # r, win : assumed to be already defined in your session
n.cores <- max(1, parallel::detectCores() - 1)

# ---------------- Scenario definitions ----------------
# Each scenario: model, dependence flag, and the scale parameter used
scen_defs <- list(
  S1 = list(model = "Thomas", dep = FALSE, scale = c(0.02, 0.01)),
  S2 = list(model = "Thomas", dep = FALSE, scale = c(0.05, 0.04)),
  S3 = list(model = "Thomas", dep = FALSE, scale = c(0.15, 0.10)),
  S4 = list(model = "LGCP",   dep = FALSE, scale = 0.1),
  S5 = list(model = "LGCP",   dep = FALSE, scale = 0.3),
  S6 = list(model = "LGCP",   dep = FALSE, scale = 0.5),
  S7 = list(model = "Cauchy", dep = FALSE, scale = c(0.02, 0.01)),
  S8 = list(model = "Cauchy", dep = FALSE, scale = c(0.05, 0.04)),
  S9 = list(model = "Cauchy", dep = FALSE, scale = c(0.15, 0.10)),
  P1 = list(model = "Thomas", dep = TRUE,  scale = c(0.02, 0.01)),
  P2 = list(model = "Thomas", dep = TRUE,  scale = c(0.05, 0.04)),
  P3 = list(model = "Thomas", dep = TRUE,  scale = c(0.15, 0.10)),
  P4 = list(model = "LGCP",   dep = TRUE,  scale = 0.1),
  P5 = list(model = "LGCP",   dep = TRUE,  scale = 0.3),
  P6 = list(model = "LGCP",   dep = TRUE,  scale = 0.5),
  P7 = list(model = "Cauchy", dep = TRUE,  scale = c(0.02, 0.01)),
  P8 = list(model = "Cauchy", dep = TRUE,  scale = c(0.05, 0.04)),
  P9 = list(model = "Cauchy", dep = TRUE,  scale = c(0.15, 0.10))
)

# Build a data-generating function for a scenario
make_gen <- function(model, dep, scale) {
  switch(model,
         Thomas = function() generate_Thomas(win, kappa = c(20, 15), mu = c(40, 30),
                                             scale = scale, dependant = dep),
         LGCP   = function() generate_LGCP(win, corrfun = "gauss", mu = 6,
                                           scale = scale, dependant = dep),
         Cauchy = function() generate_rCauchy(win = win, kappa = c(25, 20), mu = c(40, 30),
                                              scale = scale, dependant = dep),
         stop("Unknown model: ", model)
  )
}

# ---------------- One simulation ----------------
run_one_sim <- function(i, gen_fun) {
  tryCatch({
    withCallingHandlers({
      data <- gen_fun()

      pv <- test_spatial_association(
        data,
        base_taxa   = 1,
        shift_taxa  = 2,
        r           = r,
        n_perm      = n_perm,
        bw          = "silverman",
        type        = "hom",
        include_RL  = FALSE
      )

      data.frame(
        iter       = i,
        NCShift    = pv$pval_Kcross_uncorr,
        VCShift    = pv$pval_Kcross_vc,
        ARShift    = pv$pval_Kcross_area,
        TorShift   = pv$pval_Kcross_tor,
        error      = NA_character_,
        stringsAsFactors = FALSE
      )
    }, warning = function(w) {
      message(sprintf("Warning in iteration %s: %s", i, conditionMessage(w)))
      invokeRestart("muffleWarning")
    })
  }, error = function(e) {
    message(sprintf("Error in iteration %s: %s", i, conditionMessage(e)))
    data.frame(
      iter     = i,
      NCShift  = NA_real_,
      VCShift  = NA_real_,
      ARShift  = NA_real_,
      TorShift = NA_real_,
      error    = conditionMessage(e),
      stringsAsFactors = FALSE
    )
  })
}

# ---------------- One scenario ----------------
run_scenario <- function(name, def) {
  message("\n=== Running scenario ", name, " ===")
  gen_fun <- make_gen(def$model, def$dep, def$scale)

  sim_list <- mcprogress::pmclapply(
    X          = seq_len(n.sim),
    FUN        = run_one_sim,
    gen_fun    = gen_fun,
    mc.cores   = n.cores,
    mc.set.seed = TRUE
  )
  sim_df <- do.call(rbind, sim_list)

  summary_row <- data.frame(
    scenario = name,
    NCShift  = mean(sim_df$NCShift  <= 0.05, na.rm = TRUE),
    VCShift  = mean(sim_df$VCShift  <= 0.05, na.rm = TRUE),
    ARShift  = mean(sim_df$ARShift  <= 0.05, na.rm = TRUE),
    TorShift = mean(sim_df$TorShift <= 0.05, na.rm = TRUE),
    stringsAsFactors = FALSE
  )

  list(summary = summary_row, raw = sim_df)
}

# ---------------- Run S1-S9 then P1-P9 sequentially ----------------
scenario_order <- c(paste0("S", 1:9), paste0("P", 1:9))

results <- lapply(scenario_order, function(nm) run_scenario(nm, scen_defs[[nm]]))
names(results) <- scenario_order

# Summary table (5 columns)
results_table <- do.call(rbind, lapply(results, `[[`, "summary"))
rownames(results_table) <- NULL
print(results_table)

# Raw per-iteration results, if needed later
raw_results <- lapply(results, `[[`, "raw")

# Optional: save to disk
write.csv(results_table, "hom_sims_irregularwin_dense.csv", row.names = FALSE)
