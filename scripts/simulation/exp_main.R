# Run all 36 simulation settings from the project root:
#   KPCA_N_CORES=8 Rscript --vanilla scripts/simulation/exp_main.R
# Or in an interactive R session:
#   source("scripts/simulation/exp_main.R"); main_simulation(n_cores = 4)

library(KPCA)

# Detect whether this script is launched via RStudio Local Jobs.
simulation_job <- local({
  calls <- sys.calls()
  frames <- sys.frames()
  any(vapply(seq_along(calls), function(i) {
    caller <- calls[[i]][[1]]
    if (!is.symbol(caller) || !as.character(caller) %in%
        c("sourceWithProgress", ".rs.sourceWithProgress")) return(FALSE)
    path <- frames[[i]]$script
    is.character(path) && length(path) == 1L && !is.na(path) &&
      basename(path) == "exp_main.R"
  }, logical(1)))
})

# Resolve the script path (from source(), Rscript --file=, or parent directories).
script_file <- local({
  script_name <- "exp_main.R"
  sources <- unlist(lapply(rev(sys.frames()), function(frame) {
    Filter(is.character, list(frame$ofile, frame$script))
  }), use.names = FALSE)
  args <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  # Decode spaces encoded as ~+~ by Unix Rscript.
  candidates <- c(sources, args, gsub("~+~", " ", args, fixed = TRUE))
  candidates <- candidates[!is.na(candidates) &
                             basename(candidates) == script_name &
                             file.exists(candidates)]
  if (length(candidates)) {
    return(normalizePath(candidates[[1]], mustWork = TRUE))
  }

  directory <- normalizePath(getwd(), mustWork = TRUE)
  repeat {
    candidate <- file.path(directory, "scripts", "simulation", script_name)
    if (file.exists(candidate)) return(normalizePath(candidate, mustWork = TRUE))
    parent <- dirname(directory)
    if (identical(parent, directory)) break
    directory <- parent
  }
  stop("Cannot locate exp_main.R. Set the working directory to the KPCA ",
       "project or scripts/simulation, or use source()/Rscript with its full path.")
})
code_dir <- normalizePath(file.path(dirname(script_file), "..", ".."),
                          mustWork = TRUE)
source(file.path(code_dir, "scripts", "simulation", "define_settings.R"), local = TRUE)
base_out <- file.path(code_dir, "output", "simulation")

# Resolve worker count from n_cores, KPCA_N_CORES, or SLURM_CPUS_PER_TASK (default 1).
simulation_workers <- function(n_cores = NULL) {
  positive_integer <- function(x, name) {
    value <- suppressWarnings(as.numeric(x))
    if (length(value) != 1L || !is.finite(value) || value < 1 ||
        value > .Machine$integer.max || value != floor(value)) {
      stop(name, " must be a positive integer.", call. = FALSE)
    }
    as.integer(value)
  }
  slurm <- Sys.getenv("SLURM_CPUS_PER_TASK")
  limit <- if (nzchar(slurm)) positive_integer(slurm, "SLURM_CPUS_PER_TASK") else Inf
  if (is.null(n_cores)) {
    n_cores <- Sys.getenv("KPCA_N_CORES", unset = if (nzchar(slurm)) slurm else "1")
  }
  min(positive_integer(n_cores, "n_cores / KPCA_N_CORES"), limit)
}

# Spectral functionals evaluated in Section 4.1 and Supplementary Material S4.
simulation_functionals <- list(
  sum123    = function(x) x[1] + x[2] + x[3],
  ratio12   = function(x) x[1] / x[2],
  ratio23   = function(x) x[2] / x[3],
  gap_ratio = function(x) (x[1] - x[2]) / (x[2] - x[3])
)

make_path_component <- function(x) {
  gsub("_+$", "", gsub("[^A-Za-z0-9.]+", "_", as.character(x)))
}

write_table <- function(x, file) {
  if (is.null(x)) return(invisible(NULL))
  df <- if (is.null(dim(x))) {
    data.frame(name = names(x), value = as.numeric(x))
  } else {
    out <- as.data.frame(x, check.names = FALSE)
    if (!is.null(rownames(x))) cbind(name = rownames(x), out) else out
  }
  write.csv(df, file, row.names = FALSE)
}

make_output_dir <- function(setting) {
  file.path(
    base_out,
    make_path_component(setting$x_model),
    paste0("sigma_", setting$noise_sigma),
    paste0("n_", setting$n)
  )
}

make_file_prefix <- function(setting, i) {
  sprintf("setting%d_%s_n%s_sigma%s",
          i, make_path_component(setting$x_model), setting$n, setting$noise_sigma)
}

run_and_save_one_setting <- function(i, R = 1000, level_list = c(0.90, 0.95), n_cores = NULL) {
  setting <- settings[[i]]
  workers <- min(simulation_workers(n_cores), R)
  message("Setting ", i, ": ", R, " replications, ", workers, " worker(s).")
  f_list <- simulation_functionals
  results <- run_mc_parallel(
    setting = setting,
    R = R,
    level_list = level_list,
    f_list = f_list,
    n_cores = workers
  )
  failed <- Filter(function(rep) isTRUE(rep$error), results)
  if (length(failed)) {
    first <- failed[[1L]]
    stop(length(failed), " of ", R, " replications failed. First failure (seed ",
         first$seed, "): ", first$message, call. = FALSE)
  }
  output <- summarize_mc_results(results)

  out_dir <- make_output_dir(setting)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  prefix <- make_file_prefix(setting, i)

  output_tables <- list(
    eig_estimates = output$eig_estimate_matrix,
    fun_estimates = output$fun_estimate_matrix,
    eig_u_values  = output$eig_u_value_matrix,
    eig_coverage  = output$eig_coverage_rate,
    eig_truth     = output$eig_truth_matrix,
    fun_u_values  = output$fun_u_value_matrix,
    fun_coverage  = output$fun_coverage_rate,
    fun_truth     = output$fun_truth_matrix
  )
  for (suffix in names(output_tables)) {
    write_table(output_tables[[suffix]], file.path(out_dir, paste0(prefix, "_", suffix, ".csv")))
  }
  invisible(output)
}

main_simulation <- function(setting_ids = seq_along(settings), R = 1000,
                            level_list = c(0.90, 0.95), n_cores = NULL) {
  n_cores <- simulation_workers(n_cores)
  failed <- integer()
  for (i in setting_ids) {
    message("Running setting ", i, " ...")
    ok <- tryCatch(
      {
        run_and_save_one_setting(
          i = i, R = R, level_list = level_list, n_cores = n_cores
        )
        TRUE
      },
      error = function(e) {
        message("Setting ", i, " failed: ", conditionMessage(e))
        FALSE
      }
    )
    if (ok) {
      message("Finished setting ", i, ".")
    } else {
      failed <- c(failed, i)
    }
  }
  if (length(failed)) {
    stop("Failed settings: ", paste(failed, collapse = ", "), call. = FALSE)
  }
}

# Run automatically under Rscript or RStudio Jobs; source() only loads the functions.
if (sys.nframe() == 0L || simulation_job) main_simulation()
