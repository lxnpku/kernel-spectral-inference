# Simulation design for Section 4.1: 3 models x 3 noise levels x 4 sample sizes.

# Sample sizes and corresponding ambient dimensions.
simulation_n_grid <- c(2000, 1500, 1000, 500)
simulation_ambient_dim <- c(120, 90, 60, 30)
simulation_noise_grid <- c(0, 0.25, 0.5)

# Build one simulation configuration.
make_setting <- function(name, n, x_model, x_params, ambient_dim, noise_sigma,
                         alpha = 0.5, seed, r_max = 5, B = 1000,
                         truth_grid_sizes = NULL) {
  list(
    name = name,
    n = n,
    x_model = x_model,
    x_params = x_params,
    x_signal = n^(2 / 3),
    ambient_dim = ambient_dim,
    noise_sigma = noise_sigma,
    kernel = "gaussian",
    h = NULL,
    alpha = alpha,
    r_max = r_max,
    B = B,
    seed = seed,
    w_sampler = "unif",
    truth_grid_sizes = truth_grid_sizes
  )
}

make_model_settings <- function(name, x_model, x_params, seeds) {
  out <- vector("list", length(seeds))
  idx <- 1L
  for (sigma in simulation_noise_grid) {
    for (j in seq_along(simulation_n_grid)) {
      out[[idx]] <- make_setting(
        name = name,
        n = simulation_n_grid[j],
        x_model = x_model,
        x_params = x_params,
        ambient_dim = simulation_ambient_dim[j],
        noise_sigma = sigma,
        seed = seeds[idx]
      )
      idx <- idx + 1L
    }
  }
  out
}

ellipse_settings <- make_model_settings(
  name = "Ellipse",
  x_model = "Ellipse",
  x_params = list(a = 5, b = 2),
  seeds = c(
    1, 63545, 10341, 66079,
    4999, 16728, 85599, 93298,
    37435, 62675, 51464, 92975
  )
)

torus_settings <- make_model_settings(
  name = "Torus",
  x_model = "Torus",
  x_params = list(R1 = 5, R2 = 3, r1 = 1.2, r2 = 0.7),
  seeds = c(
    61895, 93120, 77862, 85100,
    44198, 19880, 81889, 52668,
    36846, 45757, 95188, 6460
  )
)

swiss_settings <- make_model_settings(
  name = "Swiss Roll",
  x_model = "Swissroll",
  x_params = list(t_min = 1.5 * pi, t_max = 7.5 * pi, height = 7.7, x_scale = 2, z_scale = 1),
  seeds = c(
    79712, 30506, 29098, 14507,
    58321, 79878, 47221, 36659,
    49153, 22185, 44651, 11991
  )
)

settings <- c(ellipse_settings, torus_settings, swiss_settings)
