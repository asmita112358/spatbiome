##data is generated from a random labelling null from a LGCP

##If data is generate from an RL null it cannot be approximated by a random shift null.

library(ggplot2)
library(ggpubr)
library(spatstat)
library(spatstat.geom)


win = square(1)
rmax = 0.25
r = seq(0, rmax, length.out = 50)
n_perm = 999

###Generate data

library(spatstat.geom)
library(spatstat.random)

rcluster_bivar_nb <- function(win,
                              kappa,
                              mu = 20,
                              sigma,
                              p = c(0.5, 0.5),
                              buffer = 4 * sigma) {
  
  # Check window
  if (!inherits(win, "owin")) {
    stop("win must be a spatstat 'owin' object.")
  }
  
  if (length(p) != 2 || any(p < 0) || sum(p) <= 0) {
    stop("p must be a length-2 vector of nonnegative probabilities.")
  }
  p <- p / sum(p)
  
  # Expand the window to reduce edge effects
  win_expanded <- dilation(win, r = buffer)
  
  # Generate parent points in expanded window
  parents <- rpoispp(lambda = kappa, win = win_expanded)
  n_parents <- parents$n
  
  # If no parents, return empty marked point pattern
  if (n_parents == 0) {
    return(ppp(numeric(0), numeric(0), window = win,
               marks = factor(character(0), levels = c("1", "2"))))
  }
  
  # Randomly label each parent
  parent_marks <- sample(c("1", "2"),
                         size = n_parents,
                         replace = TRUE,
                         prob = p)
  
  # Number of children per parent from negative binomial
  n_children <- rpois(n_parents, lambda = mu)
  total_children <- sum(n_children)
  
  # If no children, return empty pattern
  if (total_children == 0) {
    return(ppp(numeric(0), numeric(0), window = win,
               marks = factor(character(0), levels = c("1", "2"))))
  }
  
  # Repeat parent coordinates and marks according to number of children
  parent_x_rep <- rep(parents$x, n_children)
  parent_y_rep <- rep(parents$y, n_children)
  marks_rep <- rep(parent_marks, n_children)
  
  # Jitter each child from its parent using independent normal noise
  x_child <- parent_x_rep + rnorm(total_children, mean = 0, sd = sigma)
  y_child <- parent_y_rep + rnorm(total_children, mean = 0, sd = sigma)
  
  # Create offspring point pattern in expanded window
  children <- ppp(x_child, y_child,
                  window = win_expanded,
                  marks = factor(marks_rep, levels = c("1", "2")))
  
  # Clip to original user-supplied window
  children_clipped <- children[win]
  
  return(children_clipped)
}


data <- rcluster_bivar_nb(
  win = square(1),
  kappa = 100,    # parent intensity
  mu = 20,       # mean children per parent
  sigma = 0.05,  # cluster spread
  p = c(0.5, 0.5)
)

###Plot data

df <- data.frame(x = data$x, y = data$y, cell_type = data$marks)
p1 <- ggplot(df, aes(x = x, y = y, color = cell_type)) +
  geom_point(size = 1) +
  theme_minimal() +
  labs(title = "Randomly Labeled clusters") +
  scale_color_manual(
    name = "Taxa",
    values = c("1" = "coral3", "2" = "darkolivegreen")
  )
p1


###random labeling

K <- Kcross(data, i = "1", j = "2",  r = r, correction = "isotropic")
K_obs <- K[[3]]
r = K$r
L_obs <- sqrt(K_obs/pi) - r
df_obs <- data.frame(r = r, d = L_obs)

K_perm <- matrix(NA, nrow = length(r), ncol = n_perm)
for (i in 1:n_perm) {
  permuted_marks <- sample(data$marks)
  permuted_data <- ppp(data$x, data$y, window = win, marks = permuted_marks)
  K_perm[, i] <- Kcross(permuted_data, i = "1", j = "2", r=r, correction = "isotropic")[[3]]
  
}
L_perm <- sqrt(K_perm/pi) -r 

df_perm <- as.data.frame(L_perm)
df_perm$r <- r
df_perm_long <- pivot_longer(
  df_perm,
  cols = -r,
  names_to = "perm",
  values_to = "d"
)
p2 <- ggplot() +
  geom_line(
    data = df_perm_long,
    aes(x = r, y = d, group = perm),
    color = "#888888",
    alpha = 0.25,
    linewidth = 0.5
  ) +
  geom_line(
    data = df_obs,
    aes(x = r, y = d),
    color = "black",
    linewidth = 0.8
  ) +
  theme_minimal()+
  labs(x = "r", y = "L(r) - r")
p2



data2 <- generate_Thomas(win = square(1), kappa = c(50, 50), mu = c(20, 20), scale = c(0.05, 0.05), dependant = FALSE)
df <- data.frame(x = data2$x, y = data2$y, cell_type = data2$marks)
p3 <- ggplot(df, aes(x = x, y = y, color = cell_type)) +
  geom_point(size = 1) +
  theme_minimal() +
  labs(title = "Superimposed clusters") +
  scale_color_manual(
    name = "Taxa",
    values = c("1" = "coral3", "2" = "darkolivegreen")
  )
p3



K = Kcross(data2, i = "1", j = "2",  r = r, correction = "isotropic")
K_obs <- K[[3]]
r = K$r
L_obs <- sqrt(K_obs/pi) - r
df_obs <- data.frame(r = r, d = L_obs)

K_perm <- matrix(NA, nrow = length(r), ncol = n_perm)
for (i in 1:n_perm) {
  permuted_marks <- sample(data2$marks)
  permuted_data <- ppp(data2$x, data2$y, window = win, marks = permuted_marks)
  K_perm[, i] <- Kcross(permuted_data, i = "1", j = "2", r=r, correction = "isotropic")[[3]]
  
}
L_perm <- sqrt(K_perm/pi) -r 

df_perm <- as.data.frame(L_perm)
df_perm$r <- r
df_perm_long <- pivot_longer(
  df_perm,
  cols = -r,
  names_to = "perm",
  values_to = "d"
)
p4 <- ggplot() +
  geom_line(
    data = df_perm_long,
    aes(x = r, y = d, group = perm),
    color = "#888888",
    alpha = 0.25,
    linewidth = 0.5
  ) +
  geom_line(
    data = df_obs,
    aes(x = r, y = d),
    color = "black",
    linewidth = 0.8
  ) +
  theme_minimal()+
  labs(x = "r", y = "L(r) - r")
p4

library(patchwork)


p1 + p2 + p3 + p4 + plot_layout(ncol = 4)+ plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(size = 16, face = "bold"),
    plot.tag.position = c(0.02, 0.99)
  )

ggsave("plots/RL_example_wide.pdf", width = 13, height = 3, units = "in", dpi = 1200)
# ###toroidal shift
# K_perm_tor <- matrix(NA, nrow = length(r), ncol = n_perm)
# for(i in 1:n_perm){
#   data_tor <- rshift(data, which = "2", edge = "torus")
#   K_perm_tor[, i] <- Kcross(data_tor, i = "1", j = "2", r = r, correction = "isotropic")[[3]]
# }
# L_perm_tor <- sqrt(K_perm_tor/pi) - r
# df_perm_tor <- as.data.frame(L_perm_tor)
# df_perm_tor$r <- r
# df_perm_tor_long <- pivot_longer(
#   df_perm_tor,
#   cols = -r,
#   names_to = "perm",
#   values_to = "d"
# )
# p3 <- ggplot() +
#   geom_line(
#     data = df_perm_tor_long,
#     aes(x = r, y = d, group = perm),
#     color = "#888888",
#     alpha = 0.25,
#     linewidth = 0.5
#   ) +
#   geom_line(
#     data = df_obs,
#     aes(x = r, y = d),
#     color = "black",
#     linewidth = 0.8
#   ) +
#   theme_minimal()+
#   labs(x = "r", y = "L(r) - r", title = "Toroidal shift")
# 
# p3
# 
# 
# ###Random shift, uncorrected
# rmax = 0.3*incircle(win)$r
# K <- Kcross(data, i = "1", j = "2",  r,correction = "isotropic")
# K_obs <- K[[3]]
# r = K$r
# L_obs <- sqrt(K_obs/pi) - r
# df_obs <- data.frame(r = r, d = L_obs)
# K_shift <- matrix(NA, nrow = length(r), ncol = n_perm)
# jump_radius <- incircle(data$window)$r
# original_window <- data$window
# for(perm in 1:n_perm){
#   
#   shift_vector <- runifdisc(1, radius = jump_radius)
#   shift_x <- shift_vector$x
#   shift_y <- shift_vector$y
#   
#   points_shift <- subset(data, marks == "2")
#   points_other <- subset(data, marks != "2")
#   points_shifted <- spatstat.geom::shift(points_shift, vec = c(shift_x, shift_y))
#   
#   window_shifted <- spatstat.geom::shift(original_window, vec = c(shift_x, shift_y))
#   window_reduced <- intersect.owin(original_window, window_shifted)
#   
#   if (is.null(window_reduced) || area.owin(window_reduced) == 0) next
#   
#   pp_combined <- superimpose(points_other, points_shifted)
#   pp_reduced <- pp_combined[window_reduced]
#   
#   pp_og <- data[window_reduced]
#   K_shift[, perm] <- Kcross(pp_reduced, i = "1", j = "2", r = r, correction = "isotropic")[[3]]
#   
# }
# L_shift <- sqrt(K_shift/pi) - r
# 
# 
# 
# 
# df_perm_shift <- as.data.frame(L_shift)
# df_perm_shift$r <- r
# df_perm_shift_long <- pivot_longer(
#   df_perm_shift,
#   cols = -r,
#   names_to = "perm",
#   values_to = "d"
# )
# p4 <- ggplot() +
#   geom_line(
#     data = df_perm_shift_long,
#     aes(x = r, y = d, group = perm),
#     color = "#888888",
#     alpha = 0.25,
#     linewidth = 0.5
#   ) +
#   geom_line(
#     data = df_obs,
#     aes(x = r, y = d),
#     color = "black",
#     linewidth = 0.8
#   ) +
#   theme_minimal()+
#   labs(x = "r", y = "L(r) - r", title = "Random shift (uncorrected)")
# 
# p4
# library(patchwork)
# 
# p1 + p2 + p3 + p4 +
#   plot_layout(ncol = 4) +
#   plot_annotation(tag_levels = "A") &
#   theme(
#     plot.tag = element_text(size = 16, face = "bold"),
#     plot.tag.position = c(0.02, 0.99)
#   )
ggsave("plots3/RL_example_reverse.png", width = 14, height = 3, units = "in", dpi = 1200)
