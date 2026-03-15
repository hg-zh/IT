
library(grid)
library(ggplot2)
library(dplyr)

load("Spectrum.RData")

settings <- c("Log_1", "Pow_5", "Cir")   
keep_n   <- c(200, 400, 600, 800)

alpha_sig <- 0.05
if (exists("sim_config") && !is.null(sim_config$alpha_sig)) alpha_sig <- sim_config$alpha_sig


if (exists("summary_df")) {
  df_plot <- summary_df %>%
    filter(r_type %in% settings) %>%
    transmute(r_type, n, rho, power = rej_spectrum)
} else if (exists("results")) {
  df_plot <- results %>%
    filter(r_type %in% settings) %>%
    group_by(r_type, n, rho) %>%
    summarise(power = mean(p_spectrum <= alpha_sig, na.rm = TRUE), .groups = "drop")
} else {
  stop("Neither 'summary_df' nor 'results' found in Spectrum.RData.")
}


df_plot <- df_plot %>%
  mutate(
    n = as.numeric(as.character(n)),
    r_type = factor(r_type, levels = settings),
    rho = as.character(rho),
    rho = case_when(
      rho %in% c("0", "rho=0") ~ "rho=0",
      rho %in% c("1", "rho=1") ~ "rho=1",
      TRUE ~ rho
    ),
    rho = factor(rho, levels = c("rho=0", "rho=1"))
  ) %>%
  arrange(r_type, rho, n)

p <- ggplot(df_plot, aes(x = n, y = power, color = rho, group = rho)) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  facet_wrap(~ r_type, nrow = 1) +
  scale_color_manual(
    values = c("rho=0" = "blue", "rho=1" = "red"),
    name = expression(rho)
  ) +
  guides(color = guide_legend(keywidth = unit(1.5, "cm"))) +
  geom_hline(yintercept = alpha_sig, linetype = "dashed") +
  scale_x_continuous(breaks = keep_n) + 
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Sample size", y = "Rejection rate") +
  theme_minimal(base_size = 14) +
  theme(legend.key.width = unit(1.5, "cm"))

print(p)

ggsave(
  filename = "spectrum.pdf",
  plot = p,
  width = 900/72, height = 300/72, units = "in"
)
