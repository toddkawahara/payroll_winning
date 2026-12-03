library(tidyverse)
library(lme4)
library(patchwork)  
library(ggplot2)

# ---- Data cleaning ----
df_executives <- read_csv('mlb_team_executives.csv')
df_executives <- df_executives %>%
  mutate(team = str_replace(team_name, "^\\d{4}\\s+(.*?)\\s+Statistics$", "\\1")) %>%
  select(-file, -team_name, -all_labels)

df_payrolls <- read_csv('mlb_payrolls.csv') %>%
  filter(rank != 'Averages') %>%
  mutate(year_rank = rank,
         team = case_when(
           team == 'KC' ~ 'KCR',
           team == 'SD' ~ 'SDP',
           team == 'SF' ~ 'SFG',
           team == 'TB' ~ 'TBR',
           team == 'WSH' ~ 'WSN',
           team == 'ATH' & year == '2025' ~ 'OAK',
           .default = team
         )
         )%>%
  select(-record, -avg_age, -injured, -retained, -buried, -rank)

df_season <- left_join(df_payrolls, df_executives, by = join_by(year == year, team == br_team_id)) %>%
  mutate(win_pct = wins/(wins + losses),
         payroll_adj = parse_number(payroll_adj),
         active = parse_number(active), 
         team_abbrev = team) %>%
  select(-team) %>%
  rename(team = team.y) %>%
  mutate(payroll_adj_z_year = (payroll_adj - mean(payroll_adj, na.rm = TRUE)) / sd(payroll_adj, na.rm = TRUE), .by = year) %>%
  mutate(payroll_adj_z = (payroll_adj - mean(payroll_adj, na.rm = TRUE)) / sd(payroll_adj, na.rm = TRUE)) %>%
  mutate(payroll_adj_sd_year = sd(payroll_adj, na.rm = TRUE), .by = year) %>%
  mutate(team = case_when(
           team == 'Oakland Athletics' ~ 'Athletics',
           team == 'Cleveland Indians' ~ 'Cleveland Guardians',
           team == 'Los Angeles Angels' ~ 'Los Angeles Angels of Anaheim',
           team == 'Florida Marlins' ~ 'Miami Marlins',
           .default = team
         )
  )


# ---- Models ----
model_no_exec_z_year <- lm(win_pct ~ payroll_adj_z_year, data = df_season)
summary(model_no_exec_z_year)

model_exec_z_year <- lmer(win_pct ~ payroll_adj_z_year + (1 | executive), data = df_season)
summary(model_exec_z_year)

model_team_z_year <- lmer(win_pct ~ payroll_adj_z_year + (1 | team), data = df_season)
summary(model_team_z_year)

AIC(model_no_exec_z_year, model_exec_z_year)
AIC(model_team_z_year, model_exec_z_year)

# Check model LINE assumptions
line_plots <- function(model, data, title) {
  d <- data
  d$res <- resid(model)
  d$fit <- fitted(model)
  d$std <- d$res / sd(d$res)
  d$executive <- reorder(d$executive, d$res, FUN = median)
  
  p_L <- ggplot(d, aes(payroll_adj_z_year, res)) +
    geom_point(alpha = 0.3) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE) +
    labs(title = "Linearity: residuals vs predictor", x = "payroll_adj_z_year", y = "Residual")
  
  d$res <- resid(model)
  med1 <- tapply(d$res, d$executive, median)
  typical_shift <- sd(med1) / sd(d$res)         # typical shift
  
  n_by_exec <- table(d$executive)
  keep <- names(n_by_exec[n_by_exec >= 5])
  
  p_I <- ggplot(subset(d, executive %in% keep),
         aes(res, reorder(executive, res, median))) +
    geom_boxplot(outliers = FALSE) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    labs(title = "Independence of Errors: box plot", x = "Residual", y = "Executive (5+ Seasons)") +
    theme_classic()
  
  p_N <- ggplot(d, aes(sample = std)) +
    stat_qq(alpha = 0.4) + stat_qq_line() +
    labs(title = "Normality of Errors: residual QQ", x = "Theoretical", y = "Standardized residual")
  
  p_E <- ggplot(d, aes(fit, sqrt(abs(std)))) +
    geom_point(alpha = 0.3) +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE) +
    labs(title = "Homoscedasticity: scale-location", x = "Fitted", y = "sqrt(|std. residual|)")
  
  ((p_L | p_I) / (p_N | p_E)) +
    plot_annotation(title = title) &
    theme_classic()
}

line_plots(model_no_exec_z_year, df_season, "Linear Model (Without executive random intercept) Assumption Plots")
line_plots(model_exec_z_year, df_season, "Linear Mixed-Effects Model (With executive random intercept) Assumption Plots")

# ----See if random intercept is significant ----
# Observed LRT
obs <- as.numeric(2 * (logLik(model_exec_z_year) - logLik(model_no_exec_z_year)))

# Simulate under the null (no random intercept) and refit both models
set.seed(1)
nsim <- 1000
sim_lrt <- replicate(nsim, {
  d <- df_season
  d$win_pct <- simulate(model_no_exec_z_year)[[1]]
  s1 <- suppressMessages(suppressWarnings(
    lmer(win_pct ~ payroll_adj_z_year + (1 | executive), data = d, REML = FALSE)
  ))
  s0 <- lm(win_pct ~ payroll_adj_z_year, data = d)
  max(0, as.numeric(2 * (logLik(s1) - logLik(s0))))
})

# Bootstrap p-value
p_boot <- (1 + sum(sim_lrt >= obs)) / (nsim + 1)

# highest random intercepts
exec_rankings_adj <- ranef(model_exec_z_year)$executive %>% tibble::rownames_to_column("executive") %>%
  arrange(desc(`(Intercept)`))
top5 <- exec_rankings_adj |> slice_head(n = 5) |> pull(executive)

# ---- Plot of coefficient and random intercepts ----
# Payroll coefficient: lm vs lmer (Wald 95% CIs)
ci_lm <- confint(model_no_exec_z_year)["payroll_adj_z_year", ]
b_lmer  <- fixef(model_exec_z_year)[["payroll_adj_z_year"]]
se_lmer <- sqrt(vcov(model_exec_z_year)["payroll_adj_z_year", "payroll_adj_z_year"])

coef_df <- data.frame(
  label = c("Payroll slope: lm (no executive)", "Payroll slope: lmer (with executive)"),
  est   = c(coef(model_no_exec_z_year)[["payroll_adj_z_year"]], b_lmer),
  lwr   = c(ci_lm[[1]], b_lmer - 1.96 * se_lmer),
  upr   = c(ci_lm[[2]], b_lmer + 1.96 * se_lmer),
  type  = "Payroll coefficient (win % per 1 SD payroll)"
)

# Top 5 random intercepts with conditional 95% CIs
re_df <- as.data.frame(ranef(model_exec_z_year, condVar = TRUE)) |>
  filter(grp %in% top5) |>
  transmute(
    label = as.character(grp),
    est   = condval,
    lwr   = condval - 1.96 * condsd,
    upr   = condval + 1.96 * condsd,
    type  = "Top 5 random intercepts (deviation from mean win %)"
  )

plot_df <- bind_rows(coef_df, re_df) |>
  mutate(
    type  = factor(type, levels = c(unique(coef_df$type), unique(re_df$type))),
    label = factor(label, levels = rev(c(coef_df$label, top5)))  # top5 order = rank order
  )

ggplot(plot_df, aes(x = est, y = label, xmin = lwr, xmax = upr)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_pointrange(size = 0.5) +
  facet_grid(type ~ ., scales = "free", space = "free_y") +
  labs(
    title = "Payroll Coefficient and Top 5 Executive Random Intercepts",
    subtitle = "Point = estimate | Line = 95% CI",
    x = "Winning Percentage",
    y = NULL
  ) +
  theme_classic() +
  theme(
    strip.text.y = element_blank(),
    strip.background = element_blank()
  )

