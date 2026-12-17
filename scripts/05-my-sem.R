#-------------------------- Set up the environment ----
rm(list = ls())  # empty the workspace so no old objects sneak into the analysis
source("/Users/lauracroux/GitHub/APCE2026-spatial-Laura-Croux/scripts/01-setup.R")  # course helper functions
gsheets_auth(email = 'l.s.croux@student.rug.nl')   # log in to Google Sheets
renv::restore()  # install exactly the package versions in renv.lock (reproducible)

library(here)        
library(tidyverse) 
library(lavaan)     
library(semPlot)      
library(psych)       
library(vegan)      
library(piecewiseSEM)

#--------------------------prepare data ----------
pointdata <- readr::read_csv("./_MyData/pointdata.csv", show_col_types = FALSE)
pointdata <- pointdata[complete.cases(pointdata), ]  # drop rows with any NA
nrow(pointdata)

# the 6 variables of the SEM: 1 response + 5 explanatory
sem_vars <- c("woody_tba", "cec", "FireFreq", "rainfall", "elevation", "distance2river")
# left out: 
# - core_protected_areas (nearly constant, categorical)
# - valleys (6% ones),
# - hills 
# - grazers (redundant with elevation)
# - EVI (partly measures the trees themselves)

#--------------------------Look at the distributions (RAW data) ----
# lavaan assumes roughly normal variables, and linear paths. Skewed variables, impossible values and outliers distort the results.
summary(pointdata[sem_vars])   # impossible values? woody_tba has negatives

# skew: 0 = symmetric; kurtosis: 0 = normal-like tails.
# Rule skew < 2 and kurtosis < 7 is acceptable.
psych::describe(pointdata[sem_vars])[, c("n", "mean", "sd", "median", "min", "max", "skew", "kurtosis")]
# woody tba is okay but pushing the limits --> clean that out later 

# how many different values? 
sapply(pointdata[sem_vars], function(x) length(unique(x)))

par(mfrow = c(2, 3))
for (v in sem_vars) hist(pointdata[[v]], main = v, xlab = "")
par(mfrow = c(1, 1))

# pairs panel
psych::pairs.panels(pointdata[sem_vars], stars = TRUE, ellipses = FALSE)

# long format so ggplot can facet by predictor
pointdata_long <- pivot_longer(data = pointdata |> dplyr::select(-core_protected_areas),
                               cols = elevation:grazers,   # all predictor columns
                               names_to = "pred_var", values_to = "pred_val")
ggplot(pointdata_long, aes(x = pred_val, y = woody_tba)) +
  geom_point(alpha = 0.4) +
  geom_smooth() +        # loess smoother: curved = non-linear relation
  ylim(0, 40) +          # drops points above 40
  facet_wrap(~ pred_var, scales = "free")

ggsave("./figures/woody_tba_vs_predictors.png", width = 297, height = 210, units = "mm", dpi = 300)

#--------------------------Clean the data ----
do_clean <- TRUE 
dat <- pointdata |> dplyr::select(dplyr::all_of(sem_vars))
n_start <- nrow(dat)

if (do_clean) {
  dat <- dat |>
    dplyr::filter(woody_tba >= 0) |>              # cover cannot be negative (raster artefact)
    dplyr::mutate(woody_tba = log1p(woody_tba))   # log(1 + x): reduces the right skew, keeps zeros
  z    <- abs(scale(dat))                         # z-score per variable
  keep <- rowSums(z > 3) == 0                     # keep rows with no value > 3 SD from the mean
  dat  <- dat[keep, ]
}
cat("Start:", n_start, "| left:", nrow(dat), "\n")  # report numbers in method section report 

# reexamine after cleaning 
psych::describe(dat)[, c("n", "mean", "sd", "skew", "kurtosis")] # skew is less and kurtosis too
par(mfrow = c(2, 3))
for (v in names(dat)) { qqnorm(dat[[v]], main = v); qqline(dat[[v]]) }  # points on the line = normal
par(mfrow = c(1, 1))
psych::pairs.panels(dat, stars = TRUE, ellipses = FALSE)

#-------------------------- PCA data exploration ----
# collapses the correlated variables into a few axes to see the main gradients (which variables go together) before building the causal model.

pca_data   <- pointdata |> dplyr::select(-woody_tba, -core_protected_areas)
pca_result <- vegan::pca(pca_data, scale = TRUE)    # scale = TRUE: correlation PCA (units do not matter)
summary(pca_result)                                  # % variance per axis
sp <- scores(pca_result, display = "species", scaling = 2)   # arrow tips of the variables
plot(pca_result, scaling = 2, type = "n", xlab = "", ylab = "")   # empty plot
points(pca_result, display = "sites", scaling = 2, pch = 1)       # the 244 points
arrows(0, 0, sp[, 1], sp[, 2], length = 0.1, col = "red")         # variables as arrows
text(sp[, 1], sp[, 2], labels = rownames(sp), col = "red", cex = 0.8, pos = 4)
title(main = "PCA Biplot")
eig <- pca_result$CA$eig
title(xlab = paste0("PC1 (", round(eig[1] / sum(eig) * 100, 1), "%)"))
title(ylab = paste0("PC2 (", round(eig[2] / sum(eig) * 100, 1), "%)"))
# contours of woody cover fitted over the PCA plane (a smooth GAM surface)
os <- vegan::ordisurf(pca_result, pointdata$woody_tba, scaling = 2, add = TRUE, col = "green4")
summary(os)  # edf near 1-2 = almost flat surface = straight contours; deviance explained = how much PC1+PC2 explain

# now starting the models
#--------------------------Lavaan SEM ----
# standardise: mean 0, SD 1, so path coefficients are comparable (effect of +1 SD)
pointdata_std <- dat |>
  dplyr::mutate(dplyr::across(dplyr::everything(), ~ as.numeric(scale(.x)))) |>
  as_tibble()

# multiple regression as reference: no causal structure between predictors
multreg_std <- lm('woody_tba ~ elevation + FireFreq + distance2river + rainfall + cec', data = pointdata_std)
summary(multreg_std)

# models for the lavaan SEM 
# --- 1. the saturated model: every possible path, df = 0 (perfect fit by definition)
model_sat <- '
  woody_tba ~ cec + FireFreq + rainfall + elevation + distance2river
  FireFreq  ~ cec + rainfall + elevation + distance2river
  cec       ~ rainfall + elevation + distance2river
  rainfall  ~ elevation + distance2river
  elevation ~~ distance2river
'
# --- 2. simplify: remove paths that are not significant AND not central to the theory
model_a <- '
  woody_tba ~ cec + FireFreq + elevation
  FireFreq  ~ rainfall + elevation + distance2river
  cec       ~ rainfall + elevation
  rainfall  ~ elevation + distance2river
  elevation ~~ distance2river
'
H_res <- '
  # Direct effects on woody cover
  woody_tba ~ cec + elevation
  # Effects on FireFreq (disturbance)
  FireFreq ~ rainfall + elevation + distance2river
  # Effects on cec (soil resources)
  cec ~ rainfall + elevation
  # Effects on rainfall
  rainfall ~ elevation + distance2river
  # Covariance between exogenous variables
  elevation ~~ distance2river
'

H_fire <- '
  # Direct effects on woody cover
  woody_tba ~ FireFreq + elevation
  # Effects on FireFreq (disturbance)
  FireFreq ~ rainfall + elevation + distance2river
  # Effects on cec (soil resources)
  cec ~ rainfall + elevation
  # Effects on rainfall
  rainfall ~ elevation + distance2river
  # Covariance between exogenous variables
  elevation ~~ distance2river
'
# model_a: tests the hypothesis that woody cover (woody_tba) is driven by both soil resources (cec) and fire frequency (FireFreq).
# H_res: tests the hypothesis that woody cover (woody_tba) is primarily driven by soil resources (cec) and elevation.
# H_fire: tests the hypothesis that woody cover (woody_tba) is primarily driven by fire frequency (FireFreq) and elevation.

# try a model with a latent variable: soilmoisture
model_b <- '
  # measurement model: define latent variables
  soilmoisture =~ distance2river + rainfall
  livestock =~ core_protected_areas + elevation
  # structural model: regressions using latent variable
  woody_tba ~ livestock + soilmoisture + FireFreq
  FireFreq  ~ livestock + soilmoisture
  # covariances 
  livestock ~~ soilmoisture
'

# fit the model and show results
model <- H_fire # select wich model you want to explore
model.fit <- lavaan::sem(model, data = pointdata_std, correlation=TRUE, std.lv = TRUE)
lavaan::summary(model.fit, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)

#  model coordinates (x = column, y = row) 
coords <- rbind(
  rainfall            = c(1, 1),
  distance2river             = c(1, 3),
  FireFreq             = c(2, 1),
  cec                  = c(2, 3),
  woody_tba            = c(3, 2),
  elevation = c(1,2),
  livestock = c(4,1),
  soilmosture = c (4,2)
)

# match layout to the model's internal node order
g <- semPlot::semPlotModel(model.fit)
node_order <- as.character(g@Vars$name)

missing <- setdiff(node_order, rownames(coords))
if (length(missing)) stop("Missing coordinates for: ", paste(missing, collapse = ", "))
coords_ord <- coords[node_order, , drop = FALSE]

# plot
semPlot::semPaths(model.fit,
                  what = "std",
                  layout = coords_ord,
#                  exoCov = FALSE,          # hide automatic covariances between exogenous variables
                  intercepts = FALSE,      # hide intercept triangles
                  edge.label.cex = 1.2,
                  edge.label.position = 0.66,
                  sizeMan = 12,
                  sizeLat = 10,
                  nCharNodes = 0,
                  residuals = FALSE,
                  posCol = "darkgreen",    # positive coefficients
                  negCol = "red",          # negative coefficients
                  fade = FALSE,
                  mar = c(8, 8, 8, 8))

# --- C. three hypotheses about what determines woody cover.
# H_res: tests the hypothesis that woody cover (woody_tba) is primarily driven by soil resources (cec) and elevation.
# H_fire: tests the hypothesis that woody cover (woody_tba) is primarily driven by fire frequency (FireFreq) and elevation.
# model_a: tests the hypothesis that woody cover (woody_tba) is driven by both soil resources (cec) and fire frequency (FireFreq).

fit_res <- lavaan::sem(H_res, data = pointdata_std, correlation=TRUE, std.lv = TRUE)
fit_fire <- lavaan::sem(H_fire, data = pointdata_std, correlation=TRUE, std.lv = TRUE)
fit_both <- lavaan::sem(model_a, data = pointdata_std, correlation=TRUE, std.lv = TRUE)


lavaan::anova(fit_res,  fit_both)  # is fire needed on top of cec?  (nested)
lavaan::anova(fit_fire, fit_both)  # is cec needed on top of fire?   (nested)
# H_res and H_fire are not nested with each other: compare AIC/BIC (difference > 2 = real, > 10 = strong)

# -----------summary results----------------
# H_res is the best model: No significant difference between H_res and H_both (Chisq diff = 0.2214, p > 0.05).
# H_res is simpler (fewer paths) and theoretically justified (soil resources are a known driver of woody cover).
# cec (soil nutrients) has a strong negative effect on woody_tba (β = -0.516, p < 0.001).

# H_both is not better than H_res:
# Adding FireFreq to H_res (to get H_both) does not improve the model (Chisq diff = 0.2214, p > 0.05).
# FireFreq is not significant in H_both (p = 0.425 in your earlier output).

# H_fire is the worst model:
# Higher AIC/BIC (3709.4 vs. 3701.3 for H_res).
# Warning: H_fire fits worse than H_both, so it’s not a good candidate.

# fit_res has no significant difference (p > 0.05) to fit_both, therefore H_res is simpler and preferred.

#--------------------------Check the assumptions of the chosen model ----
# lavaan estimates all equations together, but each equation is a regression, so
# its residuals should be roughly normal, without funnel shapes or extreme points.
eqs <- list(
  woody_tba ~ cec + elevation,
  FireFreq  ~ rainfall + elevation + distance2river,
  cec       ~ rainfall + elevation,
  rainfall  ~ elevation + distance2river
)
check_eq <- function(f, data = pointdata_std) {
  m <- lm(f, data = data)
  par(mfrow = c(1, 3))
  hist(resid(m), main = deparse(f), xlab = "residuals")         # bell-shaped?
  qqnorm(resid(m), main = "Q-Q plot"); qqline(resid(m))         # on the line?
  plot(fitted(m), resid(m), main = "residuals vs fitted"); abline(h = 0, lty = 2)  # no funnel / curve?
  par(mfrow = c(1, 1))
  cat(deparse(f), "| max Cook's D =", round(max(cooks.distance(m)), 2), "\n")  # < 0.5: no influential point
}
for (f in eqs) check_eq(f)

# residuals non normal fire freq 


#-------------------------- Piecewise SEM ----
# do not use the standardized data for firefrequency, as this would negative values for the poisson model
library(piecewiseSEM)
library(glmmTMB)
# So each response gets its own model with its own distribution, because as we saw FireFreq is not normally distributed, therefore assumption is not met,
# It is a count (0-25), so it gets a count model (glm, poisson); woody cover and the rest are normal (lm).

#prepare the data
dat_pw <- dat |> dplyr::mutate(dplyr::across(-FireFreq, ~ as.numeric(scale(.x))))
dat_pw

####################
# piecewise model for model_sat 
modsat_woody <- lm( woody_tba ~ cec + FireFreq + elevation + distance2river, data = dat_pw)
modsat_firefreq <- glm( FireFreq ~ rainfall + elevation + distance2river, family = poisson(link = "log"),  data = dat_pw)
modsat_cec <- lm( cec ~ rainfall + elevation + distance2river, data = dat_pw)
modsat_rain <- lm( rainfall ~ elevation + distance2river, data = dat_pw)

# combine: exogenous variables have no model; the covariance of the two exogenous
# variables is declared with %~~%
modsat_pw <- piecewiseSEM::psem(
  modsat_woody,
  modsat_firefreq,
  modsat_cec,
  modsat_rain,
  elevation %~~% distance2river  # Declare covariance between exogenous variables
)

summary(modsat_pw)

###################
# piecewise model for model_a 
moda_woody <- lm( woody_tba ~ cec + FireFreq + elevation, data = dat_pw)
moda_firefreq <- glm( FireFreq ~ rainfall + elevation + distance2river, family = poisson(link = "log"),  data = dat_pw)
moda_cec <- lm( cec ~ rainfall + elevation, data = dat_pw)
moda_rain <- lm( rainfall ~ elevation + distance2river, data = dat_pw)

# combine: exogenous variables have no model; the covariance of the two exogenous
# variables is declared with %~~%
moda_pw <- piecewiseSEM::psem(
  moda_woody,
  moda_firefreq,
  moda_cec,
  moda_rain,
  elevation %~~% distance2river  # Declare covariance between exogenous variables
)
summary(moda_pw)

###########
# piecewise model for H_res 
mod_H_res_woody <- lm( woody_tba ~ cec + elevation, data = dat_pw)
mod_H_res_firefreq <- glm( FireFreq ~ rainfall + elevation + distance2river, family = poisson(link = "log"),  data = dat_pw)
mod_H_res_cec <- lm( cec ~ rainfall + elevation,data = dat_pw)
mod_H_res_rain <- lm( rainfall ~ elevation + distance2river, data = dat_pw)

# combine: exogenous variables have no model; the covariance of the two exogenous
# variables is declared with %~~%
H_res_pw <- piecewiseSEM::psem(
  mod_H_res_woody,
  mod_H_res_firefreq,
  mod_H_res_cec,
  mod_H_res_rain,
  elevation %~~% distance2river  # Declare covariance between exogenous variables
)
summary(H_res_pw)

###########
# piecewise model for H_fire 
mod_H_fire_woody <- lm( woody_tba ~ FireFreq + elevation, data = dat_pw)
mod_H_fire_firefreq <- glm( FireFreq ~ rainfall + elevation + distance2river, family = poisson(link = "log"),  data = dat_pw)
mod_H_fire_cec <- lm( cec ~ rainfall + elevation, data = dat_pw)
mod_H_fire_rain <- lm( rainfall ~ elevation + distance2river, data = dat_pw)

# combine: exogenous variables have no model; the covariance of the two exogenous
# variables is declared with %~~%
H_fire_pw <- piecewiseSEM::psem(
  mod_H_fire_woody,
  mod_H_fire_firefreq,
  mod_H_fire_cec,
  mod_H_fire_rain,
  elevation %~~% distance2river  # Declare covariance between exogenous variables
)
summary(H_fire_pw)

# Tests of directed separation: each MISSING path is tested; significant = a path is missing
# Std.Estimate = the coefficients for your figure; rsquared() gives R2 per response
piecewiseSEM::rsquared(modsat_pw)
piecewiseSEM::rsquared(moda_pw)
piecewiseSEM::rsquared(H_res_pw)
piecewiseSEM::rsquared(H_fire_pw)


# Fisher's C test (p > 0.05 means the model is not significantly worse than saturated)


# R-squared for each response variable
plot(modsat_pw, show = "std", digits = 2)
plot(moda_pw, show = "std", digits = 2)
plot(H_res_pw, show = "std", digits = 2)
plot(H_fire_pw, show = "std", digits = 2)

