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
sem_vars <- c("woody_tba", "cec", "FireFreq", "rainfall", "elevation")
# left out: 
# - core_protected_areas (nearly constant, categorical)
# - valleys (6% ones),
# - hills 
# - grazers (redundant with elevation) and no reliable data 
# - EVI (partly measures the trees themselves)
# - distance to river

#-------------------------- distribution (raw data) ----
summary(pointdata[sem_vars])   # --> woody_tba has negatives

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
pointdata_long <- pivot_longer(data = pointdata |> dplyr::select(-core_protected_areas, -valleys, -hills, -distance2river),
                               cols = elevation:FireFreq,   # all predictor columns
                               names_to = "pred_var", values_to = "pred_val")
ggplot(pointdata_long, aes(x = pred_val, y = woody_tba)) +
  geom_point(alpha = 0.4) +
  geom_smooth() +        # loess smoother: curved = non-linear relation
  ylim(0, 15) +          # drops points above 40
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
psych::pairs.panels(pointdata, stars = TRUE, ellipses = FALSE, cex.labels = 1.8,   # Makes the variable names (diagonal labels) bigger
  cex.cor = 3,    
  cex.axis = 2    # Optional: makes the outer axis tick numbers bigger
)

#-------------------------- PCA data exploration ----
# collapses the correlated variables into a few axes to see the main gradients (which variables go together) before building the causal model.

pca_data   <- pointdata |> dplyr::select(-woody_tba, -core_protected_areas)
pca_result <- vegan::pca(pca_data, scale = TRUE)    
summary(pca_result)                               
sp <- scores(pca_result, display = "species", scaling = 2)  
plot(pca_result, scaling = 2, type = "n", xlab = "", ylab = "")  
points(pca_result, display = "sites", scaling = 2, pch = 1)      
arrows(0, 0, sp[, 1], sp[, 2], length = 0.1, col = "red")       
text(sp[, 1], sp[, 2], labels = rownames(sp), col = "red", cex = 1.3, pos = 4)
title(main = "PCA Biplot")
eig <- pca_result$CA$eig
title(xlab = paste0("PC1 (", round(eig[1] / sum(eig) * 100, 1), "%)"), cex = 4)
title(ylab = paste0("PC2 (", round(eig[2] / sum(eig) * 100, 1), "%)"), cex = 4)
# contours of woody cover fitted over the PCA plane (a smooth GAM surface)
os <- vegan::ordisurf(pca_result, pointdata$woody_tba, scaling = 2, add = TRUE, col = "green4")
summary(os)  # edf near 1-2 = almost flat surface = straight contours; deviance explained = how much PC1+PC2 explain

#--------------------------Lavaan SEM ----
# standardise: mean 0, SD 1, so path coefficients are comparable (effect of +1 SD)
pointdata_std <- dat |>
  dplyr::mutate(dplyr::across(dplyr::everything(), ~ as.numeric(scale(.x)))) |>
  as_tibble()

# multiple regression as reference: no causal structure between predictors
multreg_std <- lm('woody_tba ~ elevation + FireFreq + rainfall + cec', data = pointdata_std)
summary(multreg_std)

# models for the lavaan SEM 
# --- 1. the saturated model: every possible path, df = 0 (perfect fit by definition)
model_sat <-  '
  woody_tba ~ cec + FireFreq + rainfall + elevation 
  FireFreq  ~ cec + rainfall + elevation 
  cec       ~ rainfall + elevation 
  rainfall  ~ elevation
'
# --- 2. simplify: remove paths that are not significant AND not central to the theory
model_a <- '
  woody_tba ~ cec + FireFreq + rainfall
  FireFreq  ~ rainfall + elevation 
  cec       ~ rainfall + elevation 
  rainfall  ~ elevation 
'


# fit the model and show results
model <- model_a # select wich model you want to explore
model.fit <- lavaan::sem(model, data = pointdata_std, correlation=TRUE, std.lv = TRUE)
lavaan::summary(model.fit, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)

#  model coordinates (x = column, y = row) 
coords <- rbind(
  rainfall          = c(3, 2),
  FireFreq             = c(4, 1),
  cec                  = c(4, 3),
  woody_tba            = c(6, 2),
  elevation      = c(0,2)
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
                  mar = c(8, 8, 8, 8),
                  exoCov = FALSE
)


model.sat <- lavaan::sem(model_sat, data = pointdata_std, correlation=TRUE, std.lv = TRUE)
lavaan::summary(model.sat, standardized = TRUE, fit.measures = TRUE, rsquare = TRUE)

#--------------------------Check the assumptions of the chosen model ----
# lavaan estimates all equations together, but each equation is a regression, so
# its residuals should be roughly normal, without funnel shapes or extreme points.
eqs <- list(
  woody_tba ~ cec + elevation,
  FireFreq  ~ rainfall + elevation ,
  cec       ~ rainfall + elevation,
  rainfall  ~ elevation 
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

###################
# piecewise model for model_a 
moda_woody <- lm( woody_tba ~ cec + FireFreq, data = dat_pw)
moda_firefreq <- glm( FireFreq ~ rainfall + elevation, family = poisson(link = "log"),  data = dat_pw)
moda_cec <- lm( cec ~ rainfall + elevation, data = dat_pw)
moda_rain <- lm( rainfall ~ elevation, data = dat_pw)

# combine: exogenous variables have no model; the covariance of the two exogenous
# variables is declared with %~~%
moda_pw <- piecewiseSEM::psem(
  moda_woody,
  moda_firefreq,
  moda_cec,
  moda_rain  
)
summary(moda_pw)


# Tests of directed separation: each MISSING path is tested; significant = a path is missing
# Std.Estimate = the coefficients for your figure; rsquared() gives R2 per response
piecewiseSEM::rsquared(moda_pw)

# Fisher's C test (p > 0.05 means the model is not significantly worse than saturated)


# R-squared for each response variable
plot(moda_pw, show = "std", digits = 2)

