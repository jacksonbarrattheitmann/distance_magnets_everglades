# eBird data relative abundance modelling

library(lubridate)
library(sf)
library(raster)
library(dggridR)
library(pdp)
library(mgcv)
library(fitdistrplus)
library(viridis)
library(fields)
library(tidyverse)
library(dplyr)
library(spAbundance)
library(DHARMa)
library(tinyVAST)
library(fmesher)
library(marginaleffects)

#load data

### we need to do a preliminary filter for just 2021 as the last year
### because we don't have data yet later than 2021
### FIX AFTER WE GET MORE DATA 
###
###

chk_df <- readRDS("Data/for_analysis/wost_full.RDS") %>%
  filter(year %in% 2010:2021)

#remove super long distances
chk_df_short <- chk_df %>%
  filter(dist_km < 5) %>%
  mutate(day_of_year = yday(dt))

## let's check out the na values
## for some reason the bcr codes didn't carry over for a bunch of checklists
chk_na <- chk_df_short %>%
  filter(!is.na(bcr)) %>%
  mutate(dist_km = if_else(protocol != "Traveling", 
                           0, dist_km))

## add the water env data

water_dat <- readRDS("Data/landcover_dat/combined_monthly_water_GEE.RDS") %>%
  rename(locality_id = lclty_d)

## join the data
bird_full <- chk_na %>%
  left_join(water_dat, by = c("locality_id", "month", "year"))

## Potentially we want to filter out any locality_ids where a WOST has never been recorded

## list of localities where they've been found
localities <- bird_full %>%
  filter(detected == TRUE & !is.na(water_frac)) %>%
  distinct(locality_id)

bird_full_filt <- bird_full %>%
  filter(locality_id %in% localities$locality_id)



###### GRIDDING ###########
# construct grid to build the relative abundance model
dggs <- dgconstruct(res = 9)

checklist_cell <- bird_full_filt %>% 
  mutate(cell = dgGEO_to_SEQNUM(dggs, lon, lat)$seqnum)

ebird_ss <- checklist_cell %>%
  filter(!is.na(n_obs) & !is.na(start_hr) & !is.na(count)) %>%
  group_by(year, season, locality_id, detected) %>%
  sample_n(1) %>%
  ungroup()


## we also need to build an extrapolation grid for the spatio-temporal model
bcr_targets <- c(26, 27, 31, 37)

bcr_labels <- c("26" = "Mississippi Alluvial Valley", "27" = "Southeastern Coastal Plain",
                "31" = "Peninsular Florida", "37" = "Gulf Coastal Prairie")


#### For now let's take our data
#### and calculate some abundance metrics ourselves
#### and add some averaged effort covariates onto that
#### that may be more useful


# let's take the ebird_ss_full object and try to build a model
# first we need some effort covariates to add to the model

effort_per_loc <- ebird_ss %>%
  group_by(locality_id, season, year) %>%
  summarize(mean_dur = mean(dur), 
            mean_dist = mean(dist_km, na.rm = TRUE),
            n_check = n_distinct(cl_id)) %>%
  ungroup()

## rejoin to ebird_ss_full

ebird_ss_full <- ebird_ss %>%
  left_join(effort_per_loc, by = c("locality_id", "season", "year"))

## now let's just grab the variables we know we'll need
## tinyVAST needs a 'var' column, that evetnaully will contian more than one species name
dat <- ebird_ss_full %>%
  select(locality_id, bcr, season, lon, lat, year, month, count, water_diff, seas_diff_water, mean_dur, n_check, mean_dist, cell)


# we need to convert everything to UTMs for the spatial piece of the model
points <- st_as_sf(dat, coords = c("lon", "lat"), crs = 4326) %>%
  st_transform(crs=5070)

# I think this converts to km
xy <- st_coordinates(points) / 1000

# now append these back as individual cols for tinyVAST
dat$X <- xy[, 1]
dat$Y <- xy[, 2]

mesh_new <- fm_mesh_2d_inla(
  loc              = dat[, c("X", "Y")],
  cutoff           = 25
)

plot(mesh_new)


# there are Xs in teh count column
vars <- c("count", "season", "mean_dur","seas_diff_water", "water_diff", "n_check", "X", "Y", "year")
colSums(is.na(dat[, vars]))                 # which column has the NAs
dat_fit <- dat[complete.cases(dat[, vars]), ]
nrow(dat_fit)

# rescaling variables for the model
dat_fit$water_diff <- as.numeric(scale(dat_fit$water_diff))
dat_fit$mean_dur  <- as.numeric(scale(dat_fit$mean_dur))
dat_fit$seas_diff_water <- as.numeric(scale(dat_fit$seas_diff_water))
dat_fit$season <- factor(dat_fit$season,
                         levels = c("breeding", "post-breeding migration",
                                    "non-breeding", "pre-breeding migration"))
levels(dat_fit$season)
dat_fit$bcr <- as.factor(dat_fit$bcr)

# In order to do the seasonal analysis in tinyVAST
# we need to make this into an integer
# Define levels

n_years <-  max(dat_fit$year) - min(dat_fit$year) + 1
n_seasons <-  nlevels(dat_fit$season)

# convert to an integer
dat_fit$season_year_integer <-     
  n_seasons * (dat_fit$year - min(dat_fit$year)) + 
  as.numeric(dat_fit$season) - 1

#checking for NAs
dat_nas <- dat_fit %>%
  filter(is.na(season_year_integer))

#there are none, but it starts at 0, so need to just add 1
dat_fit$season_year_integer <- dat_fit$season_year_integer + 1L



# Are the mesh vertices in the same range as your data?
range(mesh_new$loc[, 1])   # X range of mesh nodes
range(mesh_new$loc[, 2])   # Y range of mesh nodes

# Compare to data
range(dat_fit$X)

dat_fit %>%
  distinct(X, Y, year, season, bcr) %>%
  nrow()

# And how many unique locations?
dat_fit %>%
  distinct(X, Y) %>%
  nrow()

dat_fit <- as.data.frame(dat_fit)

class(dat_fit)

dat_fit <- dat_fit %>%
  filter(bcr %in% bcr_targets)

dat_fit <- droplevels(dat_fit)

## let's try making a model

#########    tinyVAST model     #############

# first fit with water diff scaled at the locality_id, across all measures of that locality_id
fit0 <- tinyVAST(
  formula = count ~ 0 + season + s(seas_diff_water, k = 6) + offset(log(n_check)),
  data = dat_fit, family = delta_lognormal(),
  spatial_domain = mesh_new, 
  space_columns = c("X", "Y"),
  time_column = "season_year_integer",
  variable_column = "bcr",
  spacetime_term  = "
    26 -> 26, 1, ar_t_season
    31 -> 31, 1, ar_t_season
    37 -> 37, 1, ar_t_season
    27 -> 27, 1, ar_t_season
    27 -> 31, 1, ar_t_season
    31 -> 26, 1, ar_t_season
  "
)

fit0

sanity(fit0)


sim <- simulate(fit0, 
         nsim = 100)

res <- DHARMa::createDHARMa(simulatedResponse = sim, 
                            observedResponse = dat_fit$count,
                            fittedPredictedResponse = fitted(fit0))

plot(res)

plot_predictions(fit0,
                 condition = "water_diff",
                 newdata = datagrid(
                   water_diff = seq(min(dat_fit$water_diff),
                                    max(dat_fit$water_diff),
                                    length.out = 200),
                   n_check    = median(dat_fit$n_check),
                   season     = names(which.max(table(dat_fit$season)))
                 ))


# 1. Build prediction grid varying only water_diff
grid <- data.frame(
  water_diff       = seq(min(dat_fit$water_diff),
                         max(dat_fit$water_diff),
                         length.out = 200),
  n_check          = median(dat_fit$n_check),
  season           = names(which.max(table(dat_fit$season))),
  season_year_integer = median(dat_fit$season_year_integer),
  bcr              = dat_fit$bcr[1],          # any single valid bcr value
  X                = mean(dat_fit$X),
  Y                = mean(dat_fit$Y)
)

# 2. Predict with standard errors
pred <- predict(fit0,
                newdata = grid,
                se.fit  = TRUE)
str(pred)

# 3. Build a plot-ready data frame
#    predict() on a delta model may return a list with $est and $se,
#    adjust column names if needed after inspecting str(pred)
plot_df <- data.frame(
  water_diff = grid$water_diff,
  estimate   = pred$fit,
  se        = as.vector(pred$se.fit)) %>%
  mutate(
  lwr        = estimate - 1.96 * se,
  upr        = estimate + 1.96 * se
)

# 4. Plot
ggplot(plot_df, aes(x = water_diff, y = estimate)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.2) +
  geom_line(colour = "#2c7fb8", linewidth = 1) +
  labs(x = "water_diff",
       y = "Predicted count",
       title = "Marginal effect of s(water_diff)") +
  theme_minimal()

############ ONE BCR AT A TIME ##################
## just try one bcr region at a time
## and build the model
dat_fit_cp <- dat_fit %>%
  filter(bcr == 26)



# second fit with water diff scaled at the locality_id, across all months in that season (i.e., all breeding, how wet)
fit1 <- tinyVAST(
  formula = count ~ 0 + season + s(seas_diff_water, k = 4) +  offset(log(n_check)),
  data = dat_fit_cp, family = nbinom2(),
  spatial_domain = mesh_26, 
  space_columns = c("X", "Y"),
  time_column = "season_year_integer", 
  variable_column = "var"
)

fit1

sanity(fit1)

# Summarize output
Summary <- summary(fit1, what="spacetime_term")
knitr::kable( Summary, digits=3)


# gridding for the prediction surface
wd <- seq(quantile(dat_fit_cp$seas_diff_water, 0.01),
          quantile(dat_fit_cp$seas_diff_water, 0.99), length.out = 100)

ti <- dat_fit_cp |>
  dplyr::filter(season == "breeding", year == max(year)) |>
  dplyr::pull(season_year_integer) |>
  unique()
ti  


nd <- data.frame(
  seas_diff_water = wd,
  season  = factor("breeding", levels = levels(dat_fit_cp$season)),
  n_check = 1,
  X = median(dat_fit_cp$X), Y = median(dat_fit_cp$Y),
  year = max(dat_fit_cp$year),
  var = "WOST",
  season_year_integer = ti
)


str(nd)

# prediction for an average checklist 
nd$pred <- predict(fit1, newdata = nd, type = "response")

# plot
ggplot(nd, aes(seas_diff_water, pred)) +
  geom_line(linewidth = 1) +
  labs(x = "Water difference (scaled)", y = "Expected detections per checklist") +
  theme_bw()



##### PENNINSULAR FLORIDA ########
## just try one bcr region at a time
## and build the model
dat_fit_fl <- dat_fit %>%
  filter(bcr == 31)

# second fit with water diff scaled at the locality_id, across all months in that season (i.e., all breeding, how wet)
fit2 <- tinyVAST(
  formula = count ~ 0 + season + s(seas_diff_water, k = 4) + offset(log(n_check)),
  data = dat_fit_fl, family = nbinom2(),
  spatial_domain = mesh, 
  space_columns = c("X", "Y"),
  spatial_varying = ~season,
  time_column = "season_year_integer", 
  variable_column = "var",
  spacetime_term = "WOST -> WOST, 1, ar_t_season"
)

fit2

sanity(fit2)

# Summarize output
Summary <- summary(fit2, what="spacetime_term")
knitr::kable( Summary, digits=3)


# gridding for the prediction surface
wd_fl <- seq(quantile(dat_fit_fl$seas_diff_water, 0.01),
          quantile(dat_fit_fl$seas_diff_water, 0.99), length.out = 100)

ti_fl <- dat_fit_fl |>
  dplyr::filter(season == "breeding", year == max(year)) |>
  dplyr::pull(season_year_integer) |>
  unique()

ti_fl  


nd_fl <- data.frame(
  seas_diff_water = wd_fl,
  season  = factor("breeding", levels = levels(dat_fit_fl$season)),
  n_check = 1,
  X = median(dat_fit_fl$X), Y = median(dat_fit_fl$Y),
  year = max(dat_fit_fl$year),
  var = "WOST",
  season_year_integer = ti
)


str(nd)

# prediction for an average checklist 
nd_fl$pred <- predict(fit2, newdata = nd_fl, type = "response")

# plot
ggplot(nd_fl, aes(seas_diff_water, pred)) +
  geom_line(linewidth = 1) +
  labs(x = "Water difference (scaled)", y = "Expected detections per checklist") +
  theme_bw()




















