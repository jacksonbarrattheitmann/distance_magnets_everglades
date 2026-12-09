## Reading in env covariate data to prepare data 
## for analysis

library(tidyverse)
library(dplyr)
library(readr)
library(arrow)
library(stringr)

## we have the parquet file
## that already has all the compiled 
## monthly water data for each locality_id

monthly <- read_parquet("Data/landcover_dat/gsw_monthly_long.parquet")

## then we also have the static images that are annual
## that contain the water permanence metrics
## we need to aggregate these and convert them to long format

test <- read_csv("Data/landcover_dat/drive-download-20261103T163131Z-1-001/gsw_annual_c000_2010_2015.csv") %>%
  select(-.geo, -`system:index`, -chunk, -stat_cd)

test_long <- test %>%
  pivot_longer(
    cols = -lclty_d,
    names_to = "Variable",
    values_to = "Value"
  ) %>%
  mutate(Year = str_extract(Variable, "(?<=_).*"),
         Water_var = str_extract(Variable, ".*(?=_)")) %>%
  select(-Variable)

## need to make a function that rbind this together
## after each subsequent file is read

bind_files <- function(csv_paths) {
  
  df <- data.frame()
  
  for (i in seq_along(csv_paths)) {
  
    test <- read_csv(csv_paths[i]) %>%
    select(-.geo, -`system:index`, -chunk, -stat_cd)
  
  test_long <- test %>%
    pivot_longer(
      cols = -lclty_d,
      names_to = "Variable",
      values_to = "Value"
    ) %>%
    mutate(year = str_extract(Variable, "(?<=_).*"),
           Water_var = str_extract(Variable, ".*(?=_)")) %>%
    select(-Variable) %>%
    pivot_wider(names_from = "Water_var",
                values_from = "Value")
  
  df <- rbind(df, test_long)
  
         }

  return(df)
  
}

files <- list.files(path = "Data/landcover_dat/drive-download-20261103T163131Z-1-001/", pattern = "\\.csv$", full.names = TRUE)

big_df <- bind_files(files)

big_df$year <- as.integer(big_df$year)

## Now we have this whole thing built 
## we need to do a join of the bigger monthly df
## and the static annual one

water_dat <- monthly %>%
  left_join(big_df, by = c("lclty_d", "year")) %>%
  filter(!is.na(water_frac))

## now let's add the precip data
precip <- readRDS("Data/for_analysis/temp_precip_ebird.RDS") %>%
  mutate(year = year(date),
         month = month(date))

# need to remove the 'date' column because we already have it in ebird df
precip <- precip[, c(1, 3:6)]

## and now do a join with the eBird data so we have everythign we need in a single dataframe

water_dat <- water_dat %>%
  left_join(precip, by = c("lclty_d", "month", "year"))



## creating a WOST seasons dataframe for summarizing data
## seasonally
seasons <- data.frame(month = c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12),
                      season = c("breeding", "breeding", "breeding", 
                                 "post-breeding migration","post-breeding migration", "post-breeding migration", 
                                 "non-breeding", "non-breeding", 
                                 "non-breeding", "pre-breeding migration", "pre-breeding migration", 
                                 "breeding"))

water_dat <- water_dat %>%
  left_join(seasons, by = "month")

# monthly average whole time series
avg_env_entire <- water_dat %>%
  group_by(lclty_d) %>%
  summarize(avg_water_cover = mean(water_frac),
            avg_precip = mean(precip_mean),
            sd_water = sd(water_frac),
            sd_precip = sd(precip_mean),
            avg_temp = mean(t_mean),
            sd_temp = sd(t_mean))

## monthly averages seasonally whole time series
avg_seasonal <- water_dat %>%
  group_by(lclty_d, season) %>%
  summarize(avg_seas_water_cover = mean(water_frac),
            avg_seas_precip = mean(precip_mean),
            sd_seas_water = sd(water_frac),
            sd_seas_precip = sd(precip_mean),
            avg_seas_temp = mean(t_mean),
            sd_seas_temp = sd(t_mean))

# calculate how every monthly covaraite changed comapred to that locality_ids global average
ebird_export <- water_dat %>%
  left_join(avg_env_entire, by = "lclty_d") %>%
  mutate(water_diff = (water_frac - avg_water_cover)/sd_water,
         precip_diff = (precip_mean - avg_precip)/sd_precip,
         temp_diff = (t_mean = avg_temp)/sd_temp
         )

# calculate how every monthly covariate changed compared to the global seasonal average
# i.e., how wet was this summer comapred to all available summers
ebird_export <- ebird_export %>%
  left_join(avg_seasonal, by = c("lclty_d", "season")) %>%
  mutate(seas_diff_water = (water_frac - avg_seas_water_cover)/sd_seas_water,
         seas_diff_precip = (precip_mean - avg_seas_precip)/sd_seas_precip,
         seas_diff_temp = (t_mean - avg_seas_temp)/sd_seas_temp)

# We need to remove possible checklists where we can't get any of the land cover due to cloud cover
# being too high. 
ebird_export<- ebird_export %>%
  filter(valid_frac > 0.75)


## now let's save this

saveRDS(ebird_export, "Data/landcover_dat/combined_monthly_water_GEE.RDS")

## now let's just take a look at these
## so this looks right visually, there's a strong seasonal change in water at individual localities
ebird_export %>%
  filter(!is.na(water_diff)) %>%
  ggplot(aes(x = date, y = water_diff, group = lclty_d)) +
  geom_point() +
  geom_line()
