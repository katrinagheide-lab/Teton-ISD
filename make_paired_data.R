# first and last year

# small analysis to see if there is a difference in lambda within sites from the first to the last sample

library(tidyverse)
# read in length data sets
dat <- readRDS("full-tasr-isd/est_dw_2015-24.RDS")
# mean annual temperatures imported from teton-trends project
mat <- read_csv("mean_annual_site_temps.csv")

mat |> filter(site == "grizzly")

dat |>
  filter(Year %in% c(2015)) |>
  distinct(Stream, Year) |>
  arrange(Stream)

# 2015 - 2024
# Middle Teton, NF Teton, Wind Cave, South Cascade
# Teton Creek (2015) == SF Teton Creek (2024)?
sites_2024 <- dat |>
  filter(Year == 2024,
         Stream %in% c("Alaska Basin RG",
                       "Delta Lake Inlet",
                       #"Grizzly",
                       "Middle Teton",
                       "NF Teton Creek",
                       "SF Teton Creek",
                       "Skillet Glacier",
                       #"Wind Cave",
                       "South Cascade RG"))
sites_2023 <- dat |>
  filter(Year == 2023,
         Stream %in% c("South Cascade Trib",
                       "Grizzly"))

sites_2018 <- dat |>
  filter(Year == 2018,
         Stream %in% c("Grizzly"))

sites_2015 <- dat |>
  filter(Year == 2015,
         Stream %in% c(#"Middle Teton",
                       "North Fork Teton Creek",
                       "Teton Creek"))
                       #"South Cascade Trib"))
                       #"Wind Cave"))

# 2016 - 2024
# AK Basin (N or S in 2024?) 
# (definitely SF Teton by 2016)
sites_2016 <- dat |>
  filter(Year == 2016,
         Stream %in% c("Alaska Basin South Rock Glacier",
                       "South Cascade",
                       "South Cascade Rock Glacier 6",
                       "Middle Teton"))

# 2017 - 2024
# Delta, Grizzly, Skillet
sites_2017 <- dat |>
  filter(Year == 2017,
         Stream %in% c("Delta Inlet Stream",
                       #"Grizzly Inlet Stream",
                       "Skillet Glacier Stream"))

dat_paired <- bind_rows(sites_2015,
                        sites_2016,
                        sites_2017,
                        sites_2018,
                        sites_2023,
                        sites_2024)
dim(dat_paired)
dim(dat)
distinct(dat_paired, Stream)

dat_paired |> 
  group_by(Stream, Year) |>
  count()


#source
# source_info <- data.frame(
#   Stream = distinct(dat_paired, Stream),
#   source = c("snowmelt", #1
#              "rock_glacier",
#              "snowmelt",
#              "rock_glacier",
#              "glacier", #5
#              "glacier",
#              "snowmelt",
#              "glacier",
#              "snowmelt",
#              "rock_glacier", #10
#              "glacier",
#              "snowmelt",
#              "snowmelt",
#              "glacier",
#              "rock_glacier"#, #15
#              #"rock_glacier"
#   )
# )

source_info <- read_csv("source_info.csv")

dat_paired <- dat_paired |>
  mutate(Stream = case_when(Stream == "South Cascade" ~ "s_cascade",
                            Stream == "South Cascade RG" ~ "s_cascade",
                            Stream == "North Fork Teton Creek" ~ "n_teton",
                            Stream == "NF Teton Creek" ~ "n_teton",
                            Stream == "Teton Creek" ~ "s_teton",
                            Stream == "SF Teton Creek" ~ "s_teton",
                            Stream == "Alaska Basin South Rock Glacier" ~ "s_ak_basin",
                            Stream == "Alaska Basin RG" ~ "s_ak_basin",
                            Stream == "Delta Inlet Stream" ~ "delta",
                            Stream == "Delta Lake Inlet" ~ "delta",
                            Stream == "Grizzly Inlet Stream" ~ "grizzly",
                            Stream == "Grizzly" ~ "grizzly",
                            Stream == "Skillet Glacier Stream" ~ "skillet",
                            Stream == "Skillet Glacier" ~ "skillet",
                            Stream == "Middle Teton" ~ "mid_teton",
                            Stream == "Middle Teton" ~ "mid_teton",
                            .default = Stream))

dat_paired <- left_join(dat_paired, source_info, by = join_by(Stream == stream))
dat_paired |>
  distinct(Stream, Year) |>
  arrange(Stream)

# join temperature data
dat_paired <- left_join(dat_paired, mat, by = join_by(Stream == site, Year == year))

dat_paired |>
  distinct(Stream, Year, mean_annual) |>
  arrange(Stream)

dat_paired <- dat_paired |>
  mutate(time = case_when(Year == 2024 | Year == 2023 ~ "end",
                          .default = "start"))
dat_paired |>
  distinct(Stream, Year, time) |>
  arrange(Stream)

paired_info <- dat_paired |>
  distinct(Stream, source, Year, time) |>
  pivot_wider(names_from = time, values_from = Year) |>
  mutate(timeframe = end - start)

paired_info |> arrange(source)

saveRDS(dat_paired, "full-tasr-isd/paired_data/paired_dw_data.RDS")
saveRDS(paired_info, "full-tasr-isd/paired_data/paired_data_info.RDS")
