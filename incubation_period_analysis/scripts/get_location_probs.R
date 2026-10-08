#!/usr/bin/env Rscript
# Get location probabilities and merge with itinerary dates

library(readr)
library(dplyr)

beast_log <- "./data/l041_andv.log"
dots_csv <- "./data/route_dots_lonlat.csv"
out_csv <- "./plots/seq_location_probs.csv"

burnin <- 20e6
onset <- as.Date("2026-04-03") # symptom onset date

trace <- read_tsv(beast_log, comment = "#",
                  col_select = c("state", "seq1.trait1", "seq1.trait2"),
                  show_col_types = FALSE, progress = FALSE)
kept <- filter(trace, state >= burnin)

counts <- kept %>%
  count(lat = round(seq1.trait1, 3), lon = round(seq1.trait2, 3), name = "count") %>%
  mutate(p = count / sum(count))

# Min date in a "num@DD Mon YYYY; num@DD Mon YYYY" cell; NA if none parses.
earliest_date <- function(cell) {
  if (is.na(cell) || !nzchar(cell)) return(NA_real_)
  parts <- trimws(strsplit(cell, ";")[[1]])
  parts <- parts[grepl("@", parts, fixed = TRUE)]
  d <- as.Date(sub("^[^@]*@", "", parts), format = "%d %b %Y")
  d <- d[!is.na(d)]
  if (length(d)) as.numeric(min(d)) else NA_real_
}

dots <- read.csv(dots_csv) %>%
  mutate(lat  = round(lat_snapped, 3),
         lon  = round(lon_snapped, 3),
         date = as.Date(vapply(number_at_date, earliest_date, numeric(1)),
                        origin = "1970-01-01"))

df <- left_join(counts, select(dots, lat, lon, dot_id, numbers, number_at_date, date), by = c("lat", "lon"))

df <- df %>%
  mutate(incubation_days = as.numeric(onset - date)) %>%
  arrange(date, desc(p)) %>%
  select(dot_id, date, incubation_days, lon, lat, p, count, numbers, number_at_date)

write_csv(df, out_csv)
