##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Create Station Tables
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(sf)
library(gapindex)
library(dplyr)
library(akgfmaps)

# chl <- gapindex::get_connected(conn_type = "DBI", check_access = FALSE)

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Import AI station trawlability status from Oracle AI.AIGRID_GIS
##  Import AI station shapefiles from akgfmaps
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
aigrid_gis <- gapindex::sql_query(
  channel = chl,
  query = "SELECT AIGRID_ID GRID_ID, STATIONID STATION, STRATUM, TRAWLABLE
           FROM AI.AIGRID_GIS
           -- REMOVE STRATA FROM BROWSERS' RIDGE (>800) AND STRATA = 0
           WHERE STRATUM != 0
           AND STRATUM < 800")

aigrid_gis <-
  aigrid_gis[!duplicated(aigrid_gis[, c("STATION", "STRATUM", "TRAWLABLE")]), ]

ai_stations_akgf <-
  akgfmaps::get_base_layers(select.region = "AI",
                            design.year = 1991,
                            set.crs = "EPSG:4269")$survey.grid |>
  dplyr::group_by(SURVEY_DEFINITION_ID, DESIGN_YEAR,  STATION, STRATUM) |>
  dplyr::summarise(do_union = TRUE) |>
  dplyr::ungroup()

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##   Import tow data as of 2024
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

if (!file.exists("data/AI/shapefiles_akgfmaps/shapefiles/ai_towpath.shp")) {
  library(navmaps)
  library(gapindex)

  ## Connect to Oracle. Make sure you are connected to the NOAA internal
  ## network or VPN.
  if(!exists("chl_rodbc"))
    chl_rodbc <- gapindex::get_connected(conn_type = "RODBC",
                                         check_access = FALSE)

  navmaps::get_gps_data(channel = chl_rodbc, region = "ai")
  navmaps::make_towpaths(region = "ai")

  ## Move shapefile folder into the analysis/goa_strata_2025 folder
  file.copy(from = "output/ai/shapefiles/",
            to = "data/AI/shapefiles_akgfmaps/",
            recursive = TRUE)

} else {
  towpaths <-
    sf::st_read(dsn = "data/AI/shapefiles_akgfmaps/shapefiles/ai_towpath.shp") |>
    sf::st_transform(crs = "EPSG:4269")
}

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Merge the two data sources together
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
ai_stations <- merge(x = ai_stations_akgf |>
                       subset(select = c("SURVEY_DEFINITION_ID",
                                         "DESIGN_YEAR", "STATION", "STRATUM")),
                     y = aigrid_gis |>
                       subset(select = c("STATION", "STRATUM",
                                         "TRAWLABLE")),
                     by = c("STATION", "STRATUM"),
                     all.x = TRUE) |>
  ## anonymous function that calculates wkt within the pipe operator
  (\(df) {
    df$WKT_4269 <- sf::st_as_text(df$geometry)
    return(df)
  })() |>
  transform(GRID = STATION,
            TRAWL_STATUS = -999) |>
  transform(STATION = paste0(GRID, "-", STRATUM))

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Update TRAWL_STATUS from TRAWLABLE
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
ai_stations$TRAWL_STATUS <- ifelse(
  test = is.na(x = ai_stations$TRAWLABLE) == TRUE,
  yes = 0,
  no = ifelse(
    test = ai_stations$TRAWLABLE == "Y",
    yes = 1,
    no  = -1
  )
)

## Stations < 5 km2 are defacto not trawlable, trawl_status 2
ai_stations$TRAWL_STATUS[ai_stations$TRAWL_STATUS == 0 &
                           as.numeric(sf::st_area(ai_stations)) < 5000000] <-
  -2

## Stations with unknown trawlability and historical hauls, trawl_status 0.1
ai_stations$TRAWL_STATUS[ai_stations$TRAWL_STATUS == 0 &
                           sf::st_intersects(x = ai_stations,
                                             y = towpaths,
                                             sparse = FALSE) |> rowSums() > 0
] <- 0.1

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Upload Table to Oracle
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
ai_stations |>
  sf::st_drop_geometry() |>
  subset(select = c(SURVEY_DEFINITION_ID, DESIGN_YEAR, GRID, STRATUM,
                    STATION, TRAWL_STATUS, WKT_4269)) |>
  DBI::dbWriteTable(conn =  chl,
                    name = "STATION",
                    append = TRUE)
