##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Create Station Tables
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(terra)
library(gapindex)
library(navmaps)

# chl <- gapindex::get_connected(conn_type = "DBI", check_access = FALSE)

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##   Import tow data as of 2023
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

if (!file.exists("data/GOA/shapefiles_akgfmaps/goa_towpath.shp")) {
  library(navmaps)
  library(gapindex)

  ## Connect to Oracle. Make sure you are connected to the NOAA internal
  ## network or VPN.
  if(!exists("chl_rodbc"))
    chl_rodbc <- gapindex::get_connected(conn_type = "RODBC",
                                         check_access = FALSE)

  navmaps::get_gps_data(channel = chl_rodbc, region = "goa")
  navmaps::make_towpaths(region = "goa")

  ## Move shapefile folder into the analysis/goa_strata_2025 folder
  file.copy(from = "output/goa/shapefiles/",
            to = "analysis/goa_strata_2025/",
            recursive = TRUE)

} else {
  towpaths <- sf::st_read(dsn = "data/GOA/shapefiles_akgfmaps/goa_towpath.shp")
}

## Remove tows from the Green Hope (VESSEL 83)
towpaths <- subset(x = towpaths, subset = VESSEL != 83) |>
  subset(subset = CRUISE < 202501)
towpaths_mid <- sf::st_centroid(x = towpaths) |> terra::vect()

## Import stations, add initial trawl status
goa_stns <- terra::vect(x = "data/GOA/shapefiles_akgfmaps/goa_stations_2025.gpkg")
goa_stns$TRAWL_STATUS <- ifelse(test = goa_stns$TRAWLABLE == "Y",
                                yes = 1,
                                no = ifelse(test = goa_stns$TRAWLABLE == "N",
                                            yes = -1,
                                            no = 0))


## Distinguish stations with unknown trawlablilty with historical tows
goa_stns$TRAWL_STATUS[
  rowSums(terra::relate(x = goa_stns,
                        y = towpaths_mid,
                        relation = "intersects")) > 0 &
    goa_stns$TRAWLABLE == "UNK"
] <- 0.1

## Unknown Trawlability but de-facto untrawlable becuase < 5 km2
goa_stns$TRAWL_STATUS[
  goa_stns$AREA_KM2 < 5 & goa_stns$TRAWLABLE == "UNK"
] <- -2

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Output stations
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# terra::writeVector(
#   x = goa_stns,
#   filename = paste0("analysis_scripts/trawlability/append_tables/",
#                     "goa_stations_new_trawl.gpkg"),
#   overwrite = TRUE
# )

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Upload Table to Oracle
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
goa_stns |>
  transform(SURVEY_DEFINITION_ID = 47,
            DESIGN_YEAR = 2025,
            GRID = GRIDID,
            WKT_4269 = goa_stns |>
              terra::project("EPSG:4269") |>
              terra::geom(wkt = TRUE) ) |>
  subset(select = c(SURVEY_DEFINITION_ID, DESIGN_YEAR, GRID, STRATUM,
                    STATION, TRAWL_STATUS, WKT_4269)) |>
  DBI::dbWriteTable(conn = chl,
                    name = "STATION",
                    append = TRUE)

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Import Canadian border to overlap with survey grid
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
ca_border <-
  terra::vect(x = "data/GOA/shapefiles_akgfmaps/CanadaBorder.shp")

gapindex::sql_query(channel = chl,
                    query = "TRUNCATE TABLE STATION_STAGE;")

## Create a staging table that has the old and new values of the trawl_status
## for each changed station
goa_stns[
  rowSums(terra::relate(x = goa_stns,
                        y = ca_border,
                        relation = "intersects")) > 0 ,
] |>
  transform("SURVEY_DEFINITION_ID" = 47,
            "DESIGN_YEAR" = 2025,
            "GRID" = GRIDID,
            "TRAWL_STATUS_CURRENT" = TRAWL_STATUS,
            "TRAWL_STATUS_UPDATE" = -2.1) |>
  subset(select = c(SURVEY_DEFINITION_ID, DESIGN_YEAR, GRID, STRATUM, STATION,
                    TRAWL_STATUS_CURRENT, TRAWL_STATUS_UPDATE)) |>
  DBI::dbWriteTable(conn = chl,
                    name = "STATION_STAGE",
                    append = TRUE)

## Update STATION table with the STATION_STAGE table
gapindex::sql_query(channel = chl,
                    query = "BEGIN UPDATE_STATION; END;")
