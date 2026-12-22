##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  In-season check for the elecronic station log
##  Checks that the inputted station is consistent with what is in
##  RACE_DATA.EDIT_HAULS. In the case of alternate stations, the check is for
##  the alternate station.
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Connect to Oracle
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
library(gapindex)
library(readxl)
chl <- gapindex::get_connected(conn_type = "DBI", check_access = FALSE)
aidata_path <- "Y:/RACE_GF/ALEUTIAN/AI 2026/Data/"
cruiseids <- c(779, 778)


## Grab the list of allocated stations from one of the station logs
assigned_stns <-readxl::read_excel(
  path = paste0(aidata_path, "Alaska Provider/Leg 3/Station_Progression_AKP_202601.xlsm"),
  sheet = "Allocated Stations"
)

##  Consolidate electronic station log from both boats
logs <-
  rbind(
    readxl::read_excel(
      path = paste0(aidata_path, "Alaska Provider/Leg 3/Station_Progression_AKP_202601.xlsm"),
      sheet = "Station Log"
    ),
    readxl::read_excel(
      path = paste0(aidata_path, "Ocean Explorer/STATION PROGRESS LOG/Station_Progression_OEX_202601 all legs.xlsm"),
      sheet = "Station Log"
    )
  ) |> data.frame(stringsAsFactors = FALSE)
names(logs) <- toupper(names(logs))

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Append to the global temporary table STATION_LOG_logs
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
DBI::dbAppendTable(conn = chl,
                   name = DBI::Id(schema = "OYAFUSOZ",
                                  table = "STATION_LOG_TEST"),
                   value = logs)

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Compare logged stations with RACE_DATA.EDIT_HAULS
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
gapindex::sql_query(channel = chl,
                    query = "
SELECT
    LOG.FPC_NAME,
    LOG.LOG_DATE,
    LOG.HAUL,
    LOG.STATION_TYPE,
    COALESCE(LOG.ALTERNATE, LOG.STATION) AS LOG_STN,
    HAULS.STATION || '-' || HAULS.STRATUM AS RB_STN
--FROM RACE_DATA.EDIT_HAULS HAULS
FROM RACE_DATA.HAULS HAULS
JOIN RACE_DATA.CRUISES CRUISES ON CRUISES.CRUISE_ID = HAULS.CRUISE_ID
JOIN RACE_DATA.SURVEYS SURVEYS ON SURVEYS.SURVEY_ID = CRUISES.SURVEY_ID
JOIN STATION_LOG_TEST LOG ON (
    LOG.SURVEY_DEFINITION_ID = SURVEYS.SURVEY_DEFINITION_ID
    AND LOG.CRUISE           = CRUISES.CRUISE
    AND LOG.VESSEL           = CRUISES.VESSEL_ID
    AND LOG.HAUL             = HAULS.HAUL
)
WHERE COALESCE(LOG.ALTERNATE, LOG.STATION) <> (HAULS.STATION || '-' || HAULS.STRATUM);
                    ")
stn_log <- gapindex::sql_query(channel = chl,
                               query = "SELECT * FROM STATION_LOG_TEST")

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Plot Assigned
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
ai_base <-akgfmaps::get_base_layers(select.region = "ai",
                                    set.crs = "EPSG:3338")
assigned_stn_sf <-
  ai_base$survey.grid |>
  merge(y = assigned_stns, by.x = c("STATION", "STRATUM"),
        by.y = c("GRIDID", "STRATUM")) |>
  dplyr::group_by(VESSEL, STATION, STRATUM, STATION.y) |>
  dplyr::summarise() |>
  sf::st_centroid() |>
  transform(pt_col = ifelse(test = VESSEL == 148, yes = "black", no = "red"))

assigned_stn_sf$pt_col[assigned_stn_sf$STATION.y %in%
                         subset(stn_log, TOW_SUCCESS == "YES")$STATION ] <- "grey"

assigned_stn_sf |> sf::st_geometry() |>
  plot(pch = 16, col = assigned_stn_sf$pt_col, cex = 0.75)
ai_base$akland |> sf::st_geometry() |>
  plot(add = TRUE, col = "tan", border = FALSE)

sf::st_write(obj = assigned_stn_sf ,
             dsn = "Y:/RACE_GF/Oyafuso/AI New Strata/completed_stns_ai2026.gpkg",
             delete_dsn = TRUE)
