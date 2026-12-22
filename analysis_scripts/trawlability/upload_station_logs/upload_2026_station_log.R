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

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Consolidate electronic station log from both boats
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

log_path <- "Y:/RACE_GF/ALEUTIAN/AI 2026/Data/"
test <-
  rbind(
    readxl::read_excel(
      path = paste0(log_path, "Alaska Provider/Leg 3/Station_Progression_AKP_202601.xlsm"),
      sheet = "Station Log"
    ),
    readxl::read_excel(
      path = paste0(log_path, "Ocean Explorer/STATION PROGRESS LOG/Station_Progression_OEX_202601 all legs.xlsm"),
      sheet = "Station Log"
    )
  ) |> data.frame(stringsAsFactors = FALSE)
names(test) <- toupper(names(test))

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Append to the global temporary table STATION_LOG_TEST
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

DBI::dbAppendTable(conn = chl,
                   name = DBI::Id(schema = "GAP_STATIONS",
                                  table = "STATION_LOG_STAGE"),
                   value = test)
