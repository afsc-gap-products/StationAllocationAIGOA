##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Connect to Oracle
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
library(gapindex)
library(readxl)
chl <- gapindex::get_connected(conn_type = "DBI", check_access = FALSE)

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Consolidate electronic station log
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

log_path <- "Y:/RACE_GF/GOA/GOA 2025/Station Logs/"
test <-
  rbind(
    readxl::read_excel(
      path = paste0(log_path, "Station Log and Progression 202501 AKP.xlsm"),
      sheet = "Station Log"
    ),
    readxl::read_excel(
      path = paste0(log_path, "Station Log and Progression 202501 OEX.xlsm"),
      sheet = "Station Log"
    )
  ) |> data.frame(stringsAsFactors = FALSE)
names(test) <- toupper(names(test))

DBI::dbWriteTable(conn = chl,
                  name = DBI::Id(schema = "GAP_STATIONS",
                                 table = "STATION_LOG_STAGE"),
                  value = test,
                  append = TRUE)

# gapindex::sql_query(channel = chl,
#                     query = "SELECT * FROM STATION_LOG_STAGE;") |>
#   write.csv(file = "G:/My Drive/AIGOA_TUT/station_review/GOA/2025/GOA_2025_station_review.csv",
#             row.names = FALSE)
