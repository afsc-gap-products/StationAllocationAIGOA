##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Create Station Allocation Table
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Connect to Oracle
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# chl <- gapindex::get_connected(conn_type = "DBI", check_access = FALSE)

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Pull station allocation tables currently in the GOA and AI schemata
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
result_dir <- "analysis_scripts/trawlability/create_tables/"

if (!file.exists(paste0(result_dir, "AI_STATION_ALLOCATION.csv"))) {
  gapindex::sql_query(channel = chl,
                      query = "SELECT * FROM AI.STATION_ALLOCATION") |>
    write.csv(file = paste0(result_dir, "AI_STATION_ALLOCATION.csv"),
              row.names = FALSE)
}
ai_allocation <- read.csv(file = paste0(result_dir, "AI_STATION_ALLOCATION.csv"))

if (!file.exists(paste0(result_dir, "GOA_STATION_ALLOCATION.csv"))) {
  gapindex::sql_query(channel = chl,
                      query = "SELECT * FROM GOA.STATION_ALLOCATION") |>
    write.csv(file = paste0(result_dir, "GOA_STATION_ALLOCATION.csv"),
              row.names = FALSE)
}
goa_allocation <- read.csv(file = paste0(result_dir, "GOA_STATION_ALLOCATION.csv"))

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Combine AI and GOA historical (pre-2025) station allocations
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
station_allocation <- rbind(

  ## AI allocation pre 2022
  ai_allocation |>
    transform(SURVEY_DEFINITION_ID = 52,
              GRID = STATIONID,
              STATION = ifelse(test = is.na(STATIONID),
                               yes = NA,
                               no = paste0(STATIONID, "-", STRATUM))) |>
    transform(STATION_TYPE = ifelse(test = STATION_TYPE == "prescribed",
                                    yes = "assigned",
                                    no = STATION_TYPE)) |>
    subset(subset = (STATION_TYPE != "bonus_stn") & YEAR < 2022,
           select = c(SURVEY_DEFINITION_ID, YEAR, VESSEL,
                      GRID, STRATUM, STATION, STATION_TYPE)),

  ## Manually import 2022 AI allocation
  read.csv(file = "analysis_scripts/trawlability/create_tables/ai_allocation_2022.csv",
           header = F,
           col.names = c("REGION", "YEAR", "VESSEL", "STATIONID",
                         "STRATUM", "LONGITUDE", "LATITUDE"), na.strings = "") |>
    transform(SURVEY_DEFINITION_ID = 52,
              GRID = STATIONID,
              STATION = ifelse(test = is.na(STATIONID),
                               yes = NA,
                               no = paste0(STATIONID, "-", STRATUM)),
              STATION_TYPE = ifelse(test = is.na(STATIONID),
                                    yes = "new",
                                    no = "assigned")) |>
    subset(select = c(SURVEY_DEFINITION_ID, YEAR, VESSEL,
                      GRID, STRATUM, STATION, STATION_TYPE)) ,

  ## Manually import 2024 AI Allocation
  readxl::read_xlsx(path = "analysis_scripts/trawlability/create_tables/ai_2024_station_allocation_320stn.xlsx",
                    sheet = "Sheet1") |>
    transform(STATION_TYPE = ifelse(test = STATION_TYPE == "new_stn",
                                    yes = "new", no = STATION_TYPE))  |>
    transform(STATION_TYPE = ifelse(test = STATION_TYPE == "prescribed",
                                    yes = "assigned",
                                    no = STATION_TYPE)) |>
    transform(SURVEY_DEFINITION_ID = 52,
              YEAR = 2024,
              GRID = STATIONID,
              STATION = ifelse(test = is.na(STATIONID),
                               yes = NA,
                               no = paste0(STATIONID, "-", STRATUM)) ) |>
    subset(subset = STATION_TYPE != "bonus_stn",
           select = c(SURVEY_DEFINITION_ID, YEAR, VESSEL,
                      GRID, STRATUM, STATION, STATION_TYPE)) ,

  ## Manually import 2026 AI Allocation
  readxl::read_xlsx(path = "analysis_scripts/trawlability/create_tables/ai_2026_station_allocation_400stn.xlsx",
                    sheet = "Station Allocation") |>
    transform(STATION_TYPE = ifelse(test = STATION_TYPE == "new_stn",
                                    yes = "new",
                                    no = STATION_TYPE)) |>
    transform(SURVEY_DEFINITION_ID = 52,
              YEAR = 2026,
              GRID = STATION,
              STATION = ifelse(test = is.na(STATION),
                               yes = NA,
                               no = paste0(STATION, "-", STRATUM))) |>
    subset(subset = STATION_TYPE != "bonus",
           select = c(SURVEY_DEFINITION_ID, YEAR, VESSEL,
                      GRID, STRATUM, STATION, STATION_TYPE)) ,

  ## Import GOA Allocation pre-2025
  goa_allocation |>
    transform(SURVEY_DEFINITION_ID = 47,
              GRID = STATIONID,
              STATION = ifelse(test = is.na(STATIONID),
                               yes = NA,
                               no = paste0(STATIONID, "-", STRATUM)),
              STATION_TYPE = "assigned") |>
    subset(select = c(SURVEY_DEFINITION_ID, YEAR, VESSEL,
                      GRID, STRATUM, STATION, STATION_TYPE)),

  ## Import GOA allocation 2025
  readxl::read_excel(path = "analysis_scripts/trawlability/create_tables/goa_2025_station_allocation_450.xlsx") |>

    transform(SURVEY_DEFINITION_ID = 47, YEAR = 2025, GRID = GRIDID) |>

    subset(subset = STATION_TYPE == "assigned",
           select = c(SURVEY_DEFINITION_ID, YEAR, VESSEL, GRID, STRATUM, STATION))
)

DBI::dbWriteTable(conn = chl,
                  name = "STATION_ALLOCATION",
                  value = station_allocation,
                  append = TRUE)
