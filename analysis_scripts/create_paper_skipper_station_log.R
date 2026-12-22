##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Project:       Create Paper Station Logs for Skipper
## Author:        Zack Oyafuso (zack.oyafuso@noaa.gov)
##                Print double-sided
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

## Restart R Session before running
rm(list = ls())

library(openxlsx)

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##   Import a given allocation and order by longitude.
##   GOA: ascending ordering by longitude means West -> East
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
year <- 2026
survey <- "ALEUTIAN"
survey_short <- "AI"
total_n <- 400

station_allocation_path <- paste0("Y:/RACE_GF/", survey, "/",
                                  survey_short, " ", year, "/Station Allocation/",
                                  tolower(x = survey_short), "_", year,
                                  "_station_allocation_", total_n, "stn.xlsx")
output_path <- paste0("Y:/RACE_GF/RACE_Survey_App/files/Station info/AI_GOA/",
                      "Station logs/", survey_short, "/",
                      year, " ", survey_short, " Skipper Station Logs.xlsx")

goa_allocated_stations <- openxlsx::read.xlsx(
  xlsxFile = station_allocation_path,
  sheet = "Station Allocation"
)

goa_allocated_stations <-
  goa_allocated_stations[order(goa_allocated_stations$LONGITUDE), ]

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##   Create a new workbook
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
wb <- openxlsx::createWorkbook()

##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##   Loop through vessels and create separate logs
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
vessel_names <- c("148" = "OEX", "176" = "AKP")

for (ipage in 1:length(x = vessel_names)) { ## Loop over vessels -- start

  ivessel <- vessel_names[ipage]

  ##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  ##   Take the allocation table and format into the form of the station log
  ##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  paper_station_log <-
    data.frame(
      subset(x = goa_allocated_stations[
        ## order by longitude, convert to degrees W if LONGITUDE > 0
        order(ifelse(test = goa_allocated_stations$LONGITUDE > 0,
                     yes = goa_allocated_stations$LONGITUDE - 360,
                     no = goa_allocated_stations$LONGITUDE),
              decreasing = ifelse(test = survey_short == "AI",
                                  yes = TRUE,
                                  no = FALSE)), ],
        select = c("VESSEL", "STATION", "STRATUM", "STATION_TYPE",
                   "LATITUDE", "LONGITUDE")),
      "Comments" = ifelse(
        test = is.na(x = goa_allocated_stations$STATION_TYPE),
        yes = "Alt. station for",
        no = ifelse(test = goa_allocated_stations$STATION_TYPE == "assigned",
                    yes = "",
                    no = paste0(goa_allocated_stations$STATION_TYPE, " station:")
        )
      ),
      check.names = F
    )

  # Assuming your dataframe is named 'df' and is already sorted by longitude

  # 1. Add a global tracking index to remember the original longitudinal order
  paper_station_log$original_order <- seq_len(nrow(x = paper_station_log))

  # 2. Calculate the custom sort key within each stratum using ave()
  # ave() applies a function to groups but returns a vector of the original length
  paper_station_log$sort_key <-
    ave(seq_len(nrow(x = paper_station_log)),
        paper_station_log$STRATUM,
        FUN = function(x) {
          # Subset the original row indices for this stratum
          types <- paper_station_log$STATION_TYPE[x]

          # Find the original row index of the first 'assigned' station in this stratum
          first_assigned_idx <- x[which(types == "assigned")[1]]

          # Assign the keys: assigned stations keep their original global index,
          # bonus/new stations get placed immediately after that first assigned index
          ifelse(types == "assigned", x, first_assigned_idx + 0.5)
        })

  # 3. Sort the entire dataframe globally by this new key
  paper_station_log <- paper_station_log[order(paper_station_log$sort_key), ]

  # 4. Clean up the helper columns
  paper_station_log$original_order <- NULL
  paper_station_log$sort_key <- NULL
  rownames(paper_station_log) <- NULL

  ## convert to mins

  paper_station_log$LATITUDE <-
    StationAllocationAIGOA::convert_dd_to_mins(x = paper_station_log$LATITUDE)
  paper_station_log$LONGITUDE <-
    StationAllocationAIGOA::convert_dd_to_mins(x = paper_station_log$LONGITUDE)

  paper_station_log$VESSEL <- vessel_names[paste(paper_station_log$VESSEL)]

  paper_station_log <- subset(x = paper_station_log,
                              select = -STATION_TYPE)
  names(x = paper_station_log) <- c("Vessel", "Grid", "Stratum",
                                    "Latitude", "Longitude", "Comments")

  ## Create extra rows for alts
  alt_rows <- paper_station_log
  alt_rows[] <- NA

  paper_station_log <- rbind(paper_station_log,
                             alt_rows)

  ##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  ##   Insert a header row every at a set interval
  ##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  page_break_interval <- 27
  paper_station_log <- StationAllocationAIGOA::insert_running_headers(
    df = paper_station_log,
    n = page_break_interval,
    title = paste0("Skipper Station Log ", year, "-01")
  )

  ##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  ##   Add Sheet
  ##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  sheetname <- paste(ivessel, year)
  openxlsx::addWorksheet(wb = wb,sheetName = sheetname)

  ##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  ##   Add data
  ##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

  # Write the station log first without headers
  openxlsx::writeData(wb = wb,
                      sheet = sheetname,
                      x = paper_station_log,
                      startRow = 3,
                      colNames = FALSE)

  # Add subtitle
  openxlsx::writeData(wb = wb,
                      sheet = sheetname,
                      x = paper_station_log[page_break_interval + 1,],
                      startRow = 1,
                      colNames = FALSE)

  # Add header row with rotated headers
  openxlsx::writeData(wb = wb,
                      sheet = sheetname,
                      x = as.list(x = names(x = paper_station_log)),
                      startRow = 2,
                      colNames = FALSE)

  ##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  ##   Format cells
  ##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

  ## Set font and text size of the station records, add thin borders
  openxlsx::addStyle(
    wb = wb,
    sheet = sheetname,
    style = createStyle(fontName = "Arial", fontSize = 10,
                        halign = "center", valign = "center",
                        border = "TopBottomLeftRight", borderStyle = "thin"),
    rows = 1:(nrow(x = paper_station_log) * 2),
    cols = 1:ncol(x = paper_station_log),
    gridExpand = TRUE
  )

  ## Rotate headers, set font and text side, bolden text
  openxlsx::addStyle(
    wb = wb,
    sheet = sheetname,
    style = createStyle(textDecoration = "bold",
                        fontName = "Arial", fontSize = 10,
                        halign = "center", valign = "center", wrapText = TRUE,
                        border = "TopBottomLeftRight", borderStyle = "medium"),
    rows = seq(from = 2,
               to = nrow(x = paper_station_log) * 2,
               by = page_break_interval + 2),
    cols = 1:ncol(x = paper_station_log),
    gridExpand = TRUE
  )

  ## Highlight station specific to the vessel in yellow
  openxlsx::addStyle(
    wb = wb,
    sheet = sheetname,
    style = createStyle(
      fontName = "Arial", fontSize = 10,
      halign = "center", valign = "center",
      border = "TopBottomLeftRight", borderStyle = "thin",
      fgFill = "#FFFF00"),
    rows = which(x = paper_station_log$Vessel == ivessel) + 2,
    cols = 1:ncol(x = paper_station_log),
    gridExpand = TRUE)

  ## Highlight bonus stations in blue
  openxlsx::addStyle(
    wb = wb,
    sheet = sheetname,
    style = createStyle(
      fontName = "Arial", fontSize = 10,
      halign = "center", valign = "center",
      border = "TopBottomLeftRight", borderStyle = "thin",
      fgFill = "#90E0EF"),
    rows = which(x = paper_station_log$Comments == "bonus station:") + 2,
    cols = 1:ncol(x = paper_station_log),
    gridExpand = TRUE)

  openxlsx::addStyle(
    wb = wb,
    sheet = sheetname,
    style = createStyle(
      fontName = "Arial", fontSize = 10,
      halign = "left", valign = "center",
      border = "TopBottomLeftRight", borderStyle = "thin",
      fgFill = "#90E0EF"),
    rows = which(x = paper_station_log$Comments == "bonus station:") + 2,
    cols = ncol(x = paper_station_log),
    gridExpand = TRUE)

  ## Remove borders for the title headers
  openxlsx::addStyle(
    wb = wb,
    sheet = sheetname,
    style = createStyle(fontName = "Arial", fontSize = 10,
                        textDecoration = "bold", wrapText = FALSE,
                        halign = "center", valign = "bottom",
                        borderStyle = "medium", border = "TopBottom"),
    rows = seq(from = 1,
               to = (nrow(x = paper_station_log)*2) + page_break_interval,
               by = page_break_interval + 2),
    cols = 1:ncol(x = paper_station_log),
    gridExpand = TRUE
  )

  ## Remove the top border from the title header
  openxlsx::addStyle(
    wb = wb,
    sheet = sheetname,
    style = createStyle(fontName = "Arial", fontSize = 10,
                        halign = "center",  valign = "bottom",
                        borderStyle = "medium", border = "Bottom",
                        wrapText = FALSE, textDecoration = "bold"),
    rows = seq(from = 1,
               to = (nrow(x = paper_station_log) * 2) + page_break_interval,
               by = page_break_interval + 2),
    cols = 1:ncol(x = paper_station_log),
    gridExpand = TRUE
  )

  ## For AI surveys, highlight new station in green
  if (survey_short == "AI")
    openxlsx::addStyle(
      wb = wb,
      sheet = sheetname,
      style = createStyle(
        fontName = "Arial", fontSize = 10,
        halign = "center", valign = "center",
        border = "TopBottomLeftRight", borderStyle = "thin",
        fgFill = "#84EAB3"),
      rows = which(x = paper_station_log$Comments == "new station:") + 2,
      cols = 1:ncol(x = paper_station_log),
      gridExpand = TRUE)

  if (survey_short == "AI")
    openxlsx::addStyle(
      wb = wb,
      sheet = sheetname,
      style = createStyle(
        fontName = "Arial", fontSize = 10,
        halign = "left", valign = "center",
        border = "TopBottomLeftRight", borderStyle = "thin",
        fgFill = "#84EAB3"),
      rows = which(x = paper_station_log$Comments == "new station:") + 2,
      cols = ncol(x = paper_station_log),
      gridExpand = TRUE)

  openxlsx::addStyle(
    wb = wb,
    sheet = sheetname,
    style = createStyle(
      fontName = "Arial", fontSize = 10,
      halign = "left", valign = "center",
      border = "TopBottomLeftRight", borderStyle = "thin"),
    rows = which(x = paper_station_log$Comments == "Alt. station for") + 2,
    cols = ncol(x = paper_station_log),
    gridExpand = TRUE)

  ##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  ##   Set column widths and row heights. Adjust as needed.
  ##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

  ## Header columns
  openxlsx::setColWidths(wb = wb,
                         sheet = sheetname,
                         cols = 1:ncol(x = paper_station_log),
                         widths = c(10, 10, 10, 10, 10, 30))

  ## Station records
  openxlsx::setRowHeights(wb = wb,
                          sheet = sheetname,
                          rows = 3:(nrow(x = paper_station_log)*2 +
                                      page_break_interval),
                          heights = 25)

  ## Title headers
  openxlsx::setRowHeights(wb = wb,
                          sheet = sheetname,
                          rows = seq(from = 1,
                                     to = nrow(x = paper_station_log)*2 +
                                       page_break_interval,
                                     by = page_break_interval + 2),
                          heights = 25)

  ## Column field headers
  openxlsx::setRowHeights(wb = wb,
                          sheet = sheetname,
                          rows = seq(from = 2,
                                     to = nrow(x = paper_station_log)*2 +
                                       page_break_interval,
                                     by = page_break_interval + 2),
                          heights = 25)

  # Page X of Y in center footer
  setHeaderFooter(wb = wb,
                  sheet = sheetname,
                  footer = c(NA, "Page &[Page] of &[Pages]", NA))

} ## Loop over vessels -- end



##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##   Save workbook
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
openxlsx::saveWorkbook(wb = wb, file = output_path, overwrite = TRUE)
