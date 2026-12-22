-----------------------------------------------------------------
-- Updating AI/GOA station trawlability status designations
-- To be used for surveys from 2025-on
-- Follow these steps
-----------------------------------------------------------------
-- 1) Upload station logs to STATION_LOG_STAGE
-- 2) Query any discrepancies
-- SELECT * FROM GAP_STATIONS.STATION_LOG_STAGE WHERE HAUL_ID IS NULL AND STATION_TYPE <> 'UT Search';

-- 3) Execute automatic updating of the stations in the
--    STATION_LOG_STAGE.
--    Change the p_survey_id and p_design_year depending on the survey
--    GOA: p_survey_id => 47, p_design_year => 2025
--    AI : p_survey_id => 52, p_design_year => 1991
--
--    This procedure:
--- a) Turns stations with a good tow as trawlable (TRAWL_STATUS -> 1).
--- b) Turns stations searched and deemed not trawlable as untrawlable
---    (TRAWL_STATUS -> -1.1).
--- c) Does not change TRAWL_STATUS for stations with bad tows but no 
---    net damage, e.g., strong currents, poor bottom contact, whales,
---    crab pots
--
--    If in SQL Developer make sure you can see the output
--    (View -> Dbms Ouput)
-- EXEC AUTO_UPDATE_TRAWL_STATUS(p_survey_id => 47, p_design_year => 2025);
--EXEC AUTO_UPDATE_TRAWL_STATUS(p_survey_id => 52, p_design_year => 1991);

-- Correct any station data that is inconsistent with what is in racebase. In 
-- the future, this should be an inseason check run regularly. 

SELECT 
    HAUL_ID,
    STATION_LOG_STAGE.LOG_ID,
    STATION_LOG_STAGE.STATION_ID,
    STATION_LOG_STAGE.SURVEY_DEFINITION_ID,
    STATION_LOG_STAGE.DESIGN_YEAR,
    STATION_LOG_STAGE.CRUISE,
    STATION_LOG_STAGE.VESSEL,
    STATION_LOG_STAGE.FPC_NAME,
    STATION_LOG_STAGE.LOG_DATE,
    STATION_LOG_STAGE.HAUL,
    STATION_LOG_STAGE.STATION_TYPE,
    COALESCE(STATION_LOG_STAGE.ALTERNATE, STATION_LOG_STAGE.STATION) LOGGED_STN,
    RACE_DATA.HAULS.STATION RACEDATA_STN,
    STATION_LOG_STAGE.STRATUM LOGGED_STRATUM,
    RACE_DATA.HAULS.STRATUM RACEDATA_STRATUM,
    STATION_LOG_STAGE.TOW_SUCCESS,
    RACE_DATA.HAULS.PERFORMANCE,
    STATION_LOG_STAGE.FPC_NOTE
FROM 
    STATION_LOG_STAGE
JOIN 
    RACE_DATA.HAULS USING (HAUL_ID)
WHERE (
RACE_DATA.HAULS.STATION <> COALESCE(STATION_LOG_STAGE.ALTERNATE, STATION_LOG_STAGE.STATION)
OR RACE_DATA.HAULS.STRATUM <> STATION_LOG_STAGE.STRATUM
OR (CASE WHEN RACE_DATA.HAULS.PERFORMANCE >= 0 THEN 'YES' ELSE 'NO' END) <> STATION_LOG_STAGE.TOW_SUCCESS
);

SELECT * FROM GAP_STATIONS.STATION_LOG_STAGE WHERE HAUL_ID IS NULL AND STATION_TYPE <> 'UT Search';

-- 4) Manually update TRAWL_STATUS for any remaining stations.
--    The following query checks whether you have unresolved records.
SELECT * FROM STATION_LOG_STAGE WHERE TRAWL_STATUS_UPDATE IS NULL;

-- 
EXEC UPDATE_STATION_EVENTS;
EXEC UPDATE_STATION_ALTS;
EXEC UPDATE_STATION_UT_SEARCH;

EXEC UPDATE_STATION_STAGE;

-- When you're ready to merge the station data, use UPDATE_STATION
EXEC UPDATE_STATION;

-- 8) Check AUDIT_STATION that stations were updated
SELECT * FROM AUDIT_STATION ORDER BY OPERATION_TIMESTAMP DESC;

-- Truncate Stage tables
TRUNCATE TABLE STATION_LOG_STAGE;