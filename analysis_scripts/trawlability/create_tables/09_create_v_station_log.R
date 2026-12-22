##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Create views that puts the station log back together for viewing
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

## Connect to Oracle
# chl <- gapindex::get_connected(conn_type = "DBI", check_access = FALSE)

## Creates both views
## Creates both views
plsql_block <- r"(
DECLARE
    v_columns CLOB;
    v_sql     CLOB;
BEGIN
    -- 1. Gather the reasons formatted for the wide PIVOT clause
    SELECT LISTAGG('''' || ut_reason || ''' AS "' || ut_reason || '"', ', ')
           WITHIN GROUP (ORDER BY ut_reason)
    INTO v_columns
    FROM ut_search_codes;

    v_sql := q'[
        CREATE OR REPLACE VIEW V_UT_SEARCHED_STNS AS
        SELECT * FROM (
            SELECT
                sus.LOG_ID,
                sus.UT_REASON,
                'YES' AS has_reason,
                STATION.SURVEY_DEFINITION_ID,
                EXTRACT(YEAR FROM LOG_DATE) AS YEAR,
                STATION.DESIGN_YEAR,
                STATION.STATION,
                se.LOG_DATE,
                se.STATION_TYPE,
                se.FPC_NAME,
                se.FPC_NOTE
            FROM station_ut_search sus
            JOIN STATION_EVENTS se ON sus.LOG_ID = se.LOG_ID
            JOIN STATION ON STATION.STATION_ID = se.STATION_ID
        )
        PIVOT (
            MAX(has_reason) FOR ut_reason IN (]' || v_columns || q'[)
        )
    ]';

    EXECUTE IMMEDIATE v_sql;

    -- 2. Create V_STATION_LOG view
    v_sql := q'[
        CREATE OR REPLACE VIEW V_STATION_LOG AS
        SELECT
            se.LOG_ID,
            se.LOG_DATE,
            FLOOR(HAUL.CRUISE / 100) AS YEAR,
            station.SURVEY_DEFINITION_ID,
            station.DESIGN_YEAR,
            HAUL.CRUISE,
            HAUL.VESSEL,
            HAUL.HAUL,
            se.STATION_TYPE,
            COALESCE(orig_station.STATION, HAUL.STATIONID) AS STATION,
            CASE
                WHEN se.STATION_TYPE = 'Alternate' THEN HAUL.STATIONID
            END AS ALTERNATE,
            HAUL.STRATUM,
            se.TOW_SUCCESS,
            se.FPC_NAME,
            se.FPC_NOTE
        FROM STATION_EVENTS se
        LEFT JOIN RACEBASE.HAUL HAUL
            ON se.HAUL_ID = -HAUL.HAULJOIN
        LEFT JOIN STATION
            ON STATION.STATION_ID = se.STATION_ID
        LEFT JOIN STATION_ALTS sa
            ON se.LOG_ID = sa.LOG_ID
        LEFT JOIN STATION orig_station
            ON orig_station.STATION_ID = sa.ORIG_STATION_ID
            AND se.STATION_TYPE = 'Alternate'
        WHERE se.STATION_TYPE <> 'UT Search'
    ]';

    EXECUTE IMMEDIATE v_sql;
END;
)"


# Strip carriage returns (\r) and leading/trailing whitespace before sending to Oracle
plsql_clean <- trimws(gsub("\r", "", plsql_block))

gapindex::sql_query(channel = chl, query = plsql_clean)

## Grant view to public
gapindex::sql_query(channel = chl,
                    query = "GRANT SELECT ON V_STATION_LOG TO PUBLIC;")
gapindex::sql_query(channel = chl,
                    query = "GRANT SELECT ON V_UT_SEARCHED_STNS TO PUBLIC;")
