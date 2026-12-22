##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Create a table to store station alternates
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

## Connect to Oracle
# chl <- gapindex::get_connected(conn_type = "DBI", check_access = FALSE)

gapindex::sql_query(channel = chl,
                    query = "
CREATE TABLE STATION_ALTS (
    LOG_ID           NUMBER(10),
    ORIG_STATION_ID  NUMBER,
    ALT_STATION_ID   NUMBER,

	-- Reference Log_id from the station_events table, deletes the record if
	-- the log_id in STATION_EVENTS is deleted
    CONSTRAINT FK_ALTS_LOG_ID
        FOREIGN KEY (LOG_ID)
        REFERENCES STATION_EVENTS(LOG_ID)
        ON DELETE CASCADE,

    -- Reference the station_id values from the station table
	CONSTRAINT FK_ALTS_ORIG_STN
        FOREIGN KEY (ORIG_STATION_ID)
        REFERENCES STATION(STATION_ID),
    CONSTRAINT FK_ALTS_ALT_STN
        FOREIGN KEY (ALT_STATION_ID)
        REFERENCES STATION(STATION_ID)
);
")

## Trigger to prevent modifying
gapindex::sql_query(channel = chl,
                    query = "
CREATE OR REPLACE TRIGGER TRG_NO_UPDATE_STATION_ALTS
BEFORE UPDATE ON STATION_ALTS
FOR EACH ROW
BEGIN
    RAISE_APPLICATION_ERROR(
        -20002,
        'Updates are forbidden on this table. Delete the record and re-insert instead.'
    );
END;
")

## Procedure to decompose alternate stations from station_log_stage
gapindex::sql_query(channel = chl,
                    query = "
CREATE OR REPLACE PROCEDURE UPDATE_STATION_ALTS AS
BEGIN
    INSERT INTO STATION_ALTS (LOG_ID, ORIG_STATION_ID, ALT_STATION_ID)
    SELECT SLS.LOG_ID,
           STATION.STATION_ID AS ORIG_STATION_ID,
           SLS.STATION_ID AS ALT_STATION_ID
    FROM STATION_LOG_STAGE SLS
    JOIN STATION ON (
        STATION.SURVEY_DEFINITION_ID = SLS.SURVEY_DEFINITION_ID
        AND STATION.DESIGN_YEAR = SLS.DESIGN_YEAR
        AND STATION.STATION = SLS.STATION)
    WHERE SLS.STATION_TYPE = 'Alternate';
END UPDATE_STATION_ALTS;
")

## Grant access to station_alts
gapindex::sql_query(channel = chl,
                    query = "GRANT SELECT ON STATION_ALTS TO PUBLIC;")
gapindex::sql_query(channel = chl,
                    query = "GRANT EXECUTE ON UPDATE_STATION_ALTS TO PUBLIC;")
