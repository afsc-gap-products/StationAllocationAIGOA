##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Create table to store searched station for untrawlability
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

## Connect to Oracle
# chl <- gapindex::get_connected(conn_type = "DBI", check_access = FALSE)

gapindex::sql_query(channel = chl,
                    query = "
CREATE TABLE STATION_UT_SEARCH (
    LOG_ID    NUMBER(10) NOT NULL,
    UT_REASON VARCHAR2(255) NOT NULL,

    -- FK reference to STATION_EVENTS, deletes records if the parent record in
    -- STATION_EVENTS is deleted
   CONSTRAINT fk_ut_search_log_id FOREIGN KEY (LOG_ID)
     REFERENCES STATION_EVENTS(LOG_ID)
     ON DELETE CASCADE,

	-- FK reference UT_REASON values in UT_SEARCH_CODES
	CONSTRAINT FK_UT_SEARCH_UT_REASON
		FOREIGN KEY (UT_REASON)
        REFERENCES UT_SEARCH_CODES(UT_REASON)
);
")

## Trigger to prevent modifying records
gapindex::sql_query(channel = chl,
                    query = "
CREATE OR REPLACE TRIGGER TRG_NO_UPDATE_STATION_UT_SEARCH
BEFORE UPDATE ON STATION_UT_SEARCH
FOR EACH ROW
BEGIN
    RAISE_APPLICATION_ERROR(
        -20002,
        'Updates are forbidden on this table. Delete the record and re-insert instead.'
    );
END;
")

## Procedure to decompose UT searched stations from station_log_stage
gapindex::sql_query(channel = chl,
                    query = "
CREATE OR REPLACE PROCEDURE UPDATE_STATION_UT_SEARCH AS
BEGIN
INSERT INTO STATION_UT_SEARCH (LOG_ID, UT_REASON)
SELECT LOG_ID, UT_REASON
FROM STATION_LOG_STAGE
UNPIVOT (
    FLAG_VALUE FOR UT_REASON IN (
        TOO_HARD            AS 'TOO_HARD',
        TOO_ROLLY           AS 'TOO_ROLLY',
        PINNACLES           AS 'PINNACLES',
        TOO_STEEP           AS 'TOO_STEEP',
        LEDGES              AS 'LEDGES',
        SNAGS               AS 'SNAGS',
        SAND_WAVES          AS 'SAND_WAVES',
        UNNAVIGABLE         AS 'UNNAVIGABLE',
        UNDERSEA_CABLE      AS 'UNDERSEA_CABLE',
        GEAR_CONFLICT       AS 'GEAR_CONFLICT'
    )
)
WHERE FLAG_VALUE IN ('YES', 'TRUE', '1');
END UPDATE_STATION_UT_SEARCH;

")

## Grant select to tables
gapindex::sql_query(channel = chl,
                    query = "GRANT SELECT ON STATION_UT_SEARCH TO PUBLIC;")

gapindex::sql_query(channel = chl,
                    query = "GRANT EXECUTE ON UPDATE_STATION_UT_SEARCH TO PUBLIC;")
