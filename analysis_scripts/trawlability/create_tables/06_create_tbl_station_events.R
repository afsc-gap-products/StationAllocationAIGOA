##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Create the first of three decomposed normalized station log tables:
##  STATION_EVENTS contains the haul_id of the station, station type,
##  other haul-level attributes, and the updated trawl status, along with
##  notes left by the FPC of the station and the person who confirmed the
##  updated trawl status.
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

## Connect to Oracle
# chl <- gapindex::get_connected(conn_type = "DBI", check_access = FALSE)

## Create STATION_EVENTS table
gapindex::sql_query(channel = chl,
                    query = "
CREATE TABLE STATION_EVENTS (
    LOG_ID                  NUMBER(10),
    STATION_ID              NUMBER,
    HAUL_ID                 NUMBER(12,0),
    LOG_DATE                DATE,
    STATION_TYPE            VARCHAR2(255),
    FPC_NAME                VARCHAR2(255),
    TOW_SUCCESS             VARCHAR2(255),
    FPC_NOTE                VARCHAR2(255),
    TRAWL_STATUS_CURRENT    NUMBER(10,5),
    TRAWL_STATUS_UPDATE     NUMBER(10,5),
    TRAWL_STATUS_NOTE       VARCHAR2(255),

    -- Primary key constraint on log_id
    CONSTRAINT pk_station_events PRIMARY KEY (log_id),
    CONSTRAINT fk_station_events_stn
        FOREIGN KEY (STATION_ID)
        REFERENCES STATION(STATION_ID),
    CONSTRAINT FK_STATION_EVENTS_TRAWL_CURR
        FOREIGN KEY (TRAWL_STATUS_CURRENT)
        REFERENCES TRAWLABILITY_CODES(TRAWL_STATUS),
    CONSTRAINT FK_STATION_EVENTS_TRAWL_UPDATE
        FOREIGN KEY (TRAWL_STATUS_UPDATE)
        REFERENCES TRAWLABILITY_CODES(TRAWL_STATUS),
    CONSTRAINT FK_STATION_EVENTS_STN_TYPE
        FOREIGN KEY (STATION_TYPE)
        REFERENCES STATION_TYPE_CODES(STATION_TYPE)

);
")

## Create unique index on the table. An index is a separate, sorted lookup
## structure that the database maintains alongside your table to find rows
## quickly—just like the alphabetical index at the back of a textbook.
gapindex::sql_query(channel = chl,
                    query = "
CREATE UNIQUE INDEX uk_station_events_nullsafe
ON STATION_EVENTS (
    -- In the NVL(column, fallback_value) function, '~' and -1 are dummy
    -- values used to temporarily replace NULL inside the index so Oracle
    -- can compare two rows properly.
    NVL(STATION_ID, '~'),
    NVL(HAUL_ID, -1),
    NVL(LOG_DATE, DATE '1900-01-01'),
    NVL(STATION_TYPE, '~')
);
")

gapindex::sql_query(channel = chl,
                    query = "
CREATE OR REPLACE TRIGGER TRG_NO_UPDATE_STATION_EVENTS
BEFORE UPDATE ON STATION_EVENTS
FOR EACH ROW
BEGIN
    RAISE_APPLICATION_ERROR(
        -20002,
        'Updates are forbidden on this table. Delete the record and re-insert instead.'
    );
END;
")

## Procedure to decompose station events metadata from station_log_stage.
gapindex::sql_query(channel = chl,
                    query = "
CREATE OR REPLACE PROCEDURE UPDATE_STATION_EVENTS AS
BEGIN
    INSERT INTO STATION_EVENTS(
        LOG_ID, HAUL_ID, STATION_ID,
        STATION_TYPE, LOG_DATE, TOW_SUCCESS,
        FPC_NAME, FPC_NOTE,
        TRAWL_STATUS_CURRENT, TRAWL_STATUS_UPDATE, TRAWL_STATUS_NOTE
   )

   SELECT
        LOG_ID, HAUL_ID, STATION_ID,
        STATION_TYPE, LOG_DATE, TOW_SUCCESS,
        FPC_NAME, FPC_NOTE,
        TRAWL_STATUS_CURRENT, TRAWL_STATUS_UPDATE, TRAWL_STATUS_NOTE
   FROM STATION_LOG_STAGE;

END UPDATE_STATION_EVENTS;
")

gapindex::sql_query(channel = chl,
                    query = "GRANT SELECT ON STATION_EVENTS TO PUBLIC;")
gapindex::sql_query(channel = chl,
                    query = "GRANT EXECUTE ON UPDATE_STATION_EVENTS TO PUBLIC;")
