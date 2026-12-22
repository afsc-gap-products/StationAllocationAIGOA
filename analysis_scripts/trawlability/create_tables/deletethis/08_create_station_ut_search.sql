-------------------------------------------------------------------------------
-- Create STATION_UT_SEARCH table
-------------------------------------------------------------------------------
CREATE TABLE STATION_UT_SEARCH (
    LOG_ID NUMBER(10),
    UT_REASON VARCHAR2(255 BYTE),
    -- Define the Foreign Keys
    CONSTRAINT fk_primary_log
        FOREIGN KEY (LOG_ID)
        REFERENCES STATION_EVENT(LOG_ID),
    CONSTRAINT fk_ut_reason
        FOREIGN KEY (UT_REASON)
        REFERENCES UT_SEARCH_CODES(UT_REASON),
    CONSTRAINT UNQ_UT_SEARCH UNIQUE (LOG_ID, UT_REASON)
);

-------------------------------------------------------------------------------
-- Grant SELECT on tables to PUBLIC
-------------------------------------------------------------------------------
GRANT SELECT ON STATION_UT_SEARCH       TO PUBLIC;
