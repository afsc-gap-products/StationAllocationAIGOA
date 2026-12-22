-------------------------------------------------------------------------------
-- Create STATION_ALTS table
-------------------------------------------------------------------------------
CREATE TABLE STATION_ALT (
    LOG_ID       NUMBER(10),
    ALT_STATION  VARCHAR2(255 BYTE),
    
    CONSTRAINT fk_station_alt_id 
        FOREIGN KEY (LOG_ID)
        REFERENCES STATION_EVENT(LOG_ID)
);

-------------------------------------------------------------------------------
-- Grant SELECT on tables to PUBLIC
-------------------------------------------------------------------------------
GRANT SELECT ON STATION_ALT TO PUBLIC; 
