CREATE TABLE STATION_UPDATE (
    LOG_ID                  NUMBER(10),
    INPUT_DATE              TIMESTAMP(0),
    SURVEY_DEFINITION_ID    NUMBER(38,0),
    DESIGN_YEAR             NUMBER(4,0),
    STATION_TYPE            VARCHAR2(255),
    STATION                 VARCHAR2(255),
    STRATUM                 VARCHAR2(255),
    
    TRAWL_STATUS_CURRENT    NUMBER(10,5),
    TRAWL_STATUS_UPDATE     NUMBER(10,5),
    TRAWL_STATUS_NOTE       VARCHAR2(255),

    -- Primary Key here ensures no duplicates in the stage batch
    CONSTRAINT fk_station_update_id 
        FOREIGN KEY (LOG_ID)
        REFERENCES STATION_EVENT(LOG_ID),
        
    -- Foreign Keys for TRAWL_STATUS_CURRENT and TRAWL_STATUS_UPDATE 
    -- to TRAWLABILITY_CODES.TRAWL_STATUS
    CONSTRAINT FK_STATION_UPDATE_STATUS_CURRENT 
        FOREIGN KEY (TRAWL_STATUS_CURRENT)
        REFERENCES TRAWLABILITY_CODES(TRAWL_STATUS),
    CONSTRAINT FK_STATION_UPDATE_STATUS_UPDATE
        FOREIGN KEY (TRAWL_STATUS_UPDATE)
        REFERENCES TRAWLABILITY_CODES(TRAWL_STATUS)    
);

-------------------------------------------------------------------------------
-- Grant SELECT on tables to PUBLIC
-------------------------------------------------------------------------------
GRANT SELECT ON STATION_EVENT TO PUBLIC;
