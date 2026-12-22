-- Create table STATION_EVENT

-- Create STATION_LOG_STAGE table with LOG_ID auto-generated
CREATE TABLE STATION_EVENT (
    LOG_ID                  NUMBER(10),
    INPUT_DATE              TIMESTAMP(0),
    SURVEY_DEFINITION_ID    NUMBER(38,0),
    DESIGN_YEAR             NUMBER(4,0),
    CRUISE                  NUMBER(6,0),
    VESSEL                  NUMBER(4,0),
    FPC_NAME                VARCHAR2(255),
    LOG_DATE                DATE,
    HAUL                    NUMBER(4,0), -- can be null
    STATION_TYPE            VARCHAR2(255),
    STATION                 VARCHAR2(255),
    STRATUM                 VARCHAR2(255),
    TOW_SUCCESS             VARCHAR2(255), -- can be null

    FPC_NOTE                VARCHAR2(255),

    -- Primary Key here ensures no duplicates in the stage batch
    CONSTRAINT pk_station_event PRIMARY KEY (log_id)
);

-------------------------------------------------------------------------------
-- Grant SELECT on tables to PUBLIC
-------------------------------------------------------------------------------
GRANT SELECT ON STATION_EVENT TO PUBLIC;
