
CREATE GLOBAL TEMPORARY TABLE STATION_LOG_TEST (
    SURVEY_DEFINITION_ID    NUMBER(38,0),
    DESIGN_YEAR             NUMBER(4,0),
    CRUISE                  NUMBER(6,0),
    VESSEL                  NUMBER(4,0),
    FPC_NAME                VARCHAR2(255),
    LOG_DATE                DATE,
    HAUL                    NUMBER(4,0),
    STATION_TYPE            VARCHAR2(255),
    STATION                 VARCHAR2(255),
    STRATUM                 VARCHAR2(255),
    ALTERNATE               VARCHAR2(255),
    TOW_SUCCESS             VARCHAR2(255),

    THOROUGHLY_SEARCHED     VARCHAR2(255),
    TOO_HARD                VARCHAR2(255),
    TOO_ROLLY               VARCHAR2(255),
    PINNACLES               VARCHAR2(255),
    TOO_STEEP               VARCHAR2(255),
    LEDGES                  VARCHAR2(255),
    SNAGS                   VARCHAR2(255),
    SAND_WAVES              VARCHAR2(255),
    UNNAVIGABLE             VARCHAR2(255),
    UNDERSEA_CABLE          VARCHAR2(255),
    GEAR_CONFLICT           VARCHAR2(255),

    FPC_NOTE                VARCHAR2(255)

) ON COMMIT PRESERVE ROWS; -- Keeps data until you disconnect

