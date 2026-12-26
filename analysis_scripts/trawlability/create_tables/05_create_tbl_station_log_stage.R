##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Create table STATION_LOG_STAGE
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

## Connect to Oracle
# chl <- gapindex::get_connected(conn_type = "DBI", check_access = FALSE)

## Create a sequence that auto-generates LOG_IDs
gapindex::sql_query(channel = chl,
                    query = "
CREATE SEQUENCE SEQ_STATION_LOG_ID
START WITH 1
INCREMENT BY 1;
")

## Create STATION_LOG_STAGE table with LOG_ID auto-generated
gapindex::sql_query(channel = chl,
                    query = "
CREATE TABLE STATION_LOG_STAGE (
    LOG_ID                  NUMBER(10) DEFAULT SEQ_STATION_LOG_ID.NEXTVAL,
    STATION_ID              NUMBER,
    HAUL_ID                 NUMBER(12,0),

    SURVEY_DEFINITION_ID    NUMBER(38,0),
    DESIGN_YEAR             NUMBER(4,0),
    CRUISE                  NUMBER(6,0),
    VESSEL                  NUMBER(4,0),
    FPC_NAME                VARCHAR2(255),
    LOG_DATE                DATE,
    HAUL                    NUMBER(4,0),
    STATION_TYPE            VARCHAR2(255),
    STATION                 VARCHAR2(255),
    STRATUM                 NUMBER,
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

    FPC_NOTE                VARCHAR2(255),
    TRAWL_STATUS_CURRENT    NUMBER(10,5),
    TRAWL_STATUS_UPDATE     NUMBER(10,5),
    TRAWL_STATUS_NOTE       VARCHAR2(255),

    -- Primary Key here ensures no duplicates
    CONSTRAINT pk_station_log_stage PRIMARY KEY (LOG_ID),

    -- Reference the TRAWL_STATUS_CURRENT and TRAWL_STATUS_UPDATE
    -- values in TRAWLABILITY_CODES.TRAWL_STATUS
    CONSTRAINT FK_LOG_STAGE_STATUS_CURRENT
        FOREIGN KEY (TRAWL_STATUS_CURRENT)
        REFERENCES TRAWLABILITY_CODES(TRAWL_STATUS),
    CONSTRAINT FK_LOG_STAGE_STATUS_UPDATE
        FOREIGN KEY (TRAWL_STATUS_UPDATE)
        REFERENCES TRAWLABILITY_CODES(TRAWL_STATUS),

	  -- Reference the station_id values in gap_stations. Note this constraint
	  -- does not guarantee that the inputted station is the correct one.
    CONSTRAINT FK_STAGE_STATION_ID
        FOREIGN KEY (STATION_ID)
        REFERENCES GAP_STATIONS.STATION(STATION_ID)
);
")

## Create the audit table for the STATION_LOG_STAGE table
gapindex::sql_query(channel = chl,
                    query = "
CREATE TABLE AUDIT_STATION_LOG (
    AUDIT_ID                NUMBER GENERATED ALWAYS AS IDENTITY PRIMARY KEY,
	USER_NAME                 VARCHAR2(100) DEFAULT USER,
    OPERATION_TIMESTAMP     TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
    LOG_ID                  NUMBER(10) NOT NULL,
    FIELD_NAME              VARCHAR2(30) NOT NULL,
    OLD_VALUE               VARCHAR2(4000),
    NEW_VALUE               VARCHAR2(4000)
);
")

## Create trigger that write to the AUDIT_STATION_LOG_STAGE when
## STATION_LOG_STAGE is modified
gapindex::sql_query(channel = chl,
                    query = "
CREATE OR REPLACE TRIGGER TRG_AUDIT_STATION_LOG_STAGE
BEFORE UPDATE ON STATION_LOG_STAGE
FOR EACH ROW
DECLARE
    -- Helper procedure to evaluate and log individual column changes
    PROCEDURE log_change(
        p_col_name IN VARCHAR2,
        p_old_val  IN VARCHAR2,
        p_new_val  IN VARCHAR2
    ) IS
    BEGIN
        -- Compare values (accounting for NULLs)
        IF (p_old_val IS NULL AND p_new_val IS NOT NULL) OR
           (p_old_val IS NOT NULL AND p_new_val IS NULL) OR
           (p_old_val <> p_new_val)
        THEN
            INSERT INTO AUDIT_STATION_LOG (
                LOG_ID,
                FIELD_NAME,
                OLD_VALUE,
                NEW_VALUE,
                USER_NAME,
                OPERATION_TIMESTAMP
            ) VALUES (
                :OLD.LOG_ID,
                UPPER(p_col_name),
                p_old_val,
                p_new_val,
                COALESCE(SYS_CONTEXT('USERENV', 'PROXY_USER'), USER),
                CURRENT_TIMESTAMP
            );
        END IF;
    END log_change;

BEGIN
    -- Call helper procedure for each field (converting numbers/dates to VARCHAR2)
    log_change('SURVEY_DEFINITION_ID',  TO_CHAR(:OLD.SURVEY_DEFINITION_ID),              TO_CHAR(:NEW.SURVEY_DEFINITION_ID));
    log_change('DESIGN_YEAR',           TO_CHAR(:OLD.DESIGN_YEAR),                       TO_CHAR(:NEW.DESIGN_YEAR));
    log_change('CRUISE',                TO_CHAR(:OLD.CRUISE),                            TO_CHAR(:NEW.CRUISE));
    log_change('VESSEL',                TO_CHAR(:OLD.VESSEL),                            TO_CHAR(:NEW.VESSEL));
    log_change('FPC_NAME',              :OLD.FPC_NAME,                                   :NEW.FPC_NAME);
    log_change('LOG_DATE',              TO_CHAR(:OLD.LOG_DATE, 'YYYY-MM-DD HH24:MI:SS'), TO_CHAR(:NEW.LOG_DATE, 'YYYY-MM-DD HH24:MI:SS'));
    log_change('HAUL',                  TO_CHAR(:OLD.HAUL),                              TO_CHAR(:NEW.HAUL));
    log_change('STATION_TYPE',          :OLD.STATION_TYPE,                               :NEW.STATION_TYPE);
    log_change('STATION',               :OLD.STATION,                                    :NEW.STATION);
    log_change('STRATUM',               :OLD.STRATUM,                                    :NEW.STRATUM);
    log_change('ALTERNATE',             :OLD.ALTERNATE,                                  :NEW.ALTERNATE);
    log_change('TOW_SUCCESS',           :OLD.TOW_SUCCESS,                                :NEW.TOW_SUCCESS);

    log_change('THOROUGHLY_SEARCHED',   :OLD.THOROUGHLY_SEARCHED,                        :NEW.THOROUGHLY_SEARCHED);
    log_change('TOO_HARD',              :OLD.TOO_HARD,                                   :NEW.TOO_HARD);
    log_change('TOO_ROLLY',             :OLD.TOO_ROLLY,                                  :NEW.TOO_ROLLY);
    log_change('PINNACLES',             :OLD.PINNACLES,                                  :NEW.PINNACLES);
    log_change('TOO_STEEP',             :OLD.TOO_STEEP,                                  :NEW.TOO_STEEP);
    log_change('LEDGES',                :OLD.LEDGES,                                     :NEW.LEDGES);
    log_change('SNAGS',                 :OLD.SNAGS,                                      :NEW.SNAGS);
    log_change('SAND_WAVES',            :OLD.SAND_WAVES,                                 :NEW.SAND_WAVES);
    log_change('UNNAVIGABLE',           :OLD.UNNAVIGABLE,                                :NEW.UNNAVIGABLE);
    log_change('UNDERSEA_CABLE',        :OLD.UNDERSEA_CABLE,                             :NEW.UNDERSEA_CABLE);
    log_change('GEAR_CONFLICT',         :OLD.GEAR_CONFLICT,                              :NEW.GEAR_CONFLICT);

    -- Notes & Status
    log_change('FPC_NOTE',              :OLD.FPC_NOTE,                                   :NEW.FPC_NOTE);
    log_change('TRAWL_STATUS_CURRENT',  TO_CHAR(:OLD.TRAWL_STATUS_CURRENT),              TO_CHAR(:NEW.TRAWL_STATUS_CURRENT));
    log_change('TRAWL_STATUS_UPDATE',   TO_CHAR(:OLD.TRAWL_STATUS_UPDATE),               TO_CHAR(:NEW.TRAWL_STATUS_UPDATE));
    log_change('TRAWL_STATUS_NOTE',     :OLD.TRAWL_STATUS_NOTE,                          :NEW.TRAWL_STATUS_NOTE);
END;
")

## Procedure to autofill trawlability status to help with initial T/UT
gapindex::sql_query(channel = chl,
                    query = "
CREATE OR REPLACE PROCEDURE AUTO_UPDATE_TRAWL_STATUS (
    p_survey_id   IN NUMBER,
    p_design_year IN NUMBER
)
AUTHID CURRENT_USER
AS
    v_step        VARCHAR2(100);
    v_exists      NUMBER;
    v_null_count  NUMBER := 0;

BEGIN

    -- STEP 0: Validation Check
    v_step := 'Validating Input Parameters';

    SELECT COUNT(*)
    INTO v_exists
    FROM STATION
    WHERE SURVEY_DEFINITION_ID = p_survey_id
      AND DESIGN_YEAR = p_design_year
      AND ROWNUM = 1;

    IF v_exists = 0 THEN
       RAISE_APPLICATION_ERROR(-20001,
           'Combination of p_survey_id (' || p_survey_id || ') and ' ||
           'p_design_year (' || p_design_year || ') does not exist in ' ||
           'the STATION table. Make sure you input the correct ' ||
           'DESIGN_YEAR (See GAP_PRODUCTS.SURVEY_DESIGN).');
    END IF;

    -- STEP 1: Set TRAWL_STATUS_CURRENT from STATION
    v_step := 'Merge STATION into STATION_LOG_STAGE';
    MERGE INTO STATION_LOG_STAGE target
    USING (
        SELECT DESIGN_YEAR, STATION, TRAWL_STATUS, STATION_ID
        FROM STATION
        WHERE SURVEY_DEFINITION_ID = p_survey_id
          AND DESIGN_YEAR = p_design_year
    ) source
    ON (COALESCE(target.ALTERNATE, target.STATION) = source.STATION)
    WHEN MATCHED THEN
        UPDATE SET
            target.TRAWL_STATUS_CURRENT = source.TRAWL_STATUS,
            target.DESIGN_YEAR = p_design_year,
            target.STATION_ID = source.STATION_ID;

    -- STEP 2: Set HAUL_ID from RACE_DATA (Dynamic SQL to bypass compile check)
    v_step := 'Merge RACE_DATA into STATION_LOG_STAGE';
    EXECUTE IMMEDIATE '
        MERGE INTO STATION_LOG_STAGE target
        USING (
            SELECT h.haul_id, h.haul, c.cruise, c.vessel_id
            FROM RACE_DATA.HAULS h
            JOIN RACE_DATA.CRUISES c ON h.cruise_id = c.cruise_id
        ) source
        ON (
            TARGET.CRUISE = SOURCE.CRUISE
            AND TARGET.VESSEL = SOURCE.VESSEL_ID
            AND TARGET.HAUL = SOURCE.HAUL
        )
        WHEN MATCHED THEN
            UPDATE SET target.HAUL_ID = source.HAUL_ID';

    -- STEP 3: Update stations with good tow as trawlable
    v_step := 'Updating Trawlable Stations';
    UPDATE STATION_LOG_STAGE
    SET TRAWL_STATUS_UPDATE = 1,
        TRAWL_STATUS_NOTE = 'TRAWL_STATUS should be converted to 1.0 ' ||
                            '(if not already) due to successful tow.'
    WHERE TOW_SUCCESS = 'YES';

    DBMS_OUTPUT.PUT_LINE('Setting TRAWL_STATUS_UPDATE -> 1 for ' ||
                         SQL%ROWCOUNT || ' station(s) with good tows');

    -- STEP 4: UT Search Update
    v_step := 'Updating UT Stations';
    UPDATE STATION_LOG_STAGE
    SET TRAWL_STATUS_UPDATE = -1,
        TRAWL_STATUS_NOTE = 'Station fully searched by Vessel ID ' ||
                            VESSEL || ' in ' || FLOOR(CRUISE/100) || '. Chief Scientist: ' ||
                            FPC_NAME || '.'
    WHERE THOROUGHLY_SEARCHED = 'YES';

    DBMS_OUTPUT.PUT_LINE('Setting TRAWL_STATUS_UPDATE -> -1 for ' ||
                         SQL%ROWCOUNT || ' station(s) that were fully searched');

    -- STEP 5: Ignore bad tows with no net damage (Dynamic SQL to bypass compile check)
    v_step := 'Searching for Bad Tows Without Net Damage';
    EXECUTE IMMEDIATE '
        MERGE INTO STATION_LOG_STAGE target
        USING (
            SELECT PERFORMANCE, STATIONID, STRATUM, CRUISE, VESSEL, HAUL
            FROM RACEBASE.HAUL
            WHERE CEIL(PERFORMANCE) <> -2
        ) source
        ON (
            COALESCE(target.ALTERNATE, target.STATION) = source.STATIONID AND
            target.CRUISE  = source.CRUISE  AND
            target.VESSEL  = source.VESSEL  AND
            target.HAUL    = source.HAUL
        )
        WHEN MATCHED THEN
            UPDATE SET target.TRAWL_STATUS_UPDATE = target.TRAWL_STATUS_CURRENT,
                       target.TRAWL_STATUS_NOTE = ''Bad tow but no net damage. TRAWL_STATUS remains unchanged.''
            WHERE target.TOW_SUCCESS = ''NO''
              AND target.THOROUGHLY_SEARCHED = ''NO''';

    -- STEP 6: Final Validation - Check for NULL TRAWL_STATUS_UPDATE
    v_step := 'Checking Remaining Stations in the STATION_LOG_STAGE';

    SELECT COUNT(*)
    INTO v_null_count
    FROM STATION_LOG_STAGE
    WHERE TRAWL_STATUS_UPDATE IS NULL;

    DBMS_OUTPUT.PUT_LINE('Final Check: ' || v_null_count || ' record(s) ' ||
                         'still NULL. Please manually update these.');

    IF v_null_count > 0 THEN
        DBMS_OUTPUT.PUT_LINE('WARNING: Some records missed by logic.');
    END IF;

    COMMIT;
    DBMS_OUTPUT.PUT_LINE('Procedure completed successfully.');

EXCEPTION
    WHEN OTHERS THEN
        ROLLBACK;
        DBMS_OUTPUT.PUT_LINE('FATAL ERROR while ' || v_step);
        DBMS_OUTPUT.PUT_LINE('Error Message: ' || SQLERRM);
        DBMS_OUTPUT.PUT_LINE(DBMS_UTILITY.FORMAT_ERROR_BACKTRACE);
        RAISE;
END AUTO_UPDATE_TRAWL_STATUS;
")

## Procedure to update station_stage table after station_log_stage is finalized
gapindex::sql_query(channel = chl,
                    query = "
CREATE OR REPLACE PROCEDURE UPDATE_STATION_STAGE AS
BEGIN
EXECUTE IMMEDIATE 'TRUNCATE TABLE STATION_STAGE';
INSERT INTO STATION_STAGE (
    STATION_ID,
    SURVEY_DEFINITION_ID,
    DESIGN_YEAR,
    GRID,
    STRATUM,
    STATION,
    TRAWL_STATUS_CURRENT,
    TRAWL_STATUS_UPDATE,
    FPC_NAME,
    FPC_NOTE,
    TRAWL_STATUS_NOTE
)
SELECT
    STATION.STATION_ID,
    SLS.SURVEY_DEFINITION_ID,
    SLS.DESIGN_YEAR,
    STATION.GRID,
    SLS.STRATUM,
    COALESCE(SLS.ALTERNATE, SLS.STATION),
    SLS.TRAWL_STATUS_CURRENT,
    SLS.TRAWL_STATUS_UPDATE,
    SLS.FPC_NAME,
    SLS.FPC_NOTE,
    SLS.TRAWL_STATUS_NOTE
FROM STATION_LOG_STAGE SLS
JOIN STATION
  ON  SLS.SURVEY_DEFINITION_ID = STATION.SURVEY_DEFINITION_ID
  AND SLS.DESIGN_YEAR          = STATION.DESIGN_YEAR
  AND SLS.STRATUM              = STATION.STRATUM
  AND STATION.STATION          = COALESCE(SLS.ALTERNATE, SLS.STATION)
WHERE SLS.TRAWL_STATUS_CURRENT <> SLS.TRAWL_STATUS_UPDATE;
END;
")

## Grant SELECT on tables to PUBLIC
gapindex::sql_query(channel = chl,
                    query = "GRANT SELECT ON STATION_LOG_STAGE TO PUBLIC;")
gapindex::sql_query(channel = chl,
                    query = "GRANT SELECT ON AUDIT_STATION_LOG TO PUBLIC;")
gapindex::sql_query(channel = chl,
                    query = "GRANT EXECUTE ON UPDATE_STATION_STAGE TO PUBLIC;")
gapindex::sql_query(channel = chl,
                    query = "GRANT EXECUTE ON AUTO_UPDATE_TRAWL_STATUS TO PUBLIC;")

