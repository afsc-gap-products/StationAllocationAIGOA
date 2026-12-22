##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Create station allocation
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

## Connect to Oracle
# chl <- gapindex::get_connected(conn_type = "DBI", check_access = FALSE)

## Create STATION_ALLOCATION table
gapindex::sql_query(channel = chl,
                    query = "
CREATE TABLE STATION_ALLOCATION (
    RECORD_ID              NUMBER GENERATED ALWAYS AS IDENTITY,
    SURVEY_DEFINITION_ID   NUMBER(38,0) NOT NULL,
    YEAR                   NUMBER(10,0) NOT NULL,
    GRID                   VARCHAR2(255),
    STRATUM                NUMBER(10,0) NOT NULL,
    STATION                VARCHAR2(255),
    VESSEL                 NUMBER(4,0),
    STATION_TYPE           VARCHAR2(20) NOT NULL,

    -- Named primary key constraint on RECORD_ID
    CONSTRAINT PK_STATION_ALLOCATION PRIMARY KEY (RECORD_ID),

    -- Constraint to check for valid STATION_TYPE values
    CONSTRAINT CHK_STATION_TYPE CHECK (STATION_TYPE IN ('new', 'assigned', 'bonus'))
);
")

## Create AUDIT_STATION_ALLOCATION table
gapindex::sql_query(channel = chl,
                    query = "
CREATE TABLE AUDIT_STATION_ALLOCATION (
  OPERATION_TYPE       VARCHAR2(10),
  OPERATION_TIMESTAMP  TIMESTAMP,
  USER_NAME            VARCHAR2(100),
  RECORD_ID            NUMBER,
  SURVEY_DEFINITION_ID NUMBER(38,0),
  YEAR                 NUMBER(10,0),
  GRID                 VARCHAR2(255),
  STRATUM              NUMBER(10,0),
  STATION              VARCHAR2(255),
  VESSEL               NUMBER(4,0),
  STATION_TYPE         VARCHAR2(20)
);
")

## Create Triggers on STATION_ALLOCATION to AUDIT_STATION_ALLOCATION
gapindex::sql_query(channel = chl,
                    query = "
create or replace TRIGGER AUDIT_STATION_ALLOCATION
AFTER INSERT OR DELETE ON STATION_ALLOCATION
FOR EACH ROW
DECLARE
 v_op_type VARCHAR2(10);
 v_record_id STATION_ALLOCATION.RECORD_ID%TYPE;
 v_survey_id STATION_ALLOCATION.SURVEY_DEFINITION_ID%TYPE;
 v_year STATION_ALLOCATION.YEAR%TYPE;
 v_vessel STATION_ALLOCATION.VESSEL%TYPE;
 v_grid STATION_ALLOCATION.GRID%TYPE;
 v_stratum STATION_ALLOCATION.STRATUM%TYPE;
 v_station STATION_ALLOCATION.STATION%TYPE;
 v_stntype STATION_ALLOCATION.STATION_TYPE%TYPE;
BEGIN
 -- 1. Determine Operation and assign ID values
 IF INSERTING THEN
 v_op_type := 'INSERT';
 v_record_id := :NEW.RECORD_ID;
 v_survey_id := :NEW.SURVEY_DEFINITION_ID;
 v_year := :NEW.YEAR;
 v_vessel := :NEW.VESSEL;
 v_grid := :NEW.GRID;
 v_stratum := :NEW.STRATUM;
 v_station := :NEW.STATION;
 v_stntype := :NEW.STATION_TYPE;
 ELSE -- DELETING
 v_op_type := 'DELETE';
 v_record_id := :OLD.RECORD_ID;
 v_survey_id := :OLD.SURVEY_DEFINITION_ID;
 v_year := :OLD.YEAR;
 v_vessel := :OLD.VESSEL;
 v_grid := :OLD.GRID;
 v_stratum := :OLD.STRATUM;
 v_station := :OLD.STATION;
 v_stntype := :OLD.STATION_TYPE;
 END IF;

 -- 2. Clean, streamlined Insert
 INSERT INTO AUDIT_STATION_ALLOCATION (
 OPERATION_TYPE,
 OPERATION_TIMESTAMP,
 USER_NAME,
 RECORD_ID,
 SURVEY_DEFINITION_ID,
 YEAR,
 VESSEL,
 GRID,
 STRATUM,
 STATION,
 STATION_TYPE
 )
 VALUES (
 v_op_type,
 SYSTIMESTAMP,
 USER,
 v_record_id,
 v_survey_id,
 v_year,
 v_vessel,
 v_grid,
 v_stratum,
 v_station,
 v_stntype
 );
END;

")

## Prevent updates on records
gapindex::sql_query(channel = chl,
                    query = "
CREATE OR REPLACE TRIGGER AUDIT_STATION_ALLOCATION_UPDATES
BEFORE UPDATE ON STATION_ALLOCATION
FOR EACH ROW
BEGIN
   -- This stops the update and sends a custom error message
   RAISE_APPLICATION_ERROR(-20001, 'Updates are not allowed on this table, only insertions and deletions.');
END;
")

## Grant public select
gapindex::sql_query(channel = chl,
                    query = "GRANT SELECT ON STATION_ALLOCATION TO PUBLIC;")
gapindex::sql_query(channel = chl,
                    query = "GRANT SELECT ON AUDIT_STATION_ALLOCATION TO PUBLIC;")
