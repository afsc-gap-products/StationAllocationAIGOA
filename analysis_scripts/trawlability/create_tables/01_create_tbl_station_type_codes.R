##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Create Tables: STATION_TYPE_CODES, AUDIT_STATION_TYPE_CODES
##  Create Trigger that outputs to AUDIT_STATION_TYPE_CODES when
##  TRAWLABILITY_CODES is modified.
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

## Connect to Oracle
# chl <- gapindex::get_connected(conn_type = "DBI", check_access = FALSE)

## Create STATION_TYPE_CODES table
gapindex::sql_query(channel = chl,
                    query = "
  CREATE TABLE STATION_TYPE_CODES (
    STATION_TYPE VARCHAR2(255 BYTE) CONSTRAINT PK_STATION_TYPE PRIMARY KEY,
    DESCRIPTION  VARCHAR2(255 BYTE)
  );"
)

## Create Audit table for STATION_TYPE_CODES
gapindex::sql_query(channel = chl,
                    query = "
  CREATE TABLE AUDIT_STATION_TYPE_CODES (
    AUDIT_ID            NUMBER GENERATED ALWAYS AS IDENTITY PRIMARY KEY,
    OPERATION_TYPE      VARCHAR2(10),
    OPERATION_TIMESTAMP TIMESTAMP,
    USER_NAME           VARCHAR2(100),
    STATION_TYPE        VARCHAR2(255 BYTE),
    DESCRIPTION_CURRENT VARCHAR2(255 BYTE),
    DESCRIPTION_UPDATE  VARCHAR2(255 BYTE)
  );"
)

## Create Trigger for STATION_TYPE_CODES to output to AUDIT_STATION_TYPE_CODES
gapindex::sql_query(channel = chl,
                    query = "
CREATE OR REPLACE EDITIONABLE TRIGGER TRG_AUDIT_STATION_TYPE_CODES
AFTER INSERT OR DELETE OR UPDATE ON STATION_TYPE_CODES
FOR EACH ROW

DECLARE
-- Declare temporary variables to hold the operation type and station type
  v_op_type      VARCHAR2(10);
v_station_type STATION_TYPE_CODES.STATION_TYPE%TYPE;

BEGIN
-- Identify the action
IF INSERTING THEN
  v_op_type := 'INSERT';
  v_station_type := :NEW.STATION_TYPE;
ELSIF UPDATING THEN
  v_op_type := 'UPDATE';
  v_station_type := :NEW.STATION_TYPE;
ELSIF DELETING THEN
  v_op_type := 'DELETE';
  v_station_type := :OLD.STATION_TYPE;
END IF;

/* Insert into the audit table */
  INSERT INTO AUDIT_STATION_TYPE_CODES (
    OPERATION_TYPE,
    OPERATION_TIMESTAMP,
    USER_NAME,
    STATION_TYPE,
    DESCRIPTION_CURRENT,
    DESCRIPTION_UPDATE
  )
VALUES (
  v_op_type,
  SYSTIMESTAMP,
  COALESCE(SYS_CONTEXT('USERENV', 'PROXY_USER'), USER),
  v_station_type,
  :OLD.DESCRIPTION,
  :NEW.DESCRIPTION
);
END;"
)

## Grant select permissions to all
gapindex::sql_query(channel = chl,
                    query = "GRANT SELECT ON STATION_TYPE_CODES TO PUBLIC;")
gapindex::sql_query(channel = chl,
                    query = "GRANT SELECT ON AUDIT_STATION_TYPE_CODES TO PUBLIC;")

## Upload Station Types Codes
read.csv(file = "analysis_scripts/trawlability/create_tables/station_type_codes.csv") |>
  DBI::dbWriteTable(conn = chl,
                    name = "STATION_TYPE_CODES",
                    append = TRUE)
