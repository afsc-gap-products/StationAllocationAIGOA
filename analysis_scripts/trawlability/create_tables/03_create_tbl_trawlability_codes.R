##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
##  Create Tables: TRAWLABILITY_CODES, AUDIT_TRAWLABILITY_CODES
##  Create Trigger that outputs to AUDIT_TRAWLABILITY_CODES when
##  TRAWLABILITY_CODES is modified.
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

## Connect to Oracle
# chl <- gapindex::get_connected(conn_type = "DBI", check_access = FALSE)

## Create TRAWLABILITY_CODES table
gapindex::sql_query(channel = chl,
                    query = "
CREATE TABLE TRAWLABILITY_CODES (
  TRAWL_STATUS NUMBER(10,5) CONSTRAINT PK_TRAWLABILITY_CODES PRIMARY KEY,
  DESCRIPTION  VARCHAR2(255 BYTE)
);
")

## Create Audit table for TRAWLABILITY_CODES
gapindex::sql_query(channel = chl,
                    query = "
CREATE TABLE AUDIT_TRAWLABILITY_CODES (
  OPERATION_TYPE      VARCHAR2(10),
  OPERATION_TIMESTAMP TIMESTAMP,
  USER_NAME           VARCHAR2(100),
  TRAWL_STATUS        NUMBER(10,5),
  DESCRIPTION_CURRENT VARCHAR2(255 BYTE),
  DESCRIPTION_UPDATE  VARCHAR2(255 BYTE)
);
")

## Create Trigger for TRAWLABILITY_CODES to output to AUDIT_TRAWLABILTY_CODES
gapindex::sql_query(channel = chl,
                    query = "

CREATE OR REPLACE EDITIONABLE TRIGGER TRG_AUDIT_TRAWLABILITY_CODES
AFTER INSERT OR DELETE OR UPDATE ON TRAWLABILITY_CODES
FOR EACH ROW
DECLARE
 -- Declare temporary variables to hold the operation type and trawl_status
 v_op_type      VARCHAR2(10);
 v_trawl_status TRAWLABILITY_CODES.TRAWL_STATUS%TYPE;
BEGIN
 -- Identify the action
 IF INSERTING THEN
  v_op_type := 'INSERT';
  v_trawl_status := :NEW.TRAWL_STATUS;
 ELSIF UPDATING THEN
  v_op_type := 'UPDATE';
  v_trawl_status := :NEW.TRAWL_STATUS;
 ELSIF DELETING THEN
  v_op_type := 'DELETE';
  v_trawl_status := :OLD.TRAWL_STATUS;
 END IF;

 -- Insert into the audit table
 INSERT INTO AUDIT_TRAWLABILITY_CODES (
  OPERATION_TYPE,
  OPERATION_TIMESTAMP,
  USER_NAME,
  TRAWL_STATUS,
  DESCRIPTION_CURRENT,
  DESCRIPTION_UPDATE
)
 VALUES (
  v_op_type,
  SYSTIMESTAMP,
  COALESCE(SYS_CONTEXT('USERENV', 'PROXY_USER'), USER),
  v_trawl_status,
  :OLD.DESCRIPTION,
  :NEW.DESCRIPTION
);
END;
")

## Grant select permissions to all
gapindex::sql_query(channel = chl,
                    query = "GRANT SELECT ON TRAWLABILITY_CODES TO PUBLIC;")
gapindex::sql_query(channel = chl,
                    query = "GRANT SELECT ON AUDIT_TRAWLABILITY_CODES TO PUBLIC;")

## Upload Trawlability Codes
read.csv(file = "analysis_scripts/trawlability/create_tables/trawability_codes.csv") |>
  DBI::dbWriteTable(conn = chl,
                    name = "TRAWLABILITY_CODES",
                    append = TRUE)
