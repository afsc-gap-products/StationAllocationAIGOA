##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
## Create Tables: UT_SEARCH_CODES, AUDIT_UT_SEARCH_CODES
## Create Trigger that outputs to AUDIT_UT_SEARCH when
## UT_SEARCH_CODES is modified.
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

## Connect to Oracle
# chl <- gapindex::get_connected(conn_type = "DBI", check_access = FALSE)

## Create UT_SEARCH_CODES table
gapindex::sql_query(channel = chl,
                    query = "
CREATE TABLE UT_SEARCH_CODES (
    UT_REASON    VARCHAR2(255 BYTE) CONSTRAINT PK_UT_SEARCH_CODES PRIMARY KEY,
    DESCRIPTION  VARCHAR2(255 BYTE)
);
")

## Create Audit table for UT_SEARCH_CODES
gapindex::sql_query(channel = chl,
                    query = "
CREATE TABLE AUDIT_UT_SEARCH_CODES (
  OPERATION_TYPE      VARCHAR2(10),
  OPERATION_TIMESTAMP TIMESTAMP,
  USER_NAME           VARCHAR2(100),
  UT_REASON           VARCHAR2(255 BYTE),
  DESCRIPTION_CURRENT VARCHAR2(255 BYTE),
  DESCRIPTION_UPDATE  VARCHAR2(255 BYTE)
);
")

## Create Trigger for TRAWLABILITY_CODES to output to AUDIT_UT_SEARCH_CODES
gapindex::sql_query(channel = chl,
                    query = "
CREATE OR REPLACE EDITIONABLE TRIGGER TRG_AUDIT_UT_SEARCH_CODES

AFTER INSERT OR DELETE OR UPDATE ON UT_SEARCH_CODES
FOR EACH ROW

DECLARE
 -- Declare temporary variables to hold the operation type and ut_reason
 v_op_type      VARCHAR2(10);
 v_code_name UT_SEARCH_CODES.UT_REASON%TYPE;

BEGIN
 -- Identify the action
 IF INSERTING THEN
  v_op_type := 'INSERT';
   v_code_name := :NEW.UT_REASON;
 ELSIF UPDATING THEN
  v_op_type := 'UPDATE';
   v_code_name := :NEW.UT_REASON;
 ELSIF DELETING THEN
  v_op_type := 'DELETE';
  v_code_name := :OLD.UT_REASON;
 END IF;

 -- Insert into the audit table
 INSERT INTO AUDIT_UT_SEARCH_CODES (
  OPERATION_TYPE,
  OPERATION_TIMESTAMP,
  USER_NAME,
  UT_REASON,
  DESCRIPTION_CURRENT,
  DESCRIPTION_UPDATE
)
 VALUES (
  v_op_type,
  SYSTIMESTAMP,
  COALESCE(SYS_CONTEXT('USERENV', 'PROXY_USER'), USER),
  v_code_name,
  :OLD.DESCRIPTION,
  :NEW.DESCRIPTION
);
END;
")

##Grant select permissions to all
gapindex::sql_query(channel = chl,
                    query = "GRANT SELECT ON UT_SEARCH_CODES TO PUBLIC;")
gapindex::sql_query(channel = chl,
                    query = "GRANT SELECT ON AUDIT_UT_SEARCH_CODES TO PUBLIC;")

## Upload UT Search Descriptions
read.csv(file = "analysis_scripts/trawlability/create_tables/ut_search_codes.csv") |>
  DBI::dbWriteTable(conn = chl,
                    name = "UT_SEARCH_CODES",
                    append = TRUE)
