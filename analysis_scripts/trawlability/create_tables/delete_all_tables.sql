BEGIN
   -- 1. Drop Tables (with Cascade to break Foreign Keys and Purge to skip Recycle Bin)
   FOR rec IN (SELECT table_name FROM user_tables ) LOOP
      EXECUTE IMMEDIATE 'DROP TABLE "' || rec.table_name || '" CASCADE CONSTRAINTS PURGE';
   END LOOP;

   -- 2. Drop Views
   FOR rec IN (SELECT view_name FROM user_views ) LOOP
      EXECUTE IMMEDIATE 'DROP VIEW "' || rec.view_name || '"';
   END LOOP;

   -- 3. Drop Sequences
   FOR rec IN (SELECT sequence_name FROM user_sequences) LOOP
      EXECUTE IMMEDIATE 'DROP SEQUENCE "' || rec.sequence_name || '"';
   END LOOP;

   -- 4. Drop Procedures, Functions, and Packages
   FOR rec IN (SELECT name, type FROM user_source WHERE line = 1 AND type IN ('PROCEDURE', 'FUNCTION', 'PACKAGE')) LOOP
      EXECUTE IMMEDIATE 'DROP ' || rec.type || ' "' || rec.name || '"';
   END LOOP;
   
   -- 5. Drop Triggers (usually dropped with tables, but good for standalone)
   FOR rec IN (SELECT trigger_name FROM user_triggers) LOOP
      EXECUTE IMMEDIATE 'DROP TRIGGER "' || rec.trigger_name || '"';
   END LOOP;
END;
/