SELECT 
    sls.log_id, sls.survey_definition_id, sls.cruise, sls.vessel, sls.haul, 
    sls.station_type, sls.station, sls.alternate, hauls.station station_rb,
    sls.tow_success, 
    case 
        when hauls.performance >= 0 THEN 'YES' 
        ELSE 'NO' 
    END AS TOW_SUCCESS_RB
FROM station_log_stage sls
LEFT JOIN race_data.cruises cruises 
    ON cruises.vessel_id = sls.vessel 
   AND cruises.cruise = sls.cruise
LEFT JOIN race_data.hauls hauls 
    ON hauls.cruise_id = cruises.cruise_id 
   AND hauls.haul = sls.haul
WHERE (COALESCE(sls.alternate, sls.station) <> hauls.station)
OR (
        sls.tow_success <> CASE 
            WHEN hauls.performance >= 0 THEN 'YES' 
            ELSE 'NO' 
        END
   )
ORDER BY LOG_ID;