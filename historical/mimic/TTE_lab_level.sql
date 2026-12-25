-- v2.1.0
BEGIN;
SET LOCAL search_path TO sic_rebuild,public;
DO $$ BEGIN IF current_schema() IS DISTINCT FROM 'sic_rebuild' THEN RAISE EXCEPTION 'Create the empty sic_rebuild schema in a separate working copy'; END IF; END $$;

CREATE TABLE lab_level_timeseries AS

SELECT
    'MIMIC' AS db_source,
    c.stay_id,
    EXTRACT(EPOCH FROM (le.charttime - c.t0))/3600.0 AS time_hours,
    le.itemid AS original_id,
    CASE
        WHEN le.itemid = 51265 THEN 'PLT'
        WHEN le.itemid = 51237 THEN 'INR'
        WHEN le.itemid = 50813 THEN 'Lactate'
    END AS variable_name,
    le.valuenum AS value
FROM tte_master_dataset c
JOIN mimiciv_hosp.labevents le ON le.subject_id = c.patient_id
WHERE le.charttime >= c.t0
  AND le.charttime <= c.t0 + INTERVAL '96 hours'
  AND le.itemid IN (51265, 51237, 50813)
  AND le.valuenum IS NOT NULL

UNION ALL

SELECT
    'MIMIC' AS db_source,
    c.stay_id,
    EXTRACT(EPOCH FROM (s.starttime - c.t0))/3600.0 AS time_hours,
    0 AS original_id,
    'mSOFA' AS variable_name,
    (s.sofa_24hours - s.coagulation_24hours-s.cns_24hours) AS value
FROM tte_master_dataset c
JOIN mimiciv_derived.sofa s ON c.stay_id = s.stay_id
WHERE s.starttime >= c.t0
  AND s.starttime <= c.t0 + INTERVAL '96 hours'
  AND s.sofa_24hours IS NOT NULL;

CREATE INDEX idx_lab_level_stay_time ON lab_level_timeseries(stay_id, time_hours);

COMMIT;
