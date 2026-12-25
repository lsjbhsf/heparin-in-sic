-- v2.1.0
BEGIN;
SET LOCAL search_path TO sic_rebuild,public;
DO $$ BEGIN IF current_schema() IS DISTINCT FROM 'sic_rebuild' THEN RAISE EXCEPTION 'Create the empty sic_rebuild schema in a separate working copy'; END IF; END $$;


CREATE TABLE lab_level_timeseries AS

SELECT
    'eICU' AS db_source,
    c.stay_id,
    (le.chartoffset - c.t0) / 60.0 AS time_hours,
    51265 AS original_id,
    'PLT' AS variable_name,
    le.platelets AS value
FROM tte_master_dataset c
JOIN public.pivoted_lab le ON le.patientunitstayid = c.stay_id
WHERE le.chartoffset >= c.t0
  AND le.chartoffset <= c.t0 + 5760
  AND le.platelets IS NOT NULL

UNION ALL

SELECT
    'eICU' AS db_source,
    c.stay_id,
    (le.chartoffset - c.t0) / 60.0 AS time_hours,
    51237 AS original_id,
    'INR' AS variable_name,
    le.inr AS value
FROM tte_master_dataset c
JOIN public.pivoted_lab le ON le.patientunitstayid = c.stay_id
WHERE le.chartoffset >= c.t0
  AND le.chartoffset <= c.t0 + 5760
  AND le.inr IS NOT NULL

UNION ALL

SELECT
    'eICU' AS db_source,
    c.stay_id,
    (le.chartoffset - c.t0) / 60.0 AS time_hours,
    50813 AS original_id,
    'Lactate' AS variable_name,
    le.lactate AS value
FROM tte_master_dataset c
JOIN public.pivoted_lab le ON le.patientunitstayid = c.stay_id
WHERE le.chartoffset >= c.t0
  AND le.chartoffset <= c.t0 + 5760
  AND le.lactate IS NOT NULL

UNION ALL

SELECT
    'eICU' AS db_source,
    c.stay_id,
    (s.event_offset - c.t0) / 60.0 AS time_hours,
    0 AS original_id,
    'mSOFA' AS variable_name,
    (s.non_coag_sofa-s.cns_score) AS value
FROM tte_master_dataset c
JOIN derived_sofa_dynamic s ON c.stay_id = s.stay_id
WHERE s.event_offset >= c.t0
  AND s.event_offset <= c.t0 + 5760
  AND s.non_coag_sofa IS NOT NULL;

CREATE INDEX idx_lab_level_stay_time_eicu ON lab_level_timeseries(stay_id, time_hours);

COMMIT;
