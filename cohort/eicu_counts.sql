-- v2.1.0
SELECT count(*) AS source_stays,
       count(*) FILTER (WHERE CASE WHEN p.age='> 89' THEN 90 ELSE nullif(p.age,'')::numeric END>=18) AS adult_stays,
       count(*) FILTER (WHERE s.is_sepsis3=1) AS sepsis_stays,
       count(*) FILTER (WHERE q.stay_id IS NOT NULL) AS sic_stays
FROM patient p
LEFT JOIN sic_rebuild.derived_sepsis3 s ON s.patientunitstayid=p.patientunitstayid
LEFT JOIN sic_rebuild.final_eicu_sic_onset q ON q.stay_id=p.patientunitstayid;
