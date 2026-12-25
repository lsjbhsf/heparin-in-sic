-- v2.1.0
SELECT count(*) AS source_stays,
       count(*) FILTER (WHERE p.anchor_age>=18) AS adult_stays,
       count(*) FILTER (WHERE p.anchor_age>=18 AND s.stay_id IS NOT NULL) AS sepsis_stays,
       count(*) FILTER (WHERE q.stay_id IS NOT NULL) AS sic_stays
FROM mimiciv_icu.icustays i
JOIN mimiciv_hosp.patients p ON p.subject_id=i.subject_id
LEFT JOIN mimiciv_derived.sepsis3 s ON s.stay_id=i.stay_id
LEFT JOIN sic_rebuild.mimic_sic_cohort q ON q.stay_id=i.stay_id;
