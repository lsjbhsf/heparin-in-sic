-- v2.1.0
BEGIN;
SET LOCAL search_path TO sic_rebuild,public;
DO $$ BEGIN IF current_schema() IS DISTINCT FROM 'sic_rebuild' THEN RAISE EXCEPTION 'Create the empty sic_rebuild schema in a separate working copy'; END IF; END $$;


CREATE TABLE derived_sepsis3 AS

WITH adult_patients AS (
    SELECT patientunitstayid, hospitaladmitoffset
    FROM patient
    WHERE age IS NOT NULL
      AND age != ''
      AND (CASE
            WHEN age = '> 89' THEN 90
            ELSE CAST(age AS NUMERIC)
           END) >= 18
),

suspected_infection AS (
    SELECT
        a.patientunitstayid,
        MIN(a.abx_offset) AS infection_onset_offset
    FROM (

        SELECT patientunitstayid, drugstartoffset AS abx_offset FROM medication
        WHERE LOWER(drugname) ~ '(vanco|cillin|cef|azithromycin|clarithromycin|clindamycin|daptomycin|erythromycin|fosfomycin|streptomycin|tobramycin|capreomycin|neomycin|paromomycin|floxacin|penem|metronidazole|tinidazole|fluconazole|itraconazole|posaconazole|voriconazole|sulfamethoxazole|bactam|trimethoprim|linezolid)' AND drugstartoffset IS NOT NULL
        UNION ALL

        SELECT patientunitstayid, treatmentoffset AS abx_offset FROM treatment
        WHERE (LOWER(treatmentstring) LIKE '%infectious diseases|medications|%' OR LOWER(treatmentstring) LIKE '%antibacterial%') AND treatmentoffset IS NOT NULL
        UNION ALL

        SELECT patientunitstayid, infusionoffset AS abx_offset FROM infusiondrug
        WHERE LOWER(drugname) ~ '(vanco|cillin|cef|azithromycin|clarithromycin|clindamycin|daptomycin|erythromycin|fosfomycin|streptomycin|tobramycin|capreomycin|neomycin|paromomycin|floxacin|penem|metronidazole|tinidazole|fluconazole|itraconazole|posaconazole|voriconazole|sulfamethoxazole|bactam|trimethoprim|linezolid)' AND infusionoffset IS NOT NULL
    ) a
    JOIN (

        SELECT DISTINCT patientunitstayid
        FROM diagnosis
        WHERE LOWER(diagnosisstring) LIKE '%sepsis%'
           OR LOWER(diagnosisstring) LIKE '%infection%'
           OR LOWER(diagnosisstring) LIKE '%pneumonia%'
           OR LOWER(diagnosisstring) LIKE '%peritonitis%'
           OR LOWER(diagnosisstring) LIKE '%bacteremia%'
		   OR LOWER(diagnosisstring) LIKE '%septic%'

    ) d ON a.patientunitstayid = d.patientunitstayid
    WHERE a.patientunitstayid IN (SELECT patientunitstayid FROM adult_patients)
    GROUP BY a.patientunitstayid
),

delta_sofa2_onset AS (
    SELECT
        d.stay_id AS patientunitstayid,
        MIN(d.event_offset) AS sepsis_onset_offset,
        MAX(d.sofa_24hours) AS max_sofa_score,
        COALESCE(b.base_sofa, 0) AS baseline_score
    FROM derived_sofa_dynamic d
    JOIN suspected_infection si ON d.stay_id = si.patientunitstayid
    LEFT JOIN (

        SELECT stay_id, MIN(sofa_24hours) AS base_sofa
        FROM derived_sofa_dynamic
        WHERE event_offset <= 1440
        GROUP BY stay_id
    ) b ON d.stay_id = b.stay_id

    WHERE d.event_offset BETWEEN (si.infection_onset_offset - 2880) AND (si.infection_onset_offset + 1440)
      AND (d.sofa_24hours - COALESCE(b.base_sofa, 0)) >= 2
    GROUP BY d.stay_id, b.base_sofa
)

SELECT
    ap.patientunitstayid,
    ap.hospitaladmitoffset,

    1 AS is_sepsis3,

    si.infection_onset_offset,

    ds.sepsis_onset_offset,
    ds.baseline_score,
    ds.max_sofa_score

FROM adult_patients ap
JOIN suspected_infection si ON ap.patientunitstayid = si.patientunitstayid
JOIN delta_sofa2_onset ds ON ap.patientunitstayid = ds.patientunitstayid;

COMMIT;
