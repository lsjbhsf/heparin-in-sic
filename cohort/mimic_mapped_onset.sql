-- v2.1.0
WITH new_sic AS MATERIALIZED (
WITH inf AS (
 SELECT i.stay_id,i.hadm_id,i.subject_id,i.intime,i.outtime,min(greatest(a.starttime,i.intime)) AS abx
 FROM mimiciv_icu.icustays i
 JOIN mimiciv_hosp.patients p ON p.subject_id=i.subject_id AND p.anchor_age>=18
 JOIN mimiciv_hosp.prescriptions a ON i.hadm_id=a.hadm_id AND a.starttime<=i.outtime AND coalesce(a.stoptime,a.starttime)>=i.intime
 WHERE lower(a.drug) ~ '(vanco|cillin|cef|azithromycin|clarithromycin|clindamycin|daptomycin|erythromycin|fosfomycin|streptomycin|tobramycin|capreomycin|neomycin|paromomycin|floxacin|penem|metronidazole|tinidazole|fluconazole|itraconazole|posaconazole|voriconazole|sulfamethoxazole|bactam|trimethoprim|linezolid)'
 AND EXISTS (SELECT 1 FROM mimiciv_hosp.diagnoses_icd x JOIN mimiciv_hosp.d_icd_diagnoses y USING(icd_code,icd_version)
 WHERE x.hadm_id=i.hadm_id AND lower(y.long_title) ~ 'sepsis|infection|pneumonia|peritonitis|bacteremia|septic')
 GROUP BY 1,2,3,4,5
), base AS (
 SELECT stay_id,min(sofa_24hours) AS low FROM mimiciv_derived.sofa WHERE hr BETWEEN 0 AND 23 GROUP BY 1
),sepsis_patients AS (
 SELECT i.* FROM inf i LEFT JOIN base b USING(stay_id)
 WHERE EXISTS (SELECT 1 FROM mimiciv_derived.sofa d WHERE d.stay_id=i.stay_id AND d.endtime BETWEEN i.abx-interval '48 h' AND i.abx+interval '24 h'
 AND d.sofa_24hours-coalesce(b.low,0)>=2)
),lab_data AS (

    SELECT
        sp.stay_id,
        le.charttime,
        le.itemid,
        le.valuenum
    FROM sepsis_patients sp
    JOIN mimiciv_hosp.labevents le
        ON le.subject_id = sp.subject_id
    WHERE le.charttime BETWEEN sp.intime - INTERVAL '6 hours' AND sp.outtime
      AND le.itemid IN (51265, 51237)
      AND le.valuenum IS NOT NULL
),
lab_pivot AS (

    SELECT
        stay_id,
        charttime,
        MAX(CASE WHEN itemid = 51265 THEN valuenum END) AS plt,
        MAX(CASE WHEN itemid = 51237 THEN valuenum END) AS inr
    FROM lab_data
    GROUP BY stay_id, charttime
),
sofa_source AS (

    SELECT
        s.stay_id,
        s.starttime,
        (s.sofa_24hours
         - COALESCE(s.coagulation_24hours, 0)
         - COALESCE(s.cns_24hours, 0)) AS sofa_24hours
    FROM mimiciv_derived.sofa s
    WHERE s.stay_id IN (SELECT stay_id FROM sepsis_patients)
),
combined_timeline AS (

    SELECT stay_id, charttime AS event_time, plt, inr, NULL::NUMERIC AS sofa_score, 1 AS row_type FROM lab_pivot
    UNION ALL
    SELECT stay_id, starttime AS event_time, NULL AS plt, NULL AS inr, sofa_24hours AS sofa_score, 0 AS row_type FROM sofa_source
),
group_creation AS (
    SELECT
        *,
        COUNT(plt) OVER (PARTITION BY stay_id ORDER BY event_time, row_type) AS plt_grp,
        COUNT(inr) OVER (PARTITION BY stay_id ORDER BY event_time, row_type) AS inr_grp,
        COUNT(sofa_score) OVER (PARTITION BY stay_id ORDER BY event_time, row_type) AS sofa_grp_fwd
    FROM combined_timeline
),
filled_data AS (
    SELECT
        stay_id,
        event_time AS charttime,
        row_type,

        MAX(plt) OVER (PARTITION BY stay_id, plt_grp) AS current_plt,
        MAX(CASE WHEN plt IS NOT NULL THEN event_time END) OVER (PARTITION BY stay_id, plt_grp) AS plt_time,

        MAX(inr) OVER (PARTITION BY stay_id, inr_grp) AS current_inr,
        MAX(CASE WHEN inr IS NOT NULL THEN event_time END) OVER (PARTITION BY stay_id, inr_grp) AS inr_time,

        MAX(sofa_score) OVER (PARTITION BY stay_id, sofa_grp_fwd) AS current_sofa,
        MAX(CASE WHEN sofa_score IS NOT NULL THEN event_time END) OVER (PARTITION BY stay_id, sofa_grp_fwd) AS sofa_time

    FROM group_creation
),
calculated_sic AS (
    SELECT
        stay_id,
        charttime,
        current_plt,
        current_inr,
        current_sofa AS current_total_sofa,

        CASE
            WHEN current_plt < 100 THEN 2
            WHEN current_plt >= 100 AND current_plt < 150 THEN 1
            ELSE 0
        END AS plt_score,

        CASE
            WHEN current_inr > 1.4 THEN 2
            WHEN current_inr > 1.2 AND current_inr <= 1.4 THEN 1
            ELSE 0
        END AS inr_score,

        CASE
            WHEN current_sofa >= 2 THEN 2
            WHEN current_sofa = 1 THEN 1
            ELSE 0
        END AS sofa_score

    FROM filled_data
    WHERE row_type = 1
      AND current_plt IS NOT NULL
      AND current_inr IS NOT NULL
      AND current_sofa IS NOT NULL
      AND (charttime - plt_time) <= INTERVAL '24 hours'
      AND (charttime - inr_time) <= INTERVAL '24 hours'
      AND (charttime - sofa_time) <= INTERVAL '24 hours'
),
ranked_output AS (

    SELECT DISTINCT ON (stay_id)
        stay_id,
        charttime AS sic_onset_time,
        current_total_sofa AS sofa_at_onset
    FROM calculated_sic
    WHERE (plt_score + inr_score + sofa_score) >= 4

    ORDER BY stay_id, charttime ASC
)
SELECT (SELECT count(*) FROM sepsis_patients) AS sepsis_stays,* FROM ranked_output
)
SELECT * FROM new_sic
