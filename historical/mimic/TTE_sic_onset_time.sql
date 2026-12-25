-- v2.1.0
BEGIN;
SET LOCAL search_path TO sic_rebuild,public;
DO $$ BEGIN IF current_schema() IS DISTINCT FROM 'sic_rebuild' THEN RAISE EXCEPTION 'Create the empty sic_rebuild schema in a separate working copy'; END IF; END $$;

CREATE TABLE mimic_sic_cohort AS
WITH sepsis_patients AS (

    SELECT
        s3.subject_id,
        s3.stay_id,
        ie.hadm_id,
        s3.sofa_time AS sepsis_time,
        ie.intime,
        ie.outtime
    FROM mimiciv_derived.sepsis3 s3
    JOIN mimiciv_icu.icustays ie ON s3.stay_id = ie.stay_id
    JOIN mimiciv_hosp.patients pat ON s3.subject_id = pat.subject_id
    WHERE pat.anchor_age >= 18
),
lab_data AS (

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
SELECT * FROM ranked_output;

COMMIT;
