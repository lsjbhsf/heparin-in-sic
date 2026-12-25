-- v2.1.0
BEGIN;
SET LOCAL search_path TO sic_rebuild,public;
DO $$ BEGIN IF current_schema() IS DISTINCT FROM 'sic_rebuild' THEN RAISE EXCEPTION 'Create the empty sic_rebuild schema in a separate working copy'; END IF; END $$;


CREATE TABLE final_eicu_sic_onset AS
WITH sepsis_patients AS (

    SELECT
        patientunitstayid AS stay_id,
        sepsis_onset_offset AS sepsis_offset
    FROM derived_sepsis3
    WHERE is_sepsis3 = 1
),
lab_data AS (

    SELECT
        sp.stay_id,
        l.chartoffset AS event_offset,
        l.platelets AS plt,
        l.inr
    FROM sepsis_patients sp
    JOIN public.pivoted_lab l ON sp.stay_id = l.patientunitstayid

    WHERE l.chartoffset >= -360
      AND (l.platelets IS NOT NULL OR l.inr IS NOT NULL)
),
sofa_source AS (

    SELECT
        stay_id,
        event_offset,
        (sofa_24hours
         - COALESCE(coag_score, 0)
         - COALESCE(cns_score, 0)) AS sofa_score
    FROM derived_sofa_dynamic
    WHERE stay_id IN (SELECT stay_id FROM sepsis_patients)
),
combined_timeline AS (

    SELECT
        stay_id, event_offset,
        plt, inr,
        NULL::NUMERIC AS sofa_score,
        1 AS row_type
    FROM lab_data

    UNION ALL

    SELECT
        stay_id, event_offset,
        NULL AS plt, NULL AS inr,
        sofa_score,
        0 AS row_type
    FROM sofa_source
),
group_creation AS (

    SELECT
        *,
        COUNT(plt) OVER (PARTITION BY stay_id ORDER BY event_offset, row_type) AS plt_grp,
        COUNT(inr) OVER (PARTITION BY stay_id ORDER BY event_offset, row_type) AS inr_grp,
        COUNT(sofa_score) OVER (PARTITION BY stay_id ORDER BY event_offset, row_type) AS sofa_grp_fwd
    FROM combined_timeline
),
filled_data AS (

    SELECT
        stay_id,
        event_offset,
        row_type,

        MAX(plt) OVER (PARTITION BY stay_id, plt_grp) AS current_plt,
        MAX(CASE WHEN plt IS NOT NULL THEN event_offset END) OVER (PARTITION BY stay_id, plt_grp) AS plt_offset,

        MAX(inr) OVER (PARTITION BY stay_id, inr_grp) AS current_inr,
        MAX(CASE WHEN inr IS NOT NULL THEN event_offset END) OVER (PARTITION BY stay_id, inr_grp) AS inr_offset,

        MAX(sofa_score) OVER (PARTITION BY stay_id, sofa_grp_fwd) AS current_sofa,
        MAX(CASE WHEN sofa_score IS NOT NULL THEN event_offset END) OVER (PARTITION BY stay_id, sofa_grp_fwd) AS sofa_offset

    FROM group_creation
),
calculated_sic AS (

    SELECT
        stay_id,
        event_offset,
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

      AND (event_offset - plt_offset) <= 1440
      AND (event_offset - inr_offset) <= 1440
      AND (event_offset - sofa_offset) <= 1440
),
ranked_output AS (

    SELECT DISTINCT ON (stay_id)
        stay_id,
        event_offset AS sic_onset_offset,
        current_total_sofa AS sofa_at_onset
    FROM calculated_sic
    WHERE (plt_score + inr_score + sofa_score) >= 4

    ORDER BY stay_id, event_offset ASC
)
SELECT * FROM ranked_output;

COMMIT;
