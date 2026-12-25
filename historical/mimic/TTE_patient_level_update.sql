-- v2.1.0
BEGIN;
SET LOCAL search_path TO sic_rebuild,public;
DO $$ BEGIN IF current_schema() IS DISTINCT FROM 'sic_rebuild' THEN RAISE EXCEPTION 'Create the empty sic_rebuild schema in a separate working copy'; END IF; END $$;

CREATE TEMP TABLE tmp_sic_base AS
WITH ranked_stays AS (
    SELECT
        d.stay_id,
        d.sic_onset_time AS t0,
        d.sofa_at_onset,
        ie.subject_id,
        ie.hadm_id,
        ie.intime,
        ie.outtime,
        adm.admittime,
        adm.dischtime,
        adm.deathtime,
        ROW_NUMBER() OVER (PARTITION BY ie.subject_id ORDER BY ie.intime) as seq_num
    FROM mimic_sic_cohort d
    JOIN mimiciv_icu.icustays ie ON d.stay_id = ie.stay_id
    JOIN mimiciv_hosp.admissions adm ON ie.hadm_id = adm.hadm_id
)
SELECT * FROM ranked_stays WHERE seq_num = 1;

CREATE INDEX idx_tmp_base_stay ON tmp_sic_base(stay_id);
CREATE INDEX idx_tmp_base_hadm ON tmp_sic_base(hadm_id);

CREATE TEMP TABLE tmp_baseline_labs AS
WITH raw_labs AS (
    SELECT
        sc.stay_id,
        MAX(le.valuenum) FILTER (WHERE le.itemid = 51237) AS inr_max,
        MAX(le.valuenum) FILTER (WHERE le.itemid = 51274) AS pt_max,
        MAX(le.valuenum) FILTER (WHERE le.itemid = 51275) AS ptt_max,
        MIN(le.valuenum) FILTER (WHERE le.itemid = 51265) AS plt_min,
        MIN(le.valuenum) FILTER (WHERE le.itemid = 51214) AS fibrinogen_min,
        MAX(le.valuenum) FILTER (WHERE le.itemid = 51196) AS d_dimer_max,
        MIN(le.valuenum) FILTER (WHERE le.itemid = 51222) AS hgb_min,
        MAX(le.valuenum) FILTER (WHERE le.itemid = 51301) AS wbc_max,
        MAX(le.valuenum) FILTER (WHERE le.itemid = 50912) AS cr_max,
        MAX(le.valuenum) FILTER (WHERE le.itemid = 51006) AS bun_max,
        MIN(le.valuenum) FILTER (WHERE le.itemid = 50882) AS bicarb_min,
        MAX(le.valuenum) FILTER (WHERE le.itemid = 50868) AS aniongap_max,
        MAX(le.valuenum) FILTER (WHERE le.itemid = 50931) AS glucose_max,
        MAX(le.valuenum) FILTER (WHERE le.itemid = 50885) AS bili_total_max,
        MIN(le.valuenum) FILTER (WHERE le.itemid = 50862) AS albumin_min,
        MAX(le.valuenum) FILTER (WHERE le.itemid = 50813) AS lac_max,
        MIN(le.valuenum) FILTER (WHERE le.itemid = 50820) AS ph_min,
        MIN(le.valuenum) FILTER (WHERE le.itemid = 50821) AS pao2_min,
        MAX(CASE
            WHEN le.itemid = 50816 THEN
                CASE WHEN le.valuenum <= 1.0 AND le.valuenum > 0 THEN le.valuenum * 100.0 ELSE le.valuenum END
            ELSE NULL
        END) AS fio2_max,
        AVG(CASE WHEN le.itemid = 50821 THEN le.valuenum END) AS pao2_mean,
        AVG(CASE
            WHEN le.itemid = 50816 THEN
                CASE WHEN le.valuenum <= 1.0 AND le.valuenum > 0 THEN le.valuenum * 100.0 ELSE le.valuenum END
            ELSE NULL
        END) AS fio2_mean
    FROM tmp_sic_base sc
    JOIN mimiciv_hosp.labevents le ON sc.subject_id = le.subject_id
    WHERE le.charttime BETWEEN GREATEST(sc.t0 - INTERVAL '24 hours', sc.admittime) AND sc.t0
      AND le.valuenum IS NOT NULL
    GROUP BY sc.stay_id
)
SELECT
    *,
    CASE WHEN fio2_max > 0 THEN pao2_min / (fio2_max / 100.0) ELSE NULL END AS pf_ratio_min,
    CASE WHEN fio2_mean > 0 THEN pao2_mean / (fio2_mean / 100.0) ELSE NULL END AS pf_ratio_mean
FROM raw_labs;

CREATE TEMP TABLE tmp_baseline_others AS
SELECT
    sc.stay_id,
    MAX(v.heart_rate) AS hr_max, MIN(v.sbp) AS sbp_min, MIN(v.mbp) AS map_min,
    MAX(v.resp_rate) AS rr_max, MAX(v.temperature) AS temp_max, MIN(v.spo2) AS spo2_min,
    MAX(CASE WHEN vaso.stay_id IS NOT NULL THEN 1 ELSE 0 END) AS vaso_use_baseline,
    MAX(CASE WHEN vent.stay_id IS NOT NULL THEN 1 ELSE 0 END) AS vent_use_baseline,
    MAX(CASE WHEN rrt.stay_id IS NOT NULL THEN 1 ELSE 0 END) AS rrt_use_baseline,
    MAX(CASE WHEN micro.subject_id IS NOT NULL THEN 1 ELSE 0 END) AS positive_culture_baseline
FROM tmp_sic_base sc
LEFT JOIN mimiciv_derived.vitalsign v ON sc.stay_id = v.stay_id
    AND v.charttime BETWEEN sc.t0 - INTERVAL '24 hours' AND sc.t0
LEFT JOIN (
    SELECT stay_id, starttime, endtime FROM mimiciv_derived.norepinephrine
    UNION ALL SELECT stay_id, starttime, endtime FROM mimiciv_derived.epinephrine
    UNION ALL SELECT stay_id, starttime, endtime FROM mimiciv_derived.dopamine
    UNION ALL SELECT stay_id, starttime, endtime FROM mimiciv_derived.vasopressin
    UNION ALL SELECT stay_id, starttime, endtime FROM mimiciv_derived.phenylephrine
) vaso ON sc.stay_id = vaso.stay_id AND vaso.starttime < sc.t0 AND vaso.endtime > sc.t0 - INTERVAL '24 hours'
LEFT JOIN mimiciv_derived.ventilation vent ON sc.stay_id = vent.stay_id
    AND vent.starttime < sc.t0 AND vent.endtime > sc.t0 - INTERVAL '24 hours'
LEFT JOIN mimiciv_icu.procedureevents rrt ON sc.stay_id = rrt.stay_id
    AND rrt.itemid IN (225441, 225802, 225803, 225805, 225809, 225955, 224299)
    AND rrt.starttime BETWEEN sc.t0 - INTERVAL '24 hours' AND sc.t0
LEFT JOIN mimiciv_hosp.microbiologyevents micro ON sc.subject_id = micro.subject_id
    AND micro.charttime BETWEEN sc.admittime AND sc.t0 AND micro.org_name IS NOT NULL
GROUP BY sc.stay_id;

CREATE TEMP TABLE tmp_prior_history_features AS
WITH prior_admissions AS (
    SELECT
        sc.stay_id,
        prior_adm.hadm_id AS prior_hadm_id
    FROM tmp_sic_base sc
    JOIN mimiciv_hosp.admissions prior_adm
        ON sc.subject_id = prior_adm.subject_id
       AND prior_adm.admittime < sc.admittime
),
prior_icd AS (
    SELECT pa.stay_id, d.icd_code
    FROM prior_admissions pa
    JOIN mimiciv_hosp.diagnoses_icd d ON pa.prior_hadm_id = d.hadm_id
),
prior_cci AS (
    SELECT pa.stay_id, MAX(c.charlson_comorbidity_index) AS cci_score
    FROM prior_admissions pa
    JOIN mimiciv_derived.charlson c ON pa.prior_hadm_id = c.hadm_id
    GROUP BY pa.stay_id
)
SELECT
    sc.stay_id,
    COALESCE(c.cci_score, 0) AS charlson_comorbidity_index_hx,
    COALESCE(MAX(CASE WHEN d.icd_code LIKE 'N186%' OR d.icd_code LIKE '5856%' THEN 1 ELSE 0 END), 0) AS excl_esrd_icd,
    COALESCE(MAX(CASE WHEN d.icd_code LIKE 'D65%' OR d.icd_code LIKE '2866%' THEN 1 ELSE 0 END), 0) AS excl_dic_icd,
    COALESCE(MAX(CASE WHEN d.icd_code LIKE 'D6%' OR d.icd_code LIKE '286%' THEN 1 ELSE 0 END), 0) AS excl_chronic_bleed_icd,
    COALESCE(MAX(CASE WHEN d.icd_code LIKE 'K703%' OR d.icd_code LIKE 'K72%' OR d.icd_code LIKE 'K74%' OR d.icd_code LIKE 'K766%' OR d.icd_code LIKE '571%' THEN 1 ELSE 0 END), 0) AS excl_cirrhosis,
    COALESCE(MAX(CASE WHEN d.icd_code LIKE 'I60%' OR d.icd_code LIKE 'I61%' OR d.icd_code LIKE 'I62%' OR d.icd_code LIKE '430%' OR d.icd_code LIKE '431%' OR d.icd_code LIKE '432%' THEN 1 ELSE 0 END), 0) AS excl_hx_ich,
    COALESCE(MAX(CASE WHEN d.icd_code LIKE 'K920%' OR d.icd_code LIKE 'K921%' OR d.icd_code LIKE 'K922%' OR d.icd_code LIKE '578%' THEN 1 ELSE 0 END), 0) AS excl_hx_gi_bleed,
    COALESCE(MAX(CASE WHEN d.icd_code LIKE 'Z7901%' OR d.icd_code LIKE 'V5861%' THEN 1 ELSE 0 END), 0) AS excl_hx_anticoag_icd
FROM tmp_sic_base sc
LEFT JOIN prior_icd d ON sc.stay_id = d.stay_id
LEFT JOIN prior_cci c ON sc.stay_id = c.stay_id
GROUP BY sc.stay_id, c.cci_score;

CREATE TEMP TABLE tmp_prior_heparin AS
SELECT sc.stay_id, 1 AS excl_prior_heparin FROM tmp_sic_base sc
JOIN mimiciv_icu.inputevents ie ON sc.stay_id = ie.stay_id
WHERE ie.itemid IN (225152, 225975) AND ie.starttime < sc.t0 AND ie.amount > 0 AND ie.statusdescription != 'Rewritten'
UNION
SELECT sc.stay_id, 1 AS excl_prior_heparin FROM tmp_sic_base sc
JOIN mimiciv_hosp.emar em ON sc.hadm_id = em.hadm_id
WHERE LOWER(em.medication) SIMILAR TO '%(heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin)%'
  AND em.medication !~* 'flush|lock|dwell|hep[ -]?cap|heparin[ -]?cap|machine priming' AND em.event_txt = 'Administered' AND em.charttime < sc.t0;

CREATE TEMP TABLE tte_medications_detail AS

    SELECT sc.stay_id, ie.starttime, ie.endtime, 'UFH' AS med_type
    FROM tmp_sic_base sc JOIN mimiciv_icu.inputevents ie ON sc.stay_id = ie.stay_id
    WHERE ie.itemid IN (225152, 225975) AND ie.amount > 0 AND ie.statusdescription != 'Rewritten'

    UNION ALL

    SELECT sc.stay_id, em.charttime AS starttime, em.charttime + INTERVAL '24 hours' AS endtime,
        CASE WHEN em.medication ~* 'enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' THEN 'LMWH' ELSE 'UFH' END AS med_type
    FROM tmp_sic_base sc JOIN mimiciv_hosp.emar em ON sc.hadm_id = em.hadm_id
    WHERE em.medication ~* 'heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin'
      AND em.medication !~* 'flush|lock|dwell|hep[ -]?cap|heparin[ -]?cap|machine priming' AND em.event_txt = 'Administered'

    UNION ALL

    SELECT sc.stay_id, pr.starttime, COALESCE(pr.stoptime, pr.starttime + INTERVAL '24 hours') AS endtime, 'LMWH' AS med_type
    FROM tmp_sic_base sc JOIN mimiciv_hosp.prescriptions pr ON sc.hadm_id = pr.hadm_id
    WHERE pr.drug ~* 'enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin'
      AND pr.route ~* 'sc|sq|subq|subcutaneous'

    UNION ALL

    SELECT sc.stay_id, em.charttime AS starttime, em.charttime + INTERVAL '24 hours' AS endtime, 'LMWH' AS med_type
    FROM tmp_sic_base sc
    JOIN mimiciv_hosp.emar em ON sc.hadm_id = em.hadm_id
    JOIN mimiciv_hosp.emar_detail emd ON em.emar_id = emd.emar_id
    WHERE emd.product_description ~* 'enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin'
      AND em.event_txt = 'Administered'

    UNION ALL

    SELECT sc.stay_id, em.charttime AS starttime, em.charttime + INTERVAL '24 hours' AS endtime, 'Other_Anticoag' AS med_type
    FROM tmp_sic_base sc JOIN mimiciv_hosp.emar em ON sc.hadm_id = em.hadm_id
    WHERE em.medication ~* 'warfarin|coumadin|dabigatran|pradaxa|rivaroxaban|xarelto|apixaban|eliquis|edoxaban|savaysa|argatroban|bivalirudin|angiomax' AND em.event_txt = 'Administered'

    UNION ALL

    SELECT sc.stay_id, ie.starttime, ie.endtime, 'PPI' AS med_type
    FROM tmp_sic_base sc JOIN mimiciv_icu.inputevents ie ON sc.stay_id = ie.stay_id
    WHERE ie.itemid IN (225910) AND ie.amount > 0 AND ie.statusdescription != 'Rewritten'

    UNION ALL

    SELECT sc.stay_id, em.charttime AS starttime, em.charttime + INTERVAL '24 hours' AS endtime, 'PPI' AS med_type
    FROM tmp_sic_base sc JOIN mimiciv_hosp.emar em ON sc.hadm_id = em.hadm_id
    WHERE em.medication ~* 'omeprazole|pantoprazole|lansoprazole|esomeprazole|protonix|prilosec|nexium' AND em.event_txt = 'Administered'

    UNION ALL

    SELECT sc.stay_id, em.charttime AS starttime, em.charttime + INTERVAL '24 hours' AS endtime, 'Neutral_Vitamin' AS med_type
    FROM tmp_sic_base sc JOIN mimiciv_hosp.emar em ON sc.hadm_id = em.hadm_id
    WHERE em.medication ~* 'folic acid|cyanocobalamin|vitamin b12|multivitamin' AND em.event_txt = 'Administered';

CREATE INDEX idx_tte_meds_detail_stay ON tte_medications_detail(stay_id);

CREATE TEMP TABLE tte_medications AS
WITH ordered_meds AS (

    SELECT stay_id, med_type, starttime, endtime,
           MAX(endtime) OVER (
               PARTITION BY stay_id, med_type
               ORDER BY starttime, endtime
               ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
           ) as running_max_end
    FROM tte_medications_detail
),
group_meds AS (

    SELECT stay_id, med_type, starttime, endtime,
           SUM(CASE WHEN starttime > running_max_end THEN 1 ELSE 0 END) OVER (
               PARTITION BY stay_id, med_type
               ORDER BY starttime, endtime
           ) as grp
    FROM ordered_meds
),
merged_intervals AS (

    SELECT stay_id, med_type,
           MIN(starttime) AS real_start,
           MAX(endtime) AS real_end
    FROM group_meds
    GROUP BY stay_id, med_type, grp
)

SELECT stay_id, med_type,
       MIN(real_start) AS first_dose_time,
       MAX(real_end) AS last_dose_time,

       SUM(GREATEST(EXTRACT(EPOCH FROM (real_end - real_start))/3600.0, 1.0)) AS duration_hours
FROM merged_intervals
GROUP BY stay_id, med_type;

CREATE TEMP TABLE tte_hemostatic_detail AS

    SELECT sc.stay_id, sc.t0, ie.starttime, ie.endtime,
           CASE WHEN ie.itemid = 220970 THEN 'FFP'
                WHEN ie.itemid = 225170 THEN 'Platelets'
                WHEN ie.itemid = 225171 THEN 'Cryoprecipitate'
                WHEN ie.itemid IN (225168, 227070) THEN 'PRBC'
           END AS hemo_type
    FROM tmp_sic_base sc
    JOIN mimiciv_icu.inputevents ie ON sc.stay_id = ie.stay_id
    WHERE ie.itemid IN (220970, 225170, 225171, 225168, 227070)
      AND ie.amount > 0
      AND ie.statusdescription != 'Rewritten'

    UNION ALL

    SELECT sc.stay_id, sc.t0, em.charttime AS starttime, em.charttime + INTERVAL '1 hour' AS endtime,
           CASE WHEN COALESCE(em.medication, '') || ' ' || COALESCE(emd.product_description, '') ~* 'prothrombin complex|kcentra|profilnine|bebulin|factor ix complex' THEN 'PCC'
                WHEN COALESCE(em.medication, '') || ' ' || COALESCE(emd.product_description, '') ~* 'vitamin k|phytonadione|mephyton' THEN 'Vitamin_K'
                WHEN COALESCE(em.medication, '') || ' ' || COALESCE(emd.product_description, '') ~* 'tranexamic acid|cyklokapron|lysteda|aminocaproic acid|amicar' THEN 'Antifibrinolytic'
                WHEN COALESCE(em.medication, '') || ' ' || COALESCE(emd.product_description, '') ~* 'protamine' THEN 'Protamine'
                WHEN COALESCE(em.medication, '') || ' ' || COALESCE(emd.product_description, '') ~* 'fibrinogen|riastap|fibryga' THEN 'Fibrinogen_Concentrate'
                WHEN COALESCE(em.medication, '') || ' ' || COALESCE(emd.product_description, '') ~* 'factor viia|novoseven|rfviia|recombinant factor vii' THEN 'rFVIIa'
           END AS hemo_type
    FROM tmp_sic_base sc
    JOIN mimiciv_hosp.emar em ON sc.hadm_id = em.hadm_id
    LEFT JOIN mimiciv_hosp.emar_detail emd ON em.emar_id = emd.emar_id
WHERE em.event_txt = 'Administered'
  AND COALESCE(em.medication, '') || ' ' || COALESCE(emd.product_description, '') ~* 'prothrombin complex|kcentra|profilnine|bebulin|factor ix complex|vitamin k|phytonadione|mephyton|tranexamic acid|cyklokapron|lysteda|aminocaproic acid|amicar|protamine|fibrinogen|riastap|fibryga|factor viia|novoseven|rfviia|recombinant factor vii'
    UNION ALL

    SELECT sc.stay_id, sc.t0, pr.starttime, COALESCE(pr.stoptime, pr.starttime + INTERVAL '1 hour') AS endtime,
           CASE WHEN pr.drug ~* 'prothrombin complex|kcentra|profilnine|bebulin|factor ix complex' THEN 'PCC'
                WHEN pr.drug ~* 'vitamin k|phytonadione|mephyton' THEN 'Vitamin_K'
                WHEN pr.drug ~* 'tranexamic acid|cyklokapron|lysteda|aminocaproic acid|amicar' THEN 'Antifibrinolytic'
                WHEN pr.drug ~* 'protamine' THEN 'Protamine'
                WHEN pr.drug ~* 'fibrinogen|riastap|fibryga' THEN 'Fibrinogen_Concentrate'
                WHEN pr.drug ~* 'factor viia|novoseven|rfviia|recombinant factor vii' THEN 'rFVIIa'
           END AS hemo_type
    FROM tmp_sic_base sc
    JOIN mimiciv_hosp.prescriptions pr ON sc.hadm_id = pr.hadm_id
    WHERE pr.drug ~* 'prothrombin complex|kcentra|profilnine|bebulin|factor ix complex|vitamin k|phytonadione|mephyton|tranexamic acid|cyklokapron|lysteda|aminocaproic acid|amicar|protamine|fibrinogen|riastap|fibryga|factor viia|novoseven|rfviia|recombinant factor vii';

CREATE INDEX idx_hemo_detail_stay ON tte_hemostatic_detail(stay_id);

CREATE TEMP TABLE tmp_bleeding_events AS
WITH

prbc_raw AS (
    SELECT
        sc.stay_id,
        ie.starttime AS charttime,
        ie.amount AS prbc_ml,
        (ie.amount / 300.0) AS prbc_units
    FROM tmp_sic_base sc
    JOIN mimiciv_icu.inputevents ie ON sc.stay_id = ie.stay_id
    WHERE ie.itemid IN (225168, 227070)
      AND ie.starttime >= sc.t0
      AND ie.amount > 0
      AND ie.statusdescription != 'Rewritten'
),

prbc_rolling AS (
    SELECT
        stay_id,
        charttime AS bleed_time,
        SUM(prbc_units) OVER (
            PARTITION BY stay_id
            ORDER BY EXTRACT(EPOCH FROM charttime)
            RANGE BETWEEN 86400 PRECEDING AND CURRENT ROW
        ) AS rolling_units_24h
    FROM prbc_raw
),

prbc_events AS (
    SELECT stay_id, MIN(bleed_time) AS bleed_time
    FROM prbc_rolling
    WHERE rolling_units_24h >= 2.0
    GROUP BY stay_id
),

hb_data AS (
    SELECT
        sc.stay_id,
        le.charttime,
        le.valuenum AS hb_val
    FROM tmp_sic_base sc
    JOIN mimiciv_hosp.labevents le ON sc.subject_id = le.subject_id
    WHERE le.itemid IN (51222, 50811)
      AND le.valuenum IS NOT NULL
      AND le.charttime >= sc.t0
),

hb_drop_events AS (
    SELECT stay_id, MIN(charttime) AS bleed_time
    FROM (
        SELECT
            stay_id,
            charttime,
            hb_val,
            MAX(hb_val) OVER (
                PARTITION BY stay_id
                ORDER BY EXTRACT(EPOCH FROM charttime)
                RANGE BETWEEN 86400 PRECEDING AND CURRENT ROW
            ) AS rolling_max_hb
        FROM hb_data
    ) sub
    WHERE (rolling_max_hb - hb_val) >= 2.0
    GROUP BY stay_id
),

event_combinations AS (
    SELECT
        sc.stay_id,
        p.bleed_time AS prbc_time,
        h.bleed_time AS hb_time
    FROM tmp_sic_base sc
    LEFT JOIN prbc_events p ON sc.stay_id = p.stay_id
    LEFT JOIN hb_drop_events h ON sc.stay_id = h.stay_id
)
SELECT
    stay_id,

    CASE WHEN prbc_time IS NOT NULL AND hb_time IS NOT NULL THEN GREATEST(prbc_time, hb_time) ELSE NULL END AS first_bleed_time,
    CASE WHEN prbc_time IS NOT NULL AND hb_time IS NOT NULL THEN 1 ELSE 0 END AS outcome_bleeding_event

FROM event_combinations;

CREATE TABLE tte_master_dataset AS
WITH pre_exclusion_cohort AS (
    SELECT
        'MIMIC' AS db_source, sc.stay_id, sc.subject_id AS patient_id, sc.t0,
        pat.anchor_age, pat.gender, sc.sofa_at_onset,
        phx.charlson_comorbidity_index_hx AS charlson_comorbidity_index,

        bo.hr_max, bo.sbp_min, bo.map_min, bo.rr_max, bo.temp_max, bo.spo2_min,
        bl.inr_max, bl.pt_max, bl.ptt_max, bl.plt_min, bl.fibrinogen_min, bl.d_dimer_max,
        bl.hgb_min, bl.wbc_max, bl.cr_max, bl.bun_max, bl.bicarb_min, bl.aniongap_max,
        bl.glucose_max, bl.bili_total_max, bl.albumin_min, bl.lac_max, bl.ph_min, bl.pao2_min,
        bl.pf_ratio_min,
        COALESCE(bo.vaso_use_baseline, 0) AS vaso_use_baseline,
        COALESCE(bo.vent_use_baseline, 0) AS vent_use_baseline,
        COALESCE(bo.rrt_use_baseline, 0) AS rrt_use_baseline,
        COALESCE(bo.positive_culture_baseline, 0) AS positive_culture_baseline,

        CASE WHEN sc.deathtime IS NOT NULL AND sc.deathtime <= sc.t0 + INTERVAL '28 days' THEN 1 ELSE 0 END AS outcome_mort_28d,

        CASE WHEN pat.dod IS NOT NULL AND pat.dod <= sc.t0 + INTERVAL '28 days' THEN 1 ELSE 0 END AS outcome_total_mort_28d,

        COALESCE(bld.outcome_bleeding_event, 0) AS outcome_bleeding_event,
        CASE WHEN bld.first_bleed_time IS NOT NULL
             THEN GREATEST(EXTRACT(EPOCH FROM (bld.first_bleed_time - sc.t0))/86400.0, 0)
             ELSE NULL END AS days_to_bleeding,

        CASE WHEN sc.deathtime IS NOT NULL
             THEN GREATEST(EXTRACT(EPOCH FROM (sc.deathtime - sc.t0))/86400.0, 0)
             ELSE NULL END AS days_to_death,

        CASE WHEN COALESCE(sc.deathtime, pat.dod) IS NOT NULL
             THEN GREATEST(EXTRACT(EPOCH FROM (COALESCE(sc.deathtime, pat.dod + INTERVAL '23 hours 59 minutes 59 seconds') - sc.t0))/86400.0, 0)
             ELSE NULL END AS days_to_total_death,

        GREATEST(EXTRACT(EPOCH FROM (sc.dischtime - sc.t0))/86400.0, 0) AS days_to_discharge,
		GREATEST(EXTRACT(EPOCH FROM (sc.outtime - sc.t0))/86400.0, 0) AS days_to_icu_out,

        COALESCE(hep.hep_type_sensitive, 'None') AS hep_type_sensitive,
        hep.hep_total_duration_hr,
        EXTRACT(EPOCH FROM (hep.hep_start_time - sc.t0))/86400.0 AS time_to_heparin_start_days,
        EXTRACT(EPOCH FROM (hep.hep_last_dose_time - sc.t0))/86400.0 AS time_to_heparin_stop_days,

        ppi.ppi_total_duration_hr,
        EXTRACT(EPOCH FROM (ppi.ppi_start_time - sc.t0))/86400.0 AS time_to_ppi_start_days,
        vit.vit_total_duration_hr,
        EXTRACT(EPOCH FROM (vit.vit_start_time - sc.t0))/86400.0 AS time_to_vit_start_days,

        COALESCE(prior_hep.excl_prior_heparin, 0) AS excl_prior_heparin,
        GREATEST(COALESCE(rx_hist.drug_hx, 0), COALESCE(phx.excl_hx_anticoag_icd, 0)) AS excl_drug_hx_rx_pre_t0,
        COALESCE(phx.excl_dic_icd, 0) AS excl_dic_icd,
        GREATEST(COALESCE(phx.excl_chronic_bleed_icd, 0), COALESCE(phx.excl_hx_ich, 0), COALESCE(phx.excl_hx_gi_bleed, 0)) AS excl_chronic_bleed_icd,
        COALESCE(phx.excl_cirrhosis, 0) AS excl_cirrhosis,
	    COALESCE(phx.excl_esrd_icd, 0) AS excl_esrd_icd,
	    COALESCE(b_hemo.baseline_hemo_ffp, 0) AS baseline_hemo_ffp,
        COALESCE(b_hemo.baseline_hemo_plt, 0) AS baseline_hemo_plt,
        COALESCE(b_hemo.baseline_hemo_cryo, 0) AS baseline_hemo_cryo,
        COALESCE(b_hemo.baseline_hemo_pcc, 0) AS baseline_hemo_pcc,
        COALESCE(b_hemo.baseline_hemo_vitk, 0) AS baseline_hemo_vitk,
        COALESCE(b_hemo.baseline_hemo_antifib, 0) AS baseline_hemo_antifib,
        COALESCE(b_hemo.baseline_hemo_protamine, 0) AS baseline_hemo_protamine,

        COALESCE(b_hemo.baseline_hemo_fibrinogen, 0) AS baseline_hemo_fibrinogen,
        COALESCE(b_hemo.baseline_hemo_prbc, 0) AS baseline_hemo_prbc,
        COALESCE(b_hemo.baseline_hemo_rfviia, 0) AS baseline_hemo_rfviia
FROM tmp_sic_base sc
    JOIN mimiciv_hosp.patients pat ON sc.subject_id = pat.subject_id
    LEFT JOIN tmp_baseline_labs bl ON sc.stay_id = bl.stay_id
    LEFT JOIN tmp_baseline_others bo ON sc.stay_id = bo.stay_id
    LEFT JOIN tmp_prior_history_features phx ON sc.stay_id = phx.stay_id
    LEFT JOIN tmp_prior_heparin prior_hep ON sc.stay_id = prior_hep.stay_id
    LEFT JOIN tmp_bleeding_events bld ON sc.stay_id = bld.stay_id
    LEFT JOIN (SELECT stay_id, MIN(first_dose_time) AS hep_start_time, MAX(last_dose_time) AS hep_last_dose_time, SUM(duration_hours) AS hep_total_duration_hr, STRING_AGG(DISTINCT med_type, '+') AS hep_type_sensitive FROM tte_medications WHERE med_type IN ('UFH', 'LMWH') GROUP BY stay_id) hep ON sc.stay_id = hep.stay_id
    LEFT JOIN (SELECT stay_id, MIN(first_dose_time) AS ppi_start_time, MAX(last_dose_time) AS ppi_last_dose_time, SUM(duration_hours) AS ppi_total_duration_hr FROM tte_medications WHERE med_type = 'PPI' GROUP BY stay_id) ppi ON sc.stay_id = ppi.stay_id
    LEFT JOIN (SELECT stay_id, MIN(first_dose_time) AS vit_start_time, MAX(last_dose_time) AS vit_last_dose_time, SUM(duration_hours) AS vit_total_duration_hr FROM tte_medications WHERE med_type = 'Neutral_Vitamin' GROUP BY stay_id) vit ON sc.stay_id = vit.stay_id
    LEFT JOIN (SELECT sc.hadm_id, 1 as drug_hx FROM tmp_sic_base sc JOIN mimiciv_hosp.prescriptions pr ON sc.hadm_id = pr.hadm_id WHERE LOWER(drug) SIMILAR TO '%(warfarin|dabigatran|rivaroxaban|apixaban|edoxaban)%' AND pr.starttime < sc.t0 GROUP BY sc.hadm_id) rx_hist ON sc.hadm_id = rx_hist.hadm_id

LEFT JOIN (
        SELECT
            stay_id,
            MAX(CASE WHEN hemo_type = 'FFP' THEN 1 ELSE 0 END) AS baseline_hemo_ffp,
            MAX(CASE WHEN hemo_type = 'Platelets' THEN 1 ELSE 0 END) AS baseline_hemo_plt,
            MAX(CASE WHEN hemo_type = 'Cryoprecipitate' THEN 1 ELSE 0 END) AS baseline_hemo_cryo,
            MAX(CASE WHEN hemo_type = 'PCC' THEN 1 ELSE 0 END) AS baseline_hemo_pcc,
            MAX(CASE WHEN hemo_type = 'Vitamin_K' THEN 1 ELSE 0 END) AS baseline_hemo_vitk,
            MAX(CASE WHEN hemo_type = 'Antifibrinolytic' THEN 1 ELSE 0 END) AS baseline_hemo_antifib,
            MAX(CASE WHEN hemo_type = 'Protamine' THEN 1 ELSE 0 END) AS baseline_hemo_protamine,

            MAX(CASE WHEN hemo_type = 'Fibrinogen_Concentrate' THEN 1 ELSE 0 END) AS baseline_hemo_fibrinogen,
            MAX(CASE WHEN hemo_type = 'PRBC' THEN 1 ELSE 0 END) AS baseline_hemo_prbc,
            MAX(CASE WHEN hemo_type = 'rFVIIa' THEN 1 ELSE 0 END) AS baseline_hemo_rfviia
        FROM tte_hemostatic_detail
        WHERE starttime BETWEEN t0 - INTERVAL '24 hours' AND t0
        GROUP BY stay_id
    ) b_hemo ON sc.stay_id = b_hemo.stay_id
)
SELECT * FROM pre_exclusion_cohort
WHERE anchor_age >= 18
  AND excl_prior_heparin = 0 AND excl_drug_hx_rx_pre_t0 = 0 AND excl_dic_icd = 0
  AND excl_chronic_bleed_icd = 0 AND excl_cirrhosis = 0 AND excl_esrd_icd = 0;

CREATE TEMP TABLE tte_daily_spine AS
WITH day_series AS (SELECT generate_series(0, 28) AS day_index)
SELECT
    sc.stay_id,
    sc.t0,
    ds.day_index,
    sc.patient_id,
    sc.t0 + (ds.day_index || ' days')::interval AS day_start,
    sc.t0 + ((ds.day_index + 1) || ' days')::interval AS day_end,

    LEAST(
        sc.t0 + ((ds.day_index + 1) || ' days')::interval,
        CASE WHEN sc.outcome_bleeding_event = 1 THEN sc.t0 + (sc.days_to_bleeding || ' days')::interval ELSE sc.t0 + INTERVAL '28 days' END,
        CASE WHEN sc.outcome_mort_28d = 1 THEN sc.t0 + (sc.days_to_death || ' days')::interval ELSE sc.t0 + INTERVAL '28 days' END,
        CASE WHEN sc.days_to_discharge IS NOT NULL THEN sc.t0 + (sc.days_to_discharge || ' days')::interval ELSE sc.t0 + INTERVAL '28 days' END
    ) AS effective_day_end
FROM tte_master_dataset sc
CROSS JOIN day_series ds
WHERE sc.t0 + (ds.day_index || ' days')::interval <= sc.t0 + INTERVAL '28 days';

CREATE INDEX idx_spine_stay_day ON tte_daily_spine(stay_id, day_index);
CREATE INDEX idx_spine_patient ON tte_daily_spine(patient_id);

CREATE TEMP TABLE tte_time_varying AS

WITH cohort_labs AS (
    SELECT sc.stay_id, sc.subject_id, le.charttime, le.itemid, le.valuenum
    FROM tmp_sic_base sc
    JOIN mimiciv_hosp.labevents le ON sc.subject_id = le.subject_id
    WHERE le.charttime BETWEEN sc.t0 AND sc.t0 + INTERVAL '28 days'
      AND le.itemid IN (51265, 51237, 51275, 51214, 51196, 50912, 50885, 50813, 50821, 50816)
),
daily_labs AS (
    SELECT sp.stay_id, sp.day_index,
           MIN(le.valuenum) FILTER (WHERE le.itemid = 51265) AS daily_plt_min,
           MAX(le.valuenum) FILTER (WHERE le.itemid = 51237) AS daily_inr_max,
           MAX(le.valuenum) FILTER (WHERE le.itemid = 51275) AS daily_ptt_max,
           MIN(le.valuenum) FILTER (WHERE le.itemid = 51214) AS daily_fibrinogen_min,
           MAX(le.valuenum) FILTER (WHERE le.itemid = 51196) AS daily_d_dimer_max,
           MAX(le.valuenum) FILTER (WHERE le.itemid = 50912) AS daily_cr_max,
           MAX(le.valuenum) FILTER (WHERE le.itemid = 50885) AS daily_bili_max,
           MAX(le.valuenum) FILTER (WHERE le.itemid = 50813) AS daily_lac_max,
           MIN(le.valuenum) FILTER (WHERE le.itemid = 50821) AS daily_pao2_min,
           MAX(CASE WHEN le.itemid = 50816 THEN
                   CASE WHEN le.valuenum <= 1.0 AND le.valuenum > 0 THEN le.valuenum * 100.0 ELSE le.valuenum END
               ELSE NULL END) AS daily_fio2_max
    FROM tte_daily_spine sp

    JOIN cohort_labs le ON sp.stay_id = le.stay_id
         AND le.charttime >= sp.day_start AND le.charttime < sp.effective_day_end
    GROUP BY sp.stay_id, sp.day_index
),
daily_vaso AS (
    SELECT sp.stay_id, sp.day_index, 1 AS daily_vaso_use
    FROM tte_daily_spine sp
    JOIN (
        SELECT stay_id, starttime, endtime FROM mimiciv_derived.norepinephrine
        UNION ALL SELECT stay_id, starttime, endtime FROM mimiciv_derived.epinephrine
        UNION ALL SELECT stay_id, starttime, endtime FROM mimiciv_derived.dopamine
        UNION ALL SELECT stay_id, starttime, endtime FROM mimiciv_derived.vasopressin
        UNION ALL SELECT stay_id, starttime, endtime FROM mimiciv_derived.phenylephrine
    ) vaso ON sp.stay_id = vaso.stay_id AND vaso.starttime < sp.effective_day_end AND vaso.endtime > sp.day_start
    GROUP BY sp.stay_id, sp.day_index
),
daily_vent AS (
    SELECT sp.stay_id, sp.day_index, 1 AS daily_vent_use
    FROM tte_daily_spine sp
    JOIN mimiciv_derived.ventilation vent ON sp.stay_id = vent.stay_id
         AND vent.starttime < sp.effective_day_end AND vent.endtime > sp.day_start
    GROUP BY sp.stay_id, sp.day_index
),
daily_rrt AS (
    SELECT sp.stay_id, sp.day_index, 1 AS daily_rrt_use
    FROM tte_daily_spine sp
    JOIN mimiciv_icu.procedureevents rrt ON sp.stay_id = rrt.stay_id
         AND rrt.itemid IN (225441, 225802, 225803, 225805, 225809, 225955, 224299)
         AND rrt.starttime < sp.effective_day_end AND rrt.endtime > sp.day_start
    GROUP BY sp.stay_id, sp.day_index
),
daily_meds AS (
    SELECT sp.stay_id, sp.day_index,
           MAX(CASE WHEN hep.med_type IN ('UFH', 'LMWH') THEN 1 ELSE 0 END) AS daily_heparin_use,
           MAX(CASE WHEN hep.med_type = 'PPI' THEN 1 ELSE 0 END) AS daily_ppi_use,
           MAX(CASE WHEN hep.med_type = 'Neutral_Vitamin' THEN 1 ELSE 0 END) AS daily_vit_use
    FROM tte_daily_spine sp
    JOIN tte_medications_detail hep ON sp.stay_id = hep.stay_id
         AND hep.starttime < sp.effective_day_end AND hep.endtime > sp.day_start
    GROUP BY sp.stay_id, sp.day_index
),
daily_hemostatic AS (
    SELECT sp.stay_id, sp.day_index,
           MAX(CASE WHEN h.hemo_type = 'FFP' THEN 1 ELSE 0 END) AS daily_hemo_ffp,
           MAX(CASE WHEN h.hemo_type = 'Platelets' THEN 1 ELSE 0 END) AS daily_hemo_plt,
           MAX(CASE WHEN h.hemo_type = 'Cryoprecipitate' THEN 1 ELSE 0 END) AS daily_hemo_cryo,
           MAX(CASE WHEN h.hemo_type = 'PCC' THEN 1 ELSE 0 END) AS daily_hemo_pcc,
           MAX(CASE WHEN h.hemo_type = 'Vitamin_K' THEN 1 ELSE 0 END) AS daily_hemo_vitk,
           MAX(CASE WHEN h.hemo_type = 'Antifibrinolytic' THEN 1 ELSE 0 END) AS daily_hemo_antifib,
           MAX(CASE WHEN h.hemo_type = 'Protamine' THEN 1 ELSE 0 END) AS daily_hemo_protamine,
           MAX(CASE WHEN h.hemo_type = 'Fibrinogen_Concentrate' THEN 1 ELSE 0 END) AS daily_hemo_fibrinogen,
           MAX(CASE WHEN h.hemo_type = 'PRBC' THEN 1 ELSE 0 END) AS daily_hemo_prbc,
           MAX(CASE WHEN h.hemo_type = 'rFVIIa' THEN 1 ELSE 0 END) AS daily_hemo_rfviia
    FROM tte_daily_spine sp
    JOIN tte_hemostatic_detail h ON sp.stay_id = h.stay_id
         AND h.starttime < sp.effective_day_end AND h.endtime > sp.day_start
    GROUP BY sp.stay_id, sp.day_index
)
SELECT sp.stay_id, sp.day_index,
       l.daily_plt_min, l.daily_inr_max, l.daily_ptt_max, l.daily_fibrinogen_min,
       l.daily_d_dimer_max, l.daily_cr_max, l.daily_bili_max, l.daily_lac_max,
       l.daily_pao2_min, l.daily_fio2_max,
       COALESCE(vs.daily_vaso_use, 0) AS daily_vaso_use,
       COALESCE(vt.daily_vent_use, 0) AS daily_vent_use,
       COALESCE(r.daily_rrt_use, 0) AS daily_rrt_use,
       COALESCE(m.daily_heparin_use, 0) AS daily_heparin_use,
       COALESCE(m.daily_ppi_use, 0) AS daily_ppi_use,
	   COALESCE(m.daily_vit_use, 0) AS daily_vit_use,
       COALESCE(dh.daily_hemo_ffp, 0) AS daily_hemo_ffp,
       COALESCE(dh.daily_hemo_plt, 0) AS daily_hemo_plt,
       COALESCE(dh.daily_hemo_cryo, 0) AS daily_hemo_cryo,
       COALESCE(dh.daily_hemo_pcc, 0) AS daily_hemo_pcc,
       COALESCE(dh.daily_hemo_vitk, 0) AS daily_hemo_vitk,
       COALESCE(dh.daily_hemo_antifib, 0) AS daily_hemo_antifib,
       COALESCE(dh.daily_hemo_protamine, 0) AS daily_hemo_protamine,
       COALESCE(dh.daily_hemo_fibrinogen, 0) AS daily_hemo_fibrinogen,
       COALESCE(dh.daily_hemo_prbc, 0) AS daily_hemo_prbc,
       COALESCE(dh.daily_hemo_rfviia, 0) AS daily_hemo_rfviia
FROM tte_daily_spine sp
LEFT JOIN daily_labs l ON sp.stay_id = l.stay_id AND sp.day_index = l.day_index
LEFT JOIN daily_vaso vs ON sp.stay_id = vs.stay_id AND sp.day_index = vs.day_index
LEFT JOIN daily_vent vt ON sp.stay_id = vt.stay_id AND sp.day_index = vt.day_index
LEFT JOIN daily_rrt r ON sp.stay_id = r.stay_id AND sp.day_index = r.day_index
LEFT JOIN daily_meds m ON sp.stay_id = m.stay_id AND sp.day_index = m.day_index
LEFT JOIN daily_hemostatic dh ON sp.stay_id = dh.stay_id AND sp.day_index = dh.day_index;

CREATE TABLE tte_long_dataset AS
SELECT
    b.*,
    t.day_index,
    t.daily_plt_min, t.daily_inr_max, t.daily_ptt_max, t.daily_fibrinogen_min,
    t.daily_d_dimer_max, t.daily_cr_max, t.daily_bili_max, t.daily_lac_max,

    t.daily_vaso_use, t.daily_vent_use, t.daily_rrt_use,
    t.daily_heparin_use, t.daily_ppi_use, t.daily_vit_use,
    t.daily_hemo_ffp, t.daily_hemo_plt, t.daily_hemo_cryo, t.daily_hemo_pcc,
    t.daily_hemo_vitk, t.daily_hemo_antifib, t.daily_hemo_protamine,

    t.daily_hemo_fibrinogen, t.daily_hemo_prbc,
    t.daily_hemo_rfviia,

    CASE WHEN t.daily_fio2_max > 0 THEN t.daily_pao2_min / (t.daily_fio2_max / 100.0) ELSE NULL END AS daily_pf_ratio,

    t.day_index AS tstart,

    GREATEST(
        t.day_index + 0.001,
        LEAST(
            t.day_index + 1.0,
            CASE WHEN b.outcome_bleeding_event = 1 THEN b.days_to_bleeding ELSE 999.0 END,
            CASE WHEN b.outcome_mort_28d = 1 THEN b.days_to_death ELSE 999.0 END,
            CASE WHEN b.outcome_total_mort_28d = 1 THEN b.days_to_total_death ELSE 999.0 END,
            CASE WHEN b.days_to_discharge IS NOT NULL THEN b.days_to_discharge ELSE 999.0 END,
            28.0
        )
    ) AS tstop,

    CASE
        WHEN b.outcome_bleeding_event = 1
             AND b.days_to_bleeding > t.day_index
             AND b.days_to_bleeding <= (t.day_index + 1.0)
             AND (b.outcome_mort_28d = 0 OR b.days_to_bleeding <= b.days_to_death) THEN 1
        WHEN b.outcome_mort_28d = 1
             AND b.days_to_death > t.day_index
             AND b.days_to_death <= (t.day_index + 1.0)
             AND (b.outcome_bleeding_event = 0 OR b.days_to_death < b.days_to_bleeding) THEN 2
        ELSE 0
    END AS competing_risk_status_hosp,

    CASE
        WHEN b.outcome_bleeding_event = 1
             AND b.days_to_bleeding > t.day_index
             AND b.days_to_bleeding <= (t.day_index + 1.0)
             AND (b.outcome_total_mort_28d = 0 OR b.days_to_bleeding <= b.days_to_total_death) THEN 1
        WHEN b.outcome_total_mort_28d = 1
             AND b.days_to_total_death > t.day_index
             AND b.days_to_total_death <= (t.day_index + 1.0)
             AND (b.outcome_bleeding_event = 0 OR b.days_to_total_death < b.days_to_bleeding) THEN 2
        ELSE 0
    END AS competing_risk_status_total

FROM tte_master_dataset b
JOIN tte_time_varying t ON b.stay_id = t.stay_id

WHERE t.day_index < GREATEST(
    0.001,
    LEAST(
        COALESCE(b.days_to_bleeding, 28.0),
        COALESCE(b.days_to_total_death, 28.0),
        COALESCE(b.days_to_discharge, 28.0),
        28.0
    )
)
AND t.day_index >= 0;

COMMIT;
