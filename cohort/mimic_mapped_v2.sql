-- v2.1.0
BEGIN READ ONLY; SET LOCAL work_mem='256MB'; SET LOCAL jit=off; SET LOCAL enable_nestloop=off; SET LOCAL enable_mergejoin=off; SET LOCAL max_parallel_workers_per_gather=0;
COPY (WITH mimic_sic_cohort AS MATERIALIZED (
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
SELECT * FROM ranked_output
),
tmp_sic_base AS MATERIALIZED (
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
SELECT * FROM ranked_stays WHERE seq_num = 1
),
tmp_baseline_labs AS MATERIALIZED (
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
FROM raw_labs
),
tmp_baseline_others AS MATERIALIZED (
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
GROUP BY sc.stay_id
),
tmp_prior_history_features AS MATERIALIZED (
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
GROUP BY sc.stay_id, c.cci_score
),
tmp_prior_heparin AS MATERIALIZED (
SELECT sc.stay_id, 1 AS excl_prior_heparin FROM tmp_sic_base sc
JOIN mimiciv_icu.inputevents ie ON sc.stay_id = ie.stay_id
WHERE ie.itemid IN (225152, 225975) AND ie.starttime < sc.t0 AND ie.amount > 0 AND ie.statusdescription != 'Rewritten'
UNION
SELECT sc.stay_id, 1 AS excl_prior_heparin FROM tmp_sic_base sc
JOIN mimiciv_hosp.emar em ON sc.hadm_id = em.hadm_id
WHERE LOWER(em.medication) SIMILAR TO '%(heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin)%'
  AND em.medication !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming' AND em.event_txt = 'Administered' AND em.charttime < sc.t0
),
tte_medications_detail AS MATERIALIZED (
SELECT sc.stay_id, ie.starttime, ie.endtime, 'UFH' AS med_type
    FROM tmp_sic_base sc JOIN mimiciv_icu.inputevents ie ON sc.stay_id = ie.stay_id
    WHERE ie.itemid IN (225152, 225975) AND ie.amount > 0 AND ie.statusdescription != 'Rewritten'

    UNION ALL

    SELECT sc.stay_id, em.charttime AS starttime, em.charttime + INTERVAL '24 hours' AS endtime,
        CASE WHEN em.medication ~* 'enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' THEN 'LMWH' ELSE 'UFH' END AS med_type
    FROM tmp_sic_base sc JOIN mimiciv_hosp.emar em ON sc.hadm_id = em.hadm_id
    WHERE em.medication ~* 'heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin'
      AND em.medication !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming' AND em.event_txt = 'Administered'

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
    WHERE em.medication ~* 'folic acid|cyanocobalamin|vitamin b12|multivitamin' AND em.event_txt = 'Administered'
),
tte_medications AS MATERIALIZED (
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
GROUP BY stay_id, med_type
),
tte_hemostatic_detail AS MATERIALIZED (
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
    WHERE pr.drug ~* 'prothrombin complex|kcentra|profilnine|bebulin|factor ix complex|vitamin k|phytonadione|mephyton|tranexamic acid|cyklokapron|lysteda|aminocaproic acid|amicar|protamine|fibrinogen|riastap|fibryga|factor viia|novoseven|rfviia|recombinant factor vii'
),
tmp_bleeding_events AS MATERIALIZED (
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

FROM event_combinations
),
pre_ex AS MATERIALIZED (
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

),
tte_master_dataset AS MATERIALIZED (
SELECT * FROM pre_ex WHERE anchor_age >= 18 
  AND excl_prior_heparin = 0 AND excl_drug_hx_rx_pre_t0 = 0 AND excl_dic_icd = 0
  AND excl_chronic_bleed_icd = 0 AND excl_cirrhosis = 0 AND excl_esrd_icd = 0
),
endpoint_clock AS MATERIALIZED (SELECT m.stay_id,m.t0,m.patient_id,m.days_to_bleeding,
            CASE WHEN a.hospital_expire_flag=1 AND a.deathtime IS NOT NULL THEN a.deathtime ELSE a.dischtime END AS end_at,
            CASE WHEN m.outcome_bleeding_event=1 THEN m.t0 + round(m.days_to_bleeding*86400)*interval '1 second' END AS bleed_at
            FROM tte_master_dataset m JOIN mimiciv_icu.icustays i USING(stay_id)
            JOIN mimiciv_hosp.admissions a ON i.hadm_id=a.hadm_id),
tte_daily_spine AS MATERIALIZED (
SELECT s.stay_id,s.t0,s.patient_id,d.day_index,
       s.t0+d.day_index*interval '1 day' AS day_start,
       s.t0+(d.day_index+1)*interval '1 day' AS day_end,
       least(s.end_at,s.t0+(d.day_index+1)*interval '1 day') AS effective_day_end,
       least(s.end_at,s.bleed_at,s.t0+(d.day_index+1)*interval '1 day') AS bleeding_end
FROM endpoint_clock s CROSS JOIN generate_series(0,27) d(day_index)
WHERE d.day_index<greatest(0.0000001,extract(epoch from (s.end_at-s.t0))/86400)
),
tte_time_varying AS MATERIALIZED (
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
           MAX(CASE WHEN hep.med_type IN ('UFH','LMWH') AND hep.starttime<sp.bleeding_end THEN 1 ELSE 0 END) AS bleed_hep,
           MAX(CASE WHEN hep.med_type='PPI' AND hep.starttime<sp.bleeding_end THEN 1 ELSE 0 END) AS bleed_ppi,
           MAX(CASE WHEN hep.med_type='UFH' THEN 1 ELSE 0 END) AS any_ufh,
           MAX(CASE WHEN hep.med_type='LMWH' THEN 1 ELSE 0 END) AS any_lmwh,
           MAX(CASE WHEN hep.med_type='UFH' AND hep.starttime<sp.bleeding_end THEN 1 ELSE 0 END) AS bleed_ufh,
           MAX(CASE WHEN hep.med_type='LMWH' AND hep.starttime<sp.bleeding_end THEN 1 ELSE 0 END) AS bleed_lmwh,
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
       coalesce(m.bleed_hep,0) AS bleed_hep,coalesce(m.bleed_ppi,0) AS bleed_ppi,
       coalesce(m.any_ufh,0) AS any_ufh,coalesce(m.any_lmwh,0) AS any_lmwh,
       coalesce(m.bleed_ufh,0) AS bleed_ufh,coalesce(m.bleed_lmwh,0) AS bleed_lmwh,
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
LEFT JOIN daily_hemostatic dh ON sp.stay_id = dh.stay_id AND sp.day_index = dh.day_index
)
,
meta AS (SELECT b.stay_id,b.days_to_death AS db_death,b.days_to_discharge AS db_discharge,b.days_to_bleeding AS db_bleed,b.outcome_mort_28d AS db_flag,a.hospital_expire_flag AS hospital_death,0 AS hospital_status_conflict,extract(epoch from (a.deathtime-b.t0))/86400 AS signed_death,extract(epoch from (a.dischtime-b.t0))/86400 AS signed_discharge FROM tte_master_dataset b JOIN mimiciv_icu.icustays c ON b.stay_id=c.stay_id JOIN mimiciv_hosp.admissions a ON c.hadm_id=a.hadm_id)
SELECT 1 AS kind,row_to_json(b)::text AS payload FROM pre_ex b UNION ALL SELECT 2,row_to_json(d)::text FROM tte_time_varying d UNION ALL SELECT 3,row_to_json(d)::text FROM meta d) TO STDOUT WITH CSV HEADER;
COMMIT;
