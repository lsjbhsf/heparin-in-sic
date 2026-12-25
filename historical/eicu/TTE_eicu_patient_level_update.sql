-- v2.1.0
BEGIN;
SET LOCAL search_path TO sic_rebuild,public;
DO $$ BEGIN IF current_schema() IS DISTINCT FROM 'sic_rebuild' THEN RAISE EXCEPTION 'Create the empty sic_rebuild schema in a separate working copy'; END IF; END $$;


CREATE TEMP TABLE tmp_sic_base AS
WITH ranked_stays AS (
    SELECT
        o.stay_id,
        o.sic_onset_offset AS t0,
        o.sofa_at_onset,
        pt.uniquepid AS subject_id,
        pt.patienthealthsystemstayid AS hadm_id,
        pt.hospitaladmitoffset,
        pt.unitdischargeoffset,
        pt.hospitaldischargeoffset,
        pt.unitdischargestatus,
        pt.hospitaldischargestatus,
        CASE WHEN pt.age = '> 89' THEN 90 ELSE CAST(NULLIF(pt.age, '') AS NUMERIC) END AS anchor_age,
        pt.gender,
        pt.hospitalid,
        ROW_NUMBER() OVER (PARTITION BY pt.uniquepid ORDER BY pt.hospitaladmitoffset, pt.unitvisitnumber, (f.stay_id IS NULL), o.stay_id) as seq_num
    FROM final_eicu_sic_onset o
    JOIN public.patient pt ON o.stay_id = pt.patientunitstayid LEFT JOIN public.tte_master_dataset f ON f.stay_id=o.stay_id
)
SELECT * FROM ranked_stays WHERE seq_num = 1;

CREATE INDEX idx_tmp_base_stay_eicu ON tmp_sic_base(stay_id);
CREATE INDEX idx_tmp_base_hadm_eicu ON tmp_sic_base(hadm_id);

CREATE TEMP TABLE tmp_baseline_labs AS
WITH piv_lab AS (
    SELECT sc.stay_id,
        MAX(le.inr) AS inr_max, MIN(le.platelets) AS plt_min, MIN(le.hemoglobin) AS hgb_min,
        MAX(le.wbc) AS wbc_max, MAX(le.creatinine) AS cr_max, MAX(le.bun) AS bun_max,
        MIN(le.bicarbonate) AS bicarb_min, MAX(le.glucose) AS glucose_max,
        MAX(le.bilirubin) AS bili_total_max, MIN(le.albumin) AS albumin_min,
        MAX(le.lactate) AS lac_max_pivoted
    FROM tmp_sic_base sc
    JOIN public.pivoted_lab le ON sc.stay_id = le.patientunitstayid
    WHERE le.chartoffset BETWEEN sc.t0 - 1440 AND sc.t0
    GROUP BY sc.stay_id
),
raw_l AS (
    SELECT sc.stay_id,
        MAX(CASE WHEN LOWER(raw_lab.labname) IN ('pt', 'prothrombin time') THEN raw_lab.labresult END) AS pt_max,
        MAX(CASE WHEN LOWER(raw_lab.labname) IN ('ptt', 'aptt', 'activated partial thromboplastin time') THEN raw_lab.labresult END) AS ptt_max,
        MIN(CASE WHEN LOWER(raw_lab.labname) IN ('fibrinogen') THEN raw_lab.labresult END) AS fibrinogen_min,
        MAX(CASE WHEN LOWER(raw_lab.labname) IN ('d-dimer', 'd dimer') THEN raw_lab.labresult END) AS d_dimer_max,
        MAX(CASE WHEN LOWER(raw_lab.labname) IN ('anion gap') THEN raw_lab.labresult END) AS aniongap_max_lab,
        MIN(CASE WHEN LOWER(raw_lab.labname) IN ('ph') THEN raw_lab.labresult END) AS ph_min_lab,
        MAX(CASE WHEN LOWER(raw_lab.labname) IN ('lactate') THEN raw_lab.labresult END) AS lac_max_lab
    FROM tmp_sic_base sc
    JOIN public.lab raw_lab ON sc.stay_id = raw_lab.patientunitstayid
    WHERE raw_lab.labresultoffset BETWEEN sc.t0 - 1440 AND sc.t0
      AND LOWER(raw_lab.labname) IN ('pt', 'prothrombin time', 'ptt', 'aptt', 'activated partial thromboplastin time', 'fibrinogen', 'd-dimer', 'd dimer', 'anion gap', 'ph', 'lactate')
    GROUP BY sc.stay_id
),
bg AS (
    SELECT sc.stay_id,
           MIN(bg.ph) AS ph_min_bg,
           MIN(bg.pao2) AS pao2_min,
           AVG(bg.pao2) AS pao2_mean,
           MAX(bg.fio2) AS fio2_max_bg,
           AVG(bg.fio2) AS fio2_mean_bg,
           MAX(bg.aniongap) AS aniongap_max_bg
    FROM tmp_sic_base sc
    JOIN public.pivoted_bg bg ON sc.stay_id = bg.patientunitstayid
    WHERE bg.chartoffset BETWEEN sc.t0 - 1440 AND sc.t0
    GROUP BY sc.stay_id
),
resp_fio2 AS (
    SELECT sc.stay_id,
           MAX(CASE WHEN CAST(SUBSTRING(rc.respchartvalue FROM '[0-9]+\.?[0-9]*') AS NUMERIC) > 1.0
                    THEN CAST(SUBSTRING(rc.respchartvalue FROM '[0-9]+\.?[0-9]*') AS NUMERIC) / 100.0
                    WHEN CAST(SUBSTRING(rc.respchartvalue FROM '[0-9]+\.?[0-9]*') AS NUMERIC) BETWEEN 0.2 AND 1.0
                    THEN CAST(SUBSTRING(rc.respchartvalue FROM '[0-9]+\.?[0-9]*') AS NUMERIC) ELSE NULL END) AS fio2_max_rc,
           AVG(CASE WHEN CAST(SUBSTRING(rc.respchartvalue FROM '[0-9]+\.?[0-9]*') AS NUMERIC) > 1.0
                    THEN CAST(SUBSTRING(rc.respchartvalue FROM '[0-9]+\.?[0-9]*') AS NUMERIC) / 100.0
                    WHEN CAST(SUBSTRING(rc.respchartvalue FROM '[0-9]+\.?[0-9]*') AS NUMERIC) BETWEEN 0.2 AND 1.0
                    THEN CAST(SUBSTRING(rc.respchartvalue FROM '[0-9]+\.?[0-9]*') AS NUMERIC) ELSE NULL END) AS fio2_mean_rc
    FROM tmp_sic_base sc
    JOIN public.respiratorycharting rc ON sc.stay_id = rc.patientunitstayid
    WHERE rc.respchartoffset BETWEEN sc.t0 - 1440 AND sc.t0
      AND LOWER(rc.respchartvaluelabel) LIKE '%fio2%' AND SUBSTRING(rc.respchartvalue FROM '[0-9]+\.?[0-9]*') IS NOT NULL
    GROUP BY sc.stay_id
)
SELECT sc.stay_id, p.inr_max, r.pt_max, r.ptt_max, p.plt_min, r.fibrinogen_min, r.d_dimer_max, p.hgb_min, p.wbc_max, p.cr_max, p.bun_max, p.bicarb_min,
       GREATEST(b.aniongap_max_bg, r.aniongap_max_lab) AS aniongap_max,
       p.glucose_max, p.bili_total_max, p.albumin_min,
       GREATEST(p.lac_max_pivoted, r.lac_max_lab) AS lac_max,
       LEAST(b.ph_min_bg, r.ph_min_lab) AS ph_min,
       b.pao2_min,
       COALESCE(b.fio2_max_bg, rf.fio2_max_rc) AS fio2_max,
       b.pao2_mean,
       COALESCE(b.fio2_mean_bg, rf.fio2_mean_rc) AS fio2_mean,
       CASE WHEN b.pao2_min IS NOT NULL THEN b.pao2_min / NULLIF(COALESCE(b.fio2_max_bg, rf.fio2_max_rc, 0.21), 0) ELSE NULL END AS pf_ratio_min,
       CASE WHEN b.pao2_mean IS NOT NULL THEN b.pao2_mean / NULLIF(COALESCE(b.fio2_mean_bg, rf.fio2_mean_rc, 0.21), 0) ELSE NULL END AS pf_ratio_mean
FROM tmp_sic_base sc
LEFT JOIN piv_lab p ON sc.stay_id = p.stay_id LEFT JOIN raw_l r ON sc.stay_id = r.stay_id
LEFT JOIN bg b ON sc.stay_id = b.stay_id LEFT JOIN resp_fio2 rf ON sc.stay_id = rf.stay_id;

CREATE TEMP TABLE tmp_baseline_others AS
WITH vitals_periodic AS (
    SELECT sc.stay_id, MAX(vp.heartrate) AS hr_max_vp, MAX(vp.respiration) AS rr_max_vp,
           MAX(vp.temperature) AS temp_max_vp, MIN(vp.sao2) AS spo2_min_vp,
           MIN(vp.systemicmean) AS map_min_vp, MIN(vp.systemicsystolic) AS sbp_min_vp
    FROM tmp_sic_base sc JOIN public.vitalperiodic vp ON sc.stay_id = vp.patientunitstayid
    WHERE vp.observationoffset BETWEEN sc.t0 - 1440 AND sc.t0 GROUP BY sc.stay_id
),
vitals_aperiodic AS (
    SELECT sc.stay_id, MIN(va.noninvasivemean) AS map_min_va, MIN(va.noninvasivesystolic) AS sbp_min_va
    FROM tmp_sic_base sc JOIN public.vitalaperiodic va ON sc.stay_id = va.patientunitstayid
    WHERE va.observationoffset BETWEEN sc.t0 - 1440 AND sc.t0 GROUP BY sc.stay_id
),
nurse_charting_vitals AS (
    SELECT sc.stay_id,
        MAX(CASE WHEN LOWER(nc.nursingchartcelltypevallabel) LIKE '%heart rate%' THEN CAST(SUBSTRING(nc.nursingchartvalue FROM '^[0-9]+\.?[0-9]*') AS NUMERIC) END) AS hr_max_nc,
        MAX(CASE WHEN LOWER(nc.nursingchartcelltypevallabel) LIKE '%temperature%' THEN
                    CASE WHEN CAST(SUBSTRING(nc.nursingchartvalue FROM '^[0-9]+\.?[0-9]*') AS NUMERIC) > 90
                    THEN (CAST(SUBSTRING(nc.nursingchartvalue FROM '^[0-9]+\.?[0-9]*') AS NUMERIC) - 32) * 5.0 / 9.0
                    ELSE CAST(SUBSTRING(nc.nursingchartvalue FROM '^[0-9]+\.?[0-9]*') AS NUMERIC) END
                 END) AS temp_max_nc
    FROM tmp_sic_base sc JOIN public.nursecharting nc ON sc.stay_id = nc.patientunitstayid
    WHERE nc.nursingchartoffset BETWEEN sc.t0 - 1440 AND sc.t0 AND nc.nursingchartvalue ~ '^[0-9]+\.?[0-9]*$'
    GROUP BY sc.stay_id
),
intv AS (
    SELECT sc.stay_id,
           MAX(CASE WHEN LOWER(t.treatmentstring) LIKE '%ventilator%' OR LOWER(t.treatmentstring) LIKE '%mechanical ventilation%' THEN 1 ELSE 0 END) AS vent_use,
           MAX(CASE WHEN LOWER(t.treatmentstring) LIKE '%dialysis%' OR LOWER(t.treatmentstring) LIKE '%renal replacement%' OR LOWER(t.treatmentstring) LIKE '%rrt%' THEN 1 ELSE 0 END) AS rrt_use
    FROM tmp_sic_base sc JOIN public.treatment t ON sc.stay_id = t.patientunitstayid WHERE t.treatmentoffset BETWEEN sc.t0 - 1440 AND sc.t0 GROUP BY sc.stay_id
),
vaso AS (
    SELECT sc.stay_id, MAX(v.vasopressor) AS vaso_use
    FROM tmp_sic_base sc JOIN public.pivoted_treatment_vasopressor v ON sc.stay_id = v.patientunitstayid WHERE v.chartoffset BETWEEN sc.t0 - 1440 AND sc.t0 GROUP BY sc.stay_id
),
micro AS (
    SELECT sc.stay_id, 1 AS positive_culture FROM tmp_sic_base sc JOIN public.microlab m ON sc.stay_id = m.patientunitstayid WHERE m.culturetakenoffset BETWEEN sc.hospitaladmitoffset AND sc.t0 GROUP BY sc.stay_id
)
SELECT sc.stay_id,
       GREATEST(vp.hr_max_vp, nc.hr_max_nc) AS hr_max,
       LEAST(vp.sbp_min_vp, va.sbp_min_va) AS sbp_min,
       LEAST(vp.map_min_vp, va.map_min_va) AS map_min,
       vp.rr_max_vp AS rr_max,
       GREATEST(vp.temp_max_vp, nc.temp_max_nc) AS temp_max,
       vp.spo2_min_vp AS spo2_min,
       COALESCE(vs.vaso_use, 0) AS vaso_use_baseline,
       COALESCE(i.vent_use, 0) AS vent_use_baseline,
       COALESCE(i.rrt_use, 0) AS rrt_use_baseline,
       COALESCE(m.positive_culture, 0) AS positive_culture_baseline
FROM tmp_sic_base sc
LEFT JOIN vitals_periodic vp ON sc.stay_id = vp.stay_id
LEFT JOIN vitals_aperiodic va ON sc.stay_id = va.stay_id
LEFT JOIN nurse_charting_vitals nc ON sc.stay_id = nc.stay_id
LEFT JOIN intv i ON sc.stay_id = i.stay_id
LEFT JOIN vaso vs ON sc.stay_id = vs.stay_id
LEFT JOIN micro m ON sc.stay_id = m.stay_id;

CREATE TEMP TABLE tmp_prior_history_features AS
WITH diag_features AS (
    SELECT sc.stay_id,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%end stage renal%' OR LOWER(d.diagnosisstring) LIKE '%esrd%' THEN 1 ELSE 0 END) AS excl_esrd_icd,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%cirrhosis%' OR LOWER(d.diagnosisstring) LIKE '%hepatic failure%' THEN 1 ELSE 0 END) AS excl_cirrhosis,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%disseminated intravascular coagulation%' THEN 1 ELSE 0 END) AS excl_dic_icd,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%hemorrhage%' OR LOWER(d.diagnosisstring) LIKE '%intracranial%' THEN 1 ELSE 0 END) AS excl_hx_ich,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%gastrointestinal bleed%' THEN 1 ELSE 0 END) AS excl_hx_gi_bleed,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%myocardial infarction%' THEN 1 ELSE 0 END) AS cci_mi,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%congestive heart failure%' THEN 1 ELSE 0 END) AS cci_chf,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%peripheral vascular%' THEN 1 ELSE 0 END) AS cci_pvd,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%cerebrovascular%' OR LOWER(d.diagnosisstring) LIKE '%stroke%' OR LOWER(d.diagnosisstring) LIKE '%tia%' THEN 1 ELSE 0 END) AS cci_cevd,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%dementia%' THEN 1 ELSE 0 END) AS cci_dementia,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%copd%' OR LOWER(d.diagnosisstring) LIKE '%chronic obstructive%' THEN 1 ELSE 0 END) AS cci_copd,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%rheumatoid%' OR LOWER(d.diagnosisstring) LIKE '%connective tissue%' THEN 1 ELSE 0 END) AS cci_rheum,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%peptic ulcer%' THEN 1 ELSE 0 END) AS cci_pud,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%liver disease%' AND LOWER(d.diagnosisstring) NOT LIKE '%severe%' AND LOWER(d.diagnosisstring) NOT LIKE '%cirrhosis%' THEN 1 ELSE 0 END) AS cci_mild_liver,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%diabetes%' AND LOWER(d.diagnosisstring) NOT LIKE '%complication%' THEN 1 ELSE 0 END) AS cci_dm,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%diabetes%' AND LOWER(d.diagnosisstring) LIKE '%complication%' THEN 2 ELSE 0 END) AS cci_dm_comp,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%paraplegia%' OR LOWER(d.diagnosisstring) LIKE '%hemiplegia%' THEN 2 ELSE 0 END) AS cci_plegia,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%renal failure%' OR LOWER(d.diagnosisstring) LIKE '%esrd%' THEN 2 ELSE 0 END) AS cci_renal,
        MAX(CASE WHEN (LOWER(d.diagnosisstring) LIKE '%cancer%' OR LOWER(d.diagnosisstring) LIKE '%carcinoma%' OR LOWER(d.diagnosisstring) LIKE '%malignancy%') AND LOWER(d.diagnosisstring) NOT LIKE '%metastat%' THEN 2 ELSE 0 END) AS cci_malignancy,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%cirrhosis%' OR LOWER(d.diagnosisstring) LIKE '%severe liver%' THEN 3 ELSE 0 END) AS cci_severe_liver,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%metastat%' THEN 6 ELSE 0 END) AS cci_metastatic,
        MAX(CASE WHEN LOWER(d.diagnosisstring) LIKE '%aids%' OR LOWER(d.diagnosisstring) LIKE '%hiv%' THEN 6 ELSE 0 END) AS cci_hiv
    FROM tmp_sic_base sc
    LEFT JOIN public.diagnosis d ON sc.stay_id = d.patientunitstayid AND d.diagnosisoffset <= sc.t0
    GROUP BY sc.stay_id
),
ph_features AS (
    SELECT sc.stay_id,
        MAX(CASE WHEN LOWER(ph.pasthistorypath) LIKE '%anticoagulant%' OR LOWER(ph.pasthistorypath) LIKE '%warfarin%' OR LOWER(ph.pasthistoryvalue) LIKE '%apixaban%' THEN 1 ELSE 0 END) AS excl_hx_anticoag_icd,
        MAX(CASE WHEN LOWER(ph.pasthistorypath) LIKE '%gi bleeding%' OR LOWER(ph.pasthistorypath) LIKE '%gastrointestinal bleed%' OR LOWER(ph.pasthistoryvalue) LIKE '%gi bleed%' THEN 1 ELSE 0 END) AS excl_hx_gi_bleed_ph,
        MAX(CASE WHEN LOWER(ph.pasthistorypath) LIKE '%intracranial hemorrhage%' OR LOWER(ph.pasthistorypath) LIKE '%subarachnoid hemorrhage%' THEN 1 ELSE 0 END) AS excl_hx_ich_ph
    FROM tmp_sic_base sc
    LEFT JOIN public.pasthistory ph ON sc.stay_id = ph.patientunitstayid AND ph.pasthistoryoffset <= sc.t0
    GROUP BY sc.stay_id
)
SELECT d.stay_id,
       (GREATEST(COALESCE(d.cci_mi,0), 0) + GREATEST(COALESCE(d.cci_chf,0), 0) + GREATEST(COALESCE(d.cci_pvd,0), 0) + GREATEST(COALESCE(d.cci_cevd,0), 0) + GREATEST(COALESCE(d.cci_dementia,0), 0) + GREATEST(COALESCE(d.cci_copd,0), 0) + GREATEST(COALESCE(d.cci_rheum,0), 0) + GREATEST(COALESCE(d.cci_pud,0), 0) + GREATEST(COALESCE(d.cci_mild_liver,0), COALESCE(d.cci_severe_liver,0)) + GREATEST(COALESCE(d.cci_dm,0), COALESCE(d.cci_dm_comp,0)) + GREATEST(COALESCE(d.cci_plegia,0), 0) + GREATEST(COALESCE(d.cci_renal,0), 0) + GREATEST(COALESCE(d.cci_malignancy,0), COALESCE(d.cci_metastatic,0)) + GREATEST(COALESCE(d.cci_hiv,0), 0)) AS charlson_comorbidity_index_hx,
       d.excl_esrd_icd,
       d.excl_cirrhosis,
       d.excl_dic_icd,
       GREATEST(d.excl_hx_ich, COALESCE(p.excl_hx_ich_ph, 0)) AS excl_hx_ich,
       GREATEST(d.excl_hx_gi_bleed, COALESCE(p.excl_hx_gi_bleed_ph, 0)) AS excl_hx_gi_bleed,
       GREATEST(d.excl_hx_ich, d.excl_hx_gi_bleed, COALESCE(p.excl_hx_ich_ph, 0), COALESCE(p.excl_hx_gi_bleed_ph, 0)) AS excl_chronic_bleed_icd,
       COALESCE(p.excl_hx_anticoag_icd, 0) AS excl_hx_anticoag_icd
FROM diag_features d
LEFT JOIN ph_features p ON d.stay_id = p.stay_id;

CREATE TEMP TABLE tmp_prior_heparin AS
SELECT sc.stay_id, 1 AS excl_prior_heparin FROM tmp_sic_base sc
JOIN public.medication m ON sc.stay_id = m.patientunitstayid
WHERE LOWER(m.drugname) SIMILAR TO '%(heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin)%'
  AND m.drugname !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming' AND COALESCE(m.routeadmin,'') !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming' AND m.drugstartoffset < sc.t0
UNION
SELECT sc.stay_id, 1 AS excl_prior_heparin FROM tmp_sic_base sc
JOIN public.infusiondrug i ON sc.stay_id = i.patientunitstayid
WHERE LOWER(i.drugname) SIMILAR TO '%(heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin)%'
  AND i.drugname !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming' AND i.infusionoffset < sc.t0
UNION
SELECT sc.stay_id, 1 AS excl_prior_heparin FROM tmp_sic_base sc
JOIN public.treatment t ON sc.stay_id = t.patientunitstayid
WHERE t.treatmentstring ~* 'heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin'
  AND t.treatmentstring !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming|catheter' AND t.treatmentoffset < sc.t0
UNION
SELECT sc.stay_id, 1 AS excl_prior_heparin FROM tmp_sic_base sc
JOIN public.careplangeneral c ON sc.stay_id = c.patientunitstayid
WHERE c.cplitemvalue ~* 'heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin'
  AND c.cplitemvalue !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming|catheter' AND c.cplitemoffset < sc.t0
UNION
SELECT sc.stay_id, 1 AS excl_prior_heparin FROM tmp_sic_base sc
JOIN public.nursecharting n ON sc.stay_id = n.patientunitstayid
WHERE (COALESCE(n.nursingchartcelltypevallabel, '') ~* 'heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin'
    OR COALESCE(n.nursingchartvalue, '') ~* 'heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin')
  AND CONCAT_WS(' ', n.nursingchartcelltypevallabel, n.nursingchartvalue) !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming|catheter'
  AND n.nursingchartoffset < sc.t0
UNION
SELECT sc.stay_id, 1 AS excl_prior_heparin FROM tmp_sic_base sc
JOIN public.intakeoutput io ON sc.stay_id = io.patientunitstayid
WHERE io.cellpath ~* 'heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin'
  AND io.cellpath !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming|catheter' AND io.intakeoutputoffset < sc.t0;

CREATE TEMP TABLE tte_hemostatic_detail AS
    SELECT sc.stay_id, sc.t0, t.treatmentoffset AS starttime, t.treatmentoffset + 60 AS endtime,
        CASE
            WHEN t.treatmentstring ~* 'fresh frozen plasma|ffp' THEN 'FFP'
            WHEN t.treatmentstring ~* 'platelet' THEN 'Platelets'
            WHEN t.treatmentstring ~* 'cryoprecipitate|cryo' THEN 'Cryoprecipitate'
            WHEN t.treatmentstring ~* 'prothrombin complex|kcentra' THEN 'PCC'
            WHEN t.treatmentstring ~* 'vitamin k|phytonadione' THEN 'Vitamin_K'
            WHEN t.treatmentstring ~* 'tranexamic acid|aminocaproic acid' THEN 'Antifibrinolytic'
            WHEN t.treatmentstring ~* 'protamine' THEN 'Protamine'
            WHEN t.treatmentstring ~* 'fibrinogen' THEN 'Fibrinogen_Concentrate'
            WHEN t.treatmentstring ~* 'packed red blood cells|prbc' THEN 'PRBC'
            WHEN t.treatmentstring ~* 'factor viia|novoseven|rfviia|recombinant factor vii' THEN 'rFVIIa'
        END AS hemo_type
    FROM tmp_sic_base sc JOIN public.treatment t ON sc.stay_id = t.patientunitstayid
    WHERE t.treatmentstring ~* 'fresh frozen plasma|ffp|platelet|cryoprecipitate|cryo|prothrombin complex|kcentra|vitamin k|phytonadione|tranexamic acid|aminocaproic acid|protamine|fibrinogen|packed red blood cells|prbc|factor viia|novoseven|rfviia|recombinant factor vii'

    UNION ALL

    SELECT sc.stay_id, sc.t0, m.drugstartoffset AS starttime, COALESCE(m.drugstopoffset, m.drugstartoffset + 60) AS endtime,
        CASE
            WHEN m.drugname ~* 'prothrombin complex|kcentra' THEN 'PCC'
            WHEN m.drugname ~* 'vitamin k|phytonadione' THEN 'Vitamin_K'
            WHEN m.drugname ~* 'tranexamic acid|aminocaproic acid' THEN 'Antifibrinolytic'
            WHEN m.drugname ~* 'protamine' THEN 'Protamine'
            WHEN m.drugname ~* 'fibrinogen' THEN 'Fibrinogen_Concentrate'
            WHEN m.drugname ~* 'packed red blood cells|prbc' THEN 'PRBC'
            WHEN m.drugname ~* 'factor viia|novoseven|rfviia|recombinant factor vii' THEN 'rFVIIa'
        END AS hemo_type
    FROM tmp_sic_base sc JOIN public.medication m ON sc.stay_id = m.patientunitstayid
    WHERE m.drugname ~* 'prothrombin complex|kcentra|vitamin k|phytonadione|tranexamic acid|aminocaproic acid|protamine|fibrinogen|packed red blood cells|prbc|factor viia|novoseven|rfviia|recombinant factor vii';

CREATE INDEX idx_hemo_detail_stay_eicu ON tte_hemostatic_detail(stay_id);

CREATE TEMP TABLE tte_medications_detail AS
    SELECT sc.stay_id, m.drugstartoffset AS starttime, COALESCE(m.drugstopoffset, m.drugstartoffset + 1440) AS endtime, CASE WHEN m.drugname ~* 'enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' THEN 'LMWH' ELSE 'UFH' END AS med_type
    FROM tmp_sic_base sc JOIN public.medication m ON sc.stay_id = m.patientunitstayid WHERE m.drugname ~* 'heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' AND m.drugname !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming' AND COALESCE(m.routeadmin,'') !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming' AND m.drugstartoffset IS NOT NULL
    UNION ALL
    SELECT sc.stay_id, i.infusionoffset AS starttime, LEAST(COALESCE(LEAD(i.infusionoffset) OVER (PARTITION BY sc.stay_id, LOWER(i.drugname) ORDER BY i.infusionoffset), i.infusionoffset + 1440), i.infusionoffset + 1440) AS endtime, CASE WHEN i.drugname ~* 'enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' THEN 'LMWH' ELSE 'UFH' END AS med_type
    FROM tmp_sic_base sc JOIN public.infusiondrug i ON sc.stay_id = i.patientunitstayid WHERE i.drugname ~* 'heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin|heparin sodium|heparin drip|standard heparin' AND i.drugname !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming' AND i.infusionoffset IS NOT NULL
    UNION ALL
    SELECT sc.stay_id, t.treatmentoffset AS starttime, LEAST(COALESCE(LEAD(t.treatmentoffset) OVER (PARTITION BY sc.stay_id, CASE WHEN t.treatmentstring ~* 'enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' THEN 'LMWH' ELSE 'UFH' END ORDER BY t.treatmentoffset), t.treatmentoffset + 1440), t.treatmentoffset + 1440) AS endtime, CASE WHEN t.treatmentstring ~* 'enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' THEN 'LMWH' ELSE 'UFH' END AS med_type
    FROM tmp_sic_base sc JOIN public.treatment t ON sc.stay_id = t.patientunitstayid WHERE t.treatmentstring ~* 'heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' AND t.treatmentstring !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming' AND t.treatmentoffset IS NOT NULL
    UNION ALL
    SELECT sc.stay_id, c.cplitemoffset AS starttime, c.cplitemoffset + 1440 AS endtime, CASE WHEN c.cplitemvalue ~* 'enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' THEN 'LMWH' ELSE 'UFH' END AS med_type
    FROM tmp_sic_base sc JOIN public.careplangeneral c ON sc.stay_id = c.patientunitstayid WHERE c.cplgroup = 'Prophylaxis' AND c.cplitemvalue ~* 'heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' AND c.cplitemvalue !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming' AND c.cplitemoffset IS NOT NULL
    UNION ALL
    SELECT sc.stay_id, m.drugstartoffset AS starttime, COALESCE(m.drugstopoffset, m.drugstartoffset + 1440) AS endtime, 'Other_Anticoag' AS med_type
    FROM tmp_sic_base sc JOIN public.medication m ON sc.stay_id = m.patientunitstayid WHERE m.drugname ~* 'warfarin|coumadin|dabigatran|pradaxa|rivaroxaban|xarelto|apixaban|eliquis|edoxaban|savaysa|argatroban|bivalirudin|angiomax' AND m.drugstartoffset IS NOT NULL
    UNION ALL
    SELECT sc.stay_id, m.drugstartoffset AS starttime, COALESCE(m.drugstopoffset, m.drugstartoffset + 1440) AS endtime, 'PPI' AS med_type
    FROM tmp_sic_base sc JOIN public.medication m ON sc.stay_id = m.patientunitstayid WHERE m.drugname ~* 'omeprazole|pantoprazole|lansoprazole|esomeprazole|protonix|prilosec|nexium' AND m.drugstartoffset IS NOT NULL
    UNION ALL
    SELECT sc.stay_id, m.drugstartoffset AS starttime, COALESCE(m.drugstopoffset, m.drugstartoffset + 1440) AS endtime, 'Neutral_Vitamin' AS med_type
    FROM tmp_sic_base sc JOIN public.medication m ON sc.stay_id = m.patientunitstayid WHERE m.drugname ~* 'folic acid|cyanocobalamin|vitamin b12|multivitamin' AND m.drugstartoffset IS NOT NULL
    UNION ALL
    SELECT sc.stay_id, nc.nursingchartoffset AS starttime, nc.nursingchartoffset + 60 AS endtime, CASE WHEN nc.nursingchartcelltypevallabel ~* 'enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' OR nc.nursingchartvalue ~* 'enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' THEN 'LMWH' ELSE 'UFH' END AS med_type
    FROM tmp_sic_base sc JOIN public.nursecharting nc ON sc.stay_id = nc.patientunitstayid WHERE (nc.nursingchartcelltypevallabel ~* 'heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' OR nc.nursingchartvalue ~* 'heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin') AND nc.nursingchartcelltypevallabel !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming' AND nc.nursingchartvalue !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming' AND nc.nursingchartoffset IS NOT NULL
    UNION ALL
    SELECT sc.stay_id, io.intakeoutputoffset AS starttime, io.intakeoutputoffset + 60 AS endtime, CASE WHEN io.cellpath ~* 'enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' THEN 'LMWH' ELSE 'UFH' END AS med_type
    FROM tmp_sic_base sc JOIN public.intakeoutput io ON sc.stay_id = io.patientunitstayid WHERE io.cellpath ~* 'heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' AND io.cellpath !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming' AND io.intakeoutputoffset IS NOT NULL;

CREATE INDEX idx_tte_meds_detail_stay_eicu ON tte_medications_detail(stay_id);

CREATE TEMP TABLE tte_medications AS
WITH ordered_meds AS (
    SELECT stay_id, med_type, starttime, endtime,
           MAX(endtime) OVER (PARTITION BY stay_id, med_type ORDER BY starttime, endtime ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) as running_max_end
    FROM tte_medications_detail
),
group_meds AS (
    SELECT stay_id, med_type, starttime, endtime,
           SUM(CASE WHEN starttime > running_max_end THEN 1 ELSE 0 END) OVER (PARTITION BY stay_id, med_type ORDER BY starttime, endtime) as grp
    FROM ordered_meds
),
merged_intervals AS (
    SELECT stay_id, med_type, MIN(starttime) AS real_start, MAX(endtime) AS real_end
    FROM group_meds GROUP BY stay_id, med_type, grp
)
SELECT stay_id, med_type, MIN(real_start) AS first_dose_time, MAX(real_end) AS last_dose_time,
       SUM(GREATEST((real_end - real_start)/60.0, 1.0)) AS duration_hours
FROM merged_intervals GROUP BY stay_id, med_type;

CREATE TEMP TABLE tmp_bleeding_events AS
WITH

prbc_events AS (
    SELECT sc.stay_id, MIN(t.treatmentoffset) AS bleed_time
    FROM tmp_sic_base sc
    JOIN public.treatment t ON sc.stay_id = t.patientunitstayid
    WHERE (LOWER(t.treatmentstring) LIKE '%packed red blood cells%' OR LOWER(t.treatmentstring) LIKE '%prbc%')
      AND t.treatmentoffset >= sc.t0
    GROUP BY sc.stay_id
),

hb_data AS (
    SELECT sc.stay_id, le.chartoffset AS charttime, le.hemoglobin AS hb_val
    FROM tmp_sic_base sc
    JOIN public.pivoted_lab le ON sc.stay_id = le.patientunitstayid
    WHERE le.hemoglobin IS NOT NULL AND le.chartoffset >= sc.t0
),

hb_drop_events AS (
    SELECT stay_id, MIN(charttime) AS bleed_time
    FROM (
        SELECT stay_id, charttime, hb_val,
               MAX(hb_val) OVER (PARTITION BY stay_id ORDER BY charttime RANGE BETWEEN 1440 PRECEDING AND CURRENT ROW) AS rolling_max_hb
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
        'eICU' AS db_source, sc.stay_id, sc.subject_id AS patient_id, sc.t0,
        sc.anchor_age, sc.gender, sc.sofa_at_onset,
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

        CASE WHEN (LOWER(sc.hospitaldischargestatus) LIKE '%expired%' OR LOWER(sc.unitdischargestatus) LIKE '%expired%') AND sc.hospitaldischargeoffset <= sc.t0 + (28 * 1440) THEN 1 ELSE 0 END AS outcome_mort_28d,
        CASE WHEN (LOWER(sc.hospitaldischargestatus) LIKE '%expired%' OR LOWER(sc.unitdischargestatus) LIKE '%expired%') AND sc.hospitaldischargeoffset <= sc.t0 + (28 * 1440) THEN 1 ELSE 0 END AS outcome_total_mort_28d,

        COALESCE(bld.outcome_bleeding_event, 0) AS outcome_bleeding_event,
        CASE WHEN bld.first_bleed_time IS NOT NULL
             THEN GREATEST((bld.first_bleed_time - sc.t0)/1440.0, 0)
             ELSE NULL END AS days_to_bleeding,

        CASE WHEN LOWER(sc.unitdischargestatus) LIKE '%expired%' THEN GREATEST((sc.unitdischargeoffset - sc.t0)/1440.0, 0)
             WHEN LOWER(sc.hospitaldischargestatus) LIKE '%expired%' THEN GREATEST((sc.hospitaldischargeoffset - sc.t0)/1440.0, 0)
             ELSE NULL END AS days_to_death,

        CASE WHEN LOWER(sc.unitdischargestatus) LIKE '%expired%' THEN GREATEST((sc.unitdischargeoffset - sc.t0)/1440.0, 0)
             WHEN LOWER(sc.hospitaldischargestatus) LIKE '%expired%' THEN GREATEST((sc.hospitaldischargeoffset - sc.t0)/1440.0, 0)
             ELSE NULL END AS days_to_total_death,

        GREATEST((sc.hospitaldischargeoffset - sc.t0)/1440.0, 0) AS days_to_discharge,
        GREATEST((sc.unitdischargeoffset - sc.t0)/1440.0, 0) AS days_to_icu_out,

        COALESCE(hep.hep_type_sensitive, 'None') AS hep_type_sensitive,
        hep.hep_total_duration_hr,
        (hep.hep_start_time - sc.t0)/1440.0 AS time_to_heparin_start_days,
        (hep.hep_last_dose_time - sc.t0)/1440.0 AS time_to_heparin_stop_days,

        ppi.ppi_total_duration_hr,
        (ppi.ppi_start_time - sc.t0)/1440.0 AS time_to_ppi_start_days,
        vit.vit_total_duration_hr,
        (vit.vit_start_time - sc.t0)/1440.0 AS time_to_vit_start_days,

        COALESCE(prior_hep.excl_prior_heparin, 0) AS excl_prior_heparin,
        COALESCE(phx.excl_hx_anticoag_icd, 0) AS excl_drug_hx_rx_pre_t0,
        COALESCE(phx.excl_dic_icd, 0) AS excl_dic_icd,
        COALESCE(phx.excl_chronic_bleed_icd, 0) AS excl_chronic_bleed_icd,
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
        COALESCE(b_hemo.baseline_hemo_rfviia, 0) AS baseline_hemo_rfviia,
        sc.hospitalid
FROM tmp_sic_base sc
    LEFT JOIN tmp_baseline_labs bl ON sc.stay_id = bl.stay_id
    LEFT JOIN tmp_baseline_others bo ON sc.stay_id = bo.stay_id
    LEFT JOIN tmp_prior_history_features phx ON sc.stay_id = phx.stay_id
    LEFT JOIN tmp_prior_heparin prior_hep ON sc.stay_id = prior_hep.stay_id
    LEFT JOIN tmp_bleeding_events bld ON sc.stay_id = bld.stay_id
    LEFT JOIN (SELECT stay_id, MIN(first_dose_time) AS hep_start_time, MAX(last_dose_time) AS hep_last_dose_time, SUM(duration_hours) AS hep_total_duration_hr, STRING_AGG(DISTINCT med_type, '+') AS hep_type_sensitive FROM tte_medications WHERE med_type IN ('UFH', 'LMWH') GROUP BY stay_id) hep ON sc.stay_id = hep.stay_id
    LEFT JOIN (SELECT stay_id, MIN(first_dose_time) AS ppi_start_time, MAX(last_dose_time) AS ppi_last_dose_time, SUM(duration_hours) AS ppi_total_duration_hr FROM tte_medications WHERE med_type = 'PPI' GROUP BY stay_id) ppi ON sc.stay_id = ppi.stay_id
    LEFT JOIN (SELECT stay_id, MIN(first_dose_time) AS vit_start_time, MAX(last_dose_time) AS vit_last_dose_time, SUM(duration_hours) AS vit_total_duration_hr FROM tte_medications WHERE med_type = 'Neutral_Vitamin' GROUP BY stay_id) vit ON sc.stay_id = vit.stay_id
	LEFT JOIN (
        SELECT stay_id,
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
        FROM tte_hemostatic_detail WHERE starttime BETWEEN t0 - 1440 AND t0 GROUP BY stay_id
    ) b_hemo ON sc.stay_id = b_hemo.stay_id
),
cohort_with_hosp_rate AS (
    SELECT *, AVG(CASE WHEN hep_type_sensitive != 'None' THEN 1.0 ELSE 0.0 END) OVER (PARTITION BY hospitalid) AS hosp_heparin_rate
    FROM pre_exclusion_cohort
)
SELECT * FROM cohort_with_hosp_rate
WHERE anchor_age >= 18
  AND excl_prior_heparin = 0 AND excl_drug_hx_rx_pre_t0 = 0 AND excl_dic_icd = 0
  AND excl_chronic_bleed_icd = 0 AND excl_cirrhosis = 0 AND excl_esrd_icd = 0;

CREATE TEMP TABLE tte_daily_spine AS
WITH day_series AS (SELECT generate_series(0, 28) AS day_index)
SELECT sc.stay_id, sc.t0, ds.day_index, sc.patient_id,
       sc.t0 + (ds.day_index * 1440) AS day_start_offset,
       sc.t0 + ((ds.day_index + 1) * 1440) AS day_end_offset,

       LEAST(
           sc.t0 + ((ds.day_index + 1) * 1440),
           CASE WHEN sc.outcome_bleeding_event = 1 THEN sc.t0 + (sc.days_to_bleeding * 1440) ELSE sc.t0 + (28 * 1440) END,
           CASE WHEN sc.outcome_mort_28d = 1 THEN sc.t0 + (sc.days_to_death * 1440) ELSE sc.t0 + (28 * 1440) END,
           CASE WHEN sc.days_to_discharge IS NOT NULL THEN sc.t0 + (sc.days_to_discharge * 1440) ELSE sc.t0 + (28 * 1440) END
       ) AS effective_day_end_offset
FROM tte_master_dataset sc CROSS JOIN day_series ds
WHERE sc.t0 + (ds.day_index * 1440) <= sc.t0 + (28 * 1440);

CREATE INDEX idx_spine_stay_day_eicu ON tte_daily_spine(stay_id, day_index);

CREATE TEMP TABLE tte_time_varying AS
WITH daily_labs_piv AS (
    SELECT sp.stay_id, sp.day_index,
           MIN(le.platelets) AS daily_plt_min, MAX(le.inr) AS daily_inr_max,
           MAX(le.creatinine) AS daily_cr_max, MAX(le.bilirubin) AS daily_bili_max,
           MAX(le.lactate) AS daily_lac_max_piv
    FROM tte_daily_spine sp
    JOIN public.pivoted_lab le ON sp.stay_id = le.patientunitstayid
         AND le.chartoffset >= sp.day_start_offset AND le.chartoffset < sp.effective_day_end_offset
    GROUP BY sp.stay_id, sp.day_index
),
daily_labs_raw AS (
    SELECT sp.stay_id, sp.day_index,
           MAX(CASE WHEN LOWER(raw_lab.labname) IN ('ptt', 'aptt', 'activated partial thromboplastin time') THEN raw_lab.labresult END) AS daily_ptt_max,
           MIN(CASE WHEN LOWER(raw_lab.labname) IN ('fibrinogen') THEN raw_lab.labresult END) AS daily_fibrinogen_min,
           MAX(CASE WHEN LOWER(raw_lab.labname) IN ('d-dimer', 'd dimer') THEN raw_lab.labresult END) AS daily_d_dimer_max,
           MAX(CASE WHEN LOWER(raw_lab.labname) IN ('lactate') THEN raw_lab.labresult END) AS daily_lac_max_raw
    FROM tte_daily_spine sp
    JOIN public.lab raw_lab ON sp.stay_id = raw_lab.patientunitstayid
    WHERE raw_lab.labresultoffset >= sp.day_start_offset AND raw_lab.labresultoffset < sp.effective_day_end_offset
      AND LOWER(raw_lab.labname) IN ('ptt', 'aptt', 'activated partial thromboplastin time', 'fibrinogen', 'd-dimer', 'd dimer', 'lactate')
    GROUP BY sp.stay_id, sp.day_index
),
daily_bg AS (
    SELECT sp.stay_id, sp.day_index,
           MIN(bg.pao2) AS daily_pao2_min,
           MAX(CASE WHEN bg.fio2 <= 1.0 AND bg.fio2 > 0 THEN bg.fio2 * 100.0 ELSE bg.fio2 END) AS daily_fio2_max
    FROM tte_daily_spine sp
    JOIN public.pivoted_bg bg ON sp.stay_id = bg.patientunitstayid
         AND bg.chartoffset >= sp.day_start_offset AND bg.chartoffset < sp.effective_day_end_offset
    GROUP BY sp.stay_id, sp.day_index
),
daily_vaso AS (
    SELECT sp.stay_id, sp.day_index, 1 AS daily_vaso_use
    FROM tte_daily_spine sp
    JOIN public.pivoted_treatment_vasopressor vaso ON sp.stay_id = vaso.patientunitstayid
         AND vaso.chartoffset >= sp.day_start_offset AND vaso.chartoffset < sp.effective_day_end_offset
    GROUP BY sp.stay_id, sp.day_index
),
daily_vent AS (
    SELECT sp.stay_id, sp.day_index, 1 AS daily_vent_use
    FROM tte_daily_spine sp
    JOIN public.treatment vent ON sp.stay_id = vent.patientunitstayid
         AND (LOWER(vent.treatmentstring) LIKE '%ventilator%' OR LOWER(vent.treatmentstring) LIKE '%mechanical ventilation%')
         AND vent.treatmentoffset >= sp.day_start_offset AND vent.treatmentoffset < sp.effective_day_end_offset
    GROUP BY sp.stay_id, sp.day_index
),
daily_rrt AS (
    SELECT sp.stay_id, sp.day_index, 1 AS daily_rrt_use
    FROM tte_daily_spine sp
    JOIN public.treatment t ON sp.stay_id = t.patientunitstayid
         AND (LOWER(t.treatmentstring) LIKE '%dialysis%' OR LOWER(t.treatmentstring) LIKE '%renal replacement%' OR LOWER(t.treatmentstring) LIKE '%rrt%')
         AND t.treatmentoffset >= sp.day_start_offset AND t.treatmentoffset < sp.effective_day_end_offset
    GROUP BY sp.stay_id, sp.day_index
),
daily_meds AS (
    SELECT sp.stay_id, sp.day_index,
           MAX(CASE WHEN hep.med_type IN ('UFH', 'LMWH') THEN 1 ELSE 0 END) AS daily_heparin_use,
           MAX(CASE WHEN hep.med_type = 'PPI' THEN 1 ELSE 0 END) AS daily_ppi_use,
           MAX(CASE WHEN hep.med_type = 'Neutral_Vitamin' THEN 1 ELSE 0 END) AS daily_vit_use
    FROM tte_daily_spine sp
    JOIN tte_medications_detail hep ON sp.stay_id = hep.stay_id
         AND hep.starttime < sp.effective_day_end_offset AND hep.endtime > sp.day_start_offset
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
         AND h.starttime < sp.effective_day_end_offset AND h.endtime > sp.day_start_offset
    GROUP BY sp.stay_id, sp.day_index
)

SELECT sp.stay_id, sp.day_index,
       lp.daily_plt_min, lp.daily_inr_max, lr.daily_ptt_max, lr.daily_fibrinogen_min,
       lr.daily_d_dimer_max, lp.daily_cr_max, lp.daily_bili_max,
       GREATEST(lp.daily_lac_max_piv, lr.daily_lac_max_raw) AS daily_lac_max,
       b.daily_pao2_min, b.daily_fio2_max,
       COALESCE(vs.daily_vaso_use, 0) AS daily_vaso_use,
       COALESCE(vt.daily_vent_use, 0) AS daily_vent_use,
       COALESCE(rt.daily_rrt_use, 0) AS daily_rrt_use,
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
LEFT JOIN daily_labs_piv lp ON sp.stay_id = lp.stay_id AND sp.day_index = lp.day_index
LEFT JOIN daily_labs_raw lr ON sp.stay_id = lr.stay_id AND sp.day_index = lr.day_index
LEFT JOIN daily_bg b ON sp.stay_id = b.stay_id AND sp.day_index = b.day_index
LEFT JOIN daily_vaso vs ON sp.stay_id = vs.stay_id AND sp.day_index = vs.day_index
LEFT JOIN daily_vent vt ON sp.stay_id = vt.stay_id AND sp.day_index = vt.day_index
LEFT JOIN daily_rrt rt ON sp.stay_id = rt.stay_id AND sp.day_index = rt.day_index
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
