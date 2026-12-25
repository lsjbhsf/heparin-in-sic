-- v2.1.0
WITH tmp_sic_base AS MATERIALIZED (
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
    FROM sic_rebuild.final_eicu_sic_onset o
    JOIN public.patient pt ON o.stay_id = pt.patientunitstayid LEFT JOIN public.tte_master_dataset f ON f.stay_id=o.stay_id
)
SELECT * FROM ranked_stays WHERE seq_num = 1
),
tmp_prior_history_features AS MATERIALIZED (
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
LEFT JOIN ph_features p ON d.stay_id = p.stay_id

),
tmp_prior_heparin AS MATERIALIZED (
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
  AND io.cellpath !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming|catheter' AND io.intakeoutputoffset < sc.t0
)
SELECT sc.stay_id,COALESCE(prior_hep.excl_prior_heparin, 0) AS excl_prior_heparin,
        COALESCE(phx.excl_hx_anticoag_icd, 0) AS excl_drug_hx_rx_pre_t0,
        COALESCE(phx.excl_dic_icd, 0) AS excl_dic_icd,
        COALESCE(phx.excl_chronic_bleed_icd, 0) AS excl_chronic_bleed_icd,
        COALESCE(phx.excl_cirrhosis, 0) AS excl_cirrhosis,
        COALESCE(phx.excl_esrd_icd, 0) AS excl_esrd_icd
FROM tmp_sic_base sc
    LEFT JOIN tmp_prior_history_features phx ON sc.stay_id = phx.stay_id
    LEFT JOIN tmp_prior_heparin prior_hep ON sc.stay_id = prior_hep.stay_id
