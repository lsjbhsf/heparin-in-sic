-- v2.1.0
WITH tmp_sic_base AS MATERIALIZED (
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
    FROM sic_rebuild.mimic_sic_cohort d
    JOIN mimiciv_icu.icustays ie ON d.stay_id = ie.stay_id
    JOIN mimiciv_hosp.admissions adm ON ie.hadm_id = adm.hadm_id
)
SELECT * FROM ranked_stays WHERE seq_num = 1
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
  AND em.medication !~* 'flush|lock|dwell|hep[ -]?cap|heparin[ -]?cap|machine priming' AND em.event_txt = 'Administered' AND em.charttime < sc.t0
)
SELECT sc.stay_id,COALESCE(prior_hep.excl_prior_heparin, 0) AS excl_prior_heparin,
        GREATEST(COALESCE(rx_hist.drug_hx, 0), COALESCE(phx.excl_hx_anticoag_icd, 0)) AS excl_drug_hx_rx_pre_t0,
        COALESCE(phx.excl_dic_icd, 0) AS excl_dic_icd,
        GREATEST(COALESCE(phx.excl_chronic_bleed_icd, 0), COALESCE(phx.excl_hx_ich, 0), COALESCE(phx.excl_hx_gi_bleed, 0)) AS excl_chronic_bleed_icd,
        COALESCE(phx.excl_cirrhosis, 0) AS excl_cirrhosis,
	    COALESCE(phx.excl_esrd_icd, 0) AS excl_esrd_icd
FROM tmp_sic_base sc
    LEFT JOIN tmp_prior_history_features phx ON sc.stay_id = phx.stay_id
    LEFT JOIN tmp_prior_heparin prior_hep ON sc.stay_id = prior_hep.stay_id
    LEFT JOIN (SELECT sc.hadm_id, 1 as drug_hx FROM tmp_sic_base sc JOIN mimiciv_hosp.prescriptions pr ON sc.hadm_id = pr.hadm_id WHERE LOWER(drug) SIMILAR TO '%(warfarin|dabigatran|rivaroxaban|apixaban|edoxaban)%' AND pr.starttime < sc.t0 GROUP BY sc.hadm_id) rx_hist ON sc.hadm_id = rx_hist.hadm_id
