-- v2.1.0
BEGIN READ ONLY;
SET LOCAL work_mem='128MB';
SET LOCAL jit=off;
SET LOCAL max_parallel_workers_per_gather=2;
COPY (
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
tte_medications_detail AS MATERIALIZED (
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
    WHERE em.medication ~* 'folic acid|cyanocobalamin|vitamin b12|multivitamin' AND em.event_txt = 'Administered'
),
endpoint_clock AS MATERIALIZED (SELECT m.stay_id,m.t0,m.patient_id,m.days_to_bleeding,
            CASE WHEN a.hospital_expire_flag=1 AND a.deathtime IS NOT NULL THEN a.deathtime ELSE a.dischtime END AS end_at,
            CASE WHEN m.outcome_bleeding_event=1 THEN m.t0 + round(m.days_to_bleeding*86400)*interval '1 second' END AS bleed_at
            FROM sic_rebuild.tte_master_dataset m JOIN mimiciv_icu.icustays i USING(stay_id)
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
SELECT d.* FROM tte_time_varying d
) TO STDOUT WITH CSV HEADER;
COMMIT;
