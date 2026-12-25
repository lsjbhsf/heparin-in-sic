-- v2.1.0
BEGIN READ ONLY;
SET LOCAL work_mem='128MB';
SET LOCAL jit=off;
SET LOCAL max_parallel_workers_per_gather=2;
COPY (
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
        ROW_NUMBER() OVER (PARTITION BY pt.uniquepid ORDER BY pt.hospitaladmitoffset, pt.unitvisitnumber) as seq_num
    FROM sic_rebuild.final_eicu_sic_onset o
    JOIN public.patient pt ON o.stay_id = pt.patientunitstayid
)
SELECT s.* FROM ranked_stays s JOIN sic_rebuild.tte_master_dataset b ON b.stay_id=s.stay_id AND b.t0=s.t0
),
tte_hemostatic_detail AS MATERIALIZED (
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
    WHERE m.drugname ~* 'prothrombin complex|kcentra|vitamin k|phytonadione|tranexamic acid|aminocaproic acid|protamine|fibrinogen|packed red blood cells|prbc|factor viia|novoseven|rfviia|recombinant factor vii'
),
tte_medications_detail AS MATERIALIZED (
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
    FROM tmp_sic_base sc JOIN public.intakeoutput io ON sc.stay_id = io.patientunitstayid WHERE io.cellpath ~* 'heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' AND io.cellpath !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming' AND io.intakeoutputoffset IS NOT NULL
),
endpoint_clock AS MATERIALIZED (SELECT m.stay_id,m.t0,m.patient_id,m.days_to_bleeding,
            CASE WHEN lower(coalesce(a.hospitaldischargestatus,''))<>'alive' AND lower(a.unitdischargestatus)='expired'
                 THEN least(a.unitdischargeoffset,a.hospitaldischargeoffset) ELSE a.hospitaldischargeoffset END AS end_at,
            CASE WHEN m.outcome_bleeding_event=1 THEN m.t0+round(m.days_to_bleeding*1440) END AS bleed_at
            FROM sic_rebuild.tte_master_dataset m JOIN public.patient a ON a.patientunitstayid=m.stay_id),
tte_daily_spine AS MATERIALIZED (
SELECT s.stay_id,s.t0,s.patient_id,d.day_index,
       s.t0+d.day_index*1440 AS day_start_offset,
       s.t0+(d.day_index+1)*1440 AS day_end_offset,
       least(s.end_at,s.t0+(d.day_index+1)*1440) AS effective_day_end_offset,
       least(s.end_at,s.bleed_at,s.t0+(d.day_index+1)*1440) AS bleeding_end
FROM endpoint_clock s CROSS JOIN generate_series(0,27) d(day_index)
WHERE d.day_index<greatest(0.0000001,(s.end_at-s.t0)/1440.0)
),
tte_time_varying AS MATERIALIZED (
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
LEFT JOIN daily_labs_piv lp ON sp.stay_id = lp.stay_id AND sp.day_index = lp.day_index
LEFT JOIN daily_labs_raw lr ON sp.stay_id = lr.stay_id AND sp.day_index = lr.day_index
LEFT JOIN daily_bg b ON sp.stay_id = b.stay_id AND sp.day_index = b.day_index
LEFT JOIN daily_vaso vs ON sp.stay_id = vs.stay_id AND sp.day_index = vs.day_index
LEFT JOIN daily_vent vt ON sp.stay_id = vt.stay_id AND sp.day_index = vt.day_index
LEFT JOIN daily_rrt rt ON sp.stay_id = rt.stay_id AND sp.day_index = rt.day_index
LEFT JOIN daily_meds m ON sp.stay_id = m.stay_id AND sp.day_index = m.day_index
LEFT JOIN daily_hemostatic dh ON sp.stay_id = dh.stay_id AND sp.day_index = dh.day_index
)
SELECT d.* FROM tte_time_varying d
) TO STDOUT WITH CSV HEADER;
COMMIT;
