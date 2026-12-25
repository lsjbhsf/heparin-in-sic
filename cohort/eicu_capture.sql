-- v2.1.0
WITH base AS (
SELECT m.stay_id,m.t0,m.time_to_heparin_start_days AS start_day,p.hospitalid,p.unitvisitnumber,p.hospitaldischargeyear,p.hospitaladmitoffset,
(lower(p.hospitaldischargestatus)='alive' and lower(p.unitdischargestatus)='expired')::int AS discordant,
greatest(0,least(1440,m.t0-p.hospitaladmitoffset))/60.0 AS available_hours,m.vent_use_baseline,m.vaso_use_baseline,
s.sepsis_onset_offset/60.0 AS sepsis_hours,m.t0/60.0 AS sic_hours,s.infection_onset_offset/60.0 AS infection_hours,s.baseline_score
FROM sic_rebuild.tte_master_dataset m JOIN patient p ON p.patientunitstayid=m.stay_id LEFT JOIN sic_rebuild.derived_sepsis3 s ON s.patientunitstayid=m.stay_id
), sofa AS (
SELECT b.stay_id,min(a.sofa_24hours) AS original_ref,min(a.sofa_24hours) FILTER (WHERE a.event_offset<=b.t0) AS past_ref,
max(a.event_offset) AS latest_sofa FROM base b JOIN derived_sofa_dynamic a USING(stay_id) WHERE a.event_offset<=1440 GROUP BY 1
), diag AS (
SELECT patientunitstayid AS stay_id,min(diagnosisoffset) AS diag_time FROM diagnosis WHERE lower(diagnosisstring) ~ 'sepsis|infection|pneumonia|peritonitis|bacteremia|septic' GROUP BY 1
), vent AS (
SELECT b.stay_id,count(*) AS vent_rows,bool_or(lower(treatmentstring) ~ 'ventilator|mechanical ventilation') AS text_vent FROM base b JOIN treatment t ON b.stay_id=t.patientunitstayid WHERE t.treatmentoffset BETWEEN b.t0-1440 AND b.t0 GROUP BY 1
), vaso AS (
SELECT b.stay_id,count(*) AS vaso_rows,max(vasopressor) AS text_vaso FROM base b JOIN pivoted_treatment_vasopressor v ON b.stay_id=v.patientunitstayid WHERE v.chartoffset BETWEEN b.t0-1440 AND b.t0 GROUP BY 1
), rc AS (
SELECT b.stay_id,count(*) AS rc_rows,bool_or(r.ventstartoffset<=b.t0 AND r.ventendoffset>b.t0-1440 AND r.ventendoffset>r.ventstartoffset) AS rc_vent,
bool_or(r.ventstartoffset<b.t0-1440 AND r.ventendoffset>b.t0-1440 AND r.ventendoffset>r.ventstartoffset) AS rc_cross
FROM base b JOIN respiratorycare r ON b.stay_id=r.patientunitstayid GROUP BY 1
), inf AS (
SELECT b.stay_id,count(*) AS inf_rows,bool_or(i.drugname ~* 'norepin|noradren|levophed|vasopressin|phenylephrine|neosynephrine|dopamine|(^|[^a-z])epinephrine') AS inf_vaso
FROM base b JOIN infusiondrug i ON b.stay_id=i.patientunitstayid WHERE i.infusionoffset BETWEEN b.t0-1440 AND b.t0 GROUP BY 1
)
SELECT * FROM base LEFT JOIN sofa USING(stay_id) LEFT JOIN diag USING(stay_id) LEFT JOIN vent USING(stay_id) LEFT JOIN vaso USING(stay_id) LEFT JOIN rc USING(stay_id) LEFT JOIN inf USING(stay_id)
