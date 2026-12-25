-- v2.1.0
WITH ranked AS (SELECT i.*,row_number() over(partition by i.subject_id order by i.intime,i.stay_id) AS seq FROM mimiciv_icu.icustays i)
SELECT m.stay_id,m.t0,m.time_to_heparin_start_days AS start_day,p.anchor_year_group,
extract(epoch from (s.sofa_time-i.intime))/3600 AS sepsis_hours,extract(epoch from (m.t0-i.intime))/3600 AS sic_hours,
extract(epoch from (s.suspected_infection_time-i.intime))/3600 AS infection_hours,
greatest(0,least(24,extract(epoch from (m.t0-a.admittime))/3600)) AS available_hours,
i.seq,m.vent_use_baseline,m.vaso_use_baseline,0 AS discordant
FROM sic_rebuild.tte_master_dataset m JOIN ranked i USING(stay_id) JOIN mimiciv_hosp.patients p ON p.subject_id=i.subject_id
JOIN mimiciv_hosp.admissions a ON a.hadm_id=i.hadm_id JOIN mimiciv_derived.sepsis3 s ON s.stay_id=m.stay_id
