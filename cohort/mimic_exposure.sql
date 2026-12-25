-- v2.1.0
WITH b AS (SELECT m.stay_id,m.t0,i.hadm_id FROM sic_rebuild.tte_master_dataset m JOIN mimiciv_icu.icustays i USING(stay_id)),
e AS (
 SELECT b.stay_id,b.t0,'ICU input' AS src,i.starttime AS t,'heparin' AS drug,NULL::text AS route,i.amount::text AS dose,i.amountuom AS unit FROM b JOIN mimiciv_icu.inputevents i USING(stay_id) WHERE i.itemid IN (225152,225975) AND i.amount>0 AND i.statusdescription!='Rewritten'
 UNION ALL
 SELECT b.stay_id,b.t0,'prescription',p.starttime,p.drug,p.route,p.dose_val_rx,p.dose_unit_rx FROM b JOIN mimiciv_hosp.prescriptions p USING(hadm_id) WHERE p.drug ~* 'enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' AND p.route ~* 'sc|sq|subq|subcutaneous'
 UNION ALL
 SELECT b.stay_id,b.t0,'eMAR',m.charttime,concat_ws(' ',m.medication,d.product_description),d.route,d.dose_given,d.dose_given_unit
 FROM b JOIN mimiciv_hosp.emar m USING(hadm_id) LEFT JOIN mimiciv_hosp.emar_detail d USING(emar_id)
 WHERE m.event_txt='Administered' AND ((m.medication ~* 'heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' AND m.medication !~* 'flush|lock|dwell|hep[ -]?cap|heparin[ -]?cap|machine priming') OR d.product_description ~* 'enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin')
)
SELECT stay_id,extract(epoch from (t-t0))/86400 AS day,src,route,dose,unit FROM e WHERE t>=t0 AND t<t0+interval '28 days'
