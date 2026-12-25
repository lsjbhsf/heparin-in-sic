-- v2.1.0
WITH e AS (
 SELECT patientunitstayid AS stay_id,'medication' AS src,drugstartoffset AS t,drugname AS drug,routeadmin AS route,dosage AS dose FROM medication
 UNION ALL
 SELECT patientunitstayid,'infusion',infusionoffset,drugname,NULL,drugrate FROM infusiondrug
 UNION ALL
 SELECT patientunitstayid,'treatment',treatmentoffset,treatmentstring,NULL,NULL FROM treatment
 UNION ALL
 SELECT patientunitstayid,'prophylaxis plan',cplitemoffset,cplitemvalue,NULL,NULL FROM careplangeneral WHERE cplgroup='Prophylaxis'
)
SELECT stay_id,(t-t0)/1440.0 AS day,src,route,dose,NULL::text AS unit FROM e JOIN sic_rebuild.tte_master_dataset USING(stay_id)
WHERE drug ~* 'heparin|enoxaparin|lovenox|dalteparin|fragmin|nadroparin|tinzaparin' AND drug !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming' AND COALESCE(route,'') !~* 'flush|lock|hep[ -]?cap|heparin[ -]?cap|dwell|machine priming' AND t>=t0 AND t<t0+40320
