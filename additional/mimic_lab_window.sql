WITH roster(stay_id, t0, need_plt, need_inr) AS (
    VALUES {entries}
), index_stays AS MATERIALIZED (
    SELECT r.*, i.subject_id, i.hadm_id, i.intime, i.outtime, a.admittime, a.edregtime, a.edouttime
    FROM roster r
    JOIN mimiciv_icu.icustays i USING (stay_id)
    JOIN mimiciv_hosp.admissions a USING (hadm_id)
), samples AS (
    SELECT s.stay_id, l.itemid, l.valuenum AS v, l.charttime >= s.admittime AS primary_window,
           l.charttime BETWEEN s.intime - INTERVAL '6 hours' AND s.outtime AS sic_window,
           COALESCE(l.charttime BETWEEN s.edregtime AND s.edouttime, FALSE) AS in_ed,
           l.hadm_id IS NULL AS unlinked,
           COALESCE(l.hadm_id = s.hadm_id, FALSE) AS linked,
           COALESCE(l.hadm_id <> s.hadm_id, FALSE) AS conflict,
           (l.itemid = 51265 AND s.need_plt) OR (l.itemid = 51237 AND s.need_inr) AS missing_test
    FROM index_stays s
    JOIN mimiciv_hosp.labevents l ON l.subject_id = s.subject_id
      AND l.charttime BETWEEN s.t0 - INTERVAL '24 hours' AND s.t0
      AND l.itemid IN (51265, 51237) AND l.valuenum IS NOT NULL
), summary AS (
    SELECT stay_id,
           MIN(v) FILTER (WHERE itemid = 51265 AND primary_window) AS primary_plt,
           MAX(v) FILTER (WHERE itemid = 51237 AND primary_window) AS primary_inr,
           MIN(v) FILTER (WHERE itemid = 51265 AND sic_window) AS sic_plt,
           MAX(v) FILTER (WHERE itemid = 51237 AND sic_window) AS sic_inr,
           MIN(v) FILTER (WHERE itemid = 51265 AND sic_window AND (linked OR (unlinked AND in_ed))) AS corroborated_plt,
           MAX(v) FILTER (WHERE itemid = 51237 AND sic_window AND (linked OR (unlinked AND in_ed))) AS corroborated_inr,
           COUNT(*) FILTER (WHERE sic_window) AS samples,
           COUNT(*) FILTER (WHERE sic_window AND conflict) AS conflicts,
           COUNT(*) FILTER (WHERE sic_window AND unlinked) AS unlinked,
           COUNT(*) FILTER (WHERE sic_window AND unlinked AND NOT in_ed) AS unlinked_outside_ed,
           COUNT(*) FILTER (WHERE sic_window AND missing_test) AS recovered,
           COUNT(*) FILTER (WHERE sic_window AND missing_test AND linked) AS recovered_linked,
           COUNT(*) FILTER (WHERE sic_window AND missing_test AND conflict) AS recovered_conflict,
           COUNT(*) FILTER (WHERE sic_window AND missing_test AND in_ed) AS recovered_in_ed,
           COUNT(*) FILTER (WHERE sic_window AND missing_test AND unlinked) AS recovered_unlinked,
           COUNT(*) FILTER (WHERE sic_window AND missing_test AND unlinked AND NOT in_ed) AS recovered_unlinked_outside_ed
    FROM samples GROUP BY stay_id
)
SELECT s.stay_id, (s.t0 < s.admittime)::integer AS before_admission, q.primary_plt, q.primary_inr,
       q.sic_plt, q.sic_inr, q.corroborated_plt, q.corroborated_inr, q.samples, q.conflicts,
       q.unlinked, q.unlinked_outside_ed, q.recovered, q.recovered_linked, q.recovered_conflict,
       q.recovered_in_ed, q.recovered_unlinked, q.recovered_unlinked_outside_ed
FROM index_stays s JOIN summary q USING (stay_id)
ORDER BY s.stay_id;
