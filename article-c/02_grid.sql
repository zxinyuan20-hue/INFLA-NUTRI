-- Build the timed candidate relation in a local read-only session.
with b as materialized (
 select distinct i.stay_id id,i.subject_id pid,i.hadm_id,i.intime,i.outtime, p.gender sex,p.anchor_age+extract(year from i.intime)-p.anchor_year age,
  least(a.admittime,a.edregtime) episode,a.dischtime,a.deathtime,a.hospital_expire_flag y
 from mimiciv_icu.icustays i join mimiciv_hosp.admissions a using(subject_id,hadm_id)
 join mimiciv_hosp.patients p using(subject_id)
 where p.anchor_age+extract(year from i.intime)-p.anchor_year>=18
), rx as materialized (
 select distinct id,starttime ab from b join mimiciv_hosp.prescriptions pr on pr.subject_id=b.pid and pr.hadm_id=b.hadm_id
 join (select distinct antibiotic,route from mimiciv_derived.antibiotic) d on d.antibiotic=pr.drug and d.route=pr.route
 where starttime>=intime and starttime<least(outtime,intime+interval '24 hours')
), spec as materialized (
 select micro_specimen_id mid,max(subject_id) pid,max(hadm_id) mh,max(chartdate)::date cd,max(charttime) ct,max(spec_type_desc) category
 from mimiciv_hosp.microbiologyevents group by 1 having max(charttime) is not null
), choices as materialized (
 select b.id,ab,ct,cd,mid,category,least(ab,ct) si2, coalesce(s.mh=b.hadm_id,false) as exact, ct>=episode and ct<dischtime as in_episode,coalesce(category in ('Staph aureus swab','MRSA SCREEN'),false) swab
 from b join rx using(id) join spec s on s.pid=b.pid and (s.mh=b.hadm_id or s.mh is null)
 where ct between ab-interval '72 hours' and ab+interval '24 hours' and ct<>ab and ct<intime+interval '24 hours'
), tm as materialized (select distinct id,si2 from choices),
elig as materialized (
 select id,si2,min(endtime::timestamp) et from tm join mimiciv_derived.sofa on stay_id=id
 where sofa_24hours>=2 and endtime::timestamp between si2-interval '48 hours' and si2+interval '24 hours' group by 1,2),
alb as materialized (select i.id,bool_or(l.charttime>=i.intime) day1,
bool_or(l.charttime<i.intime and l.storetime>=l.charttime and l.storetime<i.intime) prior1
from b i join mimiciv_hosp.labevents l on l.subject_id=i.pid and l.hadm_id=i.hadm_id
where itemid=50862 and valuenum>0 and charttime>=intime-interval '24 hours' and charttime<intime+interval '24 hours' group by 1)
, surgery as (select distinct i.stay_id from mimiciv_icu.icustays i join mimiciv_hosp.procedures_icd p using(subject_id,hadm_id)
where p.chartdate between i.intime::date-1 and i.intime::date and (trim(p.icd_code) in ('3961','5A1221Z') or (icd_version=9 and trim(p.icd_code) ~ '^(361|35[012])') or (icd_version=10 and trim(p.icd_code) ~ '^(021[0-3]|02[QR][FGHJ])')))
select id,ab,ct,cd,mid,category,si2,exact,so.stay_id is not null as op,coalesce(in_episode,false) as "within",et,pid,intime,y,
coalesce(day1,false) as day,coalesce(prior1,false) as prior,
intime+interval '24 hours' end24, y in (0,1) and least(outtime,dischtime,coalesce(deathtime,dischtime))>intime+interval '24 hours' ok
from choices join b using(id) left join elig using(id,si2) left join alb using(id) left join surgery so on so.stay_id=b.id
