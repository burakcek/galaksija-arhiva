'''Recount published K2 flare catalogue. Not new detection; denominators differ from historical estimate.'''
import csv,collections,statistics,json,pathlib
p=pathlib.Path(__file__).parent
lines=(p/'pleiades-all.tsv').read_text().splitlines()
h=next(i for i,l in enumerate(lines) if l.startswith('recno\t'))
end=next(i for i,l in enumerate(lines) if i>h and l.startswith('#Table'))
rows=[r for r in csv.DictReader([lines[h]]+[l for l in lines[h+3:end] if l.strip() and not l.startswith('#')],delimiter='\t') if r.get('ID','').strip().isdigit()]
c=collections.Counter(r['Cluster'].strip() for r in rows)
pl=[r for r in rows if r['Cluster'].strip().lower()=='pleiades']; ids=collections.Counter(r['ID'].strip() for r in pl)
out={'catalog':'Ilin et al. A&A 645 A42 (2021); CDS VizieR J/A+A/645/A42','query':'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/645/A42&-out.all=1&-out.max=10000','all_records':len(rows),'cluster_counts':dict(c),'pleiades':{'events':len(pl),'distinct_EPIC_ids':len(ids),'median_events_per_detected_star':statistics.median(ids.values()),'one_event_stars':sum(v==1 for v in ids.values()),'multiple_event_stars':sum(v>1 for v in ids.values()),'median_relative_amplitude':statistics.median(float(r['Ampl-rec']) for r in pl)},'limits':'Flare-positive catalogue only; excludes non-detections. No comparison of whole-cluster total against historical estimate without membership, completeness, baseline, sensitivity and bandpass. Not a novel discovery.'}
print(json.dumps(out,indent=2))
(p/'pleiades-result.json').write_text(json.dumps(out,indent=2))
