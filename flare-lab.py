"""Reproduce descriptive K2 catalog summaries; not a new discovery.
Run: python flare-lab.py stars.tsv flares.tsv > flare-lab.json
CDS VizieR: J/A+A/645/A42/stars and /flares.
"""
import csv, collections, json, pathlib, sys, statistics
def read(path):
    lines=pathlib.Path(path).read_text().splitlines()
    start=next(i for i,s in enumerate(lines) if s.startswith('recno\t'))
    end=next((i for i in range(start+3,len(lines)) if lines[i].startswith('#Table')),len(lines))
    return [{k:v.strip() for k,v in r.items() if k and v is not None} for r in csv.DictReader([lines[start]]+[s for s in lines[start+3:end] if s.strip() and not s.startswith('#')],delimiter='\t') if r.get('ID','').strip().isdigit()]
stars=read(sys.argv[1]); flares=read(sys.argv[2])
star_ids={s['ID'] for s in stars}; counts=collections.Counter(f['ID'] for f in flares)
assert len(stars)==len(star_ids) and not (set(counts)-star_ids)
assert {s['ID'] for s in stars if s['Flares']=='*'}==set(counts)
def countbins(ids):
    b=[0]*5
    for i in ids:
        n=counts[i]; b[0 if n==0 else 1 if n==1 else 2 if n<=3 else 3 if n<=9 else 4]+=1
    return b
bins=[]
for lo,hi in [(2500,3000),(3000,3500),(3500,4000),(4000,4500),(4500,5000),(5000,6001)]:
    ids=[r['ID'] for r in stars if r['Teff'].isdigit() and lo<=int(r['Teff'])<hi]
    n=sum(i in counts for i in ids)
    bins.append({'min_K':lo,'max_K_exclusive':hi,'sample':len(ids),'detected':n,'percent':100*n/len(ids) if ids else None})
pl=[f for f in flares if f['Cluster'].lower()=='pleiades']; plids={f['ID'] for f in pl}
pcounts=collections.Counter(f['ID'] for f in pl)
amp=[float(f['Ampl-rec']) for f in pl if f['Ampl-rec'] and not f['Note']]
out={'source':'Ilin et al. 2021, A&A 645 A42, CDS catalogue J/A+A/645/A42','stars':len(stars),'detected_stars':len(counts),'no_catalogued_flares':len(stars)-len(counts),'flares':len(flares),'detection_fraction_pct':100*len(counts)/len(stars),'count_bins':dict(zip(['0','1','2–3','4–9','10+'],countbins(star_ids))),'temperature_bins':bins,'temperature_unbinned':len(stars)-sum(b['sample'] for b in bins),'pleiades_star_count_with_flares':len(plids),'pleiades_flares':len(pl),'pleiades_multiple':sum(n>1 for n in pcounts.values()),'pleiades_unflagged_amplitude_count':len(amp),'pleiades_unflagged_median_percent':100*statistics.median(amp),'limitations':'Detected fraction of published sample only. Temperature bins mix clusters, ages, cadences and sensitivity; a zero does not prove inactivity. Stars table lacks cluster label; Pleiades denominator not estimated here. No causal inference or novel discovery.'}
print(json.dumps(out,ensure_ascii=False,indent=2))
