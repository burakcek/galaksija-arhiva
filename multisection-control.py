"""Public NASA TESS known positive control. No new object classification."""
import numpy as np, json, pathlib
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from statistics import median
root=pathlib.Path(".")
files=sorted(root.glob("pi-men-spoc-s*.fits"))
assert len(files)>=4
def read(p):
 with fits.open(p) as h:
  a=h[1].data
  q=np.isfinite(a["TIME"])&np.isfinite(a["PDCSAP_FLUX"])&np.isfinite(a["PDCSAP_FLUX_ERR"])&(a["QUALITY"]==0)&(a["PDCSAP_FLUX_ERR"]>0)
  t=np.array(a["TIME"][q],float); y=np.array(a["PDCSAP_FLUX"][q],float)
 order=t.argsort();t=t[order];y=y[order]
 # Separate data gaps to avoid creating false trends across discontinuities.
 out=[]
 for ix in np.split(np.arange(len(t)),np.where(np.diff(t)>.3)[0]+1):
  if len(ix)<50: continue
  a=t[ix];b=y[ix];n=min(len(ix)//2*2-1,721);n=max(3,n)
  if n%2==0:n-=1
  b=b/median_filter(b,size=n,mode='nearest')
  med=np.median(b);mad=1.4826*np.median(abs(b-med));keep=abs(b-med)<8*mad
  a,b=a[keep],b[keep]
  # Non-overlapping 10-min bins, propagated empirical scatter per segment.
  k=np.floor((a-a[0])/(10/1440)).astype(int)
  for j in np.unique(k):
   m=k==j
   if m.sum()<3:continue
   out.append((np.mean(a[m]),np.median(b[m]),max(mad/np.sqrt(m.sum()),1e-5)))
 return np.asarray(out)
train=[p for p in files if not p.stem.endswith("95")]
hold=[p for p in files if p.stem.endswith("95")]
arr=[read(p) for p in train]
t,y,dy=np.concatenate(arr).T
b=BoxLeastSquares(t,y,dy=dy)
# Fixed search range chosen before inspecting results. Frequency grid determined by observing baseline.
duration=np.array([.06,.09,.12,.15,.18])
# Search each sector separately at identical coarse periods (unknown phase).
coarse=np.linspace(1,12,4500)
scores=[]
for a in arr:
 tt,yy,ee=a.T
 rr=BoxLeastSquares(tt,yy,dy=ee).power(coarse,duration,objective="snr")
 # Sum standardized sector periodograms, so a single noisy sector cannot dominate.
 med=np.median(rr.power); mad=max(1.4826*np.median(abs(rr.power-med)),1e-3)
 scores.append((rr.power-med)/mad)
combined=np.median(np.stack(scores),axis=0)
pc=float(coarse[np.argmax(combined)])
# Local coherent search around the strongest independent-periodogram peak.
refine=np.linspace(max(1,pc-.04),min(12,pc+.04),450)
r=b.power(refine,duration,objective="snr")
i=int(np.nanargmax(r.power))
per,ep,dur,dep,snr=[float(z[i]) for z in (r.period,r.transit_time,r.duration,r.depth,r.power)]
reference=6.266571 # original public TOI alert, not the latest precise ephemeris
# Validate independently using the candidate period and epoch from training.
results=[]
for p,v in zip(train,arr):
 tt,ff,ee=v.T; ph=(tt-ep+per/2)%per-per/2; mi=abs(ph)<dur/2; mo=(abs(ph)>.9*dur)&(abs(ph)<.28)
 results.append(dict(file=p.name,bins=len(v),depth_ppm=float((np.median(ff[mo])-np.median(ff[mi]))*1e6),in_bins=int(mi.sum()),out_bins=int(mo.sum()),url=p.with_suffix('.url').read_text()))
if hold:
 for p in hold:
  tt,ff,ee=read(p).T; ph=(tt-ep+per/2)%per-per/2;mi=abs(ph)<dur/2;mo=(abs(ph)>.9*dur)&(abs(ph)<.28)
  results.append(dict(file=p.name,held_out=True,bins=len(tt),depth_ppm=float((np.median(ff[mo])-np.median(ff[mi]))*1e6),in_bins=int(mi.sum()),out_bins=int(mo.sum()),url=p.with_suffix('.url').read_text()))
out=dict(target='TIC 261136679 (Pi Mensae)',train_sectors=[p.stem for p in train],bin_count=len(t),baseline_days=float(t.max()-t.min()),period_days=per,reference_alert_period_days=reference,difference_seconds=(per-reference)*86400,epoch_btjd=ep,duration_hours=dur*24,depth_ppm=dep*1e6,bls_snr=snr,coarse_trial_periods=len(coarse),coarse_peak_days=pc,coherent_trial_periods=len(r.period),sector_results=results,classification='Known-target methodological validation, not a new discovery')
pathlib.Path("multisection-result.json").write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2),flush=True)
fig,ax=plt.subplots(1,2,figsize=(12,4.3));ax[0].plot(coarse,combined,color="#235577",lw=.8);ax[0].axvline(per,c="#cb6b16",ls="--");ax[0].set(xlabel="Period (days)",ylabel="Median sector standardized power",title="Multi-sector period search")
ph=((t-ep+per/2)%per)-per/2;m=abs(ph)<.35
ax[1].scatter(ph[m]*24,(y[m]-1)*1e6,s=4,alpha=.25,color="#235577")
for x in np.linspace(-.34,.34,48):
 m=abs(ph-x)<.007
 if m.sum()>0:ax[1].scatter(x*24,(np.median(y[m])-1)*1e6,s=16,color="#ce731d")
ax[1].set(xlabel="Hours from estimated transit",ylabel="Relative flux (ppm)",title="Pi Mensae: known control")
fig.tight_layout();fig.savefig("multisection-control.png",dpi=160)
