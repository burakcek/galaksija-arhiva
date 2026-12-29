from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
import numpy as np
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import median_filter
from pathlib import Path
with fits.open("pi-men-s01.fits") as h:
    a=h[1].data
    mask=(a['QUALITY']==0)&np.isfinite(a['TIME'])&np.isfinite(a['PDCSAP_FLUX'])&np.isfinite(a['PDCSAP_FLUX_ERR'])&(a['PDCSAP_FLUX_ERR']>0)
    t=np.asarray(a['TIME'][mask],float); f=np.asarray(a['PDCSAP_FLUX'][mask],float); ferr=np.asarray(a['PDCSAP_FLUX_ERR'][mask],float)
fmed=np.median(f); f=f/fmed; ferr=ferr/fmed
# Robust 1 day median detrending; retain shallow transits.
trend=median_filter(f,size=721,mode="nearest")
yf=f/trend; ef=ferr/trend
ok=np.abs(yf-1)<0.015; t=t[ok]; yf=yf[ok]; ef=ef[ok]
model=BoxLeastSquares(t,yf,dy=ef)
periods=np.linspace(1,12,4500)
durations=[.06,.09,.12,.15,.18,.21]
power=model.power(periods,durations,objective="snr")
i=int(np.argmax(power.power))
per=float(power.period[i]); depth=float(power.depth[i]); epoch=float(power.transit_time[i]); dur=float(power.duration[i]); snr=float(power.power[i])
phase=((t-epoch+per/2)%per)-per/2
fig,ax=plt.subplots(1,2,figsize=(12,4.1)); ax[0].plot(power.period,power.power,color="#255a78",lw=1);ax[0].axvline(per,c="#e79d36",ls="--");ax[0].set(xlabel="Period (days)",ylabel="BLS S/N",title="Blind period search")
sel=np.abs(phase)<0.35
ax[1].scatter(phase[sel]*24,(yf[sel]-1)*1e6,s=2,alpha=.18,color="#456879")
for x in np.linspace(-.34,.34,50):
    m=np.abs(phase-x)<.007
    if m.sum()>0: ax[1].scatter(x*24,(np.median(yf[m])-1)*1e6,s=16,color="#b35c0b")
ax[1].set(xlabel="Hours from transit",ylabel="Relative flux (ppm)",title="Phase-folded control: Pi Mensae")
fig.tight_layout(); fig.savefig("tess-control.png",dpi=160)
result={"target":"Pi Mensae / TIC 261136679","source":"https://archive.stsci.edu/hlsps/tess-data-alerts/hlsp_tess-data-alerts_tess_phot_00261136679-s01_tess_v1_lc.fits","sector":1,"valid_points":len(t),"days_span":float(t.max()-t.min()),"period_days":per,"reference_days":6.266571,"delta_days":per-6.266571,"depth_ppm":depth*1e6,"duration_hours":dur*24,"bls_snr":snr,"epoch_btjd":epoch,"method":"PDCSAP, QUALITY=0, median detrend, BLS SNR; 1–12 d, durations 0.06–0.21 d","classification":"known positive control; no new planet"}
# Prior-informed diagnostic; not independent blind recovery.
local=model.power(np.linspace(6.0,6.5,2000),durations,objective="snr")
j=int(np.argmax(local.power))
p2=float(local.period[j]); e2=float(local.transit_time[j])
result["prior_test"]={"period_days":p2,"reference_days":6.266571,"difference_seconds":(p2-6.266571)*86400,"duration_hours":float(local.duration[j])*24,"depth_ppm":float(local.depth[j])*1e6,"bls_snr":float(local.power[j]),"epoch_btjd":e2}
result["classification"]="blind test failed: dominant period is different; prior-informed check recovered known period; no new candidate"
Path("control-result.json").write_text(json.dumps(result,indent=2))
phase2=((t-e2+p2/2)%p2)-p2/2
fig,ax=plt.subplots(figsize=(8,4.5));m=np.abs(phase2)<.35
ax.scatter(phase2[m]*24,(yf[m]-1)*1e6,s=3,alpha=.15,color="#456879")
for x in np.linspace(-.34,.34,50):
    v=np.abs(phase2-x)<.007
    if v.sum()>0: ax.scatter(x*24,(np.median(yf[v])-1)*1e6,s=20,color="#b35c0b")
ax.set(xlabel="Hours from known-period transit",ylabel="Relative flux (ppm)",title="Pi Mensae: prior-informed control, not a new discovery")
fig.tight_layout();fig.savefig("tess-prior-control.png",dpi=160)
print(json.dumps(result,indent=2))
