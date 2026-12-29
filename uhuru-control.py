"""Public 4U catalog summary and known 3C273 positional control. Never treats missing catalog matches as discoveries."""
import pathlib, urllib.request, urllib.parse, json
from astropy.io.votable import parse_single_table
from astropy.coordinates import SkyCoord
import numpy as np
BASE="https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync?"
def query(q,file):
 url=BASE+urllib.parse.urlencode(dict(REQUEST="doQuery",LANG="ADQL",QUERY=q))
 p=pathlib.Path(file)
 if not p.exists():p.write_bytes(urllib.request.urlopen(url,timeout=40).read())
 return parse_single_table(str(p)).to_table()
t=query("SELECT * FROM uhuru4","uhuru4-tap.xml")
a=np.asarray(t["error_area"],float)
comments=[str(c).strip() for c in t["comments"]]
r=next(r for r in t if r["name"]=="4U1226+02")
p=SkyCoord(float(r["ra"]),float(r["dec"]),unit="deg")
known=SkyCoord(187.27770,2.05230,unit="deg") # NASA HEASARC NICER calibration
rad=float(np.sqrt(float(r["error_area"])/np.pi))
def qry(rad,file):
 return query(f"SELECT TOP 50 name,ra,dec FROM erass1hard WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r['ra']},{r['dec']},{rad}))",file)
n=qry(rad,"erass-3c273.xml");wide=qry(0.4,"erass-3c273-expanded.xml")
res=dict(catalog_rows=len(t),blank_historical_comment_count=sum(c in ("","--","None") for c in comments),
 median_error_area_deg2=float(np.median(a)),area_gt_1deg2=int(sum(a>1)),
 area_gt_0_1deg2=int(sum(a>.1)),max_error_area_deg2=float(np.max(a)),
 percentile_90_error_area_deg2=float(np.percentile(a,90)),
 known_control="3C 273 / 4U1226+02",historical_ra_deg=float(r["ra"]),historical_dec_deg=float(r["dec"]),
 historical_error_area_deg2=float(r["error_area"]),area_equivalent_radius_arcmin=rad*60,
 known_offset_arcmin=float(p.separation(known).arcmin),small_circle_matches=len(n),wide_circle_radius_deg=.4,
 wide_circle_matches=len(wide),wide_matches=[dict(name=str(v["name"]),ra_deg=float(v["ra"]),dec_deg=float(v["dec"]),offset_from_known_arcsec=float(known.separation(SkyCoord(v["ra"],v["dec"],unit="deg")).arcsec)) for v in wide],
 caveat="Circular area proxy is not original elongated confidence polygon. Missing catalog counterpart does not establish source disappearance. 4U and eRASS1HARD bands and thresholds differ.")
pathlib.Path("uhuru-control-result.json").write_text(json.dumps(res,indent=2))
print(json.dumps(res,indent=2))
