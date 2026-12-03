"""Diagnostic exponent sweep on saved bathtub profiles; no production changes."""
from pathlib import Path
import argparse
import hashlib
import platform
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--profiles',required=True,type=Path)
parser.add_argument('--reference',required=True,type=Path,help='original Delta results CSV')
parser.add_argument('--output',required=True,type=Path,help='new output directory')
parser.add_argument('--settings',type=Path,default=Path(__file__).resolve().parents[1]/'settings/bathtub.json')
args=parser.parse_args()
config=json.loads(args.settings.read_text())
dest=args.output
if dest.exists(): raise FileExistsError(f'Output directory already exists: {dest}')
a=pd.read_csv(args.profiles)
reference=pd.read_csv(args.reference).set_index('Day')
counts=a.groupby('Day').Depth.transform('count'); a=a[counts>=3]
profiles={int(day):f.sort_values('Depth') for day,f in a[a.Depth<=1000].groupby('Day')}
target=np.arange(0,1010,10);temporal=np.exp(-.5*np.arange(-2,3)**2)
powers=np.unique(np.asarray(config['powers'],float)); rows=[]
for day in sorted(reference.index):
    xs=[];ys=[]
    for t in range(day-2,day+3):
        f=profiles[t];depth=f.Depth.to_numpy();valid=target[(target>=depth.min())&(target<=depth.max())]
        xs.append(pd.Series(np.diff(np.interp(valid,depth,f.xc)),index=valid[:-1]))
        ys.append(pd.Series(np.diff(np.interp(valid,depth,f.yc)),index=valid[:-1]))
    X=pd.concat(xs,axis=1);Y=pd.concat(ys,axis=1)
    mask=X.iloc[:,2].notna()&Y.iloc[:,2].notna();X=X[mask];Y=Y[mask]
    def mean(v):
        vals=v.to_numpy();valid=np.isfinite(vals)
        return np.nansum(vals*temporal,axis=1)/(valid*temporal).sum(axis=1)
    z=X.index.to_numpy(float);points=np.column_stack((np.cumsum(mean(X)),np.cumsum(mean(Y)),z))
    variance=(X.var(axis=1)+Y.var(axis=1)).to_numpy()
    finite=np.isfinite(points).all(axis=1)&np.isfinite(variance)
    points=points[finite];variance=variance[finite];z=z[finite]
    if len(z)<5 or np.ptp(z)<200: continue
    for power in powers:
        weights=(variance+config['epsilon_km2'])**(-power);weights/=weights.max();centre=np.average(points,axis=0,weights=weights)
        _,_,vt=np.linalg.svd((points-centre)*np.sqrt(weights)[:,None],full_matrices=False)
        vec=vt[0]
        if abs(vec[2])<1e-10: continue
        endpoints=centre+(np.array([z.min(),z.max()])[:,None]-centre[2])/vec[2]*vec
        dx,dy=endpoints[0,:2]-endpoints[1,:2]
        rows.append(dict(day=int(day),p=float(power),distance_km=float(np.hypot(dx,dy)),
                         direction_deg=float((np.degrees(np.arctan2(dx,dy))+360)%360),
                         shallow_weight_fraction=float(weights[z<200].sum()/weights.sum()),
                         max_weight_fraction=float(weights.max()/weights.sum()),
                         depth_top_m=float(z.min()),depth_bottom_m=float(z.max())))
out=pd.DataFrame(rows)
v=out[np.isclose(out.p,1.)].set_index('day'); common=v.index.intersection(reference.index)
if len(common) != len(v) or len(common) == 0: raise ValueError('Reference results do not cover the reconstructed days')
np.testing.assert_allclose(v.loc[common,'distance_km'],reference.loc[common,'TiltDis'],rtol=1e-8,atol=1e-9)
circular=((v.loc[common,'direction_deg']-reference.loc[common,'TiltDir']+180)%360)-180
np.testing.assert_allclose(circular,0,atol=1e-6)
dest.mkdir(parents=True)
out.to_csv(dest/'bathtub_power_sweep.csv',index=False)
metadata={'profiles':str(args.profiles),'profiles_sha256':hashlib.sha256(args.profiles.read_bytes()).hexdigest(),'reference':str(args.reference),'reference_sha256':hashlib.sha256(args.reference.read_bytes()).hexdigest(),'settings':config,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'scope':'exploratory bathtub weighting sweep; not a replacement for published estimates'}
(dest/'metadata.json').write_text(json.dumps(metadata,indent=2)+'\n')
print('Published estimator reproduced for',len(common),'days')
# Heatmaps retain gaps: missing values are not treated as zero.
fig,axes=plt.subplots(3,1,figsize=(14,11),sharex=True,layout='constrained')
for ax,column,label,cmap,vmin,vmax in [(axes[0],'distance_km','Delta distance (km)','viridis',0,None),
 (axes[1],'direction_deg','Deep-to-surface bearing (degrees)','twilight',0,360),
 (axes[2],'shallow_weight_fraction','Weight fraction above 200 m','magma',0,1)]:
    matrix=out.pivot(index='p',columns='day',values=column).sort_index()
    # p is unevenly spaced because 1/3 is included explicitly; pcolormesh uses real coordinates.
    image=ax.pcolormesh(matrix.columns,matrix.index,np.ma.masked_invalid(matrix.to_numpy()),shading='nearest',cmap=cmap,vmin=vmin,vmax=vmax)
    ax.axhline(.5,color='white',ls='--',lw=.8);ax.axhline(1/3,color='white',ls=':',lw=.8)
    ax.set_ylabel('Exponent p');fig.colorbar(image,ax=ax,label=label)
axes[-1].set_xlabel('Reference day (zero-based daily record)');fig.suptitle('Bathtub eddy: sensitivity of Delta to depth-weight exponent',fontsize=15)
fig.savefig(dest/'bathtub_p_sweep_time.png',dpi=160);plt.close(fig)
fig,axes=plt.subplots(1,3,figsize=(14,4.5),layout='constrained')
for day in config['plot_days']:
    f=out[out.day==day].sort_values('p');axes[0].plot(f.p,f.distance_km,label=f'Day {day}');axes[1].plot(f.p,f.direction_deg);axes[2].plot(f.p,100*f.shallow_weight_fraction)
for ax in axes:
    ax.axvline(.5,color='0.5',ls='--',lw=.8);ax.axvline(1/3,color='0.5',ls=':',lw=.8);ax.set_xlabel('Exponent p');ax.grid(alpha=.2)
axes[0].set_ylabel('Delta distance (km)');axes[1].set_ylabel('Deep-to-surface bearing (degrees)');axes[2].set_ylabel('Weight above 200 m (%)');axes[0].legend(fontsize=8)
fig.suptitle('Exponent sensitivity on selected days',fontsize=14);fig.savefig(dest/'bathtub_p_sweep_selected.png',dpi=160);plt.close(fig)
print('Saved',dest/'bathtub_p_sweep_time.png',dest/'bathtub_p_sweep_selected.png')
for p in [0.,.25,1/3,.5,1.]:
    q=out[np.isclose(out.p,p)]; print('p',round(p,3),'median km',round(q.distance_km.median(),2),'median upper-weight fraction',round(q.shallow_weight_fraction.median(),4),'days',len(q))
