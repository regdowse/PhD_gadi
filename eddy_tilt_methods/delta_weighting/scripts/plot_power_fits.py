"""Experimental power-weight comparison; does not modify published outputs."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--profiles',type=Path,required=True)
parser.add_argument('--sweep',type=Path,required=True)
parser.add_argument('--output',type=Path,required=True,help='new figure file; never overwrites')
args=parser.parse_args()
if args.output.exists(): raise FileExistsError(args.output)
a=pd.read_csv(args.profiles)
ref=pd.read_csv(args.sweep)
powers=(1.,.5,1/3,.25,0.)
styles={1.:('forestgreen','--'),.5:('purple','-'),1/3:('crimson','-.'),.25:('deepskyblue',':'),0.:('dimgray','--')}

def reconstruct(day):
    target=np.arange(0,1010,10); xs=[];ys=[]
    for d in range(day-2,day+3):
        f=a[(a.Day==d)&(a.Depth<=1000)].sort_values('Depth')
        z=f.Depth.to_numpy();valid=target[(target>=z.min())&(target<=z.max())]
        xs.append(pd.Series(np.diff(np.interp(valid,z,f.xc)),index=valid[:-1]))
        ys.append(pd.Series(np.diff(np.interp(valid,z,f.yc)),index=valid[:-1]))
    X=pd.concat(xs,axis=1);Y=pd.concat(ys,axis=1)
    keep=X.iloc[:,2].notna()&Y.iloc[:,2].notna();X=X[keep];Y=Y[keep]
    tw=np.exp(-.5*np.arange(-2,3)**2)
    def mean(v):
        arr=v.to_numpy();good=np.isfinite(arr)
        return np.nansum(arr*tw,axis=1)/(good*tw).sum(axis=1)
    z=X.index.to_numpy(dtype=float);x=np.cumsum(mean(X));y=np.cumsum(mean(Y))
    var=(X.var(axis=1)+Y.var(axis=1)).to_numpy()
    return z,np.column_stack((x,y,z)),var

def fit(pts,var,p):
    w=(var+1e-10)**(-p);w/=w.max();mean=np.average(pts,axis=0,weights=w)
    _,_,vt=np.linalg.svd((pts-mean)*np.sqrt(w)[:,None],full_matrices=False)
    v=vt[0];return mean+(pts[:,2,None]-mean[2])/v[2]*v

fig,axs=plt.subplots(4,2,figsize=(12,15),layout='constrained'); output=[]
for i,day in enumerate((30,60,120,180)):
    z,pts,var=reconstruct(day)
    raw=a[(a.Day==day)&(a.Depth<=1000)].sort_values('Depth')
    # Anchor the reconstructed line at the reference-day centre interpolated at the
    # first supported depth. Preserve each fitted line's intercept relative to it.
    anchor=np.array([np.interp(z[0],raw.Depth,raw.xc),np.interp(z[0],raw.Depth,raw.yc)])
    surface=np.array([raw.xc.iloc[0],raw.yc.iloc[0]])
    translation=anchor-surface-pts[0,:2]
    raw_xy=raw[['xc','yc']].to_numpy()-surface
    for j in range(2):
        ax=axs[i,j];ax.plot(raw_xy[:,j],raw.Depth,'o-',color='black',ms=3,lw=1,label='Reference-day ESP centres')
        ax.plot(pts[:,j]+translation[j],z,color='darkorange',lw=2,label='Five-day reconstruction')
        ax.set(xlabel=('East–west x' if j==0 else 'North–south y')+' displacement (km)',ylim=(900,0));ax.grid(alpha=.2)
    for p in powers:
        line=fit(pts,var,p);dist=float(np.linalg.norm(line[-1,:2]-line[0,:2]));output.append(dict(day=day,p=p,distance_km=dist))
        expected=ref[(ref.day==day)&np.isclose(ref.p,p)]
        if len(expected)!=1: raise ValueError(f'Sweep missing day={day}, p={p}')
        np.testing.assert_allclose(dist,expected.distance_km.iloc[0],rtol=1e-9)
        color,style=styles[p]
        for j in range(2): axs[i,j].plot(line[:,j]+translation[j],z,linestyle=style,color=color,lw=1.8,label=f'p={p:g}')
    axs[i,0].set_ylabel(f'Day {day}\nDepth (m)')
    recent=[v for v in output if v['day']==day]
    axs[i,0].set_title('Delta distance (km): ' + ', '.join(f"p={v['p']:.2g}: {v['distance_km']:.1f}" for v in recent), fontsize=9)
axs[0,1].legend(loc='best',fontsize=8);fig.suptitle('Bathtub eddy: effect of depth-weight exponent on Delta line',fontsize=15)
args.output.parent.mkdir(parents=True,exist_ok=True)
fig.savefig(args.output,dpi=160)
print(pd.DataFrame(output).pivot(index='day',columns='p',values='distance_km').round(2).to_string())
print('Figure:',args.output)
