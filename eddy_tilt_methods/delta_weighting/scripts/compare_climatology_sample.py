#!/usr/bin/env python3
"""Compare published p=1 and candidate p=1/2 on three climatology partitions.

A small deterministic feasibility sample, not a representative climatology.
"""
import argparse
import hashlib
import importlib.util
import json
import platform
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

PUBLISHED_SHA='9a0dfb7bb8f436a0ab00fd87507f430a3221716330e6738dfd012397fda39104'

def digest(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path);obj=importlib.util.module_from_spec(spec);spec.loader.exec_module(obj);return obj

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sample-dir',type=Path,required=True)
    p.add_argument('--published-tilt',type=Path,required=True,help='released pipeline core/tilt.py')
    p.add_argument('--variant',type=Path,required=True,help='MOM6 delta_tilt.py')
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    if args.output.exists(): raise FileExistsError(args.output)
    if digest(args.published_tilt)!=PUBLISHED_SHA: raise ValueError('Published release checksum mismatch')
    old=load('published',args.published_tilt);new=load('candidate',args.variant)
    refpath=args.sample_dir/'tilt_tilt_dataset.parquet'; pub=pd.read_parquet(refpath)
    files=sorted(args.sample_dir.glob('vertical_profiles_fnumber=*.parquet'))
    if len(files)!=3: raise ValueError('Expected three retained sample partitions')
    frames=[]; selection=[]; reference_missing=0; mismatch=0
    for f in files:
        a=pd.read_parquet(f);counts=a.groupby(['Eddy','Day']).Depth.transform('count');a=a[counts>=3]
        ids=[int(e) for e in sorted(a.Eddy.unique()) if a[a.Eddy.eq(e)].Day.nunique()>=9][:10]
        selection.append(dict(partition=f.name,eddies=ids,sha256=digest(f)))
        for eddy in ids:
            g=a[a.Eddy.eq(eddy)]
            original=old.compute_weighted_tilt(g,eddy,bearing_offset=20,temporal_sigma_days=1.)
            candidate=new.compute_weighted_tilt(g,eddy,bearing_offset=20,temporal_sigma_days=1.,weight_power=.5)
            local_p1=new.compute_weighted_tilt(g,eddy,bearing_offset=20,temporal_sigma_days=1.,weight_power=1.)
            if not np.array_equal(original.Day,local_p1.Day): raise ValueError('Variant p=1 day mismatch')
            np.testing.assert_allclose(original.TiltDis,local_p1.TiltDis,atol=1e-9,rtol=1e-9,equal_nan=True)
            np.testing.assert_allclose(original.TiltDir,local_p1.TiltDir,atol=1e-8,rtol=1e-9,equal_nan=True)
            merged=original.merge(candidate,on=['Eddy','Day'],suffixes=('_p1','_p05')).merge(pub,on=['Eddy','Day'],how='left',indicator=True)
            reference_missing+=int((merged['_merge']!='both').sum())
            merged=merged[merged['_merge']=='both'].copy()
            valid=np.isfinite(merged.TiltDis_p1)&np.isfinite(merged.TiltDis)&np.isfinite(merged.TiltDir_p1)&np.isfinite(merged.TiltDir)
            same=valid&np.isclose(merged.TiltDis_p1,merged.TiltDis,rtol=1e-9,atol=1e-6)&np.isclose((merged.TiltDir_p1-merged.TiltDir+180)%360-180,0,atol=1e-6)
            mismatch+=int((valid&~same).sum())
            merged=merged[same].copy();merged['partition']=f.name;frames.append(merged)
        print(f.name,'eddies',len(ids),flush=True)
    result=pd.concat(frames,ignore_index=True).dropna(subset=['TiltDis_p05','TiltDir_p05'])
    if result.empty: raise RuntimeError('No matched valid records')
    result['distance_change_km']=result.TiltDis_p05-result.TiltDis_p1
    result['bearing_change_deg']=(result.TiltDir_p05-result.TiltDir_p1+180)%360-180
    result['crosses_5km']=(result.TiltDis_p1>=5)!=(result.TiltDis_p05>=5)
    args.output.mkdir(parents=True)
    result.to_csv(args.output/'paired_sample.csv',index=False)
    summary=dict(eddies=int(result[['partition','Eddy']].drop_duplicates().shape[0]),eddy_days=len(result),
        published_median_km=float(result.TiltDis_p1.median()),candidate_median_km=float(result.TiltDis_p05.median()),
        median_change_km=float(result.distance_change_km.median()),median_absolute_bearing_change_deg=float(result.bearing_change_deg.abs().median()),
        crosses_5km=int(result.crosses_5km.sum()),reference_rows_missing=reference_missing,
        local_vs_published_finite_mismatch=mismatch,selection=selection,reference_sha256=digest(refpath),
        published_code_sha256=digest(args.published_tilt),variant_code_sha256=digest(args.variant),script_sha256=digest(Path(__file__)),
        python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,
        note='First ten eligible eddy IDs in each of three selected partitions; non-random and not representative. Local windows with p=1 differing from full published table excluded.')
    (args.output/'metadata.json').write_text(json.dumps(summary,indent=2)+'\n')
    fig,ax=plt.subplots(1,2,figsize=(10,4.5),layout='constrained')
    ax[0].scatter(result.TiltDis_p1,result.TiltDis_p05,s=9,alpha=.4);mx=max(result.TiltDis_p1.max(),result.TiltDis_p05.max());ax[0].plot([0,mx],[0,mx],'k--',lw=1)
    ax[0].set(xlabel='Published p=1 distance (km)',ylabel='Candidate p=0.5 distance (km)',title='Paired eddy-days')
    ax[1].hist(result.distance_change_km,bins=40,color='steelblue');ax[1].axvline(0,color='black',lw=.8);ax[1].set(xlabel='Candidate minus published (km)',ylabel='Eddy-days')
    for a in ax:a.grid(alpha=.2)
    fig.suptitle('SEACOFS preliminary sample: Delta weighting');fig.savefig(args.output/'comparison.png',dpi=160);plt.close(fig)
    print(json.dumps({k:v for k,v in summary.items() if k!='selection'},indent=2))

if __name__=='__main__':main()
