#!/usr/bin/env python3
"""EXOMOONS_RUN=kepler2_rerun .venv/bin/python -B audit/reproducers/legacy_depth.py"""
import tempfile, os
with tempfile.TemporaryDirectory() as td:
 os.environ["NUMBA_CACHE_DIR"]=td
 from exomoons import vet
 import numpy as np
 c=vet._context("KOI-3444.01")
 d=vet.epoch_depths(c)
 w=1/d.depth_err.to_numpy()**2
 mean=np.average(d.depth,weights=w)
 def score(y):
    deep=y>=np.median(y,axis=1,keepdims=True)
    def split(m):
        return ((m*w*y).sum(1)/(m*w).sum(1),1/np.sqrt((m*w).sum(1)))
    hi,a=split(deep)
    lo,b=split(~deep)
    return np.maximum((hi/1.49-lo)/np.hypot(a/1.49,b),((hi[:,None]/1.49-y)/np.hypot(a[:,None]/1.49,1/np.sqrt(w))).max(1))
 z=score(d.depth.to_numpy()[None,:])[0]
 u=score(np.random.default_rng(42).normal(mean,1/np.sqrt(w),(20000,len(w))))
 print(len(w),mean,vet.depth_check(c)['depth_missing_sigma'],z,np.median(u),np.mean(u>5),np.mean(u>=z))
