#!/usr/bin/env python3
"""Analytic flat-likelihood check for the capped model's omitted tail."""
import numpy as np
from pandoramoon import default_priors,Likelihood
from pandoramoon.sampling import _Model
from pandoramoon.constants import M_JUP
from exomoons.gauntlet2 import cap_prior_mass
for P in [5.,20.,100.]:
    pri=default_priors(0.,P,.1,M_planet=M_JUP)
    like=Likelihood(np.linspace(-.2,.2,21),np.ones(21),np.full(21,.001),epoch_distance=P)
    F=_Model(like,pri,'moon','auto',0.).F_excluded
    C=cap_prior_mass(pri)
    print(P,F,C,'flat offset',np.log(((1-F)*C+F)/C),'excess B',F*(1/C-1))
