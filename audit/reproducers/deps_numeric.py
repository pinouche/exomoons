#!/usr/bin/env python3
"""Small deterministic tests. All reported flux errors are absolute ppm."""
import numpy as np
from scipy.integrate import quad
from exomoons.transit import Model
import pandoramoon as pm
from pandoramoon.constants import G,R_SUN,M_JUP,M_EARTH,R_EARTH,M_SUN,DAY
from pandoramoon.search import planet_mass_estimate
from pandoramoon.sampling import _Model,PARAMS
from pandoramoon.kernel import _moon_setup
from pandoramoon.ellipse import ellipse
from pandoramoon.grids import x_bary_grid
from pandoramoon.occult import occult
from pandoramoon.eclipse import eclipse
from pandoramoon.gp import GP
from pandoramoon.helpers import resample
print('layout',PARAMS)
pri=pm.default_priors(0.,20.,.1,M_planet=M_JUP)
t=np.linspace(-.2,.2,49)
like=pm.Likelihood(t,np.ones(t.size),np.full(t.size,.001),epoch_distance=20.)
m=_Model(like,pri,'moon','auto',0.)
print('D length, floor, excluded',len(m.D),m.p_lo,m.F_excluded)
M=2*M_JUP
pmin=2*np.pi*np.sqrt((.06*.8*R_SUN)**3/(G*M))/DAY
print('actual shortest',pmin,'ratio',m.p_lo/pmin)
print('interior admissible a/R*, invalid?',_moon_setup(.801*R_SUN,20.,30.,1.499*M_JUP,.499*M_JUP,1.05*pmin,0.,.0501,.0101,1.))
rng=np.random.default_rng(2026)
R=rng.uniform(.8,1.2,200000)*R_SUN*rng.uniform(.01,.07,200000)
rho=rng.uniform(0.,.5,200000)*M_JUP/(4*np.pi*R**3/3)/1000
print('rho >20,100',np.mean(rho>20),np.mean(rho>100))
print('mass jump',*[planet_mass_estimate(r*R_EARTH/R_SUN)/M_EARTH for r in [7.9,8.01]])
reach=lambda s:pm.moon_reach(per_bary=20.,priors=pri,M_star=M_SUN*s)
print('reach ratios',reach(.5)/reach(1),reach(.3)/reach(1))
print('resample',resample(np.arange(10,dtype=float),5))
def orbit(O,tau):
    return np.array(ellipse(.8,1.2,tau,O,86.,t,t,.2,.3))
xm,ym,xp,yp=orbit(30.,.1)
print('barycentre,fold',np.max(abs((xp+.2*xm)/1.2-t)),np.max(abs(orbit(210.,.6)-orbit(30.,.1))))
err=np.linspace(.0001,.0003,len(t))
flux=1+err*rng.normal(size=len(t))
gp=GP(.0005,.04)
z=abs(t[:,None]-t[None,:])/(np.sqrt(2)*.04)
C=.0005**2*np.exp(-z)*(np.cos(z)+np.sin(z))+np.diag(err**2)
ref=-.5*((flux-1)@np.linalg.solve(C,flux-1)+np.linalg.slogdet(C)[1]-2*np.sum(np.log(err)))
print('SHO logL error',gp.loglike_noise(t,flux,err)-ref)
u,v=.5,.2
for a,P in [(5.,2.5),(10.,6.),(30.,30.)]:
    t=np.linspace(0,P/(4*a),301)
    f=lambda t,c: Model(t,np.full(t.size,c))(0.,P,.1,a,.8,u,v)
    x=x_bary_grid(t,a,P,0.,0.,P,0.,0.)
    print('a, chord ppm',a,1e6*max(abs(f(t,1)-occult(np.hypot(x,.8),.1,u,v))))
    for cad in [200,600,1765]:
        tt=t[:,None]+((np.arange(1000)+.5)/1000-.5)*cad/DAY
        print('cad, endpoint ppm',cad,1e6*max(abs(f(t,cad)-f(tt.ravel(),1).reshape(tt.shape).mean(axis=1))))
# Independent lens integral for collinear disks. Vertical half-height h(x)
# is the minimum over star, planet and moon. Integrate quadratic I(mu) in y analytically.
def lens(p,r,m,s):
    disks=[(0.,1.),(p,r),(m,s)]
    def strip(x):
        a=1-x*x
        h=np.sqrt(max(0,min(k*k-(x-z)**2 for z,k in disks)))
        return 2*((1-u-v)*h+(u+2*v)*.5*(h*np.sqrt(max(0,a-h*h))+a*np.arcsin(min(1,h/np.sqrt(a))))-v*(a*h-h**3/3))
    return quad(strip,max(z-k for z,k in disks),min(z+k for z,k in disks),epsabs=1e-12,epsrel=1e-10,limit=300)[0]/(np.pi*(1-u/3-v/6))
for p,r,m,s in [(.5,.1,.59,.05),(.89,.1,.98,.05),(.9,.1,.99,.05),(.88,.15,.98,.07),(.93,.1,1.01,.03)]:
    A=lambda x:np.array([x],float)
    fm=occult(A(m),s,u,v)
    corrected=eclipse(A(p),A(0),A(m),A(0),r,s,fm.copy(),u,v)
    print('lens',p,r,m,s,'ppm error',1e6*(corrected[0]-fm[0]-lens(p,r,m,s)))
