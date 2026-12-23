"""Cross-check instantaneous planet-only quadrature against batman over ingress and egress."""
import numpy as np
from synthetic import blocked
import batman

p=batman.TransitParams()
p.t0,p.per,p.rp,p.a,p.inc,p.ecc,p.w,p.u,p.limb_dark=0.,10.,.07,19.5,np.degrees(np.arccos(.3/19.5)),0.,90.,[.4,.2],"quadratic"
t=np.linspace(-.11,.11,3001)
x=p.a*np.sin(2*np.pi*t/p.per)
y=.3*np.cos(2*np.pi*t/p.per)
loss=1-batman.TransitModel(p,t).light_curve(p)
diff=1e6*(blocked(x,y,p.rp,x,y,0.)-loss)
print("instantaneous RMS ppm",np.sqrt(np.mean(diff**2)),"max ppm",np.max(abs(diff)))
