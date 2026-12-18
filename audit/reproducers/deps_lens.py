#!/usr/bin/env python3
"""Cross-check weighted lens area using 2D midpoint pixels, varying resolution."""
import numpy as np
from pandoramoon.eclipse import eclipse
from pandoramoon.occult import occult
A=lambda x:np.array([x],float)
for p in [.899,.9,.901]:
    m=.99
    fm=occult(A(m),.05,.5,.2)
    est=eclipse(A(p),A(0),A(m),A(0),.1,.05,fm.copy(),.5,.2)[0]-fm[0]
    for n in [500,2000]:
        x=.94+.1*(np.arange(n)+.5)/n
        tot=0.
        for y in .05*(np.arange(n)+.5)/n:
            use=(x*x+y*y<1)&((x-m)**2+y*y<.05**2)&((x-p)**2+y*y<.1**2)
            v=1-np.sqrt(1-x[use]**2-y*y)
            tot+=np.sum(1-.5*v-.2*v**2)
        print(p,n,1e6*(est-tot*(.1/n)**2/(np.pi*.8)))
