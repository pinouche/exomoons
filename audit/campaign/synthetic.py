"""Independent circular orbits + radial quadrature of the union of two silhouettes."""
from run import BASE, search
from types import SimpleNamespace
import numpy as np
from exomoons import transit as tr
import json,traceback

cases=["white","noiseless","red","spots","planet_ttv","dilution","small","moon","locked","near_locked",
       "sparse","grazing","one_precise","long","wrong_clock","duration"]
root=BASE/"synthetic"
root.mkdir(exist_ok=True)


def blocked(x,y,k,u,v,h,n=256):
    # For each ring intersect angular arcs using nearest wrapped centre and both adjoining turns.
    r,w=np.polynomial.legendre.leggauss(n)
    r=(r+1)/2
    q=1-np.sqrt(1-r*r)
    weights=w*r*(1-.4*q-.2*q*q)/(1-.4/3-.2/6)
    out=np.zeros(len(x))
    indices=np.flatnonzero((np.hypot(x,y)<1+k)|(np.hypot(u,v)<1+h))
    for ix in np.array_split(indices,len(indices)//256+1):
        def arc(a,b,radius):
            d=np.hypot(a[ix],b[ix])[:,None]
            return np.arccos(np.clip((r*r+d*d-radius**2)/(2*r*np.maximum(d,1e-20)),-1,1))
        a,b=arc(x,y,k),arc(u,v,h)
        angle=(np.arctan2(y[ix],x[ix])-np.arctan2(v[ix],u[ix]))[:,None]
        length=2*(a+b)
        for t in (angle,angle-2*np.pi,angle+2*np.pi):
            length-=np.maximum(0,np.minimum(a,t+b)-np.maximum(-a,t-b))
        out[ix]=(length/(2*np.pi))@weights
    return out


def simulate(case,align=False):
    rng=np.random.default_rng(42)
    cadence=1764 if case=="long" else 300
    time=np.arange(0,40,cadence/86400)
    if case=="sparse":
        time=time[(time<10)|(time>30)]
    epoch=(time//10).astype(int)
    t=(time[:,None]+np.arange(-4,5)*cadence/(9*86400)).ravel()
    e=(t//10).astype(int)
    dt=t-10*e-5
    if case=="planet_ttv":
        dt-=np.array([-.021,.022,.019,-.02])[e]
    if case=="duration":
        dt/=1+.1*(-1.)**e
    P=10
    a=(1.3271244e20*(86400*P/(2*np.pi))**2)**(1/3)/6.957e8
    b=.98 if case=="grazing" else .3
    x=a*np.sin(2*np.pi*dt/P)
    y=b*np.cos(2*np.pi*dt/P)
    period={"locked":1,"near_locked":1.002,"small":.67}.get(case,1.31)
    mass,radius=(1,.00916) if case=="small" else (7,.029)
    if case not in ("small","moon","locked","near_locked","one_precise"):
        mass=radius=0.
    sep=(3.986e14*(100+mass)*(period*86400/(2*np.pi))**2)**(1/3)/6.957e8
    phase=2*np.pi*(t-5)/period+.4
    dx=sep*np.cos(phase)
    dy=sep*np.sin(phase)*b/a
    x-=dx*mass/(100+mass)
    y-=dy*mass/(100+mass)
    loss=blocked(x,y,.07,x+dx,y+dy,radius).reshape(-1,9).mean(1)
    if case=="dilution":
        loss*=np.where(epoch%2,.6,1.)
    obs=1-loss
    if case=="spots":
        obs+=.0015*np.exp(-((time%10-5.032)/.012)**2)+.002*np.sin(time*1.1)
    err=np.full_like(time,.00045)
    if case=="one_precise":
        err[epoch!=2]*=6
    if case!="noiseless":
        obs+=rng.normal(size=len(time))*err
    if case=="red":
        from scipy.signal import lfilter
        obs+=lfilter([.00025],[1,-.9],rng.normal(size=len(time)))
    cad=np.full_like(time,cadence)
    near=np.abs(time%10-5)<.35
    g=tr.fit_global(time[near],obs[near],err[near],cad[near],5.04 if case=="wrong_clock" else 5.,
                    10.,.07,.17,(.4,.2))
    if not g or not g["success"]:
        return dict(status="geometry failed")
    p=SimpleNamespace(rs=1.,ms=1.,mp_source="catalog(NEA)",mp_me=100.)
    lcd=SimpleNamespace(time=time,flux=obs,cadence_s=cad,sector=epoch+1)
    r,rows,_,extra=search.analyse_planet(p,g,lcd,np.ones(len(time),bool),[],seed=42)
    if align:
        import pandas as pd
        from exomoons import vet
        c=dict(p=p,row=r,trans=pd.DataFrame(rows),extra=extra,g=g,lcd=lcd,keep=np.ones(len(time),bool))
        for part in ["aligned_s","aligned"]:
            r.update(vet.vet_pandora_part(case,part,c))
    return dict(r,truth_mass=mass,truth_radius=radius,truth_period=period if mass else None)


if __name__=="__main__":
    for case in cases:
        path=root/(case+".json")
        if path.exists():
            continue
        try:
            r=simulate(case)
            print(case,r.get("status"),r.get("dlnz"),r.get("det_skipped"),flush=True)
            tmp=path.with_suffix(".tmp")
            tmp.write_text(json.dumps(search._jsonable(r),default=str))
            tmp.replace(path)
        except Exception:
            traceback.print_exc()
