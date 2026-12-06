# NOTE: the SF part of this script uses A_SF > 1, which is not physical (the fit bound is 1). Use synthetic_threshold_SF.py for SF. The RES part is valid.
"""SYNTHETIC: how strong must stacking-fault or resonant scattering be before kappa_L(T) alone reveals it?
Strength is scaled up; at each level the nine-set (free U, PD, B) is compared with nine + the true mechanism."""
import os,sys,math,json
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from core import *
from compare_nine_twelve import aicc,fit
import numpy as np, debye_callaway_tool as T
base=dict(N_atoms_cell=2.0,V_cell_A3=52.9,vL_ms=2800.0,vT_ms=1500.0,L_um=1.0,a_exp=2,b_umklapp=2,c_exp=1,NP=0.0,Um=4e-17,Gamma=0.02,kmin_model='glass')
Tx=np.linspace(100,800,25); out={}
def maxshare(E,act,m):
    best=0
    for Tk in (100,150,200,300,450,600,800):
        Tc=np.array([[Tk]]); xm=E["theta"]/Tc; x=0.5*xm*(T._GLX[None,:]+1); w=0.5*xm*T._GLW[None,:]
        om=x*T.kB*Tc/T.hbar; rr=T.rates(E,om,Tc,act); tot=sum(rr.values()); S=x**4/(4*np.sinh(x/2)**2)/tot*w
        best=max(best,100*float(np.sum(S*rr[m]/tot)/np.sum(S)))
    return best
f9=[("Um",-22,-15),("Gamma",-4,0),("L_um",-1,3)]
for mech,key,vals in (("SF","A_SF",[0.5,2,8,30]),("RES","CR",[4e10,2e11,1e12,5e12])):
    out[mech]=[]
    for v in vals:
        E=T.build_E(base); E.update(dict(A_SF=0.5,d_SF_nm=5.0,CR=4e10,nu0_THz=1.0,res_width=0.3)); E[key]=v
        if mech=="SF": E["A_SF"]=v
        act=["U","B","PD",mech]; rng=np.random.default_rng(11); kt=T.kappa_T(E,Tx,act,floor=False); y=kt*(1+0.02*rng.standard_normal(len(Tx)))
        E0=dict(E); E0.update(Um=1e-17,Gamma=0.1,L_um=3.0,A_SF=1e-3,CR=1e8,nu0_THz=1.5)
        E9,r9,_=fit(E0,Tx,y,["U","B","PD"],f9,starts=8)
        best=None
        for nu in ((0.6,0.8,1.0,1.3,1.8,2.5) if mech=="RES" else (None,)):
            E1=dict(E0)
            if nu: E1["nu0_THz"]=nu
            E12,r12,p12=fit(E1,Tx,y,act,f9+[(key,-5,0) if mech=="SF" else (key,5,14)],starts=8)
            if best is None or r12<best[0]: best=(r12,p12,nu)
        r12,p12,nu=best; n=len(y); k2=4+(1 if mech=="RES" else 0)
        row=dict(strength=v,max_share_pct=maxshare(E,act,mech),nine_rel_rmse=100*math.sqrt(r9/n),plus_rel_rmse=100*math.sqrt(r12/n),dAICc=aicc(r12,n,k2)-aicc(r9,n,3),recovered=p12[key],nu0=nu)
        out[mech].append(row); print(mech,{a:(round(b,4) if isinstance(b,float) else b) for a,b in row.items()},flush=True)
json.dump(out,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"synthetic_threshold.json"),"w"),indent=1,default=float)
