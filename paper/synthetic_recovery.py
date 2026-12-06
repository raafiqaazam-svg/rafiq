"""SYNTHETIC recovery test (no experimental data). kappa_L(T) is generated with AzDebye from known strengths of
U, B, PD, SF, RES and FP, 2 % Gaussian noise is added, and the data are fitted with (a) the nine-mechanism set
of Kahiu and Lee with free U, PD and B strengths and (b) the twelve-mechanism set. Model choice by AICc."""
import os,sys,math,json
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from core import *
from compare_nine_twelve import aicc,fit
import numpy as np, debye_callaway_tool as T
E=T.build_E(dict(N_atoms_cell=2.0,V_cell_A3=52.9,vL_ms=2800.0,vT_ms=1500.0,L_um=1.0,a_exp=2,b_umklapp=2,c_exp=1,NP=0.0,Um=4e-17,Gamma=0.02,kmin_model='glass'))
E.update(dict(A_SF=0.04,d_SF_nm=10.0,CR=6e9,nu0_THz=0.9,res_width=0.3,B4=2e-20))
act12=["U","B","PD","SF","RES","FP"]; act9=["U","B","PD"]
Tx=np.linspace(100,800,25); rng=np.random.default_rng(7)
k_true=T.kappa_T(E,Tx,act12,floor=False); y=k_true*(1+0.02*rng.standard_normal(len(Tx)))
print("truth: kappa(100 K)=%.2f kappa(300 K)=%.2f kappa(800 K)=%.2f"%(k_true[0],k_true[8],k_true[-1]))
# rate shares at 300 K (spectral-weighted), to confirm the three mechanisms are active in the truth
def share(Tk):
    Tc=np.array([[Tk]]); xm=E["theta"]/Tc; x=0.5*xm*(T._GLX[None,:]+1); w=0.5*xm*T._GLW[None,:]
    om=x*T.kB*Tc/T.hbar; rr=T.rates(E,om,Tc,act12); tot=sum(rr.values()); S=x**4/(4*np.sinh(x/2)**2)/tot*w
    return {m:100*float(np.sum(S*rr[m]/tot)/np.sum(S)) for m in act12}
for Tk in (150,300,600): print(Tk,"K shares %:",{m:round(v,1) for m,v in share(Tk).items()})
E0=dict(E); E0.update(Um=1e-17,Gamma=0.1,L_um=3.0,A_SF=1e-3,CR=1e8,B4=1e-20)
free9=[("Um",-22,-15),("Gamma",-4,0),("L_um",-1,3)]
E9,rss9,p9=fit(E0,Tx,y,act9,free9,starts=10); k9=T.kappa_T(E9,Tx,act9,floor=False)
r2_9=1-((y-k9)**2).sum()/((y-y.mean())**2).sum()
best=None
for nu in (0.5,0.7,0.9,1.2,1.6,2.2):
    E1=dict(E0); E1["nu0_THz"]=nu
    E12,rss12,p12=fit(E1,Tx,y,act12,free9+[("A_SF",-5,0),("CR",5,12),("B4",-24,-17)],starts=10)
    if best is None or rss12<best[1]: best=(E12,rss12,p12,nu)
E12,rss12,p12,nu=best; k12=T.kappa_T(E12,Tx,act12,floor=False)
r2_12=1-((y-k12)**2).sum()/((y-y.mean())**2).sum()
n=len(y); res=dict(
 nine=dict(k=3,R2=r2_9,AICc=aicc(rss9,n,3),rmse_rel_pct=100*math.sqrt(rss9/n),params=p9),
 twelve=dict(k=7,R2=r2_12,AICc=aicc(rss12,n,7),rmse_rel_pct=100*math.sqrt(rss12/n),params=dict(p12,nu0_THz=nu)),
 truth=dict(Um=4e-17,Gamma=0.02,L_um=1.0,A_SF=0.04,CR=6e9,nu0_THz=0.9,B4=2e-20))
print(json.dumps(res,indent=1,default=float))
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)),"synthetic_recovery.npz"),T=Tx,y=y,true=k_true,k9=k9,k12=k12)
json.dump(res,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"synthetic_recovery.json"),"w"),indent=1,default=float)
