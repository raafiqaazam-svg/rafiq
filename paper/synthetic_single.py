"""SYNTHETIC test, one new mechanism at a time. Truth = U + B + PD + one of FP, SF, RES (strength chosen so that it carries
roughly 15-25 % of the rate in part of the range); 2 % noise; fit with the nine-mechanism set (free U, PD, B strengths)
and with that set plus the one true mechanism. AICc and recovered strength."""
import os,sys,math,json
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from core import *
from compare_nine_twelve import aicc,fit
import numpy as np, debye_callaway_tool as T
base=dict(N_atoms_cell=2.0,V_cell_A3=52.9,vL_ms=2800.0,vT_ms=1500.0,L_um=1.0,a_exp=2,b_umklapp=2,c_exp=1,NP=0.0,Um=4e-17,Gamma=0.02,kmin_model='glass')
cases={"FP":dict(B4=4e-20),"SF":dict(A_SF=0.5,d_SF_nm=5.0),"RES":dict(CR=4e10,nu0_THz=1.0,res_width=0.3)}
Tx=np.linspace(100,800,25); out={}
def shares(E,act,Tk):
    Tc=np.array([[Tk]]); xm=E["theta"]/Tc; x=0.5*xm*(T._GLX[None,:]+1); w=0.5*xm*T._GLW[None,:]
    om=x*T.kB*Tc/T.hbar; rr=T.rates(E,om,Tc,act); tot=sum(rr.values()); S=x**4/(4*np.sinh(x/2)**2)/tot*w
    return {m:100*float(np.sum(S*rr[m]/tot)/np.sum(S)) for m in act}
for mech,extra in cases.items():
    E=T.build_E(base); E.update(extra); act=["U","B","PD",mech]
    rng=np.random.default_rng(11); kt=T.kappa_T(E,Tx,act,floor=False); y=kt*(1+0.02*rng.standard_normal(len(Tx)))
    sh={Tk:round(shares(E,act,Tk)[mech],1) for Tk in (150,300,600)}
    E0=dict(E); E0.update(Um=1e-17,Gamma=0.1,L_um=3.0,B4=1e-20,A_SF=1e-3,CR=1e8,nu0_THz=1.5)
    f9=[("Um",-22,-15),("Gamma",-4,0),("L_um",-1,3)]
    E9,r9,p9=fit(E0,Tx,y,["U","B","PD"],f9,starts=10); k9=T.kappa_T(E9,Tx,["U","B","PD"],floor=False)
    key={"FP":("B4",-24,-17),"SF":("A_SF",-5,0),"RES":("CR",5,13)}[mech]
    best=None
    for nu in ((0.5,0.7,1.0,1.4,2.0,3.0) if mech=="RES" else (None,)):
        E1=dict(E0)
        if nu: E1["nu0_THz"]=nu
        E12,r12,p12=fit(E1,Tx,y,act,f9+[key],starts=10)
        if best is None or r12<best[1]: best=(E12,r12,p12,nu)
    E12,r12,p12,nu=best; k12=T.kappa_T(E12,Tx,act,floor=False); n=len(y)
    k2=4+(1 if mech=="RES" else 0)
    R2=lambda km:1-((y-km)**2).sum()/((y-y.mean())**2).sum()
    out[mech]=dict(share_pct=sh,nine=dict(R2=R2(k9),AICc=aicc(r9,n,3),rel_rmse_pct=100*math.sqrt(r9/n)),
                   plus_one=dict(R2=R2(k12),AICc=aicc(r12,n,k2),rel_rmse_pct=100*math.sqrt(r12/n),recovered={a:p12[a] for a in p12 if a==key[0]},nu0=nu),
                   truth={a:extra[a] for a in extra if a==key[0]})
    print(mech,json.dumps(out[mech],default=float))
json.dump(out,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"synthetic_single.json"),"w"),indent=1,default=float)
