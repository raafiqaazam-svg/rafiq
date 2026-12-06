"""Nine mechanisms (Kahiu and Lee: N, U, B, PD, EP, NI, VAC, DC, DS) versus twelve (adds SF, RES, FP) on every dataset.
Each added mechanism gets its own free strength. Fits use relative residuals (as the program does), floor off.
Model choice by AICc, which charges for the extra parameters."""
import os,sys,tempfile,math,json
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from core import *
from fig_combined_helpers import run_bts
import numpy as np, debye_callaway_tool as T
from scipy.optimize import least_squares
def aicc(rss_rel,n,k):
    a=n*math.log(max(rss_rel,1e-300)/n)+2*k
    return a+(2*k*(k+1)/(n-k-1) if n-k-1>0 else float('inf'))
def fit(E0,Tx,y,act,free,extra=None,starts=6,seed=1):
    """free: list of (key, lo, hi) fitted in log10. Returns E, rel-RSS, params"""
    rng=np.random.default_rng(seed); best=None
    def build(q):
        E=dict(E0)
        for (k,lo,hi),v in zip(free,q): E[k]=10**v
        return E
    def res(q): return (T.kappa_T(build(q),Tx,act,floor=False)-y)/y
    for s in range(starts):
        q0=np.array([rng.uniform(lo,hi) for _,lo,hi in free]) if s else np.array([np.log10(max(E0[k],1e-300)) if lo<np.log10(max(E0[k],1e-300))<hi else (lo+hi)/2 for k,lo,hi in free])
        try: r=least_squares(res,q0,bounds=([lo for _,lo,_ in free],[hi for *_,hi in free]))
        except Exception: continue
        if best is None or r.cost<best.cost: best=r
    E=build(best.x); return E,2*best.cost,{k:10**v for (k,_,_),v in zip(free,best.x)}
def compare(name,E0,Tx,y,base_act,base_free,adds):
    E0=dict(E0)
    for k_,v_ in dict(A_SF=1e-3,CR=1e8,B4=1e-20,d_SF_nm=5.0,nu0_THz=1.5,res_width=0.3,Ceph=1e-30,Um=1e-17).items():
        if E0.get(k_) is None or E0.get(k_)==0: E0[k_]=v_
    Tx=np.asarray(Tx,float); y=np.asarray(y,float); n=len(y); rows=[]
    E,rss,p=fit(E0,Tx,y,base_act,base_free); k=len(base_free)
    km=T.kappa_T(E,Tx,base_act,floor=False); r2=1-((y-km)**2).sum()/((y-y.mean())**2).sum()
    rows.append(dict(model="nine-mechanism set ("+"+".join(base_act)+")",k=k,rss=rss,aicc=aicc(rss,n,k),r2=r2,params=p))
    for label,mech,free in adds:
        best=None
        grid=[None]
        if mech=="RES": grid=[0.5,0.8,1.2,1.8,2.5,3.5]
        for g in grid:
            E1=dict(E0)
            if g is not None: E1["nu0_THz"]=g
            E,rss2,p2=fit(E1,Tx,y,base_act+[mech],base_free+free)
            if best is None or rss2<best[1]: best=(E,rss2,p2,g)
        E,rss2,p2,g=best; k2=len(base_free)+len(free)+(1 if g is not None else 0)
        km=T.kappa_T(E,Tx,base_act+[mech],floor=False); r2=1-((y-km)**2).sum()/((y-y.mean())**2).sum()
        if g is not None: p2["nu0_THz"]=g
        rows.append(dict(model="+ "+label,k=k2,rss=rss2,aicc=aicc(rss2,n,k2),r2=r2,params=p2))
    print("\n==",name,"n =",n)
    for r in rows: print("  %-46s k=%d  R2=%.4f  AICc=%8.2f  %s"%(r['model'],r['k'],r['r2'],r['aicc'],{a:float('%.3g'%b) for a,b in r['params'].items()}))
    return rows
if __name__=="__main__":
    out={}
    # SnSe
    Tx,ky=snse_data(); E0=snse_E(Gamma=0.0)
    out["SnSe (Su et al.)"]=compare("SnSe",E0,Tx,ky,["U","B"],[("Um",-24,-15)],[("four-phonon (FP)","FP",[("B4",-26,-17)]),("stacking faults (SF)","SF",[("A_SF",-6,0)]),("resonant (RES)","RES",[("CR",5,13)])])
    # BTS
    R=run_bts(); E0=R['E']
    out["Bi2Te2.7Se0.3 0.2% Cu (Chen et al.)"]=compare("BTS 0.2 % Cu",E0,R['Texp'],R['kexp'],["U","PD","EP"],[("Um",-24,-15),("Ceph",-46,-12)],[("four-phonon (FP)","FP",[("B4",-26,-17)]),("stacking faults (SF)","SF",[("A_SF",-6,0)]),("resonant (RES)","RES",[("CR",5,13)])])
    # Ag2Se, sample by sample (bound off, one fitted strength)
    res=T.run_pipeline(EX+"Ag2Se_real_data_Jiang2026_transcribed.xlsx",tempfile.mkdtemp()+"/o.xlsx",{},{},lambda *a:None,{'kmin_floor':0},None)['results']
    for i,Rr in enumerate(res):
        out[f"Ag2Se sample {i+1} (Jiang et al.)"]=compare(f"Ag2Se sample {i+1}",Rr['E'],Rr['Texp'],Rr['kexp'],list(Rr['active']),[("Um",-24,-15)],[("four-phonon (FP)","FP",[("B4",-26,-17)])])
    json.dump(out,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"compare_nine_twelve.json"),"w"),indent=1,default=float)
