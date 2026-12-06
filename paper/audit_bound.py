"""Independent re-check of the bound-on / bound-off fits (Ag2Se samples 1-5, SnSe, BTS).
R2 and RMSE are recomputed here from the raw readings and the model curve, not taken from the engine."""
import os,sys,tempfile,math,json
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from core import *
import numpy as np, debye_callaway_tool as T
def indep(R, floor):
    Tx=np.array(R['Texp'],float); y=np.array(R['kexp'],float)
    km=T.kappa_T(R['E'],Tx,R['active'],floor=floor)
    ss=((y-km)**2).sum(); r2=1-ss/((y-y.mean())**2).sum()
    return r2,math.sqrt(ss/len(y)),km,y
out={}
for tag,po in (("bound_on",{}),("bound_off",{'kmin_floor':0})):
    res=T.run_pipeline(EX+"Ag2Se_real_data_Jiang2026_transcribed.xlsx",tempfile.mkdtemp()+"/o.xlsx",{},{},lambda *a:None,po,None)['results']
    for i,R in enumerate(res):
        fl = (tag=="bound_on")
        r2,rm,km,y=indep(R,fl)
        out[f"Ag2Se_{i+1}_{tag}"]=dict(r2_engine=float(R['stats']['r2']),r2_indep=float(r2),rmse=rm,Um=float(R['E']['Um']),kmin=float(R['E']['kmin']),npts=len(y),n_at_kmin=int(np.sum(km<=R['E']['kmin']*1.0001)))
for k,v in out.items(): print(k,{a:(round(b,4) if isinstance(b,float) else b) for a,b in v.items()})
json.dump(out,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"audit_bound.json"),"w"),indent=1)

# ---- BTS 0.2 % Cu (Chen et al.), three active mechanisms, two fitted strengths, floor off
from fig_combined_helpers import run_bts
R=run_bts(); Tx=np.array(R['Texp']); y=np.array(R['kexp'])
km=T.kappa_T(R['E'],Tx,R['active'],floor=False); ss=((y-km)**2).sum()
r2=1-ss/((y-y.mean())**2).sum()
print("BTS 0.2 pct Cu: n=%d  R2 engine %.4f  independent %.4f  RMSE %.4f  BU=%.3e BI=%.3e  kmin=%.3f  min(model)=%.3f"%(len(y),R['stats']['r2'],r2,math.sqrt(ss/len(y)),R['E']['Um'],R['E']['Ceph'],R['E']['kmin'],km.min()))
print("BTS data T:",Tx.tolist(),"\n    k:",[round(v,3) for v in y])
# leave-one-out for BTS
from scipy.optimize import least_squares
E0=R['E']
def mk(BU,BI):
    E=dict(E0); E['Um']=BU; E['Ceph']=BI; return E
pred=[]
for j in range(len(y)):
    m=np.arange(len(y))!=j
    f=least_squares(lambda q:(T.kappa_T(mk(*np.exp(q)),Tx[m],R['active'],floor=False)-y[m])/y[m],np.log([E0['Um'],E0['Ceph']]))
    pred.append(float(T.kappa_T(mk(*np.exp(f.x)),Tx[j:j+1],R['active'],floor=False)[0]))
pred=np.array(pred); print("BTS leave-one-out R2 %.4f"%(1-((y-pred)**2).sum()/((y-y.mean())**2).sum()))
