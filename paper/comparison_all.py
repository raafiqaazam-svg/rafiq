"""One protocol for every real dataset: the nine-mechanism set of Kahiu and Lee against the same set plus each added mechanism
(FP, SF, RES) in turn, each with its own free strength. Relative-residual least squares, floor off, AICc for model choice.
Writes comparison_all.json (data, fitted curves, shares of the scattering rate, statistics)."""
import os,sys,json,math,tempfile,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE)
sys.path.insert(0,ROOT); sys.path.insert(0,HERE)
import debye_callaway_tool as T
from scipy.optimize import least_squares
from core import snse_data,snse_E,EX
from fig_combined_helpers import run_bts
kB=1.380649e-23; h=6.62607015e-34
def aicc(rss,n,k):
    a=n*math.log(max(rss,1e-300)/n)+2*k
    return a+(2*k*(k+1)/(n-k-1) if n-k-1>0 else float('inf'))
DEF=dict(A_SF=1e-3,CR=1e8,B4=1e-20,d_SF_nm=5.0,nu0_THz=1.5,res_width=0.3,Ceph=1e-30,Um=1e-17)
def fit(E0,Tx,y,act,free,fixed=None,starts=30,seed=1):
    rng=np.random.default_rng(seed); best=None
    def build(q):
        E=dict(E0); E.update(fixed or {})
        for (k,lo,hi),v in zip(free,q): E[k]=10**v
        return E
    res=lambda q:(T.kappa_T(build(q),Tx,act,floor=False)-y)/y
    for s in range(starts):
        q0=np.array([rng.uniform(lo,hi) for _,lo,hi in free])
        try: r=least_squares(res,q0,bounds=([lo for _,lo,_ in free],[hi for *_,hi in free]))
        except Exception: continue
        if best is None or r.cost<best.cost: best=r
    return build(best.x),2*best.cost,{k:float(10**v) for (k,_,_),v in zip(free,best.x)}
def stat(E,Tx,y,act):
    km=T.kappa_T(E,Tx,act,floor=False); return float(1-((y-km)**2).sum()/((y-y.mean())**2).sum()), float(math.sqrt(np.mean(((y-km)/y)**2))*100)
def shares(E,Tg,act):
    out={m:[] for m in act}
    for Tk in Tg:
        Tc=np.array([[Tk]]); xmax=E["theta"]/Tc; x=0.5*xmax*(T._GLX[None,:]+1); w=0.5*xmax*T._GLW[None,:]
        om=x*kB*Tc/T.hbar; rr=T.rates(E,om,Tc,act,n_eff=(T.n_at(E,Tc) if "EP" in act else None))
        tot=np.maximum(sum(rr.values()),1e-30); S=x**4/(4*np.sinh(x/2)**2)/tot*w
        for m in act: out[m].append(float(np.sum(S*rr[m]/tot)/np.sum(S))*100)
    return out
ADD={"FP":[("B4",-26,-17)],"SF":[("A_SF",-6,0)],"RES":[("CR",4,14)]}
def run_dataset(name,E0,Tx,y,base,bfree,adds=("FP","SF","RES"),einstein=None,tgrid=None,resgrid=(0.5,0.8,1.2,1.8,2.5,3.5)):
    E0=dict(E0)
    for k,v in DEF.items():
        if E0.get(k) in (None,0): E0[k]=v
    Tx=np.asarray(Tx,float); y=np.asarray(y,float); n=len(y)
    Tg=tgrid if tgrid is not None else np.linspace(Tx.min(),Tx.max(),60)
    E,rss,p=fit(E0,Tx,y,base,bfree); k=len(bfree); r2,rm=stat(E,Tx,y,base)
    out=dict(name=name,n=n,T=Tx.tolist(),kappa=y.tolist(),Tg=Tg.tolist(),base=base,
             nine=dict(k=k,aicc=aicc(rss,n,k),r2=r2,rmse_rel=rm,params=p,curve=T.kappa_T(E,Tg,base,floor=False).tolist(),
                       shares=shares(E,Tg,base),kmin=float(E['kmin'])),added={})
    for m in adds:
        fr=ADD[m]; best=None
        if m=="RES":
            cands=[("free",None)]+([(f"Einstein {th} K",kB*th/h/1e12) for th in einstein] if einstein else [])
            for lab,nu in cands:
                if nu is None:
                    for g in resgrid:
                        E1=dict(E0); E1["nu0_THz"]=g
                        Ei,rs,pp=fit(E1,Tx,y,base+[m],bfree+fr+[("nu0_THz",-0.6,0.7)],starts=20)
                        if best is None or rs<best[1]: best=(Ei,rs,pp,len(bfree)+len(fr)+1,lab)
                else:
                    Ei,rs,pp=fit(E0,Tx,y,base+[m],bfree+fr,fixed=dict(nu0_THz=nu)); pp['nu0_THz']=nu
                    if best is None or rs<best[1]-1e-12 or (lab!="free" and best[4]=="free" and aicc(rs,n,len(bfree)+len(fr))<aicc(best[1],n,best[3])):
                        best=(Ei,rs,pp,len(bfree)+len(fr),lab)
        else:
            Ei,rs,pp=fit(E0,Tx,y,base+[m],bfree+fr); best=(Ei,rs,pp,len(bfree)+len(fr),"")
        Ei,rs,pp,kk,lab=best; r2m,rmm=stat(Ei,Tx,y,base+[m]); a=aicc(rs,n,kk)
        out["added"][m]=dict(k=kk,aicc=a,daicc=a-out["nine"]["aicc"],r2=r2m,rmse_rel=rmm,params=pp,label=lab,
                             curve=T.kappa_T(Ei,Tg,base+[m],floor=False).tolist(),shares=shares(Ei,Tg,base+[m]))
    print(name,"nine R2 %.3f"%r2,{m:(round(v['r2'],3),round(v['daicc'],1)) for m,v in out['added'].items()},flush=True)
    return out
if __name__=="__main__":
    res=[]
    # Ag2Se (bound off)
    R=T.run_pipeline(EX+"Ag2Se_real_data_Jiang2026_transcribed.xlsx",tempfile.mkdtemp()+"/o.xlsx",{},{},lambda *a:None,{'kmin_floor':0},None)['results']
    for i,Rr in enumerate(R):
        res.append(run_dataset(f"Ag2Se sample {i+1}",Rr['E'],Rr['Texp'],Rr['kexp'],list(Rr['active']),[("Um",-24,-15)],adds=("FP",)))
    Tx,ky=snse_data(); res.append(run_dataset("SnSe",snse_E(Gamma=0.0),Tx,ky,["U","B"],[("Um",-24,-15)]))
    B=run_bts(); res.append(run_dataset("Bi2Te2.7Se0.3 + 0.2 % Cu",B['E'],B['Texp'],B['kexp'],["U","PD","EP"],[("Um",-24,-15),("Ceph",-46,-12)]))
    # clathrates
    raw=json.load(open('/home/claude/avila/raw.json'))
    names={"(0.0, 0.0, 0.6269530057907104)":"n-Ba8Ga16Ge30","(0.0, 0.0, 1.0)":"p-Ba8Ga16Ge30","(0.5019530057907104, 0.0, 0.0)":"n-Ba8Ga16Sn30","(1.0, 0.0, 0.0)":"p-Ba8Ga16Sn30"}
    THE={"n-Ba8Ga16Ge30":(87,49),"p-Ba8Ga16Ge30":(87,49),"n-Ba8Ga16Sn30":(50,),"p-Ba8Ga16Sn30":(50,)}
    STRUCT={"Ge":dict(N=54,V=1252.7,vs=2898.0),"Sn":dict(N=54,V=1555.2,vs=2250.0)}
    def sub(v,n=30,Tmax=100):
        v=sorted(v); Ts=np.array([a[0] for a in v]); ks=np.array([a[1] for a in v])
        tg=np.geomspace(Ts.min(),Tmax,n); idx=sorted(set(int(np.argmin(abs(np.log(Ts)-np.log(t)))) for t in tg)); return Ts[idx],ks[idx]
    for key,v in raw.items():
        nm=names[key]; s=STRUCT["Ge" if "Ge30" in nm else "Sn"]
        Tx,y=sub(v); E0=T.build_E(dict(N_atoms_cell=s['N'],V_cell_A3=s['V'],vs_ms=s['vs'],L_um=1000.0,a_exp=2,b_umklapp=2,c_exp=1,NP=0.0,Um=1e-19,Gamma=0.05,kmin_model='glass',kmin_floor=0,eps=1))
        res.append(run_dataset(nm,E0,Tx,y,["U","B","PD"],[("Um",-24,-15),("Gamma",-4,1),("L_um",0,3.5)],einstein=THE[nm],tgrid=np.geomspace(Tx.min(),Tx.max(),120)))
    json.dump(res,open(os.path.join(HERE,"comparison_all.json"),"w"),default=float)
