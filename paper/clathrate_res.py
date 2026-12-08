"""RES test on real data: Ba8Ga16Ge30 / Ba8Ga16Sn30 clathrates (Avila et al., Phys. Rev. B 74, 125109 (2006), Fig. 3).
Points are the vector marker positions of Fig. 3 in the arXiv version (cond-mat/0606539), converted with the axis calibration.
Nine-mechanism base set (U, B, PD, free strengths Um, Gamma, L) versus + RES (free strength CR; frequency either free or fixed at the
independent Einstein temperature from the heat capacity of the same paper). Model choice by AICc."""
import json,math,os,sys,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import debye_callaway_tool as T
from scipy.optimize import least_squares
from compare_nine_twelve import aicc
kB=1.380649e-23; h=6.62607015e-34
raw=json.load(open('/home/claude/avila/raw.json'))
names={"(0.0, 0.0, 0.6269530057907104)":"n-Ba8Ga16Ge30","(0.0, 0.0, 1.0)":"p-Ba8Ga16Ge30","(0.5019530057907104, 0.0, 0.0)":"n-Ba8Ga16Sn30","(1.0, 0.0, 0.0)":"p-Ba8Ga16Sn30"}
# Einstein temperatures (K) from the heat capacity in the same paper, Table IV: first, second oscillator
THE={"n-Ba8Ga16Ge30":(87,49),"p-Ba8Ga16Ge30":(87,49),"n-Ba8Ga16Sn30":(50,),"p-Ba8Ga16Sn30":(50,)}
STRUCT={"Ge":dict(N=54,V=1252.7,vs=2898.0),"Sn":dict(N=54,V=1555.2,vs=2250.0)}  # a=10.78 A (BGG) / 11.586 A (BGS, Table II)
def sub(v,n=30,Tmax=100):
    v=sorted(v); Ts=np.array([a[0] for a in v]); ks=np.array([a[1] for a in v])
    tg=np.geomspace(Ts.min(),Tmax,n); idx=sorted(set(int(np.argmin(abs(np.log(Ts)-np.log(t)))) for t in tg))
    return Ts[idx],ks[idx]
def mkE(sn):
    s=STRUCT[sn]
    p=dict(N_atoms_cell=s['N'],V_cell_A3=s['V'],vs_ms=s['vs'],L_um=1000.0,a_exp=2,b_umklapp=2,c_exp=1,NP=0.0,Um=1e-19,Gamma=0.05,kmin_model='glass',kmin_floor=0,eps=1)
    E=T.build_E(p); E.update(A_SF=1e-3,CR=1e8,B4=1e-20,d_SF_nm=5.0,nu0_THz=1.0,res_width=0.3,Ceph=1e-30); return E
def fit(E0,Tx,y,act,free,fixed=None,starts=40,seed=3):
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
    E=build(best.x); return E,2*best.cost,{k:10**v for (k,_,_),v in zip(free,best.x)}
def r2(E,Tx,y,act): km=T.kappa_T(E,Tx,act,floor=False); return 1-((y-km)**2).sum()/((y-y.mean())**2).sum(), math.sqrt(np.mean(((y-km)/y)**2))*100
out={}
base=["U","B","PD"]; bfree=[("Um",-24,-15),("Gamma",-4,1),("L_um",0,3.5)]
for key,v in raw.items():
    nm=names[key]; sn="Ge" if "Ge30" in nm else "Sn"
    Tx,y=sub(v); n=len(y); E0=mkE(sn)
    rows=[]
    E,rss,p=fit(E0,Tx,y,base,bfree); k=3; rr,rm=r2(E,Tx,y,base)
    rows.append(dict(model="nine-mechanism set (U+B+PD)",k=k,aicc=aicc(rss,n,k),r2=rr,rmse=rm,params=p))
    E,rss,p=fit(E0,Tx,y,base+["RES"],bfree+[("CR",4,14),("nu0_THz",-0.6,0.7)]); k=5; rr,rm=r2(E,Tx,y,base+["RES"])
    rows.append(dict(model="+ RES, frequency free",k=k,aicc=aicc(rss,n,k),r2=rr,rmse=rm,params=p))
    best=None
    for th in THE[nm]:
        nu=kB*th/h/1e12
        E,rss,p=fit(E0,Tx,y,base+["RES"],bfree+[("CR",4,14)],fixed=dict(nu0_THz=nu))
        if best is None or rss<best[1]: best=(E,rss,p,nu,th)
    E,rss,p,nu,th=best; k=4; rr,rm=r2(E,Tx,y,base+["RES"]); p['nu0_THz']=nu
    rows.append(dict(model=f"+ RES, frequency fixed at Einstein temperature {th} K (heat capacity)",k=k,aicc=aicc(rss,n,k),r2=rr,rmse=rm,params=p))
    print("\n==",nm,"n =",n,"T %.2f-%.1f K"%(Tx.min(),Tx.max()))
    for r in rows: print("  %-62s k=%d R2=%.4f rmse=%.1f%% AICc=%8.2f %s"%(r['model'],r['k'],r['r2'],r['rmse'],r['aicc'],{a:float('%.3g'%b) for a,b in r['params'].items()}))
    out[nm]=dict(T=Tx.tolist(),k=y.tolist(),rows=rows)
json.dump(out,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"clathrate_res.json"),"w"),indent=1,default=float)
