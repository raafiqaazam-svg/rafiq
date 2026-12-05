import os,sys
ROOT=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),".."))
OUT=os.path.join(ROOT,"paper","figures")+os.sep
EX=os.path.join(ROOT,"examples")+os.sep
SNSE=EX+"SnSe_Research2025_digitized_FigS18A.xlsx"
BTS=EX+"BTS_Chen2022_Adv_Sci_published_readings.xlsx"
sys.path.insert(0,ROOT); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import sys,math,numpy as np,tempfile,json

import debye_callaway_tool as T
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"Liberation Sans","font.size":7,"axes.linewidth":0.6,"legend.frameon":False,"legend.fontsize":6,"mathtext.default":"regular"})
import openpyxl, math
from scipy.optimize import least_squares
def run_bts():
    wb=openpyxl.load_workbook(BTS,data_only=True); d={}
    for r in wb["Transport"].iter_rows(min_row=2,values_only=True):
        if r[0] is None or r[7] is None: continue
        d.setdefault(r[0],[]).append((r[1],r[7]))
    a=np.array(d[0.2]); Tx,y=a[:,0],a[:,1]
    E0=T.build_E(dict(N_atoms_cell=15,V_cell_A3=506.7,vs_ms=1786.0)); A=7.4e-41
    def mk(BU,BI):
        E=dict(E0); E.update(dict(b_umklapp=3.0,Um=BU,L_um=1e9,Gamma=A*4*math.pi*E0["vs"]**3/E0["Vatom"],Ceph=BI,n_cm3=1.0,NP=0,kmin_floor=0)); return E
    r=least_squares(lambda q:(T.kappa_T(mk(*np.exp(q)),Tx,["U","PD","EP"],floor=False)-y)/y,np.log([1.2e-17,6e-15])); BU,BI=np.exp(r.x)
    E=mk(BU,BI); Tg=np.linspace(300,475,60); km=T.kappa_T(E,Tg,["U","PD","EP"],floor=False)
    ss=((y-T.kappa_T(E,Tx,["U","PD","EP"],floor=False))**2).sum(); r2=1-ss/((y-y.mean())**2).sum()
    return dict(E=E,active=["U","PD","EP"],Tg=Tg,kfull=km,Texp=Tx,kexp=y,stats={'r2':r2})
def run(f,idx,po):
    if f is None: return run_bts()
    r=T.run_pipeline(EX+f,tempfile.mkdtemp()+"/o.xlsx",{},{},lambda *a:None,po,None); return r['results'][idx]
def shares(E,Tg,act):
    out={m:[] for m in act}
    for Tk in Tg:
        Tc=np.array([[Tk]]); xmax=E["theta"]/Tc; x=0.5*xmax*(T._GLX[None,:]+1); w=0.5*xmax*T._GLW[None,:]
        om=x*T.kB*Tc/T.hbar; rr=T.rates(E,om,Tc,act,n_eff=(T.n_at(E,Tc) if "EP" in act else None))
        tot=np.maximum(sum(rr.values()),1e-30); S=x**4/(4*np.sinh(x/2)**2)/tot*w
        for m in act: out[m].append(float(np.sum(S*rr[m]/tot)/np.sum(S))*100)
    return {m:np.array(v) for m,v in out.items()}
cases=[("Ag$_2$Se (sample 1)","Ag2Se_real_data_Jiang2026_transcribed.xlsx",0,{'kmin_floor':0}),
       ("SnSe (Pb, Cl, 2% Sn)","SnSe_Research2025_digitized_FigS18A.xlsx",0,{'kmin_floor':0}),
       ("Bi$_2$Te$_{2.7}$Se$_{0.3}$ (0.2 % Cu, Chen et al.)",None,0,None)]
col={"N":"#56B4E9","U":"#D55E00","B":"#009E73","PD":"#E69F00","EP":"#CC79A7","NI":"#0072B2","VAC":"#999999","DC":"#8c564b","DS":"#7f7f7f"}
fig,ax=plt.subplots(1,3,figsize=(7.4,2.7)); dump={}
for a,(t,f,i,po) in zip(ax,cases):
    R=run(f,i,po); E=R['E']; act=R['active']; Tg=np.array(R['Tg']); sh=shares(E,Tg,act)
    ar=a.twinx(); bot=np.zeros_like(Tg)
    for m in act:
        ar.fill_between(Tg,bot,bot+sh[m],color=col.get(m,"#aaa"),alpha=0.35,lw=0,label=m); bot=bot+sh[m]
    ar.set_ylim(0,100); ar.set_ylabel("Share of scattering rate (%)",fontsize=7); ar.spines['top'].set_visible(False)
    a.set_zorder(ar.get_zorder()+1); a.patch.set_visible(False)
    a.plot(R['Texp'],R['kexp'],"o",ms=3.2,mfc="none",mew=0.8,color="k",label="Measured"); a.plot(Tg,R['kfull'],"-",color="k",lw=1.4,label="Model")
    a.axhline(E['kmin'],ls=":",color="0.4",lw=0.7); a.set_xlabel("Temperature (K)"); a.set_ylabel(r"$\kappa_{\rm L}$ (W m$^{-1}$ K$^{-1}$)"); a.set_title(t,fontsize=7,pad=3)
    a.text(0.03,0.10,f"$R^2$ = {R["stats"]["r2"]:.3f}",transform=a.transAxes,ha="left",va="bottom",fontsize=6.5)
    if a is ax[0]: hh=a.get_legend_handles_labels()
    dump[t]={"T":Tg.tolist(),"kappa":list(map(float,R['kfull'])),**{f"share_{m}":sh[m].tolist() for m in act},"r2":float(R['stats']['r2']),"Um":float(E['Um'])}
import matplotlib.patches as mp
h=[plt.Line2D([],[],marker="o",mfc="none",color="k",ls="",ms=3.5),plt.Line2D([],[],color="k",lw=1.4),plt.Line2D([],[],color="0.4",ls=":")]+[mp.Patch(color=col[m],alpha=.45) for m in ("U","B","PD","EP","N")]
fig.legend(h,["Measured $\\kappa_L$","Model $\\kappa_L$","$\\kappa_{min}$","Umklapp (U)","Grain boundary (B)","Point defect (PD)","Electron-phonon (EP)","Normal (N)"],loc="lower center",ncol=8,fontsize=6,handlelength=1.3,columnspacing=1.0)
for a,l in zip(ax,"abc"): a.text(-0.2,1.06,l,transform=a.transAxes,fontweight="bold",fontsize=9)
fig.tight_layout(w_pad=1.0,rect=(0,0.07,1,1))
for ext in ("png","pdf","svg"): fig.savefig(f"{OUT}Fig6_kappa_and_shares.{ext}",dpi=400)
json.dump(dump,open(OUT+"fig6_data.json","w"))
for k,v in dump.items(): print(k,{m[6:]:round(float(np.mean(v[m])),1) for m in v if m.startswith("share_")},'R2',round(v['r2'],3))
