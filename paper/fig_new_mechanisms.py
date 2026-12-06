import os,sys,json,math
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from core import *
from compare_nine_twelve import fit,aicc
import numpy as np, debye_callaway_tool as T
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"Liberation Sans","font.size":7,"axes.linewidth":0.6,"legend.frameon":False,"legend.fontsize":6,"mathtext.default":"regular"})
HERE=os.path.dirname(os.path.abspath(__file__))
C9,C12,CT="#4C78A8","#D55E00","#444444"
fig,ax=plt.subplots(1,3,figsize=(7.4,2.6))
# a: SnSe, nine set vs + FP
Tx,ky=snse_data(); E0=snse_E(Gamma=0.0); E0.update(A_SF=1e-3,CR=1e8,B4=1e-20)
E9,_,_=fit(E0,Tx,ky,["U","B"],[("Um",-24,-15)]); E12,_,p=fit(E0,Tx,ky,["U","B","FP"],[("Um",-24,-15),("B4",-26,-17)],starts=8)
Tg=np.linspace(300,880,120)
a=ax[0]; a.plot(Tx,ky,"o",ms=3.2,mfc="none",mew=0.8,color=CT,label="Digitized data")
a.plot(Tg,T.kappa_T(E9,Tg,["U","B"],floor=False),"--",color=C9,lw=1.3,label="Nine-mechanism set (U, B)")
a.plot(Tg,T.kappa_T(E12,Tg,["U","B","FP"],floor=False),"-",color=C12,lw=1.3,label="Plus four-phonon (FP)")
a.set_xlabel("Temperature (K)"); a.set_ylabel(r"$\kappa_{\rm L}$ (W m$^{-1}$ K$^{-1}$)"); a.set_title("SnSe (Su et al.)",fontsize=7,pad=3)
a.text(0.97,0.60,"$R^2$ 0.972 vs 0.988\n$\\Delta$AICc = $-$0.8",transform=a.transAxes,ha="right",va="top",fontsize=6.3); a.legend(loc="upper right",handlelength=1.6)
# b: synthetic FP
base=dict(N_atoms_cell=2.0,V_cell_A3=52.9,vL_ms=2800.0,vT_ms=1500.0,L_um=1.0,a_exp=2,b_umklapp=2,c_exp=1,NP=0.0,Um=4e-17,Gamma=0.02,kmin_model='glass')
E=T.build_E(base); E.update(B4=4e-20); act=["U","B","PD","FP"]; Ts=np.linspace(100,800,25)
rng=np.random.default_rng(11); kt=T.kappa_T(E,Ts,act,floor=False); y=kt*(1+0.02*rng.standard_normal(len(Ts)))
E0=dict(E); E0.update(Um=1e-17,Gamma=0.1,L_um=3.0,B4=1e-20,A_SF=1e-3,CR=1e8,nu0_THz=1.5)
f9=[("Um",-22,-15),("Gamma",-4,0),("L_um",-1,3)]
E9,_,_=fit(E0,Ts,y,["U","B","PD"],f9,starts=10); E12,_,_=fit(E0,Ts,y,act,f9+[("B4",-24,-17)],starts=10)
Tg=np.linspace(100,800,150); b=ax[1]
b.plot(Ts,y,"o",ms=3.2,mfc="none",mew=0.8,color=CT,label="Synthetic data, 2 % noise")
b.plot(Tg,T.kappa_T(E,Tg,act,floor=False),"-",color="#BBBBBB",lw=3.2,label="Truth")
b.plot(Tg,T.kappa_T(E9,Tg,["U","B","PD"],floor=False),"--",color=C9,lw=1.3,label="Nine-set (U, B, PD)")
b.plot(Tg,T.kappa_T(E12,Tg,act,floor=False),"-",color=C12,lw=1.3,label="Plus FP")
b.set_yscale("log"); b.set_yticks([0.2,0.5,1,2]); b.set_yticklabels(["0.2","0.5","1","2"]); b.minorticks_off(); b.set_ylabel(r"$\kappa_{\rm L}$ (W m$^{-1}$ K$^{-1}$)"); b.set_xlabel("Temperature (K)"); b.set_title("Synthetic, four-phonon in the truth",fontsize=7,pad=3); b.legend(loc="upper right",handlelength=1.6)
# c: dAICc vs max share
ts=json.load(open(HERE+"/synthetic_threshold.json")); sf=json.load(open(HERE+"/synthetic_threshold_SF.json")); sg=json.load(open(HERE+"/synthetic_single.json"))
c=ax[2]
fpd=sg["FP"]["plus_one"]["AICc"]-sg["FP"]["nine"]["AICc"]; fps=max(sg["FP"]["share_pct"].values())
c.plot([r["max_share_pct"] for r in sf["SF"]],[r["dAICc"] for r in sf["SF"]],"s-",ms=3.5,color="#009E73",lw=1,label="Stacking faults (SF)")
c.plot([r["max_share_pct"] for r in ts["RES"]],[r["dAICc"] for r in ts["RES"]],"^-",ms=3.5,color="#CC79A7",lw=1,label="Resonant (RES)")
c.plot([fps],[fpd],"o",ms=4.5,color=C12,label="Four-phonon (FP)")
c.axhline(0,color="0.6",lw=0.6); c.axhline(-10,color="0.6",lw=0.6,ls=":")
c.text(58,-9,"strong support",fontsize=5.8,color="0.35",ha="right",va="bottom")
c.set_xlabel("Largest share of the scattering rate (%)"); c.set_ylabel(r"$\Delta$AICc (added mechanism $-$ nine-set)")
c.set_title("When does $\\kappa_{\\rm L}$(T) reveal a new mechanism?",fontsize=7,pad=3); c.legend(loc="lower left",handlelength=1.4); c.set_ylim(-82,8)
for a_,l in zip(ax,"abc"): a_.text(-0.2,1.06,l,transform=a_.transAxes,fontweight="bold",fontsize=9)
for a_ in ax: a_.spines["top"].set_visible(False); a_.spines["right"].set_visible(False)
fig.tight_layout(w_pad=1.0)
for ext in ("png","pdf","svg"): fig.savefig(os.path.join(HERE,"figures","Fig8_new_mechanisms."+ext),dpi=400)
print("fp point",fps,fpd)
