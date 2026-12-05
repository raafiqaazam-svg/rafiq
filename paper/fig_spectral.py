import os,sys
ROOT=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),".."))
OUT=os.path.join(ROOT,"paper","figures")+os.sep
EX=os.path.join(ROOT,"examples")+os.sep
SNSE=EX+"SnSe_Research2025_digitized_FigS18A.xlsx"
BTS=EX+"BTS_Chen2022_Adv_Sci_published_readings.xlsx"
sys.path.insert(0,ROOT); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import sys,math,numpy as np,json

from core import *
import fig_combined_helpers as H
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"Liberation Sans","font.size":7.5,"axes.linewidth":0.7,"mathtext.default":"regular"})
# case a: SnSe, authors' Gamma = 0.0653, Um refitted (R2 = 0.87)
Tx,kx=snse_data(); act=['U','B','PD']
Ea,_=fit1(snse_E(0.0653),Tx,kx,act,False); Ta=590.0
La=T.spectral_layers(Ea,Ta,act)
# case b: BTS 0.2 % Cu
B=H.run_bts(); Eb=B['E']; actb=B['active']; Tb=375.0
Lb=T.spectral_layers(Eb,Tb,actb)
col={"U":"#4C78A8","B":"#72B7B2","PD":"#F2A65A","EP":"#D98FB8","N":"#9ecae1"}
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); out={}
for a,(L,E,act_,Tk,title) in zip(ax,((La,Ea,act,Ta,"SnSe, 590 K (Γ = 0.0653 fixed)"),(Lb,Eb,actb,Tb,"Bi$_2$Te$_{2.7}$Se$_{0.3}$, 0.2 % Cu, 375 K"))):
    nu=L['nu']; layers=L['layers']; names=[n for n,_,_ in layers]
    a.fill_between(nu,0,L['full'],color="#E8ECF1",lw=0)                      # heat actually carried (full model)
    prev=None; labs=[]
    for k,(n,mechs,ks) in enumerate(layers):
        last=n.split("+")[-1]; c=col.get(last,"#888")
        if prev is not None: a.fill_between(nu,ks,prev,color=c,alpha=0.55,lw=0)   # band removed by this mechanism
        a.plot(nu,ks,color=c,lw=1.5); prev=ks
    a.plot(nu,L['full'],color="k",lw=1.7)
    a.set_xlim(0,nu[-1]); a.set_ylim(0,max(layers[0][2])*1.08); a.set_xlabel("Frequency (THz)"); a.set_ylabel(r"$\kappa_s(f)$ (W m$^{-1}$ K$^{-1}$ THz$^{-1}$)")
    a.set_title(title,fontsize=7.5,pad=4); a.spines['top'].set_visible(False)
    ar=a.twinx(); ar.plot(nu,L['pct'],color="#B5333E",lw=1.4,ls=(0,(4,2))); ar.set_ylim(0,100); ar.set_ylabel("Cumulative share of $\\kappa_L$ (%)",color="#B5333E"); ar.tick_params(axis='y',colors="#B5333E"); ar.spines['top'].set_visible(False)
    for f,p in ((L['f50'],50),(L['f90'],90)):
        ar.plot([f],[p],"o",ms=4.5,color="#B5333E",mec="w",mew=0.6); ar.annotate(f"{p} %: {f:.2f} THz",(f,p),xytext=((8,-4) if p==50 else (-70,-14)),textcoords="offset points",fontsize=6.8,color="#B5333E")
    if L['cross']: a.axvline(L['cross'],color="0.4",ls=":",lw=0.9); a.text(L['cross'],a.get_ylim()[1]*0.97,"B = PD",rotation=90,va="top",ha="right",fontsize=6.3,color="0.35")
    mech_name={"U":"Umklapp (U)","PD":"Point defects (PD)","B":"Grain boundary (B)","EP":"Electron-phonon (EP)"}
    hs=[plt.Line2D([],[],color=col["U"],lw=1.5)]+[plt.Rectangle((0,0),1,1,color=col.get(n.split('+')[-1],'#888'),alpha=.6) for n in names[1:]]+[plt.Line2D([],[],color="k",lw=1.7),plt.Rectangle((0,0),1,1,color="#E8ECF1")]
    lb=["U layer (no other scattering)"]+[("+ "+mech_name.get(n.split('+')[-1],n)+": heat removed") for n in names[1:]]+["Full model","Heat carried"]
    a.legend(hs,lb,loc="lower left",bbox_to_anchor=(0.02,0.02),frameon=True,framealpha=0.9,edgecolor="none",fontsize=6.0,handlelength=1.2)
    out[title]=dict(f50=L['f50'],f90=L['f90'],cross=L['cross'],layers=names)
for a,l in zip(ax,"ab"): a.text(-0.17,1.06,l,transform=a.transAxes,fontweight="bold",fontsize=10)
fig.tight_layout(w_pad=1.6)
for e in ("png","pdf","svg"): fig.savefig(f"{OUT}Fig7_spectral_layers.{e}",dpi=400)
print(json.dumps(out,indent=1))
