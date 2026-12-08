"""All data figures of the paper in one style (Nature palette, inward ticks, mathtext notation). Writes figures/N_FigX.{png,pdf,svg}."""
import os,sys,json,math,tempfile,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE)
sys.path.insert(0,ROOT); sys.path.insert(0,HERE)
from core import *
import fig_combined_helpers as H
import nstyle as S
import matplotlib.pyplot as plt, matplotlib.patches as mp, matplotlib.colors as mc
from matplotlib.ticker import FuncFormatter
S.setup(); OUT=os.path.join(HERE,"figures")+os.sep
CMP=json.load(open(HERE+"/comparison_all.json")); CM={r['name']:r for r in CMP}
def lab_ax(a,xl="Temperature (K)",yl=S.KLU): a.set_xlabel(xl); a.set_ylabel(yl)
# ---------------- Fig. 2  Ag2Se bound on / off
def fig2():
    kw=dict(ms=3.0,mfc="none",mew=0.7)
    Ron=T.run_pipeline(EX+"Ag2Se_real_data_Jiang2026_transcribed.xlsx",tempfile.mkdtemp()+"/o.xlsx",{},{},lambda *a:None,{'kmin_floor':1},None)['results']
    Roff=T.run_pipeline(EX+"Ag2Se_real_data_Jiang2026_transcribed.xlsx",tempfile.mkdtemp()+"/o.xlsx",{},{},lambda *a:None,{'kmin_floor':0},None)['results']
    cols=["#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F"]
    fig,ax=plt.subplots(1,3,figsize=(7.2,2.4))
    for i,(a_,b_) in enumerate(zip(Ron,Roff)):
        for A,R,ls in ((ax[0],a_,"--"),(ax[1],b_,"-")):
            A.plot(R['Texp'],R['kexp'],"o",color=cols[i],label=f"Sample {i+1}",**kw); A.plot(R['Tg'],R['kfull'],ls,color=cols[i],lw=1.1)
        km=T.kappa_T(b_['E'],np.asarray(b_['Texp'],float),list(b_['active']),floor=False); ax[2].plot(b_['kexp'],km,"o",color=cols[i],ms=3.2,mfc="none",mew=0.7)
    kmin=Ron[0]['E']['kmin']; ax[0].axhline(kmin,ls=":",color="0.35",lw=0.8); ax[1].axhline(kmin,ls=":",color="0.35",lw=0.8)
    ax[0].text(0.03,0.04,r"$\mathit{\kappa}_{\mathrm{min}}$ = %.2f"%kmin,transform=ax[0].transAxes,fontsize=6.2,color="0.3")
    ax[0].set_title("Bound on",fontsize=7,pad=3); ax[1].set_title("Bound off",fontsize=7,pad=3); ax[2].set_title("Bound off: model against data",fontsize=7,pad=3)
    for A in ax[:2]: lab_ax(A); A.set_ylim(0.18,0.50)
    ax[2].plot([0.2,0.5],[0.2,0.5],color="0.6",lw=0.6); ax[2].set_xlim(0.2,0.45); ax[2].set_ylim(0.2,0.45); ax[2].set_aspect("equal","box")
    ax[2].set_xlabel(r"Measured $\mathit{\kappa}_{\mathrm{L}}$ (W m$^{-1}$ K$^{-1}$)"); ax[2].set_ylabel(r"Model $\mathit{\kappa}_{\mathrm{L}}$ (W m$^{-1}$ K$^{-1}$)")
    ax[1].legend(loc="lower left",bbox_to_anchor=(0.09,0.02),handlelength=1.0,fontsize=5.8,ncol=1,frameon=False)
    for A,l in zip(ax,"abc"): S.panel(A,l)
    fig.tight_layout(w_pad=1.2); S.save(fig,"N_Fig2_Ag2Se",OUT); plt.close(fig)
# ---------------- Fig. 3 SnSe
def fig3():
    Tx,kx=snse_data(); act=['U','B']; E0=snse_E(0.0)
    Eoff,_=fit1(E0,Tx,kx,act,False); E0on=dict(E0); E0on['kmin_floor']=1; Eon,_=fit1(E0on,Tx,kx,act,True); Tg=np.linspace(300,880,150)
    fig,ax=plt.subplots(1,2,figsize=(7.2,2.7))
    a=ax[0]; a.plot(Tx,kx,"o",ms=3.2,mfc="none",mew=0.7,color=S.DATA,label="Digitized data")
    a.plot(Tg,T.kappa_T(Eoff,Tg,act,floor=False),"-",color=S.PAL["U"],label="Fit, bound off"); a.plot(Tg,T.kappa_T(Eon,Tg,act,floor=True),"--",color=S.PAL["FP"],label="Fit, bound on")
    a.axhline(Eoff['kmin'],ls=":",color="0.35",lw=0.8); a.text(880,Eoff['kmin']*1.03,r"$\mathit{\kappa}_{\mathrm{min}}$",ha="right",va="bottom",fontsize=6.5,color="0.3"); lab_ax(a); a.legend(loc="upper right",handlelength=1.6)
    b=ax[1]; res=(T.kappa_T(Eoff,Tx,act,floor=False)-kx)/kx*100; b.axhline(0,color="0.5",lw=0.6); b.plot(Tx,res,"o",ms=3.2,color=S.PAL["U"]); b.set_ylim(-20,20); lab_ax(b,yl="Relative residual (%)")
    for A,l in zip(ax,"ab"): S.panel(A,l)
    fig.tight_layout(w_pad=1.4); S.save(fig,"N_Fig3_SnSe",OUT); plt.close(fig)
# ---------------- Fig. 4 BTS
def bts_sets():
    wb=openpyxl.load_workbook(BTS,data_only=True); d={}
    for r in wb["Transport"].iter_rows(min_row=2,values_only=True):
        if r[0] is None or r[7] is None: continue
        d.setdefault(float(r[0]),[]).append((r[1],r[7]))
    return d
import openpyxl
def fig4():
    d=bts_sets(); A=7.4e-41; E0=T.build_E(dict(N_atoms_cell=15,V_cell_A3=506.7,vs_ms=1786.0)); act=["U","PD","EP"]
    def mk(BU,BI):
        E=dict(E0); E.update(dict(b_umklapp=3.0,Um=BU,L_um=1e9,Gamma=A*4*math.pi*E0["vs"]**3/E0["Vatom"],Ceph=BI,n_cm3=1.0,NP=0,kmin_floor=0)); return E
    pub={0.0:(1.2e-17,8e-17),0.2:(1.2e-17,6e-15)}; fig,ax=plt.subplots(1,2,figsize=(7.2,2.6)); Tg=np.linspace(300,475,60)
    from scipy.optimize import least_squares
    for a,key,t in zip(ax,(0.0,0.2),("Control","0.2 % Cu")):
        v=np.array(d[key]); Tx,y=v[:,0],v[:,1]
        r=least_squares(lambda q:(T.kappa_T(mk(*np.exp(q)),Tx,act,floor=False)-y)/y,np.log(pub[key])); BU,BI=np.exp(r.x)
        a.plot(Tx,y,"o",ms=3.4,mfc="none",mew=0.7,color=S.DATA,label="Readings of the published plot")
        a.plot(Tg,T.kappa_T(mk(*pub[key]),Tg,act,floor=False),"--",color=S.PAL["FP"],label="Published parameters")
        a.plot(Tg,T.kappa_T(mk(BU,BI),Tg,act,floor=False),"-",color=S.PAL["U"],label=r"Refit of $\mathit{B}_{\mathrm{U}}$ and $\mathit{B}_{\mathrm{I}}$")
        a.axhline(mk(BU,BI)['kmin'],ls=":",color="0.35",lw=0.8); a.set_title(t,fontsize=7,pad=3); lab_ax(a); print("BTS refit",key,BU,BI)
    ax[0].legend(loc="lower left",bbox_to_anchor=(0.10,0.10),handlelength=1.6,fontsize=5.8,frameon=False)
    for A_,l in zip(ax,"ab"): S.panel(A_,l)
    fig.tight_layout(w_pad=1.4); S.save(fig,"N_Fig4_BTS",OUT); plt.close(fig)
# ---------------- Fig. 5 identifiability (values of Table 5)
def fig5():
    A=np.array([1e-43,1e-42,1e-41,1e-40,5e-40]); k300=np.array([90.8,29.5,6.7,1.33,0.41]); med=np.array([1.00,1.00,0.99,0.97,0.92])
    lo=np.array([0.96,0.89,0.63,0.0,0.0]); hi=np.array([1.04,1.10,1.35,2.19,3.74])
    fig,ax=plt.subplots(1,2,figsize=(7.2,2.5)); a=ax[0]
    a.fill_between(A,lo,hi,color=S.PAL["B"],alpha=0.35,lw=0,label="16-84 % range"); a.plot(A,med,"o-",color=S.PAL["U"],ms=3.5,label="Median"); a.axhline(1,color="0.5",ls=":",lw=0.7)
    a.set_xscale("log"); a.set_xlabel(r"Point-defect strength $\mathit{A}$ (s$^{3}$)"); a.set_ylabel(r"Recovered / true $\mathit{U}_{\mathrm{m}}$"); a.legend(loc="upper left",handlelength=1.3)
    b=ax[1]; b.plot(k300,hi-lo,"o-",color=S.PAL["FP"],ms=3.5); b.set_xscale("log"); b.set_yscale("log"); b.set_xlabel(r"$\mathit{\kappa}_{\mathrm{L}}$ at 300 K (W m$^{-1}$ K$^{-1}$)"); b.set_ylabel("Width of the 16-84 % range")
    for A_,l in zip(ax,"ab"): S.panel(A_,l)
    fig.tight_layout(w_pad=1.4); S.save(fig,"N_Fig5_identifiability",OUT); plt.close(fig)
# ---------------- Fig. 6 combined
PANELS=[("Ag2Se sample 1","Ag$_2$Se, sample 1","FP",False),("SnSe","SnSe","FP",False),("Bi2Te2.7Se0.3 + 0.2 % Cu","Bi$_2$Te$_{2.7}$Se$_{0.3}$ + 0.2 % Cu","FP",False),
        ("p-Ba8Ga16Ge30","p-Ba$_8$Ga$_{16}$Ge$_{30}$","RES",True),("n-Ba8Ga16Ge30","n-Ba$_8$Ga$_{16}$Ge$_{30}$","RES",True),("p-Ba8Ga16Sn30","p-Ba$_8$Ga$_{16}$Sn$_{30}$","RES",True)]
def fig6():
    fig,ax=plt.subplots(2,3,figsize=(7.4,4.9)); used=set(); dump={}
    for a,(key,title,mech,logax) in zip(ax.ravel(),PANELS):
        R=CM[key]; ad=R['added'][mech]; Tg=np.array(R['Tg']); act=R['base']+[mech]; sh=ad['shares']
        ar=a.twinx(); bot=np.zeros_like(Tg)
        for m in act:
            top=bot+np.array(sh[m]); ar.fill_between(Tg,bot,top,color=S.PAL[m],alpha=0.26,lw=0); ar.plot(Tg,top,color=S.PAL[m],lw=0.6,alpha=0.9); bot=top; used.add(m)
        ar.set_ylim(0,100); ar.spines['right'].set_visible(True); ar.set_ylabel("Share of the scattering rate (%)"); ar.yaxis.set_label_coords(1.17,0.5) if False else None
        a.set_zorder(ar.get_zorder()+1); a.patch.set_visible(False)
        a.plot(R['T'],R['kappa'],"o",ms=2.9 if logax else 3.4,mfc="none",mew=0.7,color=S.DATA); a.plot(Tg,R['nine']['curve'],"--",color=S.NINE,lw=1.1); a.plot(Tg,ad['curve'],"-",color=S.EXT,lw=1.3)
        if not logax: a.axhline(R['nine']['kmin'],ls=":",color="0.35",lw=0.7)
        if logax: a.set_xscale("log"); a.set_yscale("log"); a.set_ylim(a.get_ylim()[0],a.get_ylim()[1]*1.7)
        a.set_xlabel("Temperature (K)"); a.set_ylabel(S.KLU); a.set_title(title,fontsize=7,pad=3)
        txt=r"$\mathit{R}^{2}$ %.3f $\rightarrow$ %.3f"%(R['nine']['r2'],ad['r2'])+"\n"+r"$\Delta$AICc = %+.1f"%ad['daicc']
        pos=(0.08,0.93,"left","top") if logax else ((0.08,0.13,"left","bottom") if key.startswith("Bi2") else ((0.92,0.60,"right","top") if key.startswith("SnSe") else (0.92,0.84,"right","top")))
        a.text(pos[0],pos[1],txt,transform=a.transAxes,ha=pos[2],va=pos[3],fontsize=6.2)
        dump[key]=dict(mech=mech,r2_nine=R['nine']['r2'],r2_ext=ad['r2'],daicc=ad['daicc'],mean_share={m:float(np.mean(sh[m])) for m in act})
    for A,l in zip(ax.ravel(),"abcdef"): S.panel(A,l,-0.2,1.04)
    h=[plt.Line2D([],[],marker="o",mfc="none",color=S.DATA,ls="",ms=3.5),plt.Line2D([],[],color=S.NINE,ls="--"),plt.Line2D([],[],color=S.EXT),plt.Line2D([],[],color="0.35",ls=":")]
    l=["Measured","Nine-mechanism set","Nine-mechanism set + added mechanism",r"$\mathit{\kappa}_{\mathrm{min}}$"]
    for m in ("U","B","PD","EP","FP","RES"):
        if m in used: h.append(mp.Patch(color=S.PAL[m],alpha=0.5)); l.append(S.LAB[m])
    fig.legend(h,l,loc="lower center",ncol=5,fontsize=6.2,handlelength=1.4,columnspacing=1.1)
    fig.tight_layout(rect=(0,0.085,1,1),w_pad=1.0,h_pad=1.2); S.save(fig,"N_Fig6_combined",OUT); plt.close(fig); json.dump(dump,open(OUT+"N_fig6_data.json","w"),indent=1); print(json.dumps(dump,indent=0)[:1500])
# ---------------- Fig. 7 spectral layers
def fig7():
    Tx,kx=snse_data(); act=['U','B','PD']; Ea,_=fit1(snse_E(0.0653),Tx,kx,act,False); La=T.spectral_layers(Ea,590.0,act)
    B=H.run_bts(); Lb=T.spectral_layers(B['E'],375.0,B['active'])
    fig,ax=plt.subplots(1,2,figsize=(7.2,3.0)); RED="#E64B35"
    for a,(L,act_,title) in zip(ax,((La,act,"SnSe, 590 K ($\\Gamma$ = 0.0653 fixed)"),(Lb,B['active'],"Bi$_2$Te$_{2.7}$Se$_{0.3}$ + 0.2 % Cu, 375 K"))):
        nu=L['nu']; a.fill_between(nu,0,L['full'],color="#E3E8F0",lw=0); prev=None
        for n,mech,ks in L['layers']:
            c=S.PAL[n.split("+")[-1]]
            if prev is not None: a.fill_between(nu,ks,prev,color=c,alpha=0.5,lw=0)
            a.plot(nu,ks,color=c,lw=1.3); prev=ks
        a.plot(nu,L['full'],color="k",lw=1.4); a.set_xlim(0,nu[-1]); a.set_ylim(0,max(L['layers'][0][2])*1.08)
        lab_ax(a,"Frequency (THz)",r"Spectral $\mathit{\kappa}_{\mathrm{L}}$ (W m$^{-1}$ K$^{-1}$ THz$^{-1}$)"); a.set_title(title,fontsize=7,pad=3)
        ar=a.twinx(); ar.plot(nu,L['pct'],color=RED,lw=1.2,ls=(0,(4,2))); ar.set_ylim(0,100); ar.spines['right'].set_visible(True); ar.set_ylabel("Cumulative share of "+S.KL+" (%)",color=RED); ar.tick_params(axis='y',colors=RED)
        for f,p in ((L['f50'],50),(L['f90'],90)): ar.plot([f],[p],"o",ms=4,color=RED,mec="w",mew=0.5); ar.annotate(f"{p} %: {f:.2f} THz",(f,p),xytext=((8,-4) if p==50 else (-62,-14)),textcoords="offset points",fontsize=6.3,color=RED)
        if L['cross']: a.axvline(L['cross'],color="0.4",ls=":",lw=0.8); a.text(L['cross'],a.get_ylim()[1]*0.97,"B = PD",rotation=90,va="top",ha="right",fontsize=6,color="0.35")
        names=[n for n,_,_ in L['layers']]
        hs=[plt.Line2D([],[],color=S.PAL["U"])]+[mp.Patch(fc=mc.to_hex(tuple(0.55*np.array(mc.to_rgb(S.PAL[n.split('+')[-1]]))+0.45)),ec=S.PAL[n.split('+')[-1]],lw=0.8) for n in names[1:]]+[plt.Line2D([],[],color="k",lw=1.4)]
        lb=["Umklapp only"]+["+ "+S.LAB[n.split('+')[-1]] for n in names[1:]]+["Full model"]
        a.legend(hs,lb,loc="center",bbox_to_anchor=((0.55,0.19) if a is ax[0] else (0.78,0.60)),fontsize=5.8,handlelength=1.2,frameon=False)
    for A,l in zip(ax,"ab"): S.panel(A,l,-0.17,1.05)
    fig.tight_layout(w_pad=2.0); S.save(fig,"N_Fig7_spectral",OUT); plt.close(fig)
# ---------------- Fig. 8
def fig8():
    from compare_nine_twelve import fit,aicc
    fig,ax=plt.subplots(1,3,figsize=(7.4,2.7))
    # a: dAICc across real datasets
    names=[("Ag2Se sample 1","Ag$_2$Se 1"),("Ag2Se sample 2","Ag$_2$Se 2"),("Ag2Se sample 3","Ag$_2$Se 3"),("Ag2Se sample 4","Ag$_2$Se 4"),("Ag2Se sample 5","Ag$_2$Se 5"),("SnSe","SnSe"),("Bi2Te2.7Se0.3 + 0.2 % Cu","Bi$_2$Te$_{2.7}$Se$_{0.3}$"),
           ("n-Ba8Ga16Ge30","n-Ba$_8$Ga$_{16}$Ge$_{30}$"),("p-Ba8Ga16Ge30","p-Ba$_8$Ga$_{16}$Ge$_{30}$"),("n-Ba8Ga16Sn30","n-Ba$_8$Ga$_{16}$Sn$_{30}$"),("p-Ba8Ga16Sn30","p-Ba$_8$Ga$_{16}$Sn$_{30}$")]
    a=ax[0]; mk={"FP":("o",S.PAL["FP"]),"SF":("s",S.PAL["SF"]),"RES":("^",S.PAL["RES"])}; off={"FP":-0.2,"SF":0,"RES":0.2}
    for i,(k,t) in enumerate(names):
        for m,v in CM[k]['added'].items(): a.plot(max(min(v["daicc"],15),-30),i+off[m],mk[m][0],color=mk[m][1],ms=3.6,mec="k" if False else mk[m][1])
    a.set_yticks(range(len(names))); a.set_yticklabels([t for _,t in names],fontsize=5.8); a.invert_yaxis(); a.axvline(0,color="0.5",lw=0.6); a.axvspan(-2,2,color="0.9",lw=0); a.axvline(-10,color="0.5",ls=":",lw=0.7)
    a.set_xlim(-30,16); a.set_xlabel(r"$\Delta$AICc (added $-$ nine-mechanism set)"); a.set_title("Real data",fontsize=7,pad=3)
    a.legend([plt.Line2D([],[],marker=mk[m][0],color=mk[m][1],ls="") for m in mk],["FP","SF","RES"],loc="upper left",ncol=1,handletextpad=0.2,fontsize=5.8)
    
    # b: synthetic FP
    base=dict(N_atoms_cell=2.0,V_cell_A3=52.9,vL_ms=2800.0,vT_ms=1500.0,L_um=1.0,a_exp=2,b_umklapp=2,c_exp=1,NP=0.0,Um=4e-17,Gamma=0.02,kmin_model='glass')
    E=T.build_E(base); E.update(B4=4e-20); actt=["U","B","PD","FP"]; Ts=np.linspace(100,800,25)
    rng=np.random.default_rng(11); y=T.kappa_T(E,Ts,actt,floor=False)*(1+0.02*rng.standard_normal(len(Ts)))
    E0=dict(E); E0.update(Um=1e-17,Gamma=0.1,L_um=3.0,B4=1e-20,A_SF=1e-3,CR=1e8,nu0_THz=1.5); f9=[("Um",-22,-15),("Gamma",-4,0),("L_um",-1,3)]
    E9,_,_=fit(E0,Ts,y,["U","B","PD"],f9,starts=10); E12,_,_=fit(E0,Ts,y,actt,f9+[("B4",-24,-17)],starts=10); Tg=np.linspace(100,800,150); b=ax[1]
    b.plot(Ts,y,"o",ms=3.2,mfc="none",mew=0.7,color=S.DATA,label="Synthetic data, 2 % noise"); b.plot(Tg,T.kappa_T(E,Tg,actt,floor=False),"-",color="#C8C8C8",lw=3.0,label="Truth")
    b.plot(Tg,T.kappa_T(E9,Tg,["U","B","PD"],floor=False),"--",color=S.NINE,label="Nine-mechanism set"); b.plot(Tg,T.kappa_T(E12,Tg,actt,floor=False),"-",color=S.PAL["FP"],label="Nine-mechanism set + FP")
    b.set_yscale("log"); b.set_yticks([0.2,0.5,1,2]); b.set_yticklabels(["0.2","0.5","1","2"]); b.minorticks_off(); lab_ax(b); b.set_title("Synthetic, FP in the truth",fontsize=7,pad=3); b.legend(loc="upper right",handlelength=1.5,fontsize=5.8)
    # c: detectability
    ts=json.load(open(HERE+"/synthetic_threshold.json")); sf=json.load(open(HERE+"/synthetic_threshold_SF.json")); sg=json.load(open(HERE+"/synthetic_single.json")); c=ax[2]
    fpd=sg["FP"]["plus_one"]["AICc"]-sg["FP"]["nine"]["AICc"]; fps=max(sg["FP"]["share_pct"].values())
    c.plot([r["max_share_pct"] for r in sf["SF"]],[r["dAICc"] for r in sf["SF"]],"s-",ms=3.4,color=S.PAL["SF"],lw=1,label="SF"); c.plot([r["max_share_pct"] for r in ts["RES"]],[r["dAICc"] for r in ts["RES"]],"^-",ms=3.6,color=S.PAL["RES"],lw=1,label="RES")
    c.plot([fps],[fpd],"o",ms=4.5,color=S.PAL["FP"],label="FP"); c.axhline(0,color="0.6",lw=0.6); c.axhline(-10,color="0.6",lw=0.6,ls=":"); c.text(58,-9,"strong support",fontsize=5.6,color="0.35",ha="right",va="bottom")
    c.set_xlabel("Largest share of the scattering rate (%)"); c.set_ylabel(r"$\Delta$AICc (added $-$ nine-mechanism set)"); c.set_title("Synthetic detectability",fontsize=7,pad=3); c.legend(loc="lower left",handlelength=1.3); c.set_ylim(-82,8)
    for A,l in zip(ax,"abc"): S.panel(A,l,-0.22 if l=="a" else -0.2,1.05)
    fig.tight_layout(w_pad=1.0); S.save(fig,"N_Fig8_added_mechanisms",OUT); plt.close(fig)
if __name__=="__main__":
    which=sys.argv[1:] or ["2","3","4","5","6","7","8"]
    for w in which: globals()["fig"+w](); print("done fig",w,flush=True)
