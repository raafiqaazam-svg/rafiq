"""Common figure style: Nature Publishing Group palette, sans-serif text, inward ticks, mathtext in the same font."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
PAL=dict(U="#3C5488",B="#4DBBD5",PD="#00A087",EP="#F39B7F",N="#8491B4",FP="#E64B35",RES="#7E6148",SF="#91D1C2",NI="#B09C85",VAC="#DC0000")
LAB=dict(U="Umklapp (U)",B="Grain boundary (B)",PD="Point defect (PD)",EP="Electron-phonon (EP)",N="Normal (N)",FP="Four-phonon (FP)",RES="Resonant (RES)",SF="Stacking fault (SF)")
KL=r"$\mathit{\kappa}_{\mathrm{L}}$"; KLU=r"$\mathit{\kappa}_{\mathrm{L}}$ (W m$^{-1}$ K$^{-1}$)"
DATA="#222222"; NINE="#6B7280"; EXT="#111111"
def setup():
    plt.rcParams.update({"font.family":"Liberation Sans","font.size":7,"axes.linewidth":0.6,"axes.labelsize":7,"xtick.labelsize":6.5,"ytick.labelsize":6.5,
        "xtick.direction":"in","ytick.direction":"in","xtick.major.size":2.5,"ytick.major.size":2.5,"xtick.minor.size":1.4,"ytick.minor.size":1.4,
        "xtick.major.width":0.6,"ytick.major.width":0.6,"legend.frameon":False,"legend.fontsize":6.2,"axes.spines.top":False,"axes.spines.right":False,
        "mathtext.fontset":"custom","mathtext.rm":"Liberation Sans","mathtext.it":"Liberation Sans:italic","mathtext.bf":"Liberation Sans:bold","mathtext.default":"regular",
        "lines.linewidth":1.2,"savefig.dpi":400,"figure.dpi":150})
def panel(ax,l,dx=-0.18,dy=1.05): ax.text(dx,dy,l,transform=ax.transAxes,fontweight="bold",fontsize=9,va="bottom")
def save(fig,name,out):
    for e in ("png","pdf","svg"): fig.savefig(f"{out}{name}.{e}",dpi=400)
