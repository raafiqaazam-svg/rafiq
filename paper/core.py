import os,sys
ROOT=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),".."))
OUT=os.path.join(ROOT,"paper","figures")+os.sep
EX=os.path.join(ROOT,"examples")+os.sep
SNSE=EX+"SnSe_Research2025_digitized_FigS18A.xlsx"
BTS=EX+"BTS_Chen2022_Adv_Sci_published_readings.xlsx"
sys.path.insert(0,ROOT); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import sys,math,json,numpy as np

import debye_callaway_tool as T
from scipy.optimize import minimize_scalar, differential_evolution
def snse_data():
    import openpyxl
    wb=openpyxl.load_workbook(SNSE,data_only=True); ws=wb['Sheet1']
    rows=[r for r in ws.iter_rows(min_row=2,values_only=True) if r[0]]
    return np.array([r[6] for r in rows],float),np.array([r[11] for r in rows],float)
def snse_E(Gamma=0.0,Um=1e-17):
    p=dict(N_atoms_cell=2.0,V_cell_A3=52.94468118354728,vL_ms=2834.0,vT_ms=1550.0,L_um=0.5,a_exp=2,b_umklapp=2,c_exp=1,NP=0.0,Um=Um,Gamma=Gamma,kmin_model='glass',kmin_floor=0,eps=1)
    return T.build_E(p)
def fit1(E0,Tx,kx,active,floor,key='Um',lo=-24,hi=-15):
    def obj(lg):
        E=dict(E0); E[key]=10**lg
        km=T.kappa_T(E,Tx,active,floor=floor); return float(np.sum(((kx-km)/kx)**2))
    r=minimize_scalar(obj,bounds=(lo,hi),method='bounded',options=dict(xatol=1e-10))
    # refine with grid for robustness
    g=np.linspace(lo,hi,400); v=[obj(x) for x in g]; i=int(np.argmin(v))
    r2=minimize_scalar(obj,bounds=(g[max(i-1,0)],g[min(i+1,len(g)-1)]),method='bounded',options=dict(xatol=1e-12))
    best=r2 if r2.fun<=r.fun else r
    E=dict(E0); E[key]=10**best.x; return E,best.fun
def stats(kx,km):
    kx=np.asarray(kx);km=np.asarray(km); ss=((kx-km)**2).sum()
    return dict(r2=1-ss/((kx-kx.mean())**2).sum(),rmse=math.sqrt(ss/len(kx)),mae=float(np.abs(kx-km).mean()),mape=float(np.mean(np.abs(kx-km)/kx)*100))
