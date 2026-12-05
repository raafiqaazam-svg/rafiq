import os,sys
ROOT=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),".."))
OUT=os.path.join(ROOT,"paper","figures")+os.sep
EX=os.path.join(ROOT,"examples")+os.sep
SNSE=EX+"SnSe_Research2025_digitized_FigS18A.xlsx"
BTS=EX+"BTS_Chen2022_Adv_Sci_published_readings.xlsx"
sys.path.insert(0,ROOT); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import sys,numpy as np,math

import debye_callaway_tool as T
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
