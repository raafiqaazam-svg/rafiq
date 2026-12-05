"""Re-runs the numerical checks reported in the manuscript and prints the numbers."""
import numpy as np
exec(open(__file__.replace("validation_tests.py","core.py")).read().split("def snse_data")[0]) if False else None
from core import *
Tx,kx=snse_data(); act=['U','B','PD']
E,_=fit1(snse_E(0.0),Tx,kx,act,False)
print("1. Quadrature convergence (SnSe, 100-800 K), max relative deviation from 1000 nodes")
Tt=np.array([100.,300.,600.,800.]); T.set_nodes(1000); ref=T.kappa_T(E,Tt,act,floor=False)
for n in (10,25,50,100,200,400):
    T.set_nodes(n); print("  nodes",n,float(np.max(np.abs(T.kappa_T(E,Tt,act,floor=False)-ref)/ref)))
T.set_nodes(200)
k=T.kappa_T(E,np.array([5.,10.,20.]),['B'],floor=False); print("2. low-T boundary-only exponent (expect 3):",np.log(k[2]/k[1])/np.log(2))
k=T.kappa_T(E,np.array([2000.,4000.,8000.]),['U'],floor=False); print("   high-T Umklapp-only exponent (expect -1):",np.log(k[2]/k[1])/np.log(2))
for lab,G in (("Gamma=0",0.0),("Gamma=0.0653 (Su et al. Table S3)",0.0653)):
    E0=snse_E(G); pred=[]
    for i in range(len(Tx)):
        m=np.arange(len(Tx))!=i; Ei,_=fit1(E0,Tx[m],kx[m],act,False); pred.append(float(T.kappa_T(Ei,Tx[i:i+1],act,floor=False)[0]))
    print("3. leave-one-out",lab,{a:round(float(b),3) for a,b in stats(kx,np.array(pred)).items()})
    for lab2,tr in (("train<=600K, predict above",Tx<=600),("train>=630K, predict below",Tx>=630)):
        Ei,_=fit1(E0,Tx[tr],kx[tr],act,False); km=T.kappa_T(Ei,Tx[~tr],act,floor=False)
        print("   ",lab2,{a:round(float(b),3) for a,b in stats(kx[~tr],km).items()})
