import os,sys
ROOT=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),".."))
OUT=os.path.join(ROOT,"paper","figures")+os.sep
EX=os.path.join(ROOT,"examples")+os.sep
SNSE=EX+"SnSe_Research2025_digitized_FigS18A.xlsx"
BTS=EX+"BTS_Chen2022_Adv_Sci_published_readings.xlsx"
sys.path.insert(0,ROOT); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, math
kB=1.380649e-23; hbar=1.054571817e-34
P=dict(theta=145.0,beta=0.76,vl=2834.,vt=1550.,vs=1674.,M=1.97e-25,V=2.12e-29,d=0.5e-6,Gam=0.0653,gam=3.13,ND=8e12*1e4,BD=11.6e-10)
def poisson(p): vl,vt=p['vl'],p['vt']; return (vl**2-2*vt**2)/(2*(vl**2-vt**2))
def rates(w,T,p=P):
    vs=p['vs']; nu=poisson(p)
    U=hbar*p['gam']**2/(p['M']*vs**2*p['theta'])*w**2*T*np.exp(-p['theta']/(3*T))
    r=dict(U=U,N=p['beta']*U,B=vs/p['d']*np.ones_like(w),PD=p['V']*w**4*p['Gam']/(4*math.pi*vs**3))
    r['DC']=p['ND']*p['V']**(4/3)/vs**2*w**3
    r['DE']=0.6*p['BD']**2*p['ND']*p['gam']**2*w*(0.5+(1/24)*((1-2*nu)/(1-nu))*(1+math.sqrt(2)*(p['vl']/p['vt'])**2))
    return r
def spectral(T,mechs,p=P,n=600):
    wmax=kB*p['theta']/hbar; w=np.linspace(wmax*1e-3,wmax,n); z=hbar*w/(kB*T)
    r=rates(w,T,p); tot=sum(r[m] for m in mechs)
    ks=kB/(2*math.pi**2*p['vs'])*(kB*T/hbar)**3/tot*z**4*np.exp(z)/(np.exp(z)-1)**2
    nu=w/(2*math.pi)/1e12; return nu,ks*(2*math.pi*1e12)*(hbar*1/(kB*T))*kB*T/hbar/(2*math.pi*1e12)  # per unit z -> see kappa()
def kappa(T,mechs,p=P,n=4000):
    wmax=kB*p['theta']/hbar; w=np.linspace(wmax*1e-4,wmax,n); z=hbar*w/(kB*T); r=rates(w,T,p); tot=sum(r[m] for m in mechs)
    f=kB/(2*math.pi**2*p['vs'])*(kB*T/hbar)**3/tot*z**4*np.exp(z)/(np.exp(z)-1)**2
    return np.trapezoid(f,z)
def cum(T,mechs,p=P,n=2000):
    wmax=kB*p['theta']/hbar; w=np.linspace(wmax*1e-4,wmax,n); z=hbar*w/(kB*T); r=rates(w,T,p); tot=sum(r[m] for m in mechs)
    f=kB/(2*math.pi**2*p['vs'])*(kB*T/hbar)**3/tot*z**4*np.exp(z)/(np.exp(z)-1)**2
    nu=w/(2*math.pi)/1e12; ks_nu=f*(hbar/(kB*T))*(2*math.pi*1e12)   # W/mK per THz  (dz = hbar dw/kBT, dw = 2pi*1e12 dnu)
    c=np.concatenate([[0],np.cumsum(0.5*(ks_nu[1:]+ks_nu[:-1])*np.diff(nu))]); return nu,ks_nu,c/c[-1]*100
if __name__=="__main__":
    full=['U','N','B','PD','DC','DE']
    for T in (300,400,500,600,700,793,880):
        nu,ks,pc=cum(T,full); print(T,'kappa_full %.3f'%kappa(T,full),'f50 %.3f f90 %.3f'%(np.interp(50,pc,nu),np.interp(90,pc,nu)),'| U+N+B+PD %.3f'%kappa(T,['U','N','B','PD']))
