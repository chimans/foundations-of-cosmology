"""Run python pantheon.py from the repository with requirements.txt installed."""
import hashlib
from pathlib import Path
from urllib.request import urlopen
from urllib.parse import quote
import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import minimize_scalar, brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
def source(name, expected):
    path=root/'data'/name
    path.parent.mkdir(exist_ok=True)
    url='https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/main/'+quote('Pantheon+_Data/4_DISTANCES_AND_COVAR/'+name)
    data=path.read_bytes() if path.exists() else urlopen(url,timeout=120).read()
    sha=hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()
    if sha!=expected:
        raise ValueError(f'Check version of {name}: {sha}')
    if not path.exists():
        path.write_bytes(data)
    return path

table=source('Pantheon+SH0ES.dat','cce857db0c15e9ce7a0e0ce77452b6ff62af969a')
cov=source('Pantheon+SH0ES_STAT+SYS.cov','d1a1498154e7ba826df14bdbef35ebcb7f5efba1')
rows=np.loadtxt(table,dtype=str,skiprows=1,usecols=(0,2,6,8))
sel=rows[:,1].astype(float)>.01
z,hel,m=rows[sel,1:].astype(float).T
N=len(z)
raw=np.fromfile(cov,sep=' ')
assert raw[0]==len(rows)==1701
C=raw[1:].reshape(len(rows),-1)[np.ix_(sel,sel)]
asym=abs(C-C.T).max()
print(N,len(set(rows[sel,0])),asym)
assert asym<1e-6
C=(C+C.T)/2
L=cholesky(C,lower=True)
def whiten(x):
    return solve_triangular(L,x,lower=True)
u=whiten(np.ones(N))

def mu(om,ol,n=64):
    x,w=np.polynomial.legendre.leggauss(n)
    y=1+z[:,None]*(x+1)/2
    k=1-om-ol
    d=z/2*((om*y**3+k*y**2+ol)**(-.5)@w)
    if k>1e-12:
        d=np.sinh(np.sqrt(k)*d)/np.sqrt(k)
    elif k< -1e-12:
        d=np.sin(np.sqrt(-k)*d)/np.sqrt(-k)
    return 25+5*np.log10(299792.458/70*(1+hel)*d)

def fit(om,ol):
    r=m-mu(om,ol)
    v=whiten(r)
    b=(u@v)/(u@u)
    res=v-b*u
    assert abs(u@res)<1e-6
    return res@res,b,r-b

def profile(x):
    return fit(x,1-x)[0]
best=minimize_scalar(profile,bounds=(0,1),method='bounded',options={'xatol':1e-10})
assert best.success
p=best.x
lo,hi=[brentq(lambda x:profile(x)-best.fun-1,*pair) for pair in [(0,p),(p,1)]]
assert np.max(abs(mu(p,1-p)-mu(p,1-p,96)))<1e-10
models=[('A',.3,.7),('B',.3,0),('C',1,0),('Flat best',p,1-p),('Flat q0=0',2/3,1/3)]
print(p,lo,hi,1.5*p-1)
with (root/'pantheon-fit.csv').open('w') as f:
    print('model,Omega_m,Omega_Lambda,offset_mag,chi2,ndof,delta_chi2',file=f)
    for name,om,ol in models:
        chi,b,_=fit(om,ol)
        print(name,om,ol,b,chi,N-1-int(name=='Flat best'),chi-best.fun,sep=',',file=f)
noL=minimize_scalar(lambda x:fit(x,0)[0],bounds=(0,2),method='bounded')
assert noL.success
om0=min((0,noL.x,2),key=lambda x:fit(x,0)[0])
chi,b,_=fit(om0,0)
with (root/'pantheon-fit.csv').open('a') as f:
    print('No Lambda best',om0,0,b,chi,N-2,chi-best.fun,sep=',',file=f)
grid=np.linspace(.25,.42,121)
delta=np.array([profile(t)-best.fun for t in grid])
res=fit(p,1-p)[2]
fig,(ax,bx)=plt.subplots(1,2,figsize=(11,4.8),gridspec_kw={'width_ratios':[1.45,1]})
fig.subplots_adjust(left=.085,right=.97,top=.76,bottom=.15,wspace=.31)
fig.text(.08,.92,'Pantheon+   /   Supernova constraints on matter density',weight='bold',size=16,color='#153654')
fig.text(.08,.84,f'{N:,} light curves    •    Full statistical + systematic covariance    •    Flat ΛCDM',size=11)
ax.scatter(z,res,s=6,alpha=.27,color='#155681',edgecolors='none')
ax.axhline(0,color='#bd5325')
ax.set_xscale('log')
ax.set(xlabel='Hubble-diagram redshift',ylabel='Corrected magnitude − fitted model (mag)')
bx.plot(grid,delta,color='#155681',lw=2.4)
bx.axvspan(lo,hi,color='#c1e8dd')
bx.axhline(1,ls='--',color='#bd5325')
bx.set(xlabel='Matter density parameter Ωₘ',ylabel='Δχ²',ylim=(0,15))
bx.text(.5,.91,f'Best fit {p:.4f}',ha='center',transform=bx.transAxes,weight='bold')
for axis in (ax,bx):
    axis.spines[['top','right']].set_visible(False)
    axis.grid(alpha=.18)
fig.savefig(root/'pantheon-fit.png',dpi=180)
