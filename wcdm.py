"""Run python wcdm.py from the repository with requirements.txt installed."""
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

from scipy.optimize import minimize
from scipy.stats import chi2

def setup(n):
    x,w=np.polynomial.legendre.leggauss(n)
    logy=np.log1p(z[:,None]*(x+1)/2)
    matter=np.exp(3*logy)
    base=25+5*np.log10(299792.458/70*(1+hel)*z/2)
    def fit(om,eos):
        inv=1/np.sqrt(om*matter+(1-om)*np.exp(3*(1+eos)*logy))
        v=whiten(m-base-5*np.log10(inv@w))
        b=u@v/(u@u)
        r=v-b*u
        return float(r@r)
    return fit

fit=setup(32)
bounds=[(0.,1.),(-3.,-.1)]
runs=[minimize(lambda x:fit(*x),start,method='Nelder-Mead',bounds=bounds,
               options={'xatol':1e-8,'fatol':1e-9}) for start in [(.3,-1),(.12,-.6),(.48,-1.7)]]
assert all(r.success for r in runs) and np.ptp([r.fun for r in runs])<1e-5
best=min(runs,key=lambda r:r.fun)
om,w=best.x
def profile(i,x):
    return minimize_scalar(lambda t:fit(t,x) if i else fit(x,t),
        method='bounded',bounds=bounds[1-i],options={'xatol':1e-8})
null=profile(1,-1)
assert abs(null.fun-1402.91912826)<1e-5
assert abs(setup(96)(om,w)-best.fun)<1e-7
delta=null.fun-best.fun
rows=[]
for i,name in enumerate(['Omega_m','w']):
    for level in [1.,chi2.ppf(.95,1)]:
        def diff(t):
            return profile(i,t).fun-best.fun-level
        ends=[brentq(diff,*sorted((edge,best.x[i]))) if diff(edge)>0 else edge for edge in bounds[i]]
        rows.append((name,level,best.x[i],*ends))
        print(rows[-1])
q=.5+1.5*w*(1-om)
print('best',best.fun,'null',null.x,null.fun,'delta',delta,'p',chi2.sf(delta,1),'q',q)
with (root/'wcdm.csv').open('w') as f:
    print('model,Om,w,q0,chi2,ndof',file=f)
    print('wCDM',om,w,q,best.fun,N-3,sep=',',file=f)
    print('LambdaCDM',null.x,-1,1.5*null.x-1,null.fun,N-2,sep=',',file=f)
with (root/'wcdm-intervals.csv').open('w') as f:
    print('parameter,delta_chi2,estimate,lower,upper',file=f)
    for row in rows:
        print(*row,sep=',',file=f)

xs=np.linspace(0,.49,71)
ys=np.linspace(-1.65,-.42,71)
D=np.array([[fit(x,y)-best.fun for x in xs] for y in ys])
fig,ax=plt.subplots(figsize=(8,5))
ax.contourf(xs,ys,D,levels=[-.001,2.30,5.99],colors=['#73bbb8','#dfefee'])
ax.contour(xs,ys,D,levels=[2.30,5.99],colors=['#096763','#418888'])
ax.axhline(-1,color='#7b838c',ls='--')
ax.scatter(om,w,color='#103653',s=55,label='Free w',zorder=5)
ax.scatter(null.x,-1,marker='D',color='#ce571e',s=48,label='Fixed w = −1',zorder=5)
ax.set(xlabel='Matter density parameter Ωₘ',ylabel='Constant equation of state w')
ax.legend(frameon=False,loc='lower left')
ax.set_title('Pantheon+   /   Joint 68% and 95% likelihood regions',loc='left',pad=14)
fig.tight_layout()
fig.savefig(root/'wcdm.png',dpi=180)

