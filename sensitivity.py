"""Run python sensitivity.py from the repository with requirements.txt installed."""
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
stat=source('Pantheon+SH0ES_STATONLY.cov','bd0fef3f25150a3aee5100b3f35c895cbdf63235')
def run(raw,cut):
    sel=rows[:,1].astype(float)>cut
    z,hel,m=rows[sel,1:].astype(float).T
    N=len(z)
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
    assert abs(profile(lo)-profile(hi))<1e-6
    return N,len(set(rows[sel,0])),p,lo,hi,1.5*p-1,best.fun,profile(2/3)-best.fun

cuts=[.005,.01,.02,.03,.05,.1]
fig,ax=plt.subplots(figsize=(9,5))
with (root/'sensitivity.csv').open('w') as f:
    print('covariance,zmin,N,CID,Om,lower,upper,q0,chi2,delta_chi2_at_q0_zero',file=f)
    for name,file,dy,color in [('Full',cov,.10,'#105878'),('Statistical',stat,-.10,'#bf5222')]:
        raw=np.fromfile(file,sep=' ')
        results=[]
        for cut in cuts:
            r=run(raw,cut)
            if cut==.01 and name=='Full':
                assert abs(r[2]-.3315757656)<1e-6 and abs(r[-2]-1402.919128)<1e-4
            print(name,cut,*r,sep=',',file=f)
            results.append(r)
        p,lo,hi=np.array(results).T[2:5]
        ax.errorbar(p,np.arange(len(cuts))+dy,xerr=[p-lo,hi-p],fmt='o',capsize=4,lw=2,color=color,label=name)
ax.axvline(.3315757656,ls='--',color='gray',lw=1)
ax.set_yticks(range(len(cuts)),[f'z > {c:.3f}' for c in cuts])
ax.invert_yaxis()
ax.set_ylim(5.55,-.55)
ax.grid(axis='x',alpha=.2)
ax.spines[['top','right']].set_visible(False)
ax.set_xlabel('Matter density parameter Ωₘ   •   Δχ² = 1 intervals')
ax.set_title('Pantheon+   /   How stable is the matter density estimate?',loc='left',size=15,pad=34)
ax.legend(ncol=2,frameon=False,loc='lower left',bbox_to_anchor=(0,1))
fig.tight_layout()
fig.savefig(root/'sensitivity.png',dpi=180)

