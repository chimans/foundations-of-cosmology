"""Model predictions only. Run python distances.py with requirements.txt installed."""
from pathlib import Path
import numpy as np
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out = Path(__file__).resolve().parent
DH = 299792.458/70
def distance(z,m,l):
    k = 1-m-l
    def invE(x):
        return 1/np.sqrt(m*(1+x)**3+k*(1+x)**2+l)
    u = quad(invE,0,z,epsabs=1e-12,epsrel=1e-12)[0]
    if abs(k)<1e-12:
        transverse = u
    elif k>0:
        transverse = np.sinh(np.sqrt(k)*u)/np.sqrt(k)
    else:
        transverse = np.sin(np.sqrt(-k)*u)/np.sqrt(-k)
    return DH*(1+z)*transverse

def main():
    z = np.arange(1,201)/100
    models = [(0.3,0.7),(0.3,0),(1,0)]
    a,b,c = [np.array([distance(x,*p) for x in z]) for p in models]
    bound = DH*(1+z)*np.log1p(z)
    mu = 5*np.log10(np.array([a,b,c]))+25
    d = mu[0]-mu[1]
    flux = (b/a)**2
    eds = 2*DH*(1+z-np.sqrt(1+z))
    q0 = .15
    mattig = DH*(q0*z+(q0-1)*(np.sqrt(1+2*q0*z)-1))/q0**2
    e1,e2 = max(abs(c/eds-1)),max(abs(b/mattig-1))
    assert max(e1,e2)<1e-10
    np.testing.assert_allclose(10**(-.4*d),flux,rtol=1e-12)
    for p in models:
        assert abs(distance(1e-7,*p)/(DH*1e-7)-1)<1e-6
    assert np.all(c<bound) and a[49]>bound[49]
    np.savetxt(out/'distances.csv',np.c_[z,a,b,c,bound,mu.T,d,flux],delimiter=',',
        header='z,DL_A_Mpc,DL_B_Mpc,DL_C_Mpc,flat_coasting_Mpc,mu_A,mu_B,mu_C,delta_mu_AB_mag,flux_A_over_B',comments='')
    print('Maximum relative differences vs EdS and Mattig:',e1,e2)
    for i in [9,49,99,149,199]:
        print(f'| {z[i]:.2f} | {a[i]:.2f} | {b[i]:.2f} | {c[i]:.2f} | {d[i]:.4f} | {100*(1-flux[i]):.2f}% |')
    print(a[49]/b[49],bound[49])
    fig,(ax,bx)=plt.subplots(2,1,figsize=(9,7),sharex=True)
    fig.subplots_adjust(left=.13,right=.95,top=.86,bottom=.1,hspace=.22)
    fig.text(.13,.94,'One redshift, different predicted distances',fontsize=18,weight='bold',color='#142f4b')
    fig.text(.13,.89,'Model predictions    /    H₀ = 70 km/s/Mpc    /    Equal intrinsic luminosities',fontsize=11)
    for y,name,col,ls in [(a,'A   Flat, with Λ','#146297','-'),(b,'B   Open, no Λ','#c6511c','--'),(c,'C   Flat, matter only','#478274',':')]:
        ax.plot(z,y/1000,label=name,color=col,lw=2.6,ls=ls)
    ax.legend(frameon=False)
    ax.set_ylabel('Luminosity distance (Gpc)')
    bx.plot(z,d,color='#146297',lw=2.6)
    bx.scatter(.5,d[49],color='#c6511c',zorder=4)
    bx.annotate(f'z = 0.5     Δμ = {d[49]:.3f} mag',(.5,d[49]),(.82,.09),arrowprops={'arrowstyle':'->'})
    bx.set_ylabel('A minus B (mag)')
    bx.set_xlabel('Redshift z')
    for axis in (ax,bx):
        axis.set_xlim(0,2)
        axis.set_ylim(bottom=0)
        axis.grid(alpha=.22)
        axis.spines[['right','top']].set_visible(False)
    fig.savefig(out/'distances.png',dpi=180)

if __name__=='__main__':
    main()
