"""Flat matter + Lambda universe. Run with python acceleration.py."""
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out = Path(__file__).resolve().parent
M, L, H0 = 0.3, 0.7, 70.0
# Hubble time in Gyr, using a Julian year.
T = 3.0856775814913673e19 / H0 / (365.25*86400*1e9)

def rhs(t, y):
    a, v = y
    return v, L*a - M/(2*a*a)

def zero_q(t, y):
    a, v = y
    return -a*rhs(t,y)[1]/v**2

def integrate(tol):
    sol = solve_ivp(rhs, (0, -11/T), [1., 1.], method='DOP853',
                    events=zero_q, dense_output=True, rtol=tol, atol=tol/100)
    if not sol.success or len(sol.t_events[0]) != 1:
        raise RuntimeError(sol.message)
    return sol, sol.t_events[0][0], sol.y_events[0][0,0]

coarse, tc, ac = integrate(1e-6)
sol, tr, ar = integrate(1e-12)
exact = (M/(2*L))**(1/3)
def age(a):
    return 2*T/(3*np.sqrt(L))*np.arcsinh(np.sqrt(L/M)*a**1.5)
lookback = age(1)-age(exact)
t = np.linspace(-11/T, 0, 1101)
a,v = sol.sol(t)
h = v/a
acc = rhs(t,(a,v))[1]
q = -a*acc/v**2
residual = np.max(abs(h**2/(M/a**3+L)-1))
# a at the event is constrained by the event function itself.
# Compare the time and entire trajectory to independent analytical values.
a_ref = (M/L)**(1/3)*np.sinh(1.5*np.sqrt(L)*(t+age(1)/T))**(2/3)
error = np.max(abs(a-a_ref))
assert np.all(v>0) and np.all(a>0)
assert zero_q(tr-.001,sol.sol(tr-.001))>0>zero_q(tr+.001,sol.sol(tr+.001))
assert abs(q[-1]+.55)<1e-12 and abs(ar-exact)<1e-10
assert abs(tr*T+lookback)<1e-8 and residual<1e-9 and error<1e-9
report = f"""a_transition = {ar:.12f}
z_transition = {1/ar-1:.12f}
absolute z error = {abs(1/ar-1/exact):.3e}
lookback (Gyr), numerical = {-tr*T:.12f}
lookback (Gyr), analytic = {lookback:.12f}
absolute time error (Gyr), coarse = {abs(tc*T+lookback):.3e}
absolute time error (Gyr), fine = {abs(tr*T+lookback):.3e}
maximum absolute scale factor error = {error:.3e}
maximum relative Friedmann residual = {residual:.3e}
q today = {q[-1]:.3f}"""
print(report)
(out/'checks.txt').write_text(report+'\n')
np.savetxt(out/'history.csv',np.c_[t*T,a,1/a-1,H0*h,acc,q],delimiter=',',
           header='time_relative_to_today_Gyr,a,z,H_km_s_Mpc,addot_over_H0_squared,q',comments='')
fig,axes=plt.subplots(3,1,figsize=(9,8),sharex=True)
fig.subplots_adjust(top=.86,left=.12,right=.96,bottom=.10,hspace=.48)
fig.text(.12,.95,'When did expansion start accelerating?',fontsize=19,weight='bold',color='#152b46')
fig.text(.12,.902,f'Flat matter + vacuum model     /     Transition {-tr*T:.3f} billion years ago     /     z = {1/ar-1:.4f}',fontsize=11)
for ax,y,title in zip(axes,[a,h*H0,acc],['Scale factor  a','Hubble parameter  H  (km/s/Mpc)','Acceleration  ä / H₀²']):
    ax.set_title(title,loc='left',size=11,weight='bold')
    ax.axvspan(tr*T,0,color='#e1f4ef')
    ax.axvline(tr*T,color='#aa5018',ls='--')
    ax.plot(t*T,y,lw=2.6,color='#155785')
    ax.set_xlim(-11,0)
    ax.grid(axis='y',alpha=.25)
    ax.spines[['top','right']].set_visible(False)
axes[2].axhline(0,color='#354650',lw=.9)
axes[2].scatter(tr*T,0,color='#aa5018',zorder=4)
axes[2].set_xlabel('Time relative to today (Gyr)     •     0 = today')
fig.savefig(out/'expansion.png',dpi=180)
