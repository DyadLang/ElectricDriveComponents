"""Reference data for the PMSM test, made with motulator 0.31.0 (MIT licence).

https://github.com/Aalto-Electric-Drives/motulator
Motor: the 2.2 kW interior-magnet motor of its examples. Constant d/q voltage at 100 rad/s,
starting from zero current. Usage: python pmsm_voltage_step.py pmsm_voltage_step.csv
"""
import sys,numpy as np
from scipy.integrate import solve_ivp
from motulator.drive import model
par=model.SynchronousMachinePars(n_p=3,R_s=3.6,L_d=0.036,L_q=0.051,psi_f=0.545)
m=model.SynchronousMachine(par); w=100.; u=complex(-150.,250.)
def f(t,x):
    m.state.psi_s_dq=complex(x[0],x[1]); m.state.theta_m=complex(x[2],0); m.inp.w_M=w
    m.inp.u_s_ab=u*np.exp(1j*x[2]); m.set_outputs(t); a,b=m.rhs(t); return [a.real,a.imag,np.real(b)]
T=np.linspace(0,.1,101); s=solve_ivp(f,(0,.1),[.545,0,0],t_eval=T,rtol=1e-11,atol=1e-12,method='DOP853')
with open(sys.argv[1],'w') as g:
    g.write('t,i_d,i_q,tau\n')
    for k in range(101):
        f(T[k],s.y[:,k]); i=m.out.i_s_dq; g.write(f'{T[k]:.4f},{i.real:.9f},{i.imag:.9f},{m.out.tau_M:.9f}\n')
