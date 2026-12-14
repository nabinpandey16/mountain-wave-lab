"""Linear stationary 2-D Boussinesq mountain waves over a small sinusoidal ridge."""
from __future__ import annotations
import numpy as np
from scipy.integrate import solve_ivp

def vertical_m(k,N,U,hydrostatic=False):
    """Outgoing or decaying branch: real m>=0, imaginary m>=0."""
    if k<=0 or N<=0 or U<=0: raise ValueError("Require positive k,N,U")
    return np.sqrt(complex((N/U)**2-(0 if hydrostatic else k*k)))

def uniform(z,k,N,U,h,hydrostatic=False):
    """Exact complex vertical velocity amplitude with w(0)=i*k*U*h."""
    return 1j*k*U*h*np.exp(1j*vertical_m(k,N,U,hydrostatic)*np.asarray(z))

def layered(z,k,N_profile,U,h,rtol=1e-8,atol=1e-10,hydrostatic=False):
    """Shoot downward from an outgoing boundary in a uniform upper half-space.

    z is an increasing grid from surface to upper boundary in m. N_profile
    is a callable with N in s^-1; wind U is constant, m/s. Integrate the
    normalized complex amplitude and derivative; impose surface forcing last.
    """
    z=np.asarray(z)
    if z[0]!=0 or np.any(np.diff(z)<=0): raise ValueError("Expected increasing z from zero")
    m=vertical_m(k,N_profile(z[-1]),U,hydrostatic)
    def rhs(z,y):
        return [y[1],-((N_profile(z)/U)**2-(0 if hydrostatic else k*k))*y[0]]
    sol=solve_ivp(rhs,(z[-1],0),[1.+0j,1j*m],t_eval=z[::-1],rtol=rtol,atol=atol)
    if not sol.success: raise RuntimeError(sol.message)
    raw=sol.y[0,::-1]
    if abs(raw[0])<1e-12: raise ValueError("Near-resonant singularity")
    factor=(1j*k*U*h)/raw[0]
    return raw*factor,sol.y[1,::-1]*factor

def stability(z,lower=.014,upper=.008,center=3000.,width=500.):
    """Smooth idealized decrease in Brunt–Väisälä frequency with height."""
    return upper+(lower-upper)*(1-np.tanh((z-center)/width))/2
