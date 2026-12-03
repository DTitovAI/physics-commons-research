"""Check the Maxwell window certificate independently. Uses NumPy and SciPy."""
import json
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.special import spherical_jn


def ball_check():
    radial_norm = quad(lambda r: r*r*spherical_jn(0,np.pi*r)**2,0,1)[0]
    grad_norm = quad(lambda r: r*r*(np.pi*spherical_jn(0,np.pi*r,derivative=True))**2,0,1)[0]
    assert abs(grad_norm/radial_norm-np.pi**2)<1e-11
    e0,e1,R,omega,delta = 1.,12.,100.,1.,.1
    contrast=e1-e0
    rconst=4*np.pi**2/(3*R**2)
    ucrit=(2*e0*delta**2-rconst)/(omega**2*contrast**2/e1-delta**2*contrast)
    u=.0005
    residual2=(omega**2*contrast**2*u/e1+rconst)/(2*e0+contrast*u)
    return {"ball_gradient_quotient_R_1":grad_norm/radial_norm,"example_gap_half_width":delta,
            "necessary_weighted_filling":ucrit,"upper_residual_squared_at_u_0.0005":residual2,
            "IDS_lower_coefficient_times_window_probability":2/(2*R)**3*(1-residual2/delta**2)}


def vector_check():
    N=28
    grid=2*np.pi*np.arange(N)/N
    x,y,z=np.meshgrid(grid,grid,grid,indexing="ij")
    coords=[x,y,z]
    eps=1+.17*np.sin(x+z)+.08*np.cos(2*y)
    f=1+.3*np.cos(x-2*z)+.27*np.sin(2*y+z)
    freq=np.fft.fftfreq(N,1/N)
    momenta=np.stack(np.meshgrid(freq,freq,freq,indexing="ij"),axis=-1)
    def curl(field):
        fh=np.fft.fftn(field,axes=(0,1,2))
        return np.fft.ifftn(1j*np.cross(momenta,fh),axes=(0,1,2))
    df=np.stack((-.3*np.sin(x-2*z),.54*np.cos(2*y+z),
                 .6*np.sin(x-2*z)+.27*np.cos(2*y+z)),axis=-1)
    omega=3.
    norm=np.mean((eps+1)*f*f)
    values=[]
    discrepancies=[]
    for axis in range(3):
        for rotation in range(2):
            e=np.eye(3)[(axis+1+rotation)%3]
            h=np.cross(np.eye(3)[axis],e)
            p=f*np.exp(1j*omega*coords[axis])
            E=p[...,None]*e; H=p[...,None]*h
            rE=1j*curl(H)/eps[...,None]-omega*E
            rH=-1j*curl(E)-omega*H
            direct=np.mean(eps*np.sum(abs(rE)**2,axis=-1)+np.sum(abs(rH)**2,axis=-1))/norm
            predicted=np.mean(omega**2*(eps-1)**2/eps*f**2
                         +np.sum(np.cross(df,h)**2,axis=-1)/eps+np.sum(np.cross(df,e)**2,axis=-1))/norm
            discrepancies.append(abs(direct-predicted));values.append(direct)
    scalar=np.mean(omega**2*(eps-1)**2/eps*f**2+(2/3)*(1+1/eps)*np.sum(df**2,axis=-1))/norm
    assert max(discrepancies)<3e-12 and abs(np.mean(values)-scalar)<3e-12
    return {"maximum_error_six_vector_residuals":float(max(discrepancies)),
            "direction_averaged_residual_squared":float(scalar)}


def spectral_check():
    N=81
    z=2*np.pi*np.arange(N)/N
    eps=1+.15*np.cos(2*z)+.1*np.sin(z)
    P=np.fft.ifft(np.fft.fftfreq(N,1/N)[:,None]*np.fft.fft(np.eye(N),axis=0),axis=0)
    A=np.diag(1/np.sqrt(eps))@P
    M=np.block([[np.zeros_like(A),A],[A.conj().T,np.zeros_like(A)]])
    w,U=eigh(M)
    omega,delta=18.,4.
    p=(1+.4*np.cos(z))*np.exp(1j*omega*z)
    vec=np.r_[np.sqrt(eps)*p,p];vec/=np.linalg.norm(vec)
    residual2=np.linalg.norm(M@vec-omega*vec)**2
    mass=float(np.sum(abs(U[:,abs(w-omega)<delta].conj().T@vec)**2))
    lower=1-residual2/delta**2
    assert 0<lower<=mass+1e-12<=1+2e-12
    return {"layered_transverse_box_projected_weight":mass,"lower_bound":float(lower)}


if __name__=="__main__":
    print(json.dumps({"radial":ball_check(),"vector":vector_check(),"spectral":spectral_check()},indent=2))
