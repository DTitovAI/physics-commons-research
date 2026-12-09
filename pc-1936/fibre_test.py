"""Finite Fourier checks of (1)-(4); the analytic proof covers the full space."""
import itertools
import numpy as np

T = np.array([[0,1,1],[1,0,1],[1,1,0]])
GRID = 32
coords = np.indices((GRID,)*3) * (2*np.pi/GRID)
x,y,z=coords
w = (0.9*np.cos(x)+0.8*np.sin(2*y+z)+0.6*np.cos(x-z)>0.28).astype(float)
K=2.4
eps = 1+(K-1)*w
weight = np.fft.fftn(w)/w.size
inverse = np.fft.fftn(1/eps)/w.size
modes = np.array(list(itertools.product(range(-3,4),repeat=3)))


def fibre(k, index):
    wave = (modes+k)@T
    radii2 = (wave*wave).sum(axis=1)
    assert radii2.min()>0
    unit = wave/np.sqrt(radii2)[:,None]
    # Two orthogonal transverse vectors at each Fourier frequency.
    trial = np.eye(3)[np.argmin(np.abs(unit),axis=1)]
    u = np.cross(unit,trial)
    u /= np.linalg.norm(u,axis=1)[:,None]
    v = np.cross(unit,u)
    pol = np.stack([u,v],axis=1)
    vectors = pol.reshape(-1,3)
    curls = np.cross(np.repeat(wave,2,axis=0),vectors)
    repeated = np.repeat(modes,2,axis=0)
    diffs = (repeated[:,None,:]-repeated[None,:,:])%GRID
    idx = tuple(diffs[:,:,i] for i in range(3))
    freq = np.repeat(radii2,2)
    ref = np.sort(freq)[index-1]
    assert ref<12
    mat = inverse[idx]*(curls@curls.T)
    eig = np.linalg.eigvalsh(mat)[index-1]
    middle = (freq>=ref-1e-12)&(freq<=2*ref+1e-12)
    lower = freq<=ref+1e-12
    gram = weight[idx]*(vectors@vectors.T)
    alpha = 1-np.linalg.eigvalsh(gram[np.ix_(middle,middle)])[-1]
    beta = np.linalg.eigvalsh(gram[np.ix_(lower,lower)])[0]
    assert ref/(K-(K-1)*alpha/2) <= eig+1e-9
    assert eig <= ref*(1-(1-1/K)*beta)+1e-9
    print(f'index={index} empty squared={ref:.8f} projected squared={eig:.8f} '
          f'alpha={alpha:.7f} beta={beta:.7f}')
    return ref,eig,alpha,beta


if __name__=='__main__':
    lower=fibre(np.array([.125,.25,-.375]),136)
    upper=fibre(np.array([.1875,-.0625,.375]),137)
    observed=(upper[1]/lower[1])*(lower[0]/upper[0])
    assert observed <= K-(K-1)*max(lower[2]/2,upper[3])+1e-9
