"""Check correlated two-mode quantum averages by mixing finite oscillator density matrices."""
import json

import numpy as np
from scipy.linalg import eigh
from scipy.special import roots_hermitenorm

from verify_multimode import log_affinity, oscillator_variances, reconstruct


def sampled_state(q, mean, covariance, cutoff, order):
    # In both hypotheses the *same physical oscillator axes* are used.
    nodes, weights = roots_hermitenorm(order)
    weights /= np.sqrt(2*np.pi)
    u, v = np.meshgrid(nodes, nodes, indexing="ij")
    latent = mean[:, None] + np.linalg.cholesky(covariance) @ np.vstack((u.ravel(),v.ravel()))
    joint_weights = np.outer(weights,weights).ravel()
    annihilate = np.diag(np.sqrt(np.arange(1,cutoff)),1)
    eigs, vectors = eigh(1j*(annihilate.T-annihilate))
    coupling = 2*np.sqrt(q*(1-q))/np.sqrt(2*(1-2*q))
    thermal_ratio = q/(1-q)
    thermal = (1-thermal_ratio)*thermal_ratio**np.arange(cutoff)
    thermal /= thermal.sum()
    rotated_thermal = vectors.conj().T @ (thermal[:,None]*vectors)
    pieces = []
    for means in latent:
        # Form D(alpha) thermal D(alpha)^dagger in the fixed Fock basis.
        phase = np.exp(-1j*means[:,None]*coupling/np.sqrt(2)*eigs)
        middles = phase[:,:,None] * rotated_thermal * phase[:,None,:].conj()
        batch = vectors @ middles @ vectors.conj().T
        assert np.max(abs(batch.imag)) < 1e-11
        pieces.append(batch.real.reshape(len(means),cutoff**2))
    mixture = pieces[0].T @ (joint_weights[:,None]*pieces[1])
    matrix = mixture.reshape((cutoff,)*4).transpose(0,2,1,3).reshape(cutoff**2,cutoff**2)
    assert abs(matrix.trace()-1) < 1e-12
    return matrix


def positive_root(matrix):
    vals, vecs = eigh(matrix)
    assert vals.min() > -1e-12
    return reconstruct(vecs,np.sqrt(np.maximum(0,vals)))


def gaussian_prediction(q, means, covariances):
    pos, mom = [], []
    for matrix in covariances:
        vals, vecs = np.linalg.eigh(matrix)
        p, k = oscillator_variances(vals,q)
        pos.append(reconstruct(vecs,p))
        mom.append(reconstruct(vecs,k))
    return np.exp(log_affinity(*pos,means[0]-means[1])+log_affinity(*mom,np.zeros(2)))


def compare():
    covariances = [np.array([[.36,.12],[.12,.11]]),np.array([[.13,-.035],[-.035,.29]])]
    assert np.linalg.norm(covariances[0] @ covariances[1] - covariances[1] @ covariances[0]) > .01
    means = [np.array([.5,-.35]),np.array([-.25,.4])]
    results = []
    for q in (.11,.133975,.16):
        formula = gaussian_prediction(q,means,covariances)
        for cutoff,order,tolerance in [(12,12,2e-6),(18,18,2e-8)]:
            roots = [positive_root(sampled_state(q,mu,v,cutoff,order)) for mu,v in zip(means,covariances)]
            computed = np.sum(roots[0]*roots[1])
            error = abs(computed-formula)
            if error >= tolerance:
                raise ArithmeticError((q,cutoff,order,error))
            results.append({"phase_error":q,"levels_per_mode":cutoff,"nodes_per_axis":order,
                            "absolute_difference_below":tolerance})
    return results


if __name__ == "__main__":
    print(json.dumps({"two_mode_quantum_density_comparisons":compare()},indent=2))
