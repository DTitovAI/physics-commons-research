"""Cross-check the finite noisy-parity theorem by independent matrix and interval calculations."""
import itertools
import json
from fractions import Fraction
from math import comb
from pathlib import Path

import numpy as np
from flint import arb, ctx, fmpq
from scipy.linalg import eigh


def positive_root(matrix):
    vals, vectors = eigh(matrix)
    if vals.min() < -1e-12:
        raise ValueError("nonpositive density")
    return (vectors * np.sqrt(np.maximum(vals, 0))) @ vectors.T


def matrices(bit_errors, phase_errors):
    n = len(bit_errors)
    words = np.array(list(itertools.product([0, 1], repeat=n)))
    probabilities = np.prod(np.where(words, phase_errors, 1-phase_errors), axis=1)
    walsh = (-1.0)**(words @ words.T)
    states = np.sqrt(probabilities)[:, None] * walsh
    flip = words[:, None, :] != words[None, :, :]
    bsc = np.prod(np.where(flip, bit_errors, 1-bit_errors), axis=2)
    return words, probabilities, walsh, states, bsc


def expected_coefficients(words, weights, walsh, bit_errors, phase_errors):
    a = 1-2*bit_errors
    b = 2*np.sqrt(phase_errors*(1-phase_errors))
    h = np.log((1-phase_errors)/phase_errors)/4
    signs = 1-2*words
    eve, bob = [], []
    for mask in words.astype(bool):
        coefficient = np.prod(b[mask]) * np.mean(1/np.cosh(signs[:,mask] @ h[mask])**2)
        if coefficient + 1e-13 < np.prod(2*b[mask]**2/(1+b[mask])):
            raise ValueError("Fourier product inequality")
        eve.append(coefficient)
        bob.append(np.prod(a[mask]**2))
    fourier = walsh @ weights / len(words)
    return np.dot(fourier**2, bob), np.dot(fourier**2, eve), np.array(eve)


def matrix_checks():
    quadratic_error = parity_error = 0.
    quadratics = parities = 0
    rng = np.random.default_rng(9373)
    for n in range(1, 7):
        bit_errors = rng.uniform(.07,.23,n)
        phase_errors = rng.uniform(.06,.27,n)
        words, probabilities, walsh, states, bsc = matrices(bit_errors,phase_errors)
        for _ in range(4):
            f = rng.uniform(-1,1,len(words))
            f -= f.mean()
            bob, eve, coefficients = expected_coefficients(words,f,walsh,bit_errors,phase_errors)
            direct_bob = np.mean((bsc @ f)**2)
            delta = (states * f) @ states.T / len(words)
            roots = np.sqrt(probabilities)
            direct_eve = 4*np.sum((delta/(roots[:,None]+roots[None,:]))**2)
            quadratic_error = max(quadratic_error, abs(bob-direct_bob), abs(eve-direct_eve))
            quadratics += 1
        for mask in sorted(set([1, len(words)//2, len(words)-1])):
            for t in [.06,.43,.9,.999]:
                plus = (states * (1+t*walsh[mask])) @ states.T / len(words)
                minus = (states * (1-t*walsh[mask])) @ states.T / len(words)
                direct = np.sum(positive_root(plus)*positive_root(minus))
                block = 0.
                for i,u in enumerate(probabilities):
                    j = i ^ mask
                    if i >= j:
                        continue
                    v = probabilities[j]
                    beta = 2*np.sqrt(u*v)/(u+v)
                    block += (u+v)*(1-beta**2*t**2/(1+beta*np.sqrt(1-t*t)))
                if block > np.sqrt(1-coefficients[mask]*t*t)+1e-13:
                    raise ValueError("finite parity upper bound")
                parity_error = max(parity_error, abs(direct-block))
                parities += 1
    if max(quadratic_error, parity_error) > 2e-12:
        raise ArithmeticError("dense and analytic results disagree")
    return {'arbitrary_tangent_pairs':quadratics,'finite_parity_matrix_pairs':parities,
            'largest_quadratic_error':quadratic_error,'largest_parity_error':parity_error}


def real(s):
    v = Fraction(s)
    return arb(fmpq(v.numerator,v.denominator))


def scalar_bounds():
    ctx.prec = 256
    lo, hi = '0.13115101070766','0.13115101070767'
    def margin(q):
        q = real(q)
        b = 2*(q*(1-q)).sqrt()
        return (1-2*q)**2-2*b*b/(1+b)
    if not margin(lo) > 0 or not margin(hi) < 0:
        raise ArithmeticError("threshold bracket")
    cases = 0
    for value in ['0.13116','.134','.14','.2']:
        q = real(value)
        b = 2*(q*(1-q)).sqrt()
        h = ((1-q)/q).log()/4
        for k in [1,2,3,4,8,16,32,64,128]:
            e = b**k * sum(arb(comb(k,j))/((k-2*j)*h).cosh()**2 for j in range(k+1)) / 2**k
            if not e > (1-2*q)**(2*k):
                raise ArithmeticError("parity coefficient ordering")
            cases += 1
    return {'cubic_threshold_bracket': [lo,hi], 'interval_sign_checks':cases,
            'maximum_checked_parity_weight':128}


if __name__ == '__main__':
    print(json.dumps({'dense_matrix_checks':matrix_checks(),'interval_checks':scalar_bounds()}, indent=2))
