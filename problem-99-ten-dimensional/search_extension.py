"""Search the two parity spaces for a strictly positive equal-marginal extension."""
import argparse

import numpy as np
from scipy import linalg

from forward_core import core

N = 10
CERTIFICATE_MARGIN = 2.**-21


def symmetric(matrix):
    return (matrix + matrix.T) * .5


def eigenvectors(matrix):
    return linalg.eigh(symmetric(matrix), driver="evd")


def balance(choi, iterations):
    # Apply the same invertible change on all systems. Keep its inverse for the trace.
    transform = np.eye(N)
    target = choi.copy()
    for _ in range(iterations):
        reduced = np.einsum("iaja->ij", target.reshape((N,) * 4))
        eigs, basis = eigenvectors(reduced)
        step = (basis * (N * eigs)**(-.27)) @ basis.T
        two_site = np.kron(step, step)
        target = two_site @ target @ two_site.T
        trace = np.trace(target)
        target /= trace
        transform = (step @ transform) / trace**.25
    return transform, target


def swap_basis(sign):
    pairs = [(a, b) for a in range(N) for b in range(a, N) if a != b or sign == 1]
    columns = np.zeros((N*N, len(pairs)))
    for j, (a, b) in enumerate(pairs):
        if a == b:
            columns[a*N+b, j] = 1
        else:
            columns[a*N+b, j] = 1/np.sqrt(2)
            columns[b*N+a, j] = sign/np.sqrt(2)
    return np.kron(np.eye(N), columns)


def frames(iterations):
    raw = np.asarray(core(), dtype=float)
    transform, target = balance(raw / np.trace(raw), iterations)
    inverse = np.linalg.inv(transform)
    values, vectors = eigenvectors(target)
    assert values[20] > 1e-10 and np.max(np.abs(values[:20])) < 1e-11
    kernel, support = vectors[:, :20], vectors[:, 20:]
    spaces, fields = [], []
    for sign in (1, -1):
        parity = swap_basis(sign)
        constraints = np.kron(kernel.T, np.eye(N)) @ parity
        _, singular, right = linalg.svd(constraints, full_matrices=True)
        rank = np.count_nonzero(singular > 1e-8)
        space = parity @ right[rank:].T
        field = np.einsum("qa,qbr->bar", support, space.reshape(N*N, N, -1), optimize=True)
        field = np.einsum("cb,bar->car", inverse, field, optimize=True)
        spaces.append(space)
        fields.append(np.ascontiguousarray(field))
    return transform, support, np.diag(values[20:]), spaces, fields


def marginal(blocks, fields):
    return symmetric(sum(np.sum((v @ x) @ v.transpose(0, 2, 1), axis=0)
                         for x, v in zip(blocks, fields)))


def adjoint(y, fields):
    return [symmetric(np.sum((v.transpose(0, 2, 1) @ y) @ v, axis=0)) for v in fields]


def marginal_gram(fields):
    dim = fields[0].shape[1]
    blocks = []
    for field in fields:
        stack = field.reshape(N*dim, -1)
        block = (stack @ stack.T).reshape(N, dim, N, dim)
        blocks.append(block.transpose(0, 2, 1, 3).reshape(N*N, dim*dim))
    full = np.vstack(blocks)
    tensor = (full.T @ full).reshape((dim,) * 4)
    i, j = np.triu_indices(dim)
    weights = np.where(i == j, 1., np.sqrt(2.))
    gram = np.empty((len(i), len(i)))
    for start in range(0, len(i), 32):
        rows = slice(start, start+32)
        a, b = i[rows, None], j[rows, None]
        direct = tensor[a, i[None, :], b, j[None, :]]
        exchanged = tensor[a, j[None, :], b, i[None, :]]
        gram[rows] = (direct + exchanged) * (.5 * weights[rows, None] * weights[None, :])
    return symmetric(gram), i, j, weights


def search(args):
    transform, support, target, spaces, fields = frames(args.balance)
    gram, i, j, weights = marginal_gram(fields)
    factor = linalg.cho_factor(gram)

    def lift(residual):
        packed = linalg.cho_solve(factor, residual[i, j] * weights)
        full = np.zeros_like(target)
        full[i, j] = full[j, i] = packed / weights
        return adjoint(full, fields)

    sample = symmetric(np.random.default_rng(99).normal(size=target.shape))
    explicit = marginal(adjoint(sample, fields), fields)
    assert np.max(np.abs(gram @ (sample[i, j]*weights) - explicit[i, j]*weights)) < 1e-8

    dual = lift(target)
    for iteration in range(args.steps + 1):
        correction = lift(target - marginal(dual, fields))
        affine = [symmetric(x + dx) for x, dx in zip(dual, correction)]
        if iteration % args.every == 0 or iteration == args.steps:
            minima = [linalg.eigvalsh(x, subset_by_index=[0, 0])[0] for x in affine]
            print(iteration, "block minima", *minima, flush=True)
            if min(minima) > 1.01 * CERTIFICATE_MARGIN:
                break
        # Douglas--Rachford reflection in the marginal equations and projection
        # onto the cone above args.floor in each parity.
        for k, block in enumerate(affine):
            eigs, basis = eigenvectors(2*block - dual[k])
            positive = (basis * np.maximum(eigs, args.floor)) @ basis.T
            dual[k] = symmetric(dual[k] + positive - block)

    np.savez(args.output, t=transform, sup=support, Uplus=spaces[0], Uminus=spaces[1],
             xplus=affine[0], xminus=affine[1], target=target)
    if args.certificate:
        if min(minima) <= CERTIFICATE_MARGIN:
            raise ValueError("Search did not find the required positive slack.")
        # LAPACK defines the selected triangular part of the output.
        factors = [np.tril(linalg.cholesky(x-CERTIFICATE_MARGIN*np.eye(len(x)), lower=True))
                   for x in affine]
        np.savez_compressed(args.certificate, rnum=np.rint(np.linalg.inv(transform)*2**40).astype(np.int64),
                            support=support, plus=spaces[0], minus=spaces[1],
                            cplus=factors[0], cminus=factors[1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--balance", type=int, default=5)
    parser.add_argument("--steps", type=int, default=160)
    parser.add_argument("--every", type=int, default=10)
    parser.add_argument("--floor", type=float, default=4e-6)
    parser.add_argument("--output", default="/tmp/pc99-proposal.npz")
    parser.add_argument("--certificate", help="Write proposed frames and positive block factors")
    args = parser.parse_args()
    if args.every < 1 or args.steps < 0 or args.balance < 0 or args.floor <= 0:
        parser.error("Require positive checking interval and floor, and nonnegative iteration counts.")
    search(args)
