"""Reproduce the sharp interpolation examples and the fixed-calibration DESI DR2 test.

Supply --data-dir containing the two release files, or let the script download them.
Dependencies: NumPy and SciPy. No posterior samples or optimizer seeds are needed.
"""
import argparse
import hashlib
import json
import math
import urllib.request
from pathlib import Path
from statistics import NormalDist

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


REV = "bb0c1c9009dc76d1391300e169e8df38fd1096db"
URL = f"https://raw.githubusercontent.com/CobayaSampler/bao_data/{REV}/desi_bao_dr2/"
FILES = {
    "mean": "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
    "cov": "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509",
}
HSTAR, C, WM, WR, RD = 100.0, 299792.458, 0.143, 0.0000418, 147.09


def read_release(folder):
    paths = {}
    for key, digest in FILES.items():
        name = f"desi_gaussian_bao_ALL_GCcomb_{key}.txt"
        if folder is None:
            with urllib.request.urlopen(URL + name, timeout=30) as stream:
                content = stream.read()
        else:
            content = (folder / name).read_bytes()
        assert hashlib.sha256(content).hexdigest() == digest
        paths[key] = content.decode("ascii").splitlines()
    rows = [s.split() for s in paths["mean"] if s.strip() and not s.startswith("#")]
    cov = np.loadtxt(paths["cov"])
    assert cov.shape == (len(rows), len(rows)) and np.allclose(cov, cov.T)
    np.linalg.cholesky(cov)
    return [(float(z), kind[:2]) for z, _, kind in rows], np.array([float(y) for _, y, _ in rows]), cov


def background(z, wm=WM, wr=WR):
    return wm * (1 + z)**3 + wr * (1 + z)**4


def integral(left, right, f, points=()):
    return quad(f, left, right, epsabs=1e-12, epsrel=1e-12,
                points=[x for x in points if left < x < right])[0]


def observables(rows, x, rd=RD, wm=WM, points=()):
    def radial(z):
        return C / (HSTAR * rd * math.sqrt(background(z, wm) + x(z)))
    answers = []
    for z, kind in rows:
        if kind == "DH":
            answers.append(radial(z))
        else:
            dm = integral(0, z, radial, points)
            assert kind in ("DM", "DV")
            answers.append(dm if kind == "DM" else (z * dm**2 * radial(z))**(1/3))
    return np.array(answers)


def central_nodes(rows, y, anchor):
    by_point = dict(zip(rows, y))
    sequence = [("anchor", 0.0, (anchor/HSTAR)**2 - background(0))]
    prev_z, prev_dm = 0.0, 0.0
    for z in sorted({zi for zi, k in rows if k == "DM"}):
        dm = by_point[(z, "DM")]
        measured = (dm - prev_dm) * RD * HSTAR / C
        def residual(x):
            return integral(prev_z, z, lambda v: 1/math.sqrt(background(v) + x)) - measured
        # The increasing matter term admits some negative floors; the theorem is
        # applied only if every resulting constant is positive (checked below).
        floor = brentq(residual, -0.9999 * background(prev_z), 8, xtol=1e-14)
        sequence.append(("bin", z, floor))
        radius = (C / (HSTAR * RD * by_point[(z, "DH")]))**2 - background(z)
        sequence.append(("radial", z, radius))
        prev_z, prev_dm = z, dm
    return sequence


def variation(seq):
    seq = np.array(seq)
    return float(max(np.maximum.accumulate(seq) - seq)), float(np.maximum(-np.diff(seq), 0).sum())


def smooth_step(u):
    if u <= 0:
        return 0.0
    if u >= 1:
        return 1.0
    a, b = -1/u, -1/(1-u)
    return 1/(1+math.exp(min(709, b-a)))


def check_interpolant(nodes, rows, y, fraction, positive=True):
    """Construct monotone smooth boundary layers, fit the exact integral in each bin."""
    values = [nodes[0][2]]
    maximum_error = 0.0
    pos = dict(zip(rows, y))
    for i in range(1, len(nodes), 2):
        _, left, xleft = nodes[i-1]
        _, right, effective = nodes[i]
        xright = nodes[i+1][2]
        desired = (pos[(right, "DM")] - pos.get((left, "DM"), 0)) * RD * HSTAR / C
        d = fraction * (right-left)
        def predicted(k):
            def inv(z):
                if z < left+d:
                    x = xleft + (k-xleft)*smooth_step((z-left)/d)
                elif z > right-d:
                    x = k + (xright-k)*smooth_step((z-right+d)/d)
                else:
                    x = k
                return 1/math.sqrt(background(z) + x)
            return integral(left, right, inv, [left+d, right-d])
        lower = 0 if positive else -0.95*background(left)
        k = brentq(lambda v: predicted(v)-desired, lower, max(2, 2*effective), xtol=1e-14)
        maximum_error = max(maximum_error, abs(predicted(k)-desired) * C / (RD*HSTAR))
        values.extend([k, xright])
    return {"boundary_fraction":fraction, "drawdown_and_downward_variation":variation(values),
            "maximum_bin_distance_error_in_rulers":maximum_error}


def analyze(rows, y, cov):
    anchor = 73.04
    nodes = central_nodes(rows, y, anchor)
    # For all strictly positive bin levels and endpoints the regular positive-history
    # theorem applies. A negative level in a later release must not be discarded.
    positive_prefix = 1
    for i in range(1, len(nodes), 2):
        if min(nodes[i][2], nodes[i+1][2]) <= 0:
            break
        positive_prefix = i+2
    assert positive_prefix >= 3
    used = nodes[:positive_prefix]
    reference = 0.7**2 - background(0)
    def constant(x, rd=RD, wm=WM):
        return observables(rows, lambda _: x, rd, wm)
    eps = 1e-5
    direction = (constant(reference-eps)-constant(reference+eps))/(2*eps)
    # This likelihood has negative DM-DH covariance and isolated tracer blocks.
    # All covariance-optimal weights for the fiducial direction are nonnegative.
    w = np.linalg.solve(cov, direction)
    assert np.min(w) > 0
    w /= math.sqrt(w @ cov @ w)
    assert abs(w @ cov @ w-1) < 1e-12
    def test(rd=RD, wm=WM, alpha=0.05):
        critical = NormalDist().inv_cdf(1-alpha)
        def score(h):
            cap = constant((h/HSTAR)**2-background(0, wm), rd, wm)
            return float(w @ (y-cap))
        h = brentq(lambda value: score(value)-critical, 50, 90)
        return {"ceiling_km_s_Mpc":h, "constant_score_at_73_04":score(anchor),
                "fixed_anchor_drawdown_lower":max(0, (anchor**2-h**2)/HSTAR**2)}
    def ramp_score(slope, drawdown, h=anchor):
        x0 = (h/HSTAR)**2-background(0)
        cut = min(drawdown,x0)
        cap = observables(rows, lambda z: x0-min(slope*z,cut),
                          points=[cut/slope] if slope > 0 else ())
        return float(w @ (y-cap))
    threshold = NormalDist().inv_cdf(.95)
    slope_bound = brentq(lambda s: ramp_score(s, 1)-threshold, 0, 50)
    curve = []
    for slope in (.25, .5, 1., 2., 5.):
        if ramp_score(slope, 1) > threshold:
            curve.append([slope, None])
        else:
            curve.append([slope, brentq(lambda d: ramp_score(slope,d)-threshold, 0, .5)])
    central_test = test()
    anchor_lower = anchor-NormalDist().inv_cdf(.975)*1.04
    ceiling975 = test(alpha=.025)["ceiling_km_s_Mpc"]
    interval_check = test(rd=145, wm=.140)
    def ruler_ceiling(h,wm,alpha):
        predicted = constant((h/HSTAR)**2-background(0,wm), RD, wm)
        observed_lower = w@y-NormalDist().inv_cdf(1-alpha)
        value = RD*(w@predicted)/observed_lower
        assert abs(w@(y-constant((h/HSTAR)**2-background(0,wm),value,wm))
                   - NormalDist().inv_cdf(1-alpha))<1e-9
        return float(value)
    redshifts = sorted({z for z,_ in rows})
    deletion = []
    for omitted in redshifts:
        keep = np.array([z!=omitted for z,_ in rows])
        marginal = cov[np.ix_(keep,keep)]
        weights = np.linalg.solve(marginal,direction[keep])
        assert np.min(weights)>0
        weights /= math.sqrt(weights@marginal@weights)
        def omitted_ceiling(alpha):
            critical = NormalDist().inv_cdf(1-alpha)
            def equation(h):
                cap = constant((h/HSTAR)**2-background(0))
                return weights@(y[keep]-cap[keep])-critical
            return brentq(equation,50,90)
        deletion.append([omitted,omitted_ceiling(.05),omitted_ceiling(.05/len(redshifts))])
    # Independently compute the envelope at the inferred floor by 80-node Gaussian
    # quadrature, then replay the correlated Gaussian boundary experiment.
    g_nodes,g_weights = np.polynomial.legendre.leggauss(80)
    h = central_test["ceiling_km_s_Mpc"]
    floor = (h/HSTAR)**2-background(0)
    def direct(z):
        return C/(HSTAR*RD*np.sqrt(background(z)+floor))
    cap = []
    for z,kind in rows:
        dm = z/2 * (g_weights @ direct(z*(1+g_nodes)/2))
        cap.append({"DH":direct(z),"DM":dm,"DV":(z*direct(z)*dm**2)**(1/3)}[kind])
    assert abs(w @ (y-cap)-threshold)<1e-9
    rng = np.random.default_rng(1182026)
    deviates = rng.standard_normal((50000,len(rows))) @ np.linalg.cholesky(cov).T
    boundary_rate = np.mean(deviates@w > threshold)
    assert abs(boundary_rate-.05)<.004
    return {"calibration":{"Hstar":HSTAR,"rd_Mpc":RD,"omega_m":WM,"omega_r":WR},
            "all_anisotropic_central_nodes":nodes, "positive_prefix_last_z":used[-1][1],
            "central_drawdown_and_downward_variation":variation([r[2] for r in used]),
            "central_smooth_reconstructions":[check_interpolant(used,rows,y,f) for f in (.04,.004,.0004)],
            "signed_full_central_extrema":variation([r[2] for r in nodes]),
            "signed_full_smooth_reconstructions":[check_interpolant(nodes,rows,y,f,False) for f in (.004,.0004)],
            "number_gaussian_observables":len(y), "weights_unit_variance":w.tolist(),
            "pointwise_95_fixed_calibrations":central_test,
            "anchor_only_change_to_67_4_lower":max(0,(67.4**2-central_test["ceiling_km_s_Mpc"]**2)/HSTAR**2),
            "95_uniform_over_rd145_to149_wm140_to146":interval_check,
            "nondecreasing_x_rd_upper_Mpc":{"H0_73_04_fixed_95":ruler_ceiling(anchor,WM,.05),
                "H0_73_04_1_04_Gaussian_joint_95":ruler_ceiling(anchor_lower,WM,.025)},
            "omitted_redshift_95_ceiling_and_Bonferroni_ceiling":deletion,
            "one_arbitrary_fixed_corrupt_block_95_ceiling":max(v[1] for v in deletion),
            "one_data_selected_corrupt_block_95_ceiling":max(v[2] for v in deletion),
            "joint_95_Bonferroni_fixed_rd_wm":{"H0_lower":anchor_lower,"equivalent_H_ceiling":ceiling975,
                "drawdown_lower":max(0,(anchor_lower**2-ceiling975**2)/HSTAR**2)},
            "fixed_anchor_95_minimum_maximum_negative_slope":slope_bound,
            "gaussian_boundary_rejection_rate_in_50000_mocks":float(boundary_rate),
            "fixed_anchor_95_minimum_drawdown_by_maximum_slope":curve}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path)
    args = parser.parse_args()
    print(json.dumps(analyze(*read_release(args.data_dir)), indent=2))
