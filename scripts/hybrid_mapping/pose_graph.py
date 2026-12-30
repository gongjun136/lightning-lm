"""Offline SE(3) graph in a local ENU tangent plane. Angles in radians."""
from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import spsolve
from scipy.spatial.transform import Rotation as Rot


def apply(r, v):
    return np.einsum('...ij,...j->...i', r, v)


def inv(r):
    return r.swapaxes(-2, -1)


def skew(v):
    out = np.zeros((len(v), 3, 3))
    out[:, 0, 1], out[:, 1, 2], out[:, 2, 0] = -v[:, 2], -v[:, 0], -v[:, 1]
    return out - inv(out)


@dataclass
class Edges:
    i: np.ndarray
    j: np.ndarray
    trans: np.ndarray
    rot: np.ndarray
    std: np.ndarray
    loop: np.ndarray
    gap: tuple = ()


@dataclass
class Anchors:
    i: np.ndarray
    antenna: np.ndarray
    body: np.ndarray
    # Component weights are inverse standard deviations. Zero removes a row.
    info_sqrt: np.ndarray
    imu_to_antenna: np.ndarray
    imu_from_body: np.ndarray

    def residual(self, p, r):
        pred = p[self.i] + apply(r[self.i], self.imu_to_antenna)
        angle = Rot.from_matrix(inv(self.body) @ r[self.i] @ self.imu_from_body).as_rotvec()
        return np.c_[pred - self.antenna, angle]


def so3_left_inverse(v):
    # Derivative of log(exp(delta) * exp(v)). Series avoids 0/0 near zero.
    t = np.linalg.norm(v, axis=1)[:, None, None]
    x = skew(v)
    a = np.maximum(t, 1e-4)
    b = np.where(t < 1e-4, 1 / 12 + t*t / 720, (1 - a / (2*np.tan(a/2))) / a**2)
    return np.eye(3) - 0.5*x + b*(x @ x)


def linearize(p, r, edges, obs):
    """Independent translation and left SO(3) increments in world axes."""
    i, j = edges.i, edges.j
    n, m, k = len(i), len(obs.i), len(p)
    delta = apply(r[i], edges.trans)
    phi = Rot.from_matrix(r[j] @ inv(edges.rot) @ inv(r[i])).as_rotvec()
    err = np.c_[p[j] - p[i] - delta, phi]
    ja = np.tile(-np.eye(6), (n, 1, 1))
    jb = -ja
    ja[:, :3, 3:] = skew(delta)
    jb[:, 3:, 3:] = so3_left_inverse(phi)
    ja[:, 3:, 3:] = -inv(jb[:, 3:, 3:])
    unary = obs.residual(p, r)
    jc = np.tile(np.eye(6), (m, 1, 1))
    jc[:, :3, 3:] = -skew(apply(r[obs.i], obs.imu_to_antenna))
    jc[:, 3:, 3:] = so3_left_inverse(unary[:, 3:]) @ inv(obs.body)
    # Huber IRLS per absolute component. A bad elevation must not erase XY.
    abs_w = obs.info_sqrt * np.sqrt(2.5 / np.maximum(2.5, np.abs(unary * obs.info_sqrt)))
    norm = np.linalg.norm(err / edges.std, axis=1)
    rel_w = np.where(edges.loop, np.sqrt(3.0 / np.maximum(norm, 3.0)), 1.0)[:, None] / edges.std
    residual = np.vstack((err * rel_w, unary * abs_w)).ravel()
    # At most two 6x6 blocks per residual. Never materialize a dense 6N x 6N matrix.
    block = np.concatenate((ja * rel_w[:, :, None], jb * rel_w[:, :, None], jc * abs_w[:, :, None]))
    row = np.r_[np.arange(n), np.arange(n + m)]
    col = np.r_[i, j, obs.i]
    a, b, c = np.nonzero(block)
    jac = coo_matrix((block[a, b, c], (6*row[a]+b, 6*col[a]+c)), shape=(len(residual), 6*k)).tocsr()
    if edges.gap:
        # Short confirmed odometry failures only. Constrain the curvature of
        # the antenna path, not another set of absolute observations.
        from scipy.sparse import vstack
        indices, coefficients, expected, std = edges.gap
        lever = apply(r, obs.imu_to_antenna)
        res = ((p+lever)[indices] * coefficients[:, :, None]).sum(axis=1)[:, :2] - expected
        weight = (1/std) * np.sqrt(np.minimum(1, 3*std/np.maximum(1e-8, np.linalg.norm(res, axis=1))))
        block = np.concatenate([np.tile(np.eye(3), (k, 1, 1)), -skew(lever)], axis=2)[:, :2]
        vals = block[indices] * (coefficients * weight[:, None])[:, :, None, None]
        a, b, c, d = np.nonzero(vals)
        gap_jac = coo_matrix((vals[a, b, c, d], (2*a+c, 6*indices[a, b]+d)),
                             shape=(2*len(indices), 6*k))
        jac = vstack([jac, gap_jac], format='csr')
        residual = np.r_[residual, (res*weight[:, None]).ravel()]
    return jac, residual


def solve(p, r, edges, obs, iterations=15):
    p, r = p.copy(), r.copy()
    for step in range(iterations):
        jac, residual = linearize(p, r, edges, obs)
        normal = jac.T @ jac + 1e-7 * eye(jac.shape[1], format='csc')
        update = spsolve(normal, -(jac.T @ residual)).reshape(-1, 6)
        if not np.isfinite(update).all():
            raise ValueError('位姿图求解失败，请检查约束与可观测性')
        p += update[:, :3]
        r = Rot.from_rotvec(update[:, 3:]).as_matrix() @ r
        if np.max(np.abs(update)) < 1e-5:
            break
    return p, r, step + 1
