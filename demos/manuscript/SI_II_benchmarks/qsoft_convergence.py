"""Q-SOFT / SOFT convergence study for the A-T proton-transfer double well (QFlux Part II, revision).

Answers Reviewer 1, Comment 2: quantitative convergence with respect to the time step and the grid
size, and quantitative agreement between the Q-SOFT circuit and the classical SOFT reference.

Model, grid box, initial state and propagation time follow SI Sec. "QFlux Simulation Using QSOFT":
quartic double well (x0 = 1.9592 bohr), box [-4, 4) bohr, coherent state at 1.5*x0, t_max = 30 fs.
"""
import json, sys, time
import numpy as np
from scipy.linalg import eigh
from qiskit import QuantumCircuit
import warnings
warnings.filterwarnings('ignore', category=DeprecationWarning)
from qiskit.circuit.library import QFT
from qiskit.quantum_info import Operator, Statevector

AU_PER_FS = 41.341373335
EV2AU = 1.0 / 27.211386245988
M_P = 1836.15267343
X0 = 1.9592
XMIN, XMAX = -4.0, 4.0
T_MAX = 30.0 * AU_PER_FS


def V_dw(x, x0=X0, f=EV2AU, a0=0.0, a1=0.429, a2=-1.126, a3=-0.143, a4=0.563):
    xi = x / x0
    return f * (a0 + a1 * xi + a2 * xi**2 + a3 * xi**3 + a4 * xi**4)


def V_dw_d2(x, x0=X0, f=EV2AU, a2=-1.126, a3=-0.143, a4=0.563):
    return f * (2 * a2 / x0**2 + 6 * a3 * x / x0**3 + 12 * a4 * x**2 / x0**4)


OMEGA = np.sqrt(V_dw_d2(X0) / M_P)


def grids(n, xmin=None, xmax=None):
    xmin = XMIN if xmin is None else xmin
    xmax = XMAX if xmax is None else xmax
    N = 2**n
    x = xmin + (xmax - xmin) * np.arange(N) / N          # nested grids for n -> n+1
    dx = x[1] - x[0]
    p = 2 * np.pi * np.fft.fftfreq(N, d=dx)               # FFT ordering
    return x, dx, p


def coherent_state(x, dx, xc=1.5 * X0, p0=0.0, m=M_P, w=OMEGA):
    psi = (m * w / np.pi) ** 0.25 * np.exp(-m * w * (x - xc) ** 2 / 2 + 1j * p0 * (x - xc))
    return psi / np.sqrt(np.sum(np.abs(psi) ** 2))       # unit 2-norm (qubit amplitudes)


def barrier_position():
    xs = np.linspace(-X0, X0, 20001)
    return xs[np.argmax(V_dw(xs))]


XB = barrier_position()


def observables(psi, x):
    rho = np.abs(psi) ** 2
    return {"P_left": float(rho[x < XB].sum()), "x_mean": float((rho * x).sum())}


def soft_propagate(n, nsteps, nsave, xmin=None, xmax=None):
    """Classical SOFT (Strang: V/2, K, V/2); returns states at nsave+1 equally spaced times."""
    x, dx, p = grids(n, xmin, xmax)
    tau = T_MAX / nsteps
    Vh = np.exp(-1j * V_dw(x) * tau / 2)
    K = np.exp(-1j * p**2 / (2 * M_P) * tau)
    psi = coherent_state(x, dx)
    every = nsteps // nsave
    out = [psi.copy()]
    for k in range(1, nsteps + 1):
        psi = Vh * np.fft.ifft(K * np.fft.fft(Vh * psi))
        if k % every == 0:
            out.append(psi.copy())
    return np.array(out)


def exact_propagate(n, nsave):
    """Exact propagation on the same grid: eigendecomposition of the Fourier-grid Hamiltonian."""
    x, dx, p = grids(n)
    N = len(x)
    F = np.fft.fft(np.eye(N), axis=0) / np.sqrt(N)
    H = F.conj().T @ np.diag(p**2 / (2 * M_P)) @ F + np.diag(V_dw(x))
    H = 0.5 * (H + H.conj().T)
    E, U = eigh(H)
    c0 = U.conj().T @ coherent_state(x, dx)
    ts = np.linspace(0, T_MAX, nsave + 1)
    return np.array([U @ (np.exp(-1j * E * t) * c0) for t in ts])


def qsoft_propagate(n, nsteps, nsave):
    """Q-SOFT exactly as in the SI listing (Operator diagonals + Qiskit QFT with swaps), applied step by step."""
    x, dx, p = grids(n)
    tau = T_MAX / nsteps
    # Qiskit is little-endian: amplitude index j <-> basis state |j>, same as the numpy vector index.
    step = QuantumCircuit(n)
    VV = Operator(np.diag(np.exp(-1j * V_dw(x) * tau / 2)))
    KK = Operator(np.diag(np.exp(-1j * p**2 / (2 * M_P) * tau)))
    step.append(VV, range(n))
    step.append(QFT(n, do_swaps=True, inverse=False), range(n))
    step.append(KK, range(n))
    step.append(QFT(n, do_swaps=True, inverse=True), range(n))
    step.append(VV, range(n))
    Ustep = Operator(step).data                       # the circuit's exact unitary
    psi = coherent_state(x, dx)
    every = nsteps // nsave
    out = [psi.copy()]
    for k in range(1, nsteps + 1):
        psi = Ustep @ psi
        if k % every == 0:
            out.append(psi.copy())
    return np.array(out)


def fourier_interp(psi, n_to):
    """Band-limited (sinc) interpolation of a grid wavefunction onto the finer nested grid 2**n_to."""
    N = len(psi); M = 2**n_to
    c = np.fft.fft(psi)
    cp = np.zeros(M, dtype=complex)
    h = N // 2
    cp[:h] = c[:h]; cp[-h:] = c[-h:]
    cp[h] *= 0.5; cp[-h] = 0.5 * c[h]          # split the Nyquist component symmetrically
    out = np.fft.ifft(cp) * (M / N)
    return out / np.sqrt(np.sum(np.abs(out) ** 2))


def compare(states, ref, x):
    """Errors over the whole trajectory: L1 density error, |dP_left|, |d<x>| (bohr), infidelity."""
    l1 = [float(np.abs(np.abs(a) ** 2 - np.abs(b) ** 2).sum()) for a, b in zip(states, ref)]
    oa = [observables(a, x) for a in states]
    ob = [observables(b, x) for b in ref]
    dP = [abs(a["P_left"] - b["P_left"]) for a, b in zip(oa, ob)]
    dX = [abs(a["x_mean"] - b["x_mean"]) for a, b in zip(oa, ob)]
    inf = [float(1 - abs(np.vdot(a, b)) ** 2) for a, b in zip(states, ref)]
    return {"L1_max": max(l1), "L1_final": l1[-1], "dP_max": max(dP), "dx_max": max(dX),
            "infid_max": max(inf), "infid_final": inf[-1]}


def main():
    nsave = 75                                         # every 0.4 fs
    res = {"barrier_x_bohr": XB, "omega_au": OMEGA, "t_max_fs": 30.0}

    # (1) time-step convergence at the production grid n = 6 against exact propagation on the same grid
    n = 6
    x, _, _ = grids(n)
    ex = exact_propagate(n, nsave)
    rows = []
    for nsteps in [375, 750, 1500, 3000, 6000, 12000]:
        s = soft_propagate(n, nsteps, nsave)
        r = compare(s, ex, x)
        r.update(nsteps=nsteps, tau_fs=30.0 / nsteps)
        rows.append(r)
        print("tau", r["tau_fs"], r)
    res["timestep"] = rows

    # (2) grid convergence at the production time step (3000 steps) against an n = 10 reference
    nref = 10
    xr, _, _ = grids(nref)
    ref = soft_propagate(nref, 3000, nsave)
    ref_obs = [observables(a, xr) for a in ref]
    rows = []
    for n in [4, 5, 6, 7, 8, 9]:
        x, _, _ = grids(n)
        s = soft_propagate(n, 3000, nsave)
        fine = np.array([fourier_interp(a, nref) for a in s])
        r0 = compare(fine, ref, xr)
        l1 = [r0["L1_max"]]
        dP, dX = r0["dP_max"], r0["dx_max"]
        od = [observables(a, x) for a in s]       # observables read directly from the n-qubit grid (as measured)
        dP_dir = max(abs(a["P_left"] - b["P_left"]) for a, b in zip(od, ref_obs))
        dX_dir = max(abs(a["x_mean"] - b["x_mean"]) for a, b in zip(od, ref_obs))
        edge = max(float((np.abs(a) ** 2)[(x < XMIN + 0.25) | (x >= XMAX - 0.25)].sum()) for a in s)
        r = {"n": n, "npts": 2**n, "dx_bohr": (XMAX - XMIN) / 2**n, "L1_max": max(l1),
             "dP_max": dP, "dx_max": dX, "infid_max": r0["infid_max"], "dP_max_direct": dP_dir, "dx_max_direct": dX_dir, "edge_density_max": edge}
        rows.append(r)
        print("grid", r)
    res["grid"] = rows

    # (2b) box-size check: production box [-4,4) vs a larger box [-6,6) at the same spacing (observables only)
    big = soft_propagate(nref + 1, 3000, nsave, -6.0, 6.0)      # dx = 12/2048, close to the n=10 spacing in [-4,4)
    xb, _, _ = grids(nref + 1, -6.0, 6.0)
    ob = [observables(a, xb) for a in big]
    res["box_check"] = {
        "dP_max": max(abs(a["P_left"] - b["P_left"]) for a, b in zip(ref_obs, ob)),
        "dx_max": max(abs(a["x_mean"] - b["x_mean"]) for a, b in zip(ref_obs, ob)),
        "edge_density_max_box4": max(float((np.abs(a) ** 2)[(xr < XMIN + 0.25) | (xr >= XMAX - 0.25)].sum()) for a in ref),
    }
    print("box", res["box_check"])

    # (3) Q-SOFT circuit vs classical SOFT, identical grid and time step
    rows = []
    for n in [3, 4, 5, 6, 7, 8]:
        x, _, _ = grids(n)
        t0 = time.time()
        q = qsoft_propagate(n, 3000, nsave)
        s = soft_propagate(n, 3000, nsave)
        r = compare(q, s, x)
        r.update(n=n, maxabs_amp=float(np.max(np.abs(q - s))), seconds=time.time() - t0)
        rows.append(r)
        print("qsoft", r)
    res["qsoft_vs_soft"] = rows

    # observables vs time for a figure: exact (n=6 grid), SOFT n=6 / 3000 steps, Q-SOFT n=6 / 3000 steps, reference n=10
    n = 6
    x, _, _ = grids(n)
    q = qsoft_propagate(n, 3000, nsave)
    res["traj"] = {
        "t_fs": [float(t) for t in np.linspace(0, 30, nsave + 1)],
        "qsoft_n6": [observables(a, x) for a in q],
        "exact_n6": [observables(a, x) for a in ex],
        "soft_n10": ref_obs,
    }
    json.dump(res, open(sys.argv[1] if len(sys.argv) > 1 else "qsoft_convergence.json", "w"), indent=1)


if __name__ == "__main__":
    main()
