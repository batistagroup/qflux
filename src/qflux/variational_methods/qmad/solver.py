'''
MIT License

Copyright (c) 2024 Saurabh Shivpuje

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
'''

import numpy as np
import warnings
from itertools import combinations, product
from scipy.linalg import expm
from scipy.integrate import solve_ivp
from numpy import kron
from numpy.random import rand

#(AVS) To make the results reproducible, we can set the random seed
#(AVS)random_numbers = np.random.uniform(low=10000, high=99999)
#(AVS)np.random.seed(int(random_numbers))

from .ansatz import *

# Helper Functions for evolution

def tag(A):
    return getattr(A, 'tag', None) if A is not None else None

def aexp(A, theta):
    return expm(-1j * theta * A.mat / 2)

def add_A(A, P):
    A.A.append(P)
    A.theta = np.append(A.theta, 0)

def lmul(A, psi):
    return A.mat @ psi

def update_theta(ansatz, dtheta, dt):
    ansatz.theta = ansatz.theta + dtheta * dt

def update_theta_rk45(ansatz, dtheta, dt):
    """
    Legacy RK45 integration of a frozen parameter velocity.

    This helper does not reevaluate the variational equations at RK stages.
    For a constant velocity it is equivalent to an Euler parameter update,
    up to integration roundoff. Use method="rk4" in solve_avq_vect for the
    stage-recomputed integrator.

    Parameters
    ----------
    ansatz : Ansatz_class
        The ansatz object containing theta parameters to update
    dtheta : ndarray
        The gradient/velocity vector for theta parameters
    dt : float
        Time step for integration
    """
    def theta_ode(t, y):
        # ODE: dtheta/dt = dtheta (constant gradient)
        return dtheta

    # Initial condition: current theta values
    theta_0 = ansatz.theta

    # Solve ODE using RK45 method
    sol = solve_ivp(theta_ode, [0, dt], theta_0, method='RK45', dense_output=False)

    # Update ansatz theta with final integrated values
    #print(f"Updated (RK45) theta: {sol.y[:, -1]}")
    ansatz.theta = sol.y[:, -1]

def partial_theta(A):
    len_A = len(A.A)
    psi = A.ref.copy()
    res = []
    for i in range(len_A):
        psi = aexp(A.A[i], A.theta[i]) @ psi
        psit = -0.5j * lmul(A.A[i], psi)
        for j in range(i + 1, len_A):
            psit = aexp(A.A[j], A.theta[j]) @ psit
        res.append(psit)
    return res

def build_m(psi, dpsi):
    l = len(dpsi)
    res = np.zeros((l, l))
    psi = psi[:, np.newaxis] if len(psi.shape) == 1 else psi

    for mu in range(l):
        for nu in range(l):
            res[mu, nu] = 2 * np.real(dpsi[mu].T.conj() @ dpsi[nu] + psi.T.conj() @ dpsi[mu] @ psi.T.conj() @ dpsi[nu])
    return res

def update_m(m, dpsia, psi, dpsi):
    l = m.shape[0]
    mp = np.zeros((l + 1, l + 1))
    dpsia = dpsia[:, np.newaxis]
    psi = psi[:, np.newaxis]
    mp[l, l] = 2 * np.real((dpsia.T.conj() @ dpsia + psi.T.conj() @ dpsia @ psi.T.conj() @ dpsia).item())
    mp[:l, :l] = m
    for mu in range(l):
        temp = 2 * np.real(dpsi[mu].T.conj() @ dpsia + psi.T.conj() @ dpsi[mu] @ psi.T.conj() @ dpsia)
        mp[mu, l] = temp.item()
        mp[l, mu] = temp.item()
    return mp

def build_v(psi, dpsi, He, Ha):
    L = -1j * (He - 1j * Ha)
    l = len(dpsi)
    psi = psi[:, np.newaxis] if len(psi.shape) == 1 else psi
    res = np.zeros(l)
    for mu in range(l):
        res[mu] = 2 * np.real((dpsi[mu].T.conj() @ L @ psi + dpsi[mu].T.conj() @ psi @ psi.T.conj() @ L.T.conj() @ psi).item())
    return res

def update_v(v, dpsia, psi, He, Ha):
    L = -1j * (He - 1j * Ha)
    l = len(v)
    dpsia = dpsia[:, np.newaxis]
    psi = psi[:, np.newaxis]
    vp = np.zeros(l + 1)
    vp[:l] = v
    vp[l] = 2 * np.real((dpsia.T.conj() @ L @ psi + dpsia.T.conj() @ psi @ psi.T.conj() @ L.T.conj() @ psi).item())
    return vp

def lin_solve(m, v, lamb=1e-4):
    A = m.T @ m
    try:
        xlamb = np.linalg.solve(A + lamb**2 * np.eye(A.shape[0]), m.T @ v)
    except np.linalg.LinAlgError:
        xlamb = np.linalg.lstsq(m, v, rcond=None)[0]
    return xlamb, 2 * v.T @ xlamb - xlamb.T @ m @ xlamb


def _solve_with_stats(m, v, lamb, stats):
    if stats is not None:
        stats["linear_solve_calls"] += 1
    if lamb == 1e-4:
        # Retain the default call convention for existing instrumentation.
        return lin_solve(m, v)
    return lin_solve(m, v, lamb=lamb)


def _update_theta_rk4(A, dtheta, He, Ha, dt, lamb, stats):
    """RK4 with fixed operators and reevaluated stage states and velocities."""
    theta0 = A.theta.copy()

    def velocity(theta):
        A.theta = theta
        update_state(A)
        derivatives = partial_theta(A)
        m = build_m(A.state, derivatives)
        v = build_v(A.state, derivatives, He, Ha)
        return _solve_with_stats(m, v, lamb, stats)[0]

    k1 = dtheta
    k2 = velocity(theta0 + .5 * dt * k1)
    k3 = velocity(theta0 + .5 * dt * k2)
    k4 = velocity(theta0 + dt * k3)
    A.theta = theta0 + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)

def get_newest_A(A):
    return A.A[-1] if A.A else None

def update_state(A):
    if A.A:
        state = A.ref.copy()
        for i in range(len(A.A)):
            state = aexp(A.A[i], A.theta[i]) @ state
        A.state = state
    else:
        A.state = A.ref

def set_ref(A, ref):
    A.ref = ref

def reset(A):
    A.theta = np.array([])
    A.A = []
    update_state(A)

class Result:
    def __init__(self, t, psi, energy, pop, theta, A, jump_t, jump_L, status):
        self.t = t
        self.psi = psi
        self.energy = energy  # Add energy attribute
        self.pop = pop
        self.theta = theta
        self.A = A
        self.jump_t = jump_t
        self.jump_L = jump_L
        self.status = status

    def __repr__(self):
        return f"Result(t={self.t}, psi={self.psi}, energy={self.energy}, pop={self.pop}, theta={self.theta}, A={self.A}, jump_t={self.jump_t}, jump_L={self.jump_L}, status={self.status})"

class AVQDSol:
    def __init__(self, t, u, theta, A, jump_L, jump_t, status=0, norm=[]):
        self.t = t
        self.u = u
        self.theta = theta
        self.A = A
        self.jump_L = jump_L
        self.jump_t = jump_t
        self.status = status
        self.norm = norm

def one_step(A, He, Ha, dt, rk45=False, *, method=None, lamb=1e-4, _stats=None):
    """Adapt once, then update parameters using Euler or stage-recomputed RK4.

    The default Euler path and legacy rk45 flag retain their parameter-update
    behavior. Operator selection uses the same regularization as the update.
    RK4 keeps the selected operator list fixed within each time step.
    """
    if method not in (None, "euler", "rk4"):
        raise ValueError("method must be None, 'euler', or 'rk4'")
    if rk45 and method is not None:
        raise ValueError("Use either the legacy rk45 flag or method, not both")
    if not np.isfinite(dt) or dt <= 0 or not np.isfinite(lamb) or lamb <= 0:
        raise ValueError("dt and lamb must be finite and positive")

    relrcut = A.relrcut
    psi_ = A.state
    dpsi_ = partial_theta(A)
    M = build_m(psi_, dpsi_)
    V = build_v(psi_, dpsi_, He, Ha)
    dtheta, vmv = _solve_with_stats(M, V, lamb, _stats)
    vmvMax = vmv
    Mtmp = M
    Vtmp = V
    dthetatmp = dtheta
    opTmp = None
    dpsi_aTmp = None
    add_flag = True

    while add_flag:

        tagTmp = None

        #print("Ansatz pool:", A.pool)
        for op in A.pool:

            #print(f"Operator from pool: {op.tag}")
            if tag(get_newest_A(A)) == tag(op):
                continue
            dpsi_a = -0.5j * lmul(op, psi_)

            Mop = update_m(M, dpsi_a, psi_, dpsi_)
            Vop = update_v(V, dpsi_a, psi_, He, Ha)
            dthetaop, vmvOp = _solve_with_stats(Mop, Vop, lamb, _stats)
            #print(f"before the if: vmvOp={vmvOp}, vmvMax={vmvMax}")

            if vmvOp > vmvMax:
                #print("vmvOp:",vmvOp, "vmvMax:",vmvMax)
                Mtmp = Mop
                Vtmp = Vop
                vmvMax = vmvOp
                dthetatmp = dthetaop
                opTmp = op
                tagTmp = tag(op)
                #print("tagTmp:",tagTmp)
                dpsi_aTmp = dpsi_a
                #print("vmvMax - vmv:",vmvMax-vmv)

        add_flag = vmvMax - vmv >= relrcut

        if tagTmp is not None and add_flag:

            add_A(A, opTmp)

            vmv = vmvMax
            M = Mtmp
            V = Vtmp
            dtheta = dthetatmp
            dpsi_.append(dpsi_aTmp)

    if method == "rk4":
        _update_theta_rk4(A, dtheta, He, Ha, dt, lamb, _stats)
    elif rk45:
        update_theta_rk45(A, dtheta, dt)
    else:
        update_theta(A, dtheta, dt)

    # print("Ansatz:", A.theta)
    update_state(A)


def solve_avq_traj(H, A, tspan, dt, save_state=True, save_everystep=True, seed=None):

    if seed is not None:
        np.random.seed(seed)

    # Store initial reference state for reinitialization
    ref_init = A.ref.copy()
    update_state(A)

    # Initialize time and recorder lists
    t = tspan[0]
    t_list = []
    u_list = []
    theta_list = []
    A_list = []
    jump_L_list = []
    jump_t_list = []

    # Break flag for error handling
    break_flag = False
    Gamma = 0  # Jump recorder
    q = rand()  # Random number for quantum jump
    # print("expo:",np.exp(-Gamma))
    # print("random q:", q)

    if save_everystep:
        t_list.append(t)
        theta_list.append(A.theta.copy())

        A_list.append([tag(a) for a in A.A])
        if save_state:
            u_list.append(A.state.copy())

    # Main evolution loop
    # This loop performs the simulation of quantum system evolution over a set time span.
    # It integrates the system state forward in time while handling both deterministic 
    # evolution and stochastic quantum jumps.

    while t + dt <= tspan[1]:  # Loop over the total time span with step size dt
        # print("timestep:", dt)  # Print current time step size for monitoring
        He = H.He  # Extract Hermitian Hamiltonian component for deterministic evolution
        Ha = H.Ha  # Extract Antihermitian Hamiltonian component for jump handling

        if np.exp(-Gamma) > q:  # Check if no quantum jump occurs, based on jump probability threshold
            try:
                one_step(A, He, Ha, dt)  # Perform deterministic evolution for one time step
            except Exception:  # In case of failure, exit the loop with a flag
                break_flag = True
                break
            psi_ = A.state  # Update the current state of the system
            Gamma += 2 * np.real(psi_.T.conj() @ Ha @ psi_) * dt  # Update accumulated Gamma for jump probability

            if save_everystep:  # Option to save state at every time step
                t_list.append(t + dt)  # Save current time
                theta_list.append(A.theta.copy())  # Save current ansatz parameters
                A_list.append([tag(a) for a in A.A])  # Save current state of ansatz components

            # Update reference state to current state for next iteration
            # The following two lines should be commented out for the standard UAVQD.
            #set_ref(A, psi_)
            #reset(A)

        else:  # Quantum jump occurs
            psi_ = A.state  # Get current state before jump

            # Compute the probabilities for different jump operators
            weights = np.array([np.real(psi_.T.conj() @ LdL @ psi_) for LdL in H.LdL])

            # Randomly choose a jump operator based on computed probabilities
            L_index = np.random.choice([i for i in range(np.shape(H.Llist)[0])], p=weights/weights.sum())
            L = H.Llist[L_index]  # Select corresponding jump operator

            # Apply the jump operator to the state and normalize it
            psi_n = L @ psi_ / np.linalg.norm(L @ psi_)

            # Record the jump event details (time and operator used)
            jump_t_list.append(t)
            jump_L_list.append(tag(L))

            # Record the state and parameters post-jump
            t_list.append(t + dt)
            set_ref(A, psi_n)  # Update the state with post-jump state
            reset(A)  # Reset the ansatz parameters after jump

            # Save updated ansatz parameters post-jump
            theta_list.append(A.theta.copy())
            A_list.append([tag(a) for a in A.A])

            # Reset the jump probability accumulator
            Gamma = 0
            q = rand()  # Generate a new random number for the next jump check

        # Optionally save the state at each time step
        if save_state:
            u_list.append(A.state.copy())  # Store the current state

        # Increment the simulation time by dt
        t += dt


    # Final check for status if no errors occurred
    if not break_flag:
        if (not jump_t_list or not np.isclose(t, jump_t_list[-1])) and not save_everystep:
            theta_list.append(A.theta.copy())
            A_list.append([tag(a) for a in A.A])

    # Reset the ansatz to the initial condition
    # print("ansatz before reset:",A.A)
    set_ref(A, ref_init)
    reset(A)
    # print("tlist:",t_list)
    # Return solution object
    return AVQDSol(t_list, u_list, theta_list, A_list, jump_L_list, jump_t_list, status=0 if not break_flag else 1)

# Function to evolve a single trajectory and collect results
def solve_avq_trajectory(H, ansatz, tf, dt, seed=None):
    # Solve for a single trajectory using solve_avq
    res = solve_avq_traj(H, ansatz, [0, tf], dt, save_state=True, save_everystep=True, seed=seed)

    # Post-process the results to extract energy and populations
    tlist = res.t
    psi_list = res.u
    energy = []
    pop = []

    for i in range(len(tlist)):
        psi = psi_list[i]
        energy.append(np.real(np.conj(psi.T) @ (H.He) @ psi))  # Energy
        pop.append([np.abs(psi[0])**2, np.abs(psi[1])**2])  # Population in ground/excited states for amplitude damping

    return Result(tlist, psi_list, energy, pop, res.theta, res.A, res.jump_t, res.jump_L, res.status)
    pass

# Driver for UAVQDS with vectorized ansatz
def solve_avq_vect(H, A, tspan, dt, rk45=False, *, method=None, lamb=1e-4):
    """Evolve a vectorized density ansatz without normalizing its internal state.

    Parameters
    ----------
    method : {None, "euler", "rk4"}, optional
        None retains Euler unless the legacy rk45 flag is set. RK4 recomputes
        the variational matrix/vector at every stage, with operators adapted
        at the beginning of each step. Euler remains the default.
    lamb : float, optional
        Positive Tikhonov parameter used in both selection and stage solves:
        (M.T @ M + lamb**2 I) dtheta = M.T @ V.

    Notes
    -----
    Density reconstruction normalizes a copy, never the internal unitary
    state. The fixed-step grid includes the endpoint when it lies on the
    grid, and otherwise stops at the last full step. Result diagnostics add
    internal_state_norm and linear_solve_calls. The input ansatz is reset
    after propagation, including when propagation raises an exception.
    """
    if method not in (None, "euler", "rk4"):
        raise ValueError("method must be None, 'euler', or 'rk4'")
    if rk45 and method is not None:
        raise ValueError("Use either the legacy rk45 flag or method, not both")
    if not np.isfinite(dt) or dt <= 0 or not np.isfinite(lamb) or lamb <= 0:
        raise ValueError("dt and lamb must be finite and positive")
    if len(tspan) != 2 or not np.all(np.isfinite(tspan)) or tspan[1] < tspan[0]:
        raise ValueError("tspan must contain finite start and end times in order")
    if rk45:
        warnings.warn("rk45=True integrates a frozen velocity; use method='rk4' "
                      "for stage-recomputed variational integration.",
                      FutureWarning, stacklevel=2)

    ref_init = A.ref.copy()
    n = 2**A.nqbit
    if A.state.size != n*n:
        raise ValueError("solve_avq_vect requires a vectorized density ansatz")
    ratio = (tspan[1] - tspan[0]) / dt
    tolerance = 8 * np.finfo(float).eps * max(1., abs(ratio))
    steps = int(np.floor(ratio + tolerance))
    t_list = list(tspan[0] + dt * np.arange(steps + 1))
    if steps and abs(t_list[-1] - tspan[1]) <= dt * tolerance:
        t_list[-1] = tspan[1]
    u_list, theta_list, A_list, internal_norms = [], [], [], []
    norm_list = [1.0]
    stats = {"linear_solve_calls": 0}

    def record():
        # reshape alone aliases A.state. Trace normalization is output-only.
        rho = A.state.reshape(n, n).copy()
        trace = np.trace(rho)
        if not np.isfinite(trace) or abs(trace) < 1e-12:
            raise FloatingPointError("Trace too small or nonfinite for density reconstruction")
        rho /= trace
        u_list.append(rho)
        theta_list.append(A.theta.copy())
        A_list.append([tag(a) for a in A.A])
        internal_norms.append(float(np.linalg.norm(A.state)))

    try:
        update_state(A)
        record()
        Gamma = 0
        for _ in range(steps):
            one_step(A, H.He, H.Ha, dt, rk45=rk45,
                     method=method, lamb=lamb, _stats=stats)
            psi_ = A.state
            Gamma += 2 * np.real(psi_.T.conj() @ H.Ha @ psi_) * dt
            norm_list.append(np.exp(-Gamma))
            record()
    finally:
        set_ref(A, ref_init)
        reset(A)

    result = AVQDSol(t_list, u_list, theta_list, A_list, [], [], norm=norm_list)
    result.internal_state_norm = np.asarray(internal_norms)
    result.linear_solve_calls = stats["linear_solve_calls"]
    return result
