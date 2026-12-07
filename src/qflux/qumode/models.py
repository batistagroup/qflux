"""Hamiltonians and Trotter circuits of the QFlux qumode examples (vibronic coupling, Bose-Hubbard, open-system vibronic)."""
import numpy as np
from .hamiltonian import BosonicHamiltonian
from .circuit import QumodeCircuit


def vibronic_hamiltonian(omega1, omega2, lam, kappa1, kappa2, hbar=2.0):
    """H = w1 n1 + w2 n2 + lam q1 q2 + k1 q1 + k2 q2 with q = a + a^dagger (the hbar = 2 position of Strawberry Fields)."""
    return BosonicHamiltonian(2, [(omega1, [('n', 0)]), (omega2, [('n', 1)]), (lam, [('q', 0), ('q', 1)]),
                                  (kappa1, [('q', 0)]), (kappa2, [('q', 1)])], hbar)


def bose_hubbard_hamiltonian(J, U, hbar=2.0):
    """Two-site Bose-Hubbard model H = J (a1^dag a2 + a2^dag a1) + (U/2) sum_i n_i (n_i - 1)."""
    t = [(J, [('ad', 0), ('a', 1)]), (J, [('a', 0), ('ad', 1)])]
    for m in (0, 1):
        t += [(U / 2, [('n', m), ('n', m)]), (-U / 2, [('n', m)])]
    return BosonicHamiltonian(2, t, hbar)


def vibronic_layer(cutoff, omega1, omega2, lam, kappa1, kappa2, dt, hbar=2.0, pad=None):
    """One first-order Trotter layer of exp(-i H dt) for the vibronic Hamiltonian (Eqs. of the paper): coupling
    exp(-i g q1 q2) = BS(pi/4)[exp(-i g q1^2/2) exp(+i g q2^2/2)]BS(-pi/4) with exp(-+ i g q^2/2) ~ R(-+g) S(g, +-pi/2),
    then the free rotations R(-omega dt) and the displacements D(-i kappa dt)."""
    g = lam * dt
    c = QumodeCircuit(2, cutoff, hbar, pad)
    c.beamsplitter(-np.pi / 4, 0.0)
    c.squeeze(g, np.pi / 2, 0).rotate(-g, 0)
    c.squeeze(g, -np.pi / 2, 1).rotate(g, 1)
    c.beamsplitter(np.pi / 4, 0.0)
    c.rotate(-omega1 * dt, 0).displace(kappa1 * dt, -np.pi / 2, 0)
    c.rotate(-omega2 * dt, 1).displace(kappa2 * dt, -np.pi / 2, 1)
    return c


def bose_hubbard_layer(cutoff, J, U, dt, hbar=2.0, pad=None):
    """One Trotter layer of the Bose-Hubbard model: BS(-J dt, pi/2) followed by K(r) R(-r) on each mode, r = -U dt / 2."""
    r = -U * dt / 2
    c = QumodeCircuit(2, cutoff, hbar, pad)
    c.beamsplitter(-J * dt, np.pi / 2)
    for m in (0, 1):
        c.kerr(r, m).rotate(-r, m)
    return c


def open_vibronic_layer(cutoff, omega1, omega2, lam, kappa1, kappa2, loss1, loss2, dt, hbar=2.0, pad=None):
    """Vibronic Trotter layer followed by a pure-loss channel on each mode with rates ``loss1``, ``loss2``
    (transmissivities exp(-loss * dt)): a Markovian (Lindblad) photon-loss step."""
    c = vibronic_layer(cutoff, omega1, omega2, lam, kappa1, kappa2, dt, hbar, pad)
    c.loss(float(np.exp(-loss1 * dt)), 0).loss(float(np.exp(-loss2 * dt)), 1)
    return c
