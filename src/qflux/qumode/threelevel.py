"""Three-level (g, e, f) transmon + oscillator sideband ansatz.

This extends the two-level carrier/sideband ansatz of :mod:`qflux.qumode.ansatz` to the device model of

    "Binary Quantum Classification with a Sideband Ansatz":

a transmon with levels |g>, |e>, |f> dispersively coupled to an oscillator, driven by square pulses.  Everything is expressed in
ordinary-frequency units (H/h in MHz = cycles/us); a pulse is exp(-i 2 pi h t) with t in us.

Basis and pulses
----------------
* Joint basis |j, n>, j = 0, 1, 2 for g, e, f, with index j*M + n; ``M = L + 1`` simulated oscillator levels, where ``L`` (the
  ``cutoff`` of the ansatz) is the *control dimension* d (levels 0..L-1 carry data) and level L is a *guard level*.
* Dispersive coupling  H_chi = sum_j chi_j |j><j| (x) a^dag a  (chi_g = 0): all carriers are photon-number dependent.
* EF phase.  The dispersive phase of the EF pulse is accumulated over the EF duration (``ef_phase='consistent'``, default).  The first release of the
  JC-control code accumulated it over the GE duration; ``ef_phase='legacy'`` reproduces that code (a diagonal phase after the EF pulse, see
  :class:`ThreeLevelDevice`), for evaluating its result files.
* GE(theta, phi): resonant g-e drive, fixed duration 1/(2 om_ge), amplitude scaled by theta/pi (theta = pi is a pi pulse).
* EF(pi): resonant e-f pi pulse, a constant matrix (no trainable control), Rabi frequency ``om_ef`` and duration 1/(2 om_ef).  The e-f matrix
  element of a transmon is sqrt(2) larger than the g-e one, so at the same drive amplitude the e-f pulse is sqrt(2) stronger and sqrt(2)
  shorter: the default is ``om_ef = sqrt(2) om_ge`` (see :class:`ThreeLevelDevice`).
* SB(2 pi, phi, delta): sideband |f,n> <-> |g,n+1> with matrix element eps*sqrt(n+1), referenced to the boundary transition
  |f, L-1> <-> |g, L| with offset ``delta`` (MHz); additional sideband-drive Stark shifts act on e and f.  The duration is
  t_SB = 1 / (2 sqrt(L eps^2 + (delta/2)^2)), for which the boundary pair completes a 2 pi rotation (population returns, U = -1),
  so the control subspace {|j, n>: n < L} is exactly closed at the end of every pulse for *any* delta.
* Detuning window.  The doublet |f,i> <-> |g,i+1> is resonant at delta = chi_f (L - 1 - i): all resonances lie on one side of zero, between
  chi_f (L - 1) and 0 (:meth:`ThreeLevelSidebandAnsatz.resonant_detunings`).  ``delta_range='auto'`` bounds the detuning to exactly this window,
  a symmetric window ``delta_max`` (+-2 MHz in the manuscript) does not reach the lowest doublets for larger L.
* Dynamical phase.  The sideband pulse is written in the frame of the drive, in which the Hamiltonian is static.  Going back to the dispersive
  frame in which the blocks are composed multiplies the |f> rows by exp(-i phi_f), phi_f = 2 pi omega_d t_SB (:meth:`ThreeLevelSidebandAnsatz.dynamical_phase`):
  a phase that is the same for every n but is not small (several turns) and depends on delta.  It is kept by default
  (``ThreeLevelDevice.keep_dynamical_phase``); without it, controls found here do not transfer one-to-one to a device.
* One block (layer): U = SB * EF * GE * EF (the rightmost pulse acts first).  Four trainable controls per block:
  (theta_q, phi_q, phi_SB, delta_SB).  Parameter vector layout: block-major, ``x[4 j : 4 j + 4]`` for block j.

The qubit-ground block <g, n| U |g, m> (an L x L matrix) is what is compared with a target, exactly as for the other ansatzes.
Because the pulse durations are fixed by the device, the total duration of a circuit is also a meaningful cost
(:meth:`ThreeLevelSidebandAnsatz.duration`), and the same pulses can be simulated with a Lindblad master equation
(:meth:`~ThreeLevelSidebandAnsatz.evolve_density`, :meth:`~ThreeLevelSidebandAnsatz.noisy_state_fidelity`,
:meth:`~ThreeLevelSidebandAnsatz.noisy_process_fidelity`).

Training uses analytic gradients (matrix-exponential Frechet derivatives), so BFGS/L-BFGS-B converge without finite differences.
"""
from dataclasses import dataclass, replace
import numpy as np
import scipy.linalg as sla
import scipy.sparse as sps
from scipy.sparse.linalg import expm_multiply
from scipy.special import expit

from .ansatz import Ansatz

TWO_PI = 2 * np.pi


def _expm_with_derivatives(H, tau, dAs):
    """exp(-i 2 pi tau H) for a Hermitian H, and its derivatives for the given derivatives ``dAs`` of the exponent A = -i 2 pi tau H, from one eigendecomposition.

    With H = W diag(lam) W^dagger and x = -2 pi tau lam, exp(A) = W diag(e^{i x}) W^dagger and the derivative along dA is W [(W^dagger dA W) o D] W^dagger,
    where D_jk = (e^{i x_j} - e^{i x_k}) / (i (x_j - x_k)) = e^{i (x_j + x_k) / 2} sin((x_j - x_k)/2) / ((x_j - x_k)/2) (finite for degenerate levels).
    About twice as fast as ``scipy.linalg.expm_frechet`` for the pulses of this model, and exact to round-off."""
    lam, W = np.linalg.eigh(H)
    x = -TWO_PI * tau * lam
    ex = np.exp(1j * x)
    Wd = W.conj().T
    U = (W * ex) @ Wd
    if not dAs: return U, []
    D = np.exp(0.5j * (x[:, None] + x[None, :])) * np.sinc((x[:, None] - x[None, :]) / TWO_PI)
    return U, [W @ ((Wd @ dA @ W) * D) @ Wd for dA in dAs]


@dataclass(frozen=True)
class ThreeLevelDevice:
    """Calibration of a transmon-oscillator device.  Frequencies in MHz (H/h), times in microseconds.

    The defaults are the nominal parameters used in the sideband-classification manuscript.  Use :meth:`ideal` for a device
    without dispersive and Stark shifts (a useful reference), :meth:`manuscript` for the model of version 0.5.0, and :meth:`with_`
    to change individual entries.

    Parameters (default in brackets)
    --------------------------------
    eps : sideband matrix element eps*sqrt(n+1) between |f,n> and |g,n+1> [0.736 MHz].
    chi_e, chi_f : dispersive shifts per photon of e and f relative to g [-0.204, -0.384 MHz].  With chi_f < 0 every sideband resonance
        has a non-positive detuning, see :meth:`ThreeLevelSidebandAnsatz.detuning_window`.
    stark_e, stark_f : extra shifts of e and f while the sideband drive is on [-6.44, -12.88 MHz].
    om_ge : Rabi frequency of the GE pi pulse [6.707 MHz]; the pulse lasts 1 / (2 om_ge) (74.6 ns).
    om_ef : Rabi frequency of the EF pi pulse [None].  **None means sqrt(2) * om_ge**: the e-f matrix element of a transmon is sqrt(2)
        larger than the g-e one, so at the same drive amplitude the EF pulse is sqrt(2) stronger and sqrt(2) shorter (52.7 ns).  Give
        the calibrated value to use another strength; ``om_ef=om_ge`` is the EF pulse of version 0.5.0.
    alpha, carrier_offres : anharmonicity f_ef - f_ge [-114 MHz] and whether the off-resonant carrier couplings (g-e drive on e-f and the
        reverse) are kept [False].
    T1_ge, T1_ef, Tphi_ge, Tphi_ef, T1_osc : relaxation, dephasing and oscillator lifetimes in microseconds, used by the noise functions only.
    keep_dynamical_phase : keep the dynamical phase of |f> of every sideband pulse [True].  The pulse is computed in the frame of the
        sideband drive and returned to the dispersive frame in which the blocks are composed; this multiplies the |f> states by exp(-i phi_f)
        (:meth:`ThreeLevelSidebandAnsatz.dynamical_phase`).  False removes it (version 0.5.0): controls found that way do not transfer.
    ef_phase : 'consistent' [default] accumulates the dispersive phase of the EF pulse over the EF duration; 'legacy' over the GE duration
        (the convention of earlier JC-control result files).  'legacy' needs carrier_offres=False.
    """
    eps: float = 0.736233            # sideband matrix element eps*sqrt(n+1) between |f,n> and |g,n+1>
    chi_e: float = -0.20363          # dispersive shift per photon of e relative to g
    chi_f: float = -0.38381          # dispersive shift per photon of f relative to g
    stark_e: float = -6.44008        # sideband-drive Stark shift of e relative to g (while the sideband is on)
    stark_f: float = -12.88016       # ... and of f
    om_ge: float = 6.70656           # GE carrier pi-pulse Rabi frequency (off-diagonal coefficient om/2); the pi pulse lasts 1/(2 om)
    om_ef: float = None              # EF pi-pulse Rabi frequency; None: sqrt(2) * om_ge (the e-f matrix element is sqrt(2) larger), pi pulse 1/(2 om_ef)
    alpha: float = -114.0            # f_ef - f_ge; only used when carrier_offres is True
    carrier_offres: bool = False     # True: keep the off-resonant carrier couplings and alpha detunings
    T1_ge: float = 55.83             # relaxation e -> g (us)
    T1_ef: float = 28.85             # relaxation f -> e (us)
    Tphi_ge: float = 81.76           # pure dephasing of the g-e coherence (us)
    Tphi_ef: float = 99.94           # pure dephasing of the e-f coherence (us)
    T1_osc: float = 1298.0           # oscillator energy lifetime (us); kappa = 1/T1_osc
    keep_dynamical_phase: bool = True   # keep the |f> frame phase exp(-i phi_f) of the sideband pulse (True); False: the rotating-frame pulse of version 0.5.0
    ef_phase: str = 'consistent'     # 'consistent': dispersive phase of the EF pulse over t_ef; 'legacy': over t_ge, as in the first release of the JC-control code

    def __post_init__(self):
        if self.om_ef is None:
            object.__setattr__(self, 'om_ef', float(np.sqrt(2.0)) * self.om_ge)
        if self.om_ge <= 0 or self.om_ef <= 0 or self.eps <= 0:
            raise ValueError('om_ge, om_ef and eps must be positive')
        if self.ef_phase not in ('consistent', 'legacy'):
            raise ValueError("ef_phase must be 'consistent' or 'legacy'")
        if self.ef_phase == 'legacy' and self.carrier_offres:
            raise ValueError("ef_phase='legacy' is defined for the resonant model only (carrier_offres=False)")

    @classmethod
    def nominal(cls):
        """The nominal calibration (the defaults): the parameters of the classification manuscript with the EF pulse sqrt(2) stronger than the
        GE pulse and the dynamical phase of |f> kept."""
        return cls()

    @classmethod
    def manuscript(cls, **kw):
        """The model of version 0.5.0 and of the classification manuscript: EF and GE pulses with the same Rabi frequency and no dynamical
        phase of |f>.  Use it to reproduce earlier results; ``ThreeLevelDevice()`` is the corrected model."""
        base = cls()
        return replace(base, om_ef=base.om_ge, keep_dynamical_phase=False, **kw)

    @classmethod
    def ideal(cls, **kw):
        """No dispersive or Stark shifts (chi = 0, Stark = 0): every pair |f,n>,|g,n+1> is resonant with coupling eps*sqrt(n+1)."""
        return replace(cls(chi_e=0.0, chi_f=0.0, stark_e=0.0, stark_f=0.0), **kw)

    def with_(self, **kw):
        return replace(self, **kw)

    @property
    def t_ge(self):
        """Duration of the GE pi pulse (us), 1 / (2 om_ge)."""
        return 1.0 / (2 * self.om_ge)

    @property
    def t_ef(self):
        """Duration of the EF pi pulse (us), 1 / (2 om_ef)."""
        return 1.0 / (2 * self.om_ef)

    @property
    def t_carrier(self):
        """Duration of the GE pulse (us); the EF pulse lasts ``t_ef`` (equal to it only if om_ef = om_ge)."""
        return self.t_ge


class ThreeLevelSidebandAnsatz(Ansatz):
    """Sideband ansatz on a three-level transmon: blocks U = SB(phi_SB, delta_SB) EF(pi) GE(theta_q, phi_q) EF(pi).

    Parameters (default in brackets)
    --------------------------------
    cutoff : int                 control dimension L (= d); the simulation keeps L + 1 oscillator levels (one guard level).
    device : ThreeLevelDevice    calibration [the manuscript's nominal parameters].  It sets the EF pulse strength (``om_ef``, default
                                 sqrt(2) * om_ge) and whether the dynamical phase of |f> is kept (``keep_dynamical_phase``, default True).
    delta_range : 'auto', (lo, hi) or None  [None]
                                 window of the sideband detuning delta_SB (MHz): delta_SB = lo + (hi - lo) * sigmoid(r) with r the stored variable.
                                 ``'auto'`` is the one-sided window [chi_f (L - 1), 0] (with chi_f < 0, in the sign convention of this module) that
                                 contains the resonance of every doublet |f,i> <-> |g,i+1> (:meth:`detuning_window`); a pair (lo, hi) is your own
                                 window.  **With None (the default) the detuning is a free, unconstrained control**: use ``'auto'`` for any
                                 optimization whose controls are meant for a device.  Not combined with ``delta_max``.
    delta_max : float or None    [None]  symmetric window: the fourth control of every block is an unconstrained variable r and the detuning is
                                 delta_SB = delta_max * tanh(r) MHz, so |delta_SB| < delta_max (the classification manuscript uses 2 MHz).  The
                                 resonances all lie on one side of zero, so for larger L a symmetric window does not reach the lowest doublets
                                 (for L = 9 and delta_max = 2 only 6 of the 9); prefer ``delta_range='auto'``.
    theta_bounds : (lo, hi) or None  [None]
                                 if given, theta_q = lo + (hi - lo) * sigmoid(r) with r the stored variable (the manuscript uses
                                 (pi/18, 2 pi)).  With None the parameter vector holds theta_q itself.

    ``controls(x, depth)`` returns the physical controls in every case.  With ``theta_bounds`` and ``delta_max`` (or ``delta_range``) set, the
    parameter vector is exactly the unconstrained variables (r_theta, phi_q, phi_SB, r_delta) of the manuscript's training recipe.

    Recommended for a device: ``ThreeLevelSidebandAnsatz(L, device, delta_range='auto', theta_bounds=(np.pi / 18, 2 * np.pi))`` with the default
    device (EF pulse sqrt(2) stronger, dynamical phase kept).  See the documentation page "The Three-Level Transmon Sideband Ansatz".
    """
    name = 'sideband3'
    params_per_block = 4

    def __init__(self, cutoff, device=None, delta_max=None, theta_bounds=None, delta_range=None):
        super().__init__(int(cutoff))
        self.device = ThreeLevelDevice() if device is None else device
        self.delta_max = None if delta_max is None else float(delta_max)
        if delta_range is not None and self.delta_max is not None:
            raise ValueError('delta_max (symmetric window) and delta_range (one-sided window) cannot be combined')
        if isinstance(delta_range, str):
            if delta_range != 'auto': raise ValueError("delta_range must be 'auto', (lo, hi) or None")
            delta_range = self.detuning_window()
        elif delta_range is not None:
            delta_range = (float(delta_range[0]), float(delta_range[1]))
            if not delta_range[0] <= delta_range[1]: raise ValueError('delta_range = (lo, hi) needs lo <= hi')
        self.delta_range = delta_range
        self.theta_bounds = None if theta_bounds is None else (float(theta_bounds[0]), float(theta_bounds[1]))
        self._cache = {}
        self.M = self.cutoff + 1
        self._c = self._consts(self.M)
        self._Uef = sla.expm(-1j * TWO_PI * self._c['H_ef'] * self._c['t_ef'])
        if self._c['F_ef'] is not None: self._Uef = self._c['F_ef'][:, None] * self._Uef        # legacy EF phase
        self._keep = np.array([j * self.M + n for j in range(3) for n in range(self.cutoff)])       # control subspace indices

    # ------------------------------------------------------------------------------------------ constants
    def _consts(self, M):
        """Constant operators on C^3 (x) C^M for the device (basis index j*M + n)."""
        key = ('consts', M)
        if key in self._cache: return self._cache[key]
        dev, d = self.device, self.cutoff
        chi = {0: 0.0, 1: dev.chi_e, 2: dev.chi_f}; st = {0: 0.0, 1: dev.stark_e, 2: dev.stark_f}
        a = np.diag(np.sqrt(np.arange(1, M)), 1).astype(complex)
        Im = np.eye(M)
        T = lambda j, k: np.kron(np.outer(np.eye(3)[j], np.eye(3)[k]).astype(complex), Im)
        P = [T(j, j) for j in range(3)]
        Nop = np.kron(np.eye(3), a.conj().T @ a)
        Hd = sum(chi[j] * P[j] @ Nop for j in range(3))
        off = dev.carrier_offres
        A_ge = T(1, 0) + (np.sqrt(2) * T(2, 1) if off else 0)
        A_ef = T(2, 1) + (T(1, 0) / np.sqrt(2) if off else 0)
        B = np.kron(np.outer([0, 0, 1], [1, 0, 0]).astype(complex), a)         # sum_n sqrt(n+1) |f,n><g,n+1|
        c = dict(
            M=M, D=3 * M, P=P, Nop=Nop, a_full=np.kron(np.eye(3), a), T01=T(0, 1), T12=T(1, 2),
            H_ge0=Hd + (dev.alpha * P[2] if off else 0), A_ge=A_ge, A_ge_d=A_ge.conj().T.copy(),
            H_ef=Hd - (dev.alpha * (P[1] + P[2]) if off else 0) + 0.5 * dev.om_ef * (A_ef + A_ef.conj().T), t_ef=1.0 / (2 * dev.om_ef),
            Hsb0=Hd + sum(st[j] * P[j] for j in range(3)),
            # shift of |f> that places the drive on the boundary transition |f, d-1> <-> |g, d> (detuned by exactly delta)
            Lam0=chi[0] * d + st[0] - chi[2] * (d - 1) - st[2],
            Pf=P[2], B=B, B_d=B.conj().T.copy())
        c['F_ef'] = None                                   # diagonal phase applied after the EF propagator (legacy EF phase only)
        if dev.ef_phase == 'legacy':                      # mean-energy phase of the (e,n),(f,n) pair over t_ge instead of t_ef: exp(-i 2 pi n (chi_e + chi_f)/2 (t_ge - t_ef))
            ph = np.exp(-1j * TWO_PI * np.arange(M) * 0.5 * (dev.chi_e + dev.chi_f) * (dev.t_ge - dev.t_ef))
            F = np.ones(3 * M, complex); F[M:2 * M] = ph; F[2 * M:] = ph
            c['F_ef'] = F
        self._cache[key] = c
        return c

    def _phys(self, x):
        """Physical controls (copy of x with theta_q in rad and delta_SB in MHz) and the chain-rule factors d(physical)/d(parameter)
        (an array of the same length as x, or None when no reparametrization is active)."""
        x = np.array(x, float, copy=True)
        if self.delta_max is None and self.theta_bounds is None and self.delta_range is None: return x, None
        fac = np.ones_like(x)
        if self.theta_bounds is not None:
            lo, hi = self.theta_bounds; r = x[0::4].copy(); sg = expit(r)
            x[0::4] = lo + (hi - lo) * sg; fac[0::4] = (hi - lo) * sg * (1.0 - sg)
        if self.delta_max is not None:
            r = x[3::4].copy(); x[3::4] = self.delta_max * np.tanh(r); fac[3::4] = self.delta_max / np.cosh(r) ** 2
        if self.delta_range is not None:
            lo, hi = self.delta_range; r = x[3::4].copy(); sg = expit(r)
            x[3::4] = lo + (hi - lo) * sg; fac[3::4] = (hi - lo) * sg * (1.0 - sg)
        return x, fac

    def t_sb(self, delta):
        """Sideband duration, Eq. (3): 1 / (2 sqrt(d eps^2 + (delta/2)^2)) in microseconds."""
        return 1.0 / (2 * np.sqrt(self.cutoff * self.device.eps ** 2 + (np.asarray(delta, float) / 2) ** 2))

    # ------------------------------------------------------------------------------------------ detuning window and dynamical phase
    def resonant_detunings(self):
        """Detuning delta_SB (MHz) at which the doublet |f,i> <-> |g,i+1> is resonant, i = 0..L-1: chi_f (L - 1 - i).  The values lie between
        chi_f (L - 1) (the lowest doublet) and 0 (the boundary doublet |f,L-1> <-> |g,L>), on one side of zero."""
        return self.device.chi_f * (self.cutoff - 1 - np.arange(self.cutoff))

    def detuning_window(self):
        """One-sided window (lo, hi) in MHz that contains every resonance: (chi_f (L - 1), 0) for chi_f < 0 (the window of ``delta_range='auto'``)."""
        r = self.resonant_detunings()
        return float(min(r.min(), 0.0)), float(max(r.max(), 0.0))

    def dynamical_phase(self, delta):
        """Dynamical phase phi_f of |f> in one sideband pulse (radians, not wrapped): the pulse in the dispersive frame is
        exp(-i phi_f P_f) times the rotating-frame propagator, phi_f = 2 pi omega_d t_SB with omega_d = stark_f + chi_f (L - 1) - delta
        (the frequency of the drive; the boundary transition is resonant for delta = 0)."""
        return -TWO_PI * (np.asarray(delta, float) + self._c['Lam0']) * self.t_sb(delta)

    def _frame(self, delta, M=None):
        """Phase vector F (length 3 M) that takes the rotating-frame sideband propagator to the dispersive frame: 1 on g and e, exp(-i phi_f) on f."""
        if not self.device.keep_dynamical_phase: return None
        M = self.M if M is None else M
        F = np.ones(3 * M, complex); F[2 * M:] = np.exp(-1j * float(self.dynamical_phase(delta)))
        return F

    # ------------------------------------------------------------------------------------------ pulses
    def _ge(self, c, theta, phi, grad=False):
        """GE pulse: returns U (and dU/dtheta, dU/dphi when ``grad``)."""
        om, tg = self.device.om_ge, 1.0 / (2 * self.device.om_ge)
        e = np.exp(1j * phi)
        A = e * c['A_ge']; S = A + A.conj().T
        H = c['H_ge0'] + 0.5 * om * (theta / np.pi) * S
        if not grad: return sla.expm(-1j * TWO_PI * tg * H)
        dA_th = -1j * TWO_PI * tg * 0.5 * om / np.pi * S
        dA_ph = -1j * TWO_PI * tg * 0.5 * om * (theta / np.pi) * (1j * A - 1j * A.conj().T)
        U, (dth, dph) = _expm_with_derivatives(H, tg, [dA_th, dA_ph])
        return U, dth, dph

    def _sb(self, c, phi, delta, grad=False):
        """SB pulse in the dispersive frame, U = F U_rot with U_rot = exp(-i 2 pi H t) the rotating-frame propagator and F the frame phase of |f>
        (only with ``keep_dynamical_phase``): returns U (and dU/dphi, dU/ddelta when ``grad``)."""
        eps, d = self.device.eps, self.cutoff
        e = np.exp(1j * phi)
        Bm = e * c['B']; S = Bm + Bm.conj().T
        H = c['Hsb0'] + (delta + c['Lam0']) * c['Pf'] + eps * S
        t = float(self.t_sb(delta))
        F = self._frame(delta, c['M'])
        if not grad:
            U = sla.expm(-1j * TWO_PI * t * H)
            return U if F is None else F[:, None] * U
        dA_ph = -1j * TWO_PI * t * eps * (1j * Bm - 1j * Bm.conj().T)
        dt = -delta / (8 * (d * eps ** 2 + delta ** 2 / 4) ** 1.5)
        dA_dl = -1j * TWO_PI * (dt * H + t * c['Pf'])
        U, (dph, ddl) = _expm_with_derivatives(H, t, [dA_ph, dA_dl])
        if F is not None:                      # F = exp(i 2 pi (delta + Lam0) t) on the f rows: dF/ddelta = i 2 pi (t + (delta + Lam0) dt/ddelta) F
            dtheta = TWO_PI * (t + (delta + c['Lam0']) * dt)
            dF = np.zeros_like(F); dF[2 * c['M']:] = 1j * dtheta * F[2 * c['M']:]          # F is constant (1) on the g and e rows
            ddl = F[:, None] * ddl + dF[:, None] * U
            U = F[:, None] * U; dph = F[:, None] * dph
        return U, dph, ddl

    # public single-pulse accessors (matrices on the simulated space of dimension 3 (L + 1), index j*M + n)
    def ge_pulse(self, theta, phi=0.0):
        """Unitary of GE(theta, phi) on the simulated space."""
        return self._ge(self._c, float(theta), float(phi))

    def ef_pulse(self):
        """Unitary of the fixed EF(pi) pulse."""
        return self._Uef.copy()

    def sb_pulse(self, phi=0.0, delta=0.0):
        """Unitary of SB(2 pi, phi, delta) on the simulated space (duration ``t_sb(delta)``), in the dispersive frame: it contains the dynamical
        phase of |f> unless the device has ``keep_dynamical_phase=False``."""
        return self._sb(self._c, float(phi), float(delta))

    def index(self, j, n):
        """Basis index of |j, n> (j = 0, 1, 2 for g, e, f) on the simulated space."""
        return j * self.M + n

    def boundary_return(self, phi=0.0, delta=0.0):
        """Probability that the boundary state |f, L-1> is back in |f, L-1> after one sideband pulse; 1 for every delta
        (the 2 pi condition of Eq. (3))."""
        U = self.sb_pulse(phi, delta); i = self.index(2, self.cutoff - 1)
        return float(abs(U[i, i]) ** 2)

    def _steps(self, x, depth, cutoff=None):
        """The circuit as a list of (H, t, F): the Hamiltonian H (MHz), the duration t (us) and the frame phase vector F applied after the pulse
        (the diagonal phase of the legacy EF pulse after the EF pulses, the dynamical phase of |f> after the sideband pulses; None otherwise)."""
        M = self.M if cutoff is None else int(cutoff)
        c = self._consts(M); dev = self.device
        x = self._phys(x)[0]; out = []
        for j in range(depth):
            th, phq, phs, dl = x[4 * j:4 * j + 4]
            A = np.exp(1j * phq) * c['A_ge']; B = np.exp(1j * phs) * c['B']
            Hge = c['H_ge0'] + 0.5 * dev.om_ge * (th / np.pi) * (A + A.conj().T)
            Hsb = c['Hsb0'] + (dl + c['Lam0']) * c['Pf'] + dev.eps * (B + B.conj().T)
            out += [(c['H_ef'], c['t_ef'], c['F_ef']), (Hge, dev.t_ge, None), (c['H_ef'], c['t_ef'], c['F_ef']), (Hsb, float(self.t_sb(dl)), self._frame(dl, M))]
        return out

    def pulse_list(self, x, depth, cutoff=None):
        """The circuit as a list of (H, t) pairs (H in MHz, t in us), in time order: per block EF(pi), GE, EF(pi), SB.

        ``cutoff`` is the number of simulated oscillator levels M (default L + 1, i.e. the control levels plus one guard
        level); use a larger M for convergence checks or Lindblad simulations.  The Hamiltonians have dimension 3 M.  The sideband
        Hamiltonian is the one of the frame of the drive: its propagator ``expm(-2j pi H t)`` is the rotating-frame pulse, and the
        dynamical phase of |f> (``device.keep_dynamical_phase``) and the legacy EF phase (``device.ef_phase``) are not part of H: use
        :meth:`circuit_matrix` for the full circuit or :meth:`pulse_steps` for the triples (H, t, F).
        """
        return [(H, t) for H, t, _ in self._steps(x, depth, cutoff)]

    def pulse_steps(self, x, depth, cutoff=None):
        """Like :meth:`pulse_list` but with triples (H, t, F): F is the vector of frame phases (length 3 M) to apply after the propagator
        ``expm(-2j pi H t)`` (``psi -> F * psi``), or None."""
        return self._steps(x, depth, cutoff)

    def duration(self, x, depth):
        """Total duration of the circuit in microseconds (per block the two EF pulses, the GE pulse and one sideband pulse)."""
        x = self._phys(x)[0]; dev = self.device
        return float(depth * (2 * dev.t_ef + dev.t_ge) + np.sum(self.t_sb(x[3:4 * depth:4])))

    # ------------------------------------------------------------------------------------------ circuit matrices
    def _layer_unitaries(self, x, depth, grad=False):
        """Pulse propagators per block: [EF, GE, EF, SB] and (when grad) dictionaries of derivatives."""
        c = self._c; Uef = self._Uef; x = self._phys(x)[0]
        Ps, dPs = [], []
        for j in range(depth):
            th, phq, phs, dl = x[4 * j:4 * j + 4]
            if grad:
                Ug, dg_th, dg_ph = self._ge(c, th, phq, True); Us, ds_ph, ds_dl = self._sb(c, phs, dl, True)
                dPs.append({1: (dg_th, dg_ph), 3: (ds_ph, ds_dl)})
            else:
                Ug, Us = self._ge(c, th, phq), self._sb(c, phs, dl)
            Ps.append([Uef, Ug, Uef, Us])
        return Ps, dPs

    def circuit_matrix(self, x, depth):
        """Full unitary on the simulated space, dimension 3(L + 1) (guard level included)."""
        Ps, _ = self._layer_unitaries(x, depth)
        U = np.eye(3 * self.M, dtype=complex)
        for blk in Ps:
            for P in blk: U = P @ U
        return U

    def full_operator(self, x, depth):
        """3L x 3L matrix of the circuit on the control subspace {|j,n>: n < L} (index j*L + n).

        The subspace is invariant at the end of every pulse (the boundary pair returns), so this matrix is unitary
        to machine precision (see :meth:`closure_error`)."""
        U = self.circuit_matrix(x, depth)
        return U[np.ix_(self._keep, self._keep)]

    def ground_block(self, x, depth):
        L = self.cutoff
        return self.circuit_matrix(x, depth)[:L, :L]

    def closure_error(self, x, depth):
        """|| U_c^dag U_c - 1 || for the control-subspace matrix: zero when no population leaks into the guard level."""
        U = self.full_operator(x, depth)
        return float(np.linalg.norm(U.conj().T @ U - np.eye(3 * self.cutoff)))

    def layer_states(self, x, depth, psi0=None):
        """States on the control subspace (3L amplitudes, index j*L + n) before and after every block, shape (depth + 1, 3L).

        Default input: |g, 0>.  Use ``populations_by_level`` to turn them into transmon-level populations."""
        L, M = self.cutoff, self.M
        v = np.zeros(3 * M, complex)
        if psi0 is None: v[0] = 1.0
        else: v[:L] = np.asarray(psi0, complex).ravel()
        Ps, _ = self._layer_unitaries(x, depth)
        states = [v[self._keep].copy()]
        for blk in Ps:
            for P in blk: v = P @ v
            states.append(v[self._keep].copy())
        return np.array(states)

    def populations_by_level(self, states):
        """(n_states, 3) transmon-level populations (g, e, f) of control-subspace states."""
        s = np.abs(np.atleast_2d(states)) ** 2
        return np.stack([s[:, j * self.cutoff:(j + 1) * self.cutoff].sum(1) for j in range(3)], axis=1)

    def train_torch(self, target, depth, kind='unitary', num_starts=64, epochs=1500, lr=0.02, decay_steps=500, decay_rate=0.5, threshold=1e-10,
                    seed=None, verbose=0, torch_device=None, dtype='float64', expm='auto', phase_invariant=True, polish=True, polish_budget=300,
                    polish_top=1, check_every=10, X0=None):
        """Train ``num_starts`` random starts in parallel with PyTorch (Adam; on a GPU with ``torch_device='cuda'``) and return the best one.

        ``kind`` is ``'unitary'`` (target: L x L matrix) or ``'state'`` (target: L amplitudes in the g manifold).  The circuits of all starts are
        built and exponentiated as batches (:class:`qflux.qumode.batched.BatchedThreeLevel`); the parametrization (``theta_bounds``,
        ``delta_range``, ``delta_max``) and the device (dynamical phase, EF phase) are those of this ansatz.  With ``polish=True`` the best
        ``polish_top`` starts are refined with BFGS and the exact gradients of this class (``polish_budget`` iterations), which removes the
        slow final convergence of Adam.  ``dtype='float32'`` is faster on GPUs but limits the loss to about 1e-6; ``expm='taylor'`` replaces
        ``torch.linalg.matrix_exp`` by scaling and squaring (matrix products only; more memory).

        Returns ``(x, history, extras)``: the best parameter vector, the best loss every ``check_every`` epochs, and a dictionary with the final loss of
        every start (``'losses'``), the device used, and the losses before and after the polish."""
        from .batched import BatchedThreeLevel
        bt = BatchedThreeLevel(self, 'torch', torch_device=torch_device, dtype=dtype, expm=expm)
        tgt = np.asarray(target, complex)
        if kind == 'state': tgt = tgt.ravel() / np.linalg.norm(tgt)
        X, losses, history = bt.train(kind, tgt, depth, num_starts=num_starts, epochs=epochs, lr=lr, decay_steps=decay_steps, decay_rate=decay_rate,
                                      threshold=threshold, seed=seed, phase_invariant=phase_invariant, X0=X0, verbose=verbose, check_every=check_every)
        lag = ((lambda x: self.unitary_loss_and_grad(x, depth, tgt, phase_invariant)) if kind == 'unitary' else (lambda x: self.state_loss_and_grad(x, depth, tgt)))
        order = np.argsort(losses)
        best_x, best_l = X[order[0]], float(lag(X[order[0]])[0])
        extras = dict(losses=losses, torch_device=str(bt.ops.device), num_starts=int(len(losses)), dtype=dtype, adam_best_loss=best_l, polished=False)
        if polish:
            from .synthesis import _optimize
            for i in order[:max(1, int(polish_top))]:
                x, _, _ = _optimize(lambda z: lag(z)[0], X[i], polish_budget, 'BFGS', threshold, 0, lag)
                l = float(lag(x)[0])
                if l < best_l: best_x, best_l = x, l
            extras['polished'] = True
        extras['loss'] = best_l
        return np.array(best_x, float), history, extras

    def initial_guess(self, depth, rng):
        """Random start.  Without reparametrization: theta_q, phi_q, phi_SB ~ U(0, 2 pi), delta_SB ~ U(-0.5, 0.5) MHz.  With
        ``theta_bounds`` / ``delta_max`` the variables r are drawn like the manuscript's recipe: r_theta ~ U(-1, 1), r_delta ~ U(-0.2, 0.2);
        with ``delta_range`` r_delta ~ U(-1, 1) (the window is not centred on the boundary resonance)."""
        x = np.empty(4 * depth)
        x[0::4] = rng.uniform(-1, 1, depth) if self.theta_bounds is not None else rng.uniform(0, 2 * np.pi, depth)
        x[1::4] = rng.uniform(0, 2 * np.pi, depth)         # phi_q
        x[2::4] = rng.uniform(0, 2 * np.pi, depth)         # phi_SB
        if self.delta_range is not None: x[3::4] = rng.uniform(-1, 1, depth)           # r = 0 is the middle of the window
        else: x[3::4] = rng.uniform(-0.2, 0.2, depth) if self.delta_max is not None else rng.uniform(-0.5, 0.5, depth)
        return x

    def controls(self, x, depth):
        """Physical controls as a (depth, 4) array: columns theta_q (rad), phi_q, phi_SB, delta_SB (MHz)."""
        return self._phys(x)[0].reshape(depth, 4)

    # ------------------------------------------------------------------------------------------ losses with analytic gradients
    def _forward_backward(self, x, depth):
        Ps, dPs = self._layer_unitaries(x, depth, grad=True)
        flat = [P for blk in Ps for P in blk]
        return flat, dPs

    @staticmethod
    def _param_slots(depth):
        """Yield (pulse index in the flat list, local derivative index, parameter index) for the 4*depth controls."""
        for j in range(depth):
            yield 4 * j + 1, (1, 0), 4 * j          # GE: d/dtheta
            yield 4 * j + 1, (1, 1), 4 * j + 1      # GE: d/dphi
            yield 4 * j + 3, (3, 0), 4 * j + 2      # SB: d/dphi
            yield 4 * j + 3, (3, 1), 4 * j + 3      # SB: d/ddelta

    def state_loss_and_grad(self, x, depth, psi):
        """Infidelity 1 - |<psi| U |g,0>|^2 and its gradient (psi: L amplitudes in the g manifold)."""
        L, D = self.cutoff, 3 * self.M
        t = np.zeros(D, complex); t[:L] = np.asarray(psi, complex).ravel()
        flat, dPs = self._forward_backward(x, depth)
        K = len(flat)
        v = [np.zeros(D, complex)]; v[0][0] = 1.0
        for P in flat: v.append(P @ v[-1])
        w = [None] * (K + 1); w[K] = t.conj()
        for k in range(K, 0, -1): w[k - 1] = w[k] @ flat[k - 1]
        amp = np.vdot(t, v[K])
        g = np.zeros(4 * depth)
        for k, (blk, loc), p in self._param_slots(depth):
            dP = dPs[k // 4][blk][loc]
            g[p] = -2.0 * np.real(np.conj(amp) * (w[k + 1] @ (dP @ v[k])))
        fac = self._phys(x)[1]
        if fac is not None: g *= fac
        return float(1.0 - abs(amp) ** 2), g

    def unitary_loss_and_grad(self, x, depth, V, phase_invariant=True):
        """Unitary-synthesis loss and gradient for an L x L target V.

        phase_invariant=True (default): (1/L^2) min_phi ||V - e^{i phi} U_gg||^2 = (L + ||U_gg||^2 - 2|Tr V^dag U_gg|) / L^2
        (a global phase is unobservable); False: the package-wide (1/L^2) ||V - U_gg||^2."""
        L, D = self.cutoff, 3 * self.M
        V = np.asarray(V, complex)
        flat, dPs = self._forward_backward(x, depth)
        K = len(flat)
        R = [np.eye(D, dtype=complex)[:, :L]]
        for P in flat: R.append(P @ R[-1])
        S = [None] * (K + 1); S[K] = np.eye(D, dtype=complex)[:L, :]
        for k in range(K, 0, -1): S[k - 1] = S[k] @ flat[k - 1]
        U = R[K][:L, :]
        if phase_invariant:
            T = np.sum(V.conj() * U); aT = abs(T)
            f = (L + np.sum(np.abs(U) ** 2) - 2 * aT) / L ** 2
            phase = T / aT if aT > 1e-14 else 1.0
        else:
            f = np.sum(np.abs(V - U) ** 2) / L ** 2
        g = np.zeros(4 * depth)
        for k, (blk, loc), p in self._param_slots(depth):
            dU = S[k + 1] @ (dPs[k // 4][blk][loc] @ R[k])
            if phase_invariant:
                dT = np.sum(V.conj() * dU)
                g[p] = (2 * np.real(np.sum(U.conj() * dU)) - 2 * np.real(np.conj(phase) * dT)) / L ** 2
            else:
                g[p] = 2 * np.real(np.sum((U - V).conj() * dU)) / L ** 2
        fac = self._phys(x)[1]
        if fac is not None: g *= fac
        return float(f), g

    # ------------------------------------------------------------------------------------------ classification head
    def classifier_probabilities(self, x, depth, psi):
        """p(1|x) = <psi| U^dag Pi_g U |psi> for inputs psi in the transmon-ground manifold (rows of ``psi``: L amplitudes, levels
        0..L-1); Pi_g sums all simulated |g, n> (no postselection).  Returns an array of shape (B,)."""
        L, M = self.cutoff, self.M
        psi = np.atleast_2d(np.asarray(psi, complex))
        W = self.circuit_matrix(x, depth)[:M, :L]
        out = psi @ W.T
        return np.sum(np.abs(out) ** 2, axis=1)

    def classifier_loss_and_grad(self, x, depth, psi, y, clip=1e-7):
        """Mean Bernoulli negative log-likelihood of p(1|x) for labels ``y`` in {0, 1}, and its gradient with respect to the
        parameter vector (analytic; includes the chain rule of ``delta_max`` / ``theta_bounds``)."""
        L, M, D = self.cutoff, self.M, 3 * self.M
        psi = np.atleast_2d(np.asarray(psi, complex)); y = np.asarray(y, float)
        flat, dPs = self._forward_backward(x, depth)
        K = len(flat)
        R = [np.eye(D, dtype=complex)[:, :L]]
        for P in flat: R.append(P @ R[-1])
        S = [None] * (K + 1); S[K] = np.eye(D, dtype=complex)[:M, :]
        for k in range(K, 0, -1): S[k - 1] = S[k] @ flat[k - 1]
        out = psi @ R[K][:M, :].T
        p = np.sum(np.abs(out) ** 2, axis=1); pc = np.clip(p, clip, 1 - clip); B = len(y)
        loss = float(-np.mean(y * np.log(pc) + (1 - y) * np.log(1 - pc)))
        dLdp = (-y / pc + (1 - y) / (1 - pc)) / B
        dLdp[(p <= clip) | (p >= 1 - clip)] = 0.0
        g = np.zeros(4 * depth)
        for k, (blk, loc), q in self._param_slots(depth):
            dW = S[k + 1] @ (dPs[k // 4][blk][loc] @ R[k])                  # (M, L): derivative of the ground block of U
            dp = 2 * np.real(np.sum(out.conj() * (psi @ dW.T), axis=1))
            g[q] = np.sum(dLdp * dp)
        fac = self._phys(x)[1]
        if fac is not None: g *= fac
        return loss, g

    # ------------------------------------------------------------------------------------------ open-system evaluation
    def collapse_ops(self, scale=1.0, cutoff=None):
        """The five collapse operators (rates multiplied by ``scale``): relaxation e->g and f->e, dephasing of e and f
        (sqrt(2/Tphi) |e><e|, sqrt(2/Tphi) |f><f|) and oscillator loss a/sqrt(T1_osc)."""
        if scale == 0: return []
        c = self._consts(self.M if cutoff is None else int(cutoff)); dev = self.device; s = scale
        return [np.sqrt(s / dev.T1_ge) * c['T01'], np.sqrt(s / dev.T1_ef) * c['T12'],
                np.sqrt(2 * s / dev.Tphi_ge) * c['P'][1], np.sqrt(2 * s / dev.Tphi_ef) * c['P'][2],
                np.sqrt(s / dev.T1_osc) * c['a_full']]

    @staticmethod
    def _dissipator(cops, D):
        I = sps.identity(D, format='csr', dtype=complex); Ls = sps.csr_matrix((D * D, D * D), dtype=complex)
        for cop in cops:
            cop = sps.csr_matrix(cop); cdc = cop.conj().T @ cop
            Ls = Ls + sps.kron(cop, cop.conj()) - 0.5 * sps.kron(cdc, I) - 0.5 * sps.kron(I, cdc.T)
        return Ls.tocsr()

    @staticmethod
    def _liouvillian(H, Dis):
        D = H.shape[0]; I = sps.identity(D, format='csr', dtype=complex); Hs = sps.csr_matrix(H)
        return (-1j * TWO_PI * (sps.kron(Hs, I) - sps.kron(I, Hs.T)) + Dis).tocsr()

    def lindblad_generator(self, H, scale=1.0, cutoff=None):
        """Sparse Lindblad generator (row-major vectorization) of a Hamiltonian H (MHz, dimension 3 M): -i 2 pi [H, .] plus the
        device's dissipator at strength ``scale``.  Use ``scipy.sparse.linalg.expm_multiply(L * t, v)`` to propagate."""
        M = self.M if cutoff is None else int(cutoff)
        return self._liouvillian(np.asarray(H, complex), self._dissipator(self.collapse_ops(scale, M), 3 * M))

    def ground_projector(self, cutoff=None):
        """Projector Pi_g onto the transmon-ground manifold (all simulated oscillator levels), dimension 3 M."""
        return self._consts(self.M if cutoff is None else int(cutoff))['P'][0].copy()

    def heisenberg_observable(self, x, depth, obs=None, scale=1.0, cutoff=None):
        """Observable propagated *backwards* through the noisy circuit: O = E^dagger[obs], so that Tr(obs E(rho)) = Tr(O rho)
        for every input rho.  Default ``obs`` = the ground projector.  For a shared circuit (e.g. a classifier head) one backward
        propagation replaces one forward propagation per input."""
        M = self.M if cutoff is None else int(cutoff); D = 3 * M
        obs = self.ground_projector(M) if obs is None else np.asarray(obs, complex)
        Dis = self._dissipator(self.collapse_ops(scale, M), D)
        v = obs.reshape(-1).astype(complex)
        for H, t, F in reversed(self._steps(x, depth, M)):
            if F is not None: v = (F.conj()[:, None] * v.reshape(D, D) * F[None, :]).reshape(-1)       # O -> F^dagger O F (the frame phase acts after the pulse)
            v = expm_multiply(self._liouvillian(H, Dis).conj().T * t, v)
        return v.reshape(D, D)

    def evolve_density(self, x, depth, rho0, scale=1.0, cutoff=None):
        """Evolve a (not necessarily Hermitian) operator ``rho0`` of dimension 3 M through the circuit with the Lindblad equation.

        ``cutoff`` = number of simulated oscillator levels M (default L + 1); rho0 must have dimension 3 M.  Row-major
        vectorization is used; every pulse is propagated with ``expm_multiply`` (no superoperator exponential)."""
        M = self.M if cutoff is None else int(cutoff); D = 3 * M
        rho0 = np.asarray(rho0, complex)
        if rho0.shape != (D, D): raise ValueError(f"rho0 must be {D} x {D} for cutoff={M}")
        Dis = self._dissipator(self.collapse_ops(scale, M), D)
        v = rho0.reshape(-1)
        for H, t, F in self._steps(x, depth, M):
            v = expm_multiply(self._liouvillian(H, Dis) * t, v)
            if F is not None: v = (F[:, None] * v.reshape(D, D) * F.conj()[None, :]).reshape(-1)       # rho -> F rho F^dagger (the dissipators are invariant under it)
        return v.reshape(D, D)

    def _embed_g(self, psi, M):
        v = np.zeros(3 * M, complex); v[:len(psi)] = np.asarray(psi, complex).ravel(); return v

    def noisy_state_fidelity(self, x, depth, target, scale=1.0, cutoff=None):
        """<g,target| rho |g,target> for the circuit applied to |g,0> with Lindblad noise of strength ``scale``."""
        M = self.M if cutoff is None else int(cutoff); D = 3 * M
        tgt = np.asarray(target, complex).ravel(); tgt = tgt / np.linalg.norm(tgt)
        r0 = np.zeros((D, D), complex); r0[0, 0] = 1
        rho = self.evolve_density(x, depth, r0, scale, M)
        t = self._embed_g(tgt, M)
        return float(np.real(t.conj() @ rho @ t))

    def noisy_process_fidelity(self, x, depth, V, scale=1.0, cutoff=None):
        """Process fidelity of the ground-block channel with respect to the unitary V:
        F_pro = (1/L^2) sum_{m,n} <V m| E(|g,m><g,n|) |V n>  (global phase cancels).  The average gate fidelity of the
        L-dimensional channel is (L F_pro + 1)/(L + 1).  Costs L^2 Lindblad evolutions."""
        M = self.M if cutoff is None else int(cutoff); D = 3 * M; L = self.cutoff
        V = np.asarray(V, complex)
        cols = [self._embed_g(V[:, m], M) for m in range(L)]
        tot = 0.0
        for m in range(L):
            for n in range(L):
                r0 = np.zeros((D, D), complex); r0[m, n] = 1
                out = self.evolve_density(x, depth, r0, scale, M)
                tot += cols[m].conj() @ out @ cols[n]
        return float(np.real(tot) / L ** 2)
