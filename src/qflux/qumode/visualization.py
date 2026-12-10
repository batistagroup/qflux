"""Matplotlib figures for qumode simulations (matplotlib is imported lazily)."""
import numpy as np
from . import analysis


def _plt():
    import matplotlib.pyplot as plt
    return plt


def plot_wigner(state, cutoff, ax=None, lim=4, title='', vmax=None, colorbar=False):
    plt = _plt()
    if ax is None: _, ax = plt.subplots(figsize=(4, 3.6))
    xvec, W = analysis.wigner(state, cutoff, np.linspace(-lim, lim, 61))
    vmax = vmax or max(np.abs(W).max(), 1e-12)
    im = ax.imshow(W, origin='lower', extent=[-lim, lim, -lim, lim], cmap='RdBu_r', vmin=-vmax, vmax=vmax)
    ax.set_xlabel('x'); ax.set_ylabel('p'); ax.set_title(title, fontsize=10)
    if colorbar: ax.figure.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    return ax


def plot_output_state(psi, cutoff, nmax=6):
    """Joint photon-number distribution, marginals and Schmidt spectrum of a two-mode pure state."""
    plt = _plt()
    c = np.asarray(psi, complex).reshape(cutoff, cutoff); P = np.abs(c) ** 2
    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    im = ax[0].imshow(np.log10(P[:nmax, :nmax] + 1e-14), origin='lower', cmap='viridis')
    ax[0].set_xlabel('$n_2$'); ax[0].set_ylabel('$n_1$'); ax[0].set_title(r'$\log_{10}P(n_1,n_2)$'); fig.colorbar(im, ax=ax[0], fraction=0.046, pad=0.04)
    n = np.arange(nmax)
    ax[1].bar(n - 0.2, P.sum(1)[:nmax], 0.4, label='mode 1'); ax[1].bar(n + 0.2, P.sum(0)[:nmax], 0.4, label='mode 2')
    ax[1].set_yscale('log'); ax[1].set_xlabel('photon number'); ax[1].legend(); ax[1].set_title('photon-number distributions')
    lam = analysis.schmidt_spectrum(psi, cutoff)
    ax[2].bar(np.arange(4), lam[:4]); ax[2].set_yscale('log'); ax[2].set_xlabel('Schmidt index')
    ax[2].set_title(f'Schmidt spectrum (S = {analysis.entanglement_entropy(psi, cutoff):.4f})')
    plt.tight_layout()
    return fig


def plot_populations(times, populations, labels=None, exact=None, ax=None, ylabel='population'):
    """Populations versus time; ``exact`` is an optional (times, array) pair drawn as lines."""
    plt = _plt()
    if ax is None: _, ax = plt.subplots(figsize=(6, 4))
    populations = np.asarray(populations)
    for k in range(populations.shape[1]):
        lab = labels[k] if labels else None
        if exact is not None: ax.plot(exact[0], exact[1][:, k], '-', color=f'C{k}', lw=1.2)
        ax.plot(times, populations[:, k], 'o', color=f'C{k}', ms=4, label=lab)
    ax.set_xlabel('time'); ax.set_ylabel(ylabel)
    if labels: ax.legend(fontsize=8)
    return ax


def plot_trotter_convergence(conv):
    """Log-log plot of the errors returned by ``Qumode.trotter_convergence``."""
    plt = _plt()
    steps = np.asarray(conv['steps'])
    keys = [k for k in conv if k != 'steps']
    fig, ax = plt.subplots(1, len(keys), figsize=(5.2 * len(keys), 3.8))
    ax = np.atleast_1d(ax)
    for a_, k in zip(ax, keys):
        err = np.maximum(np.asarray(conv[k]), 1e-16)
        a_.loglog(steps, err, 'o-', label='Trotter circuit')
        a_.loglog(steps, err[0] * steps[0] / steps, 'k--', lw=0.8, label=r'$\propto 1/n$')
        a_.set_xticks(steps); a_.set_xticklabels(steps); a_.minorticks_off()
        a_.set_xlabel('Trotter layers $n$'); a_.set_ylabel(k); a_.legend(fontsize=8)
    plt.tight_layout()
    return fig


def plot_synthesis(result, wigner_lim=4):
    """Figures for a ``SynthesisResult``: loss history, Wigner functions and parameters (state) or matrix elements (unitary)."""
    plt = _plt()
    A = result.ansatz
    L = result.cutoff
    fig, ax = plt.subplots(1, 4, figsize=(17, 3.8))
    ax[0].semilogy(result.history); ax[0].set_xlabel('iteration'); ax[0].set_ylabel('loss')
    ax[0].set_title(f"{A.name}: {result.depth} blocks, {result.n_params} parameters")
    if result.kind == 'state':
        out = result.prepared_state()
        vmax = max(np.abs(analysis.wigner(result.target, L)[1]).max(), 1e-12)
        plot_wigner(result.target, L, ax[1], wigner_lim, 'target state', vmax)
        plot_wigner(out, L, ax[2], wigner_lim, f'prepared state (F = {result.fidelity:.6f})', vmax)
        if A.name == 'ecd-rot':
            beta = A.amplitudes(result.params, result.depth)
            sc = ax[3].scatter(beta.real, beta.imag, c=np.arange(result.depth), cmap='viridis', s=60)
            ax[3].plot(beta.real, beta.imag, color='gray', lw=0.6); ax[3].set_aspect('equal', 'datalim')
            ax[3].set_xlabel(r'Re $\beta_j$'); ax[3].set_ylabel(r'Im $\beta_j$'); ax[3].set_title('ECD amplitudes (colour = block)')
            fig.colorbar(sc, ax=ax[3], fraction=0.046, pad=0.04)
        elif A.name == 'snap-disp':
            th = A.phases(result.params, result.depth)[:, 1:] % (2 * np.pi)
            im = ax[3].imshow(th, aspect='auto', cmap='twilight', vmin=0, vmax=2 * np.pi, extent=[0.5, L - 0.5, result.depth + 0.5, 0.5])
            ax[3].set_xlabel('Fock level n'); ax[3].set_ylabel('block'); ax[3].set_title(r'SNAP phases $\theta_n$')
            fig.colorbar(im, ax=ax[3], fraction=0.046, pad=0.04)
        elif A.name == 'sideband3':
            pops = A.populations_by_level(A.layer_states(result.params, result.depth))
            for j, lab in enumerate('gef'): ax[3].plot(pops[:, j], 'o-', ms=4, label=f'transmon in {lab}')
            ax[3].set_xlabel('blocks applied'); ax[3].set_ylabel('population'); ax[3].legend(fontsize=8)
            ax[3].set_title(f'transmon populations ({A.duration(result.params, result.depth):.2f} us)')
        else:
            ax[3].axis('off')
    else:
        V, U = result.target, result.block()
        vmax = max(np.abs(V).max(), np.abs(U).max())
        ax[1].imshow(np.abs(V), vmin=0, vmax=vmax); ax[1].set_title(r'target $|V_{nm}|$')
        im = ax[2].imshow(np.abs(U), vmin=0, vmax=vmax); ax[2].set_title(r'synthesized $|U_{nm}|$'); fig.colorbar(im, ax=ax[2], fraction=0.046, pad=0.04)
        im = ax[3].imshow(np.abs(V - U), cmap='magma'); ax[3].set_title(f'error (F = {result.fidelity:.5f})'); fig.colorbar(im, ax=ax[3], fraction=0.046, pad=0.04)
    plt.tight_layout()
    return fig


def compare_synthesis(results, labels=None):
    """Learning curves and final losses of several ``SynthesisResult`` objects."""
    plt = _plt()
    labels = labels or [f"{r.ansatz.name} ({r.depth} blocks)" for r in results]
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
    for r, lab in zip(results, labels): ax[0].semilogy(r.history, label=lab)
    ax[0].set_xlabel('iteration'); ax[0].set_ylabel('loss'); ax[0].legend(fontsize=8)
    ax[1].bar(range(len(results)), [max(r.loss, 1e-17) for r in results]); ax[1].set_yscale('log')
    ax[1].set_xticks(range(len(results))); ax[1].set_xticklabels(labels, rotation=20, fontsize=8); ax[1].set_ylabel('final loss')
    plt.tight_layout()
    return fig


def plot_leakage(ansatz, xmax=2.5, n=501):
    """Retained probability and boundary element of a single sideband pulse versus its angle (units of the closing angle)."""
    plt = _plt()
    x = np.linspace(0, xmax, n)
    worst, avg, bnd = ansatz.leakage_curve(x)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4))
    ax[0].plot(x, avg, label='average over inputs'); ax[0].plot(x, worst, label='worst case')
    for m in range(1, int(xmax) + 1): ax[0].axvline(m, color='gray', ls=':')
    ax[0].set_xlabel(r'$\theta/(2\pi/\sqrt{L})$'); ax[0].set_ylabel('probability retained'); ax[0].legend()
    ax[1].plot(x, bnd); ax[1].axhline(-1, color='gray', ls=':'); ax[1].set_xlabel(r'$\theta/(2\pi/\sqrt{L})$')
    ax[1].set_ylabel(r'$\langle1,L-1|V_s|1,L-1\rangle$')
    plt.tight_layout()
    return fig


def plot_sideband_circuit(result):
    """Trained angles and singular values of the qubit-ground block of a sideband synthesis result."""
    plt = _plt()
    A, d = result.ansatz, result.depth
    x = result.params
    fig, ax = plt.subplots(1, 3, figsize=(15, 3.8))
    ax[0].semilogy(result.history); ax[0].set_xlabel('epoch'); ax[0].set_ylabel('loss')
    for k, name in enumerate([r'carrier $\theta$', r'carrier $\varphi$', r'sideband $\varphi$']):
        ax[1].plot(x[k * d:(k + 1) * d] % (2 * np.pi), 'o-', ms=3, lw=0.6, label=name)
    ax[1].legend(fontsize=8); ax[1].set_xlabel('block'); ax[1].set_title(f"closure error {A.closure_error(x, d):.1e}")
    ax[2].bar(range(result.cutoff), np.linalg.svd(result.block(), compute_uv=False)); ax[2].set_ylim(0, 1.1)
    ax[2].set_title('singular values of the qubit-ground block')
    plt.tight_layout()
    return fig

def plot_state_comparison(result, nmax=None):
    """Bar plot of the Fock populations of the target state and of the state prepared by a state-preparation ``SynthesisResult``."""
    plt = _plt()
    L = result.cutoff
    nmax = nmax or L
    tgt, out = np.abs(result.target) ** 2, np.abs(result.prepared_state()) ** 2
    fig, ax = plt.subplots(figsize=(6, 3.6))
    n = np.arange(nmax); w = 0.4
    ax.bar(n - w / 2, tgt[:nmax], w, label='target'); ax.bar(n + w / 2, out[:nmax], w, label='prepared')
    ax.set_xlabel('Fock number n'); ax.set_ylabel(r'$|c_n|^2$'); ax.set_xticks(n); ax.legend()
    ax.set_title(f"{result.ansatz.name}, {result.depth} blocks (F = {result.fidelity:.6f})")
    plt.tight_layout()
    return fig


def plot_sideband3_circuit(result):
    """Trained controls, transmon populations and closure diagnostics of a three-level sideband synthesis result
    (``ansatz='sideband3'``): loss history; the angles theta_q, phi_q, phi_SB per block; the detuning delta_SB per block;
    and, for a state, the transmon populations after every block (for a unitary, the singular values of the qubit-ground block)."""
    plt = _plt()
    A, d = result.ansatz, result.depth
    c = A.controls(result.params, d)
    fig, ax = plt.subplots(1, 4, figsize=(17, 3.8))
    ax[0].semilogy(result.history); ax[0].set_xlabel('iteration'); ax[0].set_ylabel('loss')
    ax[0].set_title(f'{d} blocks, {result.n_params} controls, F = {result.fidelity:.5f}')
    for k, name in enumerate([r'$\theta_q$', r'$\varphi_q$', r'$\varphi_{SB}$']):
        ax[1].plot(c[:, k] % (2 * np.pi), 'o-', ms=3, lw=0.6, label=name)
    ax[1].legend(fontsize=8); ax[1].set_xlabel('block'); ax[1].set_ylabel(r'angle (rad, mod $2\pi$)'); ax[1].set_title('carrier / sideband angles')
    ax[2].bar(range(d), c[:, 3]); ax[2].set_xlabel('block'); ax[2].set_ylabel(r'$\delta_{SB}$ (MHz)')
    ax[2].set_title(f'sideband detunings; closure error {A.closure_error(result.params, d):.1e}')
    if result.kind == 'state':
        pops = A.populations_by_level(A.layer_states(result.params, d))
        for j, lab in enumerate('gef'): ax[3].plot(pops[:, j], 'o-', ms=4, label=f'transmon in {lab}')
        ax[3].set_xlabel('blocks applied'); ax[3].set_ylabel('population'); ax[3].legend(fontsize=8)
        ax[3].set_title(f'duration {A.duration(result.params, d):.2f} us')
    else:
        ax[3].bar(range(result.cutoff), np.linalg.svd(result.block(), compute_uv=False)); ax[3].set_ylim(0, 1.1)
        ax[3].set_title(f'singular values of the qubit-ground block ({A.duration(result.params, d):.2f} us)')
    plt.tight_layout()
    return fig
