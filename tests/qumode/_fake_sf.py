# Minimal NumPy stand-in for Strawberry Fields (Fock backend), used ONLY to test notebook plotting/validation cells locally.
import numpy as np, scipy.linalg as sla, types, sys
_cache = {}; _cur = []
def _destroy(N): return np.diag(np.sqrt(np.arange(1, N)), 1).astype(complex)
class _Reg(list): pass
class Program:
    def __init__(self, n): self.n = n; self.ops = []
    @property
    def context(self):
        prog = self
        class C:
            def __enter__(s): _cur.append(prog); return [0, 1][:prog.n]
            def __exit__(s, *a): _cur.pop()
        return C()
class _Op:
    def __init__(self, name, *p): self.name, self.p = name, p
    def __or__(self, regs): _cur[-1].ops.append((self, regs))
def _mk(name): return lambda *p: _Op(name, *p)
ops = types.SimpleNamespace(**{n: _mk(n) for n in ['Ket', 'BSgate', 'Sgate', 'Rgate', 'Dgate', 'Kgate', 'LossChannel']})
def _gate1(name, p, cutoff, pad=30):
    key = (name, p, cutoff)
    if key in _cache: return _cache[key]
    N = cutoff + pad; a = _destroy(N); ad = a.conj().T; n = ad @ a
    if name == 'Dgate': al = p[0] * np.exp(1j * (p[1] if len(p) > 1 else 0)); G = al * ad - np.conj(al) * a
    elif name == 'Sgate': z = p[0] * np.exp(1j * (p[1] if len(p) > 1 else 0)); G = (np.conj(z) * a @ a - z * ad @ ad) / 2
    elif name == 'Rgate': G = 1j * p[0] * n
    elif name == 'Kgate': G = 1j * p[0] * n @ n
    else: G = 0 * n
    U = sla.expm(G)[:cutoff, :cutoff]; _cache[key] = U; return U
def _gate2(p, cutoff, pad=8):
    key = ('BS', p, cutoff)
    if key in _cache: return _cache[key]
    N = cutoff + pad; a = _destroy(N); I = np.eye(N); A = np.kron(a, I); B = np.kron(I, a)
    th, ph = p[0], (p[1] if len(p) > 1 else 0)
    U = sla.expm(th * (np.exp(1j * ph) * A @ B.conj().T - np.exp(-1j * ph) * A.conj().T @ B))
    idx = [i * N + j for i in range(cutoff) for j in range(cutoff)]
    U = U[np.ix_(idx, idx)]; _cache[key] = U; return U
class _State:
    def __init__(s, psi, c): s.psi = psi; s.c = c
    def ket(s): return s.psi.copy()
    def fock_prob(s, n): return float(abs(s.psi[n[0], n[1]]) ** 2)
    def mean_photon(s, mode):
        P = abs(s.psi) ** 2; ns = np.arange(s.c); m = float((P.sum(1 - mode) * ns).sum()); return m, 0.0
class _Result:
    def __init__(s, st): s.state = st
class Engine:
    def __init__(self, backend, backend_options=None): self.c = backend_options['cutoff_dim']
    def run(self, prog):
        c = self.c; psi = None
        for op, regs in prog.ops:
            if op.name == 'Ket': psi = np.array(op.p[0], dtype=complex).reshape(c, c); continue
            if op.name == 'BSgate':
                v = _gate2(op.p, c) @ psi.reshape(-1); psi = v.reshape(c, c)
            elif op.name == 'LossChannel': pass
            else:
                U = _gate1(op.name, op.p, c); mode = regs if isinstance(regs, int) else regs
                psi = U @ psi if mode == 0 else psi @ U.T
        return _Result(_State(psi, c))
__version__ = 'fake'
m = types.ModuleType('strawberryfields'); m.Program = Program; m.Engine = Engine; m.ops = ops; m.__version__ = 'fake'
sys.modules['strawberryfields'] = m; sys.modules['strawberryfields.ops'] = ops
