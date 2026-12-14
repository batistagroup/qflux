"""Check the PyTorch (and GPU) setup for the batched training of the three-level ansatz (method='adam').

    python examples/check_torch_setup.py [--device cuda] [--starts 256] [--depth 8]

It reports the PyTorch version and the devices, checks that the batched circuits and the autograd gradients agree with the sequential
exact-gradient code of qflux.qumode, times the training step for ``--starts`` random starts and runs a short synthesis.  Every check prints
PASS or FAIL and the script exits with 0 only if all checks pass.  Run it once on every machine (CPU and GPU) before a long search."""
import argparse
import sys
import time

import numpy as np

NO_TORCH = """PyTorch is not installed.  Install it for your system from https://pytorch.org (the 'Get Started' selector gives the command for your operating
system and CUDA version), for example

    pip install torch                       # CPU only, or the default wheel of your platform
    # for a GPU use the command that the selector shows, e.g.  pip install torch --index-url https://download.pytorch.org/whl/cu121

then check with   python -c "import torch; print(torch.__version__, torch.cuda.is_available())"   (the second value is True when a GPU is usable).
In Google Colab, PyTorch is preinstalled: choose Runtime > Change runtime type > GPU."""


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--device", default=None, help="'cuda', 'cuda:1' or 'cpu' (default: every available device)")
    ap.add_argument("--starts", type=int, default=256, help="random starts of the timing test")
    ap.add_argument("--depth", type=int, default=8)
    a = ap.parse_args(argv)
    try:
        import torch
    except ImportError:
        print(NO_TORCH); return 1
    import qflux.qumode as qm
    from qflux.qumode import BatchedThreeLevel, Qumode, ThreeLevelDevice, ThreeLevelSidebandAnsatz
    ok = True

    def report(name, passed, detail=""):
        nonlocal ok
        ok = ok and passed
        print("%-5s %s %s" % ("PASS" if passed else "FAIL", name, detail))

    print("qflux.qumode %s | PyTorch %s | CUDA available: %s" % (qm.__version__, torch.__version__, torch.cuda.is_available()))
    if torch.cuda.is_available():
        for i in range(torch.cuda.device_count()): print("  GPU %d: %s" % (i, torch.cuda.get_device_name(i)))
    devices = [a.device] if a.device else (["cpu"] + (["cuda"] if torch.cuda.is_available() else []))
    rng = np.random.default_rng(0)
    L, depth = 4, 3
    A = ThreeLevelSidebandAnsatz(L, ThreeLevelDevice(), delta_range="auto", theta_bounds=(0.3, 6.0))
    X = np.stack([A.initial_guess(depth, rng) for _ in range(4)])
    V = np.linalg.qr(rng.normal(size=(L, L)) + 1j * rng.normal(size=(L, L)))[0]
    for dev in devices:
        for expm in ("builtin", "taylor"):
            tag = "[%s, expm=%s]" % (dev, expm)
            try:
                bt = BatchedThreeLevel(A, "torch", torch_device=dev, expm=expm)
                Xt = torch.tensor(X, dtype=torch.float64, device=bt.ops.device, requires_grad=True)
                err = max(np.abs(bt.circuit(Xt, depth).detach().cpu().numpy()[b] - A.circuit_matrix(X[b], depth)).max() for b in range(len(X)))
                report("batched circuits equal the sequential code " + tag, err < 1e-9, "(max deviation %.1e)" % err)
                loss = bt.unitary_loss(Xt, depth, V); loss.sum().backward()
                g = Xt.grad.detach().cpu().numpy()
                gerr = max(np.abs(g[b] - A.unitary_loss_and_grad(X[b], depth, V)[1]).max() for b in range(len(X)))
                report("autograd gradient equals the exact gradient " + tag, gerr < 1e-6, "(max deviation %.1e)" % gerr)
            except Exception as e:                                          # report and go on
                report("batched evaluation " + tag, False, "-> %s: %s" % (type(e).__name__, str(e).splitlines()[0][:100]))
        for dt in ("float64", "float32"):                                    # timing of one training step (forward + backward)
            try:
                ts = ThreeLevelSidebandAnsatz(3, ThreeLevelDevice(), delta_range="auto", theta_bounds=(np.pi / 9, 2 * np.pi))
                bt = BatchedThreeLevel(ts, "torch", torch_device=dev, dtype=dt)
                X0 = np.stack([ts.initial_guess(a.depth, rng) for _ in range(a.starts)])
                Xt = torch.tensor(X0, dtype=bt.ops.rd, device=bt.ops.device, requires_grad=True)
                Vs = Qumode.shift_gate(3)

                def step():
                    bt.unitary_loss(Xt, a.depth, Vs).sum().backward()
                    if bt.ops.device.type == "cuda": torch.cuda.synchronize()
                step(); t0 = time.time()                                    # the first step includes the initialization of CUDA
                for _ in range(5): step()
                per = (time.time() - t0) / 5
                report("timing [%s, %s]" % (dev, dt), True, "%d starts, %d layers: %.0f ms per epoch (forward + backward), about %.0f s for 1500 epochs" % (a.starts, a.depth, per * 1e3, 1500 * per))
            except Exception as e:
                report("timing [%s, %s]" % (dev, dt), False, "-> %s: %s" % (type(e).__name__, str(e).splitlines()[0][:100]))
        try:
            psi = np.array([0, 1, 1], complex) / np.sqrt(2)
            r = Qumode(3).synthesize_state(psi, "sideband3", depth=4, method="adam", num_starts=16, epochs=200, lr=0.05, seed=0, delta_range=(0.0, 0.0),
                                           theta_bounds=(np.pi / 9, 2 * np.pi), torch_device=dev)
            report("short synthesis with method='adam' [%s]" % dev, r.fidelity > 0.99, "(fidelity %.5f on %s)" % (r.fidelity, r.extras["torch_device"]))
        except Exception as e:
            report("short synthesis [%s]" % dev, False, "-> %s: %s" % (type(e).__name__, str(e).splitlines()[0][:100]))
    print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED: see above (an error about matrix_exp: try expm='taylor')")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
