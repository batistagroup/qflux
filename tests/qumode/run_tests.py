"""Minimal test runner for environments without pytest:  python tests/run_tests.py"""
import sys, os, time, types, importlib
try:
    import pytest  # noqa
except ImportError:
    class Skip(Exception): pass
    stub = types.ModuleType('pytest')
    def importorskip(name):
        try: return importlib.import_module(name)
        except ImportError: raise Skip(f'{name} not installed')
    stub.importorskip = importorskip
    sys.modules['pytest'] = stub
    Skip_ = Skip
else:
    Skip_ = pytest.skip.Exception
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_qumode, test_threelevel
failed = 0
for T in (test_qumode, test_threelevel):
  for name in sorted(n for n in dir(T) if n.startswith('test_')):
    t0 = time.time()
    try:
        getattr(T, name)(); print(f'PASS  {name}  ({time.time()-t0:.1f}s)')
    except Skip_ as e:
        print(f'SKIP  {name}  ({e})')
    except Exception as e:
        failed += 1; print(f'FAIL  {name}: {type(e).__name__}: {e}')
print('failures:', failed); sys.exit(1 if failed else 0)
