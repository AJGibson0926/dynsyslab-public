"""Remote probe: prints the Python version and imports the packages the remote_ok tools need.

Run through the relay as `tool:remote_probe` (tools/jobs/remote_probe.json) to confirm a worker is ready.
"""
import importlib
import platform
import sys

for name in ("numpy", "scipy", "matplotlib", "mpmath", "sympy"):
    try:
        module = importlib.import_module(name)
        print(f"{name} {getattr(module, '__version__', '?')}")
    except Exception as error:  # report, never fail: the point is to see what is missing
        print(f"{name} MISSING ({error.__class__.__name__})")
print("python", sys.version.replace("\n", " "))
print("platform", platform.platform())
