"""
Python = data receiver + Fortran caller. All heavy computation lives in src/eof_core.f90.
Input : numeric CSV, rows = time, columns = spatial points (already clean, no NaN).
Usage : python main.py data.csv
"""
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).parent

# 1. Compile Fortran into a Python module (once; cached as a .so file)
sys.path.insert(0, str(ROOT))
try:
    import eof_core
except ImportError:
    subprocess.run([sys.executable, "-m", "numpy.f2py", "-c", "src/eof_core.f90",
                    "-m", "eof_core"], cwd=ROOT, check=True)
    import eof_core

# 2. Receive data from CSV -> float64 array in Fortran (column-major) order
X = np.asfortranarray(np.loadtxt(sys.argv[1], delimiter=",", dtype=np.float64))
assert np.isfinite(X).all(), "CSV still contains NaN/inf, clean it first"
nt = X.shape[0]

# 3. Send to Fortran: covariance matrix (nt x nt)
C = eof_core.covariance(X)

# 4. Eigendecomposition of the small matrix (numpy), take mode 1 (largest)
lam, vec = np.linalg.eigh(C)
pc1 = vec[:, -1] / vec[:, -1].std()               # standardized PC1

# 5. Send to Fortran again: loading pattern
L = eof_core.loadings(X, np.asfortranarray(pc1[:, None]))

print(f"EOF1 variance: {lam[-1] / lam.sum() * 100:.1f}%")
print(f"PC1 : {pc1.shape}, loading: {L.shape}")
