"""
fortran_mei.py - give the prepared arrays to the group's Fortran code (src/mei_module.f90).

Python does no EOF maths here. It only:
    1. builds mei_module.f90 + its libraries (fsml, stdlib) once, with fpm
    2. wraps 3 Fortran routines with f2py so Python can call them like normal functions
    3. passes each season's arrays in and gets the result arrays back

Fortran routines used (all from src/mei_module.f90, unchanged):
    compute_mei_eof       : EOF analysis -> MEI (PC1), PC2, PC3, explained variance
    compute_corr_with_mei : correlation of every grid column with a time series (loading pattern)
    compute_nino34_index  : mean SST anomaly in the Nino-3.4 box (5S-5N, 170W-120W), a check index

Needs: gfortran, fpm, and numpy + meson + ninja in the Python environment.
"""
import importlib
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import threading
from dataclasses import dataclass
from pathlib import Path

import numpy as np

FPM_TOML = """name = "mei"
[build]
auto-executables = false
auto-tests = false
[dependencies]
stdlib = { git = "https://github.com/fortran-lang/stdlib", rev = "4ca0c093bc64624cc4d19397069848b557685907" }
fsml = { git = "https://github.com/sebastian-mutz/fsml.git", rev = "75e895d3f4a78bfb40101993f762253bc620816b" }
"""                                                    # build recipe; library versions pinned for reproducibility

F2PY_INTERFACE = """python module mei_fortran
interface
  module mei_module
    subroutine compute_mei_eof(x, lat_deg, lon_deg, n_sst, n_modes, pc_out, eof_out, r2_out)
      real(kind=8), dimension(:,:), intent(in) :: x
      real(kind=8), dimension(:), intent(in) :: lat_deg, lon_deg
      integer(kind=4), intent(in) :: n_sst, n_modes
      real(kind=8), dimension(:,:), intent(in,out) :: pc_out, eof_out
      real(kind=8), dimension(:), intent(in,out) :: r2_out
    end subroutine compute_mei_eof
    subroutine compute_corr_with_mei(x, mei, corr_out)
      real(kind=8), dimension(:,:), intent(in) :: x
      real(kind=8), dimension(:), intent(in) :: mei
      real(kind=8), dimension(:), intent(in,out) :: corr_out
    end subroutine compute_corr_with_mei
    subroutine compute_nino34_index(x, lat_deg, lon_deg, n_sst, nino34_out)
      real(kind=8), dimension(:,:), intent(in) :: x
      real(kind=8), dimension(:), intent(in) :: lat_deg, lon_deg
      integer(kind=4), intent(in) :: n_sst
      real(kind=8), dimension(:), intent(in,out) :: nino34_out
    end subroutine compute_nino34_index
  end module mei_module
end interface
end python module mei_fortran
"""                                                    # tells f2py the argument types; Python creates the output arrays


@dataclass
class SeasonResult:
    """What Fortran returns for one season."""
    pcs: np.ndarray                                    # rows = years; columns = MEI (PC1), PC2, PC3
    variance: np.ndarray                               # share of total variance explained by EOF 1, 2, 3
    correlation: np.ndarray                            # rows = grid columns; columns = correlation with PC1, PC2, PC3
    nino34: np.ndarray                                 # Nino-3.4 SST anomaly per year (K)


class FortranMEI:
    """Builds the group's Fortran module once and runs it on one season at a time."""

    N_MODES = 3                                        # EOF modes kept: MEI (EOF1) plus EOF2 and EOF3
    STACK_BYTES = 255 * 1024 * 1024                    # 255 MB: the fsml eigen-solver needs a big stack (Windows allows < 256 MB)

    def __init__(self, root, build_dir):
        """`root` = project folder, `build_dir` = where compiled files go."""
        self.source = root / "src" / "mei_module.f90"  # the group's Fortran code
        self.build_dir = build_dir                     # folder for all compiled files
        self.fortran = self._load()                    # the Fortran routines, callable from Python

    def _load(self):
        """Compile if needed, then import the compiled module."""
        if not self._is_up_to_date():                  # first run, or the Fortran file changed
            self._build()
        sys.path.insert(0, str(self.build_dir))        # let Python find the compiled module
        return importlib.import_module("mei_fortran").mei_module  # the 3 routines live here

    def _compiled_files(self):
        """The compiled Python module (.so on macOS/Linux, .pyd on Windows), if it exists."""
        return list(self.build_dir.glob("mei_fortran*.so")) + list(self.build_dir.glob("mei_fortran*.pyd"))

    def _is_up_to_date(self):
        """True if a compiled module exists and is newer than the Fortran source."""
        compiled = self._compiled_files()              # 0 or 1 file
        return bool(compiled) and compiled[0].stat().st_mtime > self.source.stat().st_mtime

    def _build(self):
        """Step 1: build mei_module + fsml + stdlib with fpm. Step 2: wrap it with f2py."""
        for tool in ("fpm", "gfortran"):               # both must be installed
            if not shutil.which(tool):
                raise SystemExit(f"'{tool}' not found. Install fpm and gfortran first.")
        (self.build_dir / "src").mkdir(parents=True, exist_ok=True)   # fpm expects a src folder
        shutil.copy2(self.source, self.build_dir / "src")             # copy the group's Fortran in
        (self.build_dir / "fpm.toml").write_text(FPM_TOML)            # write the build recipe
        (self.build_dir / "mei.pyf").write_text(F2PY_INTERFACE)       # write the f2py interface
        for old in self._compiled_files():
            old.unlink()                               # remove an outdated compiled module

        print("Building Fortran library (first time downloads fsml + stdlib, takes a few minutes) ...")
        flags = [] if platform.system() == "Windows" else ["--flag", "-fPIC"]  # Linux needs -fPIC for f2py
        self._run(["fpm", "build", "--profile", "release", *flags])   # optimised build -> libmei.a

        newest = lambda pattern: max(self.build_dir.glob(pattern), key=lambda p: p.stat().st_mtime)
        print("Wrapping Fortran for Python with f2py ...")
        with tempfile.TemporaryDirectory() as temp:    # f2py fails on paths with spaces, so work in a temp folder
            temp = Path(temp)
            shutil.copy2(newest("build/*/mei_module.mod"), temp)      # Fortran's module description
            shutil.copy2(newest("build/*/mei/libmei.a"), temp)        # the compiled library
            shutil.copy2(self.build_dir / "mei.pyf", temp)            # the f2py interface
            self._run([sys.executable, "-m", "numpy.f2py", "-c", "mei.pyf",
                       f"-I{temp}", f"-L{temp}", "-lmei"], temp)       # -> mei_fortran*.so / .pyd
            for compiled in temp.glob("mei_fortran*"):
                shutil.copy2(compiled, self.build_dir)                # keep the result in the build folder

    def _run(self, command, folder=None):
        """Run a build command (in the build folder by default); this Python's tools (meson, ninja) come first on PATH."""
        tools = os.pathsep.join([os.path.dirname(sys.executable),
                                 os.path.join(os.path.dirname(sys.executable), "Scripts")])  # Scripts = Windows
        env = {**os.environ, "PATH": tools + os.pathsep + os.environ["PATH"]}
        subprocess.run(command, cwd=folder or self.build_dir, env=env, check=True, stdout=subprocess.DEVNULL)

    def analyse(self, season, data):
        """Run the Fortran routines on one season. `data` gives the grid (lat, lon, n_sst)."""
        n_years, n_columns = season.x.shape            # table size of this season
        result = {}                                    # the thread puts its answers here

        def fortran_work():
            """The actual Fortran calls (run in a thread with a big stack, see below)."""
            pcs, _, variance = self.fortran.compute_mei_eof(    # EOF analysis (EOF maps not needed)
                season.x, data.lat, data.lon, data.n_sst, self.N_MODES,
                np.zeros((n_years, self.N_MODES), order="F"),   # empty arrays for Fortran to fill
                np.zeros((n_columns, self.N_MODES), order="F"),
                np.zeros(self.N_MODES))
            result["pcs"], result["variance"] = pcs, variance
            result["correlation"] = np.column_stack([           # loading pattern of EOF 1, 2, 3
                self.fortran.compute_corr_with_mei(season.x, pcs[:, mode], np.zeros(n_columns))
                for mode in range(self.N_MODES)])
            result["nino34"] = self.fortran.compute_nino34_index(  # Nino-3.4 check index
                season.x, data.lat, data.lon, data.n_sst, np.zeros(n_years))

        threading.stack_size(self.STACK_BYTES)         # same fix on macOS, Linux and Windows
        worker = threading.Thread(target=fortran_work)  # a thread that has the big stack
        worker.start()
        worker.join()                                  # wait until Fortran is done
        return SeasonResult(**result)
