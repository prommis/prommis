#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Install the tutorial dependencies in the current notebook kernel when needed."""

import importlib
import importlib.util
import os
import platform
import shutil
import site
import subprocess
import sys
import sysconfig
import tarfile
import urllib.request
from importlib import metadata
from pathlib import Path

ENGINE_VERSION = "0.2.1"
COLAB_PREFIX = Path("/opt/prommis-lithium")
MICROMAMBA = Path("/usr/local/bin/micromamba")
MICROMAMBA_URL = "https://micro.mamba.pm/api/micromamba/linux-64/latest"
PACKAGES = {
    "jinja2": ("Jinja2", "Jinja2>=3.1"),
    "epcsaft_pse": ("epcsaft-pse", "epcsaft-pse==0.2.0"),
    "idaes": ("idaes-pse", "idaes-pse>=2.13,<2.14"),
    "watertap": ("watertap", "watertap>=1.8,<1.9"),
    "matplotlib": ("matplotlib", "matplotlib"),
    "pandas": ("pandas", "pandas"),
    "scipy": ("scipy", "scipy"),
}
GUIDE = (
    "Use an x86-64 Linux or Windows conda kernel with Python 3.13. "
    "On macOS use an x86-64 Linux VM or remote Linux kernel. See lithium_setup.md."
)


def installed(module, package, exact=None):
    try:
        return importlib.util.find_spec(module) is not None and (
            exact is None or metadata.version(package) == exact
        )
    except metadata.PackageNotFoundError:
        return False


def run(command, *, check=True):
    proc = subprocess.run(
        command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True
    )
    if check and proc.returncode:
        raise RuntimeError(f"{Path(command[0]).name} failed:\n{proc.stdout[-3500:]}")
    return proc


def idaes_command():
    """Find the idaes script beside Python, in pip's scripts folder (Scripts on Windows, /usr/local/bin on Colab) or on PATH."""
    folders = [
        str(Path(sys.executable).parent),
        sysconfig.get_path("scripts"),
        *os.get_exec_path(),
    ]
    exe = shutil.which("idaes", path=os.pathsep.join(folders))
    if exe is None:
        raise RuntimeError(
            f"The idaes command is missing from this environment. {GUIDE}"
        )
    return exe


class KernelRestart(Exception):
    """Stop the cell and abort the queued ones without showing a traceback while the kernel restarts."""

    def _render_traceback_(self):
        return []


def conda_specs():
    return [
        "-c",
        "conda-forge",
        "-c",
        "tannerwpolley",
        f"python={sys.version_info.major}.{sys.version_info.minor}",
        f"epcsaft={ENGINE_VERSION}",
        "reaktoro=2.13.0",
    ]


def install_in_colab():
    """Add the conda builds to Colab's own Python, then restart its kernel."""
    print(
        "Installing epcsaft and reaktoro for Colab. This takes a minute or two.",
        flush=True,
    )
    if not MICROMAMBA.is_file():
        try:
            with urllib.request.urlopen(
                MICROMAMBA_URL, timeout=120
            ) as response, tarfile.open(fileobj=response, mode="r|bz2") as archive:
                binary = next(
                    archive.extractfile(m).read()
                    for m in archive
                    if m.name == "bin/micromamba"
                )
        except (OSError, tarfile.TarError, EOFError, StopIteration) as error:
            raise RuntimeError(
                f"Could not download micromamba from {MICROMAMBA_URL}: {error!r}"
            ) from error
        MICROMAMBA.write_bytes(binary)
        MICROMAMBA.chmod(0o755)
    run([str(MICROMAMBA), "create", "-y", "-p", str(COLAB_PREFIX), *conda_specs()])
    # A .pth entry goes after Colab's packages, so the kernel keeps its own IPython and NumPy; PYTHONPATH would replace
    # them. Loading conda's newer libstdc++ first replaces LD_LIBRARY_PATH, which every child process would inherit.
    lib = COLAB_PREFIX / "lib"
    packages = (
        lib / f"python{sys.version_info.major}.{sys.version_info.minor}/site-packages"
    )
    (Path(site.getsitepackages()[0]) / "prommis_lithium.pth").write_text(
        f"import ctypes; ctypes.CDLL('{lib}/libstdc++.so.6')\n{packages}\n"
    )
    run([sys.executable, "-c", "import epcsaft, reaktoro"])
    print(
        f"Installed epcsaft {ENGINE_VERSION} and reaktoro into {COLAB_PREFIX}. Restarting kernel — "
        "click Runtime -> Run all once more to run the tutorial.",
        flush=True,
    )
    from IPython import get_ipython

    get_ipython().kernel.do_shutdown(True)
    raise KernelRestart


def setup():
    # Small equilibrium solves use one numerical-library thread per kernel and IPOPT process.
    os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
    root = next(
        (
            p
            for p in Path(__file__).resolve().parents
            if (p / "lithium_extraction").is_dir() or (p / "src/prommis").is_dir()
        ),
        None,
    )
    if root is None:
        raise RuntimeError(
            "Run with the tutorial helpers inside a Lithium_Extraction or PrOMMiS checkout."
        )
    if platform.system() not in (
        "Windows",
        "Linux",
    ) or platform.machine().lower() not in ("amd64", "x86_64"):
        raise RuntimeError(GUIDE)
    colab = "google.colab" in sys.modules
    if sys.version_info[:2] != (3, 13):
        raise RuntimeError(GUIDE)
    local = (root / "lithium_extraction").is_dir()
    checkout = (root / "src/prommis").is_dir()
    engine_ready = installed("epcsaft", "epcsaft", ENGINE_VERSION)
    if not engine_ready or (not local and not installed("reaktoro", "reaktoro")):
        manager = os.environ.get("CONDA_EXE") or next(
            (
                p
                for name in ("mamba", "conda", "micromamba")
                if (p := shutil.which(name))
            ),
            None,
        )
        if colab and not (Path(sys.prefix) / "conda-meta").is_dir():
            install_in_colab()
        if not manager or not (Path(sys.prefix) / "conda-meta").is_dir():
            raise RuntimeError(GUIDE)
        run([manager, "install", "-y", "--prefix", sys.prefix, *conda_specs()])
    missing = [
        spec
        for mod, (dist, spec) in PACKAGES.items()
        if not installed(mod, dist, "0.2.0" if mod == "epcsaft_pse" else None)
    ]
    pip = [sys.executable, "-m", "pip", "install", "-q"]
    if checkout:
        # Editable installs create a .pth file. Add src now so the running kernel sees the export immediately.
        if str(root / "src") not in sys.path:
            sys.path.insert(0, str(root / "src"))
    if not installed("prommis", "prommis") or (
        checkout and not _installed_distribution("prommis")
    ):
        missing += ["-e", str(root)] if checkout else ["prommis"]
    if missing:
        run(pip + missing)
        importlib.invalidate_caches()
    # IDAES selects %LOCALAPPDATA% on Windows and honors IDAES_DATA on every platform.
    from idaes import bin_directory

    if bin_directory and bin_directory not in os.get_exec_path():
        os.environ["PATH"] = bin_directory + os.pathsep + os.environ.get("PATH", "")
    from pyomo.common.fileutils import Executable
    from pyomo.environ import SolverFactory

    if not SolverFactory("ipopt").available(exception_flag=False):
        exe = idaes_command()
        proc = run([exe, "get-extensions"], check=False)
        Executable.rehash()
        if not SolverFactory("ipopt").available(exception_flag=False):
            release = (
                platform.freedesktop_os_release()
                if sys.platform.startswith("linux")
                else {}
            )
            if (
                "ubuntu"
                in (release.get("ID", "") + " " + release.get("ID_LIKE", "")).split()
            ):
                run([exe, "get-extensions", "--distro", "ubuntu2204"])
                Executable.rehash()
            if not SolverFactory("ipopt").available(exception_flag=False):
                raise RuntimeError(
                    f"IDAES could not install IPOPT. {GUIDE}\n{proc.stdout[-500:]}"
                )
    print(
        " · ".join(
            f"{p} {metadata.version(p)}"
            for p in [
                "epcsaft",
                "epcsaft-pse",
                "prommis",
                "idaes-pse",
                "watertap",
                "matplotlib",
                "pandas",
                "scipy",
                "Jinja2",
            ]
        )
        + " · IPOPT ready"
    )


def _installed_distribution(package):
    try:
        metadata.version(package)
        return True
    except metadata.PackageNotFoundError:
        return False
