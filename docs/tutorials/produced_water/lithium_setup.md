# Lithium solvent-extraction tutorials: setup

Three notebooks cover one 24-unit plant that turns produced-water brine into battery-grade lithium carbonate. The model is `prommis.produced_water.produced_water_flowsheet`, with its property packages, unit models, and data under `prommis.produced_water`.

| Notebook | Use it to | Runs on |
| :--- | :--- | :--- |
| [Exercise](lithium_produced_water_solvent_extraction.ipynb) | Work through 17 tasks: build, solve, cost, and optimize the plant | Both IDAES paths below |
| [Solution](lithium_produced_water_solvent_extraction-solution.ipynb) | Run the completed tutorial from top to bottom | Both IDAES paths below |
| [Developer walkthrough](lithium_produced_water_developer_walkthrough.ipynb) | Declare the ePC-SAFT packages and unit models directly and inspect the plant | Native IDAES flash routing only |

The notebooks show the process flow diagrams as static images from `assets/` and draw their plots inline with pandas and Matplotlib. The module has no plotting helpers.

## Environment (64-bit Windows or Linux)

Public `epcsaft` 0.2.1 packages ship for `linux-64` and `win-64`. On macOS, use an x86-64 Linux VM, a `linux/amd64` container, or a remote Linux host, and follow the Linux steps there.

Use Python 3.13. From a Miniforge prompt in the root of the PrOMMiS Git checkout, run:

```sh
conda create -n prommis-lithium -c conda-forge -c tannerwpolley python=3.13 epcsaft=0.2.1
conda env config vars set -n prommis-lithium PYTHONUTF8=1
conda activate prommis-lithium
pip install -e . "watertap>=1.8,<1.9" jupyterlab
idaes get-extensions
```

`idaes get-extensions` installs the IPOPT executable that the notebooks call. On Ubuntu 24.04 derivatives, IDAES may report an unsupported distribution; run `idaes get-extensions --distro ubuntu2404` instead.

The Miniforge installer refuses a folder whose path contains a space. If your Windows user name has one, install Miniforge to `C:\miniforge3`. Clone the repository with git instead of downloading a zip, so `setuptools_scm` can read the version from the git history. `PYTHONUTF8=1` makes Python read the packaged data files as UTF-8 on Windows.

## Choose the IDAES path

The three solid-forming flashes (carbonation, bicarbonation, and decarbonation) send each phase to its own outlet. How the flowsheet builds them depends on whether the installed IDAES `Flash` accepts `phase_outlet_map`. Check it in the active environment:

```sh
python -c "from idaes.models.unit_models.flash import FlashData; print('phase_outlet_map' in FlashData.CONFIG)"
```

| Check prints | Flashes and economizer | Extra requirement | Notebooks |
| :--- | :--- | :--- | :--- |
| `True` (native) | IDAES `Flash` and `HeatExchanger` on ePC-SAFT property packages | None beyond `epcsaft >= 0.2.1` | All three |
| `False` (released `idaes-pse` 2.13.0) | PrOMMiS `Precipitator`, `ReactiveElectrolyteFlash`, and `SensibleEconomizer` | `epcsaft-pse` | Exercise and solution |

Both paths build the same 24 units and 28 `Arc`s and reach the same costs, product grade, and recovery.

### Native path

`phase_outlet_map` is not in released `idaes-pse` 2.13.0. It comes from the `idaes-pse` branch `feat/multiphase-flash-routing`. Put a checkout of that branch first on `PYTHONPATH` before Python starts, then repeat the check above:

```sh
export PYTHONPATH=/path/to/idaes-pse   # PowerShell: $env:PYTHONPATH = "C:\path\to\idaes-pse"
```

On this path every ePC-SAFT equilibrium sits in an IDAES property or reaction package:

| Unit | Unit model | ePC-SAFT package |
| :--- | :--- | :--- |
| Extraction | PrOMMiS `SolventExtraction` | Reaction package `EpcsaftExtractionReactions` |
| Carbonation (solid–liquid) | IDAES `Flash` | `EpcsaftCarbonationParameterBlock` |
| Bicarbonation and decarbonation (three-phase) | IDAES `Flash` | `EpcsaftElectrolyteParameterBlock` |
| Economizer | IDAES `HeatExchanger` | `EpcsaftElectrolyteParameterBlock`, liquid only |

The developer walkthrough asserts the capability check in its first code cell and stops with a pointer to this page if it fails.

### Released IDAES path

Without the branch, add the fallback flash dependency:

```sh
pip install "epcsaft-pse==0.2.0"
```

`epcsaft-pse` is optional on the native path and required only here. Without it, the upstream train still builds on released IDAES, and `pw.add_finishing_package` raises a missing-dependency error.

## Run

Set the three thread variables to 1 before Python starts. The solves are single-threaded, and extra BLAS threads change run time, not results.

```sh
# POSIX shells
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd docs/tutorials/produced_water
jupyter lab
```

```powershell
# PowerShell
$env:OMP_NUM_THREADS = "1"; $env:OPENBLAS_NUM_THREADS = "1"; $env:MKL_NUM_THREADS = "1"
cd docs\tutorials\produced_water
jupyter lab
```

Start Jupyter from `docs/tutorials/produced_water` in the same shell, so the kernel inherits the variables and `PYTHONPATH`. Choose **Run All** for the [solution notebook](lithium_produced_water_solvent_extraction-solution.ipynb) or the [developer walkthrough](lithium_produced_water_developer_walkthrough.ipynb). Work through the [exercise notebook](lithium_produced_water_solvent_extraction.ipynb) one exercise at a time. It intentionally stops at unfinished `# TODO` steps until you supply the missing code.

You can also execute the solution from the command line and save the result outside the repository.

```sh
jupyter nbconvert --to notebook --execute --output-dir /tmp lithium_produced_water_solvent_extraction-solution.ipynb
```

The committed notebooks carry no outputs. The documentation build does not execute them, so their markdown tables state the expected results.

## Limits of the feed and the fitted parameters

- **Feed assay.** `pw.BrineFeed` needs Li, Na, Ca, and Mg in mg/L. Chloride is either given or closed by charge balance. The extraction model uses chloride-equivalent chemistry, and `pw.operating_window` lists the measured ions it omits. A brine with significant sulfate or bicarbonate needs separate validation.
- **Solvent window.** The D2EHDTPA/BuPhen recipe is calibrated for BuPhen at 0.25–1.0 mol/L, an extractant supply ratio of 0.9–1.5, an external O/A of 0.15–2.0, and an organic site loading of 0.020–0.060 mol/L. That corresponds to about 12–770 mg/L of fresh-feed lithium. `pw.build` raises `pw.OutsideDomain` outside the window and warns when a `SolventSystem.design_range` extends beyond it.
- **Low O/A.** An external O/A below 0.5 assumes organic recycle inside each mixer-settler. The model does not size or cost that circulation.
- **Extraction constants.** The fitted exchange constants are a calibration with a partial holdout. They are not a physical validation for a new brine.
- **Carbonation and finishing.** The crude carbonation equilibrium uses a fit at 70 °C, and the model bounds the mother-liquor NaCl at 6 mol/kg. The finishing controls are bounded to 15–30 °C and 1.0–8.1 bar in bicarbonation and 80–95 °C in decarbonation.
- **Prices.** The baseline BuPhen price of `$569/kg` is a laboratory-scale estimate. `SolventSystem(unit_prices=...)` overrides it.
