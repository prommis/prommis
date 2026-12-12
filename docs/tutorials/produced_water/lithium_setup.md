# Lithium solvent-extraction tutorial: setup

`lithium_produced_water_solvent_extraction-solution.ipynb` walks unit-by-unit through a 24-unit produced-water lithium plant—explicitly marking which units embed live ePC-SAFT equilibria and which use algebraic balances—then solves, costs, and optimizes the flowsheet for a given brine and solvent. Explore sodium grade limits, bleed return, BuPhen pricing, cost uncertainty, and plug-in `BrineFeed` / `SolventSystem` overrides.

The staged API and visualization helpers live in `prommis.produced_water.produced_water_flowsheet`, with supporting models, source data, and fitted parameters under `prommis.produced_water`. Figures under `assets/` provide the reusable flowsheet locators (`plot_flowsheet`), 33-input sensitivity, and engineering cost targets.

## Environment (64-bit Windows or Linux)

Public `epcsaft` 0.2.1 packages ship for `linux-64` and `win-64`. On macOS, use an x86-64 Linux VM, Linux container (`linux/amd64`), or a remote Linux host, and follow the Linux steps there.

Use Python 3.13. The native flowsheet needs only `epcsaft >= 0.2.1`, IDAES and PrOMMiS; `epcsaft-pse` is required only with released `idaes-pse` (see below). From a Miniforge prompt in the root of the PrOMMiS Git checkout, run:

```sh
conda create -n prommis-lithium -c conda-forge -c tannerwpolley python=3.13 epcsaft=0.2.1
conda env config vars set -n prommis-lithium PYTHONUTF8=1
conda activate prommis-lithium
pip install -e . "watertap>=1.8,<1.9" jupyterlab
idaes get-extensions
```

On Ubuntu 24.04 derivatives, IDAES may report an unsupported distribution; run `idaes get-extensions --distro ubuntu2404` in the active environment.

The Miniforge installer refuses a folder whose path contains a space; if your Windows user name has one, install Miniforge to `C:\miniforge3`. Clone the repository with git rather than downloading a zip so `setuptools_scm` can read the version from git history. `PYTHONUTF8=1` ensures Python reads the retained data files as UTF-8 on Windows.

## Run

```sh
cd docs/tutorials/produced_water
jupyter lab
```

Open `lithium_produced_water_solvent_extraction-solution.ipynb` and choose **Run All**. To run it from the command line:

```sh
jupyter nbconvert --to notebook --execute --inplace lithium_produced_water_solvent_extraction-solution.ipynb
```

## Native IDAES unit models

On the native path, the 24-unit flowsheet holds every ePC-SAFT equilibrium in a native IDAES property or reaction package, with no `EpcsaftBlock`:

| Unit | Unit model | ePC-SAFT package |
| :--- | :--- | :--- |
| Extraction | PrOMMiS `SolventExtraction` | heterogeneous reaction package `EpcsaftExtractionReactions` |
| Carbonation (solid-liquid) | IDAES `Flash` | `EpcsaftCarbonationParameterBlock` |
| Bicarbonation (three-phase) | IDAES `Flash` | `EpcsaftElectrolyteParameterBlock` |
| Decarbonation (three-phase) | IDAES `Flash` | `EpcsaftElectrolyteParameterBlock` |
| Economizer | IDAES `HeatExchanger` | `EpcsaftElectrolyteParameterBlock` (liquid only) |

The three flashes route their phases to separate outlets with the `Flash` option `phase_outlet_map`, which released `idaes-pse` 2.13.0 does not provide. To use it, put a checkout of the `idaes-pse` branch `feat/multiphase-flash-routing` first on `PYTHONPATH` and start Jupyter from the same shell:

```sh
export PYTHONPATH=/path/to/idaes-pse   # PowerShell: $env:PYTHONPATH="C:\path\to\idaes-pse"
export OMP_NUM_THREADS=1               # PowerShell: $env:OMP_NUM_THREADS="1"
python -c "from idaes.models.unit_models.flash import FlashData; print('phase_outlet_map' in FlashData.CONFIG)"
cd docs/tutorials/produced_water
jupyter lab
```

The check prints `True` when the branch is active, and `epcsaft >= 0.2.1` alone then runs the entire flowsheet.

### Released idaes-pse

Without the branch, the flowsheet builds carbonation from the PrOMMiS `Precipitator`, and the finishing train from the PrOMMiS `ReactiveElectrolyteFlash` and `SensibleEconomizer` units, and reaches the same costs, product grade and recovery. `ReactiveElectrolyteFlash` also needs `epcsaft-pse`:

```sh
pip install "epcsaft-pse==0.2.0"
```
