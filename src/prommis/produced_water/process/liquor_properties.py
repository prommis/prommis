#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Species, molar masses, and charges shared by the strip, cleanup, and carbonation liquors."""

import json

from pyomo.environ import Set, Var

from prommis.produced_water.extraction import stage
from prommis.produced_water.paths import REPO_ROOT
from prommis.produced_water.process import waters as brines

# Carbonation liquor basis: water, lithium, sodium, chloride and dissolved carbonate.
LIQUOR = ("H2O", "Li", "Na", "Cl", "C")
CATION_CHARGES = {e: brines.CHARGE[e] for e in ("Li", "Na", "Mg", "Ca", "Sr")}
MASSES = json.loads(
    (REPO_ROOT / "d2ehdtpa_buphen/inputs/reaction_basis.json").read_text()
)["molar_masses_kg_mol"]


def liquor_properties(fs):
    """Add ``fs.liquor_properties`` and the Li2CO3 ``fs.product_properties`` once."""
    if hasattr(fs, "liquor_properties"):
        return
    fs.liquor_properties = stage.MolarFlowParameters(
        phase="aqueous",
        species=LIQUOR,
        molar_mass_kg_mol={
            "H2O": brines.WATER_MOLAR_MASS_KG,
            **{e: brines.MOLAR_MASS[e] / 1000 for e in LIQUOR[1:]},
        },
    )
    fs.liquor_properties.dissolved_elements = Set(initialize=LIQUOR)
    # Percent of each entering component precipitated.
    fs.liquor_properties.split = Var(LIQUOR, initialize=0.0)
    for e in ("H2O", "Na", "Cl"):
        fs.liquor_properties.split[e].fix(0.0)
    fs.product_properties = stage.MolarFlowParameters(
        phase="solid", species=("Li2CO3",)
    )
    fs.product_properties.react = {"Li2CO3": "Li"}
    fs.product_properties.stoich = {"Li2CO3": 2}
