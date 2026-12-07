#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Attach the selected plant equipment and annual REECosting accounts."""

import csv

from pyomo.environ import units as u

from prommis.produced_water.lithium_extraction.paths import REPO_ROOT
from prommis.produced_water.lithium_extraction.process import costing, plant_duties

TOPO_CATALOG = 738.0
SOURCED = (
    0.150,
    0.03748,
    0.0,
    False,
)  # Soda ash and wet-sludge price case of the five-water study.
with (
    REPO_ROOT / "analyses/prototypes/modular_process/ligand_prices/revision_prices.csv"
).open(encoding="utf-8") as stream:
    PRICES = {
        row["component"]: float(row["nominal"])
        for row in csv.DictReader(stream)
        if row["nominal"]
    }
PRICES["TOPO"] = 0.0  # Unquoted ceiling before the plant scenario is applied.


def purchase_price(name, d2):
    if name in PRICES:
        return PRICES[name]
    for suffix, component in (("HCl31", "HCl"), ("NaOH", "NaOH"), ("Na2CO3", "Na2CO3")):
        if name.endswith(suffix):
            return PRICES[component]
    if name.startswith("octanol_") and PRICES["1_octanol"] == PRICES["2_octanol"]:
        return PRICES["1_octanol"]
    if name == "diluent":
        return PRICES["n_dodecane" if d2 else "sulfonated_kerosene"]
    raise ValueError(f"Missing #445 price for {name}")


with (REPO_ROOT / "data/reference/tea/levelized_cost_inputs.csv").open() as stream:
    INPUTS = {r["quantity"]: float(r["value"]) for r in csv.DictReader(stream)}
TOPO_USD_KG = {
    "advertised": INPUTS["topo_advertised"],
    "free": 0.0,
    "catalog": TOPO_CATALOG,
}
CRF = INPUTS["discount_rate"] / (
    1 - (1 + INPUTS["discount_rate"]) ** -INPUTS["operating_life"]
)
STAFF_PER_SHIFT = {
    "operator": INPUTS["operators"],
    "supervisor": INPUTS["supervisors"],
    "engineer": INPUTS["engineers"] * INPUTS["engineer_paid_hours"] / 8766,
}


def attach(model, obj):
    fs = model.fs
    soda, sludge, *_ = SOURCED
    prices = PRICES | {
        "TOPO": TOPO_USD_KG[obj["topo"]],
        "Na2CO3": soda,
        "sludge": sludge,
    }
    prices |= obj.get("unit_prices", {})
    rate = obj.get("discount_rate", INPUTS["discount_rate"])
    crf = rate / (1 - (1 + rate) ** -INPUTS["operating_life"])
    purchase_prices = {}
    for name in fs.costing.used_flows:
        purchase_prices[name] = (
            prices["Na2CO3"]
            if name.endswith("Na2CO3")
            else (
                prices[name]
                if name in prices
                else purchase_price(name, "B" in model.case.decisions)
            )
        )
    scenario = obj | dict(
        prices=prices,
        purchase_prices=purchase_prices,
        operating_hours=INPUTS["operating_hours"],
        geometry="central",
        crf=crf,
        staff_per_shift=STAFF_PER_SHIFT,
    )
    frozen = obj.get("frozen_plant")
    if frozen:
        for key in ("mvr_configuration", "dryer_configuration"):
            scenario[key] = frozen[key]
    inputs = plant_duties.build(model, scenario)
    if frozen:
        # Keep actual duties live for the overload report, and cost the charged
        # hardware. A limiting duty must not suppress a closed chemistry result.
        model.fs.plant_sizing.capacities.deactivate()
        inputs["required_equipment"] = inputs["equipment"]
        inputs["frozen_plant"] = frozen
        if set(inputs["equipment"]) != set(frozen["equipment"]):
            raise ValueError("Equipment boundary changed at fixed controls")
        inputs["equipment"] = {
            k: (
                code,
                frozen["equipment"][k]["size"] * u.get_units(size),
                frozen["equipment"][k]["count"],
            )
            for k, (code, size, _) in inputs["required_equipment"].items()
        }
        inputs["first_fill_usd"] = frozen["first_fill_usd"]
        inputs["fill_mass_kg"] = frozen["first_fill_kg"]
        inputs["fill_volume_m3"] = frozen["first_fill_volume_m3"]
        inputs["installed_packages"] = frozen["installed_packages_usd"] * u.USD_2023

    model.case.plant_inputs = inputs
    model.case.start_at_bound = obj.get("start_at_bound", False)
    costing.add_plant_costing(model, obj["capacity_m3_h"], levelized=inputs)
