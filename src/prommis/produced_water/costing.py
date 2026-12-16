#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Operating accounts and REE plant costing on the raw-brine flow basis."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from math import isfinite
from pathlib import Path

from pyomo.environ import Block, Constraint, Expression, Param
from pyomo.environ import units as pyunits
from pyomo.environ import value
from pyomo.util.calc_var_value import calculate_variable_from_constraint

from idaes.core import (
    FlowsheetCostingBlockData,
    declare_process_block_class,
    register_idaes_currency_units,
)

from prommis.produced_water import _DATA_DIR, feeds

# Prices are declared before any costing block exists, so the currency is registered on import.
register_idaes_currency_units()
RAW_L_H = (
    1000 / pyunits.hr
)  # 1 m3/h raw brine; model amounts are per raw (or nominal aqueous) litre
WATER_LATENT_HEAT_MJ_KG = (
    2.2565407482377573  # IAPWS-IF97, saturated water at 101.325 kPa
)

WATER_HEAT_CAPACITY_MJ_M3_K = 4.18

# Steam uses the saturated enthalpy drop.
GAS_USD_MCF = 5.23
USEFUL_HEAT_MJ_MCF = 1.037 * 1055.05585262 * 0.80
USEFUL_HEAT_USD_MJ = GAS_USD_MCF / USEFUL_HEAT_MJ_MCF
WATER_USD_GAL = 0.00386
DRYER_HEAT_FACTOR = 317.5 / 136.1
INDUSTRIAL_ELECTRICITY_USD_KWH = 0.0851


def mvr_power_kw(vapor_kg_h):
    """MVR electricity at 26.42 kWh per cubic metre of condensate."""
    return vapor_kg_h * 26.42 / 1000


GRAVITY_M_S2 = 9.80665


def mixer_settler():
    """Contactor register row: 6 min mixing time, 2.443 m3/h per m2 settler loading."""
    return feeds._row(
        "costing/contactor_technology_register.csv",
        "technology_id",
        "mixer_settler",
    )


def mixing_time_h():
    return float(mixer_settler()["mixing_time_min"]) / 60


@declare_process_block_class("OperatingCosting")
class OperatingCostingData(FlowsheetCostingBlockData):
    def build_global_params(self):
        self.base_currency = pyunits.USD_2023
        self.base_period = pyunits.hr

    def build_process_costs(self):
        self.operating_cost = Expression(expr=sum(self.aggregate_flow_costs.values()))

    def initialize_build(self):
        pass


def usd_per(unit):
    return pyunits.USD_2023 / unit


CARBONATE_KG_MOL = 0.07389  # Li₂CO₃ product mass basis of the retained plant accounts


def attach(fs, flows, li_kg_h, active=None):
    """Cost hourly flows at 1 m³/h of raw brine on the supplied lithium basis.

    Each flow has a rate and price. Active solvent losses remain unpriced.

    A later scope replaces an earlier block, so each account is costed exactly once.
    """
    if hasattr(fs, "costing"):
        fs.del_component(fs.costing)
    fs.costing = OperatingCosting()  # noqa: F821 (declared by the decorator above)
    for name, (flow, price) in flows.items():
        fs.costing.register_flow_type(name, price)
        fs.costing.cost_flow(flow, name)
    fs.costing.cost_process()
    fs.costing.li_kg_h = Expression(expr=li_kg_h)
    fs.costing.usd_kg_li = Expression(
        expr=fs.costing.operating_cost / fs.costing.li_kg_h
    )
    if active is not None:
        fs.costing.active_loss = Expression(tuple(active), rule=lambda b, k: active[k])
        fs.costing.active_loss_kg_h = Expression(expr=sum(active.values()))
    fs.costing.initialize()
    return fs.costing


def hydraulics(aqueous_m3_h, organic_m3_h):
    """Size a single mixer-settler from the contactor and screening registers.

    Accepts numbers or Pyomo expressions; results are m3, m2 and kW for one contact.
    """
    a = load_screening_cost_assumptions()
    row = mixer_settler()
    total = aqueous_m3_h + organic_m3_h
    holdup = total * mixing_time_h()
    area = total / float(row["settler_capacity_m3_h_m2"])
    mass_kg_h = 1000 * aqueous_m3_h + 1000 * a.formulated_organic_density * organic_m3_h
    return {
        "mixing_holdup_m3": holdup,
        "settler_area_m2": area,
        "active_volume_m3": holdup + area * a.settler_depth,
        "mixer_power_kw": holdup * a.mixer_power_density,
        "pump_power_kw": mass_kg_h
        / 3600
        * GRAVITY_M_S2
        * a.pump_head
        / a.pump_efficiency
        / 1000,
        "throughput_m3_h": total,
    }


# PrOMMiS REECosting (UKy Fire Clay accounts, IDAES QGESS) as a screening transfer from
# rare-earth correlations. CEPCI 2023 keeps the face-value source-period prices unescalated; equipment
# reference costs are CEPCI-converted from $2016. Each operating account enters QGESS once as a priced resource.
def _initialize_plant_om(plant):
    """Initialize the PrOMMiS flowsheet accounts in dependency order."""
    for name in (
        "annual_operating_labor_cost",
        "annual_technical_labor_cost",
        "annual_labor_cost",
        "admin_and_support_labor_cost",
        "property_taxes_and_insurance_cost",
        "total_sales_revenue",
        "custom_fixed_costs",
        "maintenance_and_material_cost",
        "quality_assurance_and_control_cost",
        "sales_patenting_and_research_cost",
        "total_fixed_OM_cost",
    ):
        equation = (
            "sum_custom_fixed_costs" if name == "custom_fixed_costs" else name + "_eq"
        )
        calculate_variable_from_constraint(
            getattr(plant, name), getattr(plant, equation)
        )
    for index, cost in plant.variable_operating_costs.items():
        calculate_variable_from_constraint(cost, plant.variable_cost_eq[index])
    for t, cost in plant.total_variable_OM_cost.items():
        calculate_variable_from_constraint(
            plant.plant_overhead_cost[t], plant.plant_overhead_cost_eq[t]
        )
        calculate_variable_from_constraint(cost, plant.total_variable_cost_eq[t])


def add_plant_costing(model, capacity_m3_h, levelized):
    """Attach REE capital and operating cost accounts at the raw brine nameplate rate."""
    from idaes.core import UnitModelBlock

    from prommis.costing.ree_costing import (
        REECosting,
        REECostingData,
        REEUnitModelCostingBlock,
    )

    fs, q = model.fs, capacity_m3_h
    fs.plant_costing = REECosting(
        CEPCI_year="2023", has_fixed_OM=True, has_variable_OM=True
    )
    plant = fs.plant_costing
    plant.raw_water_m3_h = Param(initialize=q)
    year_h = value(pyunits.convert(1 * pyunits.year, pyunits.hr))
    kg_h = pyunits.kg / pyunits.hr
    hours = levelized["operating_hours"]
    plant.fixed_charge_factor.set_value(levelized["crf"])
    plant.tasc_toc_factor.set_value(1)
    staff = levelized["staff_per_shift"]
    for role in plant.operators_per_shift:
        plant.operators_per_shift[role].set_value(staff.get(role, 0))
    equipment = levelized["equipment"]
    purchases = levelized["purchases"]
    chemicals, waste = levelized["chemicals"], levelized["waste"]
    extra = dict(
        annual_revenue=0 * pyunits.USD_2023 / pyunits.year,
        additional_chemicals_cost=levelized["first_fill_usd"] * pyunits.USD_2023,
    )
    plant.capacity_factor.set_value(hours / year_h)
    for name, (account, size, count) in equipment.items():
        unit = UnitModelBlock()
        fs.add_component("plant_" + name, unit)
        unit.size = Expression(expr=size)
        unit.costing = REEUnitModelCostingBlock(
            flowsheet_costing_block=plant,
            costing_method=REECostingData.get_equipment_costing,
            costing_method_arguments={
                "cost_accounts": [account],
                "scaled_param": unit.size,
                "n_equip": count,
                "scale_down_parallel_equip": False,
                "CEPCI_year": "2023",
            },
        )
        calculate_variable_from_constraint(
            unit.costing.bare_erected_cost[account],
            unit.costing.bare_erected_cost_eq[account],
        )
    fs.plant_rates = Block()
    for name, (rate, price) in purchases.items():
        fs.plant_rates.add_component(
            name, Expression(fs.time, rule=lambda b, t, rate=rate: rate)
        )
    fs.plant_production = Expression(
        expr=pyunits.convert(levelized["dry_kg_h"] * kg_h, pyunits.kg / pyunits.year)
    )
    plant.build_REE_process_costs(
        production_rate=fs.plant_production,
        resources={f: getattr(fs.plant_rates, f) for f in purchases},
        resource_prices={f: price for f, (_, price) in purchases.items()},
        chemicals=chemicals,
        waste=waste,
        **extra,
    )
    plant.other_plant_costs.unfix()
    plant.installed_packages = Constraint(
        expr=plant.other_plant_costs
        == pyunits.convert(levelized["installed_packages"], plant.CEPCI_units)
    )
    calculate_variable_from_constraint(
        plant.other_plant_costs, plant.installed_packages
    )
    plant.maintenance_and_material_cost_eq.set_value(
        plant.maintenance_and_material_cost == 0.0275 * plant.total_TPC / pyunits.year
    )
    calculate_variable_from_constraint(plant.total_BEC, plant.total_BEC_eq)
    calculate_variable_from_constraint(plant.total_TPC, plant.total_TPC_eq)
    _initialize_plant_om(plant)
    return plant


# --- Screening cost assumptions ---


ASSUMPTIONS_RELATIVE_PATH = Path("costing/screening_cost_assumptions.csv")


@dataclass(frozen=True)
class ScreeningCostAssumptions:
    formulated_organic_density: float
    settler_depth: float
    mixer_power_density: float
    pump_head: float
    pump_efficiency: float

    def __post_init__(self) -> None:
        for name in self.__dataclass_fields__:
            number = getattr(self, name)
            if not isfinite(number) or number <= 0:
                raise ValueError(f"{name} must be finite and positive")
        if self.pump_efficiency > 1:
            raise ValueError("pump efficiency must not exceed one")


def load_screening_cost_assumptions(
    root: Path | None = None,
    *,
    basis: str = "base",
) -> ScreeningCostAssumptions:
    """Load low, base or high mixer-settler assumptions."""

    if basis not in {"base", "low", "high"}:
        raise ValueError("cost assumption basis must be base, low, or high")
    root = _DATA_DIR if root is None else Path(root)
    with (root / ASSUMPTIONS_RELATIVE_PATH).open(
        newline="", encoding="utf-8"
    ) as handle:
        rows = list(csv.DictReader(handle))
    for row in rows:
        raw_bounds = tuple(row[name] for name in ("low", "base", "high"))
        if not any(raw_bounds):
            continue
        if not all(raw_bounds):
            raise ValueError(
                "screening-cost bounds must provide low, base, and high together"
            )
        bounds = tuple(float(number) for number in raw_bounds)
        if (
            not all(isfinite(number) for number in bounds)
            or not bounds[0] <= bounds[1] <= bounds[2]
        ):
            raise ValueError(
                "screening-cost bounds must be finite and ordered low <= base <= high"
            )
    values = {row["parameter"]: float(row[basis]) for row in rows if row[basis]}
    return ScreeningCostAssumptions(**values)


# --- Levelized REECosting attachment ---


with (_DATA_DIR / "costing/reagent_prices.csv").open(encoding="utf-8") as stream:
    PRICES = {
        row["component"]: float(row["nominal"])
        for row in csv.DictReader(stream)
        if row["nominal"]
    }


def purchase_price(name, prices=None, *, octanol_masses=None):
    prices = PRICES if prices is None else prices
    if name in prices:
        return prices[name]
    for suffix, component in (
        ("HCl31", "HCl"),
        ("HCl", "HCl"),
        ("NaOH", "NaOH"),
        ("Na2CO3", "Na2CO3"),
    ):
        if name.endswith(suffix):
            return prices[component]
    if name.startswith("octanol_"):
        a, b = prices["1_octanol"], prices["2_octanol"]
        if a == b:
            return a
        if octanol_masses is not None:
            x, y = octanol_masses
            return (a * x + b * y) / (x + y) if x + y else 0.0
    if name == "diluent":
        return prices["n_dodecane"]
    raise ValueError(f"Missing purchase price for {name}")


with (_DATA_DIR / "costing/levelized_cost_inputs.csv").open(encoding="utf-8") as stream:
    INPUTS = {r["quantity"]: float(r["value"]) for r in csv.DictReader(stream)}


def capital_recovery_factor(rate):
    """Annualize plant capital over the registered operating life."""
    return rate / (1 - (1 + rate) ** -INPUTS["operating_life"])


CRF = capital_recovery_factor(INPUTS["discount_rate"])
STAFF_PER_SHIFT = {
    "operator": INPUTS["operators"],
    "supervisor": INPUTS["supervisors"],
    "engineer": INPUTS["engineers"] * INPUTS["engineer_paid_hours"] / 8766,
}


def attach_levelized(model, obj):
    from prommis.produced_water import plant_duties

    fs = model.fs
    prices = dict(PRICES)
    prices |= obj.get("unit_prices", {})
    rate = obj.get("discount_rate", INPUTS["discount_rate"])
    crf = capital_recovery_factor(rate)
    purchase_prices = {}
    for name in fs.costing.used_flows:
        octanol_masses = None
        if name.startswith("octanol_"):
            mechanism = name.removeprefix("octanol_")
            octanol_masses = tuple(
                value(fs.losses[f"octanol_{i}_{mechanism}"]) for i in (1, 2)
            )
        purchase_prices[name] = purchase_price(
            name, prices, octanol_masses=octanol_masses
        )
    scenario = obj | dict(
        prices=prices,
        purchase_prices=purchase_prices,
        operating_hours=INPUTS["operating_hours"],
        geometry="central",
        crf=crf,
        staff_per_shift=STAFF_PER_SHIFT,
    )
    inputs = plant_duties.build(model, scenario)
    model.case.plant_inputs = inputs
    add_plant_costing(model, obj["capacity_m3_h"], levelized=inputs)
