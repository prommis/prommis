#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Balances, equipment sizing and reporting without external equilibrium libraries."""

from types import SimpleNamespace

import pyomo.environ as pe
from pyomo.util.check_units import assert_units_equivalent

from idaes.core import UnitModelBlock

import pytest

from prommis.produced_water import (
    carbonation,
    carbonation_properties,
    costing,
    extraction_properties,
    extraction_reactions,
    feeds,
    finishing,
    finishing_connections,
    finishing_costing,
    finishing_flash,
    finishing_properties,
    plant_duties,
)
from prommis.produced_water import produced_water_flowsheet as plant
from prommis.produced_water import stripping

pytestmark = pytest.mark.unit


@pytest.fixture
def upstream(monkeypatch):
    """Build the four-stage plant at its stored outlets, without solving equilibrium.

    Replace the external property calls with fixed inputs. The plant builds the
    stage balances, recycle links, inventory calculations and cost equations.
    """
    eq = SimpleNamespace(
        Amounts=lambda values: SimpleNamespace(values=values),
        Phase=lambda *args, **kw: None,
        Free=object,
        Reaction=lambda *args, **kw: None,
        Problem=SimpleNamespace,
        Continuation=SimpleNamespace,
    )
    gas = SimpleNamespace(GAS_CONSTANT_J_PER_MOL_K=8.314)
    monkeypatch.setattr(extraction_reactions, "_engine", lambda: (gas, eq))
    monkeypatch.setattr(
        extraction_reactions,
        "model",
        lambda names, packet_id: (None, dict.fromkeys(names, 0), 4.65),
    )
    monkeypatch.setattr(
        extraction_properties.EpcsaftExtractionReactionBlockData,
        "build_equilibrium",
        lambda *args: None,
    )
    adapter = SimpleNamespace(
        PropertyExternalFunction=lambda **kw: lambda *args: 0.56,
        asl_library=lambda: None,
    )
    monkeypatch.setattr(
        carbonation_properties, "_engine", lambda: (None, None, adapter)
    )
    monkeypatch.setattr(
        carbonation_properties,
        "_model",
        lambda fit: (SimpleNamespace(active_parameter_values=()), None),
    )
    monkeypatch.setattr(carbonation_properties, "_record", lambda *args: 0)
    monkeypatch.setattr(plant_duties, "sensible_heat_mj_kg", lambda: 0.188)
    # Initialization must only require singleton equation solves.
    monkeypatch.setattr(stripping, "SolverFactory", lambda _: None)
    return plant.build_upstream()


def test_upstream_inventory_and_purchases(upstream):
    fs = upstream.fs
    inputs = upstream.case.plant_inputs
    loaded = pe.value(fs.stage[1].outlet["lib2a"])
    assert pe.value(fs.strip.metals["Li"]) == pytest.approx(0.94 * loaded)
    assert pe.value(fs.strip.organic_out["lib2a"]) == pytest.approx(0.06 * loaded)
    assert inputs["equipment"]["extraction_stage"][2] == 4
    assert inputs["waste"] == ["sludge"]
    # Scale the stock acid requirement from a raw litre to 1000 m3/h.
    rate, price = inputs["purchases"]["strip_HCl31"]
    assert pe.value(rate) == pytest.approx(
        1e6 * pe.value(fs.strip.acid_mol) * 0.036461 / 0.31
    )
    assert pe.value(price) == pytest.approx(0.1)
    units = {row["Unit model"] for row in plant.unit_inventory(upstream)}
    assert {"fs.extraction", "fs.strip.unit", "fs.carbonation.reactor"} <= units
    assert "fs.extraction.mscontactor" not in units


def test_finishing_heat_and_product_basis(upstream):
    fs = upstream.fs
    for name in (
        "hot_wash",
        "bicarbonation",
        "ix_polishing",
        "decarbonation",
        "product_handling",
        "economizer",
    ):
        fs.add_component(name, pe.Block())
    fs.economizer.hot_feed = SimpleNamespace(liquid_m3_h=10)
    fs.decarbonation.cake = SimpleNamespace(lce_kg_h=1000)
    fs.decarbonation.co2_capture = 0.95
    fs.crude_kg_h = pe.Expression(expr=fs.crude_mol_h * 0.07389)
    fs.finished_t_y = pe.Expression(expr=8500)
    fs.product_handling.purity = SimpleNamespace(lower=0.995)
    for ion, limit in (("Na", 100), ("K", 50), ("Cl", 200)):
        setattr(fs.product_handling, "limit_" + ion, SimpleNamespace(upper=limit))
    with plant.costing_output():
        _, _, steam = finishing_costing.costing(
            fs,
            feed_t_y=pe.value(fs.crude_kg_h) * 8500 / 1000,
            dry=1000,
            liquid=12,
            purge=2,
            recovery=0.8,
            gross_co2=1200,
            makeup_co2=200,
            recycle_co2=1000,
            hot_return=10,
            vapor_water=200,
            tc=25,
            th=90,
            pc=2,
            ph=1,
        )
    hx = fs.economizer
    assert pe.value(hx.hot_out_C) == pytest.approx(38)
    assert pe.value(hx.recovered_MJ_h + hx.trim_MJ_h) == pytest.approx(10 * 4.18 * 65)
    # Condenser and stripper latent duties cancel at the plant boundary.
    supplied, consumed = finishing_costing.external_heat_terms(
        upstream,
        dict(
            steam_t_h=pe.value(steam),
            hot_C=90,
            cold_C=25,
            dry_product_kg_h=1000,
            circulation_m3_h=12,
            co2_return_kg_h=0.95 * 1200,
        ),
    )
    assert supplied == pytest.approx(consumed, rel=1e-12)
    row = {"total_usd_t": 20000, "purity_pct": 99.99, "Na_ppm": 70}
    streams = plant.stream_table(upstream, row)
    assert streams[0]["Li (kg/h)"] == 423
    assert streams[-1]["Na (kg/h)"] == pytest.approx(0.07)
    register = {item["Input"]: item["Value"] for item in plant.input_register(upstream)}
    assert register["Fresh-feed lithium"] == "423"
    assert register["Na2CO3 (soda ash) price"] == "0.15"
    costs = plant.costing_summary(upstream, row)
    rate, price = upstream.case.plant_inputs["purchases"]["BuPhen"]
    # At 1 t/h the hourly expenditure equals USD per tonne.
    assert costs["buphen_vom_usd_t"] == pytest.approx(pe.value(rate * price))


def test_neutral_inventories(monkeypatch):
    labels = "W LI C GAS B H OH NA K CL".split()
    monkeypatch.setattr(
        finishing_properties,
        "bicarbonate_model",
        lambda: SimpleNamespace(**{s: s for s in labels}),
    )
    q = finishing_properties.inventories(
        {"W": 50, "LI": 2, "B": 2, "Li2CO3": 1, "NA": 1, "CL": 1}
    )
    assert q == {
        "water_equivalent": 51,
        "lithium": 4,
        "carbon": 3,
        "sodium": 1,
        "chloride": 1,
    }
    neutral = finishing_properties.neutral_species(q)
    assert neutral["C"] == 2 and neutral["GAS"] == 1 and neutral["K"] == 0


def test_finishing_stream_and_temperature_difference():
    model = finishing_connections.finishing_flowsheet()
    fs = model.fs
    fs.unit = unit = UnitModelBlock()
    fs.rate = pe.Var(initialize=2, units=pe.units.kg / pe.units.hr)
    source = finishing_connections.outlet(
        fs, "source", flow={"Li": fs.rate}, temperature=300
    )
    inlet = finishing_connections.connect(fs, "transfer", source, unit, "inlet")
    pe.TransformationFactory("network.expand_arcs").apply_to(model)
    assert inlet.flow[0, "Li"].value == 2
    assert_units_equivalent(inlet.flow[0, "Li"], pe.units.kg / pe.units.hr)
    fs.rate.set_value(3)
    assert abs(pe.value(fs.transfer.expanded_block.flow_equality[0, "Li"].body)) == 1
    unit.delta_temperature_in = pe.Var(fs.time, initialize=10)
    unit.delta_temperature_out = pe.Var(fs.time, initialize=20)
    finishing_flash.delta_temperature_chen_callback(unit)
    assert pe.value(unit.delta_temperature[0]) == pytest.approx(3000 ** (1 / 3))
    assert finishing.water_saturation_bar(100) == pytest.approx(1.01325, rel=0.001)


def test_acid_stock_and_charge_balance():
    feed = feeds.feed({"Li": 6941, "Ca": 40080, "Cl": 0})
    assert feed["Cl"] == pytest.approx(3)
    conditioned = carbonation.condition({**feed, "Na": 0, "H2O": 10, "C": 0.5})
    assert conditioned["Cl"] == pytest.approx(4)
    assert conditioned["HCl31_kg"] == pytest.approx(0.036461 / 0.31)
    with pytest.raises(ValueError, match="stock mass exceeds"):
        stripping.strip_preparation(1, 0.1)


def test_hydraulics_and_equipment_limits():
    sizes = costing.hydraulics(10, 5)
    assert sizes["mixing_holdup_m3"] == pytest.approx(1.5)
    assert sizes["pump_power_kw"] == pytest.approx(
        14500 * 9.80665 * 20 / (3600 * 0.7 * 1000)
    )
    assert plant_duties.dryer_configuration(100, 409) == (1, 1)
    assert plant_duties.mvr_configuration(5) == (1, 2)
    assert plant_duties.mvr_configuration(5.01) == (2, 2)
    with pytest.raises(ValueError, match="positive"):
        plant_duties.mvr_configuration(0)
