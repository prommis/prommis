#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
r"""
Produced-Water Lithium Solvent-Extraction Plant
===============================================

Author: Tanner Polley

This flowsheet models an integrated produced-water lithium extraction and refining plant
converting Mars Hill oilfield brine into battery-grade lithium carbonate
(:math:`\ge 99.5\%\;\text{Li}_2\text{CO}_3`, :math:`\text{Na} < 100\;\text{ppm}`).

Implementation
--------------

The plant couples ten steady-state process sections in a single Pyomo/IDAES model:

1. Four-stage countercurrent solvent extraction using D2EHDTPA/BuPhen with live ePC-SAFT
   liquid-liquid phase equilibrium
2. Acid stripping and organic cleanup with closed organic recycle
3. Plant-scale sizing and REE-style capital and operating costing
4. Crude lithium carbonate precipitation and hot-water cake washing
5. Bicarbonation flash (:math:`\text{CO}_2` dissolution), ion-exchange polishing,
   thermal decarbonation flash, and finished carbonate drying and packaging
6. Optional bleed-return recycle from bicarbonation back to crude carbonation

Degrees of Freedom
------------------

Ten operating controls specify the plant when fixed for a square solve (0 degrees of freedom)
and are released during levelized-cost optimization (10 degrees of freedom):

* Upstream extraction and stripping: organic-to-aqueous ratio ``O_A``, BuPhen molarity ``B``,
  extractant-to-lithium supply ratio ``S``, and strip aqueous-to-organic ratio
  ``strip_aqueous_to_organic``
* Downstream carbonate finishing: bicarbonation temperature ``cold_C`` and total pressure
  ``cold_total_bar``, decarbonation temperature ``hot_C`` and CO2 excess pressure
  ``hot_excess_bar``, purge fraction ``bleed_fraction``, and heat-recovery effectiveness
  ``sensible_recovery``

Default Flowsheet Specifications
--------------------------------

============================================================= ========== ====================
Description                                                   Value      Units
============================================================= ========== ====================
Raw brine feed capacity                                       1000       :math:`\text{m}^3/\text{h}`
Extraction stages                                             4          :math:`\text{stages}`
Target product purity                                         >= 99.5    :math:`\text{wt}\%`
Target product sodium impurity                                < 100      :math:`\text{ppm}`
============================================================= ========== ====================

Live solves require ``epcsaft >= 0.2.1``. The finishing fallback for released IDAES
2.13 also requires ``epcsaft-pse``. See
``docs/tutorials/produced_water/lithium_setup.md``.
"""

import logging
import os
import re
import tempfile
import warnings
from contextlib import contextmanager, redirect_stdout
from dataclasses import dataclass, field, replace
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import pyomo.environ as pe

from idaes.core.util.model_statistics import degrees_of_freedom

from prommis.produced_water.finishing.finishing import HOURS, failed_checks

# Plotting helpers are re-exported for the tutorial's ``pw.plot_*`` calls.
# pylint: disable-next=unused-import
from prommis.produced_water.plotting import (
    LCE_BENCHMARKS,
    MARS_HILL_ENGINEERING_LEVERS,
    MARS_HILL_SENSITIVITY_DRIVERS,
    PFD_UNIT_REGISTRY,
    extraction_profile,
    plot_buphen_sensitivity,
    plot_control_sensitivity,
    plot_cost_breakdown,
    plot_cost_sensitivity,
    plot_cost_uncertainty,
    plot_cost_waterfall,
    plot_extraction_profile,
    plot_flowsheet,
    plot_purge_tradeoff,
)


@dataclass(frozen=True)
class BrineFeed:
    """Produced-water site chemistry (ion concentrations in mg/L).

    Provide measured concentrations for at least ``Li``, ``Na``, ``Ca``, ``Mg``,
    and ``Cl`` (or omit ``Cl`` to compute it by charge balance).
    Supply ``water_kg_per_l`` to use this assay with ``physical_water=True``.
    """

    name: str
    ions_mg_l: dict[str, float]
    close_with: str = "Cl"
    water_kg_per_l: float | None = None
    tds_mg_l: float | None = None

    @classmethod
    def from_site(cls, site: str = "MarsHill"):
        """Load a retained USGS produced-water assay by site name or ID."""
        from prommis.produced_water.process import waters as brines

        raw = brines.raw_feed(site)
        ions_mg_l = {
            ion: mol * brines.MOLAR_MASS[ion] * 1000.0
            for ion, mol in raw["mol"].items()
            if ion in brines.MOLAR_MASS
        }
        return cls(
            name=site,
            ions_mg_l=ions_mg_l,
            water_kg_per_l=raw["water_kg"],
            tds_mg_l=raw["tds_mg_l"],
        )

    def to_raw_feed(self):
        """Convert mg/L assay into the charge-balanced mol/L feed dictionary."""
        from prommis.produced_water.process import waters as brines

        assay = dict(self.ions_mg_l)
        assay.setdefault(self.close_with, 0.0)
        missing = [k for k in ("Li", "Na", "Ca", "Mg") if k not in assay]
        if missing:
            raise ValueError(f"BrineFeed missing required ions (mg/L): {missing}")
        mol = brines.feed(assay, close_with=self.close_with)
        return {
            "name": self.name,
            "site": self.name,
            "water_kg": self.water_kg_per_l,
            "tds_mg_l": self.tds_mg_l,
            "mol": mol,
            "labels": [],
        }


@dataclass(frozen=True)
class SolventSystem:
    """Solvent-extraction chemistry, stage count, and economic parameter overrides."""

    name: str = "D2EHDTPA-Figiel"
    stages: int = 4
    ln_K_Li_Mg_Ca: tuple[float, float, float] | None = None
    packet_id: str | None = None
    entrainment_l_per_l: float | None = None
    unit_prices: dict[str, float] = field(default_factory=dict)
    design_range: dict | None = None


D2EHDTPA_BUPHEN = SolventSystem()


def _resolve_brine(brine):
    if brine is None:
        return None
    if isinstance(brine, BrineFeed):
        return brine.to_raw_feed()
    if isinstance(brine, dict):
        if "mol" in brine:
            return brine
        return BrineFeed(name="custom", ions_mg_l=brine).to_raw_feed()
    raise TypeError(f"Unsupported brine specification: {type(brine).__name__}")


def operating_window(brine, *, solvent=None, physical_water=False, design_point=None):
    """Screen a fresh-feed assay against the estimated D2EHDTPA/BuPhen window.

    Accepts a site name/ID, :class:`BrineFeed`, or ion concentrations in mg/L.
    An outside-domain assay returns its diagnostic and no square recipe. The
    envelope uses a retained lithium recycle estimate. A ``design_point`` can
    override the selected recipe within that envelope. Thermodynamic transfer
    to another brine chemistry requires separate validation.
    """
    from prommis.produced_water.extraction import d2ehdtpa_buphen_accounts as accounts
    from prommis.produced_water.process import design, feeds, waters

    raw = waters.raw_feed(brine) if isinstance(brine, str) else _resolve_brine(brine)
    water_basis, water_mol_l = feeds.extraction_water_basis(
        raw, physical_water=physical_water
    )
    solvent = solvent or D2EHDTPA_BUPHEN
    _, record = design.selected_plants()["MarsHill", "all_data"]
    baseline = record["candidate"]["design_range"]
    limits = accounts.merge_design_range(baseline, solvent.design_range)
    extrapolated = any(
        lo < old_lo or hi > old_hi
        for (lo, hi), (old_lo, old_hi) in (
            (limits["sites_mol_l"], baseline["sites_mol_l"]),
            (
                limits["strip_aqueous_to_organic_bounds"],
                baseline["strip_aqueous_to_organic_bounds"],
            ),
            *((limits["bounds"][k], old) for k, old in baseline["bounds"].items()),
        )
    ) or bool(set(limits["stages"]) - set(baseline["stages"]))
    li = raw["mol"]["Li"]
    mass = 1000 * waters.MOLAR_MASS["Li"]
    window = accounts.operating_limits(limits)
    for band in window.values():
        band["inlet_mg_l"] = tuple(n * mass for n in band["inlet_mol_l"])
        band["fresh_mg_l"] = tuple(n * mass for n in band["fresh_mol_l"])
    recipe, diagnostic, estimated_sites = None, None, None
    try:
        recipe = accounts.square_recipe(
            li, limits, solvent.stages, design_point=design_point
        )
    except accounts.OutsideDomain as exc:
        diagnostic = str(exc)
    else:
        estimated_sites = (
            li / (1 - accounts.RECYCLED_LI_FRACTION) * recipe["S"] / recipe["O_A"]
        )
    exp_low, exp_high = accounts.EXPERIMENTAL_SITES_MOL_L
    return {
        **window,
        "name": raw.get("name"),
        "fresh_li_mg_l": li * mass,
        "estimated_inlet_li_mg_l": li * mass / (1 - accounts.RECYCLED_LI_FRACTION),
        "tds_mg_l": raw.get("tds_mg_l"),
        "water_mass_basis": water_basis,
        "water_mol_l": water_mol_l,
        "ca_mg_li_mass_ratio": (
            sum(raw["mol"].get(e, 0) * waters.MOLAR_MASS[e] for e in ("Ca", "Mg"))
            / (li * waters.MOLAR_MASS["Li"])
            if li > 0
            else None
        ),
        "unrepresented_ions_mol_per_mol_li": (
            feeds.unrepresented_ions(raw) if li > 0 else {}
        ),
        "square_recipe": recipe,
        "estimated_sites_mol_l": estimated_sites,
        "experimental_sites_mol_l": accounts.EXPERIMENTAL_SITES_MOL_L,
        "inside_experimental_sites": (
            estimated_sites is not None and exp_low <= estimated_sites <= exp_high
        ),
        "internal_organic_recycle_assumed": accounts.internal_organic_recycle_assumed(
            recipe["O_A"] if recipe is not None else None
        ),
        "design_range_extrapolated": extrapolated,
        "diagnostic": diagnostic,
    }


def build_extraction_cascade(
    stages=None,
    *,
    O_A=None,
    B=None,
    S=None,
    solvent="D2EHDTPA-Figiel",
    site=None,
    brine=None,
    synthetic_softened=None,
    physical_water=False,
):
    """Build and initialize a standalone countercurrent extraction cascade.

    With no feed specified, use the softened MS2 teaching feed. Supplying a
    site or assay uses its reported ions unless synthetic softening is requested.
    For that feed, omitted controls are selected from the fresh-lithium basis.
    """
    from prommis.produced_water.extraction import d2ehdtpa_buphen_accounts as accounts
    from prommis.produced_water.extraction import d2ehdtpa_buphen_stage as d2_stage
    from prommis.produced_water.extraction import stage
    from prommis.produced_water.process import feeds as records
    from prommis.produced_water.process import waters as brines

    system = (
        solvent
        if isinstance(solvent, SolventSystem)
        else SolventSystem(solvent, stages=3)
    )
    stages = system.stages if stages is None else stages
    chemistry = records.extraction_chemistry(
        system.name, ln_k=system.ln_K_Li_Mg_Ca, packet_id=system.packet_id
    )
    teaching_feed = brine is None and site is None
    if synthetic_softened is None:
        synthetic_softened = teaching_feed
    raw = _resolve_brine(brine) or brines.raw_feed(site or "MS2")
    feed = records.extraction_feed(
        raw,
        system.name,
        synthetic_softened=synthetic_softened,
        physical_water=physical_water,
    )
    limits = accounts.merge_design_range(accounts.CALIBRATED_RANGE, system.design_range)
    controls = {k: v for k, v in dict(B=B, S=S, O_A=O_A).items() if v is not None}
    lithium = feed["model_feed"]["Li"]
    if teaching_feed:
        controls = dict(B=1.0, S=1.5, O_A=1.8153) | controls
    elif len(controls) < 3:
        controls = accounts.square_recipe(
            lithium, limits, stages, design_point=controls, recycled_li_fraction=0.0
        )
        controls.pop("strip_aqueous_to_organic")
    design = controls | {
        "Sr_decade": 0.0,
        "site_basis_li_mol_l": lithium,
        "ln_K_Li_Mg_Ca": chemistry["ln_k"],
    }
    recycle_assumed = accounts.internal_organic_recycle_assumed(controls["O_A"])
    with equilibrium_output():
        model = d2_stage.build_flowsheet(
            feed,
            solvent=system.name,
            stages=stages,
            scenario=design,
            design_range=limits,
            packet_id=chemistry["packet"],
        )
        profile = d2_stage.single_contact_profile(model, design)
        stage.initialize(model, [profile] * stages)
        d2_stage.decisions(model)
    model.internal_organic_recycle_assumed = recycle_assumed
    return model


def solve_extraction_cascade(model):
    """Solve a standalone D2EHDTPA/BuPhen extraction cascade and return the solver result."""
    from prommis.produced_water.extraction import stage
    from prommis.produced_water.extraction.d2ehdtpa_buphen_accounts import (
        internal_organic_recycle_assumed,
    )

    with TemporaryDirectory() as logs, equilibrium_output():
        result = stage.solve(model, Path(logs) / "extraction_cascade.log")
    model.internal_organic_recycle_assumed = internal_organic_recycle_assumed(
        pe.value(model.case.decisions["O_A"])
    )
    result["internal_organic_recycle_assumed"] = model.internal_organic_recycle_assumed
    return result


def _square_solver():
    # The public conda installation includes the executable IPOPT interface.
    # Keep the fixed upstream recipe near its initialized bound values.
    return pe.SolverFactory(
        "ipopt",
        options=dict(
            tol=1e-9,
            bound_relax_factor=0,
            bound_push=1e-11,
            bound_frac=1e-11,
            mu_init=1e-8,
            max_iter=90,
        ),
    )


def build_upstream(
    model=None,
    *,
    brine=None,
    site="MarsHill",
    solvent=None,
    stages=None,
    capacity_m3_h=1000,
    square_start=False,
    design_point=None,
    physical_water=False,
):
    """Build the upstream SX, strip, cleanup, MVR, and crude carbonation train onto ``model``.

    Pass a Pyomo ``ConcreteModel`` (with or without an existing ``FlowsheetBlock`` at ``m.fs``)
    or omit ``model`` to create one automatically.
    """
    from prommis.produced_water.extraction.d2ehdtpa_buphen_accounts import OutsideDomain

    raw = _resolve_brine(brine)
    system = solvent or D2EHDTPA_BUPHEN
    if stages is not None:
        system = replace(system, stages=stages)
    window = operating_window(
        site if raw is None else raw,
        solvent=system,
        physical_water=physical_water,
        design_point=design_point,
    )
    if window["diagnostic"]:
        raise OutsideDomain(window["diagnostic"])

    from prommis.produced_water.finishing.unified_flowsheet import (
        build_upstream as _build_upstream,
    )

    if window["design_range_extrapolated"]:
        warnings.warn(
            "SolventSystem.design_range extends beyond the calibrated D2EHDTPA/BuPhen "
            "range. The resulting plant estimates are exploratory.",
            UserWarning,
            stacklevel=2,
        )
    with costing_output(), equilibrium_output():
        model, controls = _build_upstream(
            model,
            brine=raw,
            site=site,
            solvent=None if solvent == D2EHDTPA_BUPHEN else solvent,
            stages=stages,
            square=square_start,
            square_solver=_square_solver(),
            objective_inputs={"capacity_m3_h": capacity_m3_h},
            design_point=design_point,
            physical_water=physical_water,
        )
    model.brine_window = window
    model.operating_controls = controls
    model.operating_basis = {name: pe.value(var) for name, var in controls.items()}
    return model


def add_finishing_package(
    model,
    *,
    finishing_return_route="none",
    bleed_return=None,
    square_start=None,
    flash_builder=None,
    crude_cake_mother_mol_kg=None,
    crude_cake_hardness_kg_kg=None,
):
    """Attach the modular, extraction-agnostic battery-grade Li2CO3 finishing package onto ``model``.

    Connects cake wash, cold CO2 bicarbonation, ion-exchange polishing, hot thermal decarbonation
    with economizer, and drying/milling to the crude Li2CO3 stream produced upstream.
    """
    from prommis.produced_water.finishing.unified_flowsheet import (
        add_finishing_package as _add_finishing_package,
    )

    with costing_output(), equilibrium_output():
        model, controls = _add_finishing_package(
            model,
            bleed_return=bleed_return or finishing_return_route,
            square=square_start,
            flash_builder=flash_builder,
            crude_cake_mother_mol_kg=crude_cake_mother_mol_kg,
            crude_cake_hardness_kg_kg=crude_cake_hardness_kg_kg,
        )
    model.operating_controls = controls
    model.operating_basis = {name: pe.value(var) for name, var in controls.items()}
    return model


def build(
    model=None,
    *,
    brine=None,
    site="MarsHill",
    solvent=None,
    stages=None,
    finishing_return_route="none",
    capacity_m3_h=1000,
    square_start=False,
    bleed_return=None,
    flash_builder=None,
    design_point=None,
    physical_water=False,
    crude_cake_mother_mol_kg=None,
    crude_cake_hardness_kg_kg=None,
):
    """Build the complete upstream + finishing plant onto ``model`` (creating one if omitted).

    Pass a Pyomo ``ConcreteModel`` as ``model`` (standard IDAES/PrOMMiS pattern), plus optional
    ``brine`` (:class:`BrineFeed` or ``{ion: mg_L}`` dict), ``site``, ``solvent``
    (:class:`SolventSystem`), or ``stages`` to customize the plant. A ``design_point``
    mapping overrides the selected square controls within the selected range.
    Set ``physical_water=True`` to use the feed water mass instead of the nominal
    calibration inventory. The optional crude-cake assays supply K and Cl in
    mol/kg of mother liquor and Ca and Mg in kg/kg of crude lithium carbonate.

    When the installed IDAES ``Flash`` accepts ``phase_outlet_map``, the two finishing
    flashes are IDAES ``Flash`` units on the ePC-SAFT electrolyte property package and the
    economizer is an IDAES ``HeatExchanger``. Otherwise the finishing train uses the
    reactive electrolyte flash and the algebraic economizer. ``flash_builder`` overrides
    the choice.
    """
    model = build_upstream(
        model,
        brine=brine,
        site=site,
        solvent=solvent,
        stages=stages,
        capacity_m3_h=capacity_m3_h,
        square_start=square_start,
        design_point=design_point,
        physical_water=physical_water,
    )
    return add_finishing_package(
        model,
        finishing_return_route=finishing_return_route,
        bleed_return=bleed_return,
        square_start=square_start,
        flash_builder=flash_builder,
        crude_cake_mother_mol_kg=crude_cake_mother_mol_kg,
        crude_cake_hardness_kg_kg=crude_cake_hardness_kg_kg,
    )


def set_operating_conditions(model, **settings):
    """Fix four upstream and six finishing controls at the build recipe, with optional overrides."""
    unknown = settings.keys() - model.operating_controls.keys()
    if unknown:
        raise ValueError(f"Unknown controls: {sorted(unknown)}")
    for name, var in model.operating_controls.items():
        var.fix(settings.get(name, model.operating_basis[name]))


def set_scaling(model):
    """Use IPOPT gradient scaling for the coupled balances and cost objective."""
    model.ipopt_scaling = {"nlp_scaling_method": "gradient-based"}


def initialize_system(model):
    """Initialize the finishing units from the retained upstream feed and cake assay."""
    from prommis.produced_water.process import strip_and_carbonation as carbonation

    with costing_output(), equilibrium_output():
        # Start the carbonation Li2CO3 solid amount at the Engine value for the current NaCl molality.
        carbonation.seed_equilibrium(model.fs)
        model.initialize_finishing()


def solve_system(model):
    """Solve the coupled balances and return the finished product and cost accounts."""
    from prommis.produced_water.extraction.d2ehdtpa_buphen_accounts import (
        internal_organic_recycle_assumed,
    )

    options = dict(
        tol=1e-8,
        max_iter=180,
        bound_relax_factor=0,
        bound_push=1e-11,
        bound_frac=1e-11,
        mu_init=1e-8,
        hessian_approximation="exact",
    )
    if degrees_of_freedom(model) == 0:
        # The closure report converts the flash residual to kg/h at plant scale.
        options.update(tol=1e-10, constr_viol_tol=1e-10, OF_acceptable_iter=0)
    with TemporaryDirectory() as scratch, equilibrium_output():
        log = Path(scratch) / "ipopt.log"
        result = pe.SolverFactory("ipopt").solve(
            model, options=options | model.ipopt_scaling, logfile=str(log)
        )
        pe.assert_optimal_termination(result)
        row, costs, diagnostics = model.report_solution(log.read_text())
    errors = failed_checks(row, diagnostics)
    if errors:
        raise ValueError(", ".join(errors))
    return row | {
        "overall_pct": pe.value(model.fs.raw_to_crude) * row["recovery_pct"],
        "dof": degrees_of_freedom(model),
        "water_mass_basis": model.case.physical_feed["water_mass_basis"],
        "water_mol_l": model.case.physical_feed["water_mol_l"],
        "design_range_extrapolated": getattr(model, "brine_window", {}).get(
            "design_range_extrapolated", False
        ),
        "internal_organic_recycle_assumed": internal_organic_recycle_assumed(
            pe.value(model.case.decisions["O_A"])
        ),
        "ipopt_iterations": diagnostics["ipopt_iterations"],
        "finishing_accounts": costs,
    }


def add_costing(model):
    """Combine the attached upstream and finishing accounts on an annual finished-product basis."""
    fs = model.fs
    fs.finished_t_y = pe.Expression(expr=fs.decarbonation.cake.lce_kg_h * HOURS / 1000)
    fs.delivered_cost_usd_y = pe.Expression(
        expr=model.obj.expr * 1000 * fs.finished_t_y
    )


def optimize_model(model, *, finishing_return_fraction=0.0, bleed_return_fraction=None):
    """Release the ten controls and minimize cost per tonne of finished carbonate."""
    if bleed_return_fraction is None:
        bleed_return_fraction = finishing_return_fraction
    if not 0 <= bleed_return_fraction <= 1:
        raise ValueError("Bleed return fraction must lie in [0, 1]")
    loop = model.fs.component("finishing_return")
    if loop is not None:
        loop.fraction.set_value(bleed_return_fraction)
    elif bleed_return_fraction:
        raise ValueError("Build with a bleed return destination first")
    controls = model.operating_controls
    ratio, supply = (controls[key] for key in ("O_A", "S"))
    seed_ratio = None
    if not model.fs.bicarbonation.k.is_variable_type() and all(
        var.fixed for var in controls.values()
    ):
        # Raise organic flow and site supply at constant square-recipe S/O/A.
        # Potassium-free finishing can select
        # a higher-cost basin when released directly from the square recipe.
        seed_ratio = min(ratio.ub, pe.value(ratio) * supply.ub / pe.value(supply))
    for var in controls.values():
        var.unfix()
    if seed_ratio is None or seed_ratio <= pe.value(ratio):
        return solve_system(model)

    start = [(var, var.value) for var in model.component_data_objects(pe.Var)]
    ratio.fix(seed_ratio)
    cost_limit = None
    try:
        solve_system(model)
        cost_limit = pe.value(model.obj)
    except (RuntimeError, ValueError) as exc:
        for var, value in start:
            var.set_value(value, skip_validation=True)
        warnings.warn(
            f"Solvent loading warm start failed: {exc}", UserWarning, stacklevel=2
        )
    finally:
        ratio.unfix()

    if cost_limit is None:
        return solve_system(model)
    # The feasible warm solve supplies a valid upper bound on minimum cost.
    ceiling = pe.Constraint(expr=model.obj.expr <= cost_limit)
    model.add_component("_optimization_cost_ceiling", ceiling)
    try:
        return solve_system(model)
    finally:
        model.del_component(ceiling)


def screen_operating_controls(model):
    """Optimize delivered cost with one operating control released at a time.

    Starting from the solved square plant, each control is released alone (one degree of
    freedom) and every solve restarts from the same square solution. The fixed recipe and
    the square solution are restored before returning.
    """
    controls = model.operating_controls
    for var in controls.values():
        var.fix()
    variables = list(model.component_data_objects(pe.Var))
    start = [var.value for var in variables]

    def restore():
        for var, value in zip(variables, start):
            var.set_value(value, skip_validation=True)

    base_cost = solve_system(model)["total_usd_t"]
    rows = []
    try:
        for name, var in controls.items():
            restore()
            base = pe.value(var)
            var.unfix()
            try:
                row = solve_system(model)
                optimum = pe.value(var)
            finally:
                var.fix(base)
            rows.append(
                {
                    "control": name,
                    "base": base,
                    "optimum": optimum,
                    "lower": var.lb,
                    "upper": var.ub,
                    "base_usd_t": base_cost,
                    "opt_usd_t": row["total_usd_t"],
                    "savings_usd_t": base_cost - row["total_usd_t"],
                    "overall_pct": row["overall_pct"],
                    "Na_ppm": row["Na_ppm"],
                }
            )
    finally:
        restore()
    return rows


def costing_summary(model, row):
    """Return a unified QGESS/REECosting summary combining upstream and finishing blocks."""
    fs = model.fs
    pc, fc = fs.plant_costing, fs.finishing_costing
    finished_t_y = pe.value(fs.finished_t_y)
    tpc_musd = pe.value(pc.total_TPC) + pe.value(fc.total_TPC)
    ann_capex_musd = pe.value(pc.annualized_cost) + pe.value(fc.annualized_cost)
    fom_musd = pe.value(pc.total_fixed_OM_cost) + pe.value(fc.total_fixed_OM_cost)
    capex_usd_t = ann_capex_musd * 1e6 / finished_t_y
    fom_usd_t = fom_musd * 1e6 / finished_t_y
    total_usd_t = float(row["total_usd_t"])
    vom_usd_t = total_usd_t - capex_usd_t - fom_usd_t

    inputs = model.case.plant_inputs
    makeup_rate, buphen_price = inputs["purchases"]["BuPhen"]
    buphen_vom_usd_t = (
        pe.value(
            pe.units.convert(
                makeup_rate * buphen_price, pe.units.USD_2023 / pe.units.hr
            )
        )
        * inputs["operating_hours"]
        / finished_t_y
    )
    buphen_kg_per_t = (
        1.2 * pe.value(makeup_rate) * inputs["operating_hours"]
        + inputs["crf"] * pe.value(inputs["fill_mass_kg"]["BuPhen"])
    ) / finished_t_y
    return {
        "finished_lce_t_y": finished_t_y,
        "total_tpc_musd": tpc_musd,
        "capex_usd_t": capex_usd_t,
        "fom_usd_t": fom_usd_t,
        "vom_usd_t": vom_usd_t,
        "buphen_vom_usd_t": buphen_vom_usd_t,
        "other_vom_usd_t": vom_usd_t - buphen_vom_usd_t,
        "buphen_kg_per_t": buphen_kg_per_t,
        "buphen_price_usd_kg": pe.value(buphen_price),
        "total_usd_t": total_usd_t,
    }


def sweep_finishing_bleed(model, bleeds):
    """Evaluate delivered cost and sodium assay across fixed finishing-bleed fractions.

    Holds the other nine operating controls at their current values, temporarily relaxes
    product grade limits so off-spec points solve cleanly, and restores the optimized
    state before returning.
    """
    limit_na = model.fs.product_handling.limit_Na
    grade_limits = [
        limit_na,
        model.fs.product_handling.limit_Cl,
        model.fs.product_handling.limit_K,
    ]
    for control in model.operating_controls.values():
        control.fix()
    for constraint in grade_limits:
        constraint.deactivate()
    rows = []
    try:
        for bleed in bleeds:
            model.operating_controls["bleed_fraction"].fix(bleed)
            row = solve_system(model)
            rows.append(
                {
                    "Bleed (%)": 100.0 * bleed,
                    "Cost (USD/t)": row["total_usd_t"],
                    "Na (ppm solids)": row["Na_ppm"],
                    "Na (mg/kg carbonate)": pe.value(limit_na.body),
                }
            )
    finally:
        for constraint in grade_limits:
            constraint.activate()
        optimize_model(model)
    return rows


def input_register(model):
    """Return a complete audit table of operating controls, fixed assumptions, limits, and prices."""
    from prommis.produced_water.extraction import d2ehdtpa_buphen_accounts as d2_acc
    from prommis.produced_water.finishing import accounts as fin_acc
    from prommis.produced_water.finishing.finishing import K_FIT
    from prommis.produced_water.process import carbonation, waters

    fs = model.fs
    job = model.unified_candidate
    assumptions = model.case.process_assumptions
    chem = model.case.chemistry
    rows = []

    def add(section, name, val, units, status, why):
        rows.append(
            {
                "Section": section,
                "Input": name,
                "Value": val,
                "Units": units,
                "Status / Bounds": status,
                "Origin & Why": why,
            }
        )

    # 1. Feed & plant scale
    add(
        "Feed & scale",
        "Raw brine site",
        job["site"],
        "—",
        "Fixed input",
        "Given produced-water brine assay",
    )
    add(
        "Feed & scale",
        "Fresh-feed lithium",
        f"{model._upstream_context['raw']['mol']['Li'] * waters.MOLAR_MASS['Li'] * 1000:.4g}",
        "mg/L",
        "Fixed input",
        "Fresh produced-water assay before recycle",
    )
    add(
        "Feed & scale",
        "Raw brine feed capacity",
        f"{job['objective']['capacity_m3_h']:,.0f}",
        "m3/h",
        "Fixed input",
        "Common commercial-scale throughput basis (SW Arkansas DFS)",
    )
    add(
        "Feed & scale",
        "Operating hours",
        f"{fin_acc.HOURS:,.0f}",
        "h/y",
        "Fixed input",
        "Annual operating factor from TEA financial basis",
    )
    add(
        "Feed & scale",
        "Extraction stages",
        str(len(fs.stages)),
        "stages",
        "Fixed structure",
        "Countercurrent PrOMMiS SolventExtraction cascade",
    )

    # 2. All 10 operating controls (DOFs)
    control_meta = {
        "O_A": (
            "L org / L aq",
            "Organic flow per unit mixed aqueous feed",
        ),
        "B": (
            "mol/L org",
            "BuPhen concentration in the organic phase",
        ),
        "S": (
            "mol sites / mol Li",
            "Site supply on mixed-feed lithium basis",
        ),
        "strip_aqueous_to_organic": (
            "L aq / L org",
            "Strip liquor flow per unit organic feed",
        ),
        "cold_C": (
            "C",
            "Square start (25 C) uses ambient cooling before optimizing chiller duty",
        ),
        "cold_total_bar": (
            "bar",
            "Square start (2.0 bar) ensures CO2 partial pressure >= 1 bar in cold flash",
        ),
        "hot_C": (
            "C",
            "Square start (90 C) drives rapid thermal bicarbonate decomposition",
        ),
        "hot_excess_bar": (
            "bar",
            "Square start (0.20 bar) keeps headspace safely above steam saturation",
        ),
        "bleed_fraction": (
            "fraction",
            "Conservative square start (0.16) keeps product Na well below 100 mg/kg",
        ),
        "sensible_recovery": (
            "fraction",
            "Square start (0.85) sets realistic economizer effectiveness before optimization",
        ),
    }
    for name, var in model.operating_controls.items():
        unit, why = control_meta.get(name, ("—", "Flowsheet operating control"))
        if name in d2_acc.PUBLISHED_RECIPE:
            why += f". Build recipe: {model.operating_basis[name]:.4g}"
        lo, hi = var.bounds
        state = "Fixed (DOF=0)" if var.fixed else "Free (DOF)"
        add(
            "Operating control",
            f"{name} ({var.name})",
            f"{pe.value(var):.4g}",
            unit,
            f"{state}; [{lo:g}, {hi:g}]",
            why,
        )

    # 3. Fixed upstream process & ePC-SAFT parameters
    strip_f = d2_acc.BASIS["strip_fractions"][job["case"]]
    ln_k = job["d2_aqueous"]["ln_k"]
    add(
        "2.1 Extract (ePC-SAFT)",
        "Extraction T / P",
        f"{chem.problem.T:.2f} / {chem.problem.P / 1e5:.3f}",
        "K / bar",
        "Fixed thermodynamic",
        "Ambient 25 C, 1 atm ePC-SAFT reactive-LLE calibration basis",
    )
    add(
        "2.1 Extract (ePC-SAFT)",
        "Calibrated ln K (Li, Mg, Ca)",
        f"[{ln_k[0]:.3f}, {ln_k[1]:.3f}, {ln_k[2]:.3f}]",
        "—",
        "Fixed thermodynamic",
        "Fitted D2EHDTPA/BuPhen exchange constants for ePC-SAFT LLE",
    )
    add(
        "2.1 Extract (ePC-SAFT)",
        "Raffinate & strip entrainment",
        f"{assumptions['entrainment_l_per_l'] * 0.831 * 1e6:.0f} ({assumptions['entrainment_l_per_l']:.2e})",
        "mg/L (L/L)",
        "Fixed assumption",
        "Base SX plant entrainment loss (Sole & Tinkler 2016; rho=0.831 kg/L)",
    )
    add(
        "2.2 Strip (algebraic)",
        "Fixed strip transfer fractions",
        f"Li/Na {strip_f['Li']:.0%}; Mg/Ca/Sr {strip_f['Mg']:.0%}",
        "fraction",
        "Fixed assumption",
        "Single-pass HCl acid-strip recovery on closed organic recycle",
    )
    add(
        "2.2 Strip (algebraic)",
        "Max strip HCl strength",
        f"{assumptions.get('strip_hcl_limit_mol_l', 0.30):.2f}",
        "mol/L",
        "Constraint upper bound",
        "Caps strip acid concentration via 31 wt% HCl stock dilution balance",
    )
    add(
        "2.3 Clean & Evap (alg.)",
        "Sludge moisture / wash",
        f"{assumptions['moisture']:.0%} / {assumptions['wash_volumes']} vol",
        "wt% / vol",
        "Fixed assumption",
        "Divalent precipitation filter cake wetness and displacement wash",
    )
    add(
        "2.3 Clean & Evap (alg.)",
        "MVR concentrate Li target",
        f"{assumptions['concentrate_li_mol_kg']:.2f}",
        "mol Li / kg H2O",
        "Fixed assumption",
        "Evaporator outlet concentration feeding primary carbonation",
    )
    add(
        "2.4 Carbonate (ePC-SAFT)",
        "Carbonation T / P / excess CO3",
        f"{assumptions['carbonation_temperature_k'] - 273.15:.0f} C / {carbonation.PRESSURE_PA / 1e5:.1f} bar / {carbonation.EXCESS_CARBONATE_MOL_KG:.2f} mol/kg",
        "—",
        "Fixed thermodynamic",
        "70 C Li2CO3 precipitation SLE (Wang/Zhou ePC-SAFT fit)",
    )
    add(
        "2.4 Carbonate (ePC-SAFT)",
        "Mother recycle / upstream return",
        f"{assumptions['mother_recycle']:.0%} / {assumptions['mother_liquor_return']:.0%}",
        "fraction",
        "Fixed assumption",
        "90% internal crystallizer recycle; purge conditioned with HCl to SX",
    )

    # 4. Fixed finishing parameters & grade constraints
    add(
        "2.5 Finishing (ePC-SAFT)",
        "Bicarbonate k_Li,HCO3",
        f"{K_FIT:.4f}",
        "—",
        "Fixed thermodynamic",
        "Fitted binary interaction parameter in ePC-SAFT carbonate property package flashes",
    )
    add(
        "2.5 Finishing (alg.)",
        "Cake wash ratio / displacement",
        "0.25 / 90%",
        "kg/kg / %",
        "Fixed assumption",
        "Hot-water crude cake wash; 10.5 wt% cake wetness; 1% IX divalent slip",
    )
    add(
        "2.5 Finishing (alg.)",
        "CO2 gas recycle capture",
        f"{pe.value(fs.decarbonation.co2_capture):.0%}",
        "fraction",
        "Fixed parameter",
        "Recycles 95% of decarbonation CO2 overhead back to cold bicarbonation",
    )
    ph = fs.product_handling
    add(
        "Grade limit",
        "Minimum Li2CO3 purity",
        f">= {pe.value(ph.purity.lower) * 100:.1f}",
        "wt%",
        "Inequality constraint",
        "Battery-grade lithium carbonate purity specification",
    )
    add(
        "Grade limit",
        "Max Na / K / Cl impurities",
        f"<= {pe.value(ph.limit_Na.upper):.0f} / {pe.value(ph.limit_K.upper):.0f} / {pe.value(ph.limit_Cl.upper):.0f}",
        "mg/kg Li2CO3",
        "Inequality constraints",
        "Battery-grade impurity ceilings (Na <= 100 mg/kg is active at optimum)",
    )

    # 5. Economic & reagent price basis
    purchases = model.case.plant_inputs["purchases"]
    add(
        "Economics (QGESS)",
        "Discount rate / plant life",
        f"{fin_acc.RATE:.0%} / {fin_acc.FINANCE['operating_life']:.0f} y (CRF {fin_acc.CRF:.4f})",
        "—",
        "Fixed financial",
        "2023 USD constant-dollar capital recovery factor",
    )
    for key, label in (
        ("BuPhen", "BuPhen synergist price"),
        ("D2EHDTPA", "D2EHDTPA extractant price"),
        ("octanol_entrainment", "Octanol modifier price"),
        ("diluent", "Diluent (dodecane) price"),
        ("regeneration_NaOH", "NaOH price"),
        ("strip_HCl31", "HCl (31 wt%) price"),
        ("carbonation_Na2CO3", "Na2CO3 (soda ash) price"),
        ("purchased_power", "Electricity price"),
        ("purchased_heat", "Steam / heat price"),
    ):
        if key in purchases:
            _, price = purchases[key]
            add(
                "Economics (QGESS)",
                label,
                f"{pe.value(price):.4g}",
                str(pe.units.get_units(price)),
                "Fixed unit price",
                "Active QGESS / REECosting price basis on this model",
            )
    return rows


def unit_inventory(model):
    """Return every process unit model on ``model.fs`` with its class and PFD label.

    Plain ``UnitModelBlock``s on the flowsheet hold equipment cost accounts, and a unit nested
    inside another unit (the ``MSContactor`` core of each ``SolventExtraction``) is part of
    its parent, so neither is listed.
    """
    from idaes.core import UnitModelBlock, UnitModelBlockData

    def is_unit(block):
        return isinstance(block, UnitModelBlockData) and not isinstance(
            block, UnitModelBlock
        )

    rows = []
    for block in model.fs.component_data_objects(pe.Block, descend_into=True):
        if not is_unit(block) or is_unit(block.parent_block()):
            continue
        cls = type(block).__name__.removeprefix("_Scalar")
        module = {c.__name__: c.__module__ for c in type(block).__mro__}[cls]
        spec = PFD_UNIT_REGISTRY.get(block.name)
        rows.append(
            {
                "Unit model": block.name,
                "PFD label": spec.label if spec else "—",
                "Class": cls,
                "Library": {"prommis": "PrOMMiS", "idaes": "IDAES"}.get(
                    module.split(".")[0], module
                ),
            }
        )
    return rows


def stream_table(model, row=None):
    """Return key process-boundary stream flows and lithium balances as a list of dicts."""
    fs = model.fs
    q_l_h = float(model.unified_candidate["objective"]["capacity_m3_h"]) * 1000.0
    li_mw = 6.941e-3  # kg/mol
    na_mw = 22.9898e-3  # kg/mol
    feed_aq = model.case.feeds[0]
    raff = fs.stage[len(fs.stages)].outlet
    raw_li_kg_h = feed_aq["lithium-cation"] * q_l_h * li_mw
    raw_na_kg_h = feed_aq["sodium-cation"] * q_l_h * na_mw
    raff_li_kg_h = pe.value(raff["lithium-cation"]) * q_l_h * li_mw
    raff_na_kg_h = pe.value(raff["sodium-cation"]) * q_l_h * na_mw
    strip_li_kg_h = pe.value(fs.strip.metals["Li"]) * q_l_h * li_mw
    strip_na_kg_h = pe.value(fs.strip.metals["Na"]) * q_l_h * na_mw
    crude_lce_kg_h = pe.value(fs.crude_kg_h)
    crude_li_kg_h = crude_lce_kg_h * (2 * 6.941 / 73.891)
    finished_lce_kg_h = pe.value(fs.decarbonation.cake.lce_kg_h)
    finished_li_kg_h = finished_lce_kg_h * (2 * 6.941 / 73.891)
    product_na_kg_h = (
        round(finished_lce_kg_h * row["Na_ppm"] * 1e-6, 4)
        if row and "Na_ppm" in row
        else "—"
    )
    product_notes = (
        f"{row['purity_pct']:.3f} wt% Li2CO3; {row['Na_ppm']:.1f} ppm Na"
        if row and "purity_pct" in row and "Na_ppm" in row
        else "Finished product"
    )
    return [
        {
            "Stream": "Raw brine feed",
            "Total flow": f"{q_l_h / 1000:.0f} m3/h",
            "Li (kg/h)": round(raw_li_kg_h, 2),
            "Na (kg/h)": round(raw_na_kg_h, 1),
            "Notes": model.unified_candidate["site"],
        },
        {
            "Stream": "Extraction raffinate",
            "Total flow": f"{q_l_h / 1000:.0f} m3/h",
            "Li (kg/h)": round(raff_li_kg_h, 2),
            "Na (kg/h)": round(raff_na_kg_h, 1),
            "Notes": f"{100 * (1 - raff_li_kg_h / raw_li_kg_h):.1f}% Li extracted; Na-exchanged brine",
        },
        {
            "Stream": "Loaded strip liquor",
            "Total flow": "Concentrated HCl strip",
            "Li (kg/h)": round(strip_li_kg_h, 2),
            "Na (kg/h)": round(strip_na_kg_h, 2),
            "Notes": "Includes carbonation recycle; to cleanup & MVR",
        },
        {
            "Stream": "Crude Li2CO3 cake",
            "Total flow": f"{crude_lce_kg_h:.1f} kg/h",
            "Li (kg/h)": round(crude_li_kg_h, 2),
            "Na (kg/h)": "—",
            "Notes": "To bicarbonation finishing",
        },
        {
            "Stream": "Battery-grade Li2CO3",
            "Total flow": f"{finished_lce_kg_h:.1f} kg/h",
            "Li (kg/h)": round(finished_li_kg_h, 2),
            "Na (kg/h)": product_na_kg_h,
            "Notes": product_notes,
        },
    ]


_SPECIES_LABELS = {
    "water": "H₂O",
    "H2O": "H₂O",
    "lithium-cation": "Li⁺",
    "Li": "Li⁺",
    "sodium-cation": "Na⁺",
    "Na": "Na⁺",
    "potassium-cation": "K⁺",
    "magnesium-cation": "Mg²⁺",
    "calcium-cation": "Ca²⁺",
    "strontium-cation": "Sr²⁺",
    "chloride-anion": "Cl⁻",
    "Cl": "Cl⁻",
    "hydrogen-cation": "H⁺",
    "hydronium-cation": "H₃O⁺",
    "hydroxide-anion": "OH⁻",
    "carbonate-anion": "CO₃²⁻",
    "C": "CO₃²⁻",  # upstream liquor carries dissolved carbon as carbonate
    "bicarbonate-anion": "HCO₃⁻",
    "carbon-dioxide": "CO₂(aq)",
    "Li2CO3": "Li₂CO₃(s)",
    "lib2a": "LiB2A",
    "naa": "NaA",
    "mga2": "MgA2",
    "caa2": "CaA2",
    "sra2": "SrA2",
    "ha": "HA",
    "buphen": "BuPhen",
    "diluent": "Diluent",
}


def detailed_stream_table(model, row=None):
    """Return a stream table of conditions, lithium quality, and species flows for streams S1-S12.

    Columns follow the numbered streams on ``plot_flowsheet(model=...)``. Species flows are in
    kg/h; ``—`` marks a species or property the model does not track for that stream. Pass the
    solved ``row`` from :func:`solve_system` to report the finished-product purity and impurities.
    """
    import pandas as pd

    from prommis.produced_water.extraction import d2ehdtpa_buphen_accounts as d2_acc
    from prommis.produced_water.finishing.finishing import water_saturation_bar
    from prommis.produced_water.process import carbonation as crude
    from prommis.produced_water.process import waters as brines

    V = pe.value
    fs, case = model.fs, model.case
    q = float(model.unified_candidate["objective"]["capacity_m3_h"]) * 1000.0  # L/h
    w_mw = brines.WATER_MOLAR_MASS_KG
    g = {e: brines.MOLAR_MASS[e] / 1000 for e in ("H", "O", "C")}
    mw = {  # kg/mol
        "H₂O": w_mw,
        **{
            _SPECIES_LABELS[s]: brines.MOLAR_MASS[e] / 1000
            for s, e in (
                ("lithium-cation", "Li"),
                ("sodium-cation", "Na"),
                ("potassium-cation", "K"),
                ("magnesium-cation", "Mg"),
                ("calcium-cation", "Ca"),
                ("strontium-cation", "Sr"),
                ("chloride-anion", "Cl"),
            )
        },
        "H⁺": g["H"],
        "H₃O⁺": 3 * g["H"] + g["O"],
        "OH⁻": g["H"] + g["O"],
        "CO₃²⁻": g["C"] + 3 * g["O"],
        "HCO₃⁻": brines.MOLAR_MASS["HCO3"] / 1000,
        "CO₂(aq)": g["C"] + 2 * g["O"],
        "Li₂CO₃(s)": 2 * brines.MOLAR_MASS["Li"] / 1000 + g["C"] + 3 * g["O"],
        "HA": d2_acc.MOLAR_MASS_KG_MOL["D2EHDTPA"],
    }
    mixture = case.chemistry.mixture
    for s, m_kg in zip(mixture.component_ids, mixture.parameters.molar_masses):
        if s in case.chemistry.supports[1]:
            mw[_SPECIES_LABELS[s]] = m_kg

    def kg_h(amounts, scale=q):
        """Species kg/h from mol per scale unit (mol per raw litre by default)."""
        flows = {}
        for s, n in amounts.items():
            label = _SPECIES_LABELS[s]
            flows[label] = flows.get(label, 0.0) + V(n) * scale * mw[label]
        return flows

    aq_species = case.chemistry.supports[0]
    n_stages = len(fs.stages)
    raffinate = kg_h({s: fs.stage[n_stages].outlet[s] for s in aq_species})
    for label, kg in kg_h(getattr(fs, "raffinate_entrained_organic", {})).items():
        raffinate[label] = raffinate.get(label, 0.0) + kg
    strip_liquor = kg_h(fs.strip.aqueous_out)
    strip_liquor["H₂O"] = V(fs.strip.preparation["strip_liquor_water_kg"]) * q
    strip_liquor.update(kg_h(fs.organic_recycle.strip_loss))  # entrained organic
    cleanup_water = fs.cleanup.water
    cleaned = kg_h(fs.cleanup.liquor)
    concentrate = dict(cleaned)
    cleaned["H₂O"] = V(cleanup_water["combined_filtrate_water_kg"]) * q
    concentrate["H₂O"] = V(cleanup_water["concentrate_water_kg"]) * q

    # Finishing flashes are solved per batch; the circulation sets batches per hour.
    cold, hot = fs.bicarbonation, fs.decarbonation
    batches = 1000 * V(cold.circulation)
    liquid_ids = list(hot.liquid_mol_comp)
    bicarb = kg_h({i: cold.component(f"filtrate_{i}") for i in liquid_ids}, batches)
    bicarb_m3_h = V(cold.filtrate_volume_m3) * batches
    bleed = V(hot.bleed)
    purge_m3_h = V(hot.mother_liquid_m3_h) * bleed / (1 - bleed)
    hot_liquid = {i: V(hot.liquid_mol_comp[i]) for i in liquid_ids}
    # Hot-flash batches per hour leaving as purge, from the Li concentration of the hot liquor.
    purge_batches = (
        purge_m3_h * 1000 * V(hot.mother_li_mol_l) / hot_liquid["lithium-cation"]
    )
    purge = kg_h(hot_liquid, purge_batches)

    crude_kg_h = V(fs.crude_kg_h)
    dry_kg_h = V(hot.cake_lce_kg_h)
    product = {"Li₂CO₃(s)": dry_kg_h}
    quality = {}
    if row and "purity_pct" in row:
        solids_kg_h = dry_kg_h / (row["purity_pct"] / 100)
        for key, label in (
            ("Na", "Na⁺"),
            ("K", "K⁺"),
            ("Cl", "Cl⁻"),
            ("Ca", "Ca²⁺"),
            ("Mg", "Mg²⁺"),
            ("carbonate", "CO₃²⁻"),
        ):
            product[label] = row[f"{key}_ppm"] * 1e-6 * solids_kg_h
            if key != "carbonate":
                quality[f"{key} in product solids (ppm)"] = row[f"{key}_ppm"]
        quality["Li₂CO₃ purity (wt%)"] = row["purity_pct"]

    # Conditions (°C, bar) exist only where a unit model sets them.
    sx = (case.chemistry.problem.T - 273.15, case.chemistry.problem.P / 1e5)
    crude_tp = (
        case.process_assumptions["carbonation_temperature_k"] - 273.15,
        crude.PRESSURE_PA / 1e5,
    )
    hot_c = V(hot.th)
    hot_tp = (hot_c, water_saturation_bar(hot_c) + V(hot.excess))
    unset = (None, None)
    recycle = fs.organic_recycle
    loaded_l = V(recycle.loaded_volume_l)
    barren_l = loaded_l - V(recycle.strip_entrained_volume_l)
    strip_l = V(fs.strip.preparation["outlet_volume_l"])
    loaded = kg_h(fs.strip.unit.mscontactor.organic_inlet_state[0].flow_mol_comp)
    crude_purge = kg_h(fs.carbonation.splitter.purge_state[0].flow_mol_comp)
    aq, org, solid = "Liquid (aq)", "Liquid (org)", "Solid"
    m3 = q / 1000  # m³/h per litre of raw brine
    streams = {  # name: (phase, (°C, bar), m³/h, species kg/h, quality)
        "S1 Raw brine": (aq, sx, m3, kg_h(case.feeds[0]), {}),
        "S2 Raffinate": (aq, sx, V(fs.aqueous_volume) * m3, raffinate, {}),
        "S3 Loaded organic": (org, sx, loaded_l * m3, loaded, {}),
        "S4 Barren organic": (org, sx, barren_l * m3, kg_h(recycle.returned), {}),
        "S5 Strip liquor": (aq, unset, strip_l * m3, strip_liquor, {}),
        "S6 Cleaned liquor": (aq, unset, None, cleaned, {}),
        "S7 MVR concentrate": (aq, unset, None, concentrate, {}),
        "S8 Carbonation purge": (aq, crude_tp, None, crude_purge, {}),
        "S9 Crude Li2CO3": (solid, crude_tp, None, {"Li₂CO₃(s)": crude_kg_h}, {}),
        "S10 Bicarb filtrate": (aq, (V(cold.tc), V(cold.pc)), bicarb_m3_h, bicarb, {}),
        "S11 Finishing purge": (aq, hot_tp, purge_m3_h, purge, {}),
        "S12 Battery-grade Li2CO3": (solid, unset, None, product, quality),
    }

    li_mass = {"Li⁺": 1.0, "LiB2A": mw["Li⁺"] / mw["LiB2A"]}
    li_mass["Li₂CO₃(s)"] = 2 * mw["Li⁺"] / mw["Li₂CO₃(s)"]
    na_mass = {"Na⁺": 1.0, "NaA": mw["Na⁺"] / mw["NaA"]}
    species_order = list(dict.fromkeys(_SPECIES_LABELS.values()))
    tracked = [s for s in species_order if any(s in v[3] for v in streams.values())]
    quality_rows = [
        "Li₂CO₃ purity (wt%)",
        *(f"{e} in product solids (ppm)" for e in ("Na", "K", "Cl", "Ca", "Mg")),
    ]
    columns = {}
    for name, (phase, (t_c, p_bar), m3_h, flows, extra) in streams.items():
        li = sum(kg * li_mass.get(s, 0.0) for s, kg in flows.items())
        na = sum(kg * na_mass.get(s, 0.0) for s, kg in flows.items())
        liquid = phase != solid
        column = {
            "Phase": phase,
            "Temperature (°C)": t_c,
            "Pressure (bar)": p_bar,
            "Volumetric flow (m³/h)": m3_h,
            "Total mass flow (kg/h)": sum(flows.values()),
            "Li flow (kg/h)": li,
            "Li concentration (mg/L)": li / m3_h * 1000 if m3_h else None,
            "Na/Li mass ratio (kg/kg)": na / li if liquid else None,
            **{r: extra.get(r) for r in quality_rows},
            **{f"{s} (kg/h)": flows.get(s) for s in tracked},
        }
        columns[name] = {k: "—" if v is None else v for k, v in column.items()}
    return pd.DataFrame(columns)


def display_results(row, model=None):
    """Print key product purity, lithium recovery, and degree-of-freedom metrics."""
    if model is not None and hasattr(model, "brine_window"):
        feed = model.brine_window
        print(
            f"Fresh brine:             {feed['name']} ({feed['fresh_li_mg_l']:.4g} mg/L Li)"
        )
    if row.get("design_range_extrapolated"):
        print("Solvent design range:    Exploratory")
    print(f"Product purity:          {row['purity_pct']:.3f} wt% Li2CO3")
    print(f"Product sodium:          {row['Na_ppm']:.1f} ppm")
    if "overall_pct" in row:
        print(f"Overall Li recovery:     {row['overall_pct']:.2f} %")
    print(f"Degrees of freedom:      {row['dof']}")
    if model is not None:
        for entry in stream_table(model, row):
            print(
                f"  {entry['Stream']:22s} | {entry['Total flow']:22s} | Li={entry['Li (kg/h)']:>7.2f} kg/h"
            )


def display_costing(row, model=None):
    """Print the delivered levelized cost of battery-grade lithium carbonate."""
    if model is not None:
        summary = costing_summary(model, row)
        print(f"Total Plant Cost (TPC):  {summary['total_tpc_musd']:,.2f} MUSD_2023")
        print(f"Annualized CAPEX:        {summary['capex_usd_t']:,.2f} USD/t Li2CO3")
        print(f"Fixed O&M (FOM):         {summary['fom_usd_t']:,.2f} USD/t Li2CO3")
        print(f"Variable O&M (VOM):      {summary['vom_usd_t']:,.2f} USD/t Li2CO3")
    print(f"Delivered cost:          {row['total_usd_t']:,.2f} USD/t Li2CO3")


@contextmanager
def equilibrium_output():
    """Suppress routine ePC-SAFT ASL record-registration stderr messages while keeping errors."""
    with tempfile.TemporaryFile() as messages:
        stderr = os.dup(2)
        try:
            os.dup2(messages.fileno(), 2)
            yield
        finally:
            os.dup2(stderr, 2)
            os.close(stderr)
            messages.seek(0)
            for line in messages:
                if not re.fullmatch(
                    rb"epcsaft_(?:equilibrium|property) prepared record [0-9]+\s*",
                    line,
                ):
                    os.write(2, line)


@contextmanager
def costing_output():
    """Silence verbose REECosting parameter-register printing and symbolic-bound notices."""
    logger = logging.getLogger("idaes.core.base.costing_base")

    def bounds_notice(record):
        return not record.getMessage().startswith(
            "flow_expr is an expression with a lower bound"
        )

    logger.addFilter(bounds_notice)
    currency_logger = logging.getLogger(
        "idaes.prommis.costing.ree_costing_dictionaries"
    )

    def repeated_currency(record):
        return "already appear in Pyomo unit registry" not in record.getMessage()

    currency_logger.addFilter(repeated_currency)
    try:
        with StringIO() as sink, redirect_stdout(sink), patch(
            "idaes.models.costing.QGESS.stdout", sink
        ):
            yield
    finally:
        logger.removeFilter(bounds_notice)
        currency_logger.removeFilter(repeated_currency)


def main(*, bleed_return="none", bleed_return_fraction=0.0):
    """Build, solve, cost, and optimize the produced-water lithium extraction plant."""
    model = build(bleed_return=bleed_return)
    set_operating_conditions(model)
    set_scaling(model)
    initialize_system(model)
    solve_system(model)
    add_costing(model)
    return model, optimize_model(model, bleed_return_fraction=bleed_return_fraction)


if __name__ == "__main__":
    _, result = main()
    display_results(result)
    display_costing(result)
