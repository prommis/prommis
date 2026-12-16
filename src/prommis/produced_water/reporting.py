#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""
Produced-Water Plant Reports
============================

Report the plant inputs, unit models, stream compositions and finished-product
costs at the current model state. The tables use hourly plant flows, including
the circulation rate that converts finishing flash batches to hourly flows.
"""

import pyomo.environ as pe

from idaes.core import UnitModelBlock, UnitModelBlockData

import pandas as pd

from prommis.produced_water import carbonation_properties, costing, feeds
from prommis.produced_water.finishing import K_FIT, water_saturation_bar
from prommis.produced_water.finishing_costing import HOURS

_PFD_LABELS = {
    "fs.extraction": "Extraction",
    "fs.feed_mixer": "Feed Mixer",
    "fs.concentration": "MVR Evaporator",
    "fs.bicarbonation": "Bicarbonation",
    "fs.ix_polishing": "IX Polisher",
    "fs.decarbonation": "Decarbonation",
    "fs.economizer": "Economizer",
    "fs.hot_wash": "Solid Washer",
    "fs.product_handling": "Solid Dryer",
    "fs.strip.unit": "Acid Strip",
    "fs.organic_recycle.splitter": "Entrainment Splitter",
    "fs.organic_recycle.makeup_mixer": "Make-up Mixer",
    "fs.organic_recycle.regeneration": "NaOH Regenerator",
    "fs.organic_recycle.translator": "Organic Translator",
    "fs.mother_liquor_return.splitter": "Return Splitter",
    "fs.mother_liquor_return.conditioner": "HCl Conditioner",
    "fs.cleanup.mixer": "Reagent Mixer",
    "fs.cleanup.precipitator": "Softener",
    "fs.cleanup.wash": "Wash Mixer",
    "fs.cleanup.filter": "Cake Filter",
    "fs.cleanup.translator": "Liquor Translator",
    "fs.carbonation.mixer": "Soda Mixer",
    "fs.carbonation.reactor": "Carbonation",
    "fs.carbonation.splitter": "Recycle Splitter",
}

_CONTROL_METADATA = {
    "O_A": ("L org / L aq", "Organic flow per unit mixed aqueous feed"),
    "B": ("mol/L org", "BuPhen concentration in the organic phase"),
    "S": ("mol sites / mol Li", "Site supply on mixed-feed lithium basis"),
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


def input_register(model):
    """List the operating controls, fixed assumptions, limits and prices in plant order."""
    fs = model.fs
    job = model.unified_candidate
    assumptions = model.case.process_assumptions
    chem = model.case.chemistry
    lithium = model._upstream_context["raw"]["mol"]["Li"]
    entrainment = assumptions["entrainment_l_per_l"]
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

    for name, value, unit, basis in (
        ("Raw brine site", job["site"], "—", "Given produced-water brine assay"),
        (
            "Fresh-feed lithium",
            f"{lithium * feeds.MOLAR_MASS['Li'] * 1000:.4g}",
            "mg/L",
            "Fresh produced-water assay before recycle",
        ),
        (
            "Raw brine feed capacity",
            f"{job['objective']['capacity_m3_h']:,.0f}",
            "m3/h",
            "Common commercial-scale throughput basis (SW Arkansas DFS)",
        ),
        (
            "Operating hours",
            f"{HOURS:,.0f}",
            "h/y",
            "Annual operating factor from TEA financial basis",
        ),
    ):
        add("Feed & scale", name, value, unit, "Fixed input", basis)
    add(
        "Feed & scale",
        "Extraction stages",
        str(len(fs.stages)),
        "stages",
        "Fixed structure",
        "Countercurrent PrOMMiS SolventExtraction cascade",
    )

    for name, var in model.operating_controls.items():
        unit, why = _CONTROL_METADATA.get(name, ("—", "Flowsheet operating control"))
        if name in feeds.PUBLISHED_RECIPE:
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

    # Upstream process and equilibrium parameters
    strip_f = feeds.BASIS["strip_fractions"][job["case"]]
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
        f"{entrainment * 0.831 * 1e6:.0f} ({entrainment:.2e})",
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
    temperature = assumptions["carbonation_temperature_k"] - 273.15
    pressure = carbonation_properties.PRESSURE_PA / 1e5
    excess = carbonation_properties.EXCESS_CARBONATE_MOL_KG
    add(
        "2.4 Carbonate (ePC-SAFT)",
        "Carbonation T / P / excess CO3",
        f"{temperature:.0f} C / {pressure:.1f} bar / {excess:.2f} mol/kg",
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

    # Finishing parameters and grade constraints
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
    limits = (ph.limit_Na, ph.limit_K, ph.limit_Cl)
    add(
        "Grade limit",
        "Max Na / K / Cl impurities",
        "<= " + " / ".join(f"{pe.value(limit.upper):.0f}" for limit in limits),
        "mg/kg Li2CO3",
        "Inequality constraints",
        "Battery-grade impurity ceilings (Na <= 100 mg/kg is active at optimum)",
    )

    # Financial assumptions and reagent prices
    purchases = model.case.plant_inputs["purchases"]
    rate = costing.INPUTS["discount_rate"]
    life = costing.INPUTS["operating_life"]
    add(
        "Economics (QGESS)",
        "Discount rate / plant life",
        f"{rate:.0%} / {life:.0f} y (CRF {costing.CRF:.4f})",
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
        rows.append(
            {
                "Unit model": block.name,
                "PFD label": _PFD_LABELS.get(block.name, "—"),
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

    Columns follow the process flow diagram. Species flows are in kg/h.
    The symbol ``—`` marks an untracked species or property. Pass the solved
    ``row`` to include the finished-product purity and impurities.
    """
    V = pe.value
    fs, case = model.fs, model.case
    q = float(model.unified_candidate["objective"]["capacity_m3_h"]) * 1000.0  # L/h
    w_mw = feeds.WATER_MOLAR_MASS_KG
    g = {e: feeds.MOLAR_MASS[e] / 1000 for e in ("H", "O", "C")}
    mw = {  # kg/mol
        "H₂O": w_mw,
        **{
            _SPECIES_LABELS[s]: feeds.MOLAR_MASS[e] / 1000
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
        "HCO₃⁻": feeds.MOLAR_MASS["HCO3"] / 1000,
        "CO₂(aq)": g["C"] + 2 * g["O"],
        "Li₂CO₃(s)": 2 * feeds.MOLAR_MASS["Li"] / 1000 + g["C"] + 3 * g["O"],
        "HA": feeds.MOLAR_MASS_KG_MOL["D2EHDTPA"],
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
        carbonation_properties.PRESSURE_PA / 1e5,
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
