#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Virgin organic charge and packaged equipment for the plant-gate cost study (#477)."""

import math

from prommis.produced_water.lithium_extraction.extraction import (
    d2ehdtpa_buphen_accounts as d2,
)
from prommis.produced_water.lithium_extraction.process import costing, flowsheet

# Taylor & Jansen organic bed range and Laitala conventional storage-tank residence (p. 242).
GEOMETRY = {"low": (0.15, 0.50), "central": (0.225, 0.75), "high": (0.30, 1.0)}
# Swenson, Perry table 12-18: evaporation and discharge kg/h, fan and drive kW, 1994 FOB USD.
DRYERS = (
    (136.1, 408, 3.7, 2.2, 158000),
    (181.4, 522, 3.7, 5.6, 168466),
    (226.8, 685, 5.6, 5.6, 173066),
    (317.5, 953, 7.5, 7.5, 204400),
    (408.2, 1270, 11.2, 14.9, 241066),
    (544.3, 1633, 18.6, 18.6, 298933),
    (861.8, 2586, 22.4, 37.3, 393333),
)
# USBR table 2.9, US Mgal/day of liquid feed and installed million USD.
MVR_PACKAGES = ((0.2, 5.280), (1.0, 17.698), (5.0, 51.196))


def dryer_configuration(evaporation_kg_h, discharge_kg_h):
    """Least purchase cost for identical parallel machines satisfying both duties."""
    if min(evaporation_kg_h, discharge_kg_h) < 0:
        raise ValueError("Negative dryer throughput")
    choices = []
    for i, (vapor, solids, _, _, cost) in enumerate(DRYERS):
        count = math.ceil(max(evaporation_kg_h / vapor, discharge_kg_h / solids))
        choices.append((count * cost, count, i))
    _, trains, size = min(choices)
    return trains, size


def mvr_configuration(feed_mgd):
    if feed_mgd <= 0:
        raise ValueError("MVR sizing requires a positive liquid feed")
    trains = math.ceil(feed_mgd / MVR_PACKAGES[-1][0])
    flow = feed_mgd / trains
    return trains, 0 if flow < 0.2 else 1 if flow <= 1 else 2


def mvr_quote(trains, segment):
    """USBR 2009 million USD, reference flow in MGD, and exponent."""
    if segment == 0:
        return trains * MVR_PACKAGES[0][1], 1.0, 0.0
    (lo, a), (hi, b) = MVR_PACKAGES[segment - 1 : segment + 1]
    return trains * a, trains * lo, math.log(b / a) / math.log(hi / lo)


def mvr_installed_musd(feed_mgd, trains, segment):
    """USBR 2009 USD, conditional on the stated equal-split train count and segment."""
    quote, flow, exponent = mvr_quote(trains, segment)
    return quote * (feed_mgd / flow) ** exponent if segment else quote


def organic_volume(contacts, organic_m3_h, geometry):
    """Working cubic metres by contact and surge; contacts map name to (count, aq, org) m³/h."""
    depth, residence = GEOMETRY[geometry]
    volumes = {}
    for name, (count, aq, org) in contacts.items():
        sizes = costing.hydraulics(aq, org)
        volumes[name] = count * (
            org * costing.mixing_time_h() + depth * sizes["settler_area_m2"]
        )
    volumes["surge"] = organic_m3_h * residence
    return volumes


def formulation(model):
    """kg purchased per nominal cubic metre of charged organic, including startup base."""
    fs, d = model.fs, model.case.decisions
    if hasattr(fs, "organic_recycle") and "B" in d:
        volume = fs.design.organic_volume
        sites = fs.parameters["sites_total_mol"] / volume
        modifiers = model.case.process_assumptions.get(
            "modifier_volume_fractions", d2.HISTORICAL_OCTANOL_FRACTIONS
        )
        masses = {
            "BuPhen": d["B"] * d2.MOLAR_MASS_KG_MOL["BuPhen"],
            "D2EHDTPA": sites * d2.MOLAR_MASS_KG_MOL["D2EHDTPA"],
            "NaOH": sites * flowsheet.MASS_KG_PER_MOL["NaOH"],
            "n_dodecane": (1 - sum(modifiers.values()))
            * fs.boundary["diluent"]
            / volume
            * d2.MOLAR_MASS_KG_MOL["dodecane"],
        }
        for species, fraction in modifiers.items():
            masses[{"octanol_1": "1_octanol", "octanol_2": "2_octanol"}[species]] = (
                fraction * d2.BASIS[species]["density_kg_L"]
            )
    else:
        c = d["extractant_mol_l"]
        masses = {
            name: c * flowsheet.MASS_KG_PER_MOL[name] for name in ("HBTA", "TOPO")
        }
        masses.update(
            NaOH=c * d["saponification_ratio"] * flowsheet.MASS_KG_PER_MOL["NaOH"],
            sulfonated_kerosene=fs.boundary["diluent"]
            / d["organic_to_aqueous_ratio"]
            * flowsheet.MASS_KG_PER_MOL["diluent"],
        )
    return {name: 1000 * m for name, m in masses.items()}
