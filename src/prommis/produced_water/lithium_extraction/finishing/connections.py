#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Steady-state finishing flowsheet and equality ports for hourly rates and finite-flash compositions."""

import pyomo.environ as pe
from pyomo.network import Arc, Port

from idaes.core import FlowsheetBlock, UnitModelBlock


def finishing_flowsheet(model=None):
    if model is None:
        model = pe.ConcreteModel()
        model.fs = FlowsheetBlock(dynamic=False)
    for name in (
        "hot_wash",
        "bicarbonation",
        "ix_polishing",
        "economizer",
        "decarbonation",
        "product_handling",
    ):
        model.fs.add_component(name, UnitModelBlock())
    return model


def connect(fs, name, source, outlet, destination, inlet, **flows):
    """Build matched, initialized stream members on the sending and receiving units."""
    sending, receiving = Port(), Port()
    source.add_component(outlet, sending)
    destination.add_component(inlet, receiving)
    for member, flow in flows.items():
        sent = pe.Expression(expr=flow)
        received = pe.Var(initialize=pe.value(flow), domain=pe.NonNegativeReals)
        source.add_component(f"{outlet}_{member}", sent)
        destination.add_component(f"{inlet}_{member}", received)
        sending.add(sent, member)
        receiving.add(received, member)
    fs.add_component(name, Arc(source=sending, destination=receiving))
    return receiving
