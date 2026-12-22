#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Finishing flowsheet and the ports that join per-batch flashes to hourly units.

The reactive flashes work on one batch, while the cake, polishing, economizer and
drying units carry rates indexed by flowsheet time. ``outlet``, ``port`` and
``connect`` build time-indexed ports on the flashes so that every finishing stream is
an ``Arc`` between unit ports. ``view`` exposes scalar, unitless stream values
under the member names used by the reports.
"""

import pyomo.environ as pe
from pyomo.network import Arc, Port

from idaes.core import FlowsheetBlock
from idaes.core.base.flowsheet_model import FlowsheetBlockData


def finishing_flowsheet(model=None):
    """Return ``model`` (a new one if omitted) with a steady-state ``fs``."""
    if model is None:
        model = pe.ConcreteModel()
    if not hasattr(model, "fs"):
        model.fs = FlowsheetBlock(dynamic=False)
    return model


def _time(parent):
    return (
        parent.time
        if isinstance(parent, FlowsheetBlockData)
        else parent.flowsheet().time
    )


def outlet(parent, name, **members):
    """Add an outlet Port of time-indexed Expressions of the given rates."""
    port = Port()
    parent.add_component(name, port)
    time = _time(parent)
    for member, x in members.items():
        if isinstance(x, dict):
            expr = pe.Expression(time, list(x), rule=lambda b, t, k, x=x: x[k])
        else:
            expr = pe.Expression(time, rule=lambda b, t, x=x: x)
        parent.add_component(f"{name}_{member}", expr)
        port.add(expr, member)
    return port


def port(parent, name, **members):
    """Add a Port over existing components, each indexed by flowsheet time."""
    p = Port()
    parent.add_component(name, p)
    for member, values in members.items():
        time = _time(parent)
        if isinstance(values, dict):
            ref = pe.Reference({(t, k): v for t in time for k, v in values.items()})
        else:
            ref = pe.Reference({t: values for t in time})
        parent.add_component(f"{name}_{member}", ref)
        p.add(ref, member)
    return p


def connect(fs, name, source, parent, inlet):
    """Add an inlet Port of Vars matching ``source`` on ``parent`` and an Arc to it."""
    receiving = Port()
    parent.add_component(inlet, receiving)
    for member, sent in source.vars.items():
        var = pe.Var(
            sent.index_set(),
            initialize={k: pe.value(sent[k], exception=False) for k in sent},
            domain=pe.NonNegativeReals,
            units=pe.units.get_units(sent[next(iter(sent))]),
        )
        parent.add_component(f"{inlet}_{member}", var)
        receiving.add(var, member)
    fs.add_component(name, Arc(source=source, destination=receiving))
    return receiving


def view(parent, name, **members):
    """Add a Port of scalar Expressions named ``{name}_{member}``."""
    p = Port()
    parent.add_component(name, p)
    for member, value in members.items():
        expr = pe.Expression(expr=value)
        parent.add_component(f"{name}_{member}", expr)
        p.add(expr, member)
    return p
