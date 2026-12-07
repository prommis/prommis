#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""Shared helpers for the lithium solvent-extraction tutorial.

Each function takes the flowsheet model `m` (or its results) and does one piece of work that would hide the
flowsheet steps if it were written out in the notebook.
"""

import logging
import os
import re
import tempfile
import warnings
from contextlib import contextmanager, redirect_stdout
from importlib.metadata import version
from io import StringIO
from pathlib import Path
from unittest.mock import patch

from pyomo.common.config import ConfigValue  # noqa: E402
from pyomo.environ import Block, NonNegativeReals, RangeSet, Reference, Var
from pyomo.environ import units as u  # noqa: E402

from idaes.core import (  # noqa: E402
    Component,
    MaterialBalanceType,
    MaterialFlowBasis,
    Phase,
    PhysicalParameterBlock,
    StateBlock,
    StateBlockData,
    declare_process_block_class,
)

import pandas as pd  # noqa: E402

try:
    from epcsaft import DomainWarning  # noqa: E402
except ModuleNotFoundError as exc:
    if exc.name != "epcsaft":
        raise
    raise ModuleNotFoundError(
        "Install the lithium tutorial environment (lithium_setup.md)."
    ) from exc

from prommis.produced_water.lithium_extraction.paths import REPO_ROOT
from prommis.produced_water.lithium_extraction.process.flowsheet import installed_engine

ROOT = REPO_ROOT

# The notebook gives the packet-domain limits for the retained cases.
warnings.filterwarnings("ignore", category=DomainWarning)


@contextmanager
def equilibrium_output():
    """Keep native Engine diagnostics, omitting its routine ASL record registrations."""
    # The ASL library writes to the process stderr descriptor, outside Python's warning filters.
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
                    rb"epcsaft_(?:equilibrium|property) prepared record [0-9]+\s*", line
                ):
                    os.write(2, line)


@contextmanager
def costing_output():
    # REECosting prints its parameter register on construction. IDAES also warns about loose
    # symbolic bounds on purchase expressions; check their actual solved rates below.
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
        # IDAES QGESS retains the output stream it imported when the kernel started.
        with StringIO() as sink, redirect_stdout(sink), patch(
            "idaes.models.costing.QGESS.stdout", sink
        ):
            yield
    finally:
        logger.removeFilter(bounds_notice)
        currency_logger.removeFilter(repeated_currency)


def number(x):
    """Three significant figures; whole numbers with thousands separators from 1000 up; just below 1 stays below 1."""
    if 0.999 < x < 1:
        return "> 0.999"
    return f"{x:,.0f}" if abs(x) >= 1000 else f"{x:.3g}"


pd.set_option("display.float_format", number)


def shown(table, missing):
    """A table as text: numbers by `number`, empty cells as `missing`."""
    return table.map(lambda x: missing if pd.isna(x) else number(x))


# Display names of the HBTA/TOPO organic complexes; the model's species names stay unchanged.
LABELS = {"lithium-carrier": "LiA·T complex", "sodium-carrier": "NaA·T complex"}
KEYS = {
    shown_as: name for name, shown_as in LABELS.items()
}  # the notebook names the complexes by their labels


def label(species):
    return LABELS.get(species, species)


def versions():
    """The software this run uses, with the installed Engine."""
    engine = installed_engine()
    return pd.Series(
        {
            "ePC-SAFT Engine": engine["filename"].split("-")[1],
            **{
                name: version(package)
                for name, package in (
                    ("ePC-SAFT PSE", "epcsaft-pse"),
                    ("IDAES", "idaes-pse"),
                    ("PrOMMiS", "prommis"),
                    ("Pyomo", "pyomo"),
                )
            },
        },
        name="version",
    ).to_frame()


def log_directory(name):
    """A fresh scratch directory for solver logs."""
    return Path(tempfile.mkdtemp(prefix=f"{name}_"))


# ---------------------------------------------------------------- building the extraction stages


@declare_process_block_class("LiquidFlowParameters")
class LiquidFlowParametersData(PhysicalParameterBlock):
    """Single liquid with one molar flow variable per species."""

    CONFIG = PhysicalParameterBlock.CONFIG()
    CONFIG.declare("phase", ConfigValue(domain=str))
    CONFIG.declare("species", ConfigValue(domain=tuple))

    def build(self):
        super().build()
        self.add_component(self.config.phase, Phase())
        for species in self.config.species:
            self.add_component(species, Component())
        self._state_block_class = LiquidFlowState  # noqa: F821 (declared by IDAES)

    @classmethod
    def define_metadata(cls, obj):
        obj.add_properties({"flow_mol_comp": {"method": None}})
        obj.add_default_units(
            {
                "time": u.s,
                "length": u.m,
                "mass": u.kg,
                "amount": u.mol,
                "temperature": u.K,
            }
        )


@declare_process_block_class("LiquidFlowState", block_class=StateBlock)
class LiquidFlowStateData(StateBlockData):
    def build(self):
        super().build()
        self.flow_mol_comp = Var(
            self.params.component_list,
            domain=NonNegativeReals,
            initialize=0.0,
            units=u.mol / u.s,
        )

    def get_material_flow_terms(self, p, j):
        return self.flow_mol_comp[j]

    def get_material_flow_basis(self):
        return MaterialFlowBasis.molar

    def default_material_balance_type(self):
        return MaterialBalanceType.componentTotal

    def define_state_vars(self):
        return {"flow_mol_comp": self.flow_mol_comp}


def label_streams(m):
    """Reference the boundary feeds and stage outlets by species."""
    unit = m.fs.extraction.mscontactor
    m.fs.stages = RangeSet(len(unit.elements))
    phase = {s: "aqueous" for s in m.fs.aqueous_properties.component_list}
    phase |= {s: "organic" for s in m.fs.organic_properties.component_list}
    outlets = {
        (k, s): getattr(unit, p)[0, k].flow_mol_comp[s]
        for k in m.fs.stages
        for s, p in phase.items()
    }
    feeds = {
        s: getattr(unit, p + "_inlet_state")[0].flow_mol_comp[s]
        for s, p in phase.items()
    }
    m.fs.boundary = Reference(feeds)
    m.fs.stage = Block(m.fs.stages)
    for k in m.fs.stages:
        m.fs.stage[k].outlet = Reference({s: outlets[k, s] for s in phase})


def stage_profile(m, species):
    """Amount of each species leaving each stage, from the model (mol per litre of extraction feed)."""
    keys = [KEYS.get(s, s) for s in species]
    return pd.DataFrame(
        {
            k: {label(s): m.fs.stage[k].outlet[s].value for s in keys}
            for k in m.fs.stages
        }
    ).rename_axis(columns="stage")
