#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
r"""
Reactive Electrolyte Flash Unit Model
=====================================

The Reactive Electrolyte Flash computes the simultaneous chemical and
vapor-liquid-solid phase equilibrium of an electrolyte batch at a specified
temperature and pressure. Equilibrium is evaluated with the ePC-SAFT equation
of state through ``epcsaft_pse.EpcsaftBlock``; the optional ``epcsaft`` and
``epcsaft-pse`` packages are imported only when the model is built.

Configuration Arguments
-----------------------

``model`` is an ``epcsaft.Mixture`` and ``problem`` an
``epcsaft.equilibrium.Problem`` declaring the liquid and vapor phases, the
reactions and the solid phases. The problem's temperature, pressure and feed
are replaced by the unit's state, so one problem may serve several flashes.

The feed is either supplied by ``feed_composition`` (a mapping from every
component of ``model`` to a float, Var or expression in mol) or, when that is
omitted, declared as ``feed_mol_comp`` variables on the ``inlet`` port, which
start at the feed of ``problem`` and anchor the equilibrium record there. The
feed amount of ``counter_ion`` is replaced by the value that makes the feed
electroneutral, so a supplied value must already balance the charge.

Model Structure
---------------

All amounts are in mol per flash batch. The unit declares ``temperature`` (K)
and ``pressure`` (bar), the liquid, vapor and solid amounts
``liquid_mol_comp``, ``vapor_mol_comp`` and ``solid_mol_comp``, and the
equilibrium block ``equilibrium``. With ``has_density`` the property block
``liquid_density`` gives the liquid molar density and ``liquid_volume_m3``
the liquid volume.

Ports
-----

``inlet``, ``liquid_outlet``, ``vapor_outlet`` and ``solid_outlet`` each carry
one member, ``mol_comp``, so the liquid outlet of one flash connects directly
to the inlet of the next. Temperature and pressure are not port members,
because a flash downstream of a heater or compressor sets its own state.

Degrees of Freedom
------------------

Temperature, pressure and, without ``feed_composition``, the feed amounts.
"""

from pyomo.common.config import Bool, ConfigValue, In
from pyomo.environ import Constraint, Expression, Var
from pyomo.environ import units as u
from pyomo.environ import value
from pyomo.network import Port

import idaes.logger as idaeslog
from idaes.core import UnitModelBlockData, declare_process_block_class
from idaes.core.scaling import CustomScalerBase
from idaes.core.util.exceptions import ConfigurationError

from pandas import DataFrame


def _names(names):
    return tuple(str(name) for name in names)


class ReactiveElectrolyteFlashScaler(CustomScalerBase):
    """Scale batch amounts, K and bar without rescaling external equations.

    Use current magnitudes, with one mol per batch for absent species.
    The equilibrium and density blocks own their internal scaling.
    """

    def variable_scaling_routine(self, model, overwrite=False, submodel_scalers=None):
        for var in model.component_data_objects(Var, descend_into=False):
            self.set_variable_scaling_factor(
                var, 1 / (abs(var.value) or 1), overwrite=overwrite
            )

    def constraint_scaling_routine(self, model, overwrite=False, submodel_scalers=None):
        for con in model.component_data_objects(Constraint, descend_into=False):
            self.scale_constraint_by_nominal_value(con, overwrite=overwrite)


@declare_process_block_class("ReactiveElectrolyteFlash")
class ReactiveElectrolyteFlashData(UnitModelBlockData):
    """
    Vapor-liquid-solid reactive flash of an electrolyte batch with ePC-SAFT.
    """

    # This unit seeds its equilibrium directly in initialize_build, without a control volume.
    default_initializer = None
    default_scaler = ReactiveElectrolyteFlashScaler

    CONFIG = UnitModelBlockData.CONFIG()
    CONFIG.declare(
        "model",
        ConfigValue(default=None, description="ePC-SAFT Mixture of the batch"),
    )
    CONFIG.declare(
        "problem",
        ConfigValue(
            default=None,
            description="ePC-SAFT equilibrium Problem declaring phases, "
            "reactions and solids",
        ),
    )
    CONFIG.declare(
        "liquid_phase",
        ConfigValue(default="L", domain=str, description="Liquid phase name"),
    )
    CONFIG.declare(
        "vapor_phase",
        ConfigValue(default="V", domain=str, description="Vapor phase name"),
    )
    CONFIG.declare(
        "vapor_species",
        ConfigValue(
            default=None,
            domain=_names,
            description="Vapor components reported on the vapor outlet, "
            "default all components the problem admits to the vapor",
        ),
    )
    CONFIG.declare(
        "solid_species",
        ConfigValue(
            default=None,
            domain=_names,
            description="Solids reported on the solid outlet, "
            "default all solids declared by the problem",
        ),
    )
    CONFIG.declare(
        "counter_ion",
        ConfigValue(
            default=None,
            domain=str,
            description="Ion whose amount closes the charge balance",
        ),
    )
    CONFIG.declare(
        "identity_component",
        ConfigValue(
            default=None,
            domain=str,
            description="Component richer in the liquid than in the vapor",
        ),
    )
    CONFIG.declare(
        "basis",
        ConfigValue(
            default="mol",
            domain=str,
            description="Basis of feed_composition, as accepted by EpcsaftBlock",
        ),
    )
    CONFIG.declare(
        "derivatives",
        ConfigValue(
            default="exact",
            domain=In(["exact", "first_order"]),
            description="Order of the ePC-SAFT callback derivatives",
        ),
    )
    CONFIG.declare(
        "has_density",
        ConfigValue(
            default=True,
            domain=Bool,
            description="Compute the liquid density and volume",
        ),
    )
    CONFIG.declare(
        "feed_composition",
        ConfigValue(
            default=None,
            domain=dict,
            description="Feed amount of every component in mol; "
            "if omitted, feed_mol_comp variables are declared",
        ),
    )

    def build(self):
        """
        Build the equilibrium and density blocks, state variables and ports.
        """
        super().build()
        try:
            from epcsaft import equilibrium
            from epcsaft_pse import EpcsaftBlock
        except ModuleNotFoundError as exc:
            if exc.name not in {"epcsaft", "epcsaft_pse"}:
                raise
            raise ModuleNotFoundError(
                "ReactiveElectrolyteFlash requires the optional epcsaft and "
                "epcsaft-pse packages."
            ) from exc

        cfg = self.config
        if cfg.model is None or cfg.problem is None:
            raise ConfigurationError(f"{self.name} requires model and problem.")
        ids = _names(cfg.model.component_ids)
        phases = {phase.name: phase for phase in cfg.problem.phases}
        for phase in (cfg.liquid_phase, cfg.vapor_phase):
            if phase not in phases:
                raise ConfigurationError(
                    f"{self.name}: phase {phase!r} is not declared by the problem."
                )
        vapor = cfg.vapor_species or _names(phases[cfg.vapor_phase].support or ids)
        solids = cfg.solid_species or _names(s.name for s in cfg.problem.solids)
        for kind, chosen, admitted in (
            ("vapor species", vapor, phases[cfg.vapor_phase].support or ids),
            ("solids", solids, [s.name for s in cfg.problem.solids]),
        ):
            unknown = set(chosen) - set(admitted)
            if unknown:
                raise ConfigurationError(
                    f"{self.name}: {kind} {sorted(unknown)} are not in the problem."
                )

        self.temperature = Var(initialize=298.15, units=u.K, doc="Flash temperature")
        self.pressure = Var(initialize=1.01325, units=u.bar, doc="Flash pressure")
        if cfg.feed_composition is None:
            # The equilibrium record is anchored at the build-time feed.
            compiled = equilibrium.compile_problem(cfg.model, cfg.problem)
            start = [x * compiled.feed_total for x in compiled.feed_composition]
            self.feed_mol_comp = Var(
                ids,
                initialize=dict(zip(ids, start)),
                bounds=(0, None),
                units=u.mol,
                doc="Feed amounts",
            )
        else:
            missing = set(ids) - set(cfg.feed_composition)
            if missing:
                raise ConfigurationError(
                    f"{self.name}: feed_composition lacks {sorted(missing)}."
                )
            self.feed_mol_comp = Expression(
                ids, rule=lambda b, j: cfg.feed_composition[j], doc="Feed amounts"
            )
        self.liquid_mol_comp = Var(ids, initialize=1, units=u.mol)
        self.vapor_mol_comp = Var(vapor, initialize=1, units=u.mol)
        self.solid_mol_comp = Var(solids, initialize=0, units=u.mol)

        state = {"temperature": self.temperature, "pressure": self.pressure}
        outputs = {
            ("phase_comp_amount", (cfg.liquid_phase, j)): self.liquid_mol_comp[j]
            for j in ids
        }
        outputs.update(
            {
                ("phase_comp_amount", (cfg.vapor_phase, j)): self.vapor_mol_comp[j]
                for j in vapor
            }
        )
        outputs.update({("solid_amount", s): self.solid_mol_comp[s] for s in solids})
        self.equilibrium = EpcsaftBlock(
            model=cfg.model,
            mode="equilibrium",
            problem=cfg.problem,
            state=state,
            composition=self.feed_mol_comp,
            outputs=outputs,
            counter_ion=cfg.counter_ion,
            identity_component=cfg.identity_component,
            basis=cfg.basis,
            derivatives=cfg.derivatives,
            # Feed ions may be exactly zero; feed_mol_comp is bounded at zero.
            ion_floor=None,
        )
        if cfg.has_density:
            self.liquid_density = EpcsaftBlock(
                model=cfg.model,
                state=state,
                composition=self.liquid_mol_comp,
                basis="mol",
                outputs={("density", None): None},
                counter_ion=cfg.counter_ion,
                derivatives=cfg.derivatives,
            )
            self.liquid_volume_m3 = Expression(
                expr=sum(self.liquid_mol_comp.values())
                / self.liquid_density.outputs["density", None],
                doc="Liquid volume",
            )

        self.inlet = Port(initialize={"mol_comp": self.feed_mol_comp})
        self.liquid_outlet = Port(initialize={"mol_comp": self.liquid_mol_comp})
        self.vapor_outlet = Port(initialize={"mol_comp": self.vapor_mol_comp})
        self.solid_outlet = Port(initialize={"mol_comp": self.solid_mol_comp})

    def initialize_build(self, outlvl=idaeslog.NOTSET):
        """
        Evaluate the equilibrium and density at the current temperature,
        pressure and feed. The outlet amounts are then an exact solution.

        Args:
            outlvl: output level of the initialization log

        Returns:
            None
        """
        init_log = idaeslog.getInitLogger(self.name, outlvl, tag="unit")
        self.equilibrium.initialize()
        if self.config.has_density:
            self.liquid_density.initialize()
        init_log.info("Initialization complete.")

    def _get_performance_contents(self, time_point=0):
        performance = {
            "vars": {
                "Temperature": self.temperature,
                "Pressure": self.pressure,
                **{f"Solid {s}": v for s, v in self.solid_mol_comp.items()},
            }
        }
        if self.config.has_density:
            performance["exprs"] = {"Liquid volume": self.liquid_volume_m3}
        return performance

    def _get_stream_table_contents(self, time_point=0):
        ports = {
            "Inlet": self.inlet,
            "Liquid Outlet": self.liquid_outlet,
            "Vapor Outlet": self.vapor_outlet,
            "Solid Outlet": self.solid_outlet,
        }
        table = DataFrame(
            {
                name: {j: value(v) for j, v in port.vars["mol_comp"].items()}
                for name, port in ports.items()
            }
        )
        table.insert(0, "Units", "mol")
        return table
