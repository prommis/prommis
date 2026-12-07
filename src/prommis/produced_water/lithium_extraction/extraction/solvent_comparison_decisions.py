#####################################################################################################
# “PrOMMiS” was produced under the DOE Process Optimization and Modeling for Minerals Sustainability
# (“PrOMMiS”) initiative, and is copyright (c) 2023-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory, et al. All rights reserved.
# Please see the files COPYRIGHT.md and LICENSE.md for full copyright and license information.
#####################################################################################################
"""#216 extraction controls in physical units; fixed until F2 passes."""

from pyomo.environ import Block, Constraint, Expression, Var

from prommis.produced_water.lithium_extraction.thermodynamics.hbta_topo_constants import (
    MAXIMUM_ORGANIC_LITHIUM_LOADING_FRACTION,
)


def attach(model, arm, *, release=False, target=None):
    fs, design = model.fs, model.case.design
    fs.paper1 = Block()
    b = fs.paper1
    d2 = arm.startswith("D2")
    names = (
        ("O_A", "B", "S")
        if d2
        else ("organic_to_aqueous_ratio", "extractant_mol_l", "saponification_ratio")
    )
    bounds = (
        ((0.5, 2.0), (0.25, 1.0), (0.9, 1.5))
        if d2
        else (
            (0.5, 3.0),
            (0.05, 0.30) if "acid" in arm else (0.1, 0.4),
            (0.0, 0.0) if "acid" in arm else (0.5, 1.0),
        )
    )
    model.case.decisions = {}
    for name, limits in zip(names, bounds):
        b.add_component(name, Var(initialize=design[name], bounds=limits))
        variable = getattr(b, name)
        variable.fix(design[name])
        if release and limits[0] != limits[1]:
            variable.unfix()
        model.case.decisions[name] = variable
    ratio, concentration, preparation = (model.case.decisions[n] for n in names)
    inlet = fs.boundary
    inlet["diluent"].unfix()
    b.diluent = Constraint(
        expr=inlet["diluent"]
        == ratio * model.case.feeds[1]["diluent"] / design[names[0]]
    )
    if d2:
        for species, expression in (
            ("naa", preparation * design["site_basis_li_mol_l"]),
            ("buphen", ratio * concentration),
        ):
            inlet[species].unfix()
            b.add_component(species, Constraint(expr=inlet[species] == expression))
        for name, species in (
            ("sites_total_mol", "naa"),
            ("buphen_total_mol", "buphen"),
        ):
            fs.parameters[name].unfix()
            b.add_component(
                name, Constraint(expr=fs.parameters[name] == inlet[species])
            )
        b.site_min = Constraint(expr=inlet["naa"] >= 0.020 * ratio)
        b.site_max = Constraint(expr=inlet["naa"] <= 0.060 * ratio)
    else:
        for species, expression in (
            ("hbta", ratio * concentration * (1 - preparation)),
            ("sodium-carrier", ratio * concentration * preparation),
            ("topo", ratio * concentration * (1 - preparation)),
        ):
            inlet[species].unfix()
            b.add_component(species, Constraint(expr=inlet[species] == expression))
        if "topo_total_mol" in fs.parameters:
            fs.parameters["extractant_mol_l"].unfix()
            b.concentration = Constraint(
                expr=fs.parameters["extractant_mol_l"] == concentration
            )
            fs.topo_quantity.set_value(
                fs.parameters["topo_total_mol"] == ratio * concentration
            )
        b.loading = Constraint(
            fs.stages,
            rule=lambda _, k: fs.stage[k].outlet["lithium-carrier"]
            <= MAXIMUM_ORGANIC_LITHIUM_LOADING_FRACTION * ratio * concentration,
        )
    b.extraction = Expression(
        expr=1
        - fs.stage[len(fs.stages)].outlet["lithium-cation"]
        / model.case.feeds[0]["lithium-cation"]
    )
    if target is not None:
        b.target = Constraint(expr=b.extraction >= target)
