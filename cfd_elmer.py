#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""`pc cae cfd`, by Elmer: steady, laminar, incompressible flow through one part.

The part is read as the **fluid volume**. Its `cfd:` keys, applied to the faces
each port covers:

* `load:` names an **inlet**, pushed on with the pressure that is its force over
  the area its port covers;
* `outlet:` names where the flow **leaves**, at the reference pressure;
* every other surface is a **wall**, no-slip.

At inlets and outlets the flow is held normal to the surface (no tangential
velocity), which is what a developed flow through a cut does and what keeps a
pressure boundary from being met by a swirl it cannot answer.

FlowSolve, stabilized linear elements, Newton after the first iterations. The
flow rate is integrated over the outlets from the velocities on them. The
velocity and the pressure at every node go into the run's record as values,
which PartCAD colours -- by the pressure, unless a picture asks for another.

The `measurements`, under PartCAD's names and in its units, SI:

    flow_rate       m^3/s   the volume of fluid leaving through the outlets each second
    peak_speed      m/s     the highest speed of the fluid at any node of the mesh
    mean_speed      m/s     the flow rate over the outlets' total area
    pressure_drop   Pa      the static pressure of the solution, inlets minus outlets
    reynolds                at the outlets: density * mean speed * diameter / viscosity

A part that states a `validation:` is judged by those (`flow_rate >= 1.5e-6`),
and the `max_velocity` and `min_flow_rate` findings are only reported beside it.
A flow that did not settle, or one too fast for a laminar model, is a finding
that names no `limit`: it says the numbers cannot be trusted, and fails the part
whatever its validation says. The one line said of every run is a note, which
PartCAD logs as INFO.
"""

import math
import os
import sys
import tempfile

# `runpy.run_path()` leaves the script's directory off `sys.path`, so the
# sibling module below is not importable without saying where it is.
sys.path.append(os.path.dirname(__file__))
import elmer_common as elmer  # noqa: E402
from elmer_common import support  # noqa: E402


def process(path, request):
    try:
        return _analyse(path, request)
    except (support.ToolMissing, support.ToolFailed, support.Misconfigured) as e:
        return support.failed(e)


def _analyse(path, request):
    # The limits, as numbers from here on or refused now rather than after the
    # solver ran: PartCAD's one conversion of them.
    request = support.numbers(request, optional=("max_velocity", "min_flow_rate"))
    findings = []
    density = float(request.get("density", 1.204))
    viscosity = float(request.get("viscosity", 1.82e-5))
    inlets, inlet_records, inlet_empty = support.condition_groups(request, "load", "inlet")
    outlets, outlet_records, outlet_empty = support.condition_groups(request, "outlet", "outlet")
    findings.extend(elmer.nothing_covered(record) for record in inlet_empty + outlet_empty)
    if not inlet_records:
        raise support.ToolFailed("'cfd:' drives nothing: name an inlet under 'load:', on a port that covers a surface")
    if not outlet_records:
        raise support.ToolFailed(
            "'cfd:' names no outlet, so the flow has nowhere to go and the problem has no downstream pressure "
            "reference: name where it leaves under 'outlet:', on a port that covers a surface"
        )

    pressures = [float(r["load"]) / (float(r["area"]) * elmer.M2_PER_MM2) for r in inlet_records]
    notes = []
    with tempfile.TemporaryDirectory() as work:
        # A directory to keep the case in, for whoever is debugging one by hand.
        work = os.environ.get("PARTCAD_ELMER_CASE") or work
        mesh, boundaries = elmer.mesh_part(request, {**inlets, **outlets}, work, 1, rest="walls")
        log = elmer.solve(work, _sif(request, boundaries, list(inlets), pressures, list(outlets), density, viscosity))
        vtu = elmer.find_vtu(work)
        points, cells, fields, _conditions = elmer.read_vtu(vtu)

        velocity = fields.get("velocity")
        pressure = [value[0] for value in fields.get("pressure", [])]
        if not velocity or not pressure:
            raise support.ToolFailed("ElmerSolver produced no flow field")
        # The triangles are gmsh's and the velocities Elmer's, joined by position.
        at = support.match_points(mesh.coordinates, points, mesh.extent * 1e-6)
        flow, outlet_area, mean_speed = _flow(mesh, at, velocity, outlets, outlet_records)
        # At the nodes: FlowSolve is a finite element solver, and a node is
        # where it says what the velocity is.
        speeds = elmer.magnitude(velocity)
        peak_speed = elmer.peak(speeds)
        fastest = elmer.where(points, speeds)
        # What Elmer read and wrote, kept for 'pc cae export' before the
        # working directory goes, and what it worked out, as values, which
        # PartCAD colours (see 'elmer_common.keep').
        elmer.keep(
            request,
            work,
            vtu,
            result=lambda kept: _result(kept, points, cells, fields, peak_speed, fastest, flow, request, notes),
        )

    reynolds = _reynolds(density, viscosity, mean_speed, outlet_area)

    def pressure_at(k):
        return pressure[at[k]] if at[k] is not None else None

    # The static pressure of the solution over each end, rather than the
    # pressure the inlets were pushed with: an inlet is driven by an imposed
    # normal traction ('External Pressure') and an outlet left free of one,
    # and the pressure the flow settles to there differs from those by the
    # viscous normal stress, which a developed flow makes small but nothing
    # makes nought.
    pressure_drop = _difference(_mean_over(mesh, inlets, pressure_at), _mean_over(mesh, outlets, pressure_at))

    findings.extend(_verdict(log, flow, peak_speed, reynolds, request, fastest))
    return {
        "success": True,
        "findings": findings,
        # Reported whether or not there is a finding, and in SI, as the summary
        # says them; a PartCAD older than the one that reads it leaves it unread.
        "measurements": _measurements(flow, peak_speed, mean_speed, pressure_drop, reynolds),
        # A note rather than a warning, which PartCAD logs as INFO: a run that
        # found nothing has nothing the reader has to act on.
        "notes": [
            "Flow rate %s m^3/s (%s L/min), mean outlet speed %s m/s, peak speed %s m/s, Reynolds number "
            "%s, driven by %s, over %d elements"
            % (
                support.figures(flow, 4),
                support.figures(flow * 60000.0, 4),
                support.figures(mean_speed, 4) if mean_speed is not None else "unknown",
                support.figures(peak_speed, 4),
                support.figures(reynolds) if reynolds is not None else "unknown",
                ", ".join("%s Pa" % support.figures(value, 4) for value in pressures),
                mesh.element_count,
            )
        ]
        + notes,
    }


def _flow(mesh, at, velocity, outlets, outlet_records):
    """'(flow rate, outlets' area, mean speed)' through the outlets, in SI: the speed None with no area to divide by.

    'at' is the index in Elmer's result of each node of gmsh's mesh, or None
    ('cae_support.match_points').
    """
    flow = sum(
        support.flow_through(
            mesh,
            name,
            lambda k: velocity[at[k]] if at[k] is not None else None,
            support.outward_normal(record),
        )
        for name, record in zip(outlets, outlet_records)
    )
    outlet_area = sum(float(record["area"]) for record in outlet_records) * elmer.M2_PER_MM2
    return flow, outlet_area, (flow / outlet_area if outlet_area else None)


def _result(kept, points, cells, fields, peak_speed, fastest, flow, request, notes):
    """What this run worked out, into its record: every array of Elmer's result file, per node.

    The velocity in m/s and the static pressure in Pa, relative - the outlets
    are left free at nought ('elmer_common.ARRAYS'), which its quantity says -
    with the limits they were judged against: the speed, where 'max_velocity'
    says one, and the flow rate, where 'min_flow_rate' does. The pressure is
    what a picture shows unless it is asked for another: what this package drew.
    """
    result = elmer.result_of(kept, points, cells)
    elmer.put_arrays(result, notes, fields)
    limit = request.get("max_velocity")
    if limit is not None and math.isfinite(peak_speed):
        result.limit(
            "velocity",
            threshold=limit,
            peak=peak_speed,
            unit="m/s",
            quantity="speed",
            name="speed allowed",
            at=fastest,
            # Over every node: a wall holds the fluid still, so the fastest is
            # never on the surface the result draws, and the legend says so.
            where="inside the flow",
        )
    minimum = request.get("min_flow_rate")
    if minimum is not None and math.isfinite(flow):
        # Of the run, not of a field: no colour shows a flow rate. A floor,
        # held where the flow is at it or above.
        result.limit(
            None,
            threshold=minimum,
            peak=flow,
            unit="m^3/s",
            quantity="flow rate",
            name="lowest flow rate allowed",
            bound="lower",
        )
    if elmer.holds(result, "pressure"):
        result.default("pressure")


def _reynolds(density, viscosity, mean_speed, outlet_area):
    """The Reynolds number at the outlets, or None without a speed to have it of.

    The diameter is that of a circle of the outlets' total area: the formula
    every implementation of PartCAD's `cfd` uses, so that one `reynolds` reads
    the same whichever solver answered.
    """
    if mean_speed is None or not outlet_area or not viscosity:
        return None
    return density * abs(mean_speed) * math.sqrt(4.0 * outlet_area / math.pi) / viscosity


def _mean_over(mesh, groups, value_at):
    """The area-weighted mean of a nodal value over the triangles of 'groups', or None where it has none.

    'value_at' gives the value at a node of 'mesh', by its index in
    'mesh.coordinates', or None where the solver said nothing; a triangle that
    has a corner without one is left out of the mean rather than counted as
    nought. On the linear triangles a flow is meshed with, the mean of the
    three corners is the mean over the triangle.
    """
    index = {int(tag): k for k, tag in enumerate(mesh.node_tags)}
    total = area = 0.0
    for group in groups:
        for triangle in mesh.groups.get(group, []):
            corners = [index[int(tag)] for tag in triangle]
            values = [value_at(k) for k in corners]
            if any(value is None for value in values):
                continue
            a, b, c = (mesh.coordinates[k] for k in corners)
            u = [b[i] - a[i] for i in range(3)]
            v = [c[i] - a[i] for i in range(3)]
            cross = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
            weight = 0.5 * math.sqrt(sum(component * component for component in cross))
            total += weight * sum(values) / 3.0
            area += weight
    return total / area if area > 0 else None


def _difference(upstream, downstream):
    """Inlets minus outlets, or None when either end said nothing."""
    if upstream is None or downstream is None:
        return None
    return upstream - downstream


def _measurements(flow, peak_speed, mean_speed, pressure_drop, reynolds):
    """The numbers of a run, by the names PartCAD reads them under ('partcad.cae.MEASUREMENTS').

    All in SI, which is what the input file works in and what PartCAD measures
    a flow in, so nothing is converted. A number the run could not work out --
    a mean speed with no outlet area to divide by, a pressure drop with no
    pressure on an end -- is None here and left out, rather than said to be
    nought.
    """
    measured = {
        "flow_rate": flow,
        "peak_speed": peak_speed,
        "mean_speed": mean_speed,
        "pressure_drop": pressure_drop,
        "reynolds": reynolds,
    }
    return {name: float(value) for name, value in measured.items() if value is not None}


def _verdict(log, flow, peak_speed, reynolds, request, fastest=None):
    """What the flow means, as findings: whether it can be trusted, then the thresholds the package configured.

    PartCAD's own verdicts ('cae_support'), which say what this package always
    said, word for word, with the numbers that decided each. A flow that did
    not settle, and one too fast for the laminar model this is, say the numbers
    cannot be trusted, and name no `limit`: PartCAD fails a part over them
    whatever its validation says. The thresholds' findings name the parameter
    that decided each, as `limit`, and a part that states a `validation:` has
    replaced them with limits of its own. A number that is not finite cannot be
    judged, and is an error of its own.
    """
    said = log.lower()
    findings = [
        support.flow_not_settled(not ("did not converge" in said or "max iterations reached" in said)),
        support.turbulent(reynolds),
        support.velocity(peak_speed, request.get("max_velocity"), at=fastest),
        support.flow_rate(flow, request.get("min_flow_rate")),
    ]
    return [finding for finding in findings if finding is not None]


def _sif(request, boundaries, inlets, pressures, outlets, density, viscosity):
    """FlowSolve with the inlets pushed on, the outlets free, and every wall held."""
    sif = (
        elmer.header()
        + """
Equation 1
  Active Solvers(2) = 1 2
End
Solver 1
  Equation = Navier-Stokes
  Procedure = "FlowSolve" "FlowSolver"
  Variable = Flow Solution[Velocity:3 Pressure:1]
  Stabilization Method = Stabilized
  Nonlinear System Max Iterations = %d
  Nonlinear System Convergence Tolerance = 1.0e-8
  Nonlinear System Newton After Iterations = 2
  Nonlinear System Newton After Tolerance = 1.0e-4
%s
End
%s
Material 1
  Density = %.10g
  Viscosity = %.10g
End
Body Force 1
End
"""
        % (
            int(request.get("iterations", 50)),
            elmer.SIF_ITERATIVE,
            elmer.result_output(2),
            density,
            viscosity,
        )
    )
    number = 1
    for name, pressure in zip(inlets, pressures):
        # 'External Pressure' is a traction along the outward normal, so a
        # pressure pushing *in* is a negative one.
        sif += (
            "Boundary Condition %d\n  %s\n  Normal-Tangential Velocity = True\n  Velocity 2 = 0\n  Velocity 3 = 0\n"
            "  External Pressure = %.10g\nEnd\n" % (number, elmer.targets(boundaries, [name]), -pressure)
        )
        number += 1
    for name in outlets:
        sif += (
            "Boundary Condition %d\n  %s\n  Normal-Tangential Velocity = True\n  Velocity 2 = 0\n  Velocity 3 = 0\n"
            "End\n" % (number, elmer.targets(boundaries, [name]))
        )
        number += 1
    sif += "Boundary Condition %d\n  %s\n  Noslip Wall BC = True\nEnd\n" % (
        number,
        elmer.targets(boundaries, ["walls"]),
    )
    return sif


# Importable as a module by its tests, and executed by PartCAD's meta-wrapper
# under the run name below -- so nothing here runs on import.
if __name__ == "__partcad_export__":
    pass
