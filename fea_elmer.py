#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""`pc cae fea`, by Elmer: a linear static stress analysis of one part.

`fix:` holds the faces its ports cover still in every direction; `load:` spreads
its force evenly over the faces its ports cover: along the direction the part
states, a load written as `[x, y, z]` in its own frame, and along -Z, where a
weight goes, for a load written as a magnitude. Gravity acts on the part's own
mass too: the `gravity:` the part states, in its own frame -- what a simulation
found it under, `g - a` -- or 9.81 m/s^2 along -Z unless `self_weight` is off.

Quadratic tetrahedra by default: linear ones are far too stiff in bending, which
is the loading almost every bracket sees.

What goes back is a glTF coloured by von Mises stress at `path`, plus
`findings`: what the analysis has to say about the part, and `measurements`:
the numbers it arrived at, under PartCAD's names and in its units --

    peak_von_mises      MPa   the highest von Mises stress anywhere in the part
    peak_displacement   mm    the furthest any point of the part moves
    reaction            N     the magnitude of the force the fixtures hold it with

A part that states a `validation:` is judged by those, against limits of its
own (`peak_von_mises <= 120 and reaction >= 45`), and the findings this
script's thresholds make are only reported beside it. A part that states none
passes when `findings` is empty, which is what `pc qual test`'s `fea` check
requires of it. The one line said of every run -- its peaks, and the stress as
a share of the allowable -- is a note, which PartCAD logs as INFO.
"""

import os
import sys
import tempfile

# `runpy.run_path()` leaves the script's directory off `sys.path`, so the
# sibling module below is not importable without saying where it is.
sys.path.append(os.path.dirname(__file__))
import elmer_common as elmer  # noqa: E402
from elmer_common import ERROR, WARNING, support  # noqa: E402

MM_PER_M = 1000.0

# What StressSolve calls the nodal forces it writes when asked to 'Calculate
# Loads': the variable's name and "loads", in the lower case the VTU file uses.
LOADS = "displacement loads"


def process(path, request):
    try:
        return _analyse(path, request)
    except (support.ToolMissing, support.ToolFailed) as e:
        return support.failed(e)


def _analyse(path, request):
    findings = []
    fixed, fixed_records, fixed_empty = support.condition_groups(request, "fix", "fix")
    loaded, loaded_records, loaded_empty = support.condition_groups(request, "load", "load")
    findings.extend(elmer.nothing_covered(record) for record in fixed_empty + loaded_empty)
    if not fixed_records:
        # Nothing to react against: every node would move together and the
        # stiffness matrix is singular.
        raise support.ToolFailed(
            "'fea:' holds nothing, so the part is free to float: name at least one interface under 'fix:', "
            "on a port that covers a surface of the part"
        )

    with tempfile.TemporaryDirectory() as work:
        # A directory to keep the case in, for whoever is debugging one by hand.
        work = os.environ.get("PARTCAD_ELMER_CASE") or work
        mesh, boundaries = elmer.mesh_part(request, {**fixed, **loaded}, work, int(request.get("mesh_order", 2)))
        elmer.solve(work, _sif(request, boundaries, fixed, loaded, loaded_records))
        points, cells, fields, conditions = elmer.read_vtu(elmer.find_vtu(work))

    displacement = elmer.magnitude(fields.get("displacement", []))
    stress = [value[0] for value in fields.get("vonmises", [])]
    if not displacement or not stress:
        raise support.ToolFailed("ElmerSolver produced no displacements or no stresses")
    support.write_glb(path, points, elmer.surface(points, cells), stress, low=0.0, high=_top(request))

    peak_stress = max(stress)
    peak_displacement = max(displacement) * MM_PER_M
    # The fixed conditions are the first ones '_sif' writes, numbered from 1.
    reaction = _reaction(fields.get(LOADS), conditions, range(1, len(fixed) + 1))

    findings.extend(_verdict(peak_stress, peak_displacement, request))
    return {
        "success": True,
        "findings": findings,
        # What a part's 'validation:' reads, in PartCAD's units: the stress in
        # MPa, as the summary says it, rather than the Pa the input file works
        # in. A PartCAD older than the one that reads it leaves it unread.
        "measurements": _measurements(peak_stress, peak_displacement, reaction),
        # Reported whether or not there is a finding: "it passed, at 62% of
        # yield" and "it passed, at 3%" are different answers. A note rather
        # than a warning, which PartCAD logs as INFO: a run that found nothing
        # has nothing the reader has to act on.
        "notes": [_summary(peak_stress, peak_displacement, mesh.element_count, request)],
    }


def _measurements(peak_stress, peak_displacement, reaction):
    """The numbers of a run, by the names PartCAD reads them under ('partcad.cae.MEASUREMENTS').

    `peak_stress` in Pa, `peak_displacement` in mm, `reaction` the force the
    fixtures hold the part with as a vector in newtons -- or None where the run
    gave no reactions to sum, and then `reaction` is left out rather than said
    to be nought. PartCAD's units are N, mm and MPa, one consistent set: a
    newton per square millimetre is a megapascal.
    """
    measured = {
        "peak_von_mises": float(peak_stress) / 1e6,
        "peak_displacement": float(peak_displacement),
    }
    if reaction is not None:
        measured["reaction"] = float(sum(component * component for component in reaction) ** 0.5)
    return measured


def _reaction(loads, conditions, held):
    """The force the fixtures hold the part with, as `[x, y, z]` newtons in the part's frame, or None.

    `loads` is what StressSolve writes as 'displacement loads' when it is asked
    to 'Calculate Loads': the nodal force the solution needs beyond the body
    force, which is nought at a free node nothing loads, the load at a loaded
    one, and the reaction at a held one. So it is summed over the held nodes
    alone, over every one of them, mid-side nodes too --
    `conditions` maps a boundary condition's number to its boundary cells (see
    'elmer_common.read_vtu'), and `held` are the numbers of the fixed ones -- and
    each node once, since two fixed ports that meet at an edge share its nodes.
    What comes out balances what the part carries, its loads and its weight,
    which is what makes `reaction` worth stating a floor for: a load that landed
    on nothing is a reaction that comes back short.

    None when there is nothing to sum: no loads written, or no boundary cell of
    a fixed condition in the result.
    """
    nodes = set()
    for number in held:
        for cell in conditions.get(number, []):
            nodes.update(cell)
    if not loads or not nodes:
        return None
    total = [0.0, 0.0, 0.0]
    for node in nodes:
        for axis, value in enumerate(loads[node][:3]):
            total[axis] += value
    return total


def _sif(request, boundaries, fixed, loaded, loaded_records):
    """The solver input file: StressSolve, the material, gravity, and a condition per group."""
    density = float(request.get("density", 7850))
    gravity = _gravity_of(request)
    sif = (
        elmer.header()
        + """
Equation 1
  Active Solvers(2) = 1 2
End
Solver 1
  Equation = Linear elasticity
  Procedure = "StressSolve" "StressSolver"
  Variable = -dofs 3 Displacement
  Calculate Stresses = True
  Calculate Loads = True
%s
End
%s
Material 1
  Youngs Modulus = %.10g
  Poisson Ratio = %.10g
  Density = %.10g
End
Body Force 1
  Stress Bodyforce 1 = %.10g
  Stress Bodyforce 2 = %.10g
  Stress Bodyforce 3 = %.10g
End
"""
        % (
            elmer.SIF_LINEAR,
            # With the boundary elements, so that the nodes the fixtures hold
            # can be found again in the result (see '_reaction').
            elmer.result_output(2, boundaries=True),
            float(request.get("youngs_modulus", 2.1e11)),
            float(request.get("poissons_ratio", 0.30)),
            density,
            density * gravity[0],
            density * gravity[1],
            density * gravity[2],
        )
    )
    # The fixed conditions first, numbered from 1: '_analyse' finds the nodes
    # they hold by those numbers.
    number = 1
    for name in fixed:
        sif += (
            "Boundary Condition %d\n  %s\n  Displacement 1 = 0\n  Displacement 2 = 0\n  Displacement 3 = 0\nEnd\n"
            % (
                number,
                elmer.targets(boundaries, [name]),
            )
        )
        number += 1
    for name, record in zip(loaded, loaded_records):
        # A force on the port, spread over the area it covers: a traction, so a
        # finer mesh does not load the part harder. A component of nought is
        # left out rather than written as one.
        area = float(record["area"]) * elmer.M2_PER_MM2
        components = "".join(
            "  Force %d = %.10g\n" % (axis + 1, value / area)
            for axis, value in enumerate(_force_of(record))
            if value != 0.0
        )
        sif += "Boundary Condition %d\n  %s\n%sEnd\n" % (number, elmer.targets(boundaries, [name]), components)
        number += 1
    return sif


def _force_of(record):
    """The force on one loaded port, newtons in the part's frame: as stated, or its magnitude straight down."""
    force = record.get("force")
    if isinstance(force, (list, tuple)) and len(force) == 3:
        return [float(component) for component in force]
    return [0.0, 0.0, -float(record["load"])]


def _gravity_of(request):
    """The acceleration of free fall the part is weighed under, m/s^2 in its own frame.

    The part's own `gravity:` where it stated one -- a gravity of nought weighs
    nothing -- and otherwise 9.81 m/s^2 along -Z, unless `self_weight` is off.
    """
    stated = request.get("gravity")
    if isinstance(stated, (list, tuple)) and len(stated) == 3:
        return [float(component) for component in stated]
    return [0.0, 0.0, -9.81 if request.get("self_weight", True) else 0.0]


def _summary(peak_stress, peak_displacement, elements, request):
    """The one line said of every run: its peaks, and the peak stress as a share of what the part is held to."""
    allowable = _allowable(request)
    if allowable > 0:
        share = "%.0f%% of the allowable %.3g MPa" % (100.0 * peak_stress / allowable, allowable / 1e6)
    else:
        # A yield strength of nought is a configuration nobody meant, and
        # '_verdict' says so; the summary still has to be said.
        share = "no allowable stress: 'yield_strength' is not positive"
    return "Peak von Mises stress %.4g MPa (%s), peak displacement %.4g mm, over %d elements" % (
        peak_stress / 1e6,
        share,
        peak_displacement,
        elements,
    )


def _allowable(request):
    """The stress a part is held to: its yield strength over the safety factor, in Pa."""
    yield_strength = float(request.get("yield_strength", 2.5e8))
    safety_factor = float(request.get("safety_factor", 1.5))
    return yield_strength / max(safety_factor, 1e-9)


def _flag(value):
    """A yes or a no, however a configuration wrote it."""
    if isinstance(value, str):
        return value.strip().lower() in ("1", "true", "yes", "on")
    return bool(value)


def _top(request):
    """The stress the top of the colour ramp stands for: the allowable one, or None for this run's own peak.

    Against its own peak, every run's hottest node is the same red, which is the
    picture that shows *where* a part is loaded -- and the one in which a part
    of steel and the same part of PLA look identical. Against the allowable
    stress, red means "at what this part is held to" and anything past it stays
    red: the same part looks cooler for being stronger, and two runs read on one
    scale. The allowable is the `yield_strength` and `safety_factor` this run is
    handed, whoever stated them: the package, the part, the run, this
    implementation's default, or -- where PartCAD fills it -- the part's material.
    """
    if not _flag(request.get("scale_to_allowable", False)):
        return None
    allowable = _allowable(request)
    # Nothing to scale against: the run's own peak, rather than one colour.
    return allowable if allowable > 0 else None


def _verdict(peak_stress, peak_displacement, request):
    """What the numbers mean, as findings: the thresholds the package configured.

    Each finding names the threshold that decided it, as `limit`: a part that
    states a `validation:` has replaced these with limits of its own, and
    PartCAD does not fail it over one of them. A finding that names none -- a
    port that covers no surface -- says the numbers cannot be trusted, and fails
    it all the same.
    """
    findings = []
    yield_strength = float(request.get("yield_strength", 2.5e8))
    safety_factor = float(request.get("safety_factor", 1.5))
    allowable = _allowable(request)
    if peak_stress > yield_strength:
        findings.append(
            {
                "severity": ERROR,
                "message": "The part yields under this load: peak stress %.3g MPa against a yield strength of %.3g MPa."
                % (peak_stress / 1e6, yield_strength / 1e6),
                "where": "peak von Mises stress",
                "limit": "yield_strength",
            }
        )
    elif peak_stress > allowable:
        findings.append(
            {
                "severity": WARNING,
                "message": "The part does not reach the safety factor of %.2f: peak stress %.3g MPa against an "
                "allowable %.3g MPa." % (safety_factor, peak_stress / 1e6, allowable / 1e6),
                "where": "peak von Mises stress",
                "limit": "safety_factor",
            }
        )
    limit = request.get("max_displacement")
    if limit is not None and peak_displacement > float(limit):
        findings.append(
            {
                "severity": WARNING,
                "message": "The part moves %.3g mm under this load, past the %.3g mm it is allowed."
                % (peak_displacement, float(limit)),
                "where": "peak displacement",
                "limit": "max_displacement",
            }
        )
    return findings


# Importable as a module by its tests, and executed by PartCAD's meta-wrapper
# under the run name below -- so nothing here runs on import.
if __name__ == "__partcad_export__":
    pass
