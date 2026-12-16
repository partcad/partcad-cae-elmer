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

What goes back is the result in the run's record, as values -- every array of
Elmer's result file node by node: von Mises stress, the displacement vector,
the stress tensor and the nodal force, with the limits they were judged
against -- which PartCAD colours and writes the model at `path` from, plus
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

import math
import os
import sys
import tempfile

# `runpy.run_path()` leaves the script's directory off `sys.path`, so the
# sibling module below is not importable without saying where it is.
sys.path.append(os.path.dirname(__file__))
import elmer_common as elmer  # noqa: E402
from elmer_common import MM_PER_M, support  # noqa: E402

# What StressSolve calls the nodal forces it writes when asked to 'Calculate
# Loads': the variable's name and "loads", in the lower case the VTU file uses.
LOADS = "displacement loads"


def process(path, request):
    try:
        return _analyse(path, request)
    except (support.ToolMissing, support.ToolFailed, support.Misconfigured) as e:
        return support.failed(e)


def _analyse(path, request):
    # The limits the numbers are judged against, as numbers from here on, or
    # refused now - a null 'yield_strength' judged nothing, silently - rather
    # than after the solver ran: PartCAD's one conversion of them.
    request = support.numbers(
        request,
        required=(("yield_strength", 2.5e8), ("safety_factor", 1.5)),
        optional=("max_displacement",),
        positive=("safety_factor",),
    )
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

    notes = []
    with tempfile.TemporaryDirectory() as work:
        # A directory to keep the case in, for whoever is debugging one by hand.
        work = os.environ.get("PARTCAD_ELMER_CASE") or work
        mesh, boundaries = elmer.mesh_part(request, {**fixed, **loaded}, work, int(request.get("mesh_order", 2)))
        elmer.solve(work, _sif(request, boundaries, fixed, loaded, loaded_records))
        vtu = elmer.find_vtu(work)
        points, cells, fields, conditions = elmer.read_vtu(vtu)

        displacement = elmer.magnitude(fields.get("displacement", []))
        stress = [value[0] for value in fields.get("vonmises", [])]
        if not displacement or not stress:
            raise support.ToolFailed("ElmerSolver produced no displacements or no stresses")
        peak_stress = elmer.peak(stress)
        peak_displacement = elmer.peak(displacement) * MM_PER_M
        # Where each peak is, which the findings and the limits say.
        stress_at, moved_at = elmer.where(points, stress), elmer.where(points, displacement)
        # What Elmer read and wrote, kept for 'pc cae export' before the
        # working directory goes, and what it worked out, as values, which
        # PartCAD colours (see 'elmer_common.keep').
        elmer.keep(
            request,
            work,
            vtu,
            result=lambda kept: _result(
                kept, points, cells, fields, peak_stress, peak_displacement, stress_at, moved_at, request, notes
            ),
        )

    # The fixed conditions are the first ones '_sif' writes, numbered from 1.
    reaction = _reaction(fields.get(LOADS), conditions, range(1, len(fixed) + 1))

    findings.extend(_verdict(peak_stress, peak_displacement, request, stress_at, moved_at))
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
        "notes": [_summary(peak_stress, peak_displacement, mesh.element_count, request)] + notes,
    }


def _result(kept, points, cells, fields, peak_stress, peak_displacement, stress_at, moved_at, request, notes):
    """What this run worked out, into its record: every array of Elmer's result file, per node.

    Von Mises stress, the stress tensor, the displacement vector and the nodal
    force, in the units a reader thinks in - MPa, millimetres and newtons
    ('elmer_common.ARRAYS') - and with the limits each was judged against, so
    that a picture says "peaks at 120 MPa, under its 167 MPa" with the numbers
    the verdict was made of. Von Mises is what a picture shows unless it is
    asked for another: what this package drew.
    """
    result = elmer.result_of(kept, points, cells)
    elmer.put_arrays(result, notes, fields)
    allowable = _allowable(request)
    if allowable > 0 and math.isfinite(allowable) and math.isfinite(peak_stress):
        result.limit(
            "von_mises",
            threshold=allowable / 1e6,
            peak=peak_stress / 1e6,
            unit="MPa",
            quantity="von Mises stress",
            name=_allowable_name(request),
            at=stress_at,
        )
    limit = request.get("max_displacement")
    if limit is not None and math.isfinite(float(limit)) and math.isfinite(peak_displacement):
        result.limit(
            "displacement",
            threshold=float(limit),
            peak=peak_displacement,
            unit="mm",
            quantity="displacement",
            name="displacement allowed",
            at=moved_at,
        )
    if elmer.holds(result, "von_mises"):
        result.default("von_mises")


def _allowable_name(request):
    """What the allowable stress is, as a legend says it: the yield strength, over a safety factor if there is one."""
    factor = float(request.get("safety_factor", 1.5))
    if factor == 1:
        return "yield strength"
    return "yield strength over a safety factor of %s" % support.figures(factor)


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
        share = "%.0f%% of the allowable %s MPa" % (100.0 * peak_stress / allowable, support.figures(allowable / 1e6))
    else:
        # A yield strength of nought is a configuration nobody meant, and
        # '_verdict' says so; the summary still has to be said.
        share = "no allowable stress: 'yield_strength' is not positive"
    return "Peak von Mises stress %s MPa (%s), peak displacement %s mm, over %d elements" % (
        support.figures(peak_stress / 1e6, 4),
        share,
        support.figures(peak_displacement, 4),
        elements,
    )


def _allowable(request):
    """The stress a part is held to: its yield strength over the safety factor, in Pa."""
    yield_strength = float(request.get("yield_strength", 2.5e8))
    safety_factor = float(request.get("safety_factor", 1.5))
    return yield_strength / max(safety_factor, 1e-9)


def _verdict(peak_stress, peak_displacement, request, stress_at=None, moved_at=None):
    """What the numbers mean, as findings: PartCAD's own verdicts ('cae_support'), which are this package's.

    They say what this package always said, word for word: the part yields past
    `yield_strength`, misses its `safety_factor`, moves past `max_displacement`
    -- with the numbers that decided each, and where on the part the peak is.
    Each finding names the threshold that decided it, as `limit`: a part that
    states a `validation:` has replaced these with limits of its own, and
    PartCAD does not fail it over one of them. A finding that names none -- a
    port that covers no surface, a peak that is not a finite number -- says the
    numbers cannot be trusted, and fails it all the same.
    """
    findings = support.stress(
        peak_stress, request.get("yield_strength", 2.5e8), request.get("safety_factor", 1.5), at=stress_at
    )
    moved = support.displacement(peak_displacement, request.get("max_displacement"), at=moved_at)
    if moved is not None:
        findings.append(moved)
    return findings


# Importable as a module by its tests, and executed by PartCAD's meta-wrapper
# under the run name below -- so nothing here runs on import.
if __name__ == "__partcad_export__":
    pass
