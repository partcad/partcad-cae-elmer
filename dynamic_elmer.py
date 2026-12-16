#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""`pc cae dynamic`, by Elmer: the natural frequencies of one part, held as it is.

A modal analysis: `fix:` holds the faces its ports cover still, and ElmerSolver
finds the lowest `modes` frequencies at which what is left rings on its own,
with the shape of each. Nothing is loaded -- a natural frequency is a property
of the part, its material and how it is held, not of what it carries.

The answer is the frequencies, as a measurement, and every mode Elmer found,
each a step of the result in the run's record: its number, lowest first, its
frequency, and its shape -- how far each point moves when the part rings at it,
the thing to stiffen if that frequency is too low. PartCAD colours it, and a
picture shows the lowest mode unless it is asked for another
(`pc cae render --step 2`). A first frequency under `min_frequency` is a
finding: a part that rings within reach of whatever drives it -- a motor, a
fan, a road -- resonates.

The `measurements`, under PartCAD's names and in its units:

    first_frequency   Hz   the lowest natural frequency of the part, held as it is
    frequencies       Hz   every one found, lowest first: as many as `modes` asks for

A part that states a `validation:` is judged by those (`first_frequency >=
150`), and the `min_frequency` finding is only reported beside it. The one line
said of every run, the frequencies, is a note, which PartCAD logs as INFO.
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
    # The lowest frequency allowed, as a number from here on or refused now
    # rather than after the solver ran: PartCAD's one conversion of limits.
    request = support.numbers(request, optional=("min_frequency",))
    findings = []
    fixed, fixed_records, fixed_empty = support.condition_groups(request, "fix", "fix")
    findings.extend(elmer.nothing_covered(record) for record in fixed_empty)
    if not fixed_records:
        # A part held by nothing rings at zero: six rigid-body modes, and the
        # answer would be those. Said here rather than reported as six zeros.
        raise support.ToolFailed(
            "'dynamic:' holds nothing, so the part is free and its lowest modes are rigid-body motion at 0 Hz: "
            "name what holds it under 'fix:', on a port that covers a surface of the part"
        )
    modes = max(1, int(request.get("modes", 6)))

    notes = []
    with tempfile.TemporaryDirectory() as work:
        # A directory to keep the case in, for whoever is debugging one by hand.
        work = os.environ.get("PARTCAD_ELMER_CASE") or work
        mesh, boundaries = elmer.mesh_part(request, fixed, work, int(request.get("mesh_order", 2)))
        log = elmer.solve(work, _sif(request, boundaries, fixed, modes))
        vtu = elmer.find_vtu(work)
        points, cells, fields, _conditions = elmer.read_vtu(vtu)

        eigenvalues = elmer.eigenvalues(log)[:modes]
        if not eigenvalues:
            raise support.ToolFailed("ElmerSolver computed no eigenvalues: the modal analysis did not converge")
        numbers, frequencies = _ascending(eigenvalues)
        # What Elmer read and wrote, kept for 'pc cae export' before the
        # working directory goes, and every mode it found, as values, which
        # PartCAD colours (see 'elmer_common.keep').
        elmer.keep(
            request,
            work,
            vtu,
            result=lambda kept: _result(kept, points, cells, fields, numbers, frequencies, request, notes),
        )

    findings.extend(_verdict(frequencies, request))
    return {
        "success": True,
        "findings": findings,
        # Reported whether or not there is a finding, and in Hz, as the summary
        # says them; a PartCAD older than the one that reads it leaves it unread.
        "measurements": _measurements(frequencies),
        # A note rather than a warning, which PartCAD logs as INFO: a run that
        # found nothing has nothing the reader has to act on.
        "notes": [
            "Natural frequencies %s Hz, over %d elements"
            % (", ".join(support.figures(value, 5) for value in frequencies), mesh.element_count)
        ]
        + notes,
    }


# What a mode's shape is handed over as. Its amplitude is arbitrary - an
# eigenvector is a direction, and Elmer scales it as it likes - so each mode is
# scaled for its largest displacement to be one millimetre: a length, which a
# picture deforms the part by ('--deformation'), and the same size whichever
# mode it is. A picture that is not told how far to deform a mode chooses, and
# says it chose.
MODE_SHAPE = "mode shape, its largest displacement scaled to 1 mm"


def _result(kept, points, cells, fields, numbers, frequencies, request, notes):
    """Every mode this run found, into its record: each a step, lowest first, with its frequency and its shape.

    Step 'k' is mode 'k' of the answer - the k-th lowest frequency, whatever
    number Elmer gave it - with every array Elmer wrote of that mode: the
    displacement as the mode's shape ('MODE_SHAPE'), anything else in a
    reader's units ('elmer_common.ARRAYS'). The shape of the lowest mode is what
    a picture shows unless it is asked for another: what this package drew.
    With the frequency it was judged against, where 'min_frequency' says one.
    """
    result = elmer.result_of(kept, points, cells)
    modes = elmer.modes_of(fields)
    if not modes:
        notes.append("Elmer wrote no mode's shape, so the result holds the frequencies alone")
    # The arrays that are not a mode's: the solver's own variable, which holds
    # one of the modes again, and nothing a step of this result is.
    left_out = sorted(array for array in fields if not elmer.EIGENMODE.match(array) and array.strip() not in modes)
    if left_out:
        notes.append("Elmer's %s belong to no mode, and the result holds modes: left out" % ", ".join(left_out))
    for step, (number, frequency) in enumerate(zip(numbers, frequencies), start=1):
        if not math.isfinite(frequency):
            notes.append("Mode %d's frequency is not a finite number, so the result is handed over without it" % step)
            continue
        result.step(step, mode=step, frequency=frequency)
        for variable, shapes in sorted(modes.items()):
            if number not in shapes:
                notes.append("Elmer wrote no '%s' of mode %d" % (variable, step))
                continue
            if variable == "displacement":
                elmer.put_array(
                    result, notes, variable, _scaled_to_one(shapes[number]), step, scale=1.0, quantity=MODE_SHAPE
                )
            else:
                elmer.put_array(result, notes, variable, shapes[number], step)
    limit = request.get("min_frequency")
    lowest = _first(frequencies)
    if limit is not None and lowest is not None and math.isfinite(lowest):
        # Of the run, not of a field: no colour shows a frequency. A floor,
        # held where the lowest frequency is at it or above.
        result.limit(
            None,
            threshold=limit,
            peak=lowest,
            unit="Hz",
            quantity="first natural frequency",
            name="lowest frequency allowed",
            bound="lower",
        )
    if elmer.holds(result, "displacement"):
        result.default("displacement")


def _scaled_to_one(shape):
    """A mode's displacement at every node, scaled for the largest to be one (see 'MODE_SHAPE')."""
    largest = elmer.peak(elmer.magnitude(shape))
    if not math.isfinite(largest) or largest <= 0:
        # Not a number somewhere, which 'put_field' leaves out and says; or
        # nothing moves, which is what it is.
        return shape
    return [tuple(component / largest for component in value) for value in shape]


def _first(frequencies):
    """The first natural frequency: the lowest - NaN where one of them is not a number, None where there are none.

    A mode whose frequency is not a number may be the lowest one, so the first
    frequency is then not known, and cannot be judged ('cae_support.frequency').
    """
    if not frequencies:
        return None
    if not all(math.isfinite(value) for value in frequencies):
        return float("nan")
    return min(frequencies)


def _ascending(eigenvalues):
    """The modes lowest first: Elmer's number for each, and its natural frequency in Hz.

    An eigenvalue of an undamped structure is the square of an angular
    frequency, so a frequency is its root over 2 pi; one a hair under nought is
    a rigid-body mode the solver did not quite hit, and rings at 0 Hz. Elmer
    numbers the modes in the order its eigensolver hands them back, from 1, and
    that order is not something to promise a reader: sorted here, each mode
    keeping its number, so that "the first mode" is the lowest one wherever it
    is said or drawn.
    """
    # One that is not a number is put last rather than wherever sorting it lands.
    order = sorted(range(len(eigenvalues)), key=lambda k: (math.isnan(eigenvalues[k]), eigenvalues[k]))
    numbers = [k + 1 for k in order]
    frequencies = [math.sqrt(max(eigenvalues[k], 0.0)) / (2.0 * math.pi) for k in order]
    return numbers, frequencies


def _measurements(frequencies):
    """The numbers of a run, by the names PartCAD reads them under ('partcad.cae.MEASUREMENTS').

    `frequencies` in Hz, and reported lowest first whatever order they come in,
    since that is what PartCAD promises a validation: `first_frequency` is
    `frequencies[0]`. Nothing at all for a run that found none, rather than a
    first frequency of nought.
    """
    if not frequencies:
        return {}
    frequencies = sorted(float(value) for value in frequencies)
    return {"first_frequency": frequencies[0], "frequencies": frequencies}


def _verdict(frequencies, request):
    """What the frequencies mean, as findings: a first one under `min_frequency`, when that is set.

    PartCAD's own verdict ('cae_support.frequency'), which says what this
    package always said, word for word, with the numbers that decided it. The
    finding names the threshold that decided it, as `limit`: a part that states
    a `validation:` has replaced it with a limit of its own, and PartCAD does not
    fail it over this one. A first frequency that is not a finite number cannot
    be judged, and is an error of its own. None found, nothing to judge: the
    analysis has said so already.
    """
    if not frequencies:
        return []
    found = support.frequency(_first(frequencies), request.get("min_frequency"))
    return [found] if found is not None else []


def _sif(request, boundaries, fixed, modes):
    """StressSolve as an eigen analysis: the lowest 'modes' modes, shift-and-invert about zero."""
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
  Eigen Analysis = True
  Eigen System Values = %d
  Eigen System Select = Smallest Magnitude
  Eigen System Convergence Tolerance = 1.0e-9
%s
End
%s
Material 1
  Youngs Modulus = %.10g
  Poisson Ratio = %.10g
  Density = %.10g
End
Body Force 1
End
"""
        % (
            modes,
            elmer.SIF_LINEAR,
            elmer.result_output(2),
            float(request.get("youngs_modulus", 2.1e11)),
            float(request.get("poissons_ratio", 0.30)),
            float(request.get("density", 7850)),
        )
    )
    for number, name in enumerate(fixed, start=1):
        sif += (
            "Boundary Condition %d\n  %s\n  Displacement 1 = 0\n  Displacement 2 = 0\n  Displacement 3 = 0\nEnd\n"
            % (
                number,
                elmer.targets(boundaries, [name]),
            )
        )
    return sif


# Importable as a module by its tests, and executed by PartCAD's meta-wrapper
# under the run name below -- so nothing here runs on import.
if __name__ == "__partcad_export__":
    pass
