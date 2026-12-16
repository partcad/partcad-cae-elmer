#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""`pc cae thermal`, by Elmer: steady heat conduction through one part.

The `thermal:` keys, applied to the faces each port covers:

* `temperature:` holds them at a temperature (Celsius);
* `heat:` puts a power in through them (watts), spread evenly over their area;
* `convection:` cools them by the surrounding fluid with a film coefficient
  (W/(m^2*K)), against `ambient_temperature`.

Every other surface is insulated. A steady state needs somewhere for the heat
to go, so at least one surface has to be held at a temperature or cooled.

The answer is the temperature field, in Celsius at every node, as values in the
run's record, which PartCAD colours, and its range as a measurement; a part
hotter than `max_temperature` anywhere is a finding.

The `measurements`, under PartCAD's names and in its units:

    peak_temperature   C   the highest temperature anywhere in the part
    min_temperature    C   the lowest temperature anywhere in the part

A part that states a `validation:` is judged by those (`peak_temperature <=
70`), and the `max_temperature` finding is only reported beside it. The one
line said of every run, the range and the power put in, is a note, which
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
    # The temperature allowed, as a number from here on or refused now rather
    # than after the solver ran: PartCAD's one conversion of limits.
    request = support.numbers(request, optional=("max_temperature",))
    findings = []
    held, held_records, held_empty = support.condition_groups(request, "temperature", "temperature")
    heated, heated_records, heated_empty = support.condition_groups(request, "heat", "heat")
    cooled, cooled_records, cooled_empty = support.condition_groups(request, "convection", "convection")
    findings.extend(elmer.nothing_covered(record) for record in held_empty + heated_empty + cooled_empty)
    if not held_records and not cooled_records:
        raise support.ToolFailed(
            "'thermal:' gives the heat nowhere to go: hold a surface at a 'temperature:', or cool one by "
            "'convection:', on a port that covers a surface of the part. Without one there is no steady state"
        )

    notes = []
    with tempfile.TemporaryDirectory() as work:
        # A directory to keep the case in, for whoever is debugging one by hand.
        work = os.environ.get("PARTCAD_ELMER_CASE") or work
        mesh, boundaries = elmer.mesh_part(
            request, {**held, **heated, **cooled}, work, int(request.get("mesh_order", 2))
        )
        elmer.solve(work, _sif(request, boundaries, held, held_records, heated, heated_records, cooled, cooled_records))
        vtu = elmer.find_vtu(work)
        points, cells, fields, _conditions = elmer.read_vtu(vtu)

        # In Celsius, as the input file stated every temperature: see '_sif'.
        temperature = [value[0] for value in fields.get("temperature", [])]
        if not temperature:
            raise support.ToolFailed("ElmerSolver produced no temperatures")
        hottest, coldest = elmer.peak(temperature), elmer.lowest(temperature)
        at = elmer.where(points, temperature)
        # What Elmer read and wrote, kept for 'pc cae export' before the
        # working directory goes, and what it worked out, as values, which
        # PartCAD colours (see 'elmer_common.keep').
        elmer.keep(
            request, work, vtu, result=lambda kept: _result(kept, points, cells, fields, hottest, at, request, notes)
        )

    findings.extend(_verdict(hottest, request, at))
    put_in = sum(float(record["heat"]) for record in heated_records)
    return {
        "success": True,
        "findings": findings,
        # Reported whether or not there is a finding; a PartCAD older than the
        # one that reads it leaves it unread.
        "measurements": _measurements(hottest, coldest),
        # A note rather than a warning, which PartCAD logs as INFO: a run that
        # found nothing has nothing the reader has to act on.
        "notes": [
            "Temperature from %s C to %s C, %s W put in, over %d elements"
            % (support.figures(coldest, 4), support.figures(hottest, 4), support.figures(put_in, 4), mesh.element_count)
        ]
        + notes,
    }


def _result(kept, points, cells, fields, hottest, at, request, notes):
    """What this run worked out, into its record: every array of Elmer's result file, per node - the temperature, in C.

    With the temperature it was judged against, where 'max_temperature' says
    one. The temperature is what a picture shows unless it is asked for
    another: what this package drew.
    """
    result = elmer.result_of(kept, points, cells)
    elmer.put_arrays(result, notes, fields)
    limit = request.get("max_temperature")
    if limit is not None and math.isfinite(float(limit)) and math.isfinite(hottest):
        result.limit(
            "temperature",
            threshold=float(limit),
            peak=hottest,
            unit="C",
            quantity="temperature",
            name="temperature allowed",
            at=at,
        )
    if elmer.holds(result, "temperature"):
        result.default("temperature")


def _measurements(hottest, coldest):
    """The numbers of a run, by the names PartCAD reads them under ('partcad.cae.MEASUREMENTS').

    Both in degrees Celsius, which is what the solution is in already: the
    input file states every temperature in Celsius, and nothing in it depends on
    where the scale's zero is (see '_sif'), so there is no kelvin to convert.
    """
    return {"peak_temperature": float(hottest), "min_temperature": float(coldest)}


def _verdict(hottest, request, at=None):
    """What the temperatures mean, as findings: a part hotter than `max_temperature`, when that is set.

    PartCAD's own verdict ('cae_support.temperature'), which says what this
    package always said, word for word, with the numbers that decided it and
    where the hottest point is. The finding names the threshold that decided
    it, as `limit`: a part that states a `validation:` has replaced it with a
    limit of its own, and PartCAD does not fail it over this one. A hottest
    temperature that is not a finite number cannot be judged, and is an error
    of its own.
    """
    found = support.temperature(hottest, request.get("max_temperature"), at=at)
    return [found] if found is not None else []


def _sif(request, boundaries, held, held_records, heated, heated_records, cooled, cooled_records):
    """HeatSolve, the conductivity, and a condition per group.

    Temperatures stay in Celsius: conduction and convection are linear in the
    temperature, so the scale's zero does not matter -- only radiation would
    need kelvin, and nothing here radiates. Elmer works in whatever unit it is
    handed, so the temperature field it writes back is in Celsius too, which is
    the unit PartCAD measures in: a part held at 20 C comes back at 20, not at
    293.15.
    """
    ambient = float(request.get("ambient_temperature", 20.0))
    sif = (
        elmer.header()
        + """
Equation 1
  Active Solvers(2) = 1 2
End
Solver 1
  Equation = Heat Equation
  Procedure = "HeatSolve" "HeatSolver"
  Variable = Temperature
%s
End
%s
Material 1
  Heat Conductivity = %.10g
  Density = %.10g
End
Body Force 1
End
"""
        % (
            elmer.SIF_LINEAR,
            elmer.result_output(2),
            float(request.get("conductivity", 50.0)),
            float(request.get("density", 7850)),
        )
    )
    number = 1
    for name, record in zip(held, held_records):
        sif += "Boundary Condition %d\n  %s\n  Temperature = %.10g\nEnd\n" % (
            number,
            elmer.targets(boundaries, [name]),
            float(record["temperature"]),
        )
        number += 1
    for name, record in zip(heated, heated_records):
        # A power over the area it goes in through: a flux, into the part.
        flux = float(record["heat"]) / (float(record["area"]) * elmer.M2_PER_MM2)
        sif += "Boundary Condition %d\n  %s\n  Heat Flux BC = True\n  Heat Flux = %.10g\nEnd\n" % (
            number,
            elmer.targets(boundaries, [name]),
            flux,
        )
        number += 1
    for name, record in zip(cooled, cooled_records):
        sif += (
            "Boundary Condition %d\n  %s\n  Heat Flux BC = True\n  Heat Transfer Coefficient = %.10g\n"
            "  External Temperature = %.10g\nEnd\n"
            % (number, elmer.targets(boundaries, [name]), float(record["convection"]), ambient)
        )
        number += 1
    return sif


# Importable as a module by its tests, and executed by PartCAD's meta-wrapper
# under the run name below -- so nothing here runs on import.
if __name__ == "__partcad_export__":
    pass
