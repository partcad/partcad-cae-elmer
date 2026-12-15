#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""Finding Elmer, running it, and reading what it wrote.

Everything the four analysis scripts share that is about Elmer rather than
about the physics: where `ElmerSolver` and `ElmerGrid` are, how a gmsh mesh
becomes an Elmer mesh directory, how a solver input file (`.sif`) is run, and
how its results come back -- the scalars it was asked to save, the eigenvalues
it printed, and the fields it wrote as an ASCII VTU file -- and what a run
leaves in PartCAD's record of it: the files Elmer read and wrote, kept for
`pc cae export`, and every array of that VTU file as values, which PartCAD
colours (`keep`, `put_arrays`).

**Where it is.** `ElmerSolver` and `ElmerGrid` are looked for in the directory
`PARTCAD_ELMER_BIN` names, then in `$ELMER_HOME/bin`, then on `PATH`, then where
the usual installations put them. ElmerSolver finds its own solver modules
through `ELMER_HOME`, so when that is not set it is derived from where the
executable was found -- `<prefix>/bin/ElmerSolver` has its modules under
`<prefix>/share/elmersolver`.
"""

import math
import os
import platform
import re
import shutil
import subprocess

# The meta-wrapper's directory is on 'sys.path' when PartCAD runs a script, and
# 'cae_support' lives there: what every implementation does around its solver.
import cae_support as support  # noqa: E402

BIN_ENV = "PARTCAD_ELMER_BIN"
DIRECTORIES = (
    "/opt/elmer/bin",
    "/usr/local/bin",
    "/usr/bin",
    "/opt/local/bin",
    "C:\\Program Files\\Elmer 9.0-Release\\bin",
)

_found = None


def find_elmer():
    """The paths of ElmerSolver and ElmerGrid, and the environment to run them in."""
    global _found
    if _found is not None:
        return _found

    def executable(directory, name):
        for candidate in (name, name + ".exe"):
            path = os.path.join(directory, candidate)
            if os.path.isfile(path) and os.access(path, os.X_OK):
                return path
        return None

    places = []
    named = os.environ.get(BIN_ENV)
    if named:
        if not os.path.isdir(named):
            raise support.ToolMissing("%s points at something that is not a directory: %s" % (BIN_ENV, named))
        places.append(named)
    if os.environ.get("ELMER_HOME"):
        places.append(os.path.join(os.environ["ELMER_HOME"], "bin"))
    on_path = shutil.which("ElmerSolver")
    if on_path:
        places.append(os.path.dirname(os.path.realpath(on_path)))
    places.extend(DIRECTORIES)

    for directory in places:
        solver = executable(directory, "ElmerSolver")
        grid = executable(directory, "ElmerGrid")
        if solver and grid:
            env = dict(os.environ)
            if not env.get("ELMER_HOME"):
                env["ELMER_HOME"] = os.path.dirname(os.path.dirname(os.path.realpath(solver)))
            _found = (solver, grid, env)
            return _found

    raise support.ToolMissing(
        "Elmer is not available on this %s-%s machine. Two ways to have it: run with a container runtime "
        "available, which gets the image named by 'dockerImage:' in partcad.yaml and carries Elmer -- or "
        "install it here: CSC's packages ('add-apt-repository ppa:elmer-csc-ubuntu/elmer-csc-ppa' and "
        "'apt install elmerfem-csc' on Ubuntu), the Windows installer from elmerfem.org, or a build of "
        "https://github.com/ElmerCSC/elmerfem; then put ElmerSolver and ElmerGrid on PATH, set ELMER_HOME, "
        "or point %s at the directory holding them. Searched: %s"
        % (platform.system(), platform.machine(), BIN_ENV, ", ".join(places))
    )


def run(work, executable, *arguments, log):
    """Run one Elmer program in 'work' and return what it printed, kept as 'log'."""
    _solver, _grid, env = find_elmer()
    path = os.path.join(work, log)
    with open(path, "w") as f:
        completed = subprocess.run([executable, *arguments], cwd=work, stdout=f, stderr=subprocess.STDOUT, env=env)
    text = open(path, errors="replace").read()
    if completed.returncode != 0 or "ERROR::" in text:
        errors = [line for line in text.splitlines() if "ERROR" in line]
        tail = "\n".join((errors or text.strip().splitlines())[-15:])
        raise support.ToolFailed(
            "%s failed (exit %d):\n%s" % (os.path.basename(executable), completed.returncode, tail)
        )
    return text


def convert(work, msh):
    """Turn a gmsh mesh into an Elmer mesh directory; return its boundary numbers by name.

    ElmerGrid keeps gmsh's physical groups, numbering them afresh and writing
    the names it was given to 'mesh.names' -- which is the only way to know which
    number a group became.
    """
    _solver, grid, _env = find_elmer()
    run(work, grid, "14", "2", msh, "-autoclean", "-out", "mesh", log=GRID_LOG)
    names = os.path.join(work, "mesh", "mesh.names")
    if not os.path.isfile(names):
        raise support.ToolFailed("ElmerGrid wrote no mesh.names, so no boundary can be found by name")
    text = open(names).read()
    bodies, boundaries = {}, {}
    target = bodies
    for line in text.splitlines():
        if "boundaries" in line:
            target = boundaries
        match = re.match(r"\$\s*(\S+)\s*=\s*(\d+)", line)
        if match:
            target[match.group(1)] = int(match.group(2))
    return bodies, boundaries


def solve(work, sif):
    """Write a solver input file into 'work', run ElmerSolver on it, return the log."""
    solver, _grid, _env = find_elmer()
    with open(os.path.join(work, SIF), "w") as f:
        f.write(sif)
    return run(work, solver, SIF, log=SOLVER_LOG)


def scalars(work, name="scalars.dat"):
    """The values a SaveScalars solver wrote, in the order it was asked for them."""
    path = os.path.join(work, name)
    if not os.path.isfile(path):
        raise support.ToolFailed("ElmerSolver saved no scalars: the solve did not finish")
    return [float(value) for value in open(path).read().split()]


def eigenvalues(log):
    """The eigenvalues an eigen analysis printed, smallest first.

    Elmer prints them as 'EigenSolve: <n>: <real> <imaginary>' under a line
    saying how many it computed; for an undamped structure they are real and
    are the squares of the angular frequencies. One it prints as no number
    ('NaN', 'Infinity') is read as NaN rather than passed over: passed over, the
    modes after it would be numbered one short, and a mode whose frequency is
    not known would go unsaid.
    """
    values = []
    for match in re.finditer(r"EigenSolve:\s+(\d+):\s+(\S+)\s+(\S+)", log):
        try:
            value = float(match.group(2))
        except ValueError:
            value = float("nan")
        values.append(value if math.isfinite(value) else float("nan"))
    return values


SIF_LINEAR = """
  Linear System Solver = Direct
  Linear System Direct Method = Umfpack
"""

SIF_ITERATIVE = """
  Linear System Solver = Iterative
  Linear System Iterative Method = BiCGStabL
  BiCGStabl Polynomial Degree = 4
  Linear System Preconditioning = ILU1
  Linear System Max Iterations = 5000
  Linear System Convergence Tolerance = 1.0e-10
"""


def result_output(index, boundaries=False):
    """Solver number 'index': one that writes every field, at every node, as an ASCII VTU file.

    ASCII so that it can be read back here with a regular expression rather than
    a VTK library; the bulk elements only, since the surface drawn is worked out
    from them -- unless 'boundaries' asks for the boundary elements too, each
    with the number of the boundary condition it belongs to, which is how an
    analysis finds the nodes one condition holds (see 'read_vtu'). The offset
    Elmer would add to those numbers by default, to keep them apart from the
    bodies', is set to nought so that a boundary element carries its condition's
    number as the input file wrote it; the two are told apart by the kind of
    cell instead.
    """
    if boundaries:
        elements = "  Save Bulk Only = Logical False\n  Save Geometry Ids = Logical True\n  BC Id Offset = Integer 0"
    else:
        elements = "  Save Bulk Only = Logical True\n  Save Geometry Ids = Logical False"
    return """
Solver %d
  Exec Solver = After Simulation
  Equation = ResultOutput
  Procedure = "ResultOutputSolve" "ResultOutputSolver"
  Output File Name = "result"
  Vtu Format = Logical True
  Ascii Output = Logical True
%s
End
""" % (
        index,
        elements,
    )


# --------------------------------------------------------------------------- #
# Reading a VTU file                                                          #
# --------------------------------------------------------------------------- #

# VTK cell type -> how many of a cell's points are corners, for the cells a 3D
# Elmer result is made of: linear and quadratic tetrahedra, hexahedra, prisms.
CORNERS = {10: 4, 24: 4, 12: 8, 25: 8, 13: 6, 26: 6, 14: 5}


def find_vtu(work):
    """The VTU file the result output wrote, wherever this Elmer version put it."""
    found = []
    for directory, _subdirectories, files in os.walk(work):
        found.extend(os.path.join(directory, name) for name in files if name.endswith(".vtu"))
    if not found:
        raise support.ToolFailed("ElmerSolver wrote no result file")
    return sorted(found)[-1]


def _arrays(section):
    """Name -> (components, values) for every ASCII DataArray in a piece of VTU."""
    arrays = {}
    for attributes, body in re.findall(r"<DataArray([^>]*)>(.*?)</DataArray>", section, re.S):
        # Case-insensitively: Elmer spells it 'FORMAT=' on one array of the
        # very file it spells 'format=' everywhere else.
        if 'format="ascii"' not in attributes.lower():
            raise support.ToolFailed("ElmerSolver wrote a binary VTU file; this reads only ASCII ones")
        name = re.search(r'Name="([^"]*)"', attributes)
        components = re.search(r'NumberOfComponents="(\d+)"', attributes)
        arrays[name.group(1) if name else ""] = (int(components.group(1)) if components else 1, body.split())
    return arrays


def _section(text, tag):
    match = re.search(r"<%s[^>]*>(.*?)</%s>" % (tag, tag), text, re.S)
    return match.group(1) if match else ""


def read_vtu(path):
    """An ASCII VTU file as (points, cells by type, point fields, boundary cells by condition).

    'points' is a list of (x, y, z); 'cells' maps a VTK type to the point index
    lists of the cells of that type; 'fields' maps an array name to its values,
    one tuple per point. 'boundaries' maps the number of a boundary condition to
    the point index lists of the boundary cells it applies to, for a file
    written with them (`result_output(boundaries=True)`), and is empty for any
    other: a cell is a boundary cell when it is not one of the volume cells in
    'CORNERS', and the condition it belongs to is its 'GeometryIds'.
    """
    text = open(path, errors="replace").read()
    ((_size, raw),) = _arrays(_section(text, "Points")).values()
    values = [float(value) for value in raw]
    points = [tuple(values[k : k + 3]) for k in range(0, len(values), 3)]

    topology = _arrays(_section(text, "Cells"))
    connectivity = [int(value) for value in topology["connectivity"][1]]
    offsets = [int(value) for value in topology["offsets"][1]]
    types = [int(value) for value in topology["types"][1]]
    ids = [int(value) for value in _arrays(_section(text, "CellData")).get("GeometryIds", (1, []))[1]]
    cells, boundaries = {}, {}
    start = 0
    for number, (end, kind) in enumerate(zip(offsets, types)):
        cells.setdefault(kind, []).append(connectivity[start:end])
        if kind not in CORNERS and number < len(ids):
            boundaries.setdefault(ids[number], []).append(connectivity[start:end])
        start = end

    fields = {}
    for name, (size, raw) in _arrays(_section(text, "PointData")).items():
        numbers = [float(value) for value in raw]
        fields[name] = [tuple(numbers[k : k + size]) for k in range(0, len(numbers), size)]
    return points, cells, fields, boundaries


def surface(points, cells):
    """The outer triangles of the volume cells in a VTU result."""
    triangles = []
    for kind, members in cells.items():
        if kind in CORNERS:
            triangles.extend(support.outer_triangles(members, CORNERS[kind]))
    return triangles


# Square metres per square millimetre, and millimetres per metre: PartCAD's
# geometry is in millimetres, and Elmer is handed SI.
M2_PER_MM2 = 1e-6
MM_PER_M = 1000.0


def magnitude(values):
    """The length of each vector in a field."""
    return [sum(component * component for component in value) ** 0.5 for value in values]


def peak(values):
    """The largest of 'values', or NaN where one of them is not a number.

    Python's 'max' passes a NaN over or hands it back depending on where in the
    list it is, so a solver that answered NaN somewhere would be judged by
    whichever of its other numbers came out largest. A NaN anywhere is an answer
    that cannot be judged, and PartCAD's verdicts say so ('cannot_judge') of a
    peak that is one.
    """
    values = [float(value) for value in values]
    if any(math.isnan(value) for value in values):
        return float("nan")
    return max(values)


def lowest(values):
    """The smallest of 'values', or NaN where one of them is not a number (see 'peak')."""
    values = [float(value) for value in values]
    if any(math.isnan(value) for value in values):
        return float("nan")
    return min(values)


def where(points, values):
    """Where the largest of 'values' is, '[x, y, z]' millimetres in the part's frame - or None where it is not finite.

    'points' are the result's, in metres (see 'read_vtu'); a verdict and a limit
    say where a peak is in the millimetres PartCAD carries geometry in.
    """
    found = peak(values)
    if not values or not math.isfinite(found):
        return None
    at = points[[float(value) for value in values].index(found)]
    return [float(coordinate) * MM_PER_M for coordinate in at]


# --------------------------------------------------------------------------- #
# What every analysis says the same way                                       #
# --------------------------------------------------------------------------- #

# What to do about a port that covers nothing, as this package has always said
# it. The finding is PartCAD's ('cae_support.nothing_covered'), which says the
# rest of the sentence the way this package did, word for word.
NOTHING_COVERED_ADVICE = "Place the port on the face it means, or draw its interface with a sketch that lies on one."


def nothing_covered(record):
    """The finding for a condition whose port covers no surface of the part: PartCAD's, in this package's words."""
    return support.nothing_covered(record, NOTHING_COVERED_ADVICE)


# --------------------------------------------------------------------------- #
# What a run keeps                                                            #
# --------------------------------------------------------------------------- #

# What a run writes in its working directory, by the names every analysis
# gives them: the gmsh mesh ('mesh_part'), the solver input file ('solve'),
# and what ElmerGrid and ElmerSolver printed ('run').
MSH = "part.msh"
SIF = "case.sif"
GRID_LOG = "log.ElmerGrid"
SOLVER_LOG = "log.ElmerSolver"

# What a run keeps of what it wrote, for 'pc cae export -t <type>': each type,
# as the file type's 'keeps:' in 'partcad.yaml' declares it, and the file of it
# in the working directory. Beside these, the type 'vtu' is the result file
# ElmerSolver wrote ('find_vtu'), wherever it put it. One a run did not write is
# not kept, which PartCAD says when it is asked for.
KEPT = (
    ("sif", SIF),
    ("msh", MSH),
    ("log", GRID_LOG),
    ("log", SOLVER_LOG),
)
VTU = "vtu"


def keep(request, work, vtu=None, result=None):
    """Keep what this run of Elmer wrote in PartCAD's record of it - and its result - rather than delete it with 'work'.

    'pc cae export -t sif' then hands out the solver input file byte for byte,
    '-t msh' the mesh, '-t vtu' Elmer's own results ('vtu', the file read), '-t
    log' what ElmerGrid and ElmerSolver printed: for ParaView, for Elmer run
    again by hand, for a report. Copied out of 'work', which goes when the run
    ends. 'result', handed the record, puts what the run worked out into it
    ('record.Result'), which PartCAD colours. The types kept, sorted; none where
    PartCAD asked for no record - run outside it - which a run with a result to
    hand over refuses, since that record is where the result goes.
    """
    kept = support.Record(request)
    if not kept:
        if result is not None:
            raise support.ToolFailed(
                "PartCAD handed this run no record to write its result into: this package needs a PartCAD that "
                "colours a result itself (see 'partcad:' in its partcad.yaml)"
            )
        return []
    for kind, name in KEPT:
        source = os.path.join(work, name)
        if os.path.isfile(source):
            kept.keep(kind, source)
    if vtu is not None and os.path.isfile(vtu):
        kept.keep(VTU, vtu)
    if result is not None:
        result(kept)
    kept.write()
    return sorted(kept.kept)


# --------------------------------------------------------------------------- #
# The result                                                                  #
# --------------------------------------------------------------------------- #
#
# What a run worked out is handed to PartCAD as values - the surface and the
# volume it was solved on, every array of the VTU file node by node with its
# unit, and the limits it was judged against - in the run's record
# ('record.Result', PartCAD's own writer). PartCAD colours it, for whatever
# field, range and step a picture asks for, and writes the model 'pc cae'
# hands back from it: this package draws nothing.

# What each array of Elmer's VTU file is, as a reader thinks of it, by the name
# Elmer gives it (its variable's, in lower case): the name a picture asks for
# it by ('--field'), the unit it is handed over in, what Elmer's SI is
# multiplied by to be in that unit, and what it is, as a legend says it. An
# array not named here is handed over as Elmer wrote it, under its own name.
ARRAYS = {
    "displacement": ("displacement", "mm", MM_PER_M, "displacement"),
    "vonmises": ("von_mises", "MPa", 1e-6, "von Mises stress"),
    "stress": ("stress", "MPa", 1e-6, "stress"),
    # What StressSolve writes when asked to 'Calculate Loads': the force each
    # node needs beyond the body force - the reaction at a held one.
    "displacement loads": ("nodal_force", "N", 1.0, "nodal force (the reaction where held)"),
    # In Celsius, as the input file stated every temperature ('thermal_elmer._sif').
    "temperature": ("temperature", "C", 1.0, "temperature"),
    "velocity": ("velocity", "m/s", 1.0, "velocity"),
    # FlowSolve's pressure is relative: the outlets are left free of any
    # traction, so it is nought there and the inlets' is what drives the flow.
    "pressure": ("pressure", "Pa", 1.0, "static pressure (relative, outlets free at 0 Pa)"),
}

# What a field of so many numbers a node is: one, a vector, or a symmetric
# tensor - six, in the order StressSolve writes a stress (xx, yy, zz, xy, yz,
# xz), which is the result's; or nine, a whole tensor row by row, handed over as the
# six of its symmetric part. An array of any other width is not one a result
# holds, and is left out, and said.
WIDTHS = {1: "scalar", 3: "vector", 6: "tensor", 9: "tensor"}

# An array of an eigen analysis: '<variable> EigenMode<n>', mode 'n' as Elmer
# numbered it.
EIGENMODE = re.compile(r"^(.*?)\s*EigenMode(\d+)$", re.I)


def volume(cells):
    """'(corners, per cell)' of the volume cells of a VTU result, flat - or (None, None) where they are of mixed kinds.

    The volume is what a section through the result is cut from; a result of
    tetrahedra and prisms both is not one a result's cells can be, and is
    handed over as its surface alone.
    """
    kinds = [kind for kind in cells if kind in CORNERS and cells[kind]]
    counts = {CORNERS[kind] for kind in kinds}
    if len(counts) != 1:
        return None, None
    (corners,) = counts
    flat = []
    for kind in kinds:
        for cell in cells[kind]:
            flat.extend(int(cell[k]) for k in range(corners))
    return flat, corners


def result_of(kept, points, cells):
    """The result of this run in its record 'kept': the outside of the VTU's cells, in metres, and their volume."""
    corners_of, corners = volume(cells)
    return kept.result(points, surface(points, cells), cells=corners_of, corners=corners)


def field_name(array):
    """The name a field of Elmer's array 'array' goes by: as 'ARRAYS' says, or its own, made one a field may have."""
    if array in ARRAYS:
        return ARRAYS[array][0]
    name = re.sub(r"[^A-Za-z0-9]+", "_", array).strip("_")
    if not name or not name[0].isalpha():
        name = "elmer_" + name
    return name[:64].rstrip("_")


def put_field(result, notes, name, values, step=0, **said):
    """Put field 'name' into 'result', or leave it out and say why in 'notes' where a value is not a finite number.

    A result is written only of values it can be drawn by: a run that diverged
    somewhere has a finding saying its numbers cannot be trusted, and the field
    is not drawn as if they could. True where it was put.
    """
    bad = sum(1 for value in values if not all(math.isfinite(component) for component in _components(value)))
    if bad:
        notes.append(
            "'%s' is not a finite number at %d of %d nodes%s, so the result is handed over without it"
            % (name, bad, len(values), " in mode %d" % step if step else "")
        )
        return False
    result.field(name, values, step=step, **said)
    return True


def _components(value):
    return value if isinstance(value, (list, tuple)) else (value,)


def put_array(result, notes, array, values, step=0, unit=None, scale=None, quantity=None):
    """Put Elmer's array 'array' into 'result' as a field, in the unit a reader thinks in ('ARRAYS'); True where it was.

    'values' are a tuple of numbers per node, as 'read_vtu' reads them; 'unit',
    'scale' and 'quantity' say otherwise than 'ARRAYS' does. One of a width a
    result does not hold, or under a name a field of this result has already,
    is left out and said.
    """
    name = field_name(array)
    known_unit, known_scale, known_quantity = ARRAYS.get(array, (name, "", 1.0, array))[1:]
    unit = known_unit if unit is None else unit
    scale = known_scale if scale is None else scale
    quantity = (known_quantity if quantity is None else quantity)[:80]
    width = len(values[0]) if values else 0
    kind = WIDTHS.get(width)
    if kind is None:
        notes.append("Elmer's '%s' is %d numbers a node, which a result holds no field of: left out" % (array, width))
        return False
    if any(f["name"] == name and step in f["steps"] for f in result.fields):
        notes.append("Elmer's '%s' is a field '%s' already holds: left out" % (array, name))
        return False
    if width == 1:
        converted = [value[0] * scale for value in values]
    elif width == 9:
        # A whole tensor, row by row: its symmetric part, in the result's order.
        converted = [
            [
                value[0] * scale,
                value[4] * scale,
                value[8] * scale,
                (value[1] + value[3]) * 0.5 * scale,
                (value[5] + value[7]) * 0.5 * scale,
                (value[2] + value[6]) * 0.5 * scale,
            ]
            for value in values
        ]
    else:
        converted = [[component * scale for component in value] for value in values]
    return put_field(result, notes, name, converted, step=step, unit=unit, kind=kind, quantity=quantity)


# The stress StressSolve writes when asked to 'Calculate Stresses': not one
# array of six, but six scalars, one per component, in Pa ('stress_xx' and
# the rest, each with ' EigenMode<n>' after it in an eigen analysis). Put back
# together as one symmetric tensor in the result's order - xx, yy, zz, xy, yz,
# zx ('record.Result.field') - which 'ARRAYS' hands over in MPa.
STRESS_COMPONENTS = ("stress_xx", "stress_yy", "stress_zz", "stress_xy", "stress_yz", "stress_xz")
STRESS_COMPONENT = re.compile(r"^(stress_(?:xx|yy|zz|xy|yz|xz))(\s*EigenMode\d+)?$", re.I)


def tensors(fields, notes=None):
    """'fields' with every complete set of Elmer's six stress components put back together as one 'stress' array.

    A set missing a component is left as Elmer wrote it, and said in 'notes':
    five of the six are no tensor.
    """
    sets = {}
    for array in fields:
        match = STRESS_COMPONENT.match(array)
        if match:
            sets.setdefault(match.group(2) or "", {})[match.group(1).lower()] = array
    combined = dict(fields)
    for suffix, parts in sorted(sets.items()):
        if set(parts) != set(STRESS_COMPONENTS):
            if notes is not None:
                notes.append(
                    "Elmer wrote %d of the six components of the stress%s, which are no tensor: handed over as written"
                    % (len(parts), suffix)
                )
            continue
        columns = [fields[parts[component]] for component in STRESS_COMPONENTS]
        combined["stress" + suffix] = [tuple(column[node][0] for column in columns) for node in range(len(columns[0]))]
        for component in STRESS_COMPONENTS:
            del combined[parts[component]]
    return combined


def put_arrays(result, notes, fields):
    """Put every array of a VTU result into 'result', each a field in a reader's units ('put_array').

    Elmer's six stress components are one field, the stress tensor ('tensors').
    """
    fields = tensors(fields, notes)
    for array in sorted(fields):
        put_array(result, notes, array, fields[array])


def modes_of(fields):
    """The arrays of an eigen analysis: '{variable: {mode as Elmer numbered it: values}}'."""
    modes = {}
    for array, values in tensors(fields).items():
        match = EIGENMODE.match(array)
        if match:
            modes.setdefault(match.group(1).strip(), {})[int(match.group(2))] = values
    return modes


def holds(result, name):
    """Whether 'result' holds a field 'name'."""
    return any(found["name"] == name for found in result.fields)


def mesh_part(request, groups, work, order, rest=None):
    """Mesh the part with gmsh and convert it; return the gmsh mesh and Elmer's numbering.

    The boundary numbers ElmerGrid gave each named group are what a solver input
    file targets, so they come back beside the mesh: '(mesh, boundary ids by name)'.
    """
    msh = os.path.join(work, MSH)
    mesh = support.mesh(
        request, groups, size=float(request.get("mesh_size", 0.05)), order=order, rest=rest, files=[msh]
    )
    _bodies, boundaries = convert(work, msh)
    return mesh, boundaries


def targets(boundaries, names):
    """'Target Boundaries(n) = ...' for the groups 'names', as ElmerGrid numbered them."""
    ids = [boundaries[name] for name in names if name in boundaries]
    return "Target Boundaries(%d) = %s" % (len(ids), " ".join(str(i) for i in ids))


def header():
    """The opening of every solver input file: the mesh, the simulation, the one body."""
    return """
Header
  Mesh DB "." "mesh"
End
Simulation
  Coordinate System = Cartesian 3D
  Simulation Type = Steady State
  Steady State Max Iterations = 1
End
Body 1
  Target Bodies(1) = 1
  Equation = 1
  Material = 1
  Body Force = 1
End
"""
