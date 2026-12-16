#
# PartCAD, 2026
#
# Licensed under Apache License, Version 2.0.
#
"""What can be checked about this package, with and without Elmer in the room.

Without it: the VTU reader (ASCII parsing of a file Elmer does not spell
consistently), the eigenvalue reader, the solver input files each analysis
writes, that a machine with no Elmer is told what to do -- and what each
analysis answers with, run against a stand-in for Elmer: its measurements in
PartCAD's units, its summary as a note, a `limit` on every finding one of its
thresholds made and on no other, each finding in the words this package always
used (PartCAD's shared verdicts now), what a run keeps, and the result it hands
PartCAD -- every array of Elmer's result file in a reader's units, the limits
with their peaks, every mode a step with its frequency -- written with
PartCAD's record writer and read back with PartCAD's own reader.

With it -- in this package's image, or on a workstation with Elmer, gmsh and
build123d -- the example cantilever and pipe are solved and compared with their
closed forms: the analyses themselves, end to end.

Run with `pytest` from this directory, beside an installed `partcad` or with
`PARTCAD_WRAPPERS` naming PartCAD's `src/partcad/wrappers` (for the sandbox
helpers the scripts import; see `conftest.py`).
"""

import json
import math
import os

import pytest

from conftest import NO_RECORD, import_needed, needs  # noqa: E402

# The scripts import PartCAD's half of a run as they load: without one, none of
# them can be, and every test here is skipped, with the reason the ones that
# need the record skip with ('conftest.py').
support = pytest.importorskip("cae_support", reason=NO_RECORD)
try:
    # PartCAD's reader of a result. The tests that read one are marked
    # 'record', and skip without it.
    import cae_result
except ImportError:
    cae_result = None

import cfd_elmer  # noqa: E402
import dynamic_elmer  # noqa: E402
import elmer_common as elmer  # noqa: E402
import fea_elmer  # noqa: E402
import thermal_elmer  # noqa: E402

VTU = """<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">
  <UnstructuredGrid>
    <Piece NumberOfPoints="5" NumberOfCells="2">
      <PointData>
        <DataArray type="Float64" Name="temperature" NumberOfComponents="1" format="ascii">
 1 2 3 4 5
        </DataArray>
        <DataArray type="Float64" Name="displacement EigenMode1" NumberOfComponents="3" format="ascii">
 0 0 0  0 0 1  0 0 2  0 0 3  0 0 4
        </DataArray>
      </PointData>
      <Points>
        <DataArray type="Float64" NumberOfComponents="3" format="ascii">
 0 0 0  1 0 0  0 1 0  0 0 1  1 1 1
        </DataArray>
      </Points>
      <Cells>
        <DataArray type="Int32" Name="connectivity" format="ascii">
 0 1 2 3  1 2 3 4
        </DataArray>
        <DataArray type="Int32" Name="offsets" format="ascii">
 4 8
        </DataArray>
        <DataArray type="Int32" Name="types" FORMAT="ascii">
 10 10
        </DataArray>
      </Cells>
    </Piece>
  </UnstructuredGrid>
</VTKFile>
"""


def test_the_vtu_reader_reads_what_elmer_writes(tmp_path):
    path = tmp_path / "result_t0001.vtu"
    path.write_text(VTU)
    assert elmer.find_vtu(str(tmp_path)) == str(path)
    points, cells, fields, conditions = elmer.read_vtu(str(path))
    assert points[4] == (1.0, 1.0, 1.0)
    assert cells == {10: [[0, 1, 2, 3], [1, 2, 3, 4]]}
    assert [value[0] for value in fields["temperature"]] == [1, 2, 3, 4, 5]
    # The shared face of the two tetrahedra is not part of the surface.
    assert len(elmer.surface(points, cells)) == 6
    # Written without its boundary elements: no condition to find any in.
    assert conditions == {}


def test_a_binary_vtu_is_refused_with_a_reason(tmp_path):
    path = tmp_path / "result.vtu"
    path.write_text(VTU.replace('format="ascii"', 'format="appended"'))
    with pytest.raises(support.ToolFailed, match="binary"):
        elmer.read_vtu(str(path))


# The same two tetrahedra written with their boundary elements, as
# 'result_output(boundaries=True)' has Elmer write them: a triangle of condition
# 1 and two of condition 2 after the volume cells, each cell's 'GeometryIds' its
# body's number or its condition's -- the body is 1 too, and what tells the two
# apart is the kind of cell.
VTU_WITH_BOUNDARIES = (
    VTU.replace('NumberOfCells="2"', 'NumberOfCells="5"')
    .replace(" 0 1 2 3  1 2 3 4\n", " 0 1 2 3  1 2 3 4  0 1 2  0 1 3  1 3 4\n")
    .replace(" 4 8\n", " 4 8 11 14 17\n")
    .replace(" 10 10\n", " 10 10 5 5 5\n")
    .replace(
        "      <Points>",
        "      <CellData>\n"
        '        <DataArray type="Int32" Name="GeometryIds" format="ascii">\n'
        " 1 1 1 2 2\n"
        "        </DataArray>\n"
        "      </CellData>\n"
        "      <Points>",
    )
)


def test_the_vtu_reader_finds_each_conditions_boundary_cells(tmp_path):
    path = tmp_path / "result_t0001.vtu"
    path.write_text(VTU_WITH_BOUNDARIES)
    points, cells, _fields, conditions = elmer.read_vtu(str(path))
    assert conditions == {1: [[0, 1, 2]], 2: [[0, 1, 3], [1, 3, 4]]}
    assert cells[10] == [[0, 1, 2, 3], [1, 2, 3, 4]]
    # The boundary triangles are not volume cells, so the surface drawn is the same.
    assert len(elmer.surface(points, cells)) == 6


def test_only_an_output_asked_for_its_boundaries_writes_them():
    plain = elmer.result_output(2)
    assert "Save Bulk Only = Logical True" in plain and "Save Geometry Ids = Logical False" in plain
    bounded = elmer.result_output(2, boundaries=True)
    assert "Save Bulk Only = Logical False" in bounded
    assert "Save Geometry Ids = Logical True" in bounded
    # Each boundary cell under its condition's own number, with no offset.
    assert "BC Id Offset = Integer 0" in bounded


def test_a_mode_s_shape_is_scaled_for_its_largest_displacement_to_be_one():
    shape = [(0, 0, 0), (0, 0, 2), (0, 3, 4)]
    assert dynamic_elmer._scaled_to_one(shape) == [(0, 0, 0), (0, 0, 0.4), (0, 0.6, 0.8)]
    # Nothing moving is what it is, and not a division by nought.
    assert dynamic_elmer._scaled_to_one([(0, 0, 0)]) == [(0, 0, 0)]


def test_a_mode_is_found_by_its_whole_number():
    """Mode 1 is not mode 10 or 11, nor mode 2 mode 12; and an array of no mode is none."""
    fields = {
        "displacement EigenMode10": [(0, 0, 10)],
        "displacement EigenMode11": [(0, 0, 11)],
        "displacement EigenMode1": [(0, 0, 1)],
        "displacement EigenMode12": [(0, 0, 12)],
        "displacement EigenMode2": [(0, 0, 2)],
        "displacement": [(0, 0, 1)],
    }
    modes = elmer.modes_of(fields)
    assert sorted(modes) == ["displacement"]
    assert {number: shape[0][2] for number, shape in modes["displacement"].items()} == {
        1: 1,
        2: 2,
        10: 10,
        11: 11,
        12: 12,
    }


def test_eigenvalues_are_read_from_the_log():
    log = """
 EigenSolve: Computed 3 Eigen Values
 EigenSolve: --------------------------------
 EigenSolve: 1:   2.6109E+07   0.0000E+00
 EigenSolve: 2:   2.6110E+07   0.0000E+00
 EigenSolve: 3:   9.3929E+08   0.0000E+00
"""
    assert elmer.eigenvalues(log) == [2.6109e7, 2.6110e7, 9.3929e8]


def test_a_machine_with_no_elmer_is_told_what_to_install(monkeypatch):
    monkeypatch.setattr(elmer, "_found", None)
    monkeypatch.delenv(elmer.BIN_ENV, raising=False)
    monkeypatch.delenv("ELMER_HOME", raising=False)
    monkeypatch.setattr(elmer.shutil, "which", lambda _name: None)
    monkeypatch.setattr(elmer, "DIRECTORIES", ())
    with pytest.raises(support.ToolMissing) as raised:
        elmer.find_elmer()
    message = str(raised.value)
    assert "dockerImage:" in message
    assert "elmerfem-csc" in message
    assert elmer.BIN_ENV in message


def test_a_load_is_a_traction_along_minus_z():
    sif = fea_elmer._sif(
        {"self_weight": False},
        {"fix0": 1, "load0": 2},
        {"fix0": [4]},
        {"load0": [5]},
        [{"load": 100.0, "area": 100.0}],
    )
    # 100 N over 100 mm^2 is 1 MPa.
    assert "Force 3 = -1000000" in sif
    assert "Displacement 1 = 0" in sif
    assert "Stress Bodyforce 3 = 0\n" in sif


def test_a_load_with_a_direction_is_a_traction_along_it():
    sif = fea_elmer._sif(
        {"self_weight": False},
        {"fix0": 1, "load0": 2},
        {"fix0": [4]},
        {"load0": [5]},
        [{"load": 5.0, "force": [3.0, 0.0, -4.0], "area": 1.0}],
    )
    # 3 N and -4 N over 1 mm^2; nothing along Y, so no Y at all.
    assert "Force 1 = 3000000" in sif and "Force 3 = -4000000" in sif
    assert "Force 2" not in sif


def test_the_part_is_weighed_under_the_gravity_it_states():
    sif = fea_elmer._sif({"density": 1000, "gravity": [0.0, -8.0, -6.0]}, {"fix0": 1}, {"fix0": [4]}, {}, [])
    assert "Stress Bodyforce 1 = 0" in sif
    assert "Stress Bodyforce 2 = -8000" in sif and "Stress Bodyforce 3 = -6000" in sif
    # Its own gravity replaces the default, and nought weighs nothing.
    sif = fea_elmer._sif({"density": 1000, "gravity": [0, 0, 0]}, {"fix0": 1}, {"fix0": [4]}, {}, [])
    assert "Stress Bodyforce 3 = 0" in sif
    sif = fea_elmer._sif({"density": 1000}, {"fix0": 1}, {"fix0": [4]}, {}, [])
    assert "Stress Bodyforce 3 = -9810" in sif


def test_the_fea_file_type_says_it_reads_a_direction_and_a_gravity():
    import yaml

    with open(os.path.join(os.path.dirname(__file__), "partcad.yaml"), encoding="utf-8") as f:
        declared = yaml.safe_load(f)["cae"]["fea"]
    assert sorted(declared["reads"]) == ["force", "gravity"]


def test_heat_is_a_flux_and_convection_meets_the_ambient():
    sif = thermal_elmer._sif(
        {"ambient_temperature": 25.0},
        {"temperature0": 1, "heat0": 2, "convection0": 3},
        {"temperature0": [1]},
        [{"temperature": 20.0}],
        {"heat0": [2]},
        [{"heat": 1.0, "area": 100.0}],
        {"convection0": [3]},
        [{"convection": 10.0}],
    )
    assert "Temperature = 20" in sif
    assert "Heat Flux = 10000" in sif
    assert "Heat Transfer Coefficient = 10" in sif and "External Temperature = 25" in sif


def test_an_inlet_pushes_in():
    sif = cfd_elmer._sif({}, {"inlet0": 1, "outlet0": 2, "walls": 3}, ["inlet0"], [63.66], ["outlet0"], 900.0, 0.1)
    # A traction along the outward normal: pushing in is negative.
    assert "External Pressure = -63.66" in sif
    assert "Noslip Wall BC = True" in sif


@pytest.mark.record
def test_nothing_held_is_said_rather_than_solved():
    for module in (fea_elmer, dynamic_elmer):
        result = module.process("/nonexistent.glb", {"boundary": []})
        assert result["success"] is False and "holds nothing" in result["exception"]
    result = thermal_elmer.process("/nonexistent.glb", {"boundary": [{"heat": 1.0, "faces": [{"index": 0}]}]})
    assert result["success"] is False and "nowhere to go" in result["exception"]


# --------------------------------------------------------------------------- #
# The analyses themselves, where Elmer is                                     #
# --------------------------------------------------------------------------- #


def _elmer_here():
    try:
        elmer.find_elmer()
        return True
    except support.ToolMissing:
        return False


needs_elmer = needs(_elmer_here(), "needs Elmer")


def _cantilever(analysis, tmp_path):
    build123d = import_needed("build123d")
    import_needed("gmsh")
    root = {"port": "root", "location": [[-50, 0, 0], [0, 0, 1], 0]}
    tip = {"port": "tip", "location": [[50, 0, 0], [0, 0, 1], 0]}
    if analysis == "fea":
        boundary = [dict(root, fix=True, load=0.0), dict(tip, fix=False, load=100.0)]
    elif analysis == "dynamic":
        boundary = [dict(root, fix=True)]
    else:
        boundary = [
            dict(root, temperature=20.0, heat=None, convection=None),
            dict(tip, temperature=None, heat=1.0, convection=None),
        ]
    request = {
        "analysis": analysis,
        "wrapped": build123d.Box(100, 10, 10).wrapped,
        "boundary": boundary,
        "youngs_modulus": 2.0e11,
        "poissons_ratio": 0.3,
        "density": 7850,
        "self_weight": False,
        "mesh_size": 0.03,
        "mesh_order": 2,
        "conductivity": 50.0,
        "modes": 2,
        # Where PartCAD has the run keep what it wrote, and its result.
        "record": str(tmp_path / "record"),
    }
    assert support.prepare(request) == []
    return request


def _kept(tmp_path):
    """'(the types the run kept, its result)', as PartCAD reads them from its record."""
    record = tmp_path / "record"
    manifest = json.loads((record / "record.json").read_text())
    return sorted(manifest["kept"]), cae_result.load((record / manifest["result"]).read_bytes())


def _measured(result, label):
    """The number the summary says after 'label' -- which is a note, never a warning."""
    assert result["success"], result.get("exception")
    assert not result.get("warnings")
    return result["notes"][0].split(label)[1].split()[0].rstrip(",")


@needs_elmer
@pytest.mark.record
def test_the_cantilever_deflects_as_a_beam(tmp_path):
    """100 N on a 100x10x10 mm steel bar: PL^3/3EI = 0.2000 mm, and the root holds it with the 100 N."""
    result = fea_elmer.process(str(tmp_path / "c.glb"), _cantilever("fea", tmp_path))
    measured = result["measurements"]
    assert float(_measured(result, "peak displacement")) == pytest.approx(0.2016, rel=0.01)
    assert measured["peak_displacement"] == pytest.approx(0.2016, rel=0.01)
    # Weightless, the fixture holds the bar with exactly what it carries, by
    # equilibrium, whatever the mesh.
    assert measured["reaction"] == pytest.approx(100.0, rel=1e-4)
    # PL/Z = 100 N * 100 mm / (10 * 10^2 / 6) mm^3 = 60 MPa at the root, which
    # the nodal stress reaches within a few percent; and the summary says the same.
    assert measured["peak_von_mises"] == pytest.approx(60.0, rel=0.1)
    assert float(_measured(result, "Peak von Mises stress")) == pytest.approx(measured["peak_von_mises"], rel=1e-3)
    # What it kept, and its result: the peaks it measured, in the units it measured them in.
    kept, loaded = _kept(tmp_path)
    assert kept == ["log", "msh", "sif", "vtu"]
    assert loaded.default["field"] == "von_mises"
    assert max(cae_result.scalars(loaded, "von_mises", 0)) == pytest.approx(measured["peak_von_mises"], rel=1e-5)
    assert max(cae_result.scalars(loaded, "displacement", 0)) == pytest.approx(measured["peak_displacement"], rel=1e-5)
    # With the volume it was solved on: what a section through it is cut from.
    assert loaded.cells is not None and loaded.corners == 4


@needs_elmer
@pytest.mark.record
def test_the_fixtures_hold_the_load_along_it_and_the_weight(tmp_path):
    """The reaction is the vector sum over the held nodes: it balances a load along its own direction plus the weight.

    50 N along (3, 0, -4) at the tip, and the bar's own 0.0785 kg under 9.81
    m/s^2 straight down: the root holds it with the opposite of their sum.
    """
    request = _cantilever("fea", tmp_path)
    request["boundary"][1]["load"] = 50.0
    request["boundary"][1]["force"] = [30.0, 0.0, -40.0]
    request["self_weight"] = True
    request["mesh_size"] = 0.1
    result = fea_elmer.process(str(tmp_path / "c.glb"), request)
    assert result["success"], result.get("exception")
    weight = 7850 * (0.1 * 0.01 * 0.01) * 9.81
    assert result["measurements"]["reaction"] == pytest.approx(math.hypot(30.0, 40.0 + weight), rel=1e-4)


@needs_elmer
@pytest.mark.record
def test_the_cantilever_rings_as_a_beam(tmp_path):
    """The first bending frequency: (1.875^2 / 2 pi L^2) sqrt(EI / rho A) = 815.4 Hz."""
    result = dynamic_elmer.process(str(tmp_path / "c.glb"), _cantilever("dynamic", tmp_path))
    first = float(_measured(result, "Natural frequencies"))
    expected = 1.875104**2 / (2 * math.pi * 0.1**2) * math.sqrt(2.0e11 * 0.01**4 / 12 / (7850 * 1e-4))
    assert first == pytest.approx(expected, rel=0.01)
    measured = result["measurements"]
    # As many as were asked for, lowest first, and the first of them the lowest.
    assert len(measured["frequencies"]) == 2
    assert measured["frequencies"] == sorted(measured["frequencies"])
    assert measured["first_frequency"] == measured["frequencies"][0] == pytest.approx(expected, rel=0.01)
    # Both modes, each a step with its frequency and its shape.
    _kept_types, loaded = _kept(tmp_path)
    assert [step.get("frequency") for step in loaded.steps] == pytest.approx(measured["frequencies"], rel=1e-6)
    assert loaded.step_numbers("displacement") == [1, 2]


@needs_elmer
@pytest.mark.record
def test_the_cantilever_warms_as_a_rod(tmp_path):
    """1 W through a 10x10 mm steel bar 100 mm long: P L / k A = 20 K over the root."""
    result = thermal_elmer.process(str(tmp_path / "c.glb"), _cantilever("thermal", tmp_path))
    assert result["success"], result.get("exception")
    hottest = float(_measured(result, " C to "))
    assert hottest == pytest.approx(40.0, rel=1e-3)
    _kept_types, loaded = _kept(tmp_path)
    assert max(cae_result.scalars(loaded, "temperature", 0)) == pytest.approx(40.0, rel=1e-3)
    # In Celsius, as the root was held: 20 C there, the coldest point, since
    # heat only comes in; 40 C at the tip.
    measured = result["measurements"]
    assert measured["min_temperature"] == pytest.approx(20.0, abs=1e-3)
    assert measured["peak_temperature"] == pytest.approx(40.0, rel=1e-3)
    assert measured["peak_temperature"] >= measured["min_temperature"]


@needs_elmer
@pytest.mark.record
def test_the_pipe_flows_as_hagen_poiseuille(tmp_path):
    """The example's bore of oil, 10x100 mm, driven by 5 mN: Q = F / 8 pi mu L * A = 1.5625 mL/s.

    Coarser than the example's mesh, to be quick, and so a few percent short.
    """
    build123d = import_needed("build123d")
    import_needed("gmsh")
    request = {
        "analysis": "cfd",
        "wrapped": build123d.Cylinder(radius=5, height=100).wrapped,
        "boundary": [
            {"port": "inlet", "location": [[0, 0, -50], [0, 0, 1], 0], "load": 0.005},
            {"port": "outlet", "location": [[0, 0, 50], [0, 0, 1], 0], "load": 0.0, "outlet": True},
        ],
        "density": 900.0,
        "viscosity": 0.1,
        "mesh_size": 0.015,
        "record": str(tmp_path / "record"),
    }
    assert support.prepare(request) == []
    result = cfd_elmer.process(str(tmp_path / "p.glb"), request)
    assert result["success"], result.get("exception")
    assert result["findings"] == [] and not result.get("warnings")
    measured = result["measurements"]
    area = math.pi * 0.005**2
    assert measured["flow_rate"] > 0
    assert measured["flow_rate"] == pytest.approx(1.5625e-6, rel=0.05)
    assert measured["mean_speed"] == pytest.approx(measured["flow_rate"] / area, rel=1e-6)
    # The centreline of a paraboloid runs at twice the mean.
    assert measured["peak_speed"] == pytest.approx(2 * 1.5625e-6 / area, rel=0.05)
    assert measured["reynolds"] == pytest.approx(900.0 * measured["mean_speed"] * 0.01 / 0.1, rel=1e-6)
    # Driven by 0.005 N over the bore, 63.66 Pa, against the outlet's nought:
    # the solution's own static pressures come out within a few percent of it.
    assert measured["pressure_drop"] == pytest.approx(0.005 / area, rel=0.05)
    _kept_types, loaded = _kept(tmp_path)
    assert loaded.default["field"] == "pressure"
    assert max(cae_result.scalars(loaded, "velocity", 0)) == pytest.approx(measured["peak_speed"], rel=1e-5)


# What the stress is held to


def test_the_allowable_is_the_yield_strength_over_the_safety_factor():
    assert fea_elmer._allowable({"yield_strength": 3.0e8, "safety_factor": 2.0}) == pytest.approx(1.5e8)
    assert fea_elmer._allowable({}) == pytest.approx(2.5e8 / 1.5)


@pytest.mark.record
def test_the_allowable_is_named_as_a_legend_says_it():
    assert fea_elmer._allowable_name({}) == "yield strength over a safety factor of 1.5"
    assert fea_elmer._allowable_name({"safety_factor": 1}) == "yield strength"
    assert fea_elmer._allowable_name({"safety_factor": "2.0"}) == "yield strength over a safety factor of 2"


def test_scale_to_allowable_is_no_parameter_and_every_type_has_a_nickname():
    """The range of a picture is the picture's ('pc cae render --range allowable'), not a parameter of the run."""
    import yaml

    config = yaml.safe_load(open(os.path.join(os.path.dirname(__file__), "partcad.yaml")))
    for analysis in ("fea", "dynamic", "thermal", "cfd"):
        assert "scale_to_allowable" not in config["cae"][analysis], analysis
        assert config["cae"][analysis]["nickname"].startswith("Elmer"), analysis
    assert not hasattr(fea_elmer, "_top")


@pytest.mark.record
def test_the_summary_gives_the_peak_as_a_share_of_the_allowable():
    line = fea_elmer._summary(1.0e8, 0.5, 1234, {"yield_strength": 3.0e8, "safety_factor": 1.5})
    assert "50% of the allowable 200 MPa" in line
    assert "1234 elements" in line


@pytest.mark.record
def test_the_summary_writes_its_numbers_as_the_legend_does():
    """'cae_support.figures', as PartCAD's legend writes them: 29130 MPa, not '2.913e+04 MPa' (review K10)."""
    line = fea_elmer._summary(2.9134e10, 0.01234, 10, {"yield_strength": 3.0e10, "safety_factor": 1.5})
    assert line.startswith("Peak von Mises stress 29130 MPa (146% of the allowable 20000 MPa)")
    assert "peak displacement 0.01234 mm" in line


@pytest.mark.record
def test_a_yield_strength_of_nought_is_said_rather_than_divided_by():
    """The summary is said after the solve: a ZeroDivisionError there would lose the run."""
    line = fea_elmer._summary(1.0e8, 0.5, 1234, {"yield_strength": 0})
    assert "not positive" in line


# --------------------------------------------------------------------------- #
# What a part's 'validation:' reads                                           #
# --------------------------------------------------------------------------- #


def test_the_stress_measurements_are_partcads_names_in_partcads_units():
    """N, mm and MPa: the stress leaves the Pa the input file works in, and the reaction is a magnitude."""
    numpy = pytest.importorskip("numpy")
    measured = fea_elmer._measurements(numpy.float64(5.83e7), numpy.float64(0.1655), [3.0, 0.0, -4.0])
    assert measured == {
        "peak_von_mises": pytest.approx(58.3),
        "peak_displacement": pytest.approx(0.1655),
        "reaction": pytest.approx(5.0),
    }
    # Plain floats, which is what PartCAD promises a validation.
    assert all(type(value) is float for value in measured.values())


def test_a_reaction_with_nothing_to_sum_is_left_out_rather_than_nought():
    assert "reaction" not in fea_elmer._measurements(5.83e7, 0.1655, None)


def test_the_input_file_asks_for_the_reactions_and_the_held_nodes():
    sif = fea_elmer._sif({}, {"fix0": 1, "load0": 2}, {"fix0": [4]}, {"load0": [5]}, [{"load": 1.0, "area": 1.0}])
    assert "Calculate Loads = True" in sif
    assert "Save Geometry Ids = Logical True" in sif
    # The fixed condition is condition 1, which is what '_analyse' finds its nodes by.
    assert "Boundary Condition 1\n  Target Boundaries(1) = 1\n  Displacement 1 = 0" in sif


# What StressSolve writes as 'displacement loads' for the two tetrahedra above,
# held at nodes 0, 1 and 2 (condition 1) and pulled at node 3 by (2, 0, -6) N:
# the reaction at a held node, the load at a loaded one, nought at a free one --
# and the reactions balance the load.
LOADS = [(-1.0, 0.5, 1.0), (-0.5, -0.5, 2.0), (-0.5, 0.0, 3.0), (2.0, 0.0, -6.0), (0.0, 0.0, 0.0)]


def test_the_reaction_is_what_the_held_nodes_carry_and_balances_the_load():
    conditions = {1: [[0, 1, 2]], 2: [[3, 4, 1]]}
    assert fea_elmer._reaction(LOADS, conditions, [1]) == pytest.approx([-2.0, 0.0, 6.0])


def test_a_node_two_fixtures_share_is_counted_once():
    """Two fixed ports that meet at an edge both reach its nodes; the force at one is not held twice."""
    conditions = {1: [[0, 1], [1, 2]], 2: [[1, 2]], 3: [[3]]}
    assert fea_elmer._reaction(LOADS, conditions, [1, 2]) == pytest.approx([-2.0, 0.0, 6.0])


def test_a_reaction_with_nothing_to_sum_is_none():
    assert fea_elmer._reaction(None, {1: [[0, 1, 2]]}, [1]) is None
    assert fea_elmer._reaction(LOADS, {}, [1]) is None
    assert fea_elmer._reaction(LOADS, {2: [[3]]}, [1]) is None


@pytest.mark.parametrize(
    "request_, peak_stress, peak_displacement, limit",
    [
        ({"yield_strength": 2.5e8}, 3.0e8, 0.1, "yield_strength"),
        ({"yield_strength": 2.5e8, "safety_factor": 1.5}, 2.0e8, 0.1, "safety_factor"),
        ({"max_displacement": 0.5}, 1.0e6, 0.6, "max_displacement"),
    ],
)
@pytest.mark.record
def test_every_stress_finding_of_a_threshold_names_it(request_, peak_stress, peak_displacement, limit):
    """What lets a part's own 'validation:' replace it: PartCAD does not fail a validated part over a 'limit'."""
    findings = fea_elmer._verdict(peak_stress, peak_displacement, request_)
    assert [finding["limit"] for finding in findings] == [limit]


@pytest.mark.record
def test_a_port_that_covers_nothing_names_no_limit():
    """It says the answer cannot be trusted, which no validation replaces."""
    assert "limit" not in elmer.nothing_covered({"port": "hook"})


def test_the_modes_are_sorted_each_keeping_its_number():
    """Whatever order Elmer numbers them in, mode 1 of the answer is the lowest; a hair under nought is 0 Hz."""
    eigenvalues = [(2 * math.pi * 300.0) ** 2, (2 * math.pi * 100.0) ** 2, -1e-6, (2 * math.pi * 200.0) ** 2]
    numbers, frequencies = dynamic_elmer._ascending(eigenvalues)
    assert numbers == [3, 2, 4, 1]
    assert frequencies == pytest.approx([0.0, 100.0, 200.0, 300.0])


def test_the_frequencies_are_measured_lowest_first():
    measured = dynamic_elmer._measurements([300.0, 100.0, 200.0])
    assert measured == {"first_frequency": 100.0, "frequencies": [100.0, 200.0, 300.0]}
    assert measured["first_frequency"] == measured["frequencies"][0]
    assert dynamic_elmer._measurements([]) == {}


@pytest.mark.record
def test_a_frequency_finding_names_its_limit():
    findings = dynamic_elmer._verdict([90.0, 400.0], {"min_frequency": 100})
    assert [finding["limit"] for finding in findings] == ["min_frequency"]
    assert dynamic_elmer._verdict([150.0], {"min_frequency": 100}) == []
    assert dynamic_elmer._verdict([90.0], {}) == []


def test_the_temperatures_are_measured_in_celsius():
    """As the input file stated them: a part held at 20 C comes back at 20, not at 293.15."""
    measured = thermal_elmer._measurements(40, 20)
    assert measured == {"peak_temperature": 40.0, "min_temperature": 20.0}
    assert all(type(value) is float for value in measured.values())


@pytest.mark.record
def test_a_temperature_finding_names_its_limit():
    findings = thermal_elmer._verdict(90.0, {"max_temperature": 85})
    assert [finding["limit"] for finding in findings] == ["max_temperature"]
    assert thermal_elmer._verdict(80.0, {"max_temperature": 85}) == []


@pytest.mark.record
def test_a_flow_threshold_s_finding_names_it_and_a_doubt_names_none():
    findings = cfd_elmer._verdict(
        "... ERROR:: ... did not converge",
        1.0e-7,
        80.0,
        5000.0,
        {"max_velocity": 50, "min_flow_rate": 1.0e-6},
    )
    assert [finding.get("limit") for finding in findings] == [None, None, "max_velocity", "min_flow_rate"]
    # The first two -- not settled, too fast for a laminar model -- say the
    # numbers cannot be trusted, and so name nothing a validation replaces.
    assert ["limit" in finding for finding in findings] == [False, False, True, True]


# What this package's findings said before it moved onto PartCAD's verdicts,
# word for word: '(severity, message, where, limit)'. The shared ones say the
# same, and carry the numbers that decided each besides - every number in them
# as PartCAD writes one for a person ('cae_support.figures', review K10): a
# safety factor of 1.5, not 1.50.
_AS_IT_WROTE = [
    (
        lambda: fea_elmer._verdict(3.0e8, 0.1, {"yield_strength": 2.5e8}),
        [
            (
                "error",
                "The part yields under this load: peak stress 300 MPa against a yield strength of 250 MPa.",
                "peak von Mises stress",
                "yield_strength",
            )
        ],
    ),
    (
        lambda: fea_elmer._verdict(
            2.0e8, 0.6, {"yield_strength": 2.5e8, "safety_factor": 1.5, "max_displacement": 0.5}
        ),
        [
            (
                "warning",
                "The part does not reach the safety factor of 1.5: peak stress 200 MPa against an allowable 167 MPa.",
                "peak von Mises stress",
                "safety_factor",
            ),
            (
                "warning",
                "The part moves 0.6 mm under this load, past the 0.5 mm it is allowed.",
                "peak displacement",
                "max_displacement",
            ),
        ],
    ),
    (
        lambda: dynamic_elmer._verdict([90.0, 400.0], {"min_frequency": 100}),
        [
            (
                "warning",
                "The part's first natural frequency is 90 Hz, under the 100 Hz it has to stay above: it will resonate "
                "with anything driving it near that.",
                "first natural frequency",
                "min_frequency",
            )
        ],
    ),
    (
        lambda: thermal_elmer._verdict(90.0, {"max_temperature": 85}),
        [("warning", "The part reaches 90 C, past the 85 C it may.", "hottest point", "max_temperature")],
    ),
    (
        lambda: cfd_elmer._verdict(
            "did not converge", 1.0e-7, 80.0, 5000.0, {"max_velocity": 50, "min_flow_rate": 1.0e-6}
        ),
        [
            ("warning", "The flow did not settle: these numbers are not a steady state.", None, None),
            (
                "warning",
                "The flow is likely turbulent (Reynolds number about 5000, past 2300), and this analysis is laminar.",
                None,
                None,
            ),
            ("warning", "The flow reaches 80 m/s, past the 50 m/s it is allowed.", "peak speed", "max_velocity"),
            (
                "warning",
                "The part passes 1e-07 m^3/s, short of the 1e-06 m^3/s it has to.",
                "flow rate",
                "min_flow_rate",
            ),
        ],
    ),
    (
        lambda: [elmer.nothing_covered({"port": "hook"})],
        [
            (
                "warning",
                "The port covers no surface of the part, so the condition on it did nothing. Place the port on "
                "the face it means, or draw its interface with a sketch that lies on one.",
                "hook",
                None,
            )
        ],
    ),
]


@pytest.mark.record
@pytest.mark.parametrize("verdict, written", _AS_IT_WROTE)
def test_partcad_s_verdicts_say_what_this_package_did(verdict, written):
    findings = verdict()
    assert [(f["severity"], f["message"], f.get("where"), f.get("limit")) for f in findings] == written
    # With what each is, which this package did not say.
    assert all(finding["kind"] for finding in findings)


@pytest.mark.record
@pytest.mark.parametrize(
    "verdict",
    [
        lambda: fea_elmer._verdict(float("nan"), 0.1, {"yield_strength": 2.5e8, "safety_factor": 1.5}),
        # As this package judged them, a NaN was *past* its limit, and said so with "nan" in the sentence.
        lambda: dynamic_elmer._verdict([float("nan"), 400.0], {"min_frequency": 100}),
        lambda: thermal_elmer._verdict(float("nan"), {"max_temperature": 85}),
        lambda: cfd_elmer._verdict("", 1.0e-6, float("nan"), 10.0, {"max_velocity": 50}),
    ],
)
def test_a_peak_that_is_not_a_number_cannot_be_judged(verdict):
    """A deliberate change of verdict, made in every package as it moves onto PartCAD's: NaN passed, or was 'past'."""
    findings = verdict()
    assert [f["severity"] for f in findings] == ["error"]
    assert "cannot be judged" in findings[0]["message"]
    # No limit decided it: no validation replaces it.
    assert "limit" not in findings[0]


@pytest.mark.record
def test_the_first_frequency_is_not_known_where_any_is_not_a_number():
    """A mode whose frequency is not a number may be the lowest, so the first frequency cannot be judged."""
    findings = dynamic_elmer._verdict([150.0, float("nan")], {"min_frequency": 100})
    assert [f["severity"] for f in findings] == ["error"]
    # And none found is nothing to judge: the analysis has said so already.
    assert dynamic_elmer._verdict([], {"min_frequency": 100}) == []


def test_the_flow_measurements_leave_out_what_the_run_could_not_work_out():
    numpy = pytest.importorskip("numpy")
    measured = cfd_elmer._measurements(numpy.float64(1.5e-6), 0.04, None, 63.0, None)
    assert measured == {"flow_rate": 1.5e-6, "peak_speed": 0.04, "pressure_drop": 63.0}
    assert all(type(value) is float for value in measured.values())


def test_the_reynolds_number_is_at_a_circle_of_the_outlets_area():
    """The formula every implementation of PartCAD's 'cfd' uses."""
    area = math.pi * 0.005**2
    assert cfd_elmer._reynolds(900.0, 0.1, -0.02, area) == pytest.approx(900.0 * 0.02 * 0.01 / 0.1)
    assert cfd_elmer._reynolds(900.0, 0.1, None, area) is None
    assert cfd_elmer._reynolds(900.0, 0.1, 0.02, 0.0) is None


class _Mesh:
    """What 'cae_support.mesh()' answers with, made by hand."""

    def __init__(self, coordinates, groups, element_count=2):
        self.node_tags = list(range(1, len(coordinates) + 1))
        self.coordinates = coordinates
        self.groups = groups
        self.extent = 1.0
        self.element_count = element_count


def test_a_pressure_is_averaged_over_an_end_by_area():
    """A triangle twice the size counts twice, and one with a corner the solver said nothing of not at all."""
    mesh = _Mesh(
        [(0, 0, 0), (1, 0, 0), (0, 1, 0), (2, 0, 0), (0, 2, 0), (5, 5, 5)],
        {"inlet0": [[1, 2, 3]], "inlet1": [[1, 4, 5]], "inlet2": [[1, 2, 6]]},
    )
    pressure = [10.0, 10.0, 10.0, 40.0, 40.0, None]
    mean = cfd_elmer._mean_over(mesh, ["inlet0", "inlet1", "inlet2"], lambda k: pressure[k])
    # 0.5 m^2 at 10 Pa and 2 m^2 at (10 + 40 + 40) / 3 = 30 Pa.
    assert mean == pytest.approx((0.5 * 10.0 + 2.0 * 30.0) / 2.5)
    assert cfd_elmer._mean_over(mesh, ["inlet2"], lambda k: pressure[k]) is None
    assert cfd_elmer._difference(30.0, 5.0) == 25.0
    assert cfd_elmer._difference(None, 5.0) is None


# Each analysis run against a stand-in for Elmer: the mesh, the solve and the
# result file are made by hand - written into the run's working directory, as
# gmsh, ElmerGrid and ElmerSolver write them - so what an analysis answers with,
# what it keeps and the result it hands over are checked wherever the tests
# run. The result is the two tetrahedra above, with the arrays Elmer writes for
# the analysis: what 'read_vtu' reads, made by '_vtu'.


def _vtu(arrays):
    """The two tetrahedra above with their boundary cells, as Elmer writes them, and 'arrays' as their point data.

    'arrays' maps an array's name, as Elmer spells it, to one tuple of numbers
    per point.
    """
    data = "".join(
        '        <DataArray type="Float64" Name="%s" NumberOfComponents="%d" format="ascii">\n %s\n'
        "        </DataArray>\n"
        % (name, len(values[0]), "  ".join(" ".join(repr(v) for v in value) for value in values))
        for name, values in arrays.items()
    )
    start = VTU_WITH_BOUNDARIES.index("      <PointData>")
    end = VTU_WITH_BOUNDARIES.index("      </PointData>")
    return VTU_WITH_BOUNDARIES[:start] + "      <PointData>\n" + data + VTU_WITH_BOUNDARIES[end:]


# What each analysis's ElmerSolver writes of the two tetrahedra. 'fea': the
# displacement in metres, von Mises and the stress in pascals - the stress as
# StressSolve writes it, six scalars, one per component, never one array of
# six ('samples/fea' is what a real run wrote) - and the nodal forces in
# newtons (see 'LOADS'); held at nodes 0, 1 and 2.
FEA = {
    "displacement": [(0, 0, 0), (0, 0, -1e-4), (0, 0, -2e-4), (0, 0, -3e-4), (1e-4, 0, -4e-4)],
    "vonmises": [(5e7,), (4e7,), (3e7,), (2e7,), (1e7,)],
    "stress_xx": [(1e7 * n,) for n in range(5, 0, -1)],
    "stress_yy": [(2e6,)] * 5,
    "stress_zz": [(0.0,)] * 5,
    "stress_xy": [(3e6,)] * 5,
    "stress_yz": [(0.0,)] * 5,
    "stress_xz": [(1e6,)] * 5,
    "displacement loads": LOADS,
}

# 'dynamic': three modes, numbered as Elmer numbers them, and the variable
# itself, which holds one of them again. Their frequencies are in EIGEN_LOG.
DYNAMIC = {
    "displacement EigenMode1": [(0, 0, 1)] * 5,
    "displacement EigenMode2": [(0, 0, 9), (0, 0, 9), (0, 0, 9), (0, 0, 9), (0, 0, 1)],
    "displacement EigenMode3": [(0, 0, 0), (0, 2, 0), (0, 4, 0), (0, 0, 0), (0, 0, 0)],
    "displacement": [(0, 0, 1)] * 5,
}

# 'thermal': the temperature, in Celsius.
THERMAL = {"temperature": [(1.0,), (2.0,), (3.0,), (4.0,), (5.0,)]}

# 'cfd': the velocity and the pressure.
CFD = {
    "velocity": [(0, 0, 1), (0, 0, 1), (0, 0, 1), (0, 0, 1), (0, 0, 3)],
    "pressure": [(90.0,), (5.0,), (5.0,), (0.0,), (0.0,)],
}

ARRAYS = {fea_elmer: FEA, dynamic_elmer: DYNAMIC, thermal_elmer: THERMAL, cfd_elmer: CFD}

# Three modes, printed highest first: mode 1 of Elmer's numbering is the
# highest, and the lowest is mode 2.
EIGEN_LOG = """
 EigenSolve: Computed 3 Eigen Values
 EigenSolve: 1:   %.6E   0.0000E+00
 EigenSolve: 2:   %.6E   0.0000E+00
 EigenSolve: 3:   %.6E   0.0000E+00
""" % tuple((2 * math.pi * frequency) ** 2 for frequency in (300.0, 100.0, 200.0))


@pytest.fixture
def stand_in(monkeypatch, tmp_path):
    """Elmer, replaced by a hand-made run: 'stand_in(module, request)' runs 'module' on it.

    The mesh and the solve write what gmsh, ElmerGrid and ElmerSolver write into
    the working directory - the mesh, the input file, the logs and the result
    file of the analysis ('ARRAYS', or 'arrays') - and the run keeps them into a
    record in 'tmp_path' - or, with 'keep' false, is handed no record, as a
    PartCAD that makes none hands it none. It answers '(what the analysis
    answered, the record's directory)'.
    """
    monkeypatch.delenv("PARTCAD_ELMER_CASE", raising=False)

    def drawn(*args, **kwargs):
        raise AssertionError("an analysis drew a model of its own: PartCAD colours its result")

    # PartCAD writes the model from the result; this package draws nothing.
    monkeypatch.setattr(support, "write_glb", drawn)

    def run(module, request, arrays=None, log=EIGEN_LOG, keep=True, sample=None):
        if sample is None:
            text = _vtu(arrays or ARRAYS[module])
        else:
            # What a real run wrote ('samples'): its result file and its log.
            text, log = _sample(sample, "result_t0001.vtu"), _sample(sample, "log.ElmerSolver")
        source = tmp_path / "result.vtu"
        source.write_text(text)
        points, cells = elmer.read_vtu(str(source))[:2]
        if sample is None:
            # The inlet is the triangle of nodes 0, 1, 2, the outlet that of 1, 2, 3.
            mesh = _Mesh(points, {"inlet0": [[1, 2, 3]], "outlet0": [[2, 3, 4]]})
        else:
            # The pipe's ends, which the run's mesh grouped: the surface of its
            # result at either end, 10 mm either side of the middle.
            mesh = _Mesh(
                points,
                {"inlet0": _end(points, cells, -0.01), "outlet0": _end(points, cells, 0.01)},
                element_count=sum(len(members) for kind, members in cells.items() if kind in elmer.CORNERS),
            )

        def mesh_part(request, groups, work, order, rest=None):
            with open(os.path.join(work, elmer.MSH), "w") as f:
                f.write("$MeshFormat\n4.1 0 8\n$EndMeshFormat\n")
            with open(os.path.join(work, elmer.GRID_LOG), "w") as f:
                f.write("ElmerGrid: all done\n")
            return mesh, {name: number for number, name in enumerate(groups, start=1)}

        def solve(work, sif):
            with open(os.path.join(work, elmer.SIF), "w") as f:
                f.write(sif)
            with open(os.path.join(work, elmer.SOLVER_LOG), "w") as f:
                f.write(log)
            # Where ElmerSolver puts it: in the mesh's directory.
            os.makedirs(os.path.join(work, "mesh"), exist_ok=True)
            with open(os.path.join(work, "mesh", "result_t0001.vtu"), "w") as f:
                f.write(text)
            return log

        monkeypatch.setattr(elmer, "mesh_part", mesh_part)
        monkeypatch.setattr(elmer, "solve", solve)
        record = tmp_path / "record"
        answer = module.process(str(tmp_path / "part.glb"), dict(request, record=str(record)) if keep else request)
        return answer, record

    return run


def _face(index):
    return {"faces": [{"index": index}], "area": 100.0}


# --------------------------------------------------------------------------- #
# What real runs wrote                                                        #
# --------------------------------------------------------------------------- #
#
# 'samples/<analysis>' is what one run of this package wrote, through 'pc', in
# its image: the result file, the solver's log and its input file, exported
# with 'pc cae export -t vtu|log|sif'. The part is small so that the files are:
# a 20 x 4 x 4 mm steel cantilever, held at one end and pulled down by 100 N
# at the other ('fea'), left to ring ('dynamic', two modes), held at 20 C and
# heated by 1 W ('thermal'); and a light oil (900 kg/m^3, 0.1 Pa s) pushed
# through a 4 mm bore 20 mm long by 5 mN ('cfd'). Each mesh is coarse
# ('mesh_size' 0.5, and 0.35 for the pipe). What 'pc' said of each run is in
# 'REAL', and the stand-in, run on these files, has to say the same.

SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "samples")


def _sample(analysis, name):
    with open(os.path.join(SAMPLES, analysis, name), encoding="utf-8") as f:
        return f.read()


def _end(points, cells, z):
    """The surface triangles of a result with every corner at height 'z', in metres: as node tags, from 1."""
    return [
        [k + 1 for k in triangle]
        for triangle in elmer.surface(points, cells)
        if all(abs(points[k][2] - z) < 1e-9 for k in triangle)
    ]


# What each real run was asked, as PartCAD asks it.
_END = 4.0 * math.pi  # mm^2: a 4 mm bore
REAL_REQUESTS = {
    "fea": {"boundary": [dict(_face(0), fix=True, area=16.0), dict(_face(1), load=100.0, area=16.0)]},
    "dynamic": {"boundary": [dict(_face(0), fix=True, area=16.0)], "modes": 2},
    "thermal": {"boundary": [dict(_face(0), temperature=20.0, area=16.0), dict(_face(1), heat=1.0, area=16.0)]},
    "cfd": {
        "boundary": [
            {"faces": [{"index": 0, "normal": [0, 0, -1]}], "area": _END, "load": 0.005},
            {"faces": [{"index": 1, "normal": [0, 0, 1]}], "area": _END, "outlet": True, "load": 0.0},
        ],
        "density": 900.0,
        "viscosity": 0.1,
    },
}

# What 'pc' said of each, to the digits it said them.
REAL = {
    "fea": "Peak von Mises stress 171.9 MPa (103% of the allowable 167 MPa), peak displacement 0.06363 mm, "
    "over 140 elements",
    "dynamic": "Natural frequencies 8032.7, 8039 Hz, over 140 elements",
    "thermal": "Temperature from 20 C to 45 C, 1 W put in, over 140 elements",
    "cfd": "Flow rate 4.493e-07 m^3/s (0.02696 L/min), mean outlet speed 0.03576 m/s, peak speed 0.1232 m/s, "
    "Reynolds number 1.29, driven by 397.9 Pa, over 198 elements",
}

_REAL_MODULES = {"fea": fea_elmer, "dynamic": dynamic_elmer, "thermal": thermal_elmer, "cfd": cfd_elmer}


# What each analysis is asked: held, loaded, heated, driven.
REQUESTS = {
    fea_elmer: {"boundary": [dict(_face(0), fix=True), dict(_face(1), load=6.0)]},
    dynamic_elmer: {"boundary": [dict(_face(0), fix=True)], "modes": 3},
    thermal_elmer: {"boundary": [dict(_face(0), temperature=1.0), dict(_face(1), heat=1.0)]},
    cfd_elmer: {
        "boundary": [dict(_face(0), load=1.0), dict(_face(1), outlet=True, load=0.0)],
        "density": 1000.0,
        "viscosity": 1.0,
    },
}


def _loaded(record):
    """The result a run wrote into its record, read back as PartCAD reads it ('cae_result.load')."""
    manifest = json.loads((record / "record.json").read_text())
    assert manifest["result"] == "result.glb"
    return cae_result.load((record / "result.glb").read_bytes())


@pytest.mark.record
@pytest.mark.parametrize(
    "module, measured",
    [
        (fea_elmer, {"peak_von_mises": 50.0, "peak_displacement": math.hypot(0.1, 0.4), "reaction": math.hypot(2, 6)}),
        (dynamic_elmer, {"first_frequency": 100.0, "frequencies": [100.0, 200.0, 300.0]}),
        (thermal_elmer, {"peak_temperature": 5.0, "min_temperature": 1.0}),
    ],
)
def test_every_analysis_measures_and_says_its_summary_as_a_note(stand_in, module, measured):
    result, _record = stand_in(module, REQUESTS[module])
    assert result["success"], result.get("exception")
    assert sorted(result["measurements"]) == sorted(measured)
    for name, value in measured.items():
        assert result["measurements"][name] == pytest.approx(value), name
    # The one line said of every run is a note: nothing in it is for the reader to act on.
    assert len(result["notes"]) == 1 and not result.get("warnings")


@pytest.mark.record
def test_the_flow_measurements_are_of_the_outlets_and_the_ends(stand_in):
    result, _record = stand_in(cfd_elmer, REQUESTS[cfd_elmer])
    assert result["success"], result.get("exception")
    measured = result["measurements"]
    assert sorted(measured) == ["flow_rate", "mean_speed", "peak_speed", "pressure_drop", "reynolds"]
    # Through the triangle of nodes 1, 2, 3, whose area vector is (0.5, 0.5, 0.5) m^2, at (0, 0, 1) m/s.
    assert measured["flow_rate"] == pytest.approx(0.5)
    assert measured["mean_speed"] == pytest.approx(0.5 / 100e-6)
    assert measured["peak_speed"] == pytest.approx(3.0)
    assert measured["reynolds"] == pytest.approx(1000.0 * (0.5 / 100e-6) * math.sqrt(4 * 100e-6 / math.pi))
    # (90 + 5 + 5) / 3 over the inlet, less (5 + 5 + 0) / 3 over the outlet.
    assert measured["pressure_drop"] == pytest.approx(30.0)
    assert len(result["notes"]) == 1 and not result.get("warnings")


# --------------------------------------------------------------------------- #
# What a run keeps, and the result it hands PartCAD                           #
# --------------------------------------------------------------------------- #


@pytest.mark.record
@pytest.mark.parametrize("module", [fea_elmer, dynamic_elmer, thermal_elmer, cfd_elmer])
def test_a_run_keeps_what_elmer_read_and_wrote_by_type(stand_in, module):
    """Each file as it was written, copied out of the working directory before it went."""
    result, record = stand_in(module, REQUESTS[module])
    assert result["success"], result.get("exception")
    manifest = json.loads((record / "record.json").read_text())
    assert manifest["kept"] == {
        "sif": ["case.sif"],
        "msh": ["part.msh"],
        "log": ["log.ElmerGrid", "log.ElmerSolver"],
        "vtu": ["result_t0001.vtu"],
    }
    assert (record / "case.sif").read_text().lstrip().startswith("Header")
    assert (record / "log.ElmerSolver").read_text() == EIGEN_LOG
    assert (record / "result_t0001.vtu").read_text() == _vtu(ARRAYS[module])
    # Nothing written at 'path': PartCAD writes the model from the result.
    assert not os.path.exists(os.path.join(os.path.dirname(record), "part.glb"))


def test_what_a_run_keeps_is_what_partcad_yaml_declares():
    """The types an export can ask for are known before anything runs: declared, and the very ones kept."""
    import yaml

    declared = yaml.safe_load(open(os.path.join(os.path.dirname(__file__), "partcad.yaml")))
    kept = sorted({kind for kind, _name in elmer.KEPT} | {elmer.VTU})
    for analysis in ("fea", "dynamic", "thermal", "cfd"):
        assert sorted(declared["cae"][analysis]["keeps"]) == kept, analysis
        for kind, said in declared["cae"][analysis]["keeps"].items():
            assert said["desc"], (analysis, kind)


@pytest.mark.record
def test_without_a_record_nothing_is_kept(tmp_path):
    """Run outside PartCAD with nothing to hand over: the run is as it was."""
    (tmp_path / elmer.SIF).write_text("Header\nEnd\n")
    assert elmer.keep({}, str(tmp_path)) == []


@pytest.mark.record
def test_a_result_is_refused_without_a_record_to_write_it_into(stand_in, tmp_path):
    """A PartCAD that hands no record is one that does not colour a result: the run says it needs a newer one."""
    with pytest.raises(support.ToolFailed, match="no record to write its result into"):
        elmer.keep({}, str(tmp_path), result=lambda kept: None)
    for module in (fea_elmer, dynamic_elmer, thermal_elmer, cfd_elmer):
        answer, _record = stand_in(module, REQUESTS[module], keep=False)
        assert answer["success"] is False
        assert "no record to write its result into" in answer["exception"], module.__name__


def test_partcad_floor_is_one_lower_bound_set_when_partcad_s_change_is_released():
    """The release with what this needs is the one PartCAD's change is merged as, and is set then, as the last step.

    Until then the floor is one a checkout of that change satisfies, and no
    number here pins it: a number in a test is one more place to forget.
    """
    import re

    import yaml

    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "partcad.yaml"), encoding="utf-8") as f:
        text = f.read()
    assert re.fullmatch(r">=\d+\.\d+\.\d+", yaml.safe_load(text)["partcad"])
    said = " ".join(line.lstrip("# ") for line in text[: text.index("\npartcad:")].splitlines()[-8:])
    assert "set when PartCAD's change is released" in " ".join(said.split())


def _vtu_numbers(loaded, name):
    """The numbers of field 'name' as PartCAD writes them in a VTU, in the part's frame: what ParaView reads."""
    vtu = cae_result.vtu_bytes(loaded).decode()
    found = vtu[vtu.index('Name="%s"' % name) :]
    return [float(v) for v in found[found.index(">") + 1 : found.index("</DataArray>")].split()]


@pytest.mark.record
def test_fea_hands_over_every_array_in_mpa_mm_and_newtons(stand_in):
    result, record = stand_in(fea_elmer, dict(REQUESTS[fea_elmer], max_displacement=1.0))
    assert result["success"], result.get("exception")
    loaded = _loaded(record)
    assert not loaded.problems
    assert {name: (f["unit"], f["kind"], f["location"]) for name, f in loaded.fields.items()} == {
        "von_mises": ("MPa", "scalar", "point"),
        "displacement": ("mm", "vector", "point"),
        "stress": ("MPa", "tensor", "point"),
        "nodal_force": ("N", "vector", "point"),
    }
    assert loaded.field("von_mises")["quantity"] == "von Mises stress"
    assert "reaction" in loaded.field("nodal_force")["quantity"]
    assert loaded.default == {"field": "von_mises", "range": "auto"}
    assert cae_result.scalars(loaded, "von_mises", 0) == pytest.approx([50.0, 40.0, 30.0, 20.0, 10.0])
    # The displacement in millimetres, turned back into the part's frame: node 4 moves 0.1 along X, -0.4 along Z.
    assert _vtu_numbers(loaded, "displacement")[12:15] == pytest.approx([0.1, 0.0, -0.4])
    # The tensor in Elmer's order, which is the result's: xx yy zz xy yz xz, in MPa.
    assert _vtu_numbers(loaded, "stress")[:6] == pytest.approx([50.0, 2.0, 0.0, 3.0, 0.0, 1.0])
    assert _vtu_numbers(loaded, "nodal_force")[9:12] == pytest.approx([2.0, 0.0, -6.0])
    # The surface of the two tetrahedra, and the volume it is the outside of: what a section is cut from.
    assert len(loaded.triangles) == 3 * 6
    assert loaded.corners == 4 and list(loaded.cells) == [0, 1, 2, 3, 1, 2, 3, 4]


@pytest.mark.record
def test_fea_s_limits_are_the_allowable_stress_and_the_movement_allowed_with_their_peaks(stand_in):
    request = dict(REQUESTS[fea_elmer], yield_strength=2.5e8, safety_factor=1.5, max_displacement=0.3)
    result, record = stand_in(fea_elmer, request)
    stress, moved = _loaded(record).limits
    assert (stress["field"], stress["unit"], stress["quantity"]) == ("von_mises", "MPa", "von Mises stress")
    assert stress["threshold"] == pytest.approx(2.5e8 / 1.5 / 1e6)
    assert stress["peak"] == pytest.approx(50.0)
    assert stress["name"] == "yield strength over a safety factor of 1.5"
    assert stress["held"] is True
    # Where the peak is: node 0, in millimetres in the part's frame.
    assert stress["at"] == [0.0, 0.0, 0.0]
    assert (moved["field"], moved["unit"], moved["name"]) == ("displacement", "mm", "displacement allowed")
    assert moved["threshold"] == pytest.approx(0.3)
    assert moved["peak"] == pytest.approx(math.hypot(0.1, 0.4))
    assert moved["held"] is False
    assert moved["at"] == [1000.0, 1000.0, 1000.0]
    # The verdict was made of the same numbers, and says where too.
    (finding,) = result["findings"]
    assert finding["limit"] == "max_displacement" and finding["at"] == moved["at"]


@pytest.mark.record
def test_every_mode_is_a_step_with_its_frequency_and_its_shape(stand_in):
    """Lowest first, whatever Elmer numbered them: step 1 is Elmer's mode 2, at 100 Hz."""
    result, record = stand_in(dynamic_elmer, dict(REQUESTS[dynamic_elmer], min_frequency=150))
    assert result["success"], result.get("exception")
    loaded = _loaded(record)
    assert not loaded.problems
    assert loaded.steps == [
        {"step": 1, "mode": 1, "frequency": pytest.approx(100.0)},
        {"step": 2, "mode": 2, "frequency": pytest.approx(200.0)},
        {"step": 3, "mode": 3, "frequency": pytest.approx(300.0)},
    ]
    shape = loaded.field("displacement")
    assert (shape["unit"], shape["kind"]) == ("mm", "vector")
    assert shape["quantity"] == dynamic_elmer.MODE_SHAPE
    assert sorted(shape["steps"]) == [1, 2, 3]
    # Each its own shape, scaled for its largest displacement to be one millimetre.
    assert cae_result.scalars(loaded, "displacement", 1) == pytest.approx([1.0, 1.0, 1.0, 1.0, 1.0 / 9.0])
    assert cae_result.scalars(loaded, "displacement", 2) == pytest.approx([0.0, 0.5, 1.0, 0.0, 0.0])
    assert cae_result.scalars(loaded, "displacement", 3) == pytest.approx([1.0] * 5)
    # What a picture shows unless asked: the lowest mode, as this package drew it; and a mode by its number.
    assert loaded.default == {"field": "displacement", "range": "auto"}
    assert cae_result.choose(loaded)[:2] == ("displacement", 1)
    assert cae_result.describe_step(loaded, 2) == "Mode 2, 200 Hz"
    # A shape PartCAD deforms the part by: a length.
    assert cae_result.displacement_of(loaded, 3)[0]["name"] == "displacement"
    # The lowest frequency allowed, against the first: a limit of the run, not of
    # a field - no colour shows a frequency - and a floor, which this one misses.
    (limit,) = loaded.limits
    assert "field" not in limit
    assert (limit["of"], limit["quantity"], limit["unit"]) == ("run", "first natural frequency", "Hz")
    assert (limit["bound"], limit["threshold"], limit["held"]) == ("lower", 150.0, False)
    assert limit["name"] == "lowest frequency allowed"
    assert limit["peak"] == pytest.approx(100.0)
    # The solver's variable holds one of the modes again: not said, not handed over twice.
    assert result["notes"] == ["Natural frequencies 100, 200, 300 Hz, over 2 elements"]


@pytest.mark.record
def test_the_lowest_frequency_allowed_is_said_as_a_floor_even_where_the_first_is_at_it(stand_in):
    """A first frequency exactly at 'min_frequency' holds it, as a floor - which this package has to say.

    Unsaid, a limit is a ceiling, and a ceiling holds there too: only the bound
    it is written with tells a reader "at least 100 Hz" from "at most 100 Hz".
    """
    # What the package works out of the log's first eigenvalue, to the last bit.
    first = math.sqrt(float("%.6E" % ((2 * math.pi * 100.0) ** 2))) / (2.0 * math.pi)
    result, record = stand_in(dynamic_elmer, dict(REQUESTS[dynamic_elmer], min_frequency=first))
    assert result["success"], result.get("exception")
    (limit,) = _loaded(record).limits
    assert (limit["of"], limit["bound"], limit["held"]) == ("run", "lower", True)
    assert limit["peak"] == limit["threshold"] == first
    assert not result["findings"]


@pytest.mark.record
@pytest.mark.parametrize(
    "module, limits, named",
    [
        # A null limit used to reach PartCAD's verdicts, which take it to mean
        # none: 'yield_strength: null' judged nothing, silently.
        (fea_elmer, {"yield_strength": None}, "'yield_strength' is None, which is not a number"),
        (fea_elmer, {"safety_factor": None}, "'safety_factor' is None, which is not a number"),
        (fea_elmer, {"safety_factor": 0}, "'safety_factor' is 0, which is not a number above 0"),
        (fea_elmer, {"max_displacement": "a little"}, "'max_displacement' is 'a little', which is not a number"),
        (dynamic_elmer, {"min_frequency": "nan"}, "'min_frequency' is 'nan', which is not a number"),
        (thermal_elmer, {"max_temperature": "hot"}, "'max_temperature' is 'hot', which is not a number"),
        (cfd_elmer, {"max_velocity": float("inf")}, "'max_velocity' is inf, which is not a finite number"),
        (cfd_elmer, {"min_flow_rate": True}, "'min_flow_rate' is True, which is not a number"),
    ],
)
def test_a_limit_that_is_no_number_is_refused_before_anything_is_meshed(monkeypatch, module, limits, named):
    """PartCAD's one conversion of a run's limits ('cae_support.numbers'), before the mesh: a sentence, not a pass."""

    def meshed(*args, **kwargs):
        raise AssertionError("meshed a part whose limits were refused")

    monkeypatch.setattr(elmer, "mesh_part", meshed)
    result = module.process("/nonexistent.glb", dict(REQUESTS[module], **limits))
    assert result["success"] is False
    assert result["exception"].startswith(named), result["exception"]


@pytest.mark.record
def test_a_mode_whose_frequency_is_not_a_number_is_left_out_and_said(stand_in):
    log = EIGEN_LOG.replace(EIGEN_LOG.splitlines()[4].split()[2], "NaN")
    result, record = stand_in(dynamic_elmer, REQUESTS[dynamic_elmer], log=log)
    assert result["success"], result.get("exception")
    loaded = _loaded(record)
    # Elmer's mode 3, at 200 Hz, is not a number: what is left is the two that are, and the NaN last.
    assert [step["frequency"] for step in loaded.steps] == pytest.approx([100.0, 300.0])
    assert "Mode 3's frequency is not a finite number" in " ".join(result["notes"])
    # And the first frequency cannot be judged: it may be the one that is not a number.
    assert [f["severity"] for f in result["findings"]] == ["error"]


@pytest.mark.record
def test_thermal_hands_over_the_temperature_in_celsius_with_its_limit(stand_in):
    result, record = stand_in(thermal_elmer, dict(REQUESTS[thermal_elmer], max_temperature=4.5))
    assert result["success"], result.get("exception")
    loaded = _loaded(record)
    field = loaded.field("temperature")
    assert (field["unit"], field["kind"], field["quantity"]) == ("C", "scalar", "temperature")
    assert cae_result.scalars(loaded, "temperature", 0) == pytest.approx([1.0, 2.0, 3.0, 4.0, 5.0])
    assert loaded.default == {"field": "temperature", "range": "auto"}
    (limit,) = loaded.limits
    assert (limit["field"], limit["unit"], limit["name"]) == ("temperature", "C", "temperature allowed")
    assert (limit["threshold"], limit["peak"], limit["held"]) == (4.5, 5.0, False)
    # The hottest point: node 4, at (1, 1, 1) m.
    assert limit["at"] == [1000.0, 1000.0, 1000.0]
    assert [f["limit"] for f in result["findings"]] == ["max_temperature"]


@pytest.mark.record
def test_cfd_hands_over_the_velocity_and_a_relative_pressure_with_their_limits(stand_in):
    request = dict(REQUESTS[cfd_elmer], max_velocity=2.0, min_flow_rate=0.25)
    result, record = stand_in(cfd_elmer, request)
    assert result["success"], result.get("exception")
    loaded = _loaded(record)
    assert {name: (f["unit"], f["kind"]) for name, f in loaded.fields.items()} == {
        "velocity": ("m/s", "vector"),
        "pressure": ("Pa", "scalar"),
    }
    assert "relative" in loaded.field("pressure")["quantity"]
    assert cae_result.scalars(loaded, "pressure", 0) == pytest.approx([90.0, 5.0, 5.0, 0.0, 0.0])
    assert cae_result.scalars(loaded, "velocity", 0) == pytest.approx([1.0, 1.0, 1.0, 1.0, 3.0])
    # The pressure, as this package drew it.
    assert loaded.default == {"field": "pressure", "range": "auto"}
    speed, flow = loaded.limits
    assert (speed["field"], speed["unit"], speed["name"]) == ("velocity", "m/s", "speed allowed")
    assert (speed["threshold"], speed["peak"], speed["held"]) == (2.0, 3.0, False)
    assert speed["at"] == [1000.0, 1000.0, 1000.0]
    # Over every node, where a wall holds the fluid still: never on the surface
    # drawn, and the legend says where it is instead.
    assert speed["where"] == "inside the flow"
    # Of the run, not of a field - no colour shows a flow rate - and a floor,
    # which the flow of 0.5 m^3/s holds.
    assert "field" not in flow
    assert (flow["of"], flow["quantity"], flow["unit"]) == ("run", "flow rate", "m^3/s")
    assert (flow["bound"], flow["threshold"], flow["held"]) == ("lower", 0.25, True)
    assert flow["name"] == "lowest flow rate allowed"
    assert flow["peak"] == pytest.approx(0.5)


@pytest.mark.record
def test_a_field_with_a_value_that_is_not_finite_is_left_out_and_said(stand_in):
    """What a run that diverged at one node reads back: Elmer's NaN there - not drawn, and not judged."""
    arrays = dict(FEA, vonmises=[(5e7,), (float("nan"),), (3e7,), (2e7,), (1e7,)])
    result, record = stand_in(fea_elmer, REQUESTS[fea_elmer], arrays=arrays)
    assert result["success"], result.get("exception")
    loaded = _loaded(record)
    assert "von_mises" not in loaded.fields and "displacement" in loaded.fields
    assert "'von_mises' is not a finite number at 1 of 5 nodes" in " ".join(result["notes"])
    # A peak that is not a number is no limit's peak, and no default is a field the result does not hold.
    assert [limit["field"] for limit in loaded.limits] == []
    assert loaded.default is None
    # And the verdict says it cannot be judged, wherever in the list the NaN was.
    assert [f["severity"] for f in result["findings"]] == ["error"]
    assert "cannot be judged" in result["findings"][0]["message"]


@pytest.mark.record
def test_an_array_this_package_does_not_know_is_handed_over_as_elmer_wrote_it(stand_in):
    arrays = dict(THERMAL, **{"temperature flux": [(0, 0, 1)] * 5, "odd one": [(1, 2)] * 5})
    result, record = stand_in(thermal_elmer, REQUESTS[thermal_elmer], arrays=arrays)
    assert result["success"], result.get("exception")
    loaded = _loaded(record)
    flux = loaded.field("temperature_flux")
    assert (flux["unit"], flux["kind"], flux["quantity"]) == ("", "vector", "temperature flux")
    # Two numbers a node is no field a result holds: left out, and said.
    assert "odd_one" not in loaded.fields
    assert "Elmer's 'odd one' is 2 numbers a node" in " ".join(result["notes"])


def test_a_field_name_is_one_a_picture_can_ask_for():
    assert elmer.field_name("vonmises") == "von_mises"
    assert elmer.field_name("displacement loads") == "nodal_force"
    assert elmer.field_name("temperature flux") == "temperature_flux"
    assert elmer.field_name("1st thing") == "elmer_1st_thing"
    assert elmer.field_name("x" * 70) == "x" * 64


def test_a_peak_with_a_nan_anywhere_is_nan():
    """Python's 'max' answers 2 for [1, nan, 2] and nan for [nan, 1, 2]: neither is a peak to judge."""
    assert math.isnan(elmer.peak([1.0, float("nan"), 2.0]))
    assert math.isnan(elmer.peak([float("nan"), 1.0, 2.0]))
    assert math.isnan(elmer.lowest([1.0, float("nan")]))
    assert elmer.peak([1.0, 3.0, 2.0]) == 3.0 and elmer.lowest([2.0, 1.0]) == 1.0
    assert elmer.where([(0, 0, 0), (0.001, 0, 0)], [1.0, 2.0]) == [1.0, 0.0, 0.0]
    assert elmer.where([(0, 0, 0)], [float("nan")]) is None


def test_a_volume_of_mixed_cells_is_handed_over_as_its_surface():
    assert elmer.volume({10: [[0, 1, 2, 3]], 5: [[0, 1, 2]]}) == ([0, 1, 2, 3], 4)
    assert elmer.volume({24: [list(range(10))]}) == ([0, 1, 2, 3], 4)
    assert elmer.volume({10: [[0, 1, 2, 3]], 13: [[0, 1, 2, 3, 4, 5]]}) == (None, None)


# --------------------------------------------------------------------------- #
# What real runs wrote, read as a run reads it                                #
# --------------------------------------------------------------------------- #


@pytest.mark.record
@pytest.mark.parametrize("analysis", sorted(REAL))
def test_what_a_real_run_wrote_is_read_into_what_pc_said_of_it(stand_in, analysis):
    """Elmer's own files ('samples'), through this package as a run reads them: the very line 'pc' printed."""
    result, record = stand_in(_REAL_MODULES[analysis], REAL_REQUESTS[analysis], sample=analysis)
    assert result["success"], result.get("exception")
    assert result["notes"][0] == REAL[analysis]
    loaded = _loaded(record)
    assert not loaded.problems


@pytest.mark.record
def test_a_real_run_s_stress_is_one_tensor_whose_von_mises_is_elmer_s(stand_in):
    """StressSolve writes the stress as six scalars; they go over as one tensor, in the order its von Mises needs.

    Elmer works its 'vonmises' out of the same six at every node, so a tensor
    put together in another order - a shear where a normal stress belongs - is
    one whose von Mises is not Elmer's.
    """
    result, record = stand_in(fea_elmer, REAL_REQUESTS["fea"], sample="fea")
    assert result["success"], result.get("exception")
    loaded = _loaded(record)
    assert not [name for name in loaded.fields if name.startswith("stress_")]
    stress = loaded.field("stress")
    assert (stress["unit"], stress["kind"]) == ("MPa", "tensor")
    components = _vtu_numbers(loaded, "stress")
    tensors = [components[k : k + 6] for k in range(0, len(components), 6)]
    elmer_s = cae_result.scalars(loaded, "von_mises", 0)
    assert len(tensors) == len(elmer_s) > 100
    ours = [
        math.sqrt(0.5 * ((xx - yy) ** 2 + (yy - zz) ** 2 + (zz - xx) ** 2) + 3.0 * (xy**2 + yz**2 + zx**2))
        for xx, yy, zz, xy, yz, zx in tensors
    ]
    assert ours == pytest.approx(elmer_s, rel=1e-4, abs=1e-3)
    # And the run balances: what the held end carries is the 100 N it was pulled with.
    assert result["measurements"]["reaction"] == pytest.approx(100.0, rel=0.01)


@pytest.mark.record
def test_a_real_run_s_numbers_are_the_closed_forms_where_the_mesh_allows(stand_in):
    """The small runs against their textbook answers: exact for the heat, near for the beam."""
    thermal, _ = stand_in(thermal_elmer, REAL_REQUESTS["thermal"], sample="thermal")
    # 1 W through 20 mm of steel 4 mm square: 1 * 0.02 / (50 * 16e-6) = 25 K.
    assert thermal["measurements"]["peak_temperature"] - thermal["measurements"]["min_temperature"] == pytest.approx(
        25.0, rel=1e-3
    )


def test_five_of_the_six_stress_components_are_no_tensor_and_are_said():
    fields = {name: values for name, values in FEA.items() if name != "stress_xz"}
    notes = []
    combined = elmer.tensors(fields, notes)
    assert "stress" not in combined and "stress_xx" in combined
    assert notes == ["Elmer wrote 5 of the six components of the stress, which are no tensor: handed over as written"]


def test_each_mode_s_six_stress_components_are_one_tensor_of_that_mode():
    fields = {"%s EigenMode2" % name: values for name, values in FEA.items() if name.startswith("stress_")}
    combined = elmer.tensors(fields)
    assert sorted(combined) == ["stress EigenMode2"]
    assert combined["stress EigenMode2"][0] == (5e7, 2e6, 0.0, 3e6, 0.0, 1e6)


def test_every_implementation_says_it_hands_back_its_result_as_values():
    """'result: values': PartCAD colours what it hands back, and takes 'scale_to_allowable' out of its request alone.

    An implementation that does not say so is asked as a package of before was,
    the parameter and all - which is how PartCAD keeps drawing those as they
    drew themselves.
    """
    import yaml

    config = yaml.safe_load(open(os.path.join(os.path.dirname(__file__), "partcad.yaml"), encoding="utf-8"))
    declared = {name: impl.get("result") for name, impl in config["cae"].items() if isinstance(impl, dict)}
    assert declared and set(declared.values()) == {"values"}, declared
