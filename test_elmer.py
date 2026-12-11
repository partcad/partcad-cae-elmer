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
PartCAD's units, its summary as a note, and a `limit` on every finding one of
its thresholds made and on no other.

With it -- in this package's image, or on a workstation with Elmer, gmsh and
build123d -- the example cantilever and pipe are solved and compared with their
closed forms: the analyses themselves, end to end.

Run with `pytest` from this directory, beside an installed `partcad` (for the
sandbox helpers the scripts import; see `conftest.py`).
"""

import math
import os

import pytest

support = pytest.importorskip("cae_support", reason="needs a partcad with wrappers/cae_support.py")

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


def test_the_first_mode_is_scaled_to_one():
    fields = {"displacement EigenMode1": [(0, 0, 0), (0, 0, 2), (0, 0, 4)]}
    assert dynamic_elmer._mode(fields, 1) == [0.0, 0.5, 1.0]


def test_a_mode_is_found_by_its_whole_number():
    """Mode 1 is not mode 10 or 11, nor mode 2 mode 12."""
    fields = {
        "displacement EigenMode10": [(0, 0, 9)],
        "displacement EigenMode11": [(0, 0, 9)],
        "displacement EigenMode1": [(0, 0, 1)],
        "displacement EigenMode12": [(0, 0, 9)],
        "displacement EigenMode2": [(0, 0, 0)],
    }
    assert dynamic_elmer._mode(fields, 1) == [1.0]
    assert dynamic_elmer._mode(fields, 2) == [0.0]
    assert dynamic_elmer._mode(fields, 3) is None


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


needs_elmer = pytest.mark.skipif(not _elmer_here(), reason="needs Elmer")


def _cantilever(analysis):
    build123d = pytest.importorskip("build123d")
    pytest.importorskip("gmsh")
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
    }
    assert support.prepare(request) == []
    return request


def _measured(result, label):
    """The number the summary says after 'label' -- which is a note, never a warning."""
    assert result["success"], result.get("exception")
    assert not result.get("warnings")
    return result["notes"][0].split(label)[1].split()[0].rstrip(",")


@needs_elmer
def test_the_cantilever_deflects_as_a_beam(tmp_path):
    """100 N on a 100x10x10 mm steel bar: PL^3/3EI = 0.2000 mm, and the root holds it with the 100 N."""
    result = fea_elmer.process(str(tmp_path / "c.glb"), _cantilever("fea"))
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


@needs_elmer
def test_the_fixtures_hold_the_load_along_it_and_the_weight(tmp_path):
    """The reaction is the vector sum over the held nodes: it balances a load along its own direction plus the weight.

    50 N along (3, 0, -4) at the tip, and the bar's own 0.0785 kg under 9.81
    m/s^2 straight down: the root holds it with the opposite of their sum.
    """
    request = _cantilever("fea")
    request["boundary"][1]["load"] = 50.0
    request["boundary"][1]["force"] = [30.0, 0.0, -40.0]
    request["self_weight"] = True
    request["mesh_size"] = 0.1
    result = fea_elmer.process(str(tmp_path / "c.glb"), request)
    assert result["success"], result.get("exception")
    weight = 7850 * (0.1 * 0.01 * 0.01) * 9.81
    assert result["measurements"]["reaction"] == pytest.approx(math.hypot(30.0, 40.0 + weight), rel=1e-4)


@needs_elmer
def test_the_cantilever_rings_as_a_beam(tmp_path):
    """The first bending frequency: (1.875^2 / 2 pi L^2) sqrt(EI / rho A) = 815.4 Hz."""
    result = dynamic_elmer.process(str(tmp_path / "c.glb"), _cantilever("dynamic"))
    first = float(_measured(result, "Natural frequencies"))
    expected = 1.875104**2 / (2 * math.pi * 0.1**2) * math.sqrt(2.0e11 * 0.01**4 / 12 / (7850 * 1e-4))
    assert first == pytest.approx(expected, rel=0.01)
    measured = result["measurements"]
    # As many as were asked for, lowest first, and the first of them the lowest.
    assert len(measured["frequencies"]) == 2
    assert measured["frequencies"] == sorted(measured["frequencies"])
    assert measured["first_frequency"] == measured["frequencies"][0] == pytest.approx(expected, rel=0.01)


@needs_elmer
def test_the_cantilever_warms_as_a_rod(tmp_path):
    """1 W through a 10x10 mm steel bar 100 mm long: P L / k A = 20 K over the root."""
    result = thermal_elmer.process(str(tmp_path / "c.glb"), _cantilever("thermal"))
    assert result["success"], result.get("exception")
    hottest = float(_measured(result, " C to "))
    assert hottest == pytest.approx(40.0, rel=1e-3)
    assert os.path.getsize(tmp_path / "c.glb") > 0
    # In Celsius, as the root was held: 20 C there, the coldest point, since
    # heat only comes in; 40 C at the tip.
    measured = result["measurements"]
    assert measured["min_temperature"] == pytest.approx(20.0, abs=1e-3)
    assert measured["peak_temperature"] == pytest.approx(40.0, rel=1e-3)
    assert measured["peak_temperature"] >= measured["min_temperature"]


@needs_elmer
def test_the_pipe_flows_as_hagen_poiseuille(tmp_path):
    """The example's bore of oil, 10x100 mm, driven by 5 mN: Q = F / 8 pi mu L * A = 1.5625 mL/s.

    Coarser than the example's mesh, to be quick, and so a few percent short.
    """
    build123d = pytest.importorskip("build123d")
    pytest.importorskip("gmsh")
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


# What the colours stand for


def test_the_allowable_is_the_yield_strength_over_the_safety_factor():
    assert fea_elmer._allowable({"yield_strength": 3.0e8, "safety_factor": 2.0}) == pytest.approx(1.5e8)
    assert fea_elmer._allowable({}) == pytest.approx(2.5e8 / 1.5)


def test_by_default_the_colours_run_to_the_runs_own_peak():
    """The picture this implementation has always drawn."""
    assert fea_elmer._top({"yield_strength": 5.0e7}) is None
    assert fea_elmer._top({"yield_strength": 5.0e7, "scale_to_allowable": "false"}) is None


@pytest.mark.parametrize("flag", [True, "true", "yes", 1])
def test_scaled_to_the_allowable_the_top_of_the_ramp_is_the_allowable(flag):
    request = {"yield_strength": 5.0e7, "safety_factor": 1.25, "scale_to_allowable": flag}
    assert fea_elmer._top(request) == pytest.approx(4.0e7)


def test_the_scale_is_declared_off_so_the_picture_does_not_change_under_anyone():
    import yaml

    config = yaml.safe_load(open(os.path.join(os.path.dirname(__file__), "partcad.yaml")))
    assert config["cae"]["fea"]["scale_to_allowable"] is False


def test_the_summary_gives_the_peak_as_a_share_of_the_allowable():
    line = fea_elmer._summary(1.0e8, 0.5, 1234, {"yield_strength": 3.0e8, "safety_factor": 1.5})
    assert "50% of the allowable 200 MPa" in line
    assert "1234 elements" in line


def test_a_yield_strength_of_nought_is_said_rather_than_divided_by():
    """The summary is said after the solve: a ZeroDivisionError there would lose the run."""
    line = fea_elmer._summary(1.0e8, 0.5, 1234, {"yield_strength": 0})
    assert "not positive" in line
    # Nothing to scale the colours against: the run's own peak, not one colour.
    assert fea_elmer._top({"yield_strength": 0, "scale_to_allowable": True}) is None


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
def test_every_stress_finding_of_a_threshold_names_it(request_, peak_stress, peak_displacement, limit):
    """What lets a part's own 'validation:' replace it: PartCAD does not fail a validated part over a 'limit'."""
    findings = fea_elmer._verdict(peak_stress, peak_displacement, request_)
    assert [finding["limit"] for finding in findings] == [limit]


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


def test_a_temperature_finding_names_its_limit():
    findings = thermal_elmer._verdict(90.0, {"max_temperature": 85})
    assert [finding["limit"] for finding in findings] == ["max_temperature"]
    assert thermal_elmer._verdict(80.0, {"max_temperature": 85}) == []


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

    def __init__(self, coordinates, groups):
        self.node_tags = list(range(1, len(coordinates) + 1))
        self.coordinates = coordinates
        self.groups = groups
        self.extent = 1.0
        self.element_count = 2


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
# result file are made by hand, so what an analysis answers with is checked
# wherever the tests run. The result is the two tetrahedra above, with
# every field any analysis reads.
RESULT = VTU_WITH_BOUNDARIES.replace(
    "      </PointData>",
    '        <DataArray type="Float64" Name="displacement" NumberOfComponents="3" format="ascii">\n'
    " 0 0 0  0 0 -1e-4  0 0 -2e-4  0 0 -3e-4  0 0 -4e-4\n"
    "        </DataArray>\n"
    '        <DataArray type="Float64" Name="vonmises" NumberOfComponents="1" format="ascii">\n'
    " 5e7 4e7 3e7 2e7 1e7\n"
    "        </DataArray>\n"
    '        <DataArray type="Float64" Name="displacement loads" NumberOfComponents="3" format="ascii">\n'
    + "  ".join(" ".join(str(value) for value in load) for load in LOADS)
    + "\n        </DataArray>\n"
    '        <DataArray type="Float64" Name="displacement EigenMode2" NumberOfComponents="3" format="ascii">\n'
    " 0 0 9  0 0 9  0 0 9  0 0 9  0 0 1\n"
    "        </DataArray>\n"
    '        <DataArray type="Float64" Name="displacement EigenMode3" NumberOfComponents="3" format="ascii">\n'
    " 0 0 1  0 0 1  0 0 1  0 0 1  0 0 1\n"
    "        </DataArray>\n"
    '        <DataArray type="Float64" Name="velocity" NumberOfComponents="3" format="ascii">\n'
    " 0 0 1  0 0 1  0 0 1  0 0 1  0 0 3\n"
    "        </DataArray>\n"
    '        <DataArray type="Float64" Name="pressure" NumberOfComponents="1" format="ascii">\n'
    " 90 5 5 0 0\n"
    "        </DataArray>\n"
    "      </PointData>",
)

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
    """Elmer, replaced by the result above; what each analysis draws is kept in 'drawn'."""
    result = tmp_path / "result_t0001.vtu"
    result.write_text(RESULT)
    points = elmer.read_vtu(str(result))[0]
    drawn = []
    monkeypatch.delenv("PARTCAD_ELMER_CASE", raising=False)
    monkeypatch.setattr(
        elmer,
        "mesh_part",
        lambda request, groups, work, order, rest=None: (
            # The inlet is the triangle of nodes 0, 1, 2, the outlet that of 1, 2, 3.
            _Mesh(points, {"inlet0": [[1, 2, 3]], "outlet0": [[2, 3, 4]]}),
            {name: number for number, name in enumerate(groups, start=1)},
        ),
    )
    monkeypatch.setattr(elmer, "solve", lambda work, sif: EIGEN_LOG)
    monkeypatch.setattr(elmer, "find_vtu", lambda work: str(result))
    monkeypatch.setattr(support, "write_glb", lambda path, points, triangles, values, **kw: drawn.append(values))
    return drawn


def _face(index):
    return {"faces": [{"index": index}], "area": 100.0}


@pytest.mark.parametrize(
    "module, boundary, measured",
    [
        (
            fea_elmer,
            [dict(_face(0), fix=True), dict(_face(1), load=6.0)],
            {"peak_von_mises": 50.0, "peak_displacement": 0.4, "reaction": math.sqrt(2.0**2 + 6.0**2)},
        ),
        (
            dynamic_elmer,
            [dict(_face(0), fix=True)],
            {"first_frequency": 100.0, "frequencies": [100.0, 200.0, 300.0]},
        ),
        (
            thermal_elmer,
            [dict(_face(0), temperature=1.0), dict(_face(1), heat=1.0)],
            {"peak_temperature": 5.0, "min_temperature": 1.0},
        ),
    ],
)
def test_every_analysis_measures_and_says_its_summary_as_a_note(stand_in, tmp_path, module, boundary, measured):
    result = module.process(str(tmp_path / "part.glb"), {"boundary": boundary, "modes": 3})
    assert result["success"], result.get("exception")
    assert sorted(result["measurements"]) == sorted(measured)
    for name, value in measured.items():
        assert result["measurements"][name] == pytest.approx(value), name
    # The one line said of every run is a note: nothing in it is for the reader to act on.
    assert len(result["notes"]) == 1 and not result.get("warnings")


def test_the_mode_drawn_is_the_lowest_whatever_elmer_numbered_it(stand_in, tmp_path):
    result = dynamic_elmer.process(str(tmp_path / "part.glb"), {"boundary": [dict(_face(0), fix=True)], "modes": 3})
    assert result["notes"] == ["Natural frequencies 100, 200, 300 Hz, over 2 elements"]
    # Elmer's mode 2, scaled so the most is 1 -- not its mode 1, which is the highest.
    assert stand_in == [pytest.approx([1.0, 1.0, 1.0, 1.0, 1.0 / 9.0])]


def test_the_flow_measurements_are_of_the_outlets_and_the_ends(stand_in, tmp_path):
    result = cfd_elmer.process(
        str(tmp_path / "part.glb"),
        {
            "boundary": [dict(_face(0), load=1.0), dict(_face(1), outlet=True, load=0.0)],
            "density": 1000.0,
            "viscosity": 1.0,
        },
    )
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
