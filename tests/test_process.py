import process_bigraph as pb

from viva_cpm.processes.cpm_process import CPMProcess


SPEC = {
    "potts": {"dims": [24, 24, 1], "boundary": "periodic",
              "neighbor_order": 2, "temperature": 12.0, "seed": 3},
    "cell_types": [{"name": "medium", "id": 0}, {"name": "a", "id": 1}],
    "contact": [{"a": 0, "b": 1, "j": 8.0}, {"a": 1, "b": 1, "j": 2.0}],
    "cells": [{"type": 1, "target_volume": 16, "lambda_volume": 2.0,
               "target_surface": 16, "lambda_surface": 0.0,
               "seed_block": [4, 4, 0, 10, 10, 1]}],
}


def test_process_update_returns_readback():
    core = pb.allocate_core()
    proc = CPMProcess({"spec": SPEC, "mcs_per_update": 5}, core=core)
    out = proc.update({}, 1.0)
    assert "volumes" in out
    assert len(out["volumes"]) == 2
    assert out["volumes"][1] > 0


def test_update_emits_a_2d_type_field_for_movies():
    # A 2-D (ny, nx) raster of the cell TYPE at each lattice site — the spatial
    # field a viewer needs to SEE the lattice (connector fetch_frames/render_movie
    # extract it from the run store; a Visualization Step can render it).
    core = pb.allocate_core()
    proc = CPMProcess({"spec": SPEC, "mcs_per_update": 5}, core=core)
    assert "type_field" in proc.outputs()
    out = proc.update({}, 1.0)
    tf = out["type_field"]
    assert len(tf) == 24 and all(len(row) == 24 for row in tf)  # (ny, nx) = dims[1], dims[0]
    flat = [v for row in tf for v in row]
    assert set(flat) <= {0, 1}  # only medium (0) and the one cell type (1)
    assert 1 in flat  # the cell occupies some sites — a non-empty picture


def test_type_field_omitted_for_3d_lattice():
    spec3d = {**SPEC, "potts": {**SPEC["potts"], "dims": [8, 8, 8]}}
    core = pb.allocate_core()
    proc = CPMProcess({"spec": spec3d, "mcs_per_update": 1}, core=core)
    assert "type_field" not in proc.update({}, 1.0)  # raster is 2-D only


def test_cell_sorting_demo_registers_builds_and_runs():
    # The registered demo composite list_composites discovers, so a fresh
    # "run something with cpm" lands instead of a dead end (§2.4).
    import numpy as np

    import viva_cpm  # noqa: F401 — importing the package registers the generator
    from process_bigraph.composite_generator import _REGISTRY, discover_generators
    from viva_cpm.composites.cell_sorting import cell_sorting_document

    if not _REGISTRY:
        discover_generators()
    assert any("cell_sorting" in k for k in _REGISTRY)

    comp = pb.Composite({"state": cell_sorting_document(j_ld=11.0)}, core=pb.allocate_core())
    comp.run(5)
    tf = np.array(comp.state["type_field"])
    assert tf.shape == (40, 40)                       # the top-level raster the run records
    assert set(tf.flatten().tolist()) <= {0, 1, 2}    # medium + dark + light only
    assert {1, 2} <= set(tf.flatten().tolist())       # both cell types are present


def test_cell_sorting_j_ld_is_a_runtime_parameter():
    # j_ld is a run_simulation override (the differential-adhesion knob): it lands
    # on the dark-light contact entry so a run can mix vs sort.
    from viva_cpm.composites.cell_sorting import _DARK, _LIGHT, cell_sorting_document

    def dark_light_j(doc):
        for c in doc["cpm"]["config"]["spec"]["contact"]:
            if {c["a"], c["b"]} == {_DARK, _LIGHT}:
                return c["j"]

    assert dark_light_j(cell_sorting_document(j_ld=3.0)) == 3.0
    assert dark_light_j(cell_sorting_document(j_ld=20.0)) == 20.0
