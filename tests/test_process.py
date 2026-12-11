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
