"""A small, fast, registered cell-sorting demo composite.

So a fresh ``run something with cpm`` lands: ``list_composites`` discovers this
``@composite_generator`` (the decorator side-effect) and ``run_simulation`` runs
it. A single ``CPMProcess`` runs a differential-adhesion Cellular Potts world — a
random mix of DARK and LIGHT cells on MEDIUM, with contact energies set so the two
types sort (dark cells coalesce into a core, light forms the outer monolayer; the
classic Glazier & Graner / Armstrong-Steinberg result). Self-contained (no
viva-cpm-studies): the full-scale studies live there, this is the quick in-engine demo.
"""
from process_bigraph.composite_generator import composite_generator

# Cell types in the CPM world (0 = medium / empty).
_MEDIUM, _DARK, _LIGHT = 0, 1, 2
_NX = 40          # small square lattice — fast
_CELL = 5         # side of each seeded cell
_REGION = (8, 32)  # central region the cells tile


def _cell_sorting_spec(j_ld: float = 11.0, seed: int = 17) -> dict:
    """A load_world spec: a grid of small DARK/LIGHT cells + a differential-adhesion
    contact (J) matrix. Energies follow Glazier & Graner's sorting example — dark-dark
    is cheapest so dark coalesces, and gamma_dM > gamma_lM > gamma_ld > 0 drives a
    dark core under a light monolayer. ``j_ld`` (dark-light contact) tunes sharpness."""
    import random

    rng = random.Random(seed)
    lo, hi = _REGION
    cells = []
    for gy in range(lo, hi, _CELL):
        for gx in range(lo, hi, _CELL):
            t = rng.choice([_DARK, _LIGHT])
            cells.append({
                "type": t,
                "target_volume": float(_CELL * _CELL),
                "lambda_volume": 2.0,
                "target_surface": 0.0,
                "lambda_surface": 0.0,
                "seed_block": [gx, gy, 0, gx + _CELL, gy + _CELL, 1],
            })
    contact = [
        {"a": _MEDIUM, "b": _DARK, "j": 16.0},   # dark-medium
        {"a": _MEDIUM, "b": _LIGHT, "j": 16.0},  # light-medium
        {"a": _DARK, "b": _DARK, "j": 2.0},      # dark-dark (cheap -> dark coalesces)
        {"a": _LIGHT, "b": _LIGHT, "j": 14.0},   # light-light
        {"a": _DARK, "b": _LIGHT, "j": float(j_ld)},  # dark-light (the sorting driver)
    ]
    return {
        "potts": {"dims": [_NX, _NX, 1], "boundary": "noflux",
                  "neighbor_order": 2, "temperature": 10.0, "seed": seed},
        "cells": cells,
        "contact": contact,
    }


def cell_sorting_document(j_ld: float = 11.0) -> dict:
    """The composite document: a CPMProcess on the sorting spec, emitting the 2-D
    type_field raster declared as a top-level store so a run records it per tick
    (fetch_frames / render_movie animate the sort; viva-cpm >= 0.1.4)."""
    return {
        "cpm": {
            "_type": "process",
            "address": "local:!viva_cpm.processes.cpm_process.CPMProcess",
            "config": {"spec": _cell_sorting_spec(j_ld=j_ld), "mcs_per_update": 10},
            "inputs": {"fates": ["fates"]},
            "outputs": {
                "volumes": ["volumes"],
                "types": ["types"],
                "positions": ["positions"],
                "type_field": ["type_field"],
            },
        },
        "fates": {},
        # Declared top-level so the run store (loom trajectory) records it each tick.
        "type_field": [[0.0] * _NX for _ in range(_NX)],
    }


@composite_generator(
    name="cell_sorting",
    description=(
        "Differential-adhesion cell sorting (Cellular Potts, viva-cpm): a random mix of "
        "DARK and LIGHT cells sorts into a dark core under a light monolayer (Glazier & "
        "Graner / Armstrong-Steinberg). A small, fast, runnable demo — run it and animate "
        "the type_field with render_movie. Lower `j_ld` to mix the cells, raise it to sort "
        "more sharply."
    ),
    default_n_steps=40,
    parameters={
        "j_ld": {"type": "number", "default": 11.0,
                 "description": "dark-light contact energy — the differential-adhesion knob "
                                "(higher = sharper sorting; low mixes the cells)"},
    },
)
def cell_sorting(core=None, j_ld=11.0):
    """The cell-sorting demo composite (vary `j_ld` to tune how sharply it sorts)."""
    return cell_sorting_document(j_ld=j_ld)
