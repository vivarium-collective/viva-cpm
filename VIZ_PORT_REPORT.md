# viva_cpm.viz port report

Status: done on branch feat/viz-flipbook (not pushed, no PR).

## TDD
- Red: tests/test_viz_flipbook.py written first; collection failed (no viva_cpm.viz).
- Green: after implementing, 7 viz tests + tests/test_pack.py pass (8 passed).
  Two mid-way fixes were test-side: HTML control assertions use `id="vmb-play"` (the JS always names the id), and seed_block args (see deviations).

## API
- `capture_frames(world, n_steps, *, stride=1, step_fn=None)` -> frames at step 0, every stride, and the final step; frame = {dims, labels, cell_types, step} (pack.py format + step).
- `cpm_flipbook(frames, *, type_names, type_colors, grid_resolution_um, z, title, max_frames, smooth_window, time_label, budget)` -> `Flipbook`; budget loop halves max_frames to a floor of 2 with RuntimeWarning.
- `Flipbook` (`to_html`, `frames`, `labels`, `len`), plus helpers `_type_id_rasters`, `_boundary_segments`, `_mode_raster`, `decimate_indices`, `_fig_to_datauri`.
- Palette: Okabe-Ito indexed by (type code - 1); type 0 transparent. Legend shows only types present.
- Optional extra: `viz = ["matplotlib","numpy","pillow"]`; core deps unchanged; nothing in core imports viva_cpm.viz.

## 3D z-slicing
`_type_id_rasters` reshapes labels to (nz, ny, nx), takes plane z (default nz//2; forced to 0 when nz==1; ValueError if out of range), builds the type raster as cell_types[owner id] with medium = 0. The same z is used for every frame.

## Deviations
- `World.seed_block(cid, x0,y0,z0, x1,y1,z1)` takes end corners (exclusive), not sizes as the brief stated; tests use corners.
- Source frame label default was "time (days)"; here slider prefix is "step: ".
- Source `_flipbook_html` comment mentioned Plotly; reworded so the standalone-HTML test can assert no "plotly".
