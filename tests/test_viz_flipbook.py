"""viva_cpm.viz flipbook: real Worlds, no mocks."""
import base64
import io

import numpy as np
import pytest

pytest.importorskip("PIL")

from viva_cpm import cpm_core
from viva_cpm.viz import Flipbook, capture_frames, cpm_flipbook
from viva_cpm.viz import flipbook as fbm


def _world(dims, cells, temp=10.0):
    """cells: list of (type, (x,y,z), (sx,sy,sz)); seed_block takes end CORNERS (exclusive)."""
    w = cpm_core.World(dims, "noflux", 3, temp)
    w.set_contact(0, 1, 8.0)
    w.set_contact(1, 1, 2.0)
    w.set_contact(0, 2, 8.0)
    w.set_contact(2, 2, 2.0)
    w.set_contact(1, 2, 6.0)
    ids = []
    for t, (x, y, z), (sx, sy, sz) in cells:
        cid = w.add_cell(t, float(sx * sy * sz), 2.0, 2.0 * (sx * sy + sy * sz + sx * sz), 0.5)
        w.seed_block(cid, x, y, z, x + sx, y + sy, z + sz)
        ids.append(cid)
    w.finalize(1)
    return w, ids


def _two_cell_8x8():
    return _world((8, 8, 1), [(1, (1, 1, 0), (2, 2, 1)), (2, (5, 4, 0), (2, 2, 1))])


def test_capture_frames_count_and_keys():
    w, _ = _two_cell_8x8()
    frames = capture_frames(w, 4)
    assert len(frames) == 5  # step 0 + 4
    assert [f["step"] for f in frames] == [0, 1, 2, 3, 4]
    for f in frames:
        assert f["dims"] == [8, 8, 1]
        assert len(f["labels"]) == 64
        assert "cell_types" in f


def test_capture_frames_stride_and_final_and_step_fn():
    w, _ = _two_cell_8x8()
    calls = []
    frames = capture_frames(w, 5, stride=2, step_fn=lambda ww: (calls.append(1), ww.step(1)))
    assert [f["step"] for f in frames] == [0, 2, 4, 5]
    assert len(calls) == 5


def test_type_id_rasters_and_boundaries():
    w, (a, b) = _world((6, 4, 1), [(1, (0, 0, 0), (3, 4, 1)), (2, (3, 0, 0), (3, 4, 1))])
    frame = {"dims": [6, 4, 1], "labels": list(w.snapshot()),
             "cell_types": list(w.cell_types()), "step": 0}
    tr, idr = fbm._type_id_rasters(frame)
    assert tr.shape == idr.shape == (4, 6)
    assert (tr[:, :3] == 1).all() and (tr[:, 3:] == 2).all()
    assert (idr[:, :3] == a).all() and (idr[:, 3:] == b).all()
    segs = fbm._boundary_segments(idr, 1.0)
    assert len(segs) >= 4  # vertical edge between the two cells


def test_z_slice():
    w, _ = _world((6, 6, 3), [(1, (1, 1, 2), (3, 3, 1))])
    frames = capture_frames(w, 0)
    f = frames[0]
    assert fbm._type_id_rasters(f, z=2)[0].max() == 1
    assert fbm._type_id_rasters(f, z=0)[0].max() == 0
    assert fbm._type_id_rasters(f)[0].max() == 0  # default mid-plane z=1
    assert cpm_flipbook(frames, z=2).frames != cpm_flipbook(frames, z=0).frames
    assert len(cpm_flipbook(frames)) == 1


def test_flipbook_standalone_html():
    w, _ = _two_cell_8x8()
    frames = capture_frames(w, 6)
    fb = cpm_flipbook(frames, max_frames=4, type_names={1: "A", 2: "B"})
    assert isinstance(fb, Flipbook)
    assert len(fb) == min(len(frames), 4)
    html = fb.to_html()
    assert '<img id="vmb-img"' in html
    assert "data:image/png;base64," in html
    assert "plotly" not in html.lower()
    assert "http://" not in html and "https://" not in html
    assert "<script src=" not in html
    assert 'id="vmb-play"' in html


def test_single_frame_no_controls():
    w, _ = _two_cell_8x8()
    fb = cpm_flipbook(capture_frames(w, 0))
    assert len(fb) == 1
    html = fb.to_html()
    assert 'id="vmb-play"' not in html and 'type="range"' not in html


def test_budget_forces_decimation():
    w, _ = _two_cell_8x8()
    frames = capture_frames(w, 11)
    full = cpm_flipbook(frames, max_frames=12)
    with pytest.warns(RuntimeWarning):
        small = cpm_flipbook(frames, max_frames=12, budget=1000)
    assert len(full) == 12
    assert len(small) == 2


def test_time_label_drops_step_prefix():
    w, _ = _two_cell_8x8()
    fb = cpm_flipbook(capture_frames(w, 2), time_label=lambda f: f"t={f['step']} h")
    html = fb.to_html()
    assert "step: " not in html and "t=1 h" in html


def test_warns_when_frames_dropped_and_validates_max_frames():
    w, _ = _two_cell_8x8()
    frames = capture_frames(w, 7)
    one = len(cpm_flipbook(frames[:1]).to_html().encode())
    full = len(cpm_flipbook(frames, max_frames=8).to_html().encode())
    with pytest.warns(RuntimeWarning):
        fb = cpm_flipbook(frames, max_frames=8, budget=(one + full) // 2)
    assert 2 <= len(fb) < 8
    with pytest.raises(ValueError):
        cpm_flipbook(frames, max_frames=0)


# ---------------------------------------------------------------- field ----
def _field_frames(vals_per_frame, w=None):
    """Frames over an 8x8 world; field = stripe at x=6 high, rest low (scaled per frame)."""
    w, _ = _two_cell_8x8()
    out = []
    for k, hi in enumerate(vals_per_frame):
        f = capture_frames(w, 0)[0]
        arr = np.zeros((8, 8))
        arr[:, 6] = hi
        f = dict(f, field=arr.ravel().tolist(), step=k)
        out.append(f)
    return out


def _decode(fb, k):
    from PIL import Image
    uri = fb.frames[k].split(",", 1)[1]
    return np.asarray(Image.open(io.BytesIO(base64.b64decode(uri))).convert("RGB")).astype(int)


def test_capture_frames_field_fn_and_backcompat():
    w, _ = _two_cell_8x8()
    frames = capture_frames(w, 2, field_fn=lambda ww: [0.5] * 64)
    assert len(frames) == 3
    for f in frames:
        assert len(f["field"]) == 64
    assert all("field" not in f for f in capture_frames(w, 2))


def test_field_flipbook_draws_heatmap():
    frames = _field_frames([1.0, 1.0])
    fb = cpm_flipbook(frames, field_vmin=0.0, field_vmax=1.0, field_label="cAMP")
    assert isinstance(fb, Flipbook) and len(fb) == 2
    html = fb.to_html()
    assert "plotly" not in html.lower() and "<script src=" not in html
    assert "http://" not in html and "https://" not in html
    img = _decode(fb, 0)
    h, wd = img.shape[:2]
    # Locate the axes by scanning for the field colors: stripe (bright) vs background (dark).
    # Pick a pixel row in the lower-middle of the panel away from cells (cells sit at y 1-2, 4-5).
    row = int(h * 0.74)
    cols = img[row]
    dark = np.where((cols.sum(axis=1) < 120))[0]
    bright = np.where((cols[:, 0] > 200) & (cols[:, 1] > 150))[0]
    assert dark.size > 0 and bright.size > 0, "heatmap did not render both extremes"
    assert not np.array_equal(img[row, dark[0]], img[row, bright[0]])


def test_field_color_scale_stable_across_frames():
    # Frame 0 peaks at 1.0, frame 1 peaks at 0.5. With the global scale, a site holding
    # 0.5 must have the same RGB in both frames; per-frame rescale would not.
    frames = _field_frames([1.0, 0.5])
    # make a common site (x=6) 0.5 only in frame 1; add a x=3 column of 0.5 to both
    for f in frames:
        a = np.asarray(f["field"]).reshape(8, 8)
        a[:, 3] = 0.5
        f["field"] = a.ravel().tolist()
    fb = cpm_flipbook(frames)  # global min/max -> 0..1
    a, b = _decode(fb, 0), _decode(fb, 1)
    assert a.shape == b.shape
    h = a.shape[0]
    row = int(h * 0.74)
    # x=3 column colour: find a pixel in row that is identical in both frames and mid-valued
    diff_cols = np.where((a[row] != b[row]).any(axis=1))[0]
    same_cols = np.where((a[row] == b[row]).all(axis=1))[0]
    assert same_cols.size > 0
    # The stripe (1.0 vs 0.5) must differ between frames; x=3 (0.5) region must not all differ.
    assert diff_cols.size > 0
    # Frame 1's stripe (0.5) must be exactly the colour of frame 0's x=3 column (0.5).
    c_half = b[row, diff_cols[diff_cols.size // 2]]
    assert (a[row][same_cols] == c_half).all(axis=1).any()
    # Explicit scale check: explicit vmin/vmax equals the auto global result.
    fb2 = cpm_flipbook(frames, field_vmin=0.0, field_vmax=1.0)
    assert np.array_equal(_decode(fb2, 0), a) and np.array_equal(_decode(fb2, 1), b)
    # Differing vmax changes rendering (scale is actually applied)
    fb3 = cpm_flipbook(frames, field_vmin=0.0, field_vmax=2.0)
    assert not np.array_equal(_decode(fb3, 0), a)


def test_field_cell_fill_changes_render():
    frames = _field_frames([1.0])
    a = _decode(cpm_flipbook(frames, field_vmin=0, field_vmax=1), 0)
    b = _decode(cpm_flipbook(frames, field_vmin=0, field_vmax=1, field_cell_fill=True), 0)
    assert not np.array_equal(a, b)
