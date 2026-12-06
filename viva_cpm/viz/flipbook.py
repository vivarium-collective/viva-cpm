"""Server-rendered image flipbook for CPM spatial playback.

Ported from viva-multicell-blueprint's flipbook renderer (CPM path only). Each
frame is drawn server-side to a PNG (matplotlib Agg: ``imshow`` of the type
raster plus a cell-id edge overlay) and embedded as a base64 ``data:`` URI in a
standalone HTML player (pure JS slider + Play button; no Plotly, no CDN).

Frame format matches :func:`viva_cpm.pack.write_pack`:
``{"dims": [nx, ny, nz], "cell_types": [...], "labels": [...], "step": k}``
where ``labels`` is ``world.snapshot()`` (site index ``x + y*nx + z*nx*ny``,
owner id per site, medium = 0) and ``cell_types`` is indexed by owner id.
"""
from __future__ import annotations

import base64
import io
import json
import warnings

import numpy as np  # noqa: E402
from matplotlib.backends.backend_agg import FigureCanvasAgg  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize, to_rgba  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from PIL import Image  # noqa: E402

MAX_FRAMES = 28          # frames kept after decimation
HTML_CAP = 2_500_000     # workbench per-file inline cap (bytes)
_DPI = 160
_PALETTE_COLORS = 128    # adaptive-palette quantization for compact indexed PNGs

# Okabe-Ito, indexed by (type code - 1); type 0 is medium (transparent).
OKABE_ITO = ["#0072B2", "#E69F00", "#009E73", "#CC79A7",
             "#56B4E9", "#D55E00", "#F0E442", "#999999"]


def decimate_indices(n, max_n=MAX_FRAMES):
    """Evenly sampled indices, always including first and last."""
    if n <= max_n:
        return list(range(n))
    return sorted({int(round(i)) for i in np.linspace(0, n - 1, max_n)})


def _type_color(code, overrides):
    if overrides and code in overrides:
        return overrides[code]
    return OKABE_ITO[(code - 1) % len(OKABE_ITO)]


# --------------------------------------------------------------------------- #
# capture
# --------------------------------------------------------------------------- #
def _frame(world, step, field_fn=None):
    nx, ny, nz = world.dims()
    fr = {"dims": [nx, ny, nz], "labels": list(world.snapshot()),
          "cell_types": list(world.cell_types()), "step": step}
    if field_fn is not None:
        fr["field"] = [float(v) for v in field_fn(world)]
    return fr


def capture_frames(world, n_steps, *, stride=1, step_fn=None, field_fn=None):
    """Step ``world`` ``n_steps`` times, recording a frame at step 0, every
    ``stride`` steps, and the final step. ``step_fn(world)`` replaces the default
    ``world.step(1)`` (e.g. to drive a field + chemotaxis update each step).
    ``field_fn(world)`` -> flat per-site scalars (same ``x + y*nx + z*nx*ny``
    layout and length as ``labels``) is recorded as ``frame["field"]``."""
    stride = max(1, int(stride))
    frames = [_frame(world, 0, field_fn)]
    for k in range(1, n_steps + 1):
        if step_fn is None:
            world.step(1)
        else:
            step_fn(world)
        if k % stride == 0 or k == n_steps:
            frames.append(_frame(world, k, field_fn))
    return frames


# --------------------------------------------------------------------------- #
# rasters
# --------------------------------------------------------------------------- #
def _type_id_rasters(frame, z=None):
    """(type_raster, id_raster), both ``(ny, nx)``, for plane ``z`` of a frame
    (default mid-plane ``nz // 2``; ignored when ``nz == 1``)."""
    nx, ny, nz = frame["dims"]
    if nz == 1:
        z = 0
    elif z is None:
        z = nz // 2
    if not 0 <= z < nz:
        raise ValueError(f"z={z} out of range for nz={nz}")
    ids = np.asarray(frame["labels"], dtype=np.int64).reshape(nz, ny, nx)[z]
    type_of = np.asarray(frame["cell_types"], dtype=np.int64)
    if type_of.size == 0:
        type_of = np.zeros(1, dtype=np.int64)
    safe = np.clip(ids, 0, type_of.size - 1)
    types = np.where(ids < type_of.size, type_of[safe], 0)
    types = np.where(ids == 0, 0, types)  # medium
    return types, ids


def _mode_raster(stack, kmax):
    """Per-voxel most-common integer value in ``0..kmax`` across a ``(W, ny, nx)``
    stack (ties toward the lower value)."""
    counts = np.zeros((kmax + 1,) + stack.shape[1:], dtype=np.int32)
    for k in range(kmax + 1):
        counts[k] = (stack == k).sum(axis=0)
    return counts.argmax(axis=0).astype(stack.dtype)


def _field_raster(frame, z=None):
    """``(ny, nx)`` float slice of ``frame["field"]`` for plane ``z``."""
    nx, ny, nz = frame["dims"]
    if nz == 1:
        z = 0
    elif z is None:
        z = nz // 2
    if not 0 <= z < nz:
        raise ValueError(f"z={z} out of range for nz={nz}")
    arr = np.asarray(frame["field"], dtype=float)
    if arr.size != nx * ny * nz:
        raise ValueError(f"field length {arr.size} != nx*ny*nz = {nx * ny * nz}")
    return arr.reshape(nz, ny, nx)[z]


def _rasters(frames, i, z, window):
    """Rasters for frame ``i``, temporally smoothed over +/-``window`` by per-voxel
    mode (``window=0`` -> the single frame)."""
    if window < 1:
        return _type_id_rasters(frames[i], z)
    win = frames[max(0, i - window):min(len(frames), i + window + 1)]
    pairs = [_type_id_rasters(f, z) for f in win]
    tstack = np.stack([p[0] for p in pairs])
    istack = np.stack([p[1] for p in pairs])
    return (_mode_raster(tstack, int(tstack.max())),
            _mode_raster(istack, int(istack.max())))


# --------------------------------------------------------------------------- #
# drawing
# --------------------------------------------------------------------------- #
def _boundary_segments(idr, res):
    """Line segments tracing every cell boundary in a cell-id raster (edges where
    the owner id changes), as ``[(x0,y0),(x1,y1)]`` for a ``LineCollection``."""
    segs = []
    rr, cc = np.nonzero(idr[:, 1:] != idr[:, :-1])
    for r, c in zip(rr.tolist(), cc.tolist()):
        segs.append([((c + 1) * res, r * res), ((c + 1) * res, (r + 1) * res)])
    rr, cc = np.nonzero(idr[1:, :] != idr[:-1, :])
    for r, c in zip(rr.tolist(), cc.tolist()):
        segs.append([(c * res, (r + 1) * res), ((c + 1) * res, (r + 1) * res)])
    return segs


def _draw_voxels(ax, tr, idr, colors, extent, res):
    """Crisp RGBA voxel raster (medium transparent) + per-cell edge outlines."""
    ny, nx = tr.shape
    rgba = np.zeros((ny, nx, 4))
    for code, c in colors.items():
        rgba[tr == code] = to_rgba(c)
    ax.imshow(rgba, origin="lower", extent=extent, interpolation="nearest", zorder=1)
    segs = _boundary_segments(idr, res)
    if segs:
        ax.add_collection(LineCollection(segs, colors="#222222", linewidths=0.35,
                                         alpha=0.5, zorder=2))


def _draw_field(ax, fr, idr, tr, colors, extent, res, norm, cmap, cell_fill):
    """Field heatmap background, optional faint per-type fill, cell outlines on top."""
    ax.imshow(fr, origin="lower", extent=extent, interpolation="nearest",
              cmap=cmap, norm=norm, zorder=1)
    if cell_fill:
        ny, nx = tr.shape
        rgba = np.zeros((ny, nx, 4))
        for code, c in colors.items():
            rgba[tr == code] = to_rgba(c, alpha=0.25)
        ax.imshow(rgba, origin="lower", extent=extent, interpolation="nearest", zorder=2)
    segs = _boundary_segments(idr, res)
    if segs:
        ax.add_collection(LineCollection(segs, colors="#ffffff", linewidths=0.5,
                                         alpha=0.9, zorder=3))


# --------------------------------------------------------------------------- #
# Flipbook + HTML
# --------------------------------------------------------------------------- #
class Flipbook:
    """A sequence of server-rendered PNG frames with a standalone HTML player.
    ``frames`` is the list of ``data:`` URIs, ``labels`` the per-frame slider text."""

    def __init__(self, frames, labels, title, *, slider_prefix="step: "):
        self.frames = list(frames)
        self.labels = list(labels)
        self.title = title
        self.slider_prefix = slider_prefix

    def __len__(self):
        return len(self.frames)

    def to_html(self, include_plotlyjs=None, **_):
        """Standalone HTML flipbook (pure JS; ``include_plotlyjs`` is ignored)."""
        return _flipbook_html(self.frames, self.labels, self.title, self.slider_prefix)

    def to_json(self) -> str:
        return json.dumps({"title": self.title, "labels": self.labels, "frames": self.frames})


def _flipbook_html(frames, labels, title, slider_prefix):
    imgs = ",".join(json.dumps(u) for u in frames)
    labs = ",".join(json.dumps(x) for x in labels)
    n = len(frames)
    # A single frame is a static snapshot: no Play/slider (they'd be dead controls).
    ctl = "" if n < 2 else (
        '<div class="ctl">'
        '<button id="vmb-play" type="button">Play</button>'
        f'<input id="vmb-sl" type="range" min="0" max="{n - 1}" value="0" step="1" aria-label="frame">'
        '<span class="lbl" id="vmb-lbl"></span>'
        '</div>')
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{_esc(title)}</title>
<!-- vmb-flipbook: server-rendered spatial playback -->
<style>
  :root {{ color-scheme: light dark; }}
  body {{ font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;
         margin:12px; color:#1a1a1a; background:#fff; }}
  @media (prefers-color-scheme:dark) {{ body {{ color:#e8e8e8; background:#161616; }} }}
  h3 {{ margin:0 0 8px; font-size:15px; font-weight:600; }}
  #vmb-flipbook {{ max-width:960px; }}
  #vmb-img {{ width:100%; height:auto; display:block; border:1px solid rgba(128,128,128,.3);
             border-radius:4px; background:#fff; }}
  .ctl {{ margin-top:8px; display:flex; gap:10px; align-items:center; }}
  .ctl button {{ padding:4px 14px; border:1px solid rgba(128,128,128,.45);
                 border-radius:4px; background:transparent; color:inherit; cursor:pointer;
                 font-size:13px; }}
  .ctl button:hover {{ background:rgba(128,128,128,.12); }}
  .ctl input[type=range] {{ flex:1; min-width:120px; }}
  .lbl {{ font-variant-numeric:tabular-nums; font-size:12px; opacity:.8; min-width:150px; }}
</style></head><body>
<div id="vmb-flipbook">
  <h3>{_esc(title)}</h3>
  <img id="vmb-img" alt="spatial playback frame">
  {ctl}
</div>
<script>
(function() {{
  var F=[{imgs}], L=[{labs}], PFX={json.dumps(slider_prefix)};
  var img=document.getElementById('vmb-img'), sl=document.getElementById('vmb-sl'),
      lbl=document.getElementById('vmb-lbl'), btn=document.getElementById('vmb-play');
  var i=0, timer=null;
  function show(k) {{ i=((k%F.length)+F.length)%F.length; img.src=F[i]; if(sl)sl.value=i;
    if(lbl)lbl.textContent='frame '+(i+1)+'/'+F.length+'  |  '+PFX+L[i]; }}
  function stop() {{ if(timer){{clearInterval(timer);timer=null;if(btn)btn.textContent='Play';}} }}
  function play() {{ if(F.length<2)return; timer=setInterval(function(){{show(i+1);}},220);
    if(btn)btn.textContent='Pause'; }}
  if(sl) sl.addEventListener('input', function(e){{ stop(); show(+e.target.value); }});
  if(btn) btn.addEventListener('click', function(){{ if(timer)stop(); else play(); }});
  show(0);
}})();
</script></body></html>"""


def _esc(s) -> str:
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def _fig_to_datauri(fig) -> str:
    raw = io.BytesIO()
    # No bbox_inches="tight": a fixed canvas keeps every frame the same pixel size.
    fig.savefig(raw, format="png", dpi=_DPI)
    raw.seek(0)
    img = Image.open(raw).convert("RGB").quantize(
        colors=_PALETTE_COLORS, method=Image.FASTOCTREE, dither=Image.Dither.NONE)
    out = io.BytesIO()
    img.save(out, format="PNG", optimize=True)
    return "data:image/png;base64," + base64.b64encode(out.getvalue()).decode("ascii")


# --------------------------------------------------------------------------- #
# assembly + public entry
# --------------------------------------------------------------------------- #
def _render(frames, *, type_names, type_colors, res, z, title, max_frames,
            smooth_window, time_label, slider_prefix, field_cmap="magma",
            field_vmin=None, field_vmax=None, field_label=None, field_cell_fill=False):
    nx, ny, _ = frames[0]["dims"]
    extent = [0.0, nx * res, 0.0, ny * res]
    idx = decimate_indices(len(frames), max_frames)
    codes = sorted({int(c) for f in frames for c in f["cell_types"]} - {0})
    colors = {c: _type_color(c, type_colors) for c in codes}
    names = type_names or {}

    # Figure + Agg canvas (no pyplot): no global backend or figure registry touched.
    fig = Figure(figsize=(5.8, 5.3), dpi=_DPI)
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(1, 1, 1)
    fig.subplots_adjust(left=0.08, right=0.985, top=0.9, bottom=0.17)
    fig.suptitle(title, fontsize=12, y=0.975)
    time_text = fig.text(0.985, 0.955, "", ha="right", va="top", fontsize=9.5,
                         fontstyle="italic")
    if codes:
        handles = [Patch(facecolor=colors[c], edgecolor="none", label=names.get(c, f"type {c}"))
                   for c in codes]
        fig.legend(handles=handles, loc="lower center", ncol=min(len(codes), 6),
                   frameon=False, fontsize=9, title="Cell type", title_fontsize=9,
                   bbox_to_anchor=(0.5, 0.0))
    norm = None
    if any("field" in f for f in frames):
        # One global color scale across the whole movie (no per-frame rescale).
        allv = np.concatenate([np.asarray(f["field"], dtype=float)
                               for f in frames if "field" in f])
        lo = float(allv.min()) if field_vmin is None else float(field_vmin)
        hi = float(allv.max()) if field_vmax is None else float(field_vmax)
        if hi <= lo:
            hi = lo + 1.0
        norm = Normalize(vmin=lo, vmax=hi)
        fig.subplots_adjust(right=0.85)
        cax = fig.add_axes([0.875, 0.17, 0.025, 0.73])
        cb = fig.colorbar(ScalarMappable(norm=norm, cmap=field_cmap), cax=cax)
        cb.ax.tick_params(labelsize=8)
        if field_label:
            cb.set_label(field_label, fontsize=9)
    uris, labels = [], []
    for i in idx:
        ax.clear()
        tr, idr = _rasters(frames, i, z, smooth_window)
        if norm is not None and "field" in frames[i]:
            _draw_field(ax, _field_raster(frames[i], z), idr, tr, colors, extent, res,
                        norm, field_cmap, field_cell_fill)
        else:
            _draw_voxels(ax, tr, idr, colors, extent, res)
        ax.set_xlim(extent[0], extent[1])
        ax.set_ylim(extent[2], extent[3])
        ax.set_aspect("equal")
        ax.set_xlabel("x (µm)", fontsize=9)
        ax.set_ylabel("y (µm)", fontsize=9)
        ax.tick_params(labelsize=8)
        lab = str(time_label(frames[i]) if time_label else frames[i].get("step", i))
        time_text.set_text(lab)
        uris.append(_fig_to_datauri(fig))
        labels.append(lab)
    return Flipbook(uris, labels, title, slider_prefix=slider_prefix)


def cpm_flipbook(frames, *, type_names=None, type_colors=None, grid_resolution_um=1.0,
                 z=None, title="CPM spatial playback", max_frames=MAX_FRAMES,
                 smooth_window=0, time_label=None, budget=2_450_000,
                 slider_prefix=None, field_cmap="magma", field_vmin=None,
                 field_vmax=None, field_label=None,
                 field_cell_fill=False) -> Flipbook:
    """Assemble ``frames`` (from :func:`capture_frames`) into a :class:`Flipbook`.

    ``z`` picks the slice of a 3D lattice (default mid-plane ``nz // 2``; ignored
    when ``nz == 1``). ``type_colors={code: hex}`` / ``type_names={code: str}``
    override the Okabe-Ito palette / legend labels. ``time_label(frame) -> str``
    sets the per-frame label (default: the frame's ``step``). Frames are
    decimated to ``max_frames``, then halved (floor 2, RuntimeWarning) until the
    HTML is under ``budget`` bytes, warning (RuntimeWarning) whenever frames are
    dropped to fit. ``slider_prefix`` defaults to "step: ", or "" when
    ``time_label`` is given.

    When frames carry a ``"field"`` array (``capture_frames(..., field_fn=...)``)
    it is drawn as a heatmap (``field_cmap``) behind cell edge outlines, with a
    colorbar labelled ``field_label``. The color scale is ``field_vmin`` /
    ``field_vmax`` (default: global min/max over all frames, stable across the
    movie). ``field_cell_fill=True`` adds a faint per-type fill under the
    outlines. Without any field the cell-type voxel render is used unchanged."""
    frames = list(frames)
    if not frames:
        raise ValueError("cpm_flipbook needs at least one frame")
    if max_frames < 1:
        raise ValueError("max_frames must be >= 1")
    if slider_prefix is None:
        slider_prefix = "" if time_label else "step: "
    mf = min(max_frames, len(frames))
    requested = mf
    while True:
        fb = _render(frames, type_names=type_names, type_colors=type_colors,
                     res=float(grid_resolution_um), z=z, title=title, max_frames=mf,
                     smooth_window=smooth_window, time_label=time_label,
                     slider_prefix=slider_prefix, field_cmap=field_cmap,
                     field_vmin=field_vmin, field_vmax=field_vmax,
                     field_label=field_label, field_cell_fill=field_cell_fill)
        size = len(fb.to_html().encode())
        if size < budget:
            if mf < requested:
                warnings.warn(f"CPM flipbook decimated to {mf} of {requested} frames "
                              f"to fit budget {budget} B", RuntimeWarning)
            return fb
        if mf <= 2:
            warnings.warn(f"CPM flipbook still {size} B at 2 frames (budget {budget}); "
                          f"may exceed the inline cap ({HTML_CAP})", RuntimeWarning)
            return fb
        mf = max(2, mf // 2)
