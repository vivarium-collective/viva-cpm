"""Optional spatial-movie rendering for CPM worlds (needs the ``viz`` extra:
``pip install viva-cpm[viz]``). The core engine never imports this package."""
from .flipbook import Flipbook, capture_frames, cpm_flipbook

__all__ = ["Flipbook", "capture_frames", "cpm_flipbook"]
