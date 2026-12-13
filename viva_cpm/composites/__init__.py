"""viva-cpm composite builders + registered demo generators.

Importing this package fires the @composite_generator side-effects (registration
into the shared registry) so the composites appear in the dashboard / connector's
list_composites. ``cell_sorting`` is the small in-engine demo; ``crypt`` holds the
colonic-crypt builder.
"""
from viva_cpm.composites import cell_sorting  # noqa: F401 — fires @composite_generator
