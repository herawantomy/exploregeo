"""Exploregeo - automatic geological mapping for mineral exploration.

Builds a draft lithology map from surface rock samples, a DEM and an interpreted structure layer:

* layered rocks (volcanic, sedimentary, metamorphic) follow the **rule of V's** - contacts are dipping surfaces
  cut by the topography;
* intrusions (dykes, sills, plugs) follow the **intrusion rule** - cross-cutting bodies of their own shape;
* faults from the structure layer split the area into blocks and their **offsets** are solved from the samples;
* young **cover** (alluvium, colluvium, duricrust) is placed from the DEM and drainage.

Exploregeo is a standalone app and also an extension of :mod:`geotoolkit` (shared issue records, errors and
figure style).
"""

__version__ = "0.2.4"
