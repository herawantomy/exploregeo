"""Map units and the geometric rule each unit follows.

Every rock name or code is classified into one of twelve map units. The unit decides how the unit is drawn:

* ``cover`` - young surficial material placed from the DEM and drainage, drawn on top of everything;
* ``v_rule`` - layered rocks whose contacts are dipping surfaces cut by the topography (rule of V's);
* ``intrusion`` - cross-cutting bodies (plug, dyke or sill) drawn over the layered rocks;
* ``symbol`` - not a map unit (veins, sulphides, alteration minerals, structures ...): shown as symbols or
  passed to the structure layer.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import StrEnum


class Rule(StrEnum):
    """How a map unit is built."""

    COVER = "cover"
    V_RULE = "v_rule"
    INTRUSION = "intrusion"
    SYMBOL = "symbol"


@dataclass(frozen=True)
class MapUnit:
    """One map unit.

    Attributes:
        key: short identifier used in tables and files.
        name: display name.
        rule: the geometric rule the unit follows.
        order: display order in legends (1 = top of the legend).
    """

    key: str
    name: str
    rule: Rule
    order: int


UNITS: tuple[MapUnit, ...] = (
    MapUnit("cover", "Cover", Rule.COVER, 1),
    MapUnit("mafic_volcanic", "Mafic volcanic", Rule.V_RULE, 2),
    MapUnit("intermediate_volcanic", "Intermediate volcanic", Rule.V_RULE, 3),
    MapUnit("felsic_volcanic", "Felsic volcanic", Rule.V_RULE, 4),
    MapUnit("volcanic_unknown", "Volcanic (affinity unknown)", Rule.V_RULE, 5),
    MapUnit("sedimentary", "Sedimentary", Rule.V_RULE, 6),
    MapUnit("metamorphic", "Metamorphic", Rule.V_RULE, 7),
    MapUnit("ultramafic_intrusive", "Ultramafic intrusive", Rule.INTRUSION, 8),
    MapUnit("mafic_intrusive", "Mafic intrusive", Rule.INTRUSION, 9),
    MapUnit("felsic_intrusive", "Felsic intrusive", Rule.INTRUSION, 10),
    MapUnit("other_intrusive", "Other intrusive", Rule.INTRUSION, 11),
    MapUnit("symbol", "Not a map unit (symbol / structure)", Rule.SYMBOL, 12),
)
BY_KEY: dict[str, MapUnit] = {u.key: u for u in UNITS}


class IntrusionForm(StrEnum):
    """Shape of an intrusive body; ``UNKNOWN`` is resolved from the sample cluster shape."""

    PLUG = "plug"
    DYKE = "dyke"
    SILL = "sill"
    UNKNOWN = "unknown"


def unit(key: str) -> MapUnit:
    """Return the map unit for a key.

    Args:
        key: one of the keys in :data:`UNITS`.

    Returns:
        The matching :class:`MapUnit`.

    Raises:
        KeyError: the key is not a known map unit.
    """
    try:
        return BY_KEY[key]
    except KeyError:
        raise KeyError(f"unknown map unit {key!r}; known units: {', '.join(BY_KEY)}") from None


def units_with_rule(rule: Rule) -> list[MapUnit]:
    """All map units that follow one rule, in legend order.

    Args:
        rule: the rule to filter on.

    Returns:
        Map units with that rule.
    """
    return [u for u in UNITS if u.rule is rule]
