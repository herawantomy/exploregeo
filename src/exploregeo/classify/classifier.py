"""Classify rock codes and descriptions into map units.

Order of evidence, strongest first:

1. a project **code table** (exact code, case-insensitive);
2. the **universal keyword rules** applied to the description (longest matching phrase wins; anything
   porphyritic becomes intrusive);
3. otherwise the sample is ``unclassified`` and listed for review.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd
import yaml

from exploregeo.classify import universal_rules_path
from exploregeo.core import BY_KEY

# metamorphic rock names found in free text (first match wins, so specific names come first)
METAMORPHIC_NAMES = [("schist", "schist"), ("phyllit", "phyllite"), ("slate", "slate"), ("gneiss", "gneiss"),
                     ("granulite", "granulite"), ("marble", "marble"), ("quartzite", "quartzite"),
                     ("amphibolite", "amphibolite"), ("hornfels", "hornfels"), ("migmatite", "migmatite"),
                     ("metased", "metasediment (unspecified)"), ("metavolc", "metavolcanic (unspecified)")]


@dataclass
class Classifier:
    """Rock classifier.

    Attributes:
        code_units: ``{CODE (upper case): unit key}`` from a project code table.
        code_forms: ``{CODE: dyke|sill|plug}`` intrusion form hints from the code table.
        keywords: ``[(phrase, unit key)]`` sorted longest first.
        rules: the raw universal rules (overrides).
        code_names: ``{CODE: metamorphic rock name}`` (schist, phyllite ...) from the code table.
    """

    code_units: dict[str, str] = field(default_factory=dict)
    code_forms: dict[str, str] = field(default_factory=dict)
    keywords: list[tuple[str, str]] = field(default_factory=list)
    rules: dict = field(default_factory=dict)
    code_names: dict[str, str] = field(default_factory=dict)

    @classmethod
    def load(cls, code_table: str | Path | None = None, rules: str | Path | None = None) -> Classifier:
        """Build a classifier from a code table and the universal rules.

        Args:
            code_table: optional project code table YAML (``units: {unit: [codes]}``, ``forms: {...}``).
            rules: universal rules YAML; defaults to the bundled ``universal_rocks.yaml``.

        Returns:
            The classifier.

        Raises:
            ValueError: a table names an unknown map unit.
        """
        r = yaml.safe_load(Path(rules or universal_rules_path()).read_text(encoding="utf-8"))
        kw = []
        for unit, words in r["units"].items():
            _check_unit(unit)
            kw += [(w.lower(), unit) for w in words]
        kw.sort(key=lambda t: -len(t[0]))
        units: dict[str, str] = {}
        forms: dict[str, str] = {}
        if code_table:
            t = yaml.safe_load(Path(code_table).read_text(encoding="utf-8"))
            for unit, codes in (t.get("units") or {}).items():
                _check_unit(unit)
                units.update({str(c).upper(): unit for c in codes or []})
            for form, codes in (t.get("forms") or {}).items():
                forms.update({str(c).upper(): form for c in codes or []})
            names = {str(c).upper(): name for name, codes in (t.get("metamorphic_names") or {}).items()
                     for c in codes or []}
        else:
            names = {}
        return cls(units, forms, kw, r, names)

    def classify_one(self, code: str | None, description: str | None = None) -> tuple[str, str, str]:
        """Classify one sample.

        Args:
            code: rock code.
            description: free-text description (optional).

        Returns:
            ``(unit key, intrusion form or "", evidence)`` where evidence is ``code``, ``keyword:<phrase>`` or
            ``none``; the unit is ``unclassified`` when nothing matches.
        """
        code, description = _text(code), _text(description)
        c = code.strip().upper()
        if c in self.code_units:
            return self.code_units[c], self.code_forms.get(c, ""), "code"
        text = f" {description} {code} ".lower()
        form = next((f for f, words in self.rules["overrides"]["forms"].items()
                     if any(re.search(rf"\b{re.escape(w)}\b", text) for w in words)), "")
        por = self.rules["overrides"]["porphyry_is_intrusive"]
        if any(re.search(rf"\b{w}", text) for w in por["keywords"]):
            felsic = any(re.search(rf"\b{w}", text) for w in por["felsic_names"])
            return (por["default_unit"] if felsic else por["mafic_unit"]), form, "keyword:porphyry"
        for phrase, unit in self.keywords:
            if re.search(rf"\b{re.escape(phrase)}\b", text):
                return unit, form, f"keyword:{phrase}"
        return "unclassified", "", "none"

    def metamorphic_name(self, code: str | None, description: str | None = None) -> str:
        """Rock name of a metamorphic sample: code table first, then keywords, else ``unspecified``.

        Args:
            code: rock code.
            description: free text.

        Returns:
            E.g. ``schist``, ``phyllite``, ``metasediment (unspecified)`` or ``unspecified``.
        """
        c = _text(code).strip().upper()
        if c in self.code_names:
            return self.code_names[c]
        text = f"{_text(description)} {_text(code)}".lower()
        return next((name for key, name in METAMORPHIC_NAMES if key in text), "unspecified")

    def classify(self, samples: pd.DataFrame) -> pd.DataFrame:
        """Add ``unit``, ``form``, ``evidence`` and ``rock_name`` columns to a samples table.

        Args:
            samples: table with ``code`` and optional ``description`` columns.

        Returns:
            A copy with ``unit``, ``form``, ``evidence`` and ``rock_name`` (metamorphic samples only).
        """
        out = samples.copy()
        desc = out["description"] if "description" in out else pd.Series(None, index=out.index)
        res = [self.classify_one(c, d) for c, d in zip(out["code"], desc, strict=True)]
        out[["unit", "form", "evidence"]] = pd.DataFrame(res, index=out.index)
        meta = out["unit"] == "metamorphic"
        out["rock_name"] = ""
        out.loc[meta, "rock_name"] = [self.metamorphic_name(c, d) for c, d in
                                      zip(out.loc[meta, "code"], desc[meta], strict=True)]
        return out


def _text(v) -> str:
    """Missing values (None, NaN) become empty text."""
    return "" if v is None or (isinstance(v, float) and v != v) else str(v)


def _check_unit(unit: str) -> None:
    if unit not in BY_KEY:
        raise ValueError(f"unknown map unit {unit!r} in classification table")
