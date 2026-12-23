"""Naming the metamorphic unit from sample codes or drill-log fabric."""

from exploregeo.engine.evidence import metamorphic_label


def test_named_samples_win():
    label, _ = metamorphic_label({"schist": 40, "phyllite": 30, "unspecified": 5}, {"fabric": {"slate": 9}})
    assert label == "Metamorphic - schist and phyllite"


def test_unspecified_uses_drill_fabric():
    drill = {"holes": 50, "codes": {"IVFD.CO": 736.0, "IVIA": 373.0}, "fabric": {"schist": 130, "slate": 1}}
    label, why = metamorphic_label({"metasediment (unspecified)": 529}, drill, {"IVFD.CO": "Dacitic Volcaniclastic Rock"})
    assert label.startswith("Metamorphic - schist (after dacitic volcaniclastic rock")
    assert "50 drill holes" in why


def test_nothing_known():
    assert metamorphic_label({"unspecified": 3}, {"holes": 0, "fabric": {}})[0] == "Metamorphic - unspecified"
