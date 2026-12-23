"""Rock classification: project code tables and universal keyword rules -> map units (phase 1)."""

from importlib import resources
from pathlib import Path


def universal_rules_path() -> Path:
    """Path of the bundled universal rock keyword rules (``rules/universal_rocks.yaml``).

    Returns:
        Location of the YAML file inside the installed package.
    """
    return Path(str(resources.files("exploregeo.classify") / "rules" / "universal_rocks.yaml"))


__all__ = ["universal_rules_path"]
