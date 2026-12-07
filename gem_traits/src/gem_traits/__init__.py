"""Estimate microbial traits from genome-scale metabolic models."""

from pathlib import Path

from . import databases, maintenance, parameterize, prior
from .common import read_csv, write_json
from .traits import estimate_traits


def prepare_traits(config, root, catalog_path):
    """Build a reusable estimator for communities sharing a GEM catalog."""
    root = Path(root).resolve()
    catalog_path = Path(catalog_path).resolve()
    results = root / config["paths"]["results"]
    rows = [row for row in read_csv(catalog_path) if row["status"] == "ok"]
    for row in rows:
        row["xml_path"] = str(catalog_path.parent / row["xml_path"])
    settings = config["parameters"]
    inventory, errors = parameterize.inventory(rows, set(settings["carbon_sinks"]))
    write_json(results / "model_errors.json", errors)
    models = {
        row["genus"]: (row["accession"], inventory[row["accession"]])
        for row in rows if row["accession"] in inventory
    }
    if not models:
        raise ValueError(f"No usable models in {catalog_path}")
    paths = databases.ensure_databases(config, root, ["params"])
    atlas = prior.Prior(paths["prior"], config["prior"]["environment"])
    kinetic_priors, fallback = parameterize.kinetic_priors()
    rates = maintenance.estimate(paths["madin"], list(models), settings["missing_m_policy"])
    maintenance_by_genus = {row["genus"]: row for row in rates}
    cache = root / config["paths"]["gems"] / "parameter_cache"

    def estimate_community(name, asvs, counts, output):
        output = Path(output)
        inputs = output / "inputs"
        parameterize.community_inputs(
            name, asvs, counts, models, maintenance_by_genus, kinetic_priors,
            fallback, inputs, int(settings["min_genera"]), atlas,
        )
        return estimate_traits(inputs, catalog_path, cache, output)

    return estimate_community
