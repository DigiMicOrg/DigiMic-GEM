"""Estimate uptake and leakage without integrating CRM dynamics."""

import csv
import hashlib
import json
import os
import tempfile
from pathlib import Path

import numpy as np

from .common import read_csv
from .estimate import estimate
from .network import Network


def estimate_traits(source, catalog_path, cache, out):
    """Estimate ordered GEM trait arrays from prepared community tables."""
    source = Path(source).resolve()
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    catalog_path = Path(catalog_path).resolve()
    genera = read_csv(source / "genera.csv")
    resources = read_csv(source / "resources.csv")
    names = [x["genus"] for x in genera]
    compounds = [x["resource"] for x in resources]
    if len(names) != len(set(names)) or len(compounds) != len(set(compounds)):
        raise ValueError("Duplicate genus or resource")
    n, r = len(names), len(compounds)
    if n < 2 or r == 0:
        raise ValueError("Require two genera and at least one resource")
    gi = {g: i for i, g in enumerate(names)}
    ri = {c: a for a, c in enumerate(compounds)}
    observations = read_csv(source / "observed.csv")
    counts = {x["genus"]: float(x["count"]) for x in observations}
    if (
        any(not np.isfinite(v) or v < 0 for v in counts.values())
        or sum(counts.values()) <= 0
    ):
        raise ValueError("Invalid observations")
    abundance = np.array([counts.get(g, 0) for g in names]) / sum(counts.values())
    if np.any(abundance <= 0):
        raise ValueError("Selected genera require positive counts")
    maintenance = {x["genus"]: float(x["m"]) for x in read_csv(source / "maintenance.csv")}
    m = np.array([maintenance[g] for g in names])
    k = np.full((n, r), np.inf)
    if not np.all(np.isfinite(m)) or np.any(m <= 0):
        raise ValueError("Invalid m")
    for row in read_csv(source / "kinetics.csv"):
        if row["genus"] in gi and row["resource"] in ri:
            value = float(row["K"])
            if not np.isfinite(value) or value <= 0:
                raise ValueError("Invalid K")
            k[gi[row["genus"]], ri[row["resource"]]] = value
    catalog = {x["accession"]: x for x in read_csv(catalog_path)}
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    code_hash = hashlib.sha256(
        b"".join(
            (Path(__file__).parent / x).read_bytes()
            for x in ["estimate.py", "network.py", "entropy_solver.py"]
        )
    ).hexdigest()
    u = np.zeros((n, r))
    leakage = np.zeros((n, r, r))
    loss = np.zeros((n, r))
    audit = []
    for i, genus in enumerate(genera):
        xml = Path(catalog[genus["accession"]]["xml_path"])
        if not xml.is_absolute():
            xml = catalog_path.parent / xml
        digest = hashlib.sha256(xml.read_bytes()).hexdigest()
        net = None
        for a, compound in enumerate(compounds):
            if not np.isfinite(k[i, a]):
                continue
            key = hashlib.sha256(
                f"{digest}:{code_hash}:{compound}".encode()
            ).hexdigest()
            file = cache / (key + ".json")
            if file.exists():
                result = json.loads(file.read_text())
            else:
                if net is None:
                    net = Network(xml)
                result = estimate(net, compound)
                with tempfile.NamedTemporaryFile(
                    mode="w", dir=cache, delete=False
                ) as f:
                    json.dump(result, f, allow_nan=False)
                    temporary = f.name
                os.replace(temporary, file)
            audit.append(dict(genus=names[i], resource=compound, **result))
            if result["status"] != "ok":
                continue
            u[i, a] = result["u"]
            for product, fraction in result["outputs"].items():
                if product in ri:
                    leakage[i, a, ri[product]] = fraction
                else:
                    loss[i, a] += fraction
    (out / "parameter_audit.json").write_text(json.dumps(audit, indent=2))
    # binary leakage capability (substrate -> released product), for inspection
    with (out / "binary_leakage.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow(["genus", "resource", "product", "in_panel", "base_fraction"])
        for a in audit:
            for product, fraction in (a.get("outputs") or {}).items():
                w.writerow([a["genus"], a["resource"], product, int(product in ri), fraction])
    if not np.any(u > 0):
        raise ValueError("No feasible uptake pairs")
    prior_rows = {x["genus"]: x for x in read_csv(source / "prior.csv")}
    missing = [g for g in names if g not in prior_rows]
    if missing:
        raise ValueError("No MicrobeAtlas prior for: " + ", ".join(missing))
    prior = np.array([float(prior_rows[g]["prior"]) for g in names])
    if not np.all(np.isfinite(prior)) or np.any(prior <= 0):
        raise ValueError("Invalid prior abundances")
    return dict(names=names, compounds=compounds, n=n, r=r, abundance=abundance, m=m, k=k,
                u=u, leakage=leakage, loss=loss, resources=resources, source=source, out=out,
                code_hash=code_hash, accessions=[x["accession"] for x in genera],
                prior=prior, prior_match=[prior_rows[g]["match"] for g in names])


def same_genome_same_m(accessions, m):
    """Genera represented by the same genome get the same maintenance rate
    (different m on identical uptake rows would exclude one of them by construction)."""
    m = np.array(m, float)
    groups = {}
    for i, a in enumerate(accessions):
        groups.setdefault(a, []).append(i)
    for idx in groups.values():
        m[idx] = m[idx].mean()
    return m


