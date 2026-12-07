"""Build genus-level genome-scale models from amplicon communities."""

import collections
from copy import deepcopy
from pathlib import Path

from . import databases, denoise, gems, genomes
from .common import write_csv

def collect_taxa(dada2_dirs):
    """genus -> dict(asvs={ASV: seq}, family=most common SILVA family)."""
    info = {}
    families = collections.defaultdict(collections.Counter)
    for name, folder in sorted(dada2_dirs.items()):
        asvs, _ = denoise.load_community(folder)
        for r in asvs:
            if r.get("Eligible", "").upper() != "TRUE" or not r.get("Genus"):
                continue
            g = info.setdefault(r["Genus"], dict(asvs={}, family=""))
            g["asvs"][r["ASV"]] = r["Sequence"]
            if r.get("Family"):
                families[r["Genus"]][r["Family"]] += 1
    for g, c in families.items():
        info[g]["family"] = c.most_common(1)[0][0]
    return info



def discover_communities(asv_dir, communities=()):
    """Find preprocessed ASV and count tables under a community directory."""
    keep = set(communities)
    found = {}
    for community in sorted(Path(asv_dir).resolve().iterdir()):
        if not community.is_dir() or (keep and community.name not in keep):
            continue
        for folder in (community, community / "01_dada2"):
            if all((folder / name).is_file() for name in ("asvs.csv", "counts.csv")):
                found[community.name] = folder
                break
    if not found:
        raise ValueError("No matching communities with ASV and count tables")
    return found


def build_gems(config, root, *, asv_dir=None, communities=()):
    """Return (community ASV directories, GEM catalog path).

    Paths in config are relative to root. asv_dir can be relative to the caller.
    Each preprocessed community contains asvs.csv and counts.csv.
    """
    cfg = deepcopy(config)
    root = Path(root).resolve()
    keep = set(communities)
    results = root / cfg["paths"]["results"]
    results.mkdir(parents=True, exist_ok=True)
    if asv_dir is None:
        databases.check_tools(["denoise"])
        dbs = databases.ensure_databases(cfg, root, ["denoise"])
        dada2 = denoise.run(cfg, root, dbs["silva"])
    else:
        dada2 = discover_communities(asv_dir, communities)
    dada2 = {name: path for name, path in dada2.items() if not keep or name in keep}
    if not dada2:
        raise ValueError("No matching communities with ASV and count tables")
    info = collect_taxa(dada2)
    if not info:
        raise ValueError("No eligible genera in the selected communities")
    write_csv(results / "genera.csv",
              [dict(genus=g, family=i["family"], asvs=len(i["asvs"])) for g, i in sorted(info.items())],
              ["genus", "family", "asvs"])
    databases.check_tools(["genomes", "gems"])
    dbs = databases.ensure_databases(cfg, root, ["gems"])
    if "gapseq_db" in dbs:
        cfg["gems"]["gapseq_db"] = dbs["gapseq_db"]
    refs = genomes.run(cfg, root, info)
    catalog, built = gems.run(cfg, root, refs)
    if not built:
        raise ValueError(f"No GEMs reconstructed. See {catalog}")
    return dada2, catalog
