import urllib.request
from pathlib import Path

from .common import digest, log, write_json, read_json

def download(url, dest, label):
    dest = Path(dest)
    if dest.is_file() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    log("Downloading", label, "->", dest)
    part = dest.with_name(dest.name + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "micrm-workflow"})
    with urllib.request.urlopen(req, timeout=300) as src, part.open("wb") as out:
        while chunk := src.read(1 << 20):
            out.write(chunk)
    if part.stat().st_size == 0:
        raise RuntimeError("Empty download: " + url)
    part.replace(dest)
    return dest


def ensure_databases(cfg, root, steps):
    db = root / cfg["paths"]["databases"]
    db.mkdir(parents=True, exist_ok=True)
    out = {}
    manifest = read_json(db / "manifest.json", {})
    if "params" in steps:
        p = cfg["parameters"]
        path = Path(p["madin_traits"]) if p.get("madin_traits") else db / "madin_condensed_species_NCBI.csv"
        if not path.is_absolute():
            path = root / path
        out["madin"] = download(p["madin_url"], path, "Madin trait table")
        manifest.setdefault("madin", dict(url=p["madin_url"], file=str(path.name), sha256=digest(path)))
        from . import prior
        pr = cfg.get("prior", {})
        out["prior"] = prior.ensure(db / "microbeatlas", root / cfg["paths"]["raw_data"], int(pr.get("min_samples", 30)))
    write_json(db / "manifest.json", manifest)
    return out
