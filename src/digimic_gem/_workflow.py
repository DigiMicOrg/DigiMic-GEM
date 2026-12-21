"""Run the 16S-to-MiCRM workflow using independently installed packages."""

from pathlib import Path

import numpy as np
from amplicon_to_gem import build_gems, discover_communities
from amplicon_to_gem.denoise import load_community
from digimicpy import MiCRMParameters, solve_micrm
from gem_traits import prepare_traits
from gem_traits.calibrate import SUPPLY_ONLY, equal_budget, infer_environment, metrics
from gem_traits.traits import same_genome_same_m


def simulate(traits, settings):
    """Integrate MiCRM with the same saturation constants used in calibration."""
    uptake = equal_budget(traits["u"])
    mortality = same_genome_same_m(traits["accessions"], traits["m"])
    leakage, loss = traits["leakage"], traits["loss"]
    turnover = float(settings["turnover"])
    feed = float(settings["feed_total"])
    cap = float(settings["resource_cap"])
    affinity = traits["k"]
    prior = infer_environment(
        uptake, leakage, loss, mortality, affinity, traits["prior"], turnover, feed, cap=cap,
    )
    uptake = uptake * prior["s"][:, None]
    observed = traits["abundance"] / traits["abundance"].sum()
    environment = infer_environment(
        uptake, leakage, loss, mortality, affinity, observed, turnover, feed,
        cap=cap, growth_weight=SUPPLY_ONLY,
    )

    # The extra resource receives out-of-panel leakage and cannot be consumed.
    n, r = uptake.shape
    full_leakage = np.pad(leakage, ((0, 0), (0, 1), (0, 1)))
    full_leakage[:, :r, r] = loss
    params = MiCRMParameters(
        uptake=np.pad(uptake, ((0, 0), (0, 1))),
        half_saturation=np.append(environment["half_saturation"], np.inf),
        mortality=mortality,
        resource_supply=np.append(turnover * environment["rho"], 0.0),
        resource_decay=np.full(r + 1, turnover),
        leakage=full_leakage,
        leakage_fraction=full_leakage.sum(axis=2),
    )
    fed = np.array([row["fed"].lower() == "true" for row in traits["resources"]])
    if not fed.any():
        raise ValueError("No fed resources in the community panel")
    initial_state = np.r_[
        np.full(n, float(settings["biomass"])),
        fed * float(settings["initial_total"]) / fed.sum(),
        0.0,
    ]
    end = float(settings["t_end"])
    solution = solve_micrm(params, initial_state, (0.0, end), method="BDF", t_eval=[end],
                           atol=1e-10, rtol=1e-7)
    if not solution.success:
        raise RuntimeError(solution.message)
    biomass = np.maximum(solution.y[:n, -1], 0)
    if biomass.sum() <= 1e-10:
        raise ValueError("Final biomass is below the solver's absolute tolerance")
    return observed, biomass / biomass.sum(), params


def run(config, root, *, asv_dir=None, catalog=None, communities=()):
    """Run all selected communities and write each comparison and fitted model."""
    import csv
    import json
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    root = Path(root).resolve()
    if catalog is None:
        folders, catalog = build_gems(config, root, asv_dir=asv_dir, communities=communities)
    else:
        folders = discover_communities(asv_dir, communities)
    estimate = prepare_traits(config, root, catalog)
    results = root / config["paths"]["results"]
    settings = config["micrm"]
    summary = {}
    for name, folder in folders.items():
        output = results / name / "digimic"
        output.mkdir(parents=True, exist_ok=True)
        try:
            traits = estimate(name, *load_community(folder), output)
            observed, predicted, params = simulate(traits, settings)
        except (ValueError, OSError, RuntimeError, KeyError) as error:
            summary[name] = {"status": "failed", "reason": str(error)}
            continue
        names = traits["names"]
        with (output / "abundance_comparison.csv").open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["genus", "observed", "predicted"])
            writer.writerows(zip(names, observed, predicted))
        np.savez_compressed(
            output / "parameters.npz", genera=names, resources=[*traits["compounds"], "out_of_panel_sink"],
            genome_uptake=traits["u"], affinity=traits["k"],
            half_saturation=params.half_saturation,
            uptake=params.uptake, mortality=params.mortality, leakage=params.leakage,
            leakage_fraction=params.leakage_fraction, supply=params.resource_supply,
            decay=params.resource_decay,
        )
        fig, ax = plt.subplots(figsize=(max(7, 0.45 * len(names)), 5), layout="constrained")
        x = np.arange(len(names))
        ax.bar(x - 0.2, observed, 0.4, label="16S observed")
        ax.bar(x + 0.2, predicted, 0.4, label="DigiMicPy simulated")
        ax.set_xticks(x, names, rotation=60, ha="right")
        ax.set(xlabel="Genus", ylabel="Relative abundance", title=name)
        ax.legend()
        fig.savefig(output / "comparison.png", dpi=160)
        plt.close(fig)
        scores = metrics(observed, predicted, float(settings["detection_limit"]))
        summary[name] = {
            "status": "completed",
            **{key: value if np.isfinite(value) else None for key, value in scores.items()},
        }
    (results / "digimic_summary.json").write_text(json.dumps(summary, indent=2))
    return summary
