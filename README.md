# DigiMic-GEM

DigiMic-GEM builds genus-level genome-scale metabolic models (GEMs) from 16S amplicon data, estimates microbial consumer–resource model (MiCRM) parameters, and uses DigiMicPy to simulate the community. It compares the simulated genus-level relative abundances with the 16S observations. For the solver API and parameter definitions, see [DigiMicPy](https://github.com/DigiMicOrg/DigiMicPy).

| Install name | Python import | Purpose |
| --- | --- | --- |
| `amplicon-to-gem` | `amplicon_to_gem` | DADA2 denoising, SILVA genus assignment, reference genome selection, and gapseq reconstruction |
| `gem-traits` | `gem_traits` | Estimate resource uptake, leakage, maintenance, and other traits |
| `DigiMicPy` | `digimicpy` | Validate MiCRM parameters and integrate the model |
| `DigiMic-GEM` | `digimic` | Run the workflow and write parameters, abundance comparisons, and plots |


Open the [Jupyter tutorial](tutorial.ipynb) for a runnable synthetic simulation and a guide to using your own 16S data.

## Install from source

DigiMic-GEM requires Python 3.11 or later. Run the commands below from the `DigiMic-GEM` directory. The examples assume that the DigiMicPy checkout is in the same parent directory.

```text
workspace/
├── DigiMicPy/
└── DigiMic-GEM/
    ├── amplicon_to_gem/
    ├── gem_traits/
    ├── environment.yml
    ├── config.toml
    └── main.py
```

If you do not already have the DigiMicPy source, clone it from inside `DigiMic-GEM`:

```bash
git clone https://github.com/DigiMicOrg/DigiMicPy.git ../DigiMicPy
```

### Start from FASTQ

Create the Conda environment to install Python, R, and the command-line tools. [environment.yml](environment.yml) specifies the versions of R/DADA2, NCBI Datasets, Barrnap, Mash, gapseq, and GLPK.

```bash
conda env create -f environment.yml
conda activate micrm16s
python -m pip install -e ../DigiMicPy -e ./amplicon_to_gem -e ./gem_traits -e .
python main.py --help
```

The full workflow needs network access to retrieve reference data. Building the MicrobeAtlas prior for the first time requires approximately 3.6 GB of downloads and 16 GB of temporary disk space. Allow additional space for FASTQ files, reference genomes, and GEMs.

### Start from existing ASV tables and a GEM catalog

With both inputs available, the workflow skips DADA2, reference genome selection, and gapseq. You can install the packages into an existing Python 3.11+ environment:

```bash
python -m pip install -e ../DigiMicPy -e ./amplicon_to_gem -e ./gem_traits -e .
python -m pip check
python -c "import amplicon_to_gem, gem_traits, digimicpy, digimic"
```

Trait estimation still needs the Madin and MicrobeAtlas reference data. To install either upstream package on its own, run `python -m pip install -e ./amplicon_to_gem` or `python -m pip install -e ./gem_traits`. Building GEMs from FASTQ or ASV tables still requires the external tools for those stages.

## Prepare 16S data

Create a `16data/` directory in the project and put your per-sample FASTQ files there. The workflow scans it recursively for `.fastq`, `.fq`, `.fastq.gz`, and `.fq.gz` files.

```text
DigiMic-GEM/
├── config.toml
├── main.py
└── 16data/
    ├── soil_A_R1.fastq.gz
    ├── soil_A_R2.fastq.gz
    └── soil_B.fastq.gz
```

- This example produces two communities, `soil_A` and `soil_B`.
- The workflow recognizes paired-read suffixes such as `_R1` / `_R2`, `_1` / `_2`, and `_R1_001` / `_R2_001`. DADA2 uses only the forward reads, so the R2 file is optional.
- Provide one forward FASTQ per community. If a sample spans several sequencing lanes, combine its forward-read files first. The filename determines the community name, even across different subdirectories.
- To use another input directory, set `[paths].raw_data` in [config.toml](config.toml), for example to `"/data/study/fastq"`. Relative paths in the `[paths]` section resolve against the configuration file's directory. Use an absolute path for a custom `gapseq_db`.

## Quick start

### Run from FASTQ

```bash
python main.py --config config.toml
```

Use `--community` repeatedly to select communities for downstream processing. When starting from FASTQ, the workflow scans and denoises the input before applying this filter.

```bash
python main.py --config config.toml --community soil_A --community soil_B
```

### Run from existing ASV tables

```bash
python main.py --config config.toml --asv-dir /data/study/asv_tables
```

Point `--asv-dir` to the parent of the community directories. Put `asvs.csv` and `counts.csv` directly in each community directory or in its `01_dada2/` subdirectory. To reuse ASV tables produced by a previous run with the default paths, pass `--asv-dir results`.

```text
asv_tables/
└── soil_A/
    ├── asvs.csv
    └── counts.csv
```

- `asvs.csv` requires the case-sensitive columns `ASV,Sequence,Genus,Eligible`. You can add `Kingdom,Phylum,Class,Order,Family` to support reference genome selection and environmental prior matching. Set `Eligible` to `TRUE` for ASVs with a genus assignment that you want to use in modeling.
- `counts.csv` requires `ASV,count`. Provide one nonnegative read count per ASV and use the same ASV IDs in both files.

### Reuse both ASV tables and GEMs

```bash
python main.py --config config.toml \
  --asv-dir /data/study/asv_tables \
  --catalog /data/study/results/gem_catalog.csv \
  --community soil_A
```

The catalog requires `genus,accession,xml_path,status` columns. Set `status` to `ok` for usable models. Each `xml_path` points to a final SBML XML file and may be absolute or relative to the catalog directory. Keep `genome-draft.xml` and `genome-Transporter.tbl` beside the final XML because trait estimation uses them to verify evidence for uptake. When moving models between machines, copy both companion files and check the XML paths in the catalog. Relative paths passed to `--asv-dir` and `--catalog` resolve against the shell's working directory.

## Python API

### Run the full workflow

```python
from pathlib import Path
import tomllib

import digimic

config_path = Path("config.toml").resolve()
with config_path.open("rb") as stream:
    config = tomllib.load(stream)

summary = digimic.run(config, config_path.parent, communities=["soil_A"])
print(summary["soil_A"])
```

As with the CLI, you can pass `asv_dir` and `catalog` to reuse existing results. If you are working from another directory, set `config_path` to the location of your configuration file.

### Run individual stages

The following example uses the `config` and `config_path` loaded above.

```python
from amplicon_to_gem import build_gems
from amplicon_to_gem.denoise import load_community
from gem_traits import prepare_traits
import digimic

root = config_path.parent
asv_dirs, catalog = build_gems(config, root, communities=["soil_A"])
estimate_community = prepare_traits(config, root, catalog)
asvs, counts = load_community(asv_dirs["soil_A"])

output = root / config["paths"]["results"] / "soil_A" / "custom_traits"
traits = estimate_community("soil_A", asvs, counts, output)

print(traits["names"], traits["compounds"])
print(traits["u"].shape, traits["leakage"].shape)

observed, predicted, parameters = digimic.simulate(traits, config["micrm"])
```

The estimator returned by `prepare_traits` can process multiple communities that share a GEM catalog. If you have already prepared the parameter input tables, call `gem_traits.estimate_traits(source, catalog_path, cache, out)` directly. The `source` directory must contain `genera.csv`, `resources.csv`, `observed.csv`, `maintenance.csv`, `kinetics.csv`, and `prior.csv`.

`digimic.simulate` returns observed relative abundances, simulated relative abundances, and the parameters passed to DigiMicPy. Use `digimic.run` or the CLI to write the comparison plots and run summary.

## Configuration

| Setting | Purpose |
| --- | --- |
| `paths.raw_data` | Raw FASTQ directory. Defaults to `16data/`. |
| `paths.databases`, `paths.genomes`, `paths.gems` | Cache directories for reference data, reference genomes, and GEMs |
| `paths.results` | Output directory. Defaults to `results/`. |
| `compute.threads`, `compute.parallel_denoise`, `compute.parallel_gems` | Thread budget and parallel job counts for denoising and reconstruction |
| `denoise.trim_left`, `denoise.max_trunc_len` | Number of bases trimmed from the left and maximum truncation length |
| `denoise.silva_trainset`, `parameters.madin_traits` | Paths to an existing SILVA training set and Madin trait table |
| `genomes.max_candidates`, `genomes.family_fallback` | Number of candidate genomes and whether to allow a reference from another genus in the same family |
| `parameters.min_genera` | Minimum number of modelable genera per community. Defaults to 2. |
| `prior.environment` | MicrobeAtlas environment class. Defaults to `soil`. |
| `micrm.feed_total`, `micrm.turnover` | Total feed concentration used in calibration and resource turnover rate |
| `micrm.initial_total`, `micrm.biomass`, `micrm.t_end` | Initial total resources, initial biomass per genus, and integration end time |
| `micrm.resource_cap`, `micrm.detection_limit` | Calibration resource cap relative to K and simulated relative-abundance threshold for counting retained genera |

## Outputs and interpretation

| Default path | Contents |
| --- | --- |
| `results/<community>/01_dada2/` | ASV annotations, read counts, quality-control outputs, and DADA2 logs. When reusing ASV tables, the workflow reads them from the supplied directory. |
| `results/gem_catalog.csv` | Genus names, reference accessions, model paths, and build status. When reusing a catalog, the workflow reads the supplied file. |
| `results/model_errors.json` | Models that could not be used for parameterization and the associated errors |
| `results/<community>/digimic/inputs/` | Genus and resource indices, observed read counts, maintenance rates, K, and environmental priors |
| `results/<community>/digimic/parameter_audit.json` | Trait-estimation records for genus–resource pairs |
| `results/<community>/digimic/binary_leakage.csv` | Leakage products and whether they belong to the simulated resource panel |
| `results/<community>/digimic/parameters.npz` | GEM-derived uptake estimates, affinity parameters, and parameters passed to the solver |
| `results/<community>/digimic/abundance_comparison.csv` | Observed and simulated relative abundances for each modeled genus |
| `results/<community>/digimic/comparison.png` | Genus-level relative abundance comparison plot |
| `results/digimic_summary.json` | Community status, Jensen–Shannon divergence, Bray–Curtis distance, and other metrics |

The comparison renormalizes observed abundances over the modeled genera and computes simulated abundances from biomass at `t_end`. The environmental prior informs uptake capacity. Resource supply is fitted using the same sample's 16S abundances, so the plot and metrics describe **in-sample fit**.

DigiMicPy uses the low-substrate linear approximation of the original GEM-CRM uptake function. K still contributes to supply calibration. Leakage outside the modeled resource panel flows into a sink resource with zero uptake. In the NPZ archive, the final `resources` entry is `out_of_panel_sink` and corresponds to the extra resource dimension used by the solver. The `genome_uptake` and `affinity` arrays cover the original resource panel.

## Troubleshooting

- **Rscript, datasets, barrnap, mash, or gapseq is missing.** Activate the environment with `conda activate micrm16s`, then use `command -v` to check the tools listed in the error.
- **No FASTQ files found, or duplicate community names.** Verify `raw_data` and check that forward-read filenames map to unique community names after removing the FASTQ extension and forward-read suffix.
- **DADA2 did not produce ASV tables.** Check `01_dada2/dada2.log` and `read_stats.json` for read lengths, trimming, and filtering. After changing the inputs or denoising settings, set a new `paths.results` directory to avoid reusing completed denoising outputs.
- **Too few modelable genera or no usable GEMs.** Check for genus assignments and positive counts, then review the GEM catalog and `model_errors.json`. Verify that the draft model and transporter evidence files are present. Parameterization requires at least two genera with positive abundance, usable GEMs, and supported resources.
- **The latest run did not produce a comparison plot.** Check the CLI output and the `status` and `reason` fields in `digimic_summary.json` when available. An existing plot may be from an earlier run.
