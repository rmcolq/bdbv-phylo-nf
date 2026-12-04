# BDBV Phylodynamics Pipeline (Part 2) — Nextflow

BEAST XML generation, BEAST run, convergence checking and postprocessing for Bundibugyo ebolavirus (BDBV) phylodynamics. It picks up where [`bdbv-pipeline-nf`](https://github.com/rmcolq/bdbv-pipeline-nf) (Part 1) leaves off: it takes the final alignment, runs BEAST and produces a combined log with an ESS report, an Ne trajectory and a summary tree.

This is a [Nextflow](https://www.nextflow.io/) port of [`bdbv-pipeline-part2`](https://github.com/pekarj/bdbv-pipeline-part2) (the upstream Python pipeline). `bin/run.py` in this repository is the upstream entry point and is the specification: each of its steps is a Nextflow process here, with the same defaults.

The pipeline is pathogen-agnostic — swap the alignment and templates for any organism.

## Pipeline overview

| Step | Process | What it does |
|------|---------|--------------|
| 1 | `generate_xmls` | Swap the alignment into the template for `--model`, set the SkyGrid parameters, operator weights, chain length and log interval. Writes the XML and a `.meta.json` |
| 2 | `validate_xml` | Pre-flight checks of the XML against the alignment |
| 3 | `run_beast` | Run BEAST X with its native multi-chain support, convergence monitoring and checkpointing |
| 4 | `postprocess_logs` | Combine chain logs, remove burnin and check ESS (**ESS gate**) |
| 5 | `reconstruct_ne` | Ne trajectory (SkyGrid, exponential or logistic models) |
| 6 | `postprocess_trees` | Remove burnin, resample, and build the summary tree with TreeAnnotator |

Steps 5 and 6 only run if the ESS gate passes (or `--force_low_ess` is set). Figure and report generation are not yet implemented upstream, so they are not part of this pipeline either.

## Installation

Install [Nextflow](https://www.nextflow.io/) (≥ 23.04) and [Docker](https://www.docker.com/products/docker-desktop), then clone this repository:

```bash
git clone https://github.com/rmcolq/bdbv-pipeline-beast-nf.git
cd bdbv-pipeline-beast-nf
```

The pipeline uses the `articnetworkorg/bdbv-pipeline-beast` image (built from `Dockerfile` by `.github/workflows/docker.yml`). The image contains Python, Java and **BEAST X v10.7.0-dev2**, a prerelease installed from the [beast-mcmc GitHub releases](https://github.com/beast-dev/beast-mcmc/releases). To build it yourself, or to use another BEAST release:

```bash
docker build -t bdbv-pipeline-beast:local .
docker build --build-arg BEAST_VERSION=v10.7.0-dev2 -t bdbv-pipeline-beast:local .
nextflow run . --wf.container bdbv-pipeline-beast --wf.container_version local ...
```

`-profile singularity` uses the same image. `-profile conda` only installs Python and Java from `environment.yml`: BEAST is not on conda, so unpack the BEAST X tarball yourself and put its `bin/` on `PATH` (`bin/beast_cmd.py` finds `beast.jar` from the `beast` executable).

## Running the pipeline

**Generate the XML and run BEAST, then postprocess**, from the final alignment of Part 1:

```bash
nextflow run . \
    --alignment /path/to/BDBV2026.drc.ADAR_masked.final.aln \
    --outdir output/20261106 \
    --prefix BDBV2026.drc \
    --model skygrid --anchor_date 2025-11-08 \
    --num_chains 4 --chain_length 500000000
```

`--model` is one of `constant`, `exponential`, `logistic` or `skygrid` (default) and selects the template; add `--mat false` to turn off the mutation-annotated tree likelihood, or `--template my.template.xml` to use your own. `--anchor_date` is required for `skygrid`.

BEAST can run for days. Use `--stop_after generate_xmls` to only write (and inspect) the XML, or `--stop_after run_beast` to stop before postprocessing. BEAST checkpoints as it goes (`--checkpoint_every`), and `-resume` reuses completed steps.

**Postprocess existing BEAST output**:

```bash
nextflow run . \
    --beast_dir /path/to/beast/output \
    --xml /path/to/BDBV2026.drc.n123.GTR_SG.mat.xml \
    --model skygrid \
    --outdir output/20261106 \
    --prefix BDBV2026.drc \
    --burnin 0.1
```

`--xml` (with its `.meta.json` alongside) is only used for the Ne reconstruction; give `--reconstruct_ne false` to leave it out.

### ESS gate

After combining the logs the pipeline checks ESS for the key parameters (posterior, likelihood, root height, clock rate, SkyGrid parameters, etc.). If any is below `--min_ess` (default 200) it stops before Ne reconstruction and the trees. Review `postprocess_logs/<prefix>.ess_report.txt`, then either:

1. Run more BEAST chains, add their logs and trees to the BEAST output folder, and postprocess with `--beast_dir`
2. Continue anyway: rerun with `--force_low_ess -resume`

BEAST's own convergence check is separate: if it finishes without converging, `beast/` still holds the output and the ESS gate decides what happens next.

## Output files

| Folder | Contents |
|--------|----------|
| `beast_xml/` | Generated BEAST XML and `.meta.json` |
| `beast/` | BEAST logs, trees, checkpoints, stdout log and convergence output |
| `postprocess_logs/` | Combined log, ESS report and `ess_status.txt` (`pass` or `low`) |
| `reconstruct_ne/` | `<prefix>.ne_trajectory.tsv` and `.png` |
| `postprocess_trees/` | `<prefix>.combined.trees` (burnin removed, resampled) and the summary tree `<prefix>.<tree_target>.tree` |
| `execution/` | Nextflow timeline, report and trace |

## Parameters

See `nextflow_schema.json` for the full definitions. Defaults follow `bin/config.py`.

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--alignment` | Final alignment from Part 1; generates the XML and runs BEAST | |
| `--beast_dir` | Folder of BEAST `.log` and `.trees` files; postprocessing only | |
| `--xml` | XML for Ne reconstruction with `--beast_dir` | |
| `--outdir`, `--prefix`, `--run_name` | Output folder, file prefix (default `bdbv_<run_name>`) and label (default today, `YYYYMMDD`) | `output` |
| `--stop_after` | `generate_xmls` or `run_beast` | |
| `--model` | `constant`, `exponential`, `logistic` or `skygrid` | `skygrid` |
| `--mat` | Mutation-annotated tree likelihood | `true` |
| `--template` | Explicit template (overrides `--model`) | |
| `--anchor_date`, `--grid_interval_days` | SkyGrid anchor date (required for `skygrid`) and grid interval | `7` days |
| `--chain_length`, `--log_every` | MCMC chain length and sampling interval | `100000000`, `50000` |
| `--num_chains`, `--chain_threads`, `--seed` | Chains, chains run concurrently, random seed | `1` |
| `--checkpoint_every`, `--convergence`, `--convergence_every` | Checkpointing and BEAST convergence monitoring | `50000000`, `true` |
| `--beast_threads`, `--beast_memory`, `--beast_time` | Resources for the BEAST process | `8`, `12 GB`, `7d` |
| `--burnin` | Burnin fraction | `0.1` |
| `--resample` | Target tree count after resampling (`0` to disable) | `1000` |
| `--tree_target`, `--tree_heights`, `--tree_hpd`, `--tree_kde` | TreeAnnotator options | `hipstr`, `median` |
| `--min_ess`, `--force_low_ess` | ESS threshold and override | `200`, `false` |
| `--reconstruct_ne`, `--ne_bins`, `--age_of_youngest` | Ne reconstruction; youngest tip is read from the `.meta.json` unless given | `true`, `100` |

BEAST is not parallelised across tasks: all chains run in one `run_beast` task, so raise `--beast_threads` and `--beast_memory` (and Docker Desktop's CPU and memory limits) together with `--num_chains`. The defaults assume a 16 GB machine with Docker capped at 14 GB: BEAST gets 12 GB, 85% of which is Java heap (set through `BEAST_XMX`), and the CPU count is capped to what the container has. The local executor is set to 8 CPUs and 14 GB in `nextflow.config`.

## Running the Python scripts without Nextflow

The scripts in `bin/` still work on their own and `bin/run.py` is the original single entry point (`python bin/run.py --config run_config.yaml`, see `run_config.example.yaml`). They need Python ≥ 3.10 and BEAST on `PATH`.

## Related repositories

- [`bdbv-pipeline-nf`](https://github.com/rmcolq/bdbv-pipeline-nf) (Part 1) — download, clean, align, build ML tree
- [`bdbv-pipeline-part2`](https://github.com/pekarj/bdbv-pipeline-part2) — the original Python-only version of this pipeline
- `2026_BDBV_phylogeography` — phylogeographic analysis (DTA/BSSVS on empirical trees)
