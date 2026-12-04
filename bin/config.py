#!/usr/bin/env python3
"""Run configuration: YAML-based config with sensible defaults.

Field teams copy the example config, set their alignment path, and go.
All BEAST and postprocessing parameters live here for reproducibility.
"""

import hashlib
import json
import sys
from dataclasses import dataclass, field, asdict
from datetime import datetime
from pathlib import Path

try:
    import yaml
except ImportError:
    yaml = None


# ── Defaults ─────────────────────────────────────────────────────────

VALID_MODELS = ('constant', 'exponential', 'logistic', 'skygrid')
VALID_TREE_TARGETS = ('hipstr', 'hpd', 'kde')

DEFAULT_MODEL = 'skygrid'
DEFAULT_MAT = True
DEFAULT_CHAIN_LENGTH = 100_000_000
DEFAULT_LOG_EVERY = 50_000
DEFAULT_NUM_CHAINS = 1
DEFAULT_CHECKPOINT_EVERY = 50_000_000
DEFAULT_MIN_ESS = 200
DEFAULT_MAX_CHECKPOINTS = 20
DEFAULT_BURNIN = 0.1
DEFAULT_RESAMPLE = 1000
DEFAULT_GRID_INTERVAL_DAYS = 7
DEFAULT_TREE_TARGET = 'hipstr'
DEFAULT_HEIGHTS = 'median'
VALID_HEIGHTS = ('mean', 'median', 'ca')

BEAST_JAR = None  # auto-discovered from PATH


# ── Template mapping ────────────────────────────────────────────────

TEMPLATE_MAP = {
    'constant': 'templates/GTR_CS.template.xml',
    'exponential': 'templates/GTR_EGC.template.xml',
    'logistic': 'templates/GTR_LGC.template.xml',
    'skygrid': 'templates/GTR_SG.template.xml',
}


def resolve_template(model):
    """Get the base template path for a population model."""
    if model not in TEMPLATE_MAP:
        raise ValueError(f"Unknown model '{model}'. Choose from: {', '.join(VALID_MODELS)}")
    return TEMPLATE_MAP[model]


# ── Config dataclasses ───────────────────────────────────────────────

@dataclass
class BeagleConfig:
    threads: int = None
    gpu: bool = False
    extra_args: list = field(default_factory=list)

    @classmethod
    def from_dict(cls, d):
        if d is None:
            return cls()
        return cls(
            threads=d.get('threads'),
            gpu=d.get('gpu', False),
            extra_args=d.get('extra_args', []),
        )


@dataclass
class SkyGridConfig:
    anchor_date: str = None
    grid_interval_days: int = DEFAULT_GRID_INTERVAL_DAYS

    @classmethod
    def from_dict(cls, d):
        if d is None:
            return cls()
        return cls(
            anchor_date=d.get('anchor_date'),
            grid_interval_days=d.get('grid_interval_days', DEFAULT_GRID_INTERVAL_DAYS),
        )


@dataclass
class TreeAnnotatorConfig:
    target: str = DEFAULT_TREE_TARGET
    hpd: bool = False
    kde: bool = False
    heights: str = DEFAULT_HEIGHTS

    @classmethod
    def from_dict(cls, d):
        if d is None:
            return cls()
        heights = d.get('heights', DEFAULT_HEIGHTS)
        if heights not in VALID_HEIGHTS:
            raise ValueError(f"Invalid heights '{heights}'. Choose from: {', '.join(VALID_HEIGHTS)}")
        return cls(
            target=d.get('target', DEFAULT_TREE_TARGET),
            hpd=d.get('hpd', False),
            kde=d.get('kde', False),
            heights=heights,
        )


@dataclass
class BeastConfig:
    executable: str = 'beast'
    beast_jar: str = BEAST_JAR
    chain_length: int = DEFAULT_CHAIN_LENGTH
    log_every: int = DEFAULT_LOG_EVERY
    num_chains: int = DEFAULT_NUM_CHAINS
    checkpoint_every: int = DEFAULT_CHECKPOINT_EVERY
    convergence_every: int = None
    seeds: list = None
    convergence: bool = True
    overwrite: bool = False
    threads: int = None
    chain_threads: int = None
    extra_args: list = field(default_factory=list)
    beagle: BeagleConfig = field(default_factory=BeagleConfig)

    @classmethod
    def from_dict(cls, d):
        if d is None:
            return cls()
        beagle = BeagleConfig.from_dict(d.get('beagle'))
        return cls(
            executable=d.get('executable', 'beast'),
            beast_jar=d.get('beast_jar', BEAST_JAR),
            chain_length=d.get('chain_length', DEFAULT_CHAIN_LENGTH),
            log_every=d.get('log_every', DEFAULT_LOG_EVERY),
            num_chains=d.get('num_chains', DEFAULT_NUM_CHAINS),
            checkpoint_every=d.get('checkpoint_every', DEFAULT_CHECKPOINT_EVERY),
            convergence_every=d.get('convergence_every'),
            seeds=d.get('seeds'),
            convergence=d.get('convergence', True),
            overwrite=d.get('overwrite', False),
            threads=d.get('threads'),
            chain_threads=d.get('chain_threads'),
            extra_args=d.get('extra_args', []),
            beagle=beagle,
        )


@dataclass
class ConvergenceConfig:
    min_ess: float = DEFAULT_MIN_ESS
    max_checkpoints: int = DEFAULT_MAX_CHECKPOINTS

    @classmethod
    def from_dict(cls, d):
        if d is None:
            return cls()
        return cls(
            min_ess=d.get('min_ess', DEFAULT_MIN_ESS),
            max_checkpoints=d.get('max_checkpoints', DEFAULT_MAX_CHECKPOINTS),
        )


@dataclass
class PostprocessConfig:
    burnin: float = DEFAULT_BURNIN
    resample: int = DEFAULT_RESAMPLE
    resample_enabled: bool = True
    treeannotator: TreeAnnotatorConfig = field(default_factory=TreeAnnotatorConfig)
    force_low_ess: bool = False

    @classmethod
    def from_dict(cls, d):
        if d is None:
            return cls()
        ta = d.get('treeannotator', {})
        if isinstance(ta, str):
            ta_config = TreeAnnotatorConfig()
        else:
            ta_config = TreeAnnotatorConfig.from_dict(ta)
        return cls(
            burnin=d.get('burnin', DEFAULT_BURNIN),
            resample=d.get('resample', DEFAULT_RESAMPLE),
            resample_enabled=d.get('resample_enabled', True),
            treeannotator=ta_config,
            force_low_ess=d.get('force_low_ess', False),
        )


@dataclass
class RunConfig:
    alignment: str = None
    template: str = None
    model: str = DEFAULT_MODEL
    mat: bool = DEFAULT_MAT
    prefix: str = None
    outdir: str = 'output'
    anchor_date: str = None
    skygrid: SkyGridConfig = field(default_factory=SkyGridConfig)
    beast: BeastConfig = field(default_factory=BeastConfig)
    convergence: ConvergenceConfig = field(default_factory=ConvergenceConfig)
    postprocess: PostprocessConfig = field(default_factory=PostprocessConfig)

    @classmethod
    def from_dict(cls, d):
        sg = SkyGridConfig.from_dict(d.get('skygrid'))
        anchor = d.get('anchor_date')
        if anchor and not sg.anchor_date:
            sg.anchor_date = anchor
        return cls(
            alignment=d.get('alignment'),
            template=d.get('template'),
            model=d.get('model', DEFAULT_MODEL),
            mat=d.get('mat', DEFAULT_MAT),
            prefix=d.get('prefix'),
            outdir=d.get('outdir', 'output'),
            anchor_date=anchor or sg.anchor_date,
            skygrid=sg,
            beast=BeastConfig.from_dict(d.get('beast')),
            convergence=ConvergenceConfig.from_dict(d.get('convergence')),
            postprocess=PostprocessConfig.from_dict(d.get('postprocess')),
        )

    @classmethod
    def from_yaml(cls, path):
        if yaml is None:
            print("ERROR: PyYAML is required to read config files.", file=sys.stderr)
            print("  Install it with: pip install pyyaml", file=sys.stderr)
            sys.exit(1)
        with open(path) as f:
            d = yaml.safe_load(f)
        return cls.from_dict(d or {})

    def resolve_template_path(self):
        """Get the template path: explicit template overrides model-based selection."""
        if self.template:
            return self.template
        return resolve_template(self.model)

    def to_dict(self):
        def _clean(obj):
            if isinstance(obj, dict):
                return {k: _clean(v) for k, v in obj.items() if v is not None}
            if isinstance(obj, list):
                return [_clean(v) for v in obj]
            return obj
        return _clean(asdict(self))

    def to_yaml(self, path):
        if yaml is None:
            print("ERROR: PyYAML is required to write config files.", file=sys.stderr)
            sys.exit(1)
        with open(path, 'w') as f:
            yaml.dump(self.to_dict(), f, default_flow_style=False, sort_keys=False)

    def validate(self):
        errors = []
        if not self.alignment:
            errors.append("'alignment' is required — path to your FASTA alignment")
        elif not Path(self.alignment).exists():
            errors.append(f"Alignment file not found: {self.alignment}")

        if not self.template and self.model not in VALID_MODELS:
            errors.append(f"'model' must be one of: {', '.join(VALID_MODELS)} "
                          f"(got '{self.model}')")

        if not self.prefix:
            errors.append("'prefix' is required — name for your output files (e.g., 'BDBV2026.drc')")

        needs_skygrid = (self.model == 'skygrid') or (
            self.template and 'SG' in self.template)
        if needs_skygrid and not self.anchor_date:
            errors.append("'anchor_date' is required for SkyGrid model (e.g., '2025-11-08')")

        if self.beast.chain_length < 1_000_000:
            print(f"  WARNING: chain_length ({self.beast.chain_length:,}) is very short — "
                  f"typical runs need at least 100M states", file=sys.stderr)

        if self.beast.checkpoint_every > self.beast.chain_length:
            errors.append(f"checkpoint_every ({self.beast.checkpoint_every:,}) is larger than "
                          f"chain_length ({self.beast.chain_length:,}) — "
                          f"you won't get any convergence checks during the run")

        if self.postprocess.burnin < 0 or self.postprocess.burnin >= 1:
            errors.append(f"burnin ({self.postprocess.burnin}) must be between 0 and 1")

        if errors:
            print("\nConfig errors:", file=sys.stderr)
            for e in errors:
                print(f"  - {e}", file=sys.stderr)
            print(file=sys.stderr)
        return errors


# ── Manifest ─────────────────────────────────────────────────────────

def file_sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(65536), b''):
            h.update(chunk)
    return h.hexdigest()


def count_fasta_sequences(path):
    count = 0
    with open(path) as f:
        for line in f:
            if line.startswith('>'):
                count += 1
    return count


def write_manifest(config, outdir, extra=None):
    """Write a run manifest for provenance tracking."""
    manifest = {
        'pipeline': 'bdbv-pipeline-part2',
        'created': datetime.now().isoformat(),
        'config': config.to_dict(),
    }

    if config.alignment and Path(config.alignment).exists():
        manifest['alignment'] = {
            'path': str(config.alignment),
            'sha256': file_sha256(config.alignment),
            'num_sequences': count_fasta_sequences(config.alignment),
        }

    tpl_path = config.resolve_template_path()
    if tpl_path and Path(tpl_path).exists():
        manifest['template'] = {
            'path': str(tpl_path),
            'sha256': file_sha256(tpl_path),
        }

    if extra:
        manifest.update(extra)

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    manifest_path = outdir / f'{config.prefix}.manifest.json'
    with open(manifest_path, 'w') as f:
        json.dump(manifest, f, indent=2)
    print(f"Wrote run manifest: {manifest_path}")
    return manifest_path
