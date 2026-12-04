#!/usr/bin/env python3
"""tracer-cli: Command-line demographic reconstruction from BEAST log files."""

import argparse
import math
import sys
import xml.etree.ElementTree as ET
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np


# ---------------------------------------------------------------------------
# BEAST XML parsing
# ---------------------------------------------------------------------------

def parse_beast_xml(filepath):
    """Extract demographic model parameters from a BEAST XML file."""
    filepath = Path(filepath)
    if not filepath.exists():
        sys.exit(f"Error: XML file not found: {filepath}")

    tree = ET.parse(filepath)
    root = tree.getroot()
    params = {}

    # Age of youngest tip: max date value with direction="forwards"
    dates = root.findall(".//taxa/taxon/date[@direction='forwards']")
    if dates:
        params["age_of_youngest"] = max(float(d.get("value")) for d in dates)

    # Root height trace name
    rh = root.find(".//treeHeightStatistic[@id]")
    if rh is not None:
        params["root_height"] = rh.get("id")

    # SkyGrid parameters
    sg = root.find(".//gmrfSkyGridLikelihood")
    if sg is not None:
        params["model"] = "skygrid"
        pop_param = sg.find("populationSizes/parameter[@id]")
        if pop_param is not None:
            params["popsize"] = pop_param.get("id")
        cutoff_param = sg.find("cutOff/parameter[@id]")
        if cutoff_param is not None:
            params["cutoff"] = cutoff_param.get("id")

    # Exponential growth parameters
    eg = root.find(".//exponentialGrowth")
    if eg is not None:
        params["model"] = "exponential"
        pop_param = eg.find("populationSize/parameter[@id]")
        if pop_param is not None:
            params["popsize"] = pop_param.get("id")
        gr_param = eg.find("growthRate/parameter[@id]")
        if gr_param is not None:
            params["growth_rate"] = gr_param.get("id")

    # Logistic growth parameters
    lg = root.find(".//logisticGrowth")
    if lg is not None:
        params["model"] = "logistic"
        pop_param = lg.find("populationSize/parameter[@id]")
        if pop_param is not None:
            params["popsize"] = pop_param.get("id")
        gr_param = lg.find("growthRate/parameter[@id]")
        if gr_param is not None:
            params["growth_rate"] = gr_param.get("id")
        t50_param = lg.find("t50/parameter[@id]")
        if t50_param is not None:
            params["t50"] = t50_param.get("id")

    # Doubling time (logged separately)
    dt_elem = root.find(".//doublingTime[@id]")
    if dt_elem is not None:
        params["doubling_time"] = dt_elem.get("id")

    return params


# ---------------------------------------------------------------------------
# Log file parsing
# ---------------------------------------------------------------------------

def parse_log_file(filepath):
    """Parse a BEAST log file. Returns (header_names, data_dict)."""
    filepath = Path(filepath)
    if not filepath.exists():
        sys.exit(f"Error: file not found: {filepath}")

    header = None
    rows = []

    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("["):
                continue
            tokens = line.split("\t")
            if header is None:
                header = tokens
            else:
                try:
                    rows.append([float(x) for x in tokens])
                except ValueError:
                    continue

    if header is None or len(rows) == 0:
        sys.exit(f"Error: no data found in {filepath}")

    data = np.array(rows)
    data_dict = {}
    for i, name in enumerate(header):
        data_dict[name] = data[:, i]

    return header, data_dict


def apply_burnin(data_dict, burnin_pct):
    """Discard the first burnin_pct% of samples."""
    n = len(next(iter(data_dict.values())))
    discard = int(n * burnin_pct / 100.0)
    kept = n - discard
    trimmed = {}
    for k, v in data_dict.items():
        trimmed[k] = v[discard:]
    return trimmed, n, discard, kept


def load_traces(log_files, burnin_pct):
    """Load and concatenate traces from one or more log files."""
    all_data = None
    header = None
    total_raw = 0
    total_discarded = 0
    file_summaries = []

    for filepath in log_files:
        h, data_dict = parse_log_file(filepath)
        if header is None:
            header = h
        else:
            if set(h) != set(header):
                missing = set(header) - set(h)
                extra = set(h) - set(header)
                msg = f"Warning: parameter mismatch in {filepath}."
                if missing:
                    msg += f" Missing: {missing}."
                if extra:
                    msg += f" Extra: {extra}."
                print(msg, file=sys.stderr)

        trimmed, raw, discarded, kept = apply_burnin(data_dict, burnin_pct)
        total_raw += raw
        total_discarded += discarded
        file_summaries.append((filepath, raw, discarded, kept))

        if all_data is None:
            all_data = trimmed
        else:
            for k in all_data:
                if k in trimmed:
                    all_data[k] = np.concatenate([all_data[k], trimmed[k]])

    return header, all_data, file_summaries, total_raw, total_discarded


# ---------------------------------------------------------------------------
# Statistics
# ---------------------------------------------------------------------------

def compute_hpd(values, prob=0.95):
    """Compute the highest posterior density interval."""
    sorted_vals = np.sort(values)
    n = len(sorted_vals)
    interval_size = int(np.ceil(prob * n))

    if interval_size >= n:
        return sorted_vals[0], sorted_vals[-1]

    widths = sorted_vals[interval_size:] - sorted_vals[:n - interval_size]
    best = np.argmin(widths)
    return sorted_vals[best], sorted_vals[best + interval_size]


def bin_statistics(bin_values):
    """Compute mean, median, 95% CI, 95% HPD for a set of values."""
    arr = np.array(bin_values)
    if len(arr) == 0:
        return float("nan"), float("nan"), float("nan"), float("nan"), float("nan"), float("nan")
    mean = np.mean(arr)
    median = np.median(arr)
    lower_ci = np.percentile(arr, 2.5)
    upper_ci = np.percentile(arr, 97.5)
    lower_hpd, upper_hpd = compute_hpd(arr, 0.95)
    return mean, median, lower_ci, upper_ci, lower_hpd, upper_hpd


# ---------------------------------------------------------------------------
# Demographic models
# ---------------------------------------------------------------------------

def exponential_demographic(t, n0, growth_rate):
    """N(t) = N0 * exp(-r * t), t is time backward from present."""
    return n0 * np.exp(-growth_rate * t)


def logistic_demographic(t, n0, growth_rate, t50):
    """Logistic growth model matching Tracer/jebl formulation."""
    c = 1.0 / (np.exp(growth_rate * t50) - 2.0)
    return n0 * (1.0 + c) * np.exp(-growth_rate * t) / (c + np.exp(-growth_rate * t))


# ---------------------------------------------------------------------------
# Time axis
# ---------------------------------------------------------------------------

def compute_time_axis(data_dict, args):
    """Compute maxHeight, time range, bin positions, and TMRCA stats."""
    tmrca_stats = None

    if args.max_height_value is not None:
        max_height = args.max_height_value
    else:
        root_vals = data_dict[args.root_height]
        tmrca_median = np.median(root_vals)
        tmrca_mean = np.mean(root_vals)
        tmrca_lower, tmrca_upper = compute_hpd(root_vals, 0.95)
        tmrca_stats = {
            "mean": tmrca_mean,
            "median": tmrca_median,
            "lower_hpd": tmrca_lower,
            "upper_hpd": tmrca_upper,
        }

        stat_map = {
            "lower95": tmrca_lower,
            "median": tmrca_median,
            "mean": tmrca_mean,
            "upper95": tmrca_upper,
        }
        max_height = stat_map[args.max_height_stat]

    age = args.age_of_youngest

    if args.min_time is not None and args.max_time is not None:
        min_time = args.min_time
        max_time = args.max_time
    elif age > 0.0:
        min_time = age - max_height
        max_time = age
    else:
        min_time = 0.0
        max_time = max_height

    n_bins = args.bins
    delta = (max_time - min_time) / (n_bins - 1)
    time_points = np.array([min_time + i * delta for i in range(n_bins)])

    return max_height, min_time, max_time, delta, time_points, tmrca_stats


def tmrca_for_plot(tmrca_stats, age):
    """Convert TMRCA stats to the plot time axis."""
    if tmrca_stats is None:
        return None
    if age > 0.0:
        return {
            "median": age - tmrca_stats["median"],
            "lower_hpd": age - tmrca_stats["upper_hpd"],
            "upper_hpd": age - tmrca_stats["lower_hpd"],
        }
    else:
        return {
            "median": tmrca_stats["median"] - age,
            "lower_hpd": tmrca_stats["lower_hpd"] - age,
            "upper_hpd": tmrca_stats["upper_hpd"] - age,
        }


# ---------------------------------------------------------------------------
# Reconstructions
# ---------------------------------------------------------------------------

def reconstruct_parametric(data_dict, args, demo_func, param_names):
    """Generic parametric reconstruction (exponential, logistic)."""
    max_height, min_time, max_time, delta, time_points, tmrca_stats = compute_time_axis(data_dict, args)
    age = args.age_of_youngest
    n_bins = args.bins
    n_samples = len(data_dict[param_names[0]])

    bins = [[] for _ in range(n_bins)]

    for i in range(n_samples):
        params = [data_dict[p][i] for p in param_names]

        if age > 0.0:
            height = age - max_time
        else:
            height = age

        for k in range(n_bins):
            if 0.0 <= height <= max_height:
                val = demo_func(height, *params)
                bins[k].append(val)
            height += delta

    stats = [bin_statistics(b) for b in bins]
    return time_points, stats, tmrca_stats


def reconstruct_exponential(data_dict, args):
    """Exponential growth reconstruction."""
    popsize_trace = args.popsize
    if args.growth_rate:
        rate_trace = args.growth_rate
        use_doubling = False
    else:
        rate_trace = args.doubling_time
        use_doubling = True

    if popsize_trace not in data_dict:
        sys.exit(f"Error: trace '{popsize_trace}' not found in log file")
    if rate_trace not in data_dict:
        sys.exit(f"Error: trace '{rate_trace}' not found in log file")

    if use_doubling:
        data_dict = dict(data_dict)
        data_dict["_growth_rate_"] = np.log(2.0) / data_dict[rate_trace]
        rate_key = "_growth_rate_"
    else:
        rate_key = rate_trace

    def demo(t, n0, r):
        return exponential_demographic(t, n0, r)

    return reconstruct_parametric(data_dict, args, demo, [popsize_trace, rate_key])


def reconstruct_logistic(data_dict, args):
    """Logistic growth reconstruction."""
    popsize_trace = args.popsize
    t50_trace = args.t50

    if args.growth_rate:
        rate_trace = args.growth_rate
        use_doubling = False
    else:
        rate_trace = args.doubling_time
        use_doubling = True

    for name in [popsize_trace, rate_trace, t50_trace]:
        if name not in data_dict:
            sys.exit(f"Error: trace '{name}' not found in log file")

    if use_doubling:
        data_dict = dict(data_dict)
        data_dict["_growth_rate_"] = np.log(2.0) / data_dict[rate_trace]
        rate_key = "_growth_rate_"
    else:
        rate_key = rate_trace

    def demo(t, n0, r, t50):
        return logistic_demographic(t, n0, r, t50)

    return reconstruct_parametric(data_dict, args, demo, [popsize_trace, rate_key, t50_trace])


def reconstruct_skygrid(data_dict, args):
    """SkyGrid reconstruction — one point per grid point, like Tracer."""
    prefix = args.popsize
    cutoff_trace = args.cutoff

    if cutoff_trace not in data_dict:
        sys.exit(f"Error: trace '{cutoff_trace}' not found in log file")

    popsize_names = []
    i = 1
    while f"{prefix}{i}" in data_dict:
        popsize_names.append(f"{prefix}{i}")
        i += 1

    if not popsize_names:
        sys.exit(f"Error: no traces found matching '{prefix}1', '{prefix}2', etc.")

    num_grid_points = len(popsize_names)
    grid_height = data_dict[cutoff_trace][0]
    age = args.age_of_youngest
    grid_delta = grid_height / (num_grid_points - 1)

    # TMRCA stats (still needed for plot annotation)
    tmrca_stats = None
    root_vals = data_dict[args.root_height]
    tmrca_median = np.median(root_vals)
    tmrca_mean = np.mean(root_vals)
    tmrca_lower, tmrca_upper = compute_hpd(root_vals, 0.95)
    tmrca_stats = {
        "mean": tmrca_mean,
        "median": tmrca_median,
        "lower_hpd": tmrca_lower,
        "upper_hpd": tmrca_upper,
    }

    # Compute stats directly at each grid point
    time_points = []
    stats = []
    for grid_idx in range(num_grid_points):
        if age > 0.0:
            t = age - grid_idx * grid_delta
        else:
            t = grid_idx * grid_delta

        log_pop = np.array(data_dict[popsize_names[grid_idx]])
        pop_vals = np.exp(log_pop)
        time_points.append(t)
        stats.append(bin_statistics(pop_vals))

    time_points = np.array(time_points)
    return time_points, stats, tmrca_stats


# ---------------------------------------------------------------------------
# Decimal year <-> date conversion
# ---------------------------------------------------------------------------

def decimal_year_to_date(decimal_year):
    """Convert a decimal year to a datetime object."""
    year = int(decimal_year)
    remainder = decimal_year - year
    start = datetime(year, 1, 1)
    year_length = (datetime(year + 1, 1, 1) - start).total_seconds()
    dt = start + timedelta(seconds=remainder * year_length)
    return dt


def decimal_year_to_epoch_ms(decimal_year):
    """Convert a decimal year to epoch milliseconds."""
    dt = decimal_year_to_date(decimal_year)
    epoch = datetime(1970, 1, 1)
    return int((dt - epoch).total_seconds() * 1000)


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

def write_tsv(time_points, stats, age_of_youngest, output_file):
    """Write reconstruction results as TSV."""
    if output_file is None:
        f = sys.stdout
    else:
        f = open(output_file, "w")

    try:
        if age_of_youngest > 0.0:
            f.write("time\tdate\tdatetime\tmilliseconds\tmean\tmedian\tlower_95_CI\tupper_95_CI\tlower_95_HPD\tupper_95_HPD\n")
        else:
            f.write("time\tmean\tmedian\tlower_95_CI\tupper_95_CI\tlower_95_HPD\tupper_95_HPD\n")

        indices = range(len(time_points))
        if age_of_youngest > 0.0:
            indices = reversed(indices)

        for i in indices:
            t = time_points[i]
            mean, median, lower_ci, upper_ci, lower_hpd, upper_hpd = stats[i]
            if age_of_youngest > 0.0:
                dt = decimal_year_to_date(t)
                date_str = dt.strftime("%Y-%m-%d")
                datetime_str = dt.strftime("%Y-%m-%dT%H:%M")
                ms = decimal_year_to_epoch_ms(t)
                f.write(f"{t:.6f}\t{date_str}\t{datetime_str}\t{ms}\t{mean:.6g}\t{median:.6g}\t{lower_ci:.6g}\t{upper_ci:.6g}\t{lower_hpd:.6g}\t{upper_hpd:.6g}\n")
            else:
                f.write(f"{t:.6f}\t{mean:.6g}\t{median:.6g}\t{lower_ci:.6g}\t{upper_ci:.6g}\t{lower_hpd:.6g}\t{upper_hpd:.6g}\n")
    finally:
        if f is not sys.stdout:
            f.close()


def make_plot(time_points, stats, tmrca_stats, age_of_youngest, model_name, log_files, plot_file, linear_scale):
    """Generate a reconstruction figure."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.dates as mdates

    medians = [s[1] for s in stats]
    lower_hpd = [s[4] for s in stats]
    upper_hpd = [s[5] for s in stats]

    use_dates = age_of_youngest > 0.0
    if use_dates:
        x_values = [decimal_year_to_date(t) for t in time_points]
    else:
        x_values = time_points

    fig, ax = plt.subplots(figsize=(10, 6))

    ax.fill_between(x_values, lower_hpd, upper_hpd, color="steelblue", alpha=0.2, label="95% HPD")
    ax.plot(x_values, medians, color="steelblue", linewidth=2.0, label="Median")

    tmrca_plot = tmrca_for_plot(tmrca_stats, age_of_youngest)
    if tmrca_plot is not None:
        if use_dates:
            tmrca_median_x = decimal_year_to_date(tmrca_plot["median"])
            tmrca_lower_x = decimal_year_to_date(tmrca_plot["lower_hpd"])
            tmrca_upper_x = decimal_year_to_date(tmrca_plot["upper_hpd"])
        else:
            tmrca_median_x = tmrca_plot["median"]
            tmrca_lower_x = tmrca_plot["lower_hpd"]
            tmrca_upper_x = tmrca_plot["upper_hpd"]

        ax.axvline(tmrca_median_x, color="gray", linestyle="--", linewidth=1.0, label="Median TMRCA")
        ax.axvline(tmrca_lower_x, color="gray", linestyle=":", linewidth=0.8, label="95% HPD TMRCA")
        ax.axvline(tmrca_upper_x, color="gray", linestyle=":", linewidth=0.8)

        if use_dates:
            ax.set_xlim(left=tmrca_lower_x, right=decimal_year_to_date(age_of_youngest))
        else:
            ax.set_xlim(right=tmrca_plot["upper_hpd"])

    if use_dates:
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
        ax.xaxis.set_major_locator(mdates.AutoDateLocator())
        fig.autofmt_xdate(rotation=30, ha="right")
        ax.set_xlabel("Date")
    else:
        ax.set_xlabel("Time (backward from present)")

    if not linear_scale:
        ax.set_yscale("log")

    ax.set_ylabel("Population size")

    log_names = ", ".join(Path(f).name for f in log_files)
    ax.set_title(f"{model_name}: {log_names}")
    ax.legend(loc="best", framealpha=0.8)

    plt.tight_layout()
    plt.savefig(plot_file, dpi=150)
    plt.close()
    print(f"Figure saved to: {plot_file}", file=sys.stderr)


# ---------------------------------------------------------------------------
# Summary stats
# ---------------------------------------------------------------------------

def print_summary(file_summaries, total_raw, total_discarded, tmrca_stats, model_name, data_dict, param_names=None):
    """Print summary statistics to stderr."""
    print(f"\n{'='*60}", file=sys.stderr)
    print(f"  {model_name} Reconstruction Summary", file=sys.stderr)
    print(f"{'='*60}", file=sys.stderr)

    print(f"\nLog files loaded: {len(file_summaries)}", file=sys.stderr)
    for filepath, raw, discarded, kept in file_summaries:
        print(f"  {Path(filepath).name}: {raw} samples, {discarded} discarded ({kept} kept)", file=sys.stderr)
    total_kept = total_raw - total_discarded
    print(f"  Total samples used: {total_kept}", file=sys.stderr)

    if tmrca_stats is not None:
        print(f"\nTMRCA:", file=sys.stderr)
        print(f"  Median: {tmrca_stats['median']:.6g}", file=sys.stderr)
        print(f"  Mean:   {tmrca_stats['mean']:.6g}", file=sys.stderr)
        print(f"  95% HPD: [{tmrca_stats['lower_hpd']:.6g}, {tmrca_stats['upper_hpd']:.6g}]", file=sys.stderr)

    if param_names:
        print(f"\nParameter estimates (median):", file=sys.stderr)
        for name in param_names:
            if name in data_dict and not name.startswith("_"):
                vals = data_dict[name]
                med = np.median(vals)
                lo, hi = compute_hpd(vals, 0.95)
                print(f"  {name}: {med:.6g}  [95% HPD: {lo:.6g}, {hi:.6g}]", file=sys.stderr)

    print(f"\n{'='*60}\n", file=sys.stderr)


# ---------------------------------------------------------------------------
# List command
# ---------------------------------------------------------------------------

def detect_numbered_groups(header):
    """Detect groups of numbered traces like popSize1, popSize2, ..."""
    import re
    groups = {}
    for name in header:
        match = re.match(r"^(.+?)(\d+)$", name)
        if match:
            prefix = match.group(1)
            num = int(match.group(2))
            if prefix not in groups:
                groups[prefix] = []
            groups[prefix].append(num)

    result = []
    for prefix, nums in sorted(groups.items()):
        nums.sort()
        if len(nums) >= 2 and nums == list(range(nums[0], nums[-1] + 1)):
            result.append((prefix, nums[0], nums[-1], len(nums)))

    return result


def cmd_list(args):
    """List parameters in a log file."""
    header, data_dict = parse_log_file(args.log[0])

    print(f"Parameters in {args.log[0]}:")
    print(f"  {'Name':<50} {'Samples':>10}")
    print(f"  {'-'*50} {'-'*10}")
    for name in header:
        n = len(data_dict[name])
        print(f"  {name:<50} {n:>10}")

    groups = detect_numbered_groups(header)
    if groups:
        print(f"\nDetected numbered trace groups (for SkyGrid --popsize):")
        for prefix, first, last, count in groups:
            print(f"  {prefix}[{first}..{last}]  ({count} traces)")


# ---------------------------------------------------------------------------
# Subcommand handlers
# ---------------------------------------------------------------------------

def cmd_exponential(args):
    apply_xml_params(args)

    if args.root_height is None:
        sys.exit("Error: --root-height is required (provide via --xml or --root-height)")

    if not args.growth_rate and not args.doubling_time:
        sys.exit("Error: --growth-rate or --doubling-time is required (provide via --xml or CLI flag)")

    header, data_dict, file_summaries, total_raw, total_discarded = load_traces(args.log, args.burnin)

    for name in [args.popsize, args.root_height]:
        if name not in data_dict:
            sys.exit(f"Error: trace '{name}' not found in log file")

    rate_trace = args.growth_rate if args.growth_rate else args.doubling_time
    if rate_trace not in data_dict:
        sys.exit(f"Error: trace '{rate_trace}' not found in log file")

    time_points, stats, tmrca_stats = reconstruct_exponential(data_dict, args)

    param_names = [args.popsize, rate_trace]
    print_summary(file_summaries, total_raw, total_discarded, tmrca_stats,
                  "Exponential Growth", data_dict, param_names)

    write_tsv(time_points, stats, args.age_of_youngest, args.o)

    if not args.no_plot:
        plot_file = args.plot if args.plot else "reconstruction.png"
        make_plot(time_points, stats, tmrca_stats, args.age_of_youngest,
                  "Exponential Growth", args.log, plot_file, args.linear_scale)


def cmd_logistic(args):
    apply_xml_params(args)

    if args.root_height is None:
        sys.exit("Error: --root-height is required (provide via --xml or --root-height)")

    if not args.growth_rate and not args.doubling_time:
        sys.exit("Error: --growth-rate or --doubling-time is required (provide via --xml or CLI flag)")

    header, data_dict, file_summaries, total_raw, total_discarded = load_traces(args.log, args.burnin)

    for name in [args.popsize, args.t50, args.root_height]:
        if name not in data_dict:
            sys.exit(f"Error: trace '{name}' not found in log file")

    rate_trace = args.growth_rate if args.growth_rate else args.doubling_time
    if rate_trace not in data_dict:
        sys.exit(f"Error: trace '{rate_trace}' not found in log file")

    time_points, stats, tmrca_stats = reconstruct_logistic(data_dict, args)

    param_names = [args.popsize, rate_trace, args.t50]
    print_summary(file_summaries, total_raw, total_discarded, tmrca_stats,
                  "Logistic Growth", data_dict, param_names)

    write_tsv(time_points, stats, args.age_of_youngest, args.o)

    if not args.no_plot:
        plot_file = args.plot if args.plot else "reconstruction.png"
        make_plot(time_points, stats, tmrca_stats, args.age_of_youngest,
                  "Logistic Growth", args.log, plot_file, args.linear_scale)


def apply_xml_params(args):
    """Apply XML-derived parameters where CLI flags were not explicitly set."""
    if not args.xml:
        return
    xml_params = parse_beast_xml(args.xml)
    detected = []

    if args.root_height is None and "root_height" in xml_params:
        args.root_height = xml_params["root_height"]
        detected.append(f"root-height = {args.root_height}")

    if args.age_of_youngest == 0.0 and "age_of_youngest" in xml_params:
        args.age_of_youngest = xml_params["age_of_youngest"]
        detected.append(f"age-of-youngest = {args.age_of_youngest}")

    if hasattr(args, "popsize") and "popsize" in xml_params:
        default_prefixes = {"skygrid.logPopSize", "exponential.popSize", "logistic.popSize"}
        if args.popsize in default_prefixes:
            args.popsize = xml_params["popsize"]
            detected.append(f"popsize = {args.popsize}")

    if hasattr(args, "cutoff") and "cutoff" in xml_params:
        if args.cutoff == "skygrid.cutOff":
            args.cutoff = xml_params["cutoff"]
            detected.append(f"cutoff = {args.cutoff}")

    if hasattr(args, "t50") and "t50" in xml_params:
        if args.t50 == "logistic.t50":
            args.t50 = xml_params["t50"]
            detected.append(f"t50 = {args.t50}")

    if hasattr(args, "growth_rate") and not args.growth_rate and not getattr(args, "doubling_time", None):
        if "growth_rate" in xml_params:
            args.growth_rate = xml_params["growth_rate"]
            detected.append(f"growth-rate = {args.growth_rate}")

    if detected:
        print(f"XML auto-detected: {', '.join(detected)}", file=sys.stderr)


def cmd_skygrid(args):
    apply_xml_params(args)

    if args.root_height is None:
        sys.exit("Error: --root-height is required (provide via --xml or --root-height)")

    header, data_dict, file_summaries, total_raw, total_discarded = load_traces(args.log, args.burnin)

    if args.root_height not in data_dict:
        sys.exit(f"Error: trace '{args.root_height}' not found in log file")
    if args.cutoff not in data_dict:
        sys.exit(f"Error: trace '{args.cutoff}' not found in log file")

    time_points, stats, tmrca_stats = reconstruct_skygrid(data_dict, args)

    print_summary(file_summaries, total_raw, total_discarded, tmrca_stats,
                  "Bayesian SkyGrid", data_dict)

    write_tsv(time_points, stats, args.age_of_youngest, args.o)

    if not args.no_plot:
        plot_file = args.plot if args.plot else "reconstruction.png"
        make_plot(time_points, stats, tmrca_stats, args.age_of_youngest,
                  "Bayesian SkyGrid", args.log, plot_file, args.linear_scale)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def add_common_args(parser):
    parser.add_argument("--log", nargs="+", required=True, help="BEAST log file(s)")
    parser.add_argument("--xml", default=None, help="BEAST XML file to auto-detect parameters")
    parser.add_argument("--burnin", type=float, default=10.0, help="Burnin percentage (default: 10)")
    parser.add_argument("--root-height", default=None, help="Trace name for root height (auto-detected from XML)")
    parser.add_argument("--max-height-stat", default="upper95",
                        choices=["lower95", "median", "mean", "upper95"],
                        help="Stat of root height for time bound (default: upper95)")
    parser.add_argument("--max-height-value", type=float, default=None,
                        help="Fixed max height value (overrides --max-height-stat)")
    parser.add_argument("--bins", type=int, default=100, help="Number of time bins (default: 100)")
    parser.add_argument("--min-time", type=float, default=None, help="Manual minimum time for bins")
    parser.add_argument("--max-time", type=float, default=None, help="Manual maximum time for bins")
    parser.add_argument("--age-of-youngest", type=float, default=0.0,
                        help="Age of youngest tip. 0=backward time; >0=forward calendar time (default: 0)")
    parser.add_argument("-o", default=None, help="Output TSV file (default: stdout)")
    parser.add_argument("--plot", default=None, help="Plot filename (default: reconstruction.png)")
    parser.add_argument("--no-plot", action="store_true", help="Skip figure generation")
    parser.add_argument("--linear-scale", action="store_true", help="Use linear y-axis instead of log scale")


def add_rate_args(parser):
    rate_group = parser.add_mutually_exclusive_group(required=False)
    rate_group.add_argument("--growth-rate", default=None, help="Trace name for growth rate")
    rate_group.add_argument("--doubling-time", default=None, help="Trace name for doubling time")


def main():
    parser = argparse.ArgumentParser(
        prog="tracer-cli",
        description="Command-line demographic reconstruction from BEAST log files",
    )
    subparsers = parser.add_subparsers(dest="command", help="Reconstruction type")

    # list
    list_parser = subparsers.add_parser("list", help="List parameters in a log file")
    list_parser.add_argument("--log", nargs="+", required=True, help="BEAST log file(s)")

    # exponential
    exp_parser = subparsers.add_parser("exponential", help="Exponential growth reconstruction")
    add_common_args(exp_parser)
    exp_parser.add_argument("--popsize", default="exponential.popSize",
                            help="Trace name for population size (default: exponential.popSize)")
    add_rate_args(exp_parser)

    # logistic
    log_parser = subparsers.add_parser("logistic", help="Logistic growth reconstruction")
    add_common_args(log_parser)
    log_parser.add_argument("--popsize", default="logistic.popSize",
                            help="Trace name for population size (default: logistic.popSize)")
    log_parser.add_argument("--t50", default="logistic.t50",
                            help="Trace name for logistic t50 (default: logistic.t50)")
    add_rate_args(log_parser)

    # skygrid
    sg_parser = subparsers.add_parser("skygrid", help="Bayesian SkyGrid reconstruction")
    add_common_args(sg_parser)
    sg_parser.add_argument("--popsize", default="skygrid.logPopSize",
                           help="Prefix for popSize traces (default: skygrid.logPopSize)")
    sg_parser.add_argument("--cutoff", default="skygrid.cutOff",
                           help="Trace name for grid cutoff (default: skygrid.cutOff)")

    args = parser.parse_args()

    if args.command is None:
        parser.print_help()
        sys.exit(1)

    if args.command == "list":
        cmd_list(args)
    elif args.command == "exponential":
        cmd_exponential(args)
    elif args.command == "logistic":
        cmd_logistic(args)
    elif args.command == "skygrid":
        cmd_skygrid(args)


if __name__ == "__main__":
    main()
