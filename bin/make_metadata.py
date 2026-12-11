#!/usr/bin/env python3
import argparse
import sys
import re
from pathlib import Path
from metadata_io import canonical_trait, read_trait_table, require_binary, write_metadata

UNCOMPRESSED_FACTOR = 3.0

def parse_args():
    script_path = Path(__file__).resolve()
    root_dir = script_path.parent.parent
    default_output = root_dir / "metadata.tsv"
    default_traits = root_dir / "trait_info.tsv"

    p = argparse.ArgumentParser(
        description="Generate metadata and size summary for FASTQ files."
    )
    p.add_argument(
        "-o", "--output",
        default=str(default_output),
        help=f"Path to metadata TSV output file (default: {default_output})"
    )
    p.add_argument(
        "-t", "--traits",
        default=str(default_traits),
        help=f"Path to trait info file (TSV/CSV/TXT). Default: {default_traits}"
    )
    p.add_argument(
        "--exclude",
        nargs="*",
        default=[],
        help="Sample IDs to exclude completely (space- or comma-separated list)."
    )
    p.add_argument(
        "-d", "--dirs",
        nargs="+",
        action="append",
        required=False,
        help="One or more directories containing FASTQ/FASTQ.GZ files. (Deprecated, use --input-dir.)"
    )
    p.add_argument(
        "--input-dir",
        nargs="+",
        action="append",
        required=False,
        help="One or more directories containing FASTQ/FASTQ.GZ files (can be given multiple times)."
    )
    args = p.parse_args()

    dirs = []
    for group in args.dirs or []:
        dirs.extend(group)
    for group in args.input_dir or []:
        dirs.extend(group)
    if not dirs:
        p.error("At least one --input-dir (or --dirs) is required.")
    args.dirs = dirs
    return args

def iter_fastq_files(base_dirs):
    seen = set()
    patterns = ("*.fastq", "*.fastq.gz", "*.fq", "*.fq.gz")
    for d in base_dirs:
        dpath = Path(d)
        if not dpath.is_dir():
            raise ValueError(f"Read directory does not exist: {dpath}")
        for pattern in patterns:
            for f in dpath.glob(pattern):
                rf = f.resolve()
                if rf in seen:
                    continue
                seen.add(rf)
                yield rf

def guess_sample_id(filename: str, known_ids) -> str:
    """Match complete IDs at filename boundaries; reject ambiguous assignments."""
    stem = re.sub(r"\.(fastq|fq)(\.gz)?$", "", Path(filename).name, flags=re.IGNORECASE)
    matches = [sid for sid in known_ids if re.search(
        r"(?<![A-Za-z0-9])" + re.escape(sid) + r"(?![A-Za-z0-9])", stem, re.IGNORECASE)]
    if len(matches) != 1:
        raise ValueError(f"Read filename {filename!r}: expected one sample ID, matched {matches}")
    return matches[0]

def sample_sort_key(sample_id: str):
    match = re.fullmatch(r"[A-Za-z]*([0-9]+)", sample_id)
    return (0, int(match.group(1)), sample_id) if match else (1, 0, sample_id)

def build_trait_mapping(pairs):
    mapping = {trait: canonical_trait(trait) for _, trait in pairs}
    require_binary(mapping)
    return mapping


def read_traits(path: Path):
    try:
        return read_trait_table(path)
    except (ValueError, OSError) as exc:
        raise SystemExit(str(exc)) from exc

def parse_excludes(raw_list):
    ids = set()
    for token in raw_list:
        for part in token.replace(",", " ").split():
            part = part.strip()
            if part:
                ids.add(part)
    return ids

def main():
    args = parse_args()
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    trait_path = Path(args.traits)
    traits = read_traits(trait_path)
    known_ids = set(traits.keys())

    excluded_ids = parse_excludes(args.exclude)

    rows = []
    sizes = {}

    fastq_files = list(iter_fastq_files(args.dirs))
    total_bytes = sum(f.stat().st_size for f in fastq_files)
    total_gb = total_bytes / 1e9
    print(f"[INFO] Scanning {len(fastq_files)} FASTQ files (~{total_gb:.2f} GB compressed) to "
          "collect paths and sizes...", file=sys.stderr)

    for f in fastq_files:
        sample_id = guess_sample_id(f.name, known_ids)
        if sample_id in excluded_ids:
            continue
        trait = traits[sample_id]

        size_bytes = f.stat().st_size
        is_gz = "".join(f.suffixes).endswith(".gz")

        if sample_id not in sizes:
            sizes[sample_id] = {
                "n_files": 0,
                "compressed_bytes": 0.0,
                "uncompressed_est_bytes": 0.0,
            }

        sizes[sample_id]["n_files"] += 1
        sizes[sample_id]["compressed_bytes"] += size_bytes
        if is_gz:
            sizes[sample_id]["uncompressed_est_bytes"] += size_bytes * UNCOMPRESSED_FACTOR
        else:
            sizes[sample_id]["uncompressed_est_bytes"] += size_bytes

        rows.append((str(f), sample_id, trait))

    rows.sort(key=lambda r: (sample_sort_key(r[1]), r[0]))

    require_binary({sid: trait for _, sid, trait in rows})
    write_metadata(out_path, rows)

    sizes_path = out_path.with_name(out_path.stem + "_sizes.tsv")
    with sizes_path.open("w", encoding="utf-8") as s_f:
        s_f.write("sample_id\tn_files\ttotal_GB\test_uncompressed_GB\n")
        total_files = 0
        total_comp_bytes = 0.0
        total_uncomp_bytes = 0.0

        for sample_id in sorted(sizes.keys(), key=sample_sort_key):
            info = sizes[sample_id]
            n_files = info["n_files"]
            comp_gb = info["compressed_bytes"] / 1e9
            uncomp_gb = info["uncompressed_est_bytes"] / 1e9
            total_files += n_files
            total_comp_bytes += info["compressed_bytes"]
            total_uncomp_bytes += info["uncompressed_est_bytes"]
            s_f.write(f"{sample_id}\t{n_files}\t{comp_gb:.3f}\t{uncomp_gb:.3f}\n")

        total_comp_gb = total_comp_bytes / 1e9
        total_uncomp_gb = total_uncomp_bytes / 1e9
        s_f.write(f"TOTAL\t{total_files}\t{total_comp_gb:.3f}\t{total_uncomp_gb:.3f}\n")

    print(f"Metadata written to: {out_path.name} ({len(rows)} rows)", file=sys.stderr)
    print(f"Size summary written to: {sizes_path.name} ({len(sizes)} samples)", file=sys.stderr)
if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as exc:
        raise SystemExit(str(exc)) from exc
