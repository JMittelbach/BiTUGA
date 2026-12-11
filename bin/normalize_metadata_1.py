#!/usr/bin/env python3
import argparse
from collections import Counter
from pathlib import Path
from metadata_io import read_metadata_table, write_metadata


def main():
    parser = argparse.ArgumentParser(description='Validate metadata without guessing trait labels.')
    parser.add_argument('--in', dest='inp', required=True)
    parser.add_argument('--output', help='Optional normalized TSV; input is otherwise left unchanged')
    parser.add_argument('--emit-sample-trait')
    parser.add_argument('--emit-sample-paths')
    parser.add_argument('--summary', action='store_true')
    args = parser.parse_args()
    try:
        rows, samples, traits = read_metadata_table(args.inp)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    if args.summary:
        counts = Counter(info['trait'] for info in samples.values())
        t0, t1 = sorted(traits, key=lambda t: (-counts[t], t))
        print(f'{t0}\t{counts[t0]}\t{t1}\t{counts[t1]}')
    if args.output:
        write_metadata(args.output, rows)
    if args.emit_sample_trait:
        Path(args.emit_sample_trait).write_text(''.join(
            f"{sid}\t{samples[sid]['trait']}\n" for sid in sorted(samples)))
    if args.emit_sample_paths:
        folder = Path(args.emit_sample_paths)
        folder.mkdir(parents=True, exist_ok=True)
        for sid, info in samples.items():
            (folder / sid).write_text(''.join(p+'\n' for p in info['paths']))


if __name__ == '__main__':
    main()
