#!/usr/bin/env python3
"""Validate saved run state before reusing checkpoints; invalidate before updating it."""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
from metadata_io import read_metadata_table, read_trait_table


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def prepare(outdir, metadata, source_root, settings, start_pass, traits=None):
    outdir, source_root = Path(outdir), Path(source_root)
    rows, samples, labels = read_metadata_table(metadata)
    if traits:
        supplied = read_trait_table(traits)
        mismatched = [sid for sid, sample in samples.items() if supplied.get(sid) != sample['trait']]
        if mismatched:
            raise ValueError('Trait table differs from existing metadata; regenerate metadata with '
                             '--make-metadata before restarting from Pass I. Samples: ' + ', '.join(mismatched[:10]))
    inputs = []
    for path, sid, trait in sorted(rows):
        file = Path(path).resolve()
        if not file.is_file():
            raise ValueError(f'Missing read file: {file}')
        stat = file.stat()
        inputs.append([str(file), sid, trait, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns])
    sources = [source_root/'BiTUGA.sh']
    sources += sorted((source_root/'bin').glob('*.py')) + sorted((source_root/'bin').glob('*.sh'))
    sources += sorted(p for p in (source_root/'src').rglob('*')
                      if p.suffix in {'.cpp', '.hpp', '.h', '.mk'} and 'external' not in p.parts)
    for name in ('kmc', 'kmc_tools', 'bcalm', 'merge2stats', 'nt_mini_matcher.x',
                 'postprocess_minimatcher', 'merge_matches'):
        if (source_root/'bin'/name).is_file():
            sources.append(source_root/'bin'/name)
    code = hashlib.sha256(''.join(f'{p.relative_to(source_root)}:{digest(p)}\n'
                                 for p in sources).encode()).hexdigest()
    stages = {str(i): {} for i in range(1, 6)}
    for stage, key, value in settings:
        stages[stage][key] = value
    current = {'schema': 1, 'inputs': inputs, 'code': code, 'settings': stages}
    logging = outdir/'logging'
    logging.mkdir(parents=True, exist_ok=True)
    manifest = logging/'run_state.json'
    markers = [logging/f'.pass{i}.done' for i in range(1, 6)]
    completed = [i for i, marker in enumerate(markers, 1) if marker.exists()]
    earliest = None
    if completed:
        try:
            previous = json.loads(manifest.read_text())
        except (OSError, ValueError):
            previous = {}
        if any(previous.get(k) != current[k] for k in ('schema', 'inputs', 'code')):
            earliest = 1
        else:
            changes = [i for i in range(1, 6)
                       if previous.get('settings', {}).get(str(i)) != stages[str(i)]]
            earliest = min(changes) if changes else None
        if earliest is not None and not (1 <= start_pass <= earliest):
            raise ValueError(f'Inputs, pipeline or parameters changed (or legacy checkpoints have no '
                             f'verifiable run state). Restart with --start-pass {earliest} or use a new '
                             'output directory; no existing checkpoints were changed.')
    # Missing artifacts also invalidate a "done" marker. Never silently rerun only downstream stages.
    expected = {
        1: [outdir/'results/pooled_kmc_files'/f'pooled_{t}{ext}' for t in labels for ext in ('.kmc_pre', '.kmc_suf')],
        2: [outdir/'results/candidate_kmers.fasta'],
        3: [outdir/'results/unitigs.fa', outdir/'results/statistics/unitig_statistics.txt'],
        4: [outdir/'results/unitig_presence.tsv'],
        5: [outdir/'results/statistics/unitig_association_stats.txt',
            outdir/'results/statistics/unitig_association_details.tsv', outdir/'results/significant_unitigs.fa'],
    }
    for stage in completed:
        if start_pass and stage >= start_pass:
            continue
        for path in expected[stage]:
            if stage == 2 and path.with_suffix(path.suffix+'.gz').is_file():
                continue
            if not path.is_file():
                raise ValueError(f'Checkpoint for Pass {stage} has missing output {path}; '
                                 f'restart with --start-pass {stage}')
    # Removing markers first is crash-safe: a new manifest must not bless old outputs.
    if start_pass:
        for stage, marker in enumerate(markers, 1):
            if stage >= start_pass:
                marker.unlink(missing_ok=True)
    with tempfile.NamedTemporaryFile(mode='w', dir=logging, prefix='.run-state-', delete=False) as handle:
        json.dump(current, handle, indent=2)
        temporary = Path(handle.name)
    temporary.replace(manifest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--outdir', required=True)
    parser.add_argument('--metadata', required=True)
    parser.add_argument('--source-root', required=True)
    parser.add_argument('--traits')
    parser.add_argument('--start-pass', type=int, default=0)
    parser.add_argument('--setting', action='append', nargs=3, default=[])
    args = parser.parse_args()
    try:
        prepare(args.outdir, args.metadata, args.source_root, args.setting, args.start_pass, args.traits)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
