"""Resolve read layout without treating file count as evidence for pairing."""
import argparse
import gzip
from pathlib import Path
import re
from metadata_io import read_metadata_table


def mate_key(path):
    path = Path(path)
    stem = re.sub(r'\.(?:fastq|fq)(?:\.gz)?$', '', path.name, flags=re.I)
    if stem == path.name:
        return None
    match = re.search(r'([._-])R([12])(?=([._-]\d+)?$)', stem, re.I)
    if match is None:
        match = re.search(r'([._-])([12])$', stem)
    if match is None:
        return None
    return (str(path.parent / (stem[:match.start(2)] + '?' + stem[match.end(2):])),
            int(match.group(2)))


def read_ids(path, limit=100):
    opener = gzip.open if str(path).lower().endswith('.gz') else open
    with opener(path, 'rt') as handle:
        for _ in range(limit):
            header = handle.readline()
            if not header:
                return
            sequence, plus, quality = (handle.readline().rstrip('\r\n') for _ in range(3))
            if not header.startswith('@') or not plus.startswith('+') or not sequence or len(sequence) != len(quality):
                raise ValueError(f'Invalid four-line FASTQ record in {path}')
            fields = header[1:].split()
            if not fields:
                raise ValueError(f'Missing read ID in {path}')
            name = fields[0]
            mate = None
            if name.endswith(('/1', '/2')):
                mate, name = int(name[-1]), name[:-2]
            if len(fields) > 1 and re.match(r'^[12]:', fields[1]):
                illumina_mate = int(fields[1][0])
                if mate is not None and mate != illumina_mate:
                    raise ValueError(f'Conflicting mate markers in {path}')
                mate = illumina_mate
            yield name, mate


def check_pair(first, second):
    # Bounded preflight: detect wrong files/order without an extra full read pass.
    a, b = list(read_ids(first)), list(read_ids(second))
    if not a or len(a) != len(b):
        raise ValueError(f'Empty or unequal mate-file previews: {first}, {second}')
    for (name_a, mate_a), (name_b, mate_b) in zip(a, b):
        if name_a != name_b or mate_a not in (None, 1) or mate_b not in (None, 2):
            raise ValueError(f'Mate read IDs/order disagree: {first}, {second} ({name_a}, {name_b})')


def resolve_layout(paths, mode='auto'):
    if mode not in {'auto', 'single', 'paired'} or not paths:
        raise ValueError('Require read files and read layout auto, single or paired')
    paths = [str(Path(p).resolve()) for p in paths]
    if mode == 'single':
        return False, paths
    keys = [mate_key(p) for p in paths]
    if mode == 'auto' and len(paths) == 1 and keys[0] is None:
        return False, paths
    if any(key is not None for key in keys):
        if not all(key is not None for key in keys):
            raise ValueError('Mixed named mates and unassigned files; use --read-layout single for independent reads')
        pairs = {}
        for path, (key, mate) in zip(paths, keys):
            if mate in pairs.setdefault(key, {}):
                raise ValueError(f'Duplicate R{mate} for {key}')
            pairs[key][mate] = path
        if any(set(pair) != {1, 2} for pair in pairs.values()):
            raise ValueError('Incomplete R1/R2 pair; supply its mate or use --read-layout single')
        paths = [pair[mate] for _, pair in sorted(pairs.items()) for mate in (1, 2)]
    elif mode == 'auto':
        raise ValueError('Ambiguous read layout: use --read-layout single for independent lanes, '
                         'or --read-layout paired with consecutive R1,R2 files in metadata')
    if len(paths) % 2:
        raise ValueError('Paired layout requires an even number of files (R1,R2 per lane)')
    for i in range(0, len(paths), 2):
        check_pair(paths[i], paths[i+1])
    return True, paths


def resolve_samples(samples, mode):
    for sid, info in samples.items():
        try:
            info['paired'], info['paths'] = resolve_layout(info['paths'], mode)
        except (ValueError, OSError, EOFError) as exc:
            raise ValueError(f'Sample {sid}: {exc}') from exc
    return samples


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--metadata', required=True)
    parser.add_argument('--read-layout', choices=('auto', 'single', 'paired'), default='auto')
    args = parser.parse_args()
    try:
        resolve_samples(read_metadata_table(args.metadata)[1], args.read_layout)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
