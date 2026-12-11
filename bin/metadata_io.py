"""Shared, strict readers for trait tables and pipeline metadata."""
import csv
import io
from pathlib import Path

MISSING = {'', 'na', 'n/a', 'nan', 'none', 'null', 'unknown', '.'}
SEX_ALIASES = {
    'm': 'male', 'male': 'male', 'mann': 'male',
    'maennlich': 'male', 'männlich': 'male',
    'f': 'female', 'female': 'female', 'frau': 'female', 'weiblich': 'female',
}


def safe_component(value, kind):
    value = value.strip()
    if not value or value in {'.', '..'} or any(c in value for c in '/\\\t\r\n\0'):
        raise ValueError(f'Invalid {kind}: {value!r}')
    return value


def canonical_trait(value):
    value = value.strip()
    if value.casefold() in MISSING:
        raise ValueError(f'Missing trait label: {value!r}; supply one of the two groups')
    return safe_component(SEX_ALIASES.get(value.casefold(), value), 'trait label')


def table_rows(path):
    """Keep empty fields and quoted CSV values; never split identifiers on '-'."""
    with Path(path).open(encoding='utf-8-sig', newline='') as handle:
        lines = [line for line in handle if line.strip() and not line.lstrip().startswith('#')]
    if not lines:
        raise ValueError(f'Empty table: {path}')
    header = lines[0]
    delimiter = next((d for d in ('\t', ',', ';') if d in header), None)
    if delimiter:
        rows = list(csv.reader(io.StringIO(''.join(lines)), delimiter=delimiter, strict=True))
    else:
        rows = [line.split() for line in lines]
    columns = [c.strip().casefold() for c in rows[0]]
    if len(set(columns)) != len(columns):
        raise ValueError(f'Duplicate column names in {path}')
    for number, row in enumerate(rows[1:], 2):
        if len(row) != len(columns):
            raise ValueError(f'{path}: row {number} has {len(row)} fields, expected {len(columns)}')
    return columns, rows[1:]


def require_binary(sample_traits):
    traits = sorted(set(sample_traits.values()))
    if len(traits) != 2:
        raise ValueError(f'Expected exactly two distinct traits, found {len(traits)}: {traits}')
    return traits


def read_trait_table(path):
    columns, rows = table_rows(path)
    ids = [i for i, c in enumerate(columns) if c in {'sample_id', 'sampleid', 'sample', 'id'}]
    if len(ids) != 1 or 'trait' not in columns:
        raise ValueError('Trait table requires a sample_id (or id) and trait header')
    result = {}
    for row in rows:
        sid = safe_component(row[ids[0]], 'sample ID')
        trait = canonical_trait(row[columns.index('trait')])
        if sid in result:
            raise ValueError(f'Duplicate sample ID in trait table: {sid}')
        result[sid] = trait
    require_binary(result)
    if len({s.casefold() for s in result}) != len(result):
        raise ValueError('Sample IDs differ only in case; read-file discovery would be ambiguous')
    return result


def read_metadata_table(path):
    columns, rows = table_rows(path)
    if not {'path', 'sample_id', 'trait'}.issubset(columns):
        raise ValueError('Metadata requires headers: path, sample_id, trait')
    samples = {}
    normalized = []
    owners = {}
    for row in rows:
        sid = safe_component(row[columns.index('sample_id')], 'sample ID')
        trait = canonical_trait(row[columns.index('trait')])
        read_path = row[columns.index('path')].strip()
        if not read_path or any(c in read_path for c in '\t\r\n\0'):
            raise ValueError(f'Invalid read path for sample {sid}')
        if sid in samples and samples[sid]['trait'] != trait:
            raise ValueError(f'Sample {sid} has inconsistent traits')
        key = str(Path(read_path).resolve())
        if key in owners:
            raise ValueError(f'Read file listed more than once: {read_path} ({owners[key]}, {sid})')
        owners[key] = sid
        samples.setdefault(sid, {'trait': trait, 'paths': []})['paths'].append(read_path)
        normalized.append((read_path, sid, trait))
    traits = require_binary({s: info['trait'] for s, info in samples.items()})
    return normalized, samples, traits


def write_metadata(path, rows):
    # Called only after validation; leave the input table alone unless explicitly requested.
    buffer = io.StringIO(newline='')
    writer = csv.writer(buffer, delimiter='\t', lineterminator='\n')
    writer.writerow(['path', 'sample_id', 'trait'])
    writer.writerows(rows)
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    content = buffer.getvalue()
    if not destination.exists() or destination.read_text() != content:
        destination.write_text(content, encoding='utf-8')
