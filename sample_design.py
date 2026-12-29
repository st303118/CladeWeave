"""Parse sample sheets once, with identical label rules for both input routes."""
import csv
from collections import Counter
from pathlib import Path
import re

from envrna import read_text
from search import require

SOURCE = Path(__file__)
ID = re.compile(r'[A-Za-z0-9][A-Za-z0-9_.-]*')
FIELDS = ['sample', 'condition']


def check_conditions(arms):
    """Check an ordered list of distinct condition labels, baseline first."""
    seen = {}
    for arm in arms:
        require(isinstance(arm, str) and ID.fullmatch(arm), f'Invalid condition {arm!r}')
        key = arm.casefold()
        require(key not in seen, f'Conditions {seen.get(key)!r} and {arm!r} must be distinct ignoring case')
        seen[key] = arm


def design(rows, require_de=True):
    names = {}
    sizes = Counter()
    for row in rows:
        name, arm = row['sample'], row['condition']
        require(ID.fullmatch(name) and name.casefold() != 'id', f'Invalid or reserved sample name {name!r}')
        key = name.casefold()
        require(key not in names, f'Repeated sample names {names.get(key)!r} and {name!r}. Combine technical lanes first.')
        names[key] = name
        require(ID.fullmatch(arm), f'Invalid condition {arm!r} for sample {name!r}. Use unquoted labels without spaces.')
        sizes[arm] += 1
    require(names, 'Empty sample sheet')
    check_conditions(sizes)
    if require_de:
        require(len(sizes) >= 2 and min(sizes.values()) >= 3,
                'DE requires at least two distinct conditions with three independent samples each')
    return sizes


def read_samples(path, *, raw=False):
    fields = FIELDS + ['unit', 'R1', 'R2'] if raw else FIELDS
    rows = []
    with read_text(path) as handle:
        # R treats quotes literally. Never let CSV unquoting merge two labels.
        reader = csv.reader(handle, delimiter='\t', quoting=csv.QUOTE_NONE)
        require(next(reader, []) == fields, f'Expected tab-separated columns in order: {", ".join(fields)}')
        for values in reader:
            require(len(values) == len(fields), f'Malformed sample sheet at line {reader.line_num}')
            rows.append(dict(zip(fields, values)))
    design(rows, require_de=False)
    return rows
