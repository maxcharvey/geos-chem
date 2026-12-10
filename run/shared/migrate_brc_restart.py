#!/usr/bin/env python3
"""Convert a split BrC NetCDF checkpoint using its declared units."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

SCHEMA = 'secondary-om-v1'
FACTORS = {'mol mol-1 dry': 1.8 * 12.01 / 150,
           'kg': 1.8, 'kg kg-1 dry': 1.8}

def sha256(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()

def header(path):
    return subprocess.check_output(['ncdump', '-h', str(path)], text=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    source, output = args.source.resolve(), args.output.absolute()
    receipt = output.with_name(output.name + '.migration.json')
    if output.exists() or receipt.exists():
        parser.error('output and receipt must be new paths')
    meta = header(source)
    if 'brc_restart_schema' in meta:
        parser.error('source already has a BrC restart schema marker')
    fields = set(re.findall(r'^\s+\w+ (\w+)\(', meta, re.M))
    prefixes = [p for p in ('SpeciesRst_', 'SPC_')
                if {p + n for n in ('PWTC', 'SWTC', 'BRCSOA')} <= fields]
    if len(prefixes) != 1:
        parser.error('expected one restart format with explicit PWTC, SWTC, and BRCSOA')
    prefix = prefixes[0]
    changes = {}
    for name in ('BRCSOA', 'SWTC'):
        var = prefix + name
        match = re.search(rf'{var}:units = "([^"]+)"', meta)
        if not match or match[1] not in FACTORS:
            parser.error(f'{var} has missing or unsupported units')
        if re.search(rf'{var}:(scale_factor|add_offset)\s*=', meta):
            parser.error(f'{var} uses a packed representation')
        changes[var] = {'units': match[1], 'factor': FACTORS[match[1]]}
    aliases = sorted(fields & {'WTC', 'SPC_WTC', 'SpeciesRst_WTC', 'SpeciesConc_WTC', 'SpeciesBC_WTC'})
    source_hash = sha256(source)
    with tempfile.TemporaryDirectory(dir=output.parent) as directory:
        stage = Path(directory) / 'converted.nc4'
        intermediate = Path(directory) / 'physical.nc4'
        operand = source
        if aliases:
            subprocess.run(['ncks', '-C', '-x', '-v', ','.join(aliases),
                            str(source), str(intermediate)], check=True)
            operand = intermediate
        expressions = ''.join(f'{name}={name}*{spec["factor"]:.17g};'
                              for name, spec in changes.items())
        expressions += f'global@brc_restart_schema="{SCHEMA}";'
        subprocess.run(['ncap2', '-h', '-s', expressions, str(operand), str(stage)], check=True)
        if sha256(source) != source_hash:
            raise RuntimeError('source changed during migration')
        record = {'schema': SCHEMA, 'source': str(source), 'source_sha256': source_hash,
                  'output_sha256': sha256(stage), 'converted': changes, 'removed': aliases}
        staged_receipt = Path(directory) / 'receipt.json'
        staged_receipt.write_text(json.dumps(record, indent=2) + '\n')
        os.link(stage, output)
        try:
            os.link(staged_receipt, receipt)
        except OSError:
            output.unlink()
            raise

if __name__ == '__main__':
    main()
