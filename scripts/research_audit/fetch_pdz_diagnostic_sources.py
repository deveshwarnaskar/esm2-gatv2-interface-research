"""Retrieve only original-background PDZ diagnostic tables and provenance files.

Run beside inspect_pdz_release.py. Never fits a model or prints sequence/outcome rows.
"""
import csv
import hashlib
import io
import json
import zipfile
from pathlib import Path
from inspect_pdz_release import HTTPRangeReader, ROOT

LIBRARIES = ('psd95_pdz2', 'psd95_pdz2_cript', 'psd95_pdz2_nmdar2a',
             'nherf3_pdz1', 'nherf3_pdz1_dap-1', 'nherf3_pdz1_uhmk1')
PATHS = tuple('tmp_tables/singles_fitness/singles_original_background_'+x+'.csv'
              for x in LIBRARIES) + (
    'tmp_tables/fitness_tables_modifications.csv',
    'data/fasta_sequences/fasta_sequences.fasta',
    'data/MoCHI/nherf3_pdz1/mochi_771_b1_b2_model_design.txt',
    'data/MoCHI/psd95_pdz2/mochi_762_b1_b2_model_design.txt')


def main():
    record = json.loads((ROOT/'zenodo_record.json').read_text())
    archive = record['files'][0]
    reader = HTTPRangeReader(archive['links']['self'], archive['size'])
    pins = []
    with zipfile.ZipFile(reader) as z:
        for name in PATHS:
            info = z.getinfo(name)
            if info.file_size > 2_000_000:
                raise RuntimeError('Unexpected table size; review inventory')
            destination = ROOT/'selected_sources'/name
            destination.parent.mkdir(parents=True, exist_ok=True)
            if destination.exists():
                raw = destination.read_bytes()
                if len(raw) != info.file_size or zipfile.crc32(raw) != info.CRC:
                    raise RuntimeError('Cached member differs from archive CRC/size')
            else:
                raw = z.read(name)  # zipfile verifies member CRC on decompression
                destination.write_bytes(raw)
            pin = {'path': name, 'bytes': len(raw), 'sha256': hashlib.sha256(raw).hexdigest(),
                   'crc32': f'{info.CRC:08x}', 'member_crc_verified': True}
            if name.endswith('.csv'):
                rows = list(csv.DictReader(io.StringIO(raw.decode())))
                pin['rows'] = len(rows)
                pin['columns'] = list(rows[0]) if rows else []
            pins.append(pin)
            print(json.dumps({'member_pinned': name, 'bytes': len(raw)}), flush=True)
    report = {'schema_version': 1, 'record_id': record['id'],
              'source_release_title_is_2025_preprint': True,
              'archive_published_md5': archive['checksum'],
              'full_archive_checksum_independently_verified': False,
              'selected_members': pins, 'range_reads': reader.ranges,
              'assay_outcomes_used_for_selection': False,
              'modified_background_tables_selected': False}
    (ROOT/'selected_source_pins.json').write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'complete': True, 'files': len(pins),
                      'csv_schema': [{'path': p['path'], 'rows': p.get('rows'),
                                      'columns': p.get('columns')} for p in pins if 'columns' in p]},indent=2))


if __name__ == '__main__':
    main()
