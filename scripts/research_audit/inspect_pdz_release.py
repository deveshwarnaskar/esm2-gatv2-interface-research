"""Inspect the public PDZ archive with verified HTTP ranges, without downloading 944 MB.

Pins the record response and lists ZIP metadata. A listed publisher MD5 is not
independent verification of the full archive. No assay outcomes are printed.
"""
import hashlib
import io
import json
import re
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path('/tmp/cigat-pdz-audit-20261008')
RECORD = 'https://zenodo.org/api/records/15978782'


def fetch(url, headers=None):
    req = urllib.request.Request(url, headers={
        'User-Agent': 'CIGAT-public-source-provenance-audit/1.0', **(headers or {})})
    return urllib.request.urlopen(req, timeout=45)


class HTTPRangeReader(io.RawIOBase):
    def __init__(self, url, size):
        self.url, self.size, self.position = url, size, 0
        self.ranges = []

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        pos = offset if whence == 0 else self.position+offset if whence == 1 else self.size+offset
        if pos < 0:
            raise ValueError('Negative seek')
        self.position = pos
        return pos

    def read(self, n=-1):
        n = self.size-self.position if n < 0 else min(n, self.size-self.position)
        if n <= 0:
            return b''
        start, end = self.position, self.position+n-1
        with fetch(self.url, {'Range': f'bytes={start}-{end}'}) as response:
            expected = f'bytes {start}-{end}/{self.size}'
            if response.status != 206 or response.headers.get('Content-Range') != expected:
                raise RuntimeError('Server did not honor an exact byte range; no full download attempted')
            data = response.read(n+1)
        if len(data) != n:
            raise RuntimeError('Truncated or oversized range')
        self.position += n
        self.ranges.append({'start': start, 'end': end,
                            'sha256': hashlib.sha256(data).hexdigest()})
        return data


def main():
    ROOT.mkdir(exist_ok=True)
    record_path = ROOT/'zenodo_record.json'
    if record_path.exists():
        raw = record_path.read_bytes()
    else:
        with fetch(RECORD) as response:
            raw = response.read()
        record_path.write_bytes(raw)
    record = json.loads(raw)
    files = record['files']
    if len(files) != 1 or not files[0]['key'].endswith('.zip'):
        raise RuntimeError('Release inventory changed; review before continuing')
    archive = files[0]
    reader = HTTPRangeReader(archive['links']['self'], archive['size'])
    with zipfile.ZipFile(reader) as z:
        inventory = [{'path': x.filename, 'bytes': x.file_size,
                      'compressed_bytes': x.compress_size, 'crc32': f'{x.CRC:08x}'}
                     for x in z.infolist() if not x.is_dir()]
    report = {'record_id': record['id'], 'record_url': RECORD,
              'record_updated': record.get('updated'),
              'record_sha256': hashlib.sha256(raw).hexdigest(),
              'record_license': record.get('metadata', {}).get('license'),
              'archive': {'key': archive['key'], 'bytes': archive['size'],
                          'published_checksum': archive['checksum'],
                          'full_archive_checksum_independently_verified': False},
              'range_reads': reader.ranges, 'inventory': inventory}
    (ROOT/'zip_inventory.json').write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    relevant = [x for x in inventory if re.search(r'fitness|energy|mochi|variable|readme|\.csv$|\.txt$', x['path'], re.I)]
    print(json.dumps({'archive': report['archive'], 'file_count': len(inventory),
                      'metadata_bytes_read': sum(x['end']-x['start']+1 for x in reader.ranges),
                      'relevant_files': relevant[:70]}, indent=2))


if __name__ == '__main__':
    main()
