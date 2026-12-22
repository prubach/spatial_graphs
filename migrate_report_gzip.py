#!/usr/bin/env python3
"""Compress existing large report JSON files in-place and update their manifests.

New reports written by structure_reports.py are automatically gzipped when they
exceed GZIP_THRESHOLD (10 MB).  This script retrofits that for all existing
uncompressed report JSON files that are already over the threshold.

For each report directory under knot_cache/reports/ it:
  1. Reads latest.json to find the current digest.
  2. Skips if the manifest already says gzipped=true (or .json.gz already exists).
  3. Compresses {digest}.json  →  {digest}.json.gz.
  4. Updates latest.json to add "gzipped": true.
  5. Removes the original {digest}.json.

Non-current (previous-version) JSON files in the same directory are left alone;
they will be pruned automatically the next time a new report is written.

Usage:
    python3 migrate_report_gzip.py [--dry-run] [--threshold MB] [DIR ...]

    --dry-run         Show what would be done without changing any file.
    --threshold MB    Override the size threshold in megabytes (default: 10).
    DIR ...           Specific report directories to migrate (default: all).
"""

import argparse
import glob
import gzip
import hashlib
import json
import os
import sys
import tempfile

REPORTS_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           'knot_cache', 'reports')
DEFAULT_THRESHOLD = 10 * 1024 * 1024  # 10 MB


def _atomic_write(path: str, data: bytes) -> None:
    dir_ = os.path.dirname(path)
    fd, tmp = tempfile.mkstemp(dir=dir_)
    try:
        os.write(fd, data)
        os.close(fd)
        os.replace(tmp, path)
    except Exception:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise


def migrate_dir(report_dir: str, threshold: int, dry_run: bool) -> str:
    """Migrate one report directory.  Returns a status string for printing."""
    tag = '[DRY RUN] ' if dry_run else ''
    manifest_path = os.path.join(report_dir, 'latest.json')

    try:
        with open(manifest_path, encoding='utf-8') as f:
            manifest = json.load(f)
    except (FileNotFoundError, json.JSONDecodeError) as e:
        return f'SKIP  no readable latest.json: {e}'

    digest = manifest.get('digest')
    if not digest:
        return 'SKIP  manifest has no digest'

    # Already migrated?
    gz_path = os.path.join(report_dir, digest + '.json.gz')
    if manifest.get('gzipped') and os.path.isfile(gz_path):
        return f'OK    already gzipped  ({_human(os.path.getsize(gz_path))})'

    json_path = os.path.join(report_dir, digest + '.json')
    if not os.path.isfile(json_path):
        if os.path.isfile(gz_path):
            # .gz exists but manifest doesn't say gzipped — fix the manifest only.
            if not dry_run:
                manifest['gzipped'] = True
                _atomic_write(manifest_path, json.dumps(manifest).encode())
            return f'{tag}FIXED manifest flag only (.json.gz exists but manifest lacked gzipped=true)'
        return f'SKIP  {digest[:16]}…json not found'

    size = os.path.getsize(json_path)
    if size < threshold:
        return f'SKIP  {_human(size)} < threshold'

    # Compress and verify digest.
    with open(json_path, 'rb') as f:
        raw = f.read()
    actual_digest = hashlib.sha256(raw).hexdigest()
    if actual_digest != digest:
        return f'SKIP  digest mismatch (file may be corrupt)'

    compressed = gzip.compress(raw, compresslevel=9)
    ratio = len(compressed) / size

    if dry_run:
        return (f'{tag}WOULD compress  {_human(size)} → {_human(len(compressed))}'
                f'  ({ratio:.1%})  [{digest[:16]}…]')

    _atomic_write(gz_path, compressed)
    manifest['gzipped'] = True
    _atomic_write(manifest_path, json.dumps(manifest).encode())
    os.unlink(json_path)

    return (f'DONE  {_human(size)} → {_human(len(compressed))}'
            f'  ({ratio:.1%})  [{digest[:16]}…]')


def _human(n: int) -> str:
    for unit in ('B', 'KB', 'MB', 'GB'):
        if n < 1024:
            return f'{n:.0f} {unit}'
        n /= 1024
    return f'{n:.1f} TB'


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument('dirs', nargs='*', metavar='DIR',
                        help='Specific report directories (default: all)')
    parser.add_argument('--dry-run', action='store_true',
                        help='Show what would happen without changing files')
    parser.add_argument('--threshold', type=float, default=10.0, metavar='MB',
                        help='Size threshold in MB (default: 10)')
    args = parser.parse_args()

    threshold = int(args.threshold * 1024 * 1024)

    if args.dirs:
        report_dirs = []
        for d in args.dirs:
            d = os.path.abspath(d)
            if os.path.isdir(d):
                report_dirs.append(d)
            else:
                print(f'WARNING: not a directory: {d}', file=sys.stderr)
    else:
        report_dirs = sorted(
            d for d in glob.glob(os.path.join(REPORTS_DIR, '*'))
            if os.path.isdir(d)
        )

    if not report_dirs:
        print('No report directories found under', REPORTS_DIR)
        sys.exit(0)

    print(f'Scanning {len(report_dirs)} report director{"ies" if len(report_dirs) != 1 else "y"}'
          f' (threshold: {args.threshold:.0f} MB)'
          + (' — DRY RUN' if args.dry_run else '') + '\n')

    n_done = n_skip = n_ok = n_err = 0
    for d in report_dirs:
        name = os.path.basename(d)
        status = migrate_dir(d, threshold, args.dry_run)
        prefix = status.split()[0]
        if prefix in ('DONE', '[DRY') or status.startswith('[DRY RUN] WOULD'):
            n_done += 1
        elif prefix == 'OK':
            n_ok += 1
        elif prefix == 'SKIP':
            n_skip += 1
        else:
            n_err += 1
        print(f'  {name[:60]:<60}  {status}')

    verb = 'would be ' if args.dry_run else ''
    print(f'\nDone.  {n_done} {verb}compressed,'
          f' {n_ok} already gzipped, {n_skip} skipped, {n_err} errors.')


if __name__ == '__main__':
    main()
