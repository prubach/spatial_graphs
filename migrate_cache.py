#!/usr/bin/env python3
"""Bulk migration: move all per-graph JSON files in knot_cache/{PDBID}/ into {PDBID}/{PDBID}.db.

Each JSON file becomes one row in the results (or partials) SQLite table.  Files that are already
in the DB are removed without re-reading.  Stale .tmp files are deleted unconditionally.

Usage:
    python migrate_cache.py [--dry-run] [PDBID ...]

Options:
    --dry-run   Report what would be done without writing or deleting anything.
    PDBID ...   Migrate only these structures (default: all subdirectories).
"""
import argparse
import json
import logging
import os
import re
import sqlite3
import sys
import time

CACHE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'knot_cache')
LARGE_FILE_THRESHOLD = 50_000_000  # bytes: scan head only for knotted flag

logging.basicConfig(level=logging.INFO, format='%(message)s')
log = logging.getLogger(__name__)


def open_db(pdbid: str) -> sqlite3.Connection:
    db_path = os.path.join(CACHE_DIR, pdbid, f'{pdbid}.db')
    conn = sqlite3.connect(db_path, timeout=60)
    conn.execute("PRAGMA journal_mode=WAL")
    conn.execute("PRAGMA synchronous=NORMAL")
    conn.execute("""
        CREATE TABLE IF NOT EXISTS results (
            cache_key    TEXT PRIMARY KEY,
            chain        TEXT NOT NULL DEFAULT '',
            source       TEXT NOT NULL DEFAULT '',
            within_type  TEXT NOT NULL DEFAULT '',
            subgraph_idx INTEGER,
            nodes_count  INTEGER NOT NULL DEFAULT 0,
            knotted      INTEGER NOT NULL DEFAULT 0,
            computed_at  REAL NOT NULL DEFAULT 0,
            data_json    TEXT NOT NULL
        )
    """)
    conn.execute(
        "CREATE INDEX IF NOT EXISTS idx_within ON results(chain, source, within_type, subgraph_idx)"
    )
    conn.execute(
        "CREATE INDEX IF NOT EXISTS idx_knotted ON results(within_type, knotted) WHERE knotted=1"
    )
    conn.execute("""
        CREATE TABLE IF NOT EXISTS partials (
            cache_key     TEXT PRIMARY KEY,
            chain         TEXT NOT NULL DEFAULT '',
            within_type   TEXT NOT NULL DEFAULT '',
            subgraph_idx  INTEGER,
            analyzed_json TEXT NOT NULL,
            updated_at    REAL NOT NULL DEFAULT 0,
            pid           INTEGER
        )
    """)
    conn.commit()
    return conn


def parse_stem(stem: str) -> dict:
    """Parse a cache filename stem (without .json) into metadata fields."""
    parts = stem.split('_')
    if len(parts) != 7:
        return {}
    pdbid, chain, source, within_type = parts[0], parts[1], parts[2], parts[3]
    idx_str, nodes_str = parts[4], parts[5]
    subgraph_idx = None if idx_str == '-' else (int(idx_str) if idx_str.lstrip('-').isdigit() else None)
    nodes_count = int(nodes_str[:-1]) if nodes_str.endswith('n') and nodes_str[:-1].isdigit() else 0
    return dict(pdbid=pdbid, chain=chain, source=source, within_type=within_type,
                subgraph_idx=subgraph_idx, nodes_count=nodes_count)


def knotted_from_data(data: dict) -> int:
    loops = data.get('loops')
    if isinstance(loops, list):
        return int(bool(loops))
    if isinstance(loops, dict):
        return int(any(bool(v) for v in loops.values()))
    knot_type = data.get('knot_type')
    return int(knot_type not in ('0_1',)) if knot_type is not None else 0


def knotted_from_head(path: str) -> int:
    """Scan the first 4 KB of a large file to infer the knotted flag without full parse."""
    try:
        with open(path) as f:
            head = f.read(4096)
        m = re.search(r'"loops"\s*:\s*([\[{])', head)
        if not m:
            return 0
        rest = head[m.end():].lstrip()
        return int(not (rest.startswith(']') or rest.startswith('}')))
    except OSError:
        return 0


def migrate_pdbid(pdbid: str, pdb_dir: str, dry_run: bool) -> tuple[int, int, int]:
    """Migrate all JSON files for one structure. Returns (migrated, already_done, skipped)."""
    all_files = os.listdir(pdb_dir)
    result_files = [f for f in all_files if f.endswith('.json') and not f.endswith('.partial.json')]
    partial_files = [f for f in all_files if f.endswith('.partial.json')]
    tmp_files = [f for f in all_files if f.endswith('.tmp')]

    if not result_files and not partial_files:
        return 0, 0, 0

    conn = open_db(pdbid) if not dry_run else None
    migrated = already_done = skipped = 0

    # --- result files ---
    for fname in result_files:
        path = os.path.join(pdb_dir, fname)
        stem = fname[:-5]
        meta = parse_stem(stem)
        if not meta:
            log.warning('  skipping unparseable: %s', fname)
            skipped += 1
            continue

        if not dry_run:
            row = conn.execute("SELECT 1 FROM results WHERE cache_key=?", (stem,)).fetchone()
            if row:
                try:
                    os.remove(path)
                except OSError:
                    pass
                already_done += 1
                continue

        file_size = os.path.getsize(path)
        try:
            if file_size > LARGE_FILE_THRESHOLD:
                knotted = knotted_from_head(path)
                with open(path) as f:
                    data_text = f.read()
            else:
                with open(path) as f:
                    data = json.load(f)
                knotted = knotted_from_data(data)
                data_text = json.dumps(data, separators=(',', ':'), allow_nan=False)
        except (OSError, json.JSONDecodeError, MemoryError) as e:
            log.warning('  could not read %s: %s', fname, e)
            skipped += 1
            continue

        if dry_run:
            migrated += 1
            continue

        try:
            conn.execute("""
                INSERT OR IGNORE INTO results
                (cache_key, chain, source, within_type, subgraph_idx, nodes_count,
                 knotted, computed_at, data_json)
                VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
            """, (
                stem,
                meta['chain'], meta['source'], meta['within_type'],
                meta['subgraph_idx'], meta['nodes_count'],
                knotted, time.time(), data_text,
            ))
            conn.commit()
            os.remove(path)
            migrated += 1
        except (sqlite3.Error, OSError) as e:
            log.warning('  failed to migrate %s: %s', fname, e)
            skipped += 1

    # --- partial files ---
    for fname in partial_files:
        path = os.path.join(pdb_dir, fname)
        stem = fname[:-len('.partial.json')]
        meta = parse_stem(stem)
        if not meta:
            continue
        if dry_run:
            continue
        try:
            with open(path) as f:
                data = json.load(f)
            conn.execute("""
                INSERT OR IGNORE INTO partials
                (cache_key, chain, within_type, subgraph_idx, analyzed_json, updated_at, pid)
                VALUES (?, ?, ?, ?, ?, ?, ?)
            """, (
                stem, meta['chain'], meta['within_type'], meta['subgraph_idx'],
                json.dumps(data, separators=(',', ':'), allow_nan=False),
                time.time(), None,
            ))
            conn.commit()
            os.remove(path)
        except (OSError, json.JSONDecodeError, sqlite3.Error) as e:
            log.warning('  could not migrate partial %s: %s', fname, e)

    # --- stale tmp files ---
    for fname in tmp_files:
        if not dry_run:
            try:
                os.remove(os.path.join(pdb_dir, fname))
            except OSError:
                pass

    if conn:
        conn.close()
    return migrated, already_done, skipped


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('pdbids', nargs='*', metavar='PDBID',
                        help='Structures to migrate (default: all)')
    parser.add_argument('--dry-run', action='store_true',
                        help='Report counts without writing or deleting')
    args = parser.parse_args()

    if args.pdbids:
        pdbids = args.pdbids
    else:
        pdbids = sorted(
            d for d in os.listdir(CACHE_DIR)
            if os.path.isdir(os.path.join(CACHE_DIR, d))
            and not d.startswith('.')
            and d not in ('reports',)
        )

    if args.dry_run:
        log.info('DRY RUN — no files will be written or deleted')

    total_migrated = total_done = total_skipped = 0
    t0 = time.time()
    for pdbid in pdbids:
        pdb_dir = os.path.join(CACHE_DIR, pdbid)
        if not os.path.isdir(pdb_dir):
            log.warning('%s: directory not found, skipping', pdbid)
            continue
        log.info('%s: scanning...', pdbid)
        t1 = time.time()
        m, d, s = migrate_pdbid(pdbid, pdb_dir, dry_run=args.dry_run)
        elapsed = time.time() - t1
        log.info('  migrated=%d  already_in_db=%d  skipped=%d  (%.1fs)', m, d, s, elapsed)
        total_migrated += m
        total_done += d
        total_skipped += s

    log.info('')
    log.info('Total: migrated=%d  already_in_db=%d  skipped=%d  wall=%.1fs',
             total_migrated, total_done, total_skipped, time.time() - t0)


if __name__ == '__main__':
    main()
