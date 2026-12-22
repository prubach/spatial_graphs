#!/usr/bin/env python3
"""Migrate k5knot / k33knot cache entries from the old accumulated-blob format
to the new per-loop partials + compact-found format.

Old format (one large 'results' row per search):
  data_json = {"params": {..., "kind": "k5knot"},
               "loops": {"node1,node2,...": [[[u,v],...], ...], ...}}

New format:
  partials rows — one per knotted loop, key = "{cache_key}:loop:{md5(loop_key)[:16]}"
                  data = {loop_key: [[[u,v],...], ...]}
  results row  — compact, key = original cache_key
                  data_json = {"params": {...}, "found": [[[u,v],...], ...]}

Usage:
    python3 migrate_k5loop_cache.py [options] [PDBID ...]

    --checkpoint-only   Write per-loop partials only; do NOT overwrite the results
                        row with a compact 'found'.  Use this for structures whose
                        precompute run is known to be incomplete (e.g. 4DOU) so the
                        new code can resume and write the final result itself.
    --dry-run           Show what would be done without touching any database.
    --verbose           Print one line per loop written.
    PDBID ...           Limit to these structures (default: all DBs in knot_cache/).
"""

import argparse
import glob
import hashlib
import json
import os
import sqlite3
import sys
import time

KNOT_CACHE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'knot_cache')
OLD_KINDS = ('k5knot', 'k33knot')


# ---------------------------------------------------------------------------
# Helpers that mirror the logic in graph_algorithms.py
# ---------------------------------------------------------------------------

def _loop_partial_key(base_key: str, loop_key: str) -> str:
    h = hashlib.md5(loop_key.encode()).hexdigest()[:16]
    return f"{base_key}:loop:{h}"


def _open_db(db_path: str) -> sqlite3.Connection:
    conn = sqlite3.connect(db_path, timeout=60)
    conn.execute("PRAGMA journal_mode=WAL")
    conn.execute("PRAGMA synchronous=NORMAL")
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


def _already_migrated(data: dict) -> bool:
    """True if the entry is already in new format (has 'found', no 'loops')."""
    return 'found' in data and 'loops' not in data


# ---------------------------------------------------------------------------
# Per-entry migration
# ---------------------------------------------------------------------------

def migrate_entry(conn, cache_key, data, checkpoint_only, dry_run, verbose):
    """Convert one old-format results row.

    Returns (n_partials_written, n_unique_minors_in_found).
    """
    loops = data.get('loops')
    if not isinstance(loops, dict) or not loops:
        return 0, 0

    now = time.time()
    pid = os.getpid()

    # --- Write one partials row per knotted loop ---------------------------
    n_partials = 0
    for loop_key, minors in loops.items():
        pk = _loop_partial_key(cache_key, loop_key)
        payload = json.dumps({loop_key: minors}, separators=(',', ':'), allow_nan=False)
        if dry_run:
            if verbose:
                print(f"      partial {pk[:40]}  ({len(minors)} minors, {len(payload)} B)")
        else:
            conn.execute(
                "INSERT OR REPLACE INTO partials "
                "(cache_key, analyzed_json, updated_at, pid) VALUES (?, ?, ?, ?)",
                (pk, payload, now, pid),
            )
        n_partials += 1

    # --- Write compact 'found' to results (unless checkpoint-only) ---------
    n_found = 0
    if not checkpoint_only:
        seen: set = set()
        found_edges = []
        for minors in loops.values():
            for edges in minors:
                key = frozenset(frozenset(e) for e in edges)
                if key not in seen:
                    seen.add(key)
                    found_edges.append(edges)
        new_data = {k: v for k, v in data.items() if k != 'loops'}
        new_data['found'] = found_edges
        new_json = json.dumps(new_data, separators=(',', ':'), allow_nan=False)
        knotted = int(bool(found_edges))
        if dry_run:
            if verbose:
                print(f"      results update: {len(found_edges)} unique minors, {len(new_json)} B")
        else:
            conn.execute(
                "UPDATE results SET data_json=?, knotted=?, computed_at=? WHERE cache_key=?",
                (new_json, knotted, now, cache_key),
            )
        n_found = len(found_edges)

    if not dry_run:
        conn.commit()

    return n_partials, n_found


# ---------------------------------------------------------------------------
# Per-database migration
# ---------------------------------------------------------------------------

def migrate_db(db_path, pdbid, checkpoint_only, dry_run, verbose):
    tag = '[DRY RUN] ' if dry_run else ''
    print(f"\n{tag}{pdbid}  ({db_path})")

    conn = _open_db(db_path)

    rows = conn.execute(
        "SELECT cache_key, within_type, data_json FROM results "
        "WHERE within_type IN ('k5knot', 'k33knot')"
    ).fetchall()

    if not rows:
        print("  No k5knot / k33knot entries found.")
        conn.close()
        return 0, 0

    total_partials = 0
    total_found = 0

    for cache_key, within_type, data_json in rows:
        try:
            data = json.loads(data_json)
        except (json.JSONDecodeError, TypeError):
            print(f"  SKIP {cache_key}: unparseable JSON")
            continue

        if _already_migrated(data):
            loops_in_partials = conn.execute(
                "SELECT COUNT(*) FROM partials WHERE cache_key LIKE ?",
                (cache_key + ':loop:%',),
            ).fetchone()[0]
            print(f"  OK   {cache_key} ({within_type}): already in new format "
                  f"({len(data['found'])} unique minors, {loops_in_partials} partials)")
            continue

        loops = data.get('loops')
        if not isinstance(loops, dict) or not loops:
            print(f"  SKIP {cache_key} ({within_type}): no old-style 'loops' dict")
            continue

        blob_kb = len(data_json) // 1024
        print(f"  MIGR {cache_key} ({within_type}): "
              f"{len(loops)} loops, {blob_kb} KB blob"
              f"{' [checkpoint only]' if checkpoint_only else ''}")

        n_p, n_f = migrate_entry(conn, cache_key, data, checkpoint_only, dry_run, verbose)
        summary = f"    -> {n_p} partials written"
        if not checkpoint_only:
            summary += f", {n_f} unique minors in compact result ({len(data_json)//1024} KB -> ~small)"
        print(summary)
        total_partials += n_p
        total_found += n_f

    conn.close()
    return total_partials, total_found


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument('pdbids', nargs='*', metavar='PDBID',
                        help='Structures to migrate (default: all in knot_cache/)')
    parser.add_argument('--checkpoint-only', action='store_true',
                        help='Write partials only; skip compact found (for incomplete runs)')
    parser.add_argument('--dry-run', action='store_true',
                        help='Show what would happen without changing any database')
    parser.add_argument('--verbose', '-v', action='store_true',
                        help='Print one line per loop/partial written')
    args = parser.parse_args()

    if args.pdbids:
        db_files = []
        for pdbid in args.pdbids:
            path = os.path.join(KNOT_CACHE_DIR, pdbid, f'{pdbid}.db')
            if os.path.exists(path):
                db_files.append((pdbid, path))
            else:
                print(f"WARNING: No DB found for {pdbid} at {path}", file=sys.stderr)
    else:
        db_files = []
        for db_path in sorted(glob.glob(os.path.join(KNOT_CACHE_DIR, '*', '*.db'))):
            # skip theta_cache.db and similar non-structure DBs
            pdbid = os.path.basename(os.path.dirname(db_path))
            basename = os.path.basename(db_path)
            if basename == f'{pdbid}.db':
                db_files.append((pdbid, db_path))

    if not db_files:
        print("No structure database files found under", KNOT_CACHE_DIR)
        sys.exit(0)

    print(f"Found {len(db_files)} structure DB(s).")
    if args.dry_run:
        print("DRY RUN — no changes will be written.\n")

    grand_partials = 0
    grand_found = 0
    for pdbid, db_path in db_files:
        p, f = migrate_db(db_path, pdbid, args.checkpoint_only, args.dry_run, args.verbose)
        grand_partials += p
        grand_found += f

    verb = 'would be ' if args.dry_run else ''
    print(f"\nDone.  {grand_partials} loop partials {verb}written, "
          f"{grand_found} unique minors {verb}stored in compact results.")
    if args.checkpoint_only:
        print("Re-run without --checkpoint-only to also write compact 'found' entries.")


if __name__ == '__main__':
    main()
