"""Persistent, graph-specific reports produced by the precomputation process."""

import fcntl
import gzip
import hashlib
import json
import logging
import os
import re
import tempfile
from collections import Counter
from datetime import datetime, timezone
from xml.sax.saxutils import escape

log = logging.getLogger(__name__)

import graph_algorithms as ga
from graph_data import TopolyReduce
import theta_classification as _tc
from theta_classification import CLASSIFICATION_ATTRS, METHOD_LABELS, METHODS as THETA_METHODS, THETA_RESULT_ATTRS


VERSION = 1
PDF_VERSION = 8
GZIP_THRESHOLD = 10 * 1024 * 1024  # 10 MB: reports larger than this are stored as .json.gz
RETIRED_SECTION = 'k5knotcontracted'
# Monolithic report files larger than this are not read into memory; section files are used instead.
_MAX_MONOLITHIC_COMPRESSED = 50 * 1024 * 1024
SECTIONS = {
    'knotted_loops': ('Knotted loops', 'All simple cycles are tested using closed-loop HOMFLY.'),
    'k33': ('K_3,3 subdivisions', 'Results from the available OGDF and SageMath finders.'),
    'k33knot': ('Knotted K_3,3 subdivisions', 'At most 100 results, enumerated from knotted loops.'),
    'k5': ('K_5 minor models (legacy)', 'Up to 20 models from the legacy edge-deletion search.'),
    'k5knot': ('K_5 models containing knotted loops', 'Models enumerated from knotted original loops; the contracted minor is not classified.'),
    'k5contracted': ('Contracted K_5 minors', 'Up to 20 endpoint-replacement drawings; knot preservation is not guaranteed.'),
    'theta': ('Knotted theta curves', f'Cycle-plus-path search: up to {_tc.MAX_KNOTTED_THETAS:,} results, '
              f'{_tc.MAX_THETA_CANDIDATES:,} candidates, {_tc.MAX_THETA_CYCLES:,} cycles or '
              f'{_tc.THETA_SEARCH_SECONDS // 3600} hours. Each curve is classified by the Yamada polynomial with '
              'topoly, topoly\'s knotpy and fast backends, and the UIUC Yamada library. Trivial or unlisted '
              'Yamada labels do not prove a curve is unknotted.'),
}


def graph_identity(graph, positions, params):
    """Include the full geometry, topology, node types and input settings in the identity."""
    nodes = sorted(graph, key=lambda n: (type(n).__module__, type(n).__qualname__, repr(n)))
    keys = [(type(n).__module__, type(n).__qualname__, repr(n)) for n in nodes]
    if len(set(keys)) != len(keys) or len({str(n) for n in nodes}) != len(nodes):
        raise ValueError('Report requires uniquely identifiable node IDs')
    index = {n: i for i, n in enumerate(nodes)}
    coordinates = []
    for node in nodes:
        coords = graph.nodes[node].get('coords')
        if coords is None and positions is not None:
            coords = positions.get(node)
        if coords is None or len(coords) != 3:
            raise ValueError(f'Missing 3D coordinates for report node {node}')
        coordinates.append([float(c) for c in coords])
    settings = {key: params.get(key) for key in ('pdbid', 'chain', 'source', 'reduce', 'numbering', 'merge_residues')}
    if not settings['pdbid'] or not settings['chain'] or settings['source'] not in ('simplified', 'topoly'):
        return None
    identity = [VERSION, settings, keys, coordinates,
                sorted((min(index[u], index[v]), max(index[u], index[v]),
                        str(data.get('type')), str(data.get('weight')))
                       for u, v, data in graph.edges(data=True))]
    raw = json.dumps(identity, separators=(',', ':'), allow_nan=False).encode()
    return hashlib.sha256(raw).hexdigest()


def graph_data(graph, include_coords=True):
    nodes = []
    for n, data in graph.nodes(data=True):
        item = {'id': str(n)}
        if include_coords and data.get('coords') is not None:
            item['coords'] = [float(c) for c in data['coords']]
        if 'branch_set' in data:
            item['branch_set'] = [str(x) for x in data['branch_set']]
        nodes.append(item)
    edges = []
    for u, v, data in graph.edges(data=True):
        item = {'source': str(u), 'target': str(v)}
        for key in ('type', 'weight', 'points'):
            if key in data:
                item[key] = data[key]
        if 'source_edges' in data:
            item['source_edges'] = [[str(a), str(b)] for a, b in data['source_edges']]
        edges.append(item)
    result = {'nodes': nodes, 'edges': edges}
    for key in ('kind', 'sources', 'contraction', 'contraction_disagreements', 'contraction_disagreement_pairs',
                *THETA_RESULT_ATTRS):
        if key in graph.graph:
            result[key] = graph.graph[key]
    if 'knotted_constituent' in graph.graph:
        witness = graph.graph['knotted_constituent']
        result['knotted_constituent'] = {**witness, 'nodes': [str(n) for n in witness['nodes']]}
    if 'source_edges' in graph.graph:
        result['source_edges'] = [[str(a), str(b)] for a, b in graph.graph['source_edges']]
    if 'knotted_loops' in graph.graph:
        expanded = ga.expand_k5_embedding(graph)
        result['knotted_loops'] = [loop_data(loop, expanded) for loop in graph.graph['knotted_loops']]
    return result


def loop_data(loop, graph=None):
    result = {**loop, 'nodes': [str(n) for n in loop['nodes']]}
    if graph is not None and graph.graph.get('strict_homfly'):
        result['original_nodes'] = [str(n) for n in ga._original_k5_cycle(graph, loop['nodes'])]
    return result


def report_location(graph, positions, params):
    digest = graph_identity(graph, positions, params)
    if digest is None:
        return None
    name = re.sub(r'[^A-Za-z0-9_-]', '_', f"{params['pdbid']}_{params['chain']}")
    return os.path.join(ga.KNOT_CACHE_DIR, 'reports', f'{name}_{digest}')


def _atomic_write(path, data):
    directory = os.path.dirname(path)
    fd, tmp = tempfile.mkstemp(prefix='.report-', dir=directory)
    try:
        with os.fdopen(fd, 'wb') as f:
            f.write(data)
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def _prune_old_reports(location, keep_digests):
    """Delete report files (JSON/PDF) whose digest is not in keep_digests."""
    keep = set(keep_digests)
    for fname in os.listdir(location):
        if fname in ('latest.json', '.lock', 'report-meta.json'):
            continue
        # Preserve per-section files (section-*.json.gz) — not digest-keyed.
        if fname.startswith('section-'):
            continue
        m = re.match(r'^([0-9a-f]{64})\.', fname)
        if m and m.group(1) not in keep:
            try:
                os.remove(os.path.join(location, fname))
            except OSError:
                pass


# --- Per-section file helpers ---
# Each section is stored as section-{key}.json.gz alongside the main report.
# This avoids reading/writing the full monolithic report on every small update.

def _section_path(location, key):
    return os.path.join(location, f'section-{key}.json.gz')

def _meta_path(location):
    return os.path.join(location, 'report-meta.json')

def _read_section_file(location, key):
    """Read a per-section results file. Returns None if not found or unreadable."""
    path = _section_path(location, key)
    if not os.path.isfile(path):
        return None
    try:
        with open(path, 'rb') as f:
            return json.loads(gzip.decompress(f.read()))
    except Exception as e:
        log.warning("Could not read section file %s: %s", path, e)
        return None

def _write_section_file(location, key, section):
    raw = json.dumps(section, separators=(',', ':'), allow_nan=False).encode()
    _atomic_write(_section_path(location, key), gzip.compress(raw, compresslevel=9))

def _read_report_meta(location):
    """Read the lightweight report-meta.json (no results, just structure + section statuses)."""
    try:
        with open(_meta_path(location), encoding='utf-8') as f:
            return json.load(f)
    except (FileNotFoundError, json.JSONDecodeError):
        return None

def _write_report_meta(location, meta):
    _atomic_write(_meta_path(location), json.dumps(meta, separators=(',', ':'), allow_nan=False).encode())

def _build_report_skeleton(graph, positions, params):
    """Create a fresh report structure dict (all sections at 'not_precomputed', no results)."""
    return {
        'version': VERSION,
        'graph_identity': graph_identity(graph, positions, params),
        'structure': {k: params.get(k) for k in ('pdbid', 'chain', 'source', 'reduce', 'numbering', 'merge_residues')},
        'graph': {'nodes': graph.number_of_nodes(), 'edges': graph.number_of_edges()},
        'sections': {name: {'title': title, 'status': 'not_precomputed', 'limitations': limits}
                     for name, (title, limits) in SECTIONS.items()},
    }

def _assemble_full_report(location, skeleton):
    """Build a complete report dict by overlaying section files onto the skeleton."""
    report = {k: v for k, v in skeleton.items() if k != 'sections'}
    report['sections'] = {}
    for key, sec_meta in skeleton.get('sections', {}).items():
        sec_file = _read_section_file(location, key)
        report['sections'][key] = sec_file if sec_file is not None else sec_meta
    return report


def _subgraph_knot_summary(analyses):
    """Count subgraphs containing each type, without counting duplicate loops twice."""
    counts = Counter()
    without_knots = 0
    loop_count = 0
    for analysis in analyses:
        loops = analysis['knotted_loops']
        loop_count += len(loops)
        if not loops:
            without_knots += 1
        counts.update({loop['knot'] for loop in loops})
    return counts, loop_count, without_knots


def _pdf_status_style(status):
    """Return foreground and background colors for report and analysis statuses."""
    if status == 'complete':
        return '#17633a', '#e3f3e8'
    if status in ('partial', 'in_progress', 'running'):
        return '#765600', '#fff2bf'
    if status in ('not_precomputed', 'none', 'failed', 'skipped'):
        return '#9b2727', '#fae5e5'
    return '#475569', '#edf1f5'


def _classification_text(c, method):
    """Label of one method's theta classification as shown in reports ('—' if not run)."""
    if c is None:
        return '—'
    if c.get('error'):
        err = str(c['error'])
        return f'error: {err[:60]}{"…" if len(err) > 60 else ""}'
    if c.get('name'):
        return f"{c.get('chirality') or ''}{c['name']}"
    raw = c.get('raw') or ''
    if raw in ('TMC', 'ErrTMC', 'TooManyCrossings'):
        return 'too many crossings'
    if method == 'yamada' or not raw:
        return 'unlisted'
    return f'unlisted: {raw}'


def _theta_type_texts(g):
    """(topoly, topoly/knotpy, topoly/fast, Yamada (UIUC), constituent) labels of one theta result."""
    texts = []
    for method in THETA_METHODS:
        if method == 'topoly' and 'theta_classification_error' in g:
            texts.append(_classification_text({'error': g['theta_classification_error']}, method))
        elif method == 'topoly' and 'theta_classification' not in g:
            texts.append('not classified')
        else:
            texts.append(_classification_text(g.get(CLASSIFICATION_ATTRS[method]), method))
    kc = g.get('knotted_constituent')
    return (*texts, kc['knot'] if kc else '—')


def _methods_agree(texts):
    """True if every method that ran gave the same name (and none failed)."""
    ran = [t for t in texts[:len(THETA_METHODS)] if t not in ('—', 'not classified')]
    return len(ran) == len(THETA_METHODS) and len(set(ran)) == 1 and not ran[0].startswith(('error', 'unlisted'))


def _section_summary(key, section):
    """Compact aggregates of a section's results: everything the PDF and the status line need.

    Stored in report-meta.json so status checks and PDFs never load the (possibly huge) results."""
    results = section.get('results')
    return None if results is None else _summarize_results(key, results)


def _summarize_results(key, results):
    """Single pass over `results` (any iterable, so huge sections can be streamed)."""
    count = 0
    knot_types, theta_types = Counter(), Counter()
    theta_agree = 0
    views = {view: {'statuses': Counter(), 'errors': Counter(), 'analyzed': 0, 'loops': 0, 'without': 0,
                    'types': Counter()} for view in ('original', 'simplified')}
    for entry in results:
        count += 1
        if key == 'knotted_loops':
            knot_types[entry['knot']] += 1
            continue
        if key == 'theta':
            texts = _theta_type_texts(entry['graph'])
            theta_types[texts] += 1
            theta_agree += _methods_agree(texts)
        for view, acc in views.items():
            a = entry.get('analysis', {}).get(view, {})
            acc['statuses'][a.get('status', 'not_precomputed')] += 1
            if a.get('latest_error'):
                acc['errors'][str(a['latest_error'])] += 1
            if a.get('status') in ('complete', 'partial') and 'knotted_loops' in a:
                loops = a['knotted_loops']
                acc['analyzed'] += 1
                acc['loops'] += len(loops)
                acc['without'] += not loops
                acc['types'].update({loop['knot'] for loop in loops})
    summary = {'results': count}
    if key == 'knotted_loops':
        summary['knot_types'] = dict(knot_types)
        return summary
    if key == 'theta':
        summary['theta_types'] = [[*texts, n] for texts, n in theta_types.items()]
        summary['theta_methods'] = list(THETA_METHODS)
        summary['theta_methods_agree'] = theta_agree
    summary['views'] = {view: {'statuses': dict(acc['statuses']), 'errors': dict(acc['errors']),
                               'knot_analysis': {'analyzed': acc['analyzed'], 'loops': acc['loops'],
                                                 'without': acc['without'], 'types': dict(acc['types'])}}
                        for view, acc in views.items()}
    summary['analysis_warnings'] = any(acc['errors'] for acc in views.values())
    return summary


def _stream_section_meta(location, key):
    """report-meta.json entry of a section file, computed while decoding one result at a time
    (peak memory ~ the file's text instead of all its parsed objects)."""
    path = _section_path(location, key)
    with open(path, 'rb') as f:
        text = gzip.decompress(f.read()).decode()
    decoder = json.JSONDecoder()
    ws = re.compile(r'[ \t\n\r]*')
    pos = ws.match(text, 0).end()
    if text[pos] != '{':
        raise ValueError(f'{path} is not a JSON object')
    meta, summary = {}, None
    pos = ws.match(text, pos + 1).end()
    while text[pos] != '}':
        name, pos = decoder.raw_decode(text, pos)
        pos = ws.match(text, pos).end()
        if text[pos] != ':':
            raise ValueError(f'Malformed section file {path}')
        pos = ws.match(text, pos + 1).end()
        if name == 'results' and text[pos] == '[':
            def entries():
                nonlocal pos
                pos = ws.match(text, pos + 1).end()
                while text[pos] != ']':
                    entry, pos = decoder.raw_decode(text, pos)
                    yield entry
                    pos = ws.match(text, pos).end()
                    if text[pos] == ',':
                        pos = ws.match(text, pos + 1).end()
                pos += 1
            summary = _summarize_results(key, entries())
        else:
            meta[name], pos = decoder.raw_decode(text, pos)
        pos = ws.match(text, pos).end()
        if text[pos] == ',':
            pos = ws.match(text, pos + 1).end()
    if summary is not None:
        meta['summary'] = summary
    return meta


def _section_meta(key, section):
    """Section entry of report-meta.json: everything except the results, plus their summary."""
    meta = {f: d for f, d in section.items() if f != 'results'}
    if 'results' in section:
        meta['summary'] = _section_summary(key, section)
    return meta


def _pdf_bytes(report):
    from io import BytesIO
    from reportlab.lib import colors
    from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
    from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle

    buffer = BytesIO()
    styles = getSampleStyleSheet()
    body_style = ParagraphStyle('ReportBody', parent=styles['BodyText'], fontSize=9, leading=13,
                                textColor=colors.HexColor('#253449'), spaceAfter=2)
    title_style = ParagraphStyle('ReportTitle', parent=styles['Title'], fontSize=20, leading=24,
                                 textColor=colors.HexColor('#173b65'), alignment=0, spaceAfter=4)
    heading_style = ParagraphStyle('ReportHeading', parent=body_style, fontName='Helvetica-Bold',
                                   fontSize=10.5, leading=14, textColor=colors.HexColor('#173b65'))
    note_style = ParagraphStyle('ReportNote', parent=body_style, fontName='Helvetica-Oblique',
                                fontSize=8, leading=11, textColor=colors.HexColor('#526277'))
    badge_style = ParagraphStyle('ReportBadge', parent=body_style, fontName='Helvetica-Bold',
                                fontSize=8, leading=11, alignment=1)
    document = SimpleDocTemplate(buffer, title='Spatial graph report', leftMargin=36, rightMargin=36,
                                 topMargin=32, bottomMargin=38)

    def paragraph(label, value):
        return Paragraph(f'<b>{escape(label)}</b> {escape(value)}', body_style)

    def status_text(status):
        return escape(str(status).replace('_', ' '))

    def status_label(status):
        fg, _ = _pdf_status_style(status)
        return f'<font color="{fg}"><b>{status_text(status)}</b></font>'

    structure = report['structure']
    reduction = ('Internal' if str(structure['reduce']) == str(TopolyReduce.INTERNAL)
                 else str(structure['reduce']))
    body = [
        Paragraph('Spatial graph report', title_style),
        Paragraph(escape(f"{structure['pdbid']}  |  Chain {structure['chain']}"), heading_style),
        Spacer(1, 5),
        paragraph('Generated:', report['generated_at']),
        paragraph('Input:', f"Source: {structure['source']}; reduction: {reduction}; "
                           f"numbering: {structure['numbering']}; "
                           f"merged residues: {'yes' if structure['merge_residues'] else 'no'}"),
        paragraph('Graph:', f"{report['graph']['nodes']} nodes, {report['graph']['edges']} edges"),
        Spacer(1, 5),
        Paragraph('<b>Status:</b> ' + status_label('complete') + ' &nbsp; | &nbsp; '
                  + status_label('partial') + ' &nbsp; | &nbsp; ' + status_label('not_precomputed')
                  + ' / ' + status_label('failed') + ' / ' + status_label('skipped'), body_style),
        Paragraph('A completed search may have zero results. Partial or missing sections do not imply '
                  'that no results exist.', note_style),
        Paragraph('The JSON report contains the full results and subgraph data. Knot-type counts count each '
                  'subgraph once per type; a subgraph can contain multiple types. Contracted K_5 knot labels '
                  'describe original cycles, not necessarily the drawing.', note_style),
        Spacer(1, 8),
    ]
    for key, section in report['sections'].items():
        fg, bg = _pdf_status_style(section['status'])
        header = Table([[Paragraph(escape(section['title']), heading_style),
                         Paragraph(f'<font color="{fg}">{status_text(section["status"])}</font>', badge_style)]],
                       colWidths=[document.width - 115, 115], hAlign='LEFT')
        header.setStyle(TableStyle([
            ('BACKGROUND', (0, 0), (0, 0), colors.HexColor('#eef3f8')),
            ('BACKGROUND', (1, 0), (1, 0), colors.HexColor(bg)),
            ('VALIGN', (0, 0), (-1, -1), 'MIDDLE'),
            ('LEFTPADDING', (0, 0), (-1, -1), 7),
            ('RIGHTPADDING', (0, 0), (-1, -1), 7),
            ('TOPPADDING', (0, 0), (-1, -1), 4),
            ('BOTTOMPADDING', (0, 0), (-1, -1), 4),
        ]))
        header.keepWithNext = True
        body.extend([Spacer(1, 6), header, Paragraph(escape(section['limitations']), note_style)])
        if 'error' in section:
            body.append(Paragraph(f'<font color="#9b2727"><b>Error:</b> {escape(str(section["error"]))}</font>',
                                  body_style))
        if 'latest_error' in section:
            body.append(Paragraph(f'<font color="#9b2727"><b>Latest search failed:</b> '
                                  f'{escape(str(section["latest_error"]))}</font>', body_style))
        for warning in section.get('search_warnings', []):
            body.append(Paragraph(f'<font color="#9b2727"><b>Latest search limitation:</b> '
                                  f'{escape(str(warning))}</font>', body_style))
        summary = _section_summary(key, section) if 'results' in section else section.get('summary')
        if summary is None:
            continue
        body.append(paragraph('Results found:', str(summary['results'])))
        if key == 'knotted_loops':
            labels = summary.get('knot_types') or {}
            if labels:
                body.append(paragraph('Knot types:', ', '.join(
                    f'{label}: {count}' for label, count in sorted(labels.items()))))
        elif key == 'theta':
            if section.get('candidates_examined') is not None:
                body.append(paragraph('Candidates examined:', str(section['candidates_examined'])))
            cell_style = ParagraphStyle('ThetaCell', parent=body_style, fontSize=8, leading=10,
                                        spaceAfter=0)
            hdr_style = ParagraphStyle('ThetaHdr', parent=cell_style, fontName='Helvetica-Bold')
            methods = summary.get('theta_methods')
            if methods is None:  # summary written before the topoly knotpy/fast backends were added
                methods = ['topoly', 'knotpy', 'yamada']
            headers = ['Count', *(METHOD_LABELS.get(m, m) for m in methods), 'Constituent']
            COL_W = [36] + [(document.width - 36 - 70) / len(methods)] * len(methods) + [70]
            type_counts = {tuple(row[:-1]): row[-1] for row in summary.get('theta_types', [])}
            if 'theta_methods_agree' in summary and summary['results']:
                body.append(paragraph('All four Yamada methods agree:',
                                      f"{summary['theta_methods_agree']} of {summary['results']} curves"))
            if type_counts:
                tbl_rows = [[Paragraph(h, hdr_style) for h in headers]]
                for texts, count in sorted(type_counts.items(), key=lambda x: (-x[1], x[0])):
                    tbl_rows.append([Paragraph(str(count), cell_style)] +
                                    [Paragraph(escape(t), cell_style) for t in texts])
                tbl = Table(tbl_rows, colWidths=COL_W, hAlign='LEFT', repeatRows=1)
                tbl.setStyle(TableStyle([
                    ('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#dde6f0')),
                    ('ROWBACKGROUNDS', (0, 1), (-1, -1),
                     [colors.HexColor('#f7fafc'), colors.HexColor('#eef3f8')]),
                    ('GRID', (0, 0), (-1, -1), 0.3, colors.HexColor('#b0bec5')),
                    ('VALIGN', (0, 0), (-1, -1), 'TOP'),
                    ('LEFTPADDING', (0, 0), (-1, -1), 4),
                    ('RIGHTPADDING', (0, 0), (-1, -1), 4),
                    ('TOPPADDING', (0, 0), (-1, -1), 2),
                    ('BOTTOMPADDING', (0, 0), (-1, -1), 2),
                ]))
                body.append(tbl)
        if key != 'knotted_loops' and summary['results']:
            for view in ('original', 'simplified'):
                info = summary['views'][view]
                body.append(Paragraph(f"<b>{view.capitalize()} analyses:</b> " + ', '.join(
                    f"{status_label(status)}: {count}" for status, count in sorted(info['statuses'].items())),
                    body_style))
                errors = info['errors']
                if errors:
                    body.append(Paragraph(
                        f'<font color="#9b2727"><b>Latest {view} analysis failures:</b> '
                        + escape('; '.join(f'{error}: {count}' for error, count in sorted(errors.items())))
                        + '</font>', body_style))
                ka = info['knot_analysis']
                if ka['analyzed']:
                    types = ', '.join(f'{label}: {count}' for label, count in sorted(ka['types'].items())) or 'none'
                    summary_text = (f"{view.capitalize()} knot analysis ({ka['analyzed']} analyzed): "
                                    f"{ka['loops']} knotted loops; {ka['without']} without knotted loops. "
                                    f"Subgraphs by knot type: {types}.")
                    body.append(Paragraph(escape(summary_text), body_style))

    def footer(canvas, doc):
        canvas.saveState()
        canvas.setStrokeColor(colors.HexColor('#d9e2ec'))
        canvas.line(doc.leftMargin, 27, doc.pagesize[0] - doc.rightMargin, 27)
        canvas.setFont('Helvetica', 8)
        canvas.setFillColor(colors.HexColor('#64748b'))
        canvas.drawString(doc.leftMargin, 16, 'Spatial graph report')
        canvas.drawRightString(doc.pagesize[0] - doc.rightMargin, 16, f'Page {doc.page}')
        canvas.restoreState()

    document.build(body, onFirstPage=footer, onLaterPages=footer)
    return buffer.getvalue()


def _write_report(location, report, generate_pdf=True):
    try:
        with open(os.path.join(location, 'latest.json'), encoding='utf-8') as f:
            prev_digest = json.load(f).get('digest')
    except (FileNotFoundError, json.JSONDecodeError):
        prev_digest = None
    report['generated_at'] = datetime.now(timezone.utc).isoformat()
    json_bytes = json.dumps(report, indent=2, ensure_ascii=True, allow_nan=False).encode('utf-8')
    digest = hashlib.sha256(json_bytes).hexdigest()
    gzipped = len(json_bytes) > GZIP_THRESHOLD
    if gzipped:
        _atomic_write(os.path.join(location, digest + '.json.gz'), gzip.compress(json_bytes))
    else:
        _atomic_write(os.path.join(location, digest + '.json'), json_bytes)
    if generate_pdf:
        _atomic_write(os.path.join(location, f'{digest}.v{PDF_VERSION}.pdf'), _pdf_bytes(report))
    _atomic_write(os.path.join(location, 'latest.json'),
                  json.dumps({'version': VERSION, 'digest': digest,
                              'pdf_version': PDF_VERSION if generate_pdf else None,
                              'gzipped': gzipped}).encode())
    keep = {digest}
    if prev_digest:
        keep.add(prev_digest)
    _prune_old_reports(location, keep)


# Report entry of each theta classification method; topoly is the primary one.
_CLASSIFICATION_KEYS = CLASSIFICATION_ATTRS


def _migrate_section(key, section):
    """Apply any pending migrations to a single section dict in-place. Returns True if changed."""
    changed = False
    if key == 'theta':
        from theta_classification import KNOTTED_THETA_SEARCH_VERSION
        if section.get('search_version') != KNOTTED_THETA_SEARCH_VERSION:
            title, limits = SECTIONS['theta']
            section.clear()
            section.update({'title': title, 'limitations': limits, 'status': 'not_precomputed',
                            'search_version': KNOTTED_THETA_SEARCH_VERSION})
            return True
        for entry in section.get('results', []):
            if (entry['graph'].get('theta_classification') or {}).get('method') == 'knotpy':
                misfiled = entry['graph'].pop('theta_classification')
                entry['graph'].setdefault('knotpy_classification', misfiled)
                changed = True
            for view in ('original', 'simplified'):
                an = entry.get('analysis', {}).get(view, {})
                if an.get('status') == 'partial' and 'knotted_loops' in an and 'homfly' not in an:
                    an['status'] = 'complete'
                    changed = True
    return changed


def _migrate_sections(report):
    section = report['sections'].pop(RETIRED_SECTION, None)
    changed = section is not None
    title, limits = SECTIONS['k5knot']
    if changed and 'k5knot' in report['sections']:
        report['sections']['k5knot'].update(title=title, limitations=limits)
    from theta_classification import KNOTTED_THETA_SEARCH_VERSION
    theta = report['sections'].get('theta')
    if theta is None or theta.get('search_version') != KNOTTED_THETA_SEARCH_VERSION:
        title, limits = SECTIONS['theta']
        report['sections']['theta'] = {'title': title, 'limitations': limits, 'status': 'not_precomputed',
                                       'search_version': KNOTTED_THETA_SEARCH_VERSION}
        changed = True
    elif theta:
        for entry in theta.get('results', []):
            # knotpy results chosen in the app used to overwrite the topoly classification.
            if (entry['graph'].get('theta_classification') or {}).get('method') == 'knotpy':
                misfiled = entry['graph'].pop('theta_classification')
                entry['graph'].setdefault('knotpy_classification', misfiled)
                changed = True
            for view in ('original', 'simplified'):
                an = entry.get('analysis', {}).get(view, {})
                if an.get('status') == 'partial' and 'knotted_loops' in an and 'homfly' not in an:
                    an['status'] = 'complete'
                    changed = True
    return changed


def _migrate_monolithic(location, graph, positions, params):
    """Split a legacy monolithic report into section files + report-meta.json (once). Returns the
    meta, or None if there is no readable monolithic report."""
    full_report = _read_report(graph, positions, params)  # None if the file is > 50 MB compressed
    if full_report is None:
        return None
    _migrate_sections(full_report)
    for k, section in full_report['sections'].items():
        if k in SECTIONS and not os.path.isfile(_section_path(location, k)):
            _write_section_file(location, k, section)
    skeleton = {fld: v for fld, v in full_report.items() if fld != 'sections'}
    skeleton['sections'] = {k: _section_meta(k, sec) for k, sec in full_report['sections'].items()}
    _write_report_meta(location, skeleton)
    return skeleton


def _ensure_meta(location, graph, positions, params):
    """report-meta.json for `location`, creating or completing it (caller holds the report lock).

    Sections written before summaries existed get theirs computed once here; this is the only place
    that may read a large section file, and it does so one section at a time."""
    skeleton = _read_report_meta(location)
    if skeleton is None:
        skeleton = _migrate_monolithic(location, graph, positions, params) or \
            _build_report_skeleton(graph, positions, params)
    changed = False
    for k in SECTIONS:
        meta = skeleton['sections'].get(k)
        if meta is not None and 'summary' in meta or not os.path.isfile(_section_path(location, k)):
            continue
        if k == 'theta':  # the only section with pending migrations; small
            section = _read_section_file(location, k)
            if section is None:
                continue
            _migrate_section(k, section)
            skeleton['sections'][k] = _section_meta(k, section)
            del section
        else:
            try:
                skeleton['sections'][k] = _stream_section_meta(location, k)
            except (OSError, ValueError, KeyError, TypeError) as e:
                log.warning('Could not summarize report section %s in %s: %s', k, location, e)
                continue
        changed = True
    if changed or not os.path.isfile(_meta_path(location)):
        _write_report_meta(location, skeleton)
    return skeleton


def _meta_complete(location, skeleton):
    return all('summary' in (skeleton['sections'].get(k) or {}) or not os.path.isfile(_section_path(location, k))
               for k in SECTIONS)


def report_summary(graph, positions, params):
    """Report metadata (per-section status, warnings and result summaries, no results), or None.

    Cheap: reads only report-meta.json once it is complete. Use this for status displays."""
    location = report_location(graph, positions, params)
    if location is None or not os.path.isdir(location):
        return None
    skeleton = _read_report_meta(location)
    if skeleton is None or not _meta_complete(location, skeleton):
        if skeleton is None and not os.path.isfile(os.path.join(location, 'latest.json')):
            return None
        with open(os.path.join(location, '.lock'), 'a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            skeleton = _ensure_meta(location, graph, positions, params)
    if skeleton.get('graph_identity') != graph_identity(graph, positions, params):
        raise ValueError('Report does not match the loaded graph')
    return skeleton


def _meta_digest(skeleton):
    return hashlib.sha256(json.dumps(skeleton, sort_keys=True, separators=(',', ':'),
                                     allow_nan=False).encode()).hexdigest()


def _write_pdf_from_meta(location, skeleton):
    """Write the PDF from report-meta.json alone; the full JSON is built on demand (report_json_path)."""
    try:
        with open(os.path.join(location, 'latest.json'), encoding='utf-8') as f:
            prev_digest = json.load(f).get('digest')
    except (FileNotFoundError, json.JSONDecodeError):
        prev_digest = None
    digest = _meta_digest(skeleton)
    report = {**skeleton, 'generated_at': datetime.now(timezone.utc).isoformat()}
    _atomic_write(os.path.join(location, f'{digest}.v{PDF_VERSION}.pdf'), _pdf_bytes(report))
    _atomic_write(os.path.join(location, 'latest.json'),
                  json.dumps({'version': VERSION, 'digest': digest, 'pdf_version': PDF_VERSION,
                              'gzipped': True, 'json_stale': True}).encode())
    _prune_old_reports(location, {digest} | ({prev_digest} if prev_digest else set()))


def _mark_report_stale(location):
    """Sections changed without a new PDF: the downloadable JSON must be rebuilt before it is served."""
    path = os.path.join(location, 'latest.json')
    try:
        with open(path, encoding='utf-8') as f:
            manifest = json.load(f)
    except (FileNotFoundError, json.JSONDecodeError):
        return
    if not manifest.get('json_stale'):
        manifest['json_stale'] = True
        _atomic_write(path, json.dumps(manifest).encode())


def _build_json(location, skeleton, digest):
    """Stream the full report JSON (gzipped) from the section files without parsing them: memory use
    stays small however large the sections are. Returns the SHA-256 of the uncompressed JSON."""
    import shutil
    sha = hashlib.sha256()
    fd, tmp = tempfile.mkstemp(prefix='.report-', dir=location)
    os.close(fd)
    try:
        with gzip.open(tmp, 'wb', compresslevel=6) as out:
            def emit(data):
                sha.update(data)
                out.write(data)
            head = {k: v for k, v in skeleton.items() if k != 'sections'}
            head['generated_at'] = datetime.now(timezone.utc).isoformat()
            emit(json.dumps(head, separators=(',', ':'), allow_nan=False)[:-1].encode() + b',"sections":{')
            for i, (k, meta) in enumerate(skeleton['sections'].items()):
                emit((',' if i else '').encode() + json.dumps(k).encode() + b':')
                path = _section_path(location, k)
                if os.path.isfile(path):
                    with gzip.open(path, 'rb') as src:
                        while True:
                            chunk = src.read(1 << 20)
                            if not chunk:
                                break
                            emit(chunk)
                else:
                    emit(json.dumps({f: d for f, d in meta.items() if f != 'summary'},
                                    separators=(',', ':'), allow_nan=False).encode())
            emit(b'}}')
        os.replace(tmp, os.path.join(location, digest + '.json.gz'))
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)
    return sha.hexdigest()


def _update_section(graph, positions, params, key, update, generate_pdf=True):
    if key not in SECTIONS:
        raise ValueError(f'Unknown report section: {key}')
    location = report_location(graph, positions, params)
    if location is None:
        raise ValueError('Reports require a structure and chain with a supported source and reduction')
    os.makedirs(location, exist_ok=True)
    with open(os.path.join(location, '.lock'), 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)

        # Only this section's file and the small report-meta.json are read: other sections can be huge
        # (4DOU's K_5 section is >1 GB of JSON) and must not be loaded for an unrelated update.
        skeleton = _ensure_meta(location, graph, positions, params)
        old_section = _read_section_file(location, key)

        title, limits = SECTIONS[key]
        _migrate_section(key, old_section or {})
        section = update(old_section or {})
        if key == 'theta':
            from theta_classification import KNOTTED_THETA_SEARCH_VERSION
            section['search_version'] = KNOTTED_THETA_SEARCH_VERSION
        section = {'title': title, 'limitations': limits, **section}

        # Write section file (only this section — fast regardless of report size).
        _write_section_file(location, key, section)

        # Keep skeleton metadata current (status, no results, plus a summary of the results).
        skeleton['sections'][key] = _section_meta(key, section)
        _write_report_meta(location, skeleton)

        if generate_pdf:
            _write_pdf_from_meta(location, skeleton)
        else:
            _mark_report_stale(location)

def publish_section(graph, positions, params, key, section, generate_pdf=True):
    """Atomically publish a JSON/PDF pair, merging previously completed sections."""
    _update_section(graph, positions, params, key, lambda _: section, generate_pdf=generate_pdf)


def publish_failure(graph, positions, params, key, error, generate_pdf=True):
    """Keep earlier results when a later attempt fails, while recording the failure."""
    def merge(old):
        if old.get('status') in ('complete', 'partial'):
            return {**old, 'latest_error': str(error)}
        return {'status': 'failed', 'error': str(error)}
    _update_section(graph, positions, params, key, merge, generate_pdf=generate_pdf)


def _result_key(data):
    """Match the same embedded subgraph independent of node/edge iteration order or coords."""
    nodes = sorted(json.dumps({k: v for k, v in node.items() if k != 'coords'}, sort_keys=True)
                   for node in data['nodes'])
    edges = []
    for edge in data['edges']:
        edge = dict(edge)
        edge['source'], edge['target'] = sorted((edge['source'], edge['target']))
        edges.append(json.dumps(edge, sort_keys=True))
    return json.dumps([data.get('kind'), nodes, sorted(edges)], sort_keys=True)


def _family_status(entries, warnings=(), ignore_analysis=False):
    return ('complete' if not warnings and all(
        'theta_classification_error' not in entry['graph'] and
        (ignore_analysis or all(entry.get('analysis', {}).get(view, {}).get('status') == 'complete'
            for view in ('original', 'simplified'))) for entry in entries) else 'partial')


def publish_found(graph, positions, params, key, subgraphs, generate_pdf=True):
    """Merge a family search with earlier results and their analyses."""
    is_theta = key == 'theta'
    found = [{'index': i + 1, 'graph': graph_data(sub, include_coords=not is_theta),
              'analysis': {'original': {'status': 'not_precomputed'},
                           'simplified': {'status': 'not_precomputed'}}}
             for i, sub in enumerate(subgraphs)]
    warnings = list(getattr(subgraphs, 'warnings', ()))
    def merge(old):
        previous = {_result_key(entry['graph']): entry for entry in old.get('results', [])}
        retained = bool(key != 'theta' and warnings and old.get('status') == 'complete' and
                        all(_result_key(entry['graph']) in previous for entry in found))
        matched = set()
        entries = found[:]
        for entry in entries:
            result_key = _result_key(entry['graph'])
            prior = previous.get(result_key)
            if prior:
                matched.add(result_key)
                entry['analysis'] = prior.get('analysis', entry['analysis'])
                for name in ('knotpy_classification', 'fast_classification', 'yamada_classification'):
                    if name in prior['graph']:
                        entry['graph'].setdefault(name, prior['graph'][name])
                if 'theta_classification' not in entry['graph'] and 'theta_classification' in prior['graph']:
                    entry['graph']['theta_classification'] = prior['graph']['theta_classification']
                    entry['graph'].pop('theta_classification_error', None)
                elif ('theta_classification' not in entry['graph'] and
                      'theta_classification_error' not in entry['graph'] and
                      'theta_classification_error' in prior['graph']):
                    entry['graph']['theta_classification_error'] = prior['graph']['theta_classification_error']
        entries.extend(entry for rk, entry in previous.items() if rk not in matched)
        for i, entry in enumerate(entries):
            entry['index'] = i + 1
        section = {'status': _family_status(entries, () if retained else warnings, ignore_analysis=is_theta), 'results': entries}
        if key == 'theta':
            from theta_classification import KNOTTED_THETA_SEARCH_VERSION
            section['search_version'] = KNOTTED_THETA_SEARCH_VERSION
            section['candidates_examined'] = getattr(subgraphs, 'examined', None)
        if warnings:
            section['search_warnings'] = warnings
            if retained:
                section['retained_complete_search'] = True
        return section
    _update_section(graph, positions, params, key, merge, generate_pdf=generate_pdf)


def update_found_batch(graph, positions, params, key, updates, generate_pdf=False):
    """Merge analyses into matching results under the report lock."""
    updates = [(_result_key(graph_data(subgraph)), view, detail, classification)
               for subgraph, view, detail, classification in updates]
    def merge(section):
        entries = {_result_key(entry['graph']): entry for entry in section.get('results', [])}
        for result_key, view, detail, classification in updates:
            entry = entries.get(result_key)
            if entry is None:
                continue
            if classification is not None:
                name = _CLASSIFICATION_KEYS[classification['method']]
                entry['graph'][name] = classification
                if name == 'theta_classification':
                    entry['graph'].pop('theta_classification_error', None)
            if view is not None:
                current = entry['analysis'].get(view, {'status': 'not_precomputed'})
                if detail.get('status') == 'failed' and current.get('status') in ('complete', 'partial'):
                    entry['analysis'][view] = {**current, 'latest_error': detail.get('error')}
                else:
                    entry['analysis'][view] = {**current, **detail}
                    if detail.get('status') == 'complete':
                        entry['analysis'][view].pop('latest_error', None)
                        entry['analysis'][view].pop('error', None)
                if current.get('status') == 'complete' and detail.get('status') == 'partial':
                    entry['analysis'][view]['status'] = 'complete'
                if 'knotted_loops' in entry['analysis'][view] and (
                        'homfly' in entry['analysis'][view] or 'homfly' not in detail):
                    entry['analysis'][view]['status'] = 'complete'
        if 'results' in section:
            warnings = () if section.get('retained_complete_search') else section.get('search_warnings', ())
            section['status'] = _family_status(section['results'], warnings)
        return section
    _update_section(graph, positions, params, key, merge, generate_pdf=generate_pdf)


def update_found(graph, positions, params, key, subgraph, view=None, detail=None, classification=None,
                 generate_pdf=False):
    """Merge a later analysis into the matching result."""
    update_found_batch(graph, positions, params, key, [(subgraph, view, detail, classification)],
                       generate_pdf=generate_pdf)


def _report_manifest(graph, positions, params):
    location = report_location(graph, positions, params)
    if location is None:
        return None
    try:
        with open(os.path.join(location, 'latest.json'), encoding='utf-8') as f:
            manifest = json.load(f)
        digest = manifest['digest']
        if manifest['version'] != VERSION or not re.fullmatch(r'[0-9a-f]{64}', digest):
            raise ValueError('Invalid report manifest')
        return location, manifest
    except FileNotFoundError:
        return None


def report_paths(graph, positions, params):
    """{'pdf': path, 'json': path or None} of the current report, or None if its PDF is missing or
    outdated (refresh_pdf makes one). The JSON is None until report_json_path has built it."""
    found = _report_manifest(graph, positions, params)
    if found is None:
        return None
    location, manifest = found
    if manifest.get('pdf_version') != PDF_VERSION:
        return None
    digest = manifest['digest']
    pdf = os.path.join(location, f'{digest}.v{PDF_VERSION}.pdf')
    if not os.path.isfile(pdf):
        return None
    json_path, _ = _json_path_for_manifest(location, manifest)
    return {'pdf': pdf, 'json': None if manifest.get('json_stale') or not os.path.isfile(json_path) else json_path}


def report_json_path(graph, positions, params):
    """Path of the full report JSON, building it from the section files first if it is outdated."""
    location = report_location(graph, positions, params)
    if location is None or not os.path.isdir(location):
        return None
    with open(os.path.join(location, '.lock'), 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        found = _report_manifest(graph, positions, params)
        if found is not None:
            _, manifest = found
            path, _ = _json_path_for_manifest(location, manifest)
            if not manifest.get('json_stale') and os.path.isfile(path):
                return path
        skeleton = _ensure_meta(location, graph, positions, params)
        if found is None or found[1].get('pdf_version') != PDF_VERSION:
            _write_pdf_from_meta(location, skeleton)
        _, manifest = _report_manifest(graph, positions, params)
        manifest['json_sha256'] = _build_json(location, skeleton, manifest['digest'])
        manifest['gzipped'] = True
        manifest['json_stale'] = False
        _atomic_write(os.path.join(location, 'latest.json'), json.dumps(manifest).encode())
        return os.path.join(location, manifest['digest'] + '.json.gz')


def _json_path_for_manifest(location, manifest):
    """Return (path, gzipped) for the JSON data file described by manifest."""
    digest = manifest['digest']
    if manifest.get('gzipped'):
        return os.path.join(location, digest + '.json.gz'), True
    # Backward compat: some old manifests lack the flag; check both.
    gz_path = os.path.join(location, digest + '.json.gz')
    if os.path.isfile(gz_path):
        return gz_path, True
    return os.path.join(location, digest + '.json'), False


def _read_report(graph, positions, params):
    found = _report_manifest(graph, positions, params)
    if found is None:
        return None
    location, manifest = found
    path, gzipped = _json_path_for_manifest(location, manifest)
    try:
        file_size = os.path.getsize(path)
    except OSError:
        return None
    if file_size > _MAX_MONOLITHIC_COMPRESSED:
        log.warning("Report file %s (%d MB compressed) exceeds size limit; using section files",
                    path, file_size // 1024 // 1024)
        return None
    with open(path, 'rb') as f:
        raw = f.read()
    json_bytes = gzip.decompress(raw) if gzipped else raw
    if hashlib.sha256(json_bytes).hexdigest() != manifest.get('json_sha256', manifest['digest']):
        log.warning("Report file %s is corrupted (digest mismatch); treating as unavailable", path)
        return None
    report = json.loads(json_bytes)
    if report['version'] != VERSION or report['graph_identity'] != graph_identity(graph, positions, params):
        raise ValueError('Report does not match the loaded graph')
    return report


def load_report(graph, positions, params):
    location = report_location(graph, positions, params)
    if location is None:
        return None

    # Prefer the section-file format (report-meta.json + section-*.json.gz).
    skeleton = _read_report_meta(location)
    if skeleton is not None:
        if skeleton.get('graph_identity') != graph_identity(graph, positions, params):
            raise ValueError('Report does not match the loaded graph')
        any_changed = False
        for k in SECTIONS:
            sec = _read_section_file(location, k)
            if sec is not None and _migrate_section(k, sec):
                _write_section_file(location, k, sec)
                skeleton['sections'][k] = {f: d for f, d in sec.items() if f != 'results'}
                any_changed = True
        if any_changed:
            _write_report_meta(location, skeleton)
        return _assemble_full_report(location, skeleton)

    # Legacy: monolithic report (skipped if file > _MAX_MONOLITHIC_COMPRESSED).
    report = _read_report(graph, positions, params)
    if report is None:
        return None
    from theta_classification import KNOTTED_THETA_SEARCH_VERSION
    theta = report['sections'].get('theta')
    if (RETIRED_SECTION not in report['sections'] and
            theta is not None and theta.get('search_version') == KNOTTED_THETA_SEARCH_VERSION):
        return report
    with open(os.path.join(location, '.lock'), 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        report = _read_report(graph, positions, params)
        if report is not None and _migrate_sections(report):
            _write_report(location, report)
        return report


def refresh_pdf(graph, positions, params):
    """Upgrade an existing report's PDF without recomputing or changing its JSON."""
    location = report_location(graph, positions, params)
    if location is None or not os.path.isdir(location):
        return False
    with open(os.path.join(location, '.lock'), 'a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if _read_report_meta(location) is None and _report_manifest(graph, positions, params) is None:
            return False
        skeleton = _ensure_meta(location, graph, positions, params)
        # Apply pending migrations (only the small theta section has any).
        section = _read_section_file(location, 'theta')
        if section is not None and _migrate_section('theta', section):
            _write_section_file(location, 'theta', section)
            skeleton['sections']['theta'] = _section_meta('theta', section)
        _write_report_meta(location, skeleton)
        _write_pdf_from_meta(location, skeleton)
        return True
