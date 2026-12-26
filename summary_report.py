"""General report across structures: the topology types found and the number of subgraphs in each category.

Built from the per-structure report metadata (report-meta.json summaries), so it never loads the results
themselves and stays cheap however large a structure's report is. Written by
``precompute_cache.py --summary-report`` (and at the end of every precompute run) to
``knot_cache/reports/_summary/summary.{json,pdf}``.
"""
import json
import os
from collections import Counter
from datetime import datetime, timezone
from xml.sax.saxutils import escape

import graph_algorithms as ga
from structure_reports import SECTIONS, _atomic_write
from theta_classification import METHOD_LABELS, METHODS as THETA_METHODS

NO_KNOT = 'no knotted loop'
NOT_ANALYZED = 'not analyzed'
SOURCE_LABELS = {'simplified': 'Simplified', 'topoly': 'Topoly (Internal reduction)'}


def summary_dir():
    return os.path.join(ga.KNOT_CACHE_DIR, 'reports', '_summary')


def _section_row(key, meta):
    """Status, subgraph count and topology type counts of one report section."""
    summary = meta.get('summary') or {}
    row = {'status': meta.get('status', 'not_precomputed'), 'subgraphs': summary.get('results', 0),
           'types': {}}
    if not summary:
        return row
    if key == 'knotted_loops':
        row['types'] = dict(summary.get('knot_types', {}))
        return row
    if key == 'theta':
        methods = summary.get('theta_methods') or ['topoly', 'knotpy', 'yamada']
        per_method = {m: Counter() for m in methods}
        for entry in summary.get('theta_types', []):
            *texts, _constituent, count = entry
            for m, text in zip(methods, texts):
                per_method[m][text] += count
        row['types'] = dict(per_method.get('topoly', Counter()))
        row['methods'] = {m: dict(c) for m, c in per_method.items()}
        row['methods_agree'] = summary.get('theta_methods_agree')
        return row
    # Obstruction families: subgraphs by the knot types of the loops found within them (original view).
    ka = summary.get('views', {}).get('original', {}).get('knot_analysis', {})
    types = Counter(ka.get('types', {}))
    if ka.get('without'):
        types[NO_KNOT] += ka['without']
    if row['subgraphs'] > ka.get('analyzed', 0):
        types[NOT_ANALYZED] += row['subgraphs'] - ka.get('analyzed', 0)
    row['types'] = dict(types)
    return row


def build_summary(entries):
    """entries: [(structure id, source, report meta or None, error or None)] -> summary dict."""
    structures, totals = [], {}
    for sid, source, meta, error in entries:
        item = {'id': sid, 'source': source}
        if meta is None:
            item['error'] = error or 'no report'
            structures.append(item)
            continue
        item['graph'] = meta.get('graph')
        item['sections'] = {k: _section_row(k, meta['sections'].get(k, {})) for k in SECTIONS}
        structures.append(item)
        src_totals = totals.setdefault(source, {k: {'structures': 0, 'complete': 0, 'subgraphs': 0,
                                                    'types': Counter(), 'methods': {}, 'methods_agree': 0}
                                                for k in SECTIONS})
        for k, row in item['sections'].items():
            t = src_totals[k]
            if row['status'] in ('complete', 'partial'):
                t['structures'] += 1
                t['complete'] += row['status'] == 'complete'
            t['subgraphs'] += row['subgraphs']
            t['types'].update(row['types'])
            for m, counts in row.get('methods', {}).items():
                t['methods'].setdefault(m, Counter()).update(counts)
            t['methods_agree'] += row.get('methods_agree') or 0
    for src_totals in totals.values():
        for t in src_totals.values():
            t['types'] = dict(t['types'])
            t['methods'] = {m: dict(c) for m, c in t['methods'].items()}
    return {'generated_at': datetime.now(timezone.utc).isoformat(), 'sections': {k: v[0] for k, v in SECTIONS.items()},
            'theta_methods': {m: METHOD_LABELS[m] for m in THETA_METHODS},
            'structures': structures, 'totals': totals}


def _type_sort_key(item):
    label, count = item
    return (label in (NO_KNOT, NOT_ANALYZED), -count, label)


def _types_text(types):
    return ', '.join(f'{label}: {count}' for label, count in sorted(types.items(), key=_type_sort_key)) or '—'


def summary_pdf(summary):
    from io import BytesIO
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4, landscape
    from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
    from reportlab.platypus import PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

    buffer = BytesIO()
    styles = getSampleStyleSheet()
    body = ParagraphStyle('SBody', parent=styles['BodyText'], fontSize=8.5, leading=11,
                          textColor=colors.HexColor('#253449'))
    cell = ParagraphStyle('SCell', parent=body, fontSize=7.5, leading=9.5)
    hdr = ParagraphStyle('SHdr', parent=cell, fontName='Helvetica-Bold')
    title = ParagraphStyle('STitle', parent=styles['Title'], fontSize=18, leading=22, alignment=0,
                           textColor=colors.HexColor('#173b65'))
    h2 = ParagraphStyle('SH2', parent=body, fontName='Helvetica-Bold', fontSize=11, leading=15,
                        spaceBefore=8, spaceAfter=3, textColor=colors.HexColor('#173b65'))
    note = ParagraphStyle('SNote', parent=body, fontName='Helvetica-Oblique', fontSize=7.5,
                          textColor=colors.HexColor('#526277'))
    doc = SimpleDocTemplate(buffer, pagesize=landscape(A4), title='Spatial graph summary report',
                            leftMargin=28, rightMargin=28, topMargin=28, bottomMargin=30)
    width = doc.width
    titles = summary['sections']
    methods = list(summary['theta_methods'])

    def table(rows, col_widths, total_row=False):
        t = Table([[Paragraph(escape(str(c)), hdr if i == 0 or (total_row and i == len(rows) - 1) else cell)
                    for c in row] for i, row in enumerate(rows)], colWidths=col_widths, repeatRows=1, hAlign='LEFT')
        style = [('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#dde6f0')),
                 ('ROWBACKGROUNDS', (0, 1), (-1, -1), [colors.HexColor('#f7fafc'), colors.HexColor('#eef3f8')]),
                 ('GRID', (0, 0), (-1, -1), 0.3, colors.HexColor('#b0bec5')),
                 ('VALIGN', (0, 0), (-1, -1), 'TOP'),
                 ('LEFTPADDING', (0, 0), (-1, -1), 3), ('RIGHTPADDING', (0, 0), (-1, -1), 3),
                 ('TOPPADDING', (0, 0), (-1, -1), 2), ('BOTTOMPADDING', (0, 0), (-1, -1), 2)]
        if total_row:
            style.append(('BACKGROUND', (0, -1), (-1, -1), colors.HexColor('#dde6f0')))
        t.setStyle(TableStyle(style))
        return t

    story = [Paragraph('Spatial graph summary report', title),
             Paragraph(escape(f"Generated {summary['generated_at']}. "
                              f"{sum('sections' in s for s in summary['structures'])} structure reports."), body),
             Paragraph('Topology types: knot types of whole-graph knotted loops (counted per loop); for K_3,3 / K_5 '
                       'families the knot types of the loops found within each subgraph (original view; a subgraph '
                       'with several types is counted once per type, so type counts can exceed the subgraph count); '
                       'for theta curves the Yamada classification by topoly, with the other methods in the '
                       'validation tables. Partial sections were cut short by a search limit.', note),
             Spacer(1, 6)]

    for source in sorted({s['source'] for s in summary['structures']}):
        story.append(Paragraph(escape(f"Structures — {SOURCE_LABELS.get(source, source)}"), h2))
        for item in (s for s in summary['structures'] if s['source'] == source):
            label = item['id'] + (f" ({item['graph']['nodes']} nodes, {item['graph']['edges']} edges)"
                                  if item.get('graph') else '')
            if 'sections' not in item:
                story.append(Paragraph(escape(f"{item['id']}: {item['error']}"), body))
                continue
            rows = [['Category', 'Status', 'Subgraphs', 'Topology types (number of subgraphs)']]
            for k, row in item['sections'].items():
                types = _types_text(row['types'])
                if k == 'theta' and row.get('methods_agree') is not None and row['subgraphs']:
                    types += f" — all {len(row.get('methods', {}))} Yamada methods agree on " \
                             f"{row['methods_agree']} of {row['subgraphs']}"
                rows.append([titles[k], row['status'].replace('_', ' '), row['subgraphs'], types])
            story.append(Paragraph(escape(label), ParagraphStyle('SH3', parent=body, fontName='Helvetica-Bold',
                                                                 spaceBefore=5)))
            story.append(table(rows, [150, 70, 55, width - 275]))
            disagreements = {m: c for m, c in item['sections']['theta'].get('methods', {}).items()
                             if c != item['sections']['theta'].get('methods', {}).get('topoly')}
            if disagreements:
                story.append(Paragraph(escape('Theta Yamada methods differ: ' + '; '.join(
                    f"{METHOD_LABELS.get(m, m)}: {_types_text(c)}" for m, c in disagreements.items())), note))

    story.append(PageBreak())
    story.append(Paragraph('Totals', title))
    for source, src_totals in sorted(summary['totals'].items()):
        story.append(Paragraph(escape(f"Sums by category — {SOURCE_LABELS.get(source, source)}"), h2))
        rows = [['Category', 'Structures with results (complete)', 'Subgraphs', 'Topology types (summed)']]
        for k, t in src_totals.items():
            rows.append([titles[k], f"{t['structures']} ({t['complete']})", t['subgraphs'], _types_text(t['types'])])
        rows.append(['All subgraph categories', '',
                     sum(t['subgraphs'] for k, t in src_totals.items() if k != 'knotted_loops'), ''])
        story.append(table(rows, [150, 110, 55, width - 315], total_row=True))

        for k, t in src_totals.items():
            if not t['types']:
                continue
            story.append(Paragraph(escape(f"{titles[k]} — sums by type"), ParagraphStyle(
                'SH3b', parent=body, fontName='Helvetica-Bold', spaceBefore=6)))
            if k == 'theta' and t['methods']:
                cols = [m for m in methods if m in t['methods']]
                labels = sorted({lbl for m in cols for lbl in t['methods'][m]},
                                key=lambda lbl: (-t['methods'].get('topoly', {}).get(lbl, 0), lbl))
                rows = [['Yamada type', *(METHOD_LABELS[m] for m in cols)]]
                rows += [[lbl, *(t['methods'][m].get(lbl, 0) for m in cols)] for lbl in labels]
                rows.append(['Total', *(sum(t['methods'][m].values()) for m in cols)])
                story.append(table(rows, [200] + [90] * len(cols), total_row=True))
                story.append(Paragraph(escape(f"All {len(cols)} methods agree on {t['methods_agree']} of "
                                              f"{t['subgraphs']} theta curves."), note))
            else:
                items = sorted(t['types'].items(), key=_type_sort_key)
                rows = [['Type', 'Subgraphs' if k != 'knotted_loops' else 'Loops'], *items]
                if k == 'knotted_loops':
                    rows.append(['Total', sum(c for _, c in items)])
                story.append(table(rows, [200, 90], total_row=k == 'knotted_loops'))

    def footer(canvas, d):
        canvas.saveState()
        canvas.setFont('Helvetica', 7.5)
        canvas.setFillColor(colors.HexColor('#64748b'))
        canvas.drawString(d.leftMargin, 14, 'Spatial graph summary report')
        canvas.drawRightString(d.pagesize[0] - d.rightMargin, 14, f'Page {d.page}')
        canvas.restoreState()

    doc.build(story, onFirstPage=footer, onLaterPages=footer)
    return buffer.getvalue()


def summary_pdf_path():
    """Path of the latest summary PDF, or None if it has not been written yet."""
    path = os.path.join(summary_dir(), 'summary.pdf')
    return path if os.path.exists(path) else None


def write_summary(entries):
    """Write summary.json and summary.pdf; returns their paths."""
    summary = build_summary(entries)
    directory = summary_dir()
    os.makedirs(directory, exist_ok=True)
    json_path = os.path.join(directory, 'summary.json')
    pdf_path = os.path.join(directory, 'summary.pdf')
    _atomic_write(json_path, json.dumps(summary, indent=1, allow_nan=False).encode())
    _atomic_write(pdf_path, summary_pdf(summary))
    return json_path, pdf_path
