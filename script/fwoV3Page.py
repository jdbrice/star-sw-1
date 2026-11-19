#!/usr/bin/env python3
"""Assemble FstOuterSensorOverlap_v2/index.html from page_template.html.

  python3 script/fwoV3Page.py <template> <fragment-dir> <out-html>

The template carries @@TAB_*@@ markers, one per HTML fragment that
script/fwoV3Tables.C writes, plus @@PAIRMAPS@@ for the 3 x 12 table of raw
pair maps and @@DATE@@. The page is never edited directly: it is rebuilt from
the template plus the fragments, so a number on the page cannot drift from the
macro that produced it.
"""

import os
import sys
import datetime


def pairmap_table(plotdir, relplots="plots"):
    """The 6 x 6 table of raw pair maps.

    Six rows, one per disk and HSS half; six columns, one per junction within
    a half. Column k holds junction k on a half-0 row and junction k+6 on a
    half-1 row, so the LAST column holds both seams: junction 6 closes half 0
    and junction 12 closes half 1. The other five columns of a row are that
    half's own wedge-to-wedge joints.
    """
    out = []
    hdr = ['<TR BGCOLOR="#ccccee"><TH>&nbsp;</TH>']
    for c in range(1, 7):
        seam = (c == 6)
        bg = ' BGCOLOR="#ffdddd"' if seam else ''
        top = f'J{c} (W{c}&ndash;{c + 1})'
        bot = f'J{c + 6} (W{c + 6}&ndash;{(c + 6) % 12 + 1})'
        tag = '<br><small>both are HSS seams</small>' if seam else ''
        hdr.append(f'<TH{bg}>{top}<br>{bot}{tag}</TH>')
    hdr.append('</TR>')
    out.append(''.join(hdr))
    for d in range(1, 4):
        for h in range(2):
            lo = 1 + 6 * h
            label = (f'<b>disk {d}</b><br>half {h}<br>'
                     f'<small>wedges {1 + 6 * h}&ndash;{6 + 6 * h}</small>')
            row = [f'<TR><TD BGCOLOR="#ccccee" align=center>{label}</TD>']
            for c in range(6):
                j = lo + c
                png = f'pairmap_D{d}_J{j:02d}.png'
                if not os.path.exists(os.path.join(plotdir, png)):
                    row.append('<TD align=center>&mdash;</TD>')
                    continue
                row.append(f'<TD align=center><a href="{relplots}/{png}">'
                           f'<img src="{relplots}/{png}" height="150"></a></TD>')
            row.append('</TR>')
            out.append(''.join(row))
    return '\n'.join(out)


def main():
    if len(sys.argv) != 4:
        print(__doc__)
        return 1
    tmpl, fragdir, outfile = sys.argv[1], sys.argv[2], sys.argv[3]

    with open(tmpl) as fh:
        page = fh.read()

    pagedir = os.path.dirname(os.path.abspath(outfile))
    plotdir = os.path.join(pagedir, 'plots')

    page = page.replace('@@PAIRMAPS@@', pairmap_table(plotdir))
    page = page.replace('@@DATE@@', datetime.date.today().strftime('%Y-%m-%d'))

    for name in sorted(os.listdir(fragdir)):
        if not name.startswith('tab_') or not name.endswith('.html'):
            continue
        marker = '@@' + name[:-5].upper() + '@@'
        with open(os.path.join(fragdir, name)) as fh:
            page = page.replace(marker, fh.read())

    left = [tok for tok in page.split('@@') if 0 < len(tok) < 40 and tok.isupper()]
    if '@@' in page:
        print('UNFILLED MARKERS still in the page: %s' % sorted(set(left)))
        return 2

    with open(outfile, 'w') as fh:
        fh.write(page)
    print('wrote %s (%d bytes)' % (outfile, len(page)))
    return 0


if __name__ == '__main__':
    sys.exit(main())
