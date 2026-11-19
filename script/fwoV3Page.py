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
    """The 3 x 12 table of raw pair maps, seam columns marked in the header."""
    out = []
    hdr = ['<TR BGCOLOR="#ccccee"><TH>&nbsp;</TH>']
    for j in range(1, 13):
        seam = j in (6, 12)
        bg = ' BGCOLOR="#ffdddd"' if seam else ''
        label = f'{j}<br><small>SEAM</small>' if seam else str(j)
        hdr.append(f'<TH{bg}>{label}</TH>')
    hdr.append('</TR>')
    out.append(''.join(hdr))
    for d in range(1, 4):
        row = [f'<TR><TD BGCOLOR="#ccccee" align=center><b>disk<br>{d}</b></TD>']
        for j in range(1, 13):
            png = f'pairmap_D{d}_J{j:02d}.png'
            if not os.path.exists(os.path.join(plotdir, png)):
                row.append('<TD align=center>&mdash;</TD>')
                continue
            row.append(f'<TD><a href="{relplots}/{png}">'
                       f'<img src="{relplots}/{png}" height="110"></a></TD>')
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
