# **************************************************************************
# * Cufflinks/Cuffdiff native expression results viewer
# * GNU General Public License, version 3 or later.
# **************************************************************************
import csv
import math
import os
import tkinter as tk
from tkinter import ttk

from pyworkflow.protocol.params import EnumParam, IntParam, LabelParam
from pyworkflow.viewer import DESKTOP_TKINTER, ProtocolViewer
from pwem.viewers import EmPlotter, TableView
from pwchem.protocols import ProtCufflinks


def _number(value):
    try:
        value = float(value)
        return value if math.isfinite(value) else None
    except (ValueError, TypeError):
        return None


def _correlation(x, y):
    if len(x) < 2:
        return None
    mx, my = sum(x) / len(x), sum(y) / len(y)
    xx = sum((v - mx) ** 2 for v in x)
    yy = sum((v - my) ** 2 for v in y)
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / math.sqrt(xx * yy) if xx and yy else None


def _ranks(values):
    positions = sorted(range(len(values)), key=lambda index: values[index])
    ranks = [0] * len(values)
    i = 0
    while i < len(positions):
        j = i + 1
        while j < len(positions) and values[positions[j]] == values[positions[i]]:
            j += 1
        for index in positions[i:j]:
            ranks[index] = (i + 1 + j) / 2
        i = j
    return ranks


class CufflinksViewer(ProtocolViewer):
    _label = 'Cufflinks / Cuffdiff results'
    _targets = [ProtCufflinks]
    _environments = [DESKTOP_TKINTER]

    def _defineParams(self, form):
        obj = getattr(self.protocol, 'outputExpression', None)
        if obj is None:
            return
        form.addSection(label='Expression results')
        form.addParam('level', EnumParam, choices=['Genes', 'Transcripts'], default=0, label='Analysis level:')
        form.addParam('topCount', IntParam, default=20, label='Number of top features:')
        if any(path and os.path.isfile(path) for path in (obj.getGenesFile(), obj.getFileName())):
            form.addParam('tracking', LabelParam, label='Open expression table')
            form.addParam('distribution', LabelParam, label='Show expression distribution')
            form.addParam('top', LabelParam, label='Show top expressed features')
        if obj.getProgram() == 'cuffdiff' and any(path and os.path.isfile(path) for path in
                                                  (obj.getGeneDiffFile(), obj.getIsoformDiffFile())):
            form.addSection(label='Differential expression (one BAM per condition; no replicates)')
            for name, label in [('diff', 'Open differential expression table'),
                                ('diffSummary', 'Show differential expression summary'),
                                ('volcano', 'Show volcano plot'), ('ma', 'Show MA plot'),
                                ('correlation', 'Show expression correlation')]:
                form.addParam(name, LabelParam, label=label)

    def _getVisualizeDict(self):
        return {name: getattr(self, '_' + name) for name in
                ('tracking', 'distribution', 'top', 'diff', 'diffSummary', 'volcano', 'ma', 'correlation')}

    def _path(self, diff=False):
        obj = self.protocol.outputExpression
        if diff:
            return obj.getGeneDiffFile() if self.level.get() == 0 else obj.getIsoformDiffFile()
        return obj.getGenesFile() if self.level.get() == 0 else obj.getFileName()

    def _read(self, diff=False):
        path = self._path(diff)
        if not path or not os.path.isfile(path):
            raise RuntimeError('The selected results file is unavailable.')
        with open(path, newline='') as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            return reader.fieldnames or [], list(reader)

    def _columns(self):
        obj = self.protocol.outputExpression
        return ([obj.getSampleFpkmColumn(), obj.getComparisonFpkmColumn()] if obj.getProgram() == 'cuffdiff'
                else ['FPKM'])

    def _labels(self):
        obj = self.protocol.outputExpression
        return ([obj.getSampleLabel(), obj.getComparisonLabel()] if obj.getProgram() == 'cuffdiff'
                else [obj.getSampleName() or 'Sample'])

    @staticmethod
    def _validValue(row, column):
        status = column[:-5] + '_status' if column != 'FPKM' else 'FPKM_status'
        value = _number(row.get(column))
        return value if row.get(status) == 'OK' and value is not None and value >= 0 else None

    def _table(self, diff):
        try:
            fields, rows = self._read(diff)
            if diff:
                wanted = ['test_id', 'gene_id', 'gene', 'locus', 'sample_1', 'sample_2', 'value_1',
                          'value_2', 'log2(fold_change)', 'test_stat', 'p_value', 'q_value', 'status', 'significant']
            else:
                wanted = ['gene_id', 'gene_short_name', 'tracking_id', 'nearest_ref_id', 'locus', 'length']
                for col in self._columns():
                    prefix = col[:-5] if col != 'FPKM' else 'FPKM'
                    wanted.extend([col, prefix + '_conf_lo', prefix + '_conf_hi', prefix + '_status'])
            cols = [col for col in wanted if col in fields]
            window = tk.Toplevel()
            window.title('Differential expression (log2 second / first)' if diff else 'Expression tracking')
            query = tk.StringVar()
            ttk.Label(window, text='Search all columns:').pack(anchor='w')
            ttk.Entry(window, textvariable=query).pack(fill='x')
            frame = ttk.Frame(window)
            frame.pack(fill='both', expand=True)
            tree = ttk.Treeview(frame, columns=cols, show='headings', height=20)
            tree.pack(side='left', fill='both', expand=True)
            scroll = ttk.Scrollbar(frame, orient='vertical', command=tree.yview)
            scroll.pack(side='right', fill='y')
            tree.configure(yscrollcommand=scroll.set)
            def sort(column, reverse=False):
                def key(item):
                    value = tree.set(item, column)
                    numeric = _number(value)
                    return (0, numeric) if numeric is not None else (1, value.lower())
                for index, item in enumerate(sorted(tree.get_children(''), key=key, reverse=reverse)):
                    tree.move(item, '', index)
                tree.heading(column, command=lambda: sort(column, not reverse))
            for col in cols:
                tree.heading(col, text=col, command=lambda c=col: sort(c))
                tree.column(col, width=130, stretch=True)
            def update(*_):
                tree.delete(*tree.get_children())
                term = query.get().lower()
                for row in rows:
                    values = [row.get(col, '') or '' for col in cols]
                    if not term or any(term in value.lower() for value in values):
                        tree.insert('', 'end', values=values)
            query.trace_add('write', update)
            update()
            return []
        except (OSError, ValueError, RuntimeError) as error:
            return [self.errorMessage(str(error), 'Expression table')]

    def _tracking(self, paramName=None):
        return self._table(False)

    def _diff(self, paramName=None):
        return self._table(True)

    def _distribution(self, paramName=None):
        try:
            _, rows = self._read()
            values = [[math.log2(v + 1) for row in rows for v in [self._validValue(row, col)] if v is not None]
                      for col in self._columns()]
            plot = EmPlotter(windowTitle='Expression distribution')
            ax = plot.createSubPlot('Expression distribution', 'log2(FPKM + 1)', 'Features')
            ax.hist(values, bins=30, label=self._labels(), alpha=0.6)
            ax.legend()
            return [plot]
        except (OSError, ValueError, RuntimeError) as error:
            return [self.errorMessage(str(error), 'Expression distribution')]

    def _top(self, paramName=None):
        try:
            _, rows = self._read()
            columns = self._columns()
            ranked = []
            for row in rows:
                values = [self._validValue(row, col) for col in columns]
                if all(value is not None for value in values):
                    ranked.append((sum(values) / len(values), row.get('gene_short_name') or row.get('tracking_id'), values))
            ranked.sort(key=lambda item: item[0], reverse=True)
            ranked = ranked[:max(1, self.topCount.get())][::-1]
            plot = EmPlotter(windowTitle='Top expressed features')
            ax = plot.createSubPlot('Top features by mean FPKM across conditions', 'FPKM', '')
            positions = list(range(len(ranked)))
            for index, label in enumerate(self._labels()):
                height = 0.8 / len(columns)
                ax.barh([pos - 0.4 + (index + 0.5) * height for pos in positions],
                        [item[2][index] for item in ranked], height=height, label=label)
            ax.set_yticks(positions)
            ax.set_yticklabels([item[1] for item in ranked])
            ax.legend()
            return [plot]
        except (OSError, ValueError, RuntimeError) as error:
            return [self.errorMessage(str(error), 'Top expressed features')]

    def _diffSummary(self, paramName=None):
        try:
            _, rows = self._read(True)
            counts = {}
            for row in rows:
                status = row.get('status', 'Unknown')
                if status == 'OK':
                    flag = row.get('significant', '').lower()
                    q = _number(row.get('q_value'))
                    if q is None or not 0 <= q <= 1:
                        status = 'Tested: adjusted p-value unavailable'
                    elif flag == 'yes':
                        try:
                            change = float(row.get('log2(fold_change)', 'nan'))
                        except ValueError:
                            change = float('nan')
                        status = ('Significant: higher in first' if change < 0 else
                                  'Significant: higher in second' if change > 0 else 'Significant: direction unavailable')
                    elif flag == 'no':
                        status = 'Not significant'
                    else:
                        status = 'Tested: significance unavailable'
                counts[status] = counts.get(status, 0) + 1
            TableView(headerList=['Native outcome', 'Count'], dataList=list(counts.items()),
                      title='Differential expression summary', height=max(4, len(counts)), width=600)
            return []
        except (OSError, ValueError, RuntimeError) as error:
            return [self.errorMessage(str(error), 'Differential expression summary')]

    def _volcano(self, paramName=None):
        return self._diffPlot('volcano')

    def _ma(self, paramName=None):
        return self._diffPlot('ma')

    def _diffPlot(self, kind):
        try:
            _, rows = self._read(True)
            plot = EmPlotter(windowTitle=kind.upper() + ' plot')
            labels = self._labels()
            ax = plot.createSubPlot('No replicates; infinite fold changes and zero p-values omitted' if kind == 'volcano'
                                    else 'No replicates; infinite fold changes and zero means omitted',
                                    'log2({} / {})'.format(labels[1], labels[0]) if kind == 'volcano' else 'log2 mean FPKM',
                                    '-log10(p-value)' if kind == 'volcano' else 'log2({} / {})'.format(labels[1], labels[0]))
            groups = {'Not significant': ([], []), 'Higher in first': ([], []), 'Higher in second': ([], [])}
            for row in rows:
                if row.get('status') != 'OK' or row.get('significant', '').lower() not in ('yes', 'no'):
                    continue
                fc = _number(row.get('log2(fold_change)'))
                q = _number(row.get('q_value'))
                if fc is None or q is None or not 0 <= q <= 1:
                    continue
                if kind == 'volcano':
                    p = _number(row.get('p_value'))
                    if p is None or not 0 < p <= 1:
                        continue
                    x, y = fc, -math.log10(p)
                else:
                    a, b = _number(row.get('value_1')), _number(row.get('value_2'))
                    if a is None or b is None or a < 0 or b < 0 or a + b == 0:
                        continue
                    x, y = math.log2((a + b) / 2), fc
                if row.get('significant', '').lower() == 'yes' and fc == 0:
                    continue
                group = ('Higher in first' if fc < 0 else 'Higher in second') if row.get('significant', '').lower() == 'yes' else 'Not significant'
                groups[group][0].append(x)
                groups[group][1].append(y)
            for name, (x, y) in groups.items():
                ax.scatter(x, y, s=8, alpha=0.6, label=name)
            ax.legend()
            return [plot]
        except (OSError, ValueError, RuntimeError) as error:
            return [self.errorMessage(str(error), 'Differential plot')]

    def _correlation(self, paramName=None):
        try:
            _, rows = self._read()
            cols = self._columns()
            pairs = [(math.log2(a + 1), math.log2(b + 1)) for row in rows
                     for a, b in [(self._validValue(row, cols[0]), self._validValue(row, cols[1]))]
                     if a is not None and b is not None]
            plot = EmPlotter(windowTitle='Expression correlation')
            labels = self._labels()
            ax = plot.createSubPlot('{} features; correlation is not biological equivalence'.format(len(pairs)),
                                    'log2({} FPKM + 1)'.format(labels[0]), 'log2({} FPKM + 1)'.format(labels[1]))
            if pairs:
                x, y = zip(*pairs)
                ax.scatter(x, y, s=8, alpha=0.5)
                limit = max(max(x), max(y), 1)
                ax.plot([0, limit], [0, limit], color='black', linestyle='--')
                pearson, spearman = _correlation(x, y), _correlation(_ranks(x), _ranks(y))
                def fmt(value):
                    return '{:.3f}'.format(value) if value is not None else 'unavailable'
                ax.text(0.03, 0.97, 'Pearson: {}\nSpearman: {}'.format(fmt(pearson), fmt(spearman)),
                        transform=ax.transAxes, va='top')
            return [plot]
        except (OSError, ValueError, RuntimeError) as error:
            return [self.errorMessage(str(error), 'Expression correlation')]
