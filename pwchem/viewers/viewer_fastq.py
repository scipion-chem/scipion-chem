# **************************************************************************
# *
# * Authors:     Laura Pérez Liens (laura.perez@cnb.csic.es)
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 3 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************
from pathlib import Path
import json
import webbrowser
import zipfile
import tkinter as tk
from tkinter import ttk

from pyworkflow.viewer import Viewer, ProtocolViewer, DESKTOP_TKINTER
from pyworkflow.protocol.params import LabelParam
from pwem.viewers import TableView, EmPlotter

from pwchem.objects import FastqFile
from pwchem.protocols import ProtImportFastq, ProtFastpFilter


READ_FILTERING_OUTCOMES = 'Read filtering outcomes'


class FastqHtmlViewer(Viewer):
    """Open FASTQ HTML reports stored in a FastqFile object.

    All reports are checked before the browser is launched. Duplicate paths
    open once, and local file URIs preserve spaces, accents and URL characters.
    """

    _label = 'FASTQ HTML reports viewer'
    _targets = [FastqFile]
    _environments = [DESKTOP_TKINTER]

    def _visualize(self, obj, **kwargs):
        htmlFiles = obj.getHtmlFiles()

        if not htmlFiles:
            raise RuntimeError(
                'No HTML reports found for this FASTQ object.'
            )

        paths = [Path(path).absolute() for path in dict.fromkeys(htmlFiles)]
        for path in paths:
            if not path.is_file() or path.stat().st_size == 0:
                raise RuntimeError('HTML report is missing or empty: {}'.format(path))
            if path.suffix.lower() != '.html':
                raise RuntimeError('Report is not an HTML file: {}'.format(path))
        for path in paths:
            webbrowser.open(path.as_uri())
        return []


class ImportFastqViewer(ProtocolViewer):
    """Show import metadata and the original FastQC results."""

    _label = 'FASTQ results viewer'
    _targets = [ProtImportFastq]
    _environments = [DESKTOP_TKINTER]

    def _reports(self):
        obj = getattr(self.protocol, 'outputFastq', None)
        if obj is None:
            return []
        paths = ([obj.getFastqcHtmlR1(), obj.getFastqcHtmlR2()] if obj.isPaired()
                 else [obj.getFastqcHtml()])
        return [Path(path) if path and Path(path).is_file() and Path(path).stat().st_size else None
                for path in paths]

    def _defineParams(self, form):
        form.addSection(label='FASTQ results')
        if not hasattr(self.protocol, 'outputFastq'):
            return
        form.addParam('summary', LabelParam, label='Show FASTQ summary')
        reports = self._reports()
        paired = self.protocol.outputFastq.isPaired()
        for index, path in enumerate(reports):
            if path:
                form.addParam('report{}'.format(index + 1), LabelParam,
                              label='Open FastQC report' + (' R{}'.format(index + 1) if paired else ''))
        if any(path and path.with_suffix('.zip').is_file() for path in reports):
            form.addParam('overview', LabelParam, label='Show FastQC overview')

    def _getVisualizeDict(self):
        return {'summary': self._summary, 'report1': self._report1,
                'report2': self._report2, 'overview': self._overview}

    def _summary(self, paramName=None):
        obj = self.protocol.outputFastq
        reports = self._reports()
        rows = [('Sample name', obj.getSampleName()),
                ('Sequencing type', 'Paired-end' if obj.isPaired() else 'Single-end'),
                ('FASTQ format', obj.getFormat()),
                ('Compression', 'Gzip' if obj.isCompressed() else 'None')]
        if obj.isPaired():
            rows.extend([('Number of read pairs', obj.getNumReads()),
                         ('Total reads', 2 * obj.getNumReads())])
        else:
            rows.append(('Number of reads', obj.getNumReads()))
        rows.extend([('Mean read length', '{} bp'.format(obj.getReadLength())),
                     ('Quality scores', 'Yes' if obj.hasQuality() else 'No'),
                     ('FastQC execution status', 'Executed' if self.protocol.runFastqc.get() else 'Not executed')])
        for index, path in enumerate(reports):
            label = 'FastQC report' + (' R{}'.format(index + 1) if obj.isPaired() else '')
            rows.append((label, str(path) if path else 'Unavailable'))
        TableView(headerList=['Property', 'Value'], dataList=rows, title='FASTQ summary', height=len(rows), width=900)
        return []

    def _openReport(self, index):
        reports = self._reports()
        if index >= len(reports) or reports[index] is None:
            return [self.errorMessage('FastQC report is unavailable.', 'FastQC')]
        webbrowser.open(reports[index].absolute().as_uri())
        return []

    def _report1(self, paramName=None):
        return self._openReport(0)

    def _report2(self, paramName=None):
        return self._openReport(1)

    def _overview(self, paramName=None):
        results = []
        try:
            for path in self._reports():
                results.append(readFastqcModules(path))
            names = list(dict.fromkeys(name for result in results for name in result))
            rows = [(name, *(result.get(name, 'Unavailable') for result in results)) for name in names]
            columns = ['Module'] + (['R1', 'R2'] if self.protocol.outputFastq.isPaired() else ['Status'])
            TableView(headerList=columns, dataList=rows, title='FastQC overview', height=max(3, len(rows)), width=700)
            return []
        except (OSError, ValueError, zipfile.BadZipFile) as error:
            return [self.errorMessage(str(error), 'FastQC overview')]


def readFastqcModules(path):
    archive = Path(path).with_suffix('.zip') if path else None
    if not archive or not archive.is_file():
        return {}
    with zipfile.ZipFile(archive) as zf:
        names = [name for name in zf.namelist() if name.endswith('/summary.txt')]
        if len(names) != 1:
            raise ValueError('FastQC summary is missing or ambiguous: {}'.format(archive))
        return {parts[1]: parts[0] for parts in
                (line.split('\t', 2) for line in zf.read(names[0]).decode('utf-8').splitlines())}


class FastpViewer(ProtocolViewer):
    """Display fastp statistics and original reports without rereading FASTQs."""

    _label = 'fastp results viewer'
    _targets = [ProtFastpFilter]
    _environments = [DESKTOP_TKINTER]

    def _output(self):
        return getattr(self.protocol, 'outputFastq', None)

    @staticmethod
    def _qcPaths(obj):
        if not obj:
            return []
        return ([obj.getFastqcHtmlR1(), obj.getFastqcHtmlR2()] if obj.isPaired()
                else [obj.getFastqcHtml()])

    def _defineParams(self, form):
        obj = self._output()
        if obj is None:
            return
        form.addSection(label='fastp results')
        if obj.getFastpJson() and Path(obj.getFastpJson()).is_file():
            form.addParam('summary', LabelParam, label='Show filtering summary')
            form.addParam('outcomes', LabelParam, label='Show read filtering outcomes')
        if obj.getFastpHtml() and Path(obj.getFastpHtml()).is_file():
            form.addParam('html', LabelParam, label='Open fastp HTML report')
        form.addSection(label='FastQC')
        for index, path in enumerate(self._qcPaths(obj)):
            if path and Path(path).is_file() and Path(path).stat().st_size:
                form.addParam('qc{}'.format(index + 1), LabelParam,
                              label='Open FastQC report' + (' R{}'.format(index + 1) if obj.isPaired() else ''))
        paths = self._qcPaths(self.protocol.inputFastq.get()) + self._qcPaths(obj)
        if any(path and Path(path).with_suffix('.zip').is_file() for path in paths):
            form.addParam('comparison', LabelParam, label='Compare FastQC modules before and after')

    def _getVisualizeDict(self):
        return {'summary': self._summary, 'outcomes': self._outcomes, 'html': self._html,
                'qc1': self._qc1, 'qc2': self._qc2, 'comparison': self._comparison}

    def _json(self):
        with open(self._output().getFastpJson()) as handle:
            return json.load(handle)

    @staticmethod
    def _pairs(reads):
        return reads // 2 if isinstance(reads, int) and reads % 2 == 0 else None

    @staticmethod
    def _meanLength(part):
        count, bases = part.get('total_reads'), part.get('total_bases')
        return bases / count if count and isinstance(bases, (int, float)) else None

    @staticmethod
    def _formatValue(value, rate):
        if not isinstance(value, (int, float)):
            return 'Unavailable'
        return '{:.2f}%'.format(value * 100) if rate else '{:,.2f}'.format(value)

    @staticmethod
    def _formatChange(before, after, rate):
        if not isinstance(before, (int, float)) or not isinstance(after, (int, float)):
            return 'Unavailable'
        if rate:
            return '{:+.2f} pp'.format((after - before) * 100)
        if not before:
            return 'Unavailable'
        return '{:+.2f}%'.format(100 * (after - before) / before)

    @staticmethod
    def _reportedSpecs(before, after):
        """Mean mate lengths and rates, only for stages that contain reads."""
        mates = [(key, label) for key, label in (('read1_mean_length', 'Mean R1 read length'),
                                                 ('read2_mean_length', 'Mean R2 read length'))
                 if key in before or key in after]
        before = before if before.get('total_reads') else {}
        after = after if after.get('total_reads') else {}
        specs = [(label, before.get(key), after.get(key), False) for key, label in mates]
        for label, key in [('Q20 rate', 'q20_rate'), ('Q30 rate', 'q30_rate'), ('GC content', 'gc_content')]:
            specs.append((label, before.get(key), after.get(key), True))
        return specs

    def _summarySpecs(self, before, after):
        """Rows of (label, before, after, is a rate) from the fastp JSON summary."""
        n1, n2 = before.get('total_reads'), after.get('total_reads')
        specs = [('Total reads', n1, n2, False)]
        if self._output().isPaired():
            specs.append(('Read pairs', self._pairs(n1), self._pairs(n2), False))
        specs.extend([('Total bases', before.get('total_bases'), after.get('total_bases'), False),
                      ('Mean read length', self._meanLength(before), self._meanLength(after), False)])
        specs.extend(self._reportedSpecs(before, after))
        retention = n2 / n1 if n1 and isinstance(n2, int) else None
        specs.append(('Read retention rate', 1.0 if n1 else None, retention, True))
        return specs

    def _summary(self, paramName=None):
        try:
            data = self._json()['summary']
            specs = self._summarySpecs(data['before_filtering'], data['after_filtering'])
            rows = [(label, self._formatValue(x, rate), self._formatValue(y, rate), self._formatChange(x, y, rate))
                    for label, x, y, rate in specs]
            TableView(headerList=['Metric', 'Before filtering', 'After filtering', 'Change'],
                      dataList=rows, title='Filtering summary', height=len(rows), width=900)
            return []
        except (OSError, KeyError, TypeError, ValueError) as error:
            return [self.errorMessage(str(error), 'Filtering summary')]

    def _outcomes(self, paramName=None):
        try:
            data = self._json()
            outcome = data['filtering_result']
            total = data['summary']['before_filtering']['total_reads']
            labels = {'passed_filter_reads': 'Passed filters', 'low_quality_reads': 'Low quality',
                      'too_many_N_reads': 'Too many N bases', 'too_short_reads': 'Too short',
                      'too_long_reads': 'Too long'}
            values = [(labels.get(key, key.replace('_', ' ')), value) for key, value in outcome.items()
                      if key.endswith('_reads') and isinstance(value, (int, float))]
            plot = EmPlotter(windowTitle=READ_FILTERING_OUTCOMES)
            axis = plot.createSubPlot(READ_FILTERING_OUTCOMES, 'Reads', '')
            bars = axis.barh([name for name, _ in values], [value for _, value in values])
            for bar, (_, value) in zip(bars, values):
                axis.text(value, bar.get_y() + bar.get_height() / 2,
                          ' {:,} ({})'.format(value, '{:.2f}%'.format(100 * value / total) if total else 'N/A'), va='center')
            axis.invert_yaxis()
            axis.set_xlim(0, max([v for _, v in values] + [1]) * 1.4)
            return [plot]
        except (OSError, KeyError, TypeError, ValueError) as error:
            return [self.errorMessage(str(error), READ_FILTERING_OUTCOMES)]

    def _open(self, path):
        if not path or not Path(path).is_file():
            return [self.errorMessage('Report is unavailable.', 'Report')]
        webbrowser.open(Path(path).absolute().as_uri())
        return []

    def _html(self, paramName=None):
        return self._open(self._output().getFastpHtml())

    def _qc1(self, paramName=None):
        return self._open(self._qcPaths(self._output())[0])

    def _qc2(self, paramName=None):
        return self._open(self._qcPaths(self._output())[1])

    def _comparison(self, paramName=None):
        try:
            before = self._qcPaths(self.protocol.inputFastq.get())
            after = self._qcPaths(self._output())
            paths = [item for pair in zip(before, after) for item in pair]
            results = [readFastqcModules(path) for path in paths]
            modules = list(dict.fromkeys(module for result in results for module in result))
            headers = (['Quality control module', 'Before R1', 'After R1', 'Before R2', 'After R2']
                       if self._output().isPaired() else ['Quality control module', 'Before filtering', 'After filtering'])
            window = tk.Toplevel()
            window.title('FastQC before and after filtering')
            colors = {'PASS': '#c8e6c9', 'WARN': '#fff0b3', 'FAIL': '#ffcdd2'}
            for col, value in enumerate(headers):
                ttk.Label(window, text=value, padding=5).grid(row=0, column=col, sticky='w')
            for row, module in enumerate(modules, 1):
                ttk.Label(window, text=module, padding=4).grid(row=row, column=0, sticky='w')
                for col, result in enumerate(results, 1):
                    state = result.get(module, 'Unavailable')
                    tk.Label(window, text=state, bg=colors.get(state, '#eeeeee'), padx=8, pady=4).grid(row=row, column=col, sticky='ew')
            return []
        except (OSError, ValueError, zipfile.BadZipFile) as error:
            return [self.errorMessage(str(error), 'FastQC comparison')]
