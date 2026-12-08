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

import math
import hashlib
import json
import os
import queue
import shlex
import subprocess
import tempfile
import threading
import tkinter as tk
from tkinter import ttk

from pyworkflow.protocol.params import LabelParam
from pyworkflow.viewer import DESKTOP_TKINTER, ProtocolViewer
from pwem.viewers import EmPlotter, TableView

from pwchem import Plugin
from pwchem.constants import RNASEQ_DIC
from pwchem.protocols import ProtPicard
from .viewer_alignment import AlignmentViewer


DUPLICATION_METRICS_TITLE = 'Picard duplication metrics'
BAM_COMPARISON_TITLE = 'BAM processing comparison'
INPUT_BAM = 'Input BAM'
UNKNOWN_LIBRARY = 'Unknown library'
NOT_DEFINED = 'Not defined'
FULL_CURVE = 'Full curve'
IN_TOTAL = 'in total'


class PicardViewer(ProtocolViewer):
    """Display available Picard results using Scipion tables and plots."""

    _label = 'Picard results viewer'
    _targets = [ProtPicard]
    _environments = [DESKTOP_TKINTER]
    _flagstatJobs = set()
    _flagstatLock = threading.Lock()

    def _defineParams(self, form):
        form.addSection(label='Alignment visualization')
        available = self._availableActions()
        if 'showAlignment' in available:
            form.addParam('showAlignment', LabelParam, label='Open final BAM in IGV')
        if 'showBamComparison' in available:
            form.addParam('showBamComparison', LabelParam, label='Show BAM processing comparison')
        if 'showMetricsFile' in available:
            form.addSection(label='Duplication analysis')
            form.addParam('showMetricsFile', LabelParam, label='Show duplication metrics table',
                          help='Picard marks duplicate reads without removing them from the BAM.')
            for name, label in [('showDuplicationSummary', 'Show duplication summary'),
                                ('plotLibraryComplexity', 'Plot library complexity')]:
                if name in available:
                    form.addParam(name, LabelParam, label=label)
        if 'showReadGroups' in available:
            form.addSection(label='Read groups')
            form.addParam('showReadGroups', LabelParam, label='Show read groups comparison')
        if 'showSequenceOrder' in available:
            form.addSection(label='Sequence dictionary')
            form.addParam('showSequenceOrder', LabelParam, label='Show sequence order comparison')

    def _getVisualizeDict(self):
        return {name: getattr(self, '_' + name) for name in self._availableActions()}

    def _availableActions(self):
        actions = set()
        try:
            output = self._getOutputAlignment()
            if output.hasIndexFile():
                try:
                    AlignmentViewer._checkFile(output.getIndexFile(), 'Picard output BAM index')
                    actions.add('showAlignment')
                except (OSError, RuntimeError):
                    pass
            try:
                inputAlignment = self.protocol.inputAlignment.get()
                AlignmentViewer._checkFile(inputAlignment.getFileName(), INPUT_BAM)
                actions.add('showBamComparison')
            except (OSError, RuntimeError, AttributeError):
                pass
            header = self.protocol._getExtraPath('input.header.sam')
            self.protocol.readSamHeader(header)
            if self.protocol.addReadGroups.get():
                actions.add('showReadGroups')
            if self.protocol.reorderBam.get():
                self._readReferenceDictionary()
                actions.add('showSequenceOrder')
        except (OSError, RuntimeError, ValueError, AttributeError):
            pass
        if self.protocol.markDuplicates.get():
            try:
                path = self._getMetricsPath()
                self.protocol._readDuplicationMetrics(path)
                actions.update(('showMetricsFile', 'showDuplicationSummary'))
                try:
                    self._readComplexityHistogram(path)
                    actions.add('plotLibraryComplexity')
                except (OSError, ValueError):
                    pass
            except (OSError, RuntimeError, ValueError):
                pass
        return actions

    def _getOutputAlignment(self):
        output = getattr(self.protocol, 'outputAlignment', None)
        if output is None:
            raise RuntimeError('Picard has not published an output alignment yet.')
        AlignmentViewer._checkFile(output.getFileName(), 'Picard output BAM')
        return output

    def _getMetricsPath(self):
        if not self.protocol.markDuplicates.get():
            raise RuntimeError('MarkDuplicates was not selected for this protocol.')
        path = self.protocol._getMarkDuplicatesMetricsFile()
        AlignmentViewer._checkFile(path, DUPLICATION_METRICS_TITLE)
        return path

    def _showMetricsFile(self, paramName=None):
        try:
            metrics = self.protocol._readDuplicationMetrics(self._getMetricsPath())
        except (OSError, RuntimeError, ValueError) as error:
            return [self.errorMessage(str(error), DUPLICATION_METRICS_TITLE)]
        labels = {
            'LIBRARY': 'Library',
            'UNPAIRED_READS_EXAMINED': 'Unpaired reads examined',
            'READ_PAIRS_EXAMINED': 'Pairs examined',
            'SECONDARY_OR_SUPPLEMENTARY_RDS': 'Secondary/supplementary reads',
            'UNMAPPED_READS': 'Unmapped reads',
            'UNPAIRED_READ_DUPLICATES': 'Duplicate unpaired reads',
            'READ_PAIR_DUPLICATES': 'Duplicate pairs',
            'READ_PAIR_OPTICAL_DUPLICATES': 'Optical duplicate pairs',
            'PERCENT_DUPLICATION': 'Duplication (%)',
            'ESTIMATED_LIBRARY_SIZE': 'Estimated library size (molecules)',
        }
        columns = list(metrics[0])
        rows = [tuple(self._formatMetric(column, row[column]) for column in columns)
                for row in metrics]
        TableView(headerList=[labels.get(column, column) for column in columns], dataList=rows,
                  title=DUPLICATION_METRICS_TITLE,
                  mesg='One row per library. Duplicates are marked, not removed. '
                       'Optical duplicate pairs are included in duplicate pairs. '
                       'Read counts and pair counts have different units.',
                  height=min(max(len(rows), 3), 20), width=1350)
        return []

    @staticmethod
    def _formatMetric(column, value):
        if value in ('', None):
            return 'N/A'
        if column == 'PERCENT_DUPLICATION':
            return '{:.2f}'.format(100 * value)
        if column != 'LIBRARY':
            try:
                return '{:,}'.format(int(value))
            except ValueError:
                pass
        return value

    def _showAlignment(self, paramName=None):
        try:
            output = self._getOutputAlignment()
            viewer = AlignmentViewer(project=self.getProject(), parent=self.formWindow)
            return viewer._visualize(output)
        except (OSError, RuntimeError) as error:
            return [self.errorMessage(str(error), 'Picard alignment')]

    @staticmethod
    def _summaryValues(row):
        def count(name):
            value = row.get(name)
            if value in (None, '', '?'):
                return None
            number = int(value)
            if number < 0:
                raise ValueError('Invalid {} value.'.format(name))
            return number
        unpaired = count('UNPAIRED_READS_EXAMINED')
        pairs = count('READ_PAIRS_EXAMINED')
        unpairedDup = count('UNPAIRED_READ_DUPLICATES')
        pairedDup = count('READ_PAIR_DUPLICATES')
        total = unpaired + 2 * pairs if unpaired is not None and pairs is not None else None
        duplicate = unpairedDup + 2 * pairedDup if unpairedDup is not None and pairedDup is not None else None
        if total is not None and duplicate is not None and duplicate > total:
            raise ValueError('Duplicate reads exceed examined reads.')
        return [total, duplicate, total - duplicate if total is not None and duplicate is not None else None,
                row.get('PERCENT_DUPLICATION'), count('READ_PAIR_OPTICAL_DUPLICATES'),
                count('ESTIMATED_LIBRARY_SIZE'), pairs, unpaired]

    DUPLICATION_SUMMARY_LABELS = ['Total reads examined', 'Duplicate reads', 'Non-duplicate reads',
                                  'Duplication percentage', 'Optical duplicate pairs', 'Estimated library size',
                                  'Read pairs examined', 'Unpaired reads examined']

    @staticmethod
    def _formatSummaryValue(index, value):
        if value is None:
            return 'N/A'
        return '{:.2f}%'.format(100 * value) if index == 3 else '{:,}'.format(value)

    @staticmethod
    def _plotDuplicationBars(ax, metrics, values):
        for index, numbers in enumerate(values):
            if numbers[3] is None:
                ax.text(1, index, 'N/A', va='center')
                continue
            percent = 100 * numbers[3]
            first = index == 0
            if percent:
                ax.barh(index, percent, color='#d97958', label='Duplicate' if first else None)
            if percent < 100:
                ax.barh(index, 100 - percent, left=percent, color='#73a9a2',
                        label='Non-duplicate' if first else None)
            ax.text(101, index, '{:.2f}%'.format(percent), va='center')
        ax.set_yticks(range(len(metrics)))
        ax.set_yticklabels([row['LIBRARY'] or UNKNOWN_LIBRARY for row in metrics])
        ax.set_xlim(0, 115)
        ax.set_xlabel('Reads (%)')

    def _drawDuplicationTable(self, detail, metrics, values):
        labels = self.DUPLICATION_SUMMARY_LABELS
        rows = [[self._formatSummaryValue(i, numbers[i]) for numbers in values] for i in range(len(labels))]
        if len(metrics) == 1:
            cells = [[label, row[0]] for label, row in zip(labels, rows)]
            table = detail.table(cellText=cells, colWidths=[0.70, 0.30], loc='center', cellLoc='left')
        else:
            table = detail.table(cellText=rows, rowLabels=labels,
                                 colLabels=[row['LIBRARY'] or UNKNOWN_LIBRARY for row in metrics],
                                 loc='center', cellLoc='center')
        table.auto_set_font_size(False)
        table.set_fontsize(10)
        table.scale(1, 1.55)
        for cell in table.get_celld().values():
            cell.set_linewidth(0.3)

    def _showDuplicationSummary(self, paramName=None):
        title = 'Duplication summary'
        try:
            metrics = self.protocol._readDuplicationMetrics(self._getMetricsPath())
            values = [self._summaryValues(row) for row in metrics]
        except (OSError, RuntimeError, ValueError, TypeError) as error:
            return [self.errorMessage(str(error), title)]
        plotter = EmPlotter(x=1, y=2, windowTitle=title, figsize=(9, 5))
        plotter.tightLayoutOn = False
        figure = plotter.getFigure()
        grid = figure.add_gridspec(1, 2, width_ratios=[4, 6], left=0.05, right=0.97,
                                   top=0.92, bottom=0.12, wspace=0.08)
        self._plotDuplicationBars(figure.add_subplot(grid[0, 0]), metrics, values)
        detail = figure.add_subplot(grid[0, 1])
        detail.axis('off')
        self._drawDuplicationTable(detail, metrics, values)
        plotter.show()
        return []

    @staticmethod
    def _histogramColumn(header):
        if not header or header[0] != 'BIN' or len(header) < 2:
            raise ValueError('Invalid Picard histogram header.')
        for column in ('CoverageMult', 'VALUE'):
            if column in header:
                return header.index(column)
        raise ValueError('No sequencing ROI column in Picard histogram.')

    @staticmethod
    def _histogramPoints(handle, header, index):
        points = []
        for line in handle:
            if not line.strip() or line.startswith('#'):
                break
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) != len(header):
                raise ValueError('Malformed Picard histogram row.')
            x, y = float(fields[0]), float(fields[index])
            if not math.isfinite(x) or not math.isfinite(y) or x <= 0 or y < 0:
                raise ValueError('Invalid sequencing ROI value.')
            points.append((x, y))
        return points

    @classmethod
    def _readComplexityHistogram(cls, path):
        """Read Picard's sequencing ROI curve, not duplicate-set histograms."""
        with open(path) as handle:
            if not any(line.startswith('## HISTOGRAM') for line in handle):
                raise ValueError('No Picard histogram is available.')
            header = next(handle, '').rstrip('\r\n').split('\t')
            points = cls._histogramPoints(handle, header, cls._histogramColumn(header))
        if not points:
            raise ValueError('The Picard sequencing ROI histogram is empty.')
        return points

    @staticmethod
    def _annotateRoiPoints(ax, points):
        for x, y in points:
            if x not in (1, 2, 5, 10):
                continue
            ax.plot(x, y, 'o', color='#d97958')
            if x >= 10:
                offset, alignment = (-5, -14), 'right'
            else:
                offset, alignment = (5, 6), 'left'
            ax.annotate('{}×: {:.2f}×'.format(int(x), y), (x, y), xytext=offset,
                        ha=alignment, textcoords='offset points', clip_on=True)

    def _libraryComplexityNote(self, figure):
        metrics = self.protocol._readDuplicationMetrics(self._getMetricsPath())
        sizes = ['{}: {:,}'.format(row['LIBRARY'] or UNKNOWN_LIBRARY, int(row['ESTIMATED_LIBRARY_SIZE']))
                 for row in metrics if row.get('ESTIMATED_LIBRARY_SIZE') not in (None, '', '?')]
        if sizes:
            figure.text(0.5, 0.91, 'Estimated library size: ' + '; '.join(sizes), ha='center', fontsize=10)

    @staticmethod
    def _addRoiRangeToggle(figure, ax, points):
        """Show 1x-10x by default with a button to switch to the full curve."""
        from matplotlib.widgets import Button
        low, high = min(x for x, _ in points), max(x for x, _ in points)
        ax.set_xlim(1, 10)
        button = Button(figure.add_axes([0.72, 0.12, 0.19, 0.06]), FULL_CURVE)

        def toggle(event):
            if button.label.get_text() == FULL_CURVE:
                ax.set_xlim(low, high)
                button.label.set_text('1×–10×')
            else:
                ax.set_xlim(1, 10)
                button.label.set_text(FULL_CURVE)
            figure.canvas.draw_idle()

        button.on_clicked(toggle)
        figure._picardRoiButton = button

    def _plotLibraryComplexity(self, paramName=None):
        title = 'Library complexity: sequencing ROI'
        try:
            points = self._readComplexityHistogram(self._getMetricsPath())
        except (OSError, RuntimeError, ValueError) as error:
            return [self.errorMessage(str(error), title)]
        plotter = EmPlotter(x=1, y=1, windowTitle=title, figsize=(8, 6))
        plotter.tightLayoutOn = False
        figure = plotter.getFigure()
        ax = figure.add_axes([0.12, 0.27, 0.82, 0.55])
        ax.set_xlabel('Sequencing depth multiple')
        ax.set_ylabel('Estimated coverage multiple')
        figure.suptitle(title, y=0.97, fontsize=14)
        ax.plot([x for x, _ in points], [y for _, y in points])
        ax.axvline(1, color='#777777', linestyle='--', label='Current sequencing depth (1×)')
        self._annotateRoiPoints(ax, points)
        self._libraryComplexityNote(figure)
        figure.text(0.12, 0.06, 'RNA-seq: expression and transcript abundance affect duplication; interpret ROI cautiously.',
                    fontsize=8)
        ax.legend(loc='upper left', bbox_to_anchor=(0, 1.12), frameon=False, fontsize=9)
        if max(x for x, _ in points) > 10 and min(x for x, _ in points) <= 1:
            self._addRoiRangeToggle(figure, ax, points)
        plotter.show()
        return []

    def _readComparisonHeaders(self):
        output = self._getOutputAlignment()
        inputHeader = self.protocol._getExtraPath('input.header.sam')
        AlignmentViewer._checkFile(inputHeader, 'Input BAM header')
        before = self.protocol.readSamHeader(inputHeader)
        command = (Plugin.getEnvActivationCommand(RNASEQ_DIC) + ' && samtools view -H ' +
                   shlex.quote(os.path.abspath(output.getFileName())))
        try:
            header = subprocess.check_output(command, shell=True, executable='/bin/bash',
                                             env=Plugin.getEnviron(), stderr=subprocess.PIPE,
                                             text=True, timeout=30)
        except (subprocess.SubprocessError, OSError) as error:
            detail = getattr(error, 'stderr', None) or str(error)
            raise RuntimeError('Could not read the output BAM header: {}'.format(detail)) from error
        with tempfile.NamedTemporaryFile(mode='w+', suffix='.sam') as handle:
            handle.write(header)
            handle.flush()
            after = self.protocol.readSamHeader(handle.name)
        return before, after

    READ_GROUP_TAGS = ['ID', 'SM', 'LB', 'PL', 'PU']

    def _singleReadGroupTree(self, window, before, after):
        tree = ttk.Treeview(window, columns=('field', 'input', 'output'), show='headings')
        for column, label in [('field', 'Field'), ('input', INPUT_BAM), ('output', 'Output BAM')]:
            tree.heading(column, text=label)
            tree.column(column, width=220, stretch=True)
        inputGroup = before[0] if before else {}
        for tag in self.READ_GROUP_TAGS:
            tree.insert('', 'end', values=(tag, inputGroup.get(tag, NOT_DEFINED), after[0].get(tag, NOT_DEFINED)))
        tree.pack(fill='both', expand=True, padx=12, pady=12)

    def _readGroupTabs(self, window, before, after):
        tags = self.READ_GROUP_TAGS
        notebook = ttk.Notebook(window)
        notebook.pack(fill='both', expand=True, padx=12, pady=12)
        for name, groups in [('Input', before), ('Output', after)]:
            frame = ttk.Frame(notebook)
            notebook.add(frame, text='{} ({})'.format(name, len(groups)))
            tree = ttk.Treeview(frame, columns=tags, show='headings')
            for tag in tags:
                tree.heading(tag, text=tag)
                tree.column(tag, width=125, stretch=True)
            for group in groups:
                tree.insert('', 'end', values=[group.get(tag, NOT_DEFINED) for tag in tags])
            tree.pack(fill='both', expand=True)

    def _showReadGroups(self, paramName=None):
        try:
            before, after = self._readComparisonHeaders()
            inputGroups, outputGroups = before[1], after[1]
            summary = 'Input: {} read groups; output: {} read groups. Assigned values do not establish sequencing metadata.'.format(
                len(inputGroups), len(outputGroups))
            window = tk.Toplevel(self.getTkRoot())
            window.title('Read groups comparison')
            window.geometry('760x420')
            ttk.Label(window, text=summary + '\nOperation performed: AddOrReplaceReadGroups',
                      wraplength=720, padding=12).pack(fill='x')
            if len(inputGroups) <= 1 and len(outputGroups) == 1:
                self._singleReadGroupTree(window, inputGroups, outputGroups)
            else:
                self._readGroupTabs(window, inputGroups, outputGroups)
            return []
        except (OSError, RuntimeError, ValueError) as error:
            return [self.errorMessage(str(error), 'Read groups comparison')]

    @staticmethod
    def _parseFlagstat(output):
        labels = {IN_TOTAL: 'total', 'primary': 'primary', 'mapped': 'mapped',
                  'properly paired': 'properly_paired', 'duplicates': 'duplicates',
                  'primary mapped': 'primary_mapped', 'primary duplicates': 'primary_duplicates',
                  'secondary': 'secondary', 'supplementary': 'supplementary'}
        values = {}
        for line in output.splitlines():
            parts = line.split(None, 3)
            if len(parts) < 4 or parts[1] != '+' or not parts[0].isdigit() or not parts[2].isdigit():
                continue
            description = parts[3].split(' (', 1)[0]
            if description.startswith(IN_TOTAL):
                description = IN_TOTAL
            if description in labels:
                values[labels[description]] = int(parts[0]) + int(parts[2])
        if not (set(labels.values()) - {'primary_duplicates'}).issubset(values):
            raise ValueError('Incomplete samtools flagstat output.')
        return values

    @staticmethod
    def _bamSignature(path):
        info = os.stat(path)
        return [os.path.realpath(path), info.st_dev, info.st_ino, info.st_size,
                info.st_mtime_ns, info.st_ctime_ns]

    FLAGSTAT_KEYS = {'total', 'primary', 'mapped', 'primary_mapped', 'properly_paired', 'duplicates',
                     'secondary', 'supplementary'}

    @classmethod
    def _loadCachedFlagstat(cls, cache, signature):
        try:
            with open(cache) as handle:
                saved = json.load(handle)
            values = saved['values'] if saved.get('signature') == signature else None
        except (OSError, ValueError, KeyError, TypeError, AttributeError):
            return None
        if (isinstance(values, dict) and cls.FLAGSTAT_KEYS.issubset(values)
                and all(isinstance(value, int) and value >= 0 for value in values.values())):
            return values
        return None

    @staticmethod
    def _runFlagstat(path, cancel=None):
        command = Plugin.getEnvActivationCommand(RNASEQ_DIC) + ' && samtools flagstat ' + shlex.quote(path)
        try:
            process = subprocess.Popen(command, shell=True, executable='/bin/bash',
                                       env=Plugin.getEnviron(), stdout=subprocess.PIPE,
                                       stderr=subprocess.PIPE, text=True, start_new_session=True)
            while True:
                if cancel is not None and cancel.is_set():
                    AlignmentViewer._stopProcess(process)
                    process.communicate()
                    raise RuntimeError('BAM statistics calculation cancelled.')
                try:
                    output, errors = process.communicate(timeout=0.2)
                    break
                except subprocess.TimeoutExpired:
                    continue
        except (OSError, subprocess.SubprocessError) as error:
            raise RuntimeError('Could not calculate BAM statistics: {}'.format(
                getattr(error, 'stderr', None) or error)) from error
        if process.returncode:
            raise RuntimeError('samtools flagstat failed: {}'.format(errors.strip()))
        return output

    @staticmethod
    def _saveFlagstat(cacheDir, cache, signature, values):
        with tempfile.NamedTemporaryFile(mode='w', dir=cacheDir, delete=False) as handle:
            tempPath = handle.name
            try:
                json.dump({'signature': signature, 'values': values}, handle)
                handle.flush()
                os.replace(tempPath, cache)
            finally:
                if os.path.exists(tempPath):
                    os.unlink(tempPath)

    def _getFlagstat(self, path, cancel=None):
        signature = self._bamSignature(path)
        cacheDir = os.path.join(self.protocol._getExtraPath(), 'viewer_flagstat')
        os.makedirs(cacheDir, exist_ok=True)
        key = hashlib.sha256(json.dumps(['flagstat-v2', signature]).encode()).hexdigest()
        cache = os.path.join(cacheDir, key + '.json')
        values = self._loadCachedFlagstat(cache, signature)
        if values is not None:
            return values
        output = self._runFlagstat(path, cancel)
        if self._bamSignature(path) != signature:
            raise RuntimeError('BAM changed while statistics were calculated: {}'.format(path))
        values = self._parseFlagstat(output)
        self._saveFlagstat(cacheDir, cache, signature, values)
        return values

    FLAGSTAT_ROWS = [('Total alignment records', 'total'), ('Primary alignment records', 'primary'),
                     ('Primary mapped reads', 'primary_mapped'), ('Primary mapping percentage', 'primary_percentage'),
                     ('All mapped alignment records', 'mapped'), ('All-record mapping percentage', 'percentage'),
                     ('Unmapped primary reads', 'unmapped'), ('Properly paired reads', 'properly_paired'),
                     ('Duplicate records', 'duplicates'), ('Primary duplicate reads', 'primary_duplicates'),
                     ('Secondary alignments', 'secondary'),
                     ('Supplementary alignments', 'supplementary')]
    PERCENTAGE_KEYS = {'primary_percentage': ('primary_mapped', 'primary'), 'percentage': ('mapped', 'total')}

    @staticmethod
    def _flagstatValue(values, key):
        if key == 'unmapped':
            return values['primary'] - values['primary_mapped']
        return values.get(key)

    @staticmethod
    def _flagstatPercentage(values, numerator, denominator):
        return 100 * values[numerator] / values[denominator] if values[denominator] else None

    @staticmethod
    def _percentageRow(label, a, b):
        def fmt(value):
            return 'N/A' if value is None else '{:.2f}%'.format(value)
        if a is None or b is None:
            delta = 'N/A'
        else:
            delta = '0.00 pp' if a == b else '{:+.2f} pp'.format(b - a)
        return label, fmt(a), fmt(b), delta

    @staticmethod
    def _countRow(label, a, b):
        def fmt(value):
            return 'N/A' if value is None else '{:,}'.format(value)
        if a is None or b is None:
            delta = 'N/A'
        else:
            delta = '0' if a == b else '{:+,}'.format(b - a)
        return label, fmt(a), fmt(b), delta

    @classmethod
    def _flagstatRows(cls, before, after):
        rows = []
        for label, key in cls.FLAGSTAT_ROWS:
            if key in cls.PERCENTAGE_KEYS:
                numerator, denominator = cls.PERCENTAGE_KEYS[key]
                rows.append(cls._percentageRow(label, cls._flagstatPercentage(before, numerator, denominator),
                                               cls._flagstatPercentage(after, numerator, denominator)))
            else:
                rows.append(cls._countRow(label, cls._flagstatValue(before, key), cls._flagstatValue(after, key)))
        return rows

    def _showBamComparison(self, paramName=None):
        try:
            inputPath = self.protocol.inputAlignment.get().getFileName()
            outputPath = self._getOutputAlignment().getFileName()
            AlignmentViewer._checkFile(inputPath, INPUT_BAM)
        except (OSError, RuntimeError, AttributeError) as error:
            return [self.errorMessage(str(error), BAM_COMPARISON_TITLE)]
        key = (os.path.realpath(inputPath), os.path.realpath(outputPath))
        with self._flagstatLock:
            if key in self._flagstatJobs:
                return [self.errorMessage('Statistics are already being calculated for these BAM files.',
                                          BAM_COMPARISON_TITLE)]
            self._flagstatJobs.add(key)
        messages = queue.Queue()
        cancel = threading.Event()
        window = tk.Toplevel(self.getTkRoot())
        window.title(BAM_COMPARISON_TITLE)
        status = ttk.Label(window, text='Preparing BAM statistics...', padding=15)
        status.pack(fill='x')
        progress = ttk.Progressbar(window, mode='indeterminate', length=350)
        progress.pack(padx=15, pady=5)
        progress.start()
        def close():
            cancel.set()
            window.destroy()
        window.protocol('WM_DELETE_WINDOW', close)
        ttk.Button(window, text='Cancel', command=close).pack(pady=10)
        def work():
            try:
                messages.put(('status', 'Calculating or loading input BAM statistics...'))
                before = self._getFlagstat(inputPath, cancel)
                if cancel.is_set():
                    return
                messages.put(('status', 'Calculating or loading output BAM statistics...'))
                after = self._getFlagstat(outputPath, cancel)
                messages.put(('done', (before, after)))
            except (OSError, RuntimeError, ValueError) as error:
                messages.put(('error', str(error)))
            finally:
                with self._flagstatLock:
                    self._flagstatJobs.discard(key)
        def poll():
            if not window.winfo_exists():
                return
            try:
                kind, result = messages.get_nowait()
            except queue.Empty:
                window.after(200, poll)
                return
            if kind == 'status':
                status.configure(text=result)
                window.after(100, poll)
                return
            window.destroy()
            if kind == 'error':
                self.errorMessage(result, BAM_COMPARISON_TITLE).show()
            else:
                before, after = result
                summary = ('Alignment record count preserved: {}; primary alignment count preserved: {}; '
                           'mapping counts preserved: {}; change in duplicate records: {:+,}. '
                           'Matching counts do not establish identical alignments. '
                           'Counts include QC-passed and QC-failed records.').format(
                    before['total'] == after['total'], before['primary'] == after['primary'],
                    all(before[k] == after[k] for k in ('mapped', 'primary_mapped')),
                    after['duplicates'] - before['duplicates'])
                TableView(headerList=['Metric', INPUT_BAM, 'Output BAM', 'Difference'], dataList=self._flagstatRows(before, after),
                          title=BAM_COMPARISON_TITLE,
                          mesg=summary, height=13, width=1000)
        threading.Thread(target=work, daemon=True).start()
        window.after(200, poll)
        return []

    def _readReferenceDictionary(self):
        path = self.protocol.getSequenceDictionaryPath(self.protocol.getPreparedReference())
        return self.protocol.readSequenceDictionary(path)

    @staticmethod
    def _orderChanged(name, inputPositions, outputPositions):
        if name not in inputPositions or name not in outputPositions:
            return 'N/A'
        return 'Yes' if inputPositions[name] != outputPositions[name] else 'No'

    @staticmethod
    def _referenceMatch(name, lengths, referenceRank, outputRank):
        if any(value is None for value in lengths):
            return 'Missing from ' + ', '.join(
                label for label, value in zip(('input', 'reference', 'output'), lengths) if value is None)
        if len(set(lengths)) != 1:
            return 'Length mismatch'
        if referenceRank[name] != outputRank[name]:
            return 'Order mismatch'
        return 'Yes'

    def _showSequenceOrder(self, paramName=None):
        try:
            before, after = self._readComparisonHeaders()
            inputContigs, outputContigs = before[0], after[0]
            reference = self._readReferenceDictionary()
            names = list(dict.fromkeys(list(inputContigs) + list(reference) + list(outputContigs)))
            inputPositions = {name: i for i, name in enumerate(inputContigs, 1)}
            referencePositions = {name: i for i, name in enumerate(reference, 1)}
            outputPositions = {name: i for i, name in enumerate(outputContigs, 1)}
            common = set(reference) & set(outputContigs)
            referenceRank = {name: i for i, name in enumerate(name for name in reference if name in common)}
            outputRank = {name: i for i, name in enumerate(name for name in outputContigs if name in common)}
            rows = []
            for name in names:
                lengths = [mapping.get(name) for mapping in (inputContigs, reference, outputContigs)]
                length = ' / '.join(str(value) if value is not None else '-' for value in lengths)
                changed = self._orderChanged(name, inputPositions, outputPositions)
                match = self._referenceMatch(name, lengths, referenceRank, outputRank)
                rows.append((name, length, inputPositions.get(name, '-'), referencePositions.get(name, '-'),
                             outputPositions.get(name, '-'), changed, match))
            TableView(headerList=['Sequence name', 'Sequence length', 'Input order', 'Reference order',
                                  'Output order', 'Order changed', 'Reference match'],
                      dataList=rows, title='Sequence order comparison',
                      mesg='Lengths are input / reference / output. Order is 1-based; reference match compares presence, length and output order.',
                      height=min(max(len(rows), 3), 20), width=1000)
            return []
        except (OSError, RuntimeError, ValueError) as error:
            return [self.errorMessage(str(error), 'Sequence order comparison')]
