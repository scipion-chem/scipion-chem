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
from pwem.viewers import TableView

from pwchem import Plugin
from pwchem.constants import RNASEQ_DIC
from pwchem.protocols import ProtPicard
from .viewer_alignment import AlignmentViewer


DUPLICATION_METRICS_TITLE = 'Picard duplication metrics'
BAM_COMPARISON_TITLE = 'BAM processing comparison'
INPUT_BAM = 'Input BAM'
IN_TOTAL = 'in total'


class PicardViewer(ProtocolViewer):
    """Display available Picard results using Scipion tables and plots."""

    _label = 'Picard results viewer'
    _targets = [ProtPicard]
    _environments = [DESKTOP_TKINTER]
    _flagstatJobs = set()
    _flagstatLock = threading.Lock()

    def _defineParams(self, form):
        form.addSection(label='Picard results')
        available = self._availableActions()
        groups = [
            ('Alignment', [('showAlignment', 'Open final BAM in IGV', ''),
                           ('showBamComparison', 'Show BAM processing comparison', '')]),
            ('Duplication analysis', [('showMetricsFile', 'Show duplication metrics table',
                                       'Picard marks duplicate reads without removing them from the BAM.')]),
            ('Sequence dictionary', [('showSequenceOrder', 'Show sequence order comparison', '')]),
        ]
        for groupLabel, actions in groups:
            actions = [action for action in actions if action[0] in available]
            if actions:
                group = form.addGroup(groupLabel)
                for name, label, helpText in actions:
                    group.addParam(name, LabelParam, label=label, help=helpText)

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
            if self.protocol.reorderBam.get():
                self._readReferenceDictionary()
                actions.add('showSequenceOrder')
        except (OSError, RuntimeError, ValueError, AttributeError):
            pass
        if self.protocol.markDuplicates.get():
            try:
                path = self._getMetricsPath()
                self.protocol._readDuplicationMetrics(path)
                actions.add('showMetricsFile')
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
