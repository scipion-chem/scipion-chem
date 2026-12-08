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

import os
import tempfile
import shlex
import threading
import subprocess
import hashlib
import fcntl
import logging
import queue
import signal
import tkinter as tk
from tkinter import ttk

from pyworkflow.protocol.params import LabelParam
from pyworkflow.viewer import Viewer, ProtocolViewer, DESKTOP_TKINTER
from pwem.viewers import EmPlotter, TableView

from pwchem import Plugin
from pwchem.constants import RNASEQ_DIC
from pwchem.objects import AlignmentFile
from pwchem.protocols import ProtRNASeqAlignment
from pwchem.utils.utilsRNA import GATKPreparationMixin


BASH_EXECUTABLE = '/bin/bash'
READ_MAPPING_OUTCOME = 'Read mapping outcome'
ALIGNER_METRICS = 'Aligner metrics'


class AlignmentViewer(Viewer):
    """Open a SAM/BAM/CRAM alignment file in IGV.

    The batch script uses the stored reference, annotation and explicit index
    paths, including indexes kept outside the alignment directory. A bounded
    samtools query selects an initial locus when possible; failure to obtain
    that locus does not prevent viewing. Source files are not modified.
    """

    _label = 'Alignment IGV viewer'
    _targets = [AlignmentFile]
    _environments = [DESKTOP_TKINTER]

    def _visualize(self, obj, **kwargs):

        alignmentFile = obj.getFileName()
        alignmentFormat = (obj.getFormat() or '').upper()

        indexFile = (
            obj.getIndexFile()
            if obj.hasIndexFile()
            else None
        )

        fastaFile = (
            obj.getReferenceFasta()
            if obj.hasReferenceFasta()
            else None
        )

        gtfFile = (
            obj.getReferenceGtf()
            if obj.hasReferenceGtf()
            else None
        )

        self._checkFile(
            alignmentFile,
            '{} alignment'.format(
                alignmentFormat or 'Sequencing'
            )
        )

        if alignmentFormat in ('BAM', 'CRAM'):
            self._checkFile(
                indexFile,
                '{} index'.format(alignmentFormat)
            )

        if fastaFile:
            self._checkFile(
                fastaFile,
                'Reference FASTA'
            )

        if gtfFile:
            self._checkFile(
                gtfFile,
                'Reference GTF'
            )
        job = {'cancel': threading.Event(), 'messages': queue.Queue()}
        window = tk.Toplevel(self.getTkRoot())
        window.title('Preparing IGV')
        status = ttk.Label(window, text='Preparing the alignment viewer...', padding=15)
        status.pack(fill='x')
        progress = ttk.Progressbar(window, mode='indeterminate', length=360)
        progress.pack(padx=15, pady=5)
        progress.start()
        ttk.Button(window, text='Cancel', command=window.destroy).pack(pady=10)
        window.bind('<Destroy>', lambda event: job['cancel'].set() if event.widget == window else None)
        worker = threading.Thread(target=self._prepareAndLaunch,
                                  args=(job, alignmentFile, fastaFile, gtfFile, indexFile), daemon=True)
        worker.start()
        window.after(100, self._pollPreparation, window, status, job)
        return []

    def _pollPreparation(self, window, status, job):
        """Handle UI updates only on Tk's main thread."""
        if job['cancel'].is_set():
            return
        while True:
            try:
                kind, message = job['messages'].get_nowait()
            except queue.Empty:
                break
            if kind == 'status':
                status.configure(text=message)
            else:
                window.destroy()
                if kind == 'error':
                    self.errorMessage(message, 'IGV viewer').show()
                return
        window.after(100, self._pollPreparation, window, status, job)

    def _prepareAndLaunch(self, job, alignmentFile, fastaFile, gtfFile, indexFile):
        """Prepare files and start IGV without blocking the Scipion event loop."""
        batchFile = None
        try:
            if fastaFile:
                job['messages'].put(('status', 'Checking the local reference and alignment...'))
                self._checkReferenceCompatibility(alignmentFile, fastaFile)
            if gtfFile:
                gtfFile = self._prepareAnnotation(gtfFile, job)
            if job['cancel'].is_set():
                return
            job['messages'].put(('status', 'Finding the initial locus...'))
            batchFile = self._createIgvBatchFile(alignmentFile, fastaFile, gtfFile, indexFile)
            if job['cancel'].is_set():
                self._removeBatchFiles(batchFile)
                return
            job['messages'].put(('status', 'Starting IGV...'))
            self._launchIgv(batchFile, job, fastaFile)
            job['messages'].put(('done', ''))
        except Exception as error:
            if batchFile and os.path.isfile(batchFile):
                self._removeBatchFiles(batchFile)
            if not job['cancel'].is_set():
                logging.getLogger(__name__).exception('Could not open the IGV viewer')
                job['messages'].put(('error', str(error)))

    def _launchIgv(self, batchFile, job, fastaFile=None):
        # IGV loads its default genome before running a batch script. Supply
        # the local reference at startup to avoid a network request for hg38.
        genomeOption = ' -g {}'.format(shlex.quote(os.path.abspath(fastaFile))) if fastaFile else ''
        command = (
            Plugin.getEnvActivationCommand(RNASEQ_DIC) +
            ' && exec igv{} -b {}'.format(genomeOption, shlex.quote(batchFile))
        )

        with tempfile.NamedTemporaryFile(prefix='scipion_igv_', suffix='.log', delete=False) as log:
            logPath = log.name
            process = subprocess.Popen(command, shell=True, executable=BASH_EXECUTABLE,
                                       env=Plugin.getEnviron(), stdout=log, stderr=subprocess.STDOUT,
                                       start_new_session=True)
        try:
            process.wait(timeout=2)
        except subprocess.TimeoutExpired:
            pass
        if job['cancel'].is_set():
            self._stopProcess(process)
            return
        if process.poll() not in (None, 0):
            with open(logPath) as log:
                detail = log.read()[-6000:]
            raise RuntimeError('IGV failed to start. Log: {}\n{}'.format(logPath, detail))
        logging.getLogger(__name__).info('IGV log: %s', logPath)
        threading.Thread(target=self._removeBatchAfterExit, args=(process, batchFile), daemon=True).start()

    @staticmethod
    def _stopProcess(process):
        """Stop only a viewer command's own process group, never protocols."""
        if process.poll() is not None:
            return
        try:
            os.killpg(process.pid, signal.SIGTERM)
            try:
                process.wait(timeout=3)
            except subprocess.TimeoutExpired:
                os.killpg(process.pid, signal.SIGKILL)
                process.wait()
        except ProcessLookupError:
            pass

    def _runPreparationCommand(self, command, job):
        process = subprocess.Popen(command, shell=True, executable=BASH_EXECUTABLE,
                                   env=Plugin.getEnviron(), stdout=subprocess.PIPE,
                                   stderr=subprocess.PIPE, text=True, start_new_session=True)
        while True:
            if job['cancel'].is_set():
                self._stopProcess(process)
                process.communicate()
                raise RuntimeError('IGV preparation cancelled.')
            try:
                output, errors = process.communicate(timeout=0.2)
                break
            except subprocess.TimeoutExpired:
                continue
        if process.returncode:
            raise subprocess.CalledProcessError(process.returncode, command, output, errors)

    def _prepareAnnotation(self, gtfFile, job):
        """Prepare a BGZF/Tabix annotation without loading the whole GTF in Java."""
        source = os.path.realpath(gtfFile)
        sourceStat = os.stat(source)
        signature = repr(('tabix-v1', source, sourceStat.st_size, sourceStat.st_mtime_ns))
        key = hashlib.sha256(signature.encode()).hexdigest()
        cacheRoot = os.path.join(tempfile.gettempdir(), 'scipion_igv_annotations_{}'.format(os.getuid()))
        os.makedirs(cacheRoot, mode=0o700, exist_ok=True)
        annotation = os.path.join(cacheRoot, key, 'annotation.gtf.gz')
        index = annotation + '.tbi'

        # Different viewers may prepare the same annotation concurrently.
        with open(os.path.join(cacheRoot, key + '.lock'), 'a') as lock:
            while True:
                if job['cancel'].is_set():
                    raise RuntimeError('IGV preparation cancelled.')
                try:
                    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    break
                except BlockingIOError:
                    job['messages'].put(('status', 'Waiting for another viewer to finish indexing...'))
                    job['cancel'].wait(0.5)
            if os.path.isfile(annotation) and os.path.isfile(index) and os.path.getsize(index) > 0:
                return annotation
            os.makedirs(os.path.dirname(annotation), exist_ok=True)
            activation = Plugin.getEnvActivationCommand(RNASEQ_DIC)
            try:
                with tempfile.TemporaryDirectory(dir=cacheRoot) as staging:
                    sortedGtf = os.path.join(staging, 'annotation.gtf.gz')
                    job['messages'].put(('status', 'Sorting and compressing reference annotation...'))
                    # External sorting bounds RAM usage even for multi-GB GTFs.
                    sort = "LC_ALL=C sort -t $'\\t' -k1,1 -k4,4n -S 256M -T " + shlex.quote(staging)
                    with open(source, 'rb') as handle:
                        compressed = handle.read(2) == b'\x1f\x8b'
                    if compressed:
                        sort = 'gzip -dc -- ' + shlex.quote(source) + ' | ' + sort
                    else:
                        sort += ' -- ' + shlex.quote(source)
                    command = (activation + ' && set -o pipefail && ' + sort +
                               ' | bgzip -@ 2 -c > ' + shlex.quote(sortedGtf))
                    self._runPreparationCommand(command, job)
                    self._checkFile(sortedGtf, 'Compressed reference GTF')
                    job['messages'].put(('status', 'Creating the reference annotation Tabix index...'))
                    command = activation + ' && tabix -p gff ' + shlex.quote(sortedGtf)
                    self._runPreparationCommand(command, job)
                    self._checkFile(sortedGtf + '.tbi', 'Reference GTF Tabix index')
                    os.replace(sortedGtf, annotation)
                    os.replace(sortedGtf + '.tbi', index)
            except subprocess.CalledProcessError as error:
                raise RuntimeError('Could not prepare the reference GTF for IGV:\n{}'.format(
                    error.stderr or error.stdout or str(error))) from error
        return annotation

    @staticmethod
    def _removeBatchAfterExit(process, batchFile):
        process.wait()
        AlignmentViewer._removeBatchFiles(batchFile)

    @staticmethod
    def _removeBatchFiles(batchFile):
        for path in (batchFile, batchFile + '.fa', batchFile + '.fa.fai',
                     batchFile + '.fa.gz', batchFile + '.fa.gz.fai', batchFile + '.fa.gz.gzi'):
            try:
                os.remove(path)
            except FileNotFoundError:
                pass

    @staticmethod
    def _batchPath(path):
        path = os.path.abspath(path)
        if any(character in path for character in ('"', '\r', '\n')):
            raise RuntimeError('IGV batch paths cannot contain double quotes or line breaks: {}'.format(path))
        return '"{}"'.format(path)

    def _createIgvBatchFile(
            self,
            alignmentFile,
            fastaFile=None,
            gtfFile=None,
            indexFile=None):
        """Create an IGV batch script."""

        region = self._getFirstMappedRegion(
            alignmentFile, fastaFile
        )

        fd, batchFile = tempfile.mkstemp(prefix='scipion_igv_', suffix='.batch', text=True)
        lines = []

        if fastaFile:
            genome = os.path.abspath(fastaFile)
            if any(character.isspace() for character in genome):
                # IGV's genome command retains quotation marks, unlike load.
                genome = batchFile + ('.fa.gz' if fastaFile.endswith('.gz') else '.fa')
                os.symlink(os.path.abspath(fastaFile), genome)
                os.symlink(os.path.abspath(fastaFile + '.fai'), genome + '.fai')
                if os.path.isfile(fastaFile + '.gzi'):
                    os.symlink(os.path.abspath(fastaFile + '.gzi'), genome + '.gzi')
            lines.append(
                'genome {}'.format(genome)
            )

        lines.append('new')

        if gtfFile:
            lines.append(
                'load {} index={}'.format(self._batchPath(gtfFile), self._batchPath(gtfFile + '.tbi'))
            )

        loadCommand = 'load ' + self._batchPath(alignmentFile)
        if indexFile:
            loadCommand += ' index=' + self._batchPath(indexFile)
        lines.append(loadCommand)

        if region:
            lines.append(
                'goto {}'.format(region)
            )

        lines.append(
            'sort position'
        )

        lines.append(
            'snapshotDirectory .'
        )

        lines.append(
            'collapse'
        )

        with os.fdopen(fd, 'w') as outputFile:
            outputFile.write(
                '\n'.join(lines) + '\n'
            )

        return batchFile

    def _checkReferenceCompatibility(self, alignmentFile, fastaFile):
        """Check the local index and BAM header without scanning alignment records."""
        self._checkFile(fastaFile + '.fai', 'Reference FASTA index')
        try:
            contigs = GATKPreparationMixin.readFastaIndex(fastaFile + '.fai')
            command = (Plugin.getEnvActivationCommand(RNASEQ_DIC) + ' && samtools view -H ' +
                       shlex.quote(os.path.abspath(alignmentFile)))
            header = subprocess.check_output(command, shell=True, executable=BASH_EXECUTABLE,
                                             env=Plugin.getEnviron(), stderr=subprocess.PIPE,
                                             text=True, timeout=30)
            with tempfile.NamedTemporaryFile(mode='w+', suffix='.sam') as handle:
                handle.write(header)
                handle.flush()
                sequences, _, _ = GATKPreparationMixin.readSamHeader(handle.name)
            mismatches = [name for name, length in sequences.items() if contigs.get(name) != length]
            if mismatches:
                raise RuntimeError('BAM sequences are missing from the FASTA index or have different lengths: {}'.format(
                    ', '.join(mismatches[:10])))
        except (OSError, ValueError, subprocess.SubprocessError) as error:
            raise RuntimeError('Could not validate the reference and BAM header: {}'.format(
                getattr(error, 'stderr', None) or error)) from error

    def _getFirstMappedRegion(
            self,
            alignmentFile, fastaFile=None):
        """Return a region around the first mapped read; tolerate unavailable samtools."""

        arguments = ['samtools', 'view', '-@', '2', '-F', '4']
        if fastaFile:
            arguments.extend(['-T', fastaFile])
        arguments.append(alignmentFile)
        command = (Plugin.getEnvActivationCommand(RNASEQ_DIC) + ' && ' +
                   ' '.join(shlex.quote(value) for value in arguments) + ' | head -n 1')

        try:
            output = subprocess.check_output(
                command,
                shell=True,
                executable=BASH_EXECUTABLE,
                text=True,
                stderr=subprocess.DEVNULL,
                env=Plugin.getEnviron(),
                timeout=10
            ).strip()

        except (
                subprocess.CalledProcessError,
                subprocess.TimeoutExpired,
                OSError):
            return None

        if not output:
            return None

        fields = output.split('\t')

        if len(fields) < 4:
            return None

        chromosome = fields[2]

        try:
            position = int(fields[3])

        except ValueError:
            return None

        if chromosome == '*' or position < 1:
            return None
        start = max(1, position - 500)
        end = position + 1500

        return '{}:{}-{}'.format(
            chromosome,
            start,
            end
        )

    @staticmethod
    def _checkFile(
            filePath,
            label):
        """Check that a file exists."""

        if not filePath:
            raise RuntimeError(
                '{} file was not defined.'.format(label)
            )

        if not os.path.isfile(filePath) or os.path.getsize(filePath) == 0:
            raise RuntimeError(
                '{} file is missing or empty:\n{}'
                .format(label, filePath)
            )


class RNASeqAlignmentViewer(ProtocolViewer):
    """Alignment quality control: fate of the input reads, STAR/HISAT2 log
    metrics (splicing, mismatch and indel rates) and samtools flagstat."""

    _label = 'RNA-seq alignment results'
    _targets = [ProtRNASeqAlignment]
    _environments = [DESKTOP_TKINTER]

    STAR_FATES = [('Uniquely mapped', 'Uniquely mapped reads number'),
                  ('Multi-mapped', 'Number of reads mapped to multiple loci'),
                  ('Mapped to too many loci', 'Number of reads mapped to too many loci'),
                  ('Unmapped: too many mismatches', 'Number of reads unmapped: too many mismatches'),
                  ('Unmapped: too short', 'Number of reads unmapped: too short'),
                  ('Unmapped: other', 'Number of reads unmapped: other')]

    def _defineParams(self, form):
        form.addSection(label='Alignment')
        if getattr(self.protocol, 'outputAlignment', None) is None:
            return
        form.addParam('fate', LabelParam, label='Show read mapping outcome',
                      help='A high "unmapped: too short" fraction usually indicates adapter '
                           'content, contamination or a reference from another species.')
        form.addParam('metrics', LabelParam, label='Show aligner metrics')
        if os.path.isfile(self.protocol._getExtraPath('alignment_flagstat.txt')):
            form.addParam('flagstat', LabelParam, label='Show samtools flagstat')
        form.addParam('igv', LabelParam, label='Open alignment in IGV')

    def _getVisualizeDict(self):
        return {'fate': self._fate, 'metrics': self._metrics, 'flagstat': self._flagstat, 'igv': self._igv}

    def _statistics(self):
        return self.protocol._readJson(self.protocol._getAlignmentInfoFile()).get('statistics', {})

    def _isStar(self):
        return self.protocol.outputAlignment.getAligner() == 'STAR'

    def _fates(self, statistics):
        if self._isStar():
            values = statistics.get('starMetrics', {})
            return [(label, ProtRNASeqAlignment._toInt(values.get(key))) for label, key in self.STAR_FATES]
        unit = statistics.get('unit', 'reads')
        if unit == 'pairs':
            fates = [('Concordant, unique', statistics.get('uniquelyMappedReads')),
                     ('Concordant, multi-mapped', statistics.get('multiMappedReads')),
                     ('Discordant', statistics.get('discordantPairs'))]
            rest = statistics.get('notConcordantPairs')
            if rest is not None and fates[2][1] is not None:
                fates.append(('Not aligned as a pair', rest - fates[2][1]))
            return fates
        return [('Uniquely mapped', statistics.get('uniquelyMappedReads')),
                ('Multi-mapped', statistics.get('multiMappedReads')),
                ('Unmapped', statistics.get('unmappedReads'))]

    def _fate(self, paramName=None):
        try:
            statistics = self._statistics()
        except (OSError, ValueError) as error:
            return [self.errorMessage(str(error), READ_MAPPING_OUTCOME)]
        fates = [(label, value) for label, value in self._fates(statistics) if value is not None]
        total = statistics.get('totalReads')
        if not fates or not total:
            return [self.infoMessage('Mapping statistics are unavailable.', READ_MAPPING_OUTCOME)]
        unit = 'read pairs' if statistics.get('unit') == 'pairs' else 'reads'
        plot = EmPlotter(windowTitle=READ_MAPPING_OUTCOME, figsize=(9, 4.5))
        ax = plot.createSubPlot('{} - {} ({:,} input {})'.format(
            self.protocol.outputAlignment.getSampleName() or 'sample',
            self.protocol.outputAlignment.getAligner(), total, unit), '% of input {}'.format(unit), '')
        colors = ['#4c9a6a', '#8cc084', '#e0b04c', '#d97958', '#c0504d', '#9e9e9e']
        labels = [label for label, _ in fates][::-1]
        percentages = [100 * value / total for _, value in fates][::-1]
        bars = ax.barh(labels, percentages, color=colors[:len(fates)][::-1])
        for bar, (_, value) in zip(bars, fates[::-1]):
            ax.text(bar.get_width(), bar.get_y() + bar.get_height() / 2,
                    ' {:.2f}% ({:,})'.format(100 * value / total, value), va='center', fontsize=8)
        ax.set_xlim(0, 115)
        return [plot]

    def _metrics(self, paramName=None):
        try:
            statistics = self._statistics()
        except (OSError, ValueError) as error:
            return [self.errorMessage(str(error), ALIGNER_METRICS)]
        if self._isStar():
            rows = [(key, value) for key, value in statistics.get('starMetrics', {}).items()
                    if not key.startswith(('Started', 'Finished', 'Mapping speed'))]
        else:
            logFile = self.protocol.outputAlignment.getLogFile()
            try:
                with open(logFile) as handle:
                    rows = [(line.strip(), '') for line in handle if line.strip()]
            except (OSError, TypeError) as error:
                return [self.errorMessage(str(error), ALIGNER_METRICS)]
        if not rows:
            return [self.infoMessage('Aligner metrics are unavailable.', ALIGNER_METRICS)]
        TableView(headerList=['Metric', 'Value'], dataList=rows,
                  title='{} alignment metrics'.format(self.protocol.outputAlignment.getAligner()),
                  height=min(30, len(rows)), width=900)
        return []

    def _flagstat(self, paramName=None):
        path = self.protocol._getExtraPath('alignment_flagstat.txt')
        try:
            with open(path) as handle:
                rows = []
                for line in handle:
                    parts = line.strip().split(' ', 3)
                    if len(parts) == 4 and parts[1] == '+':
                        rows.append((parts[3], parts[0], parts[2]))
        except OSError as error:
            return [self.errorMessage(str(error), 'samtools flagstat')]
        TableView(headerList=['Category (alignment records)', 'QC-passed', 'QC-failed'], dataList=rows,
                  title='samtools flagstat', height=max(3, len(rows)), width=800)
        return []

    def _igv(self, paramName=None):
        try:
            viewer = AlignmentViewer(project=self.getProject(), parent=self.formWindow)
            return viewer._visualize(self.protocol.outputAlignment)
        except (OSError, RuntimeError) as error:
            return [self.errorMessage(str(error), 'IGV')]
