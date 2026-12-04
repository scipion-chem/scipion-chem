# **************************************************************************
# *
# * Authors:     Laura Pérez Liens (laura.perez@cnb.csic.es)
# *
# * Unidad de Bioinformatica of Centro Nacional de Biotecnologia, CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# * GNU General Public License for more details.
# *
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307 USA
# *
# * All comments concerning this program package may be sent to the
# * e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************

import json
import os
import re
import shlex

from pwem.protocols import EMProtocol
from pyworkflow.protocol.params import BooleanParam, PointerParam, IntParam

from pwchem import Plugin
from pwchem.constants import RNASEQ_DIC
from pwchem.objects import FastqFile
from pwchem.utils.utilsRNA import getFastqStats, getPairedFastqStats, runFastqc


class ProtFastpFilter(EMProtocol):
    """Filter single-end or paired-end FASTQ reads using fastp.

    Defaults reproduce the CARVER command: 40 bp minimum length, four
    threads and fastp quality and adapter defaults. Optional gzip output is
    disabled by default. Input files are never modified. The output FastqFile
    retains the number of reads for single-end data or pairs for paired-end
    data and has a source relation to its input. Output FASTQs are validated
    in streaming mode, including mate order, and compared with the fastp JSON.

    HTML and JSON reports are generated on each run. Optional FastQC runs on
    filtered reads; it is skipped if none remain. Empty output and the fastp
    reports are retained. The RNA-seq environment must provide fastp and,
    when requested, FastQC.
    """

    _label = 'fastp filter'

    def _defineParams(self, form):
        form.addSection(label='Input')

        form.addParam('inputFastq', PointerParam,
                      pointerClass='FastqFile',
                      label='Input FASTQ: ',
                      help='Input FASTQ dataset to be filtered.')

        form.addSection(label='Quality filtering')

        form.addParam('lengthRequired', IntParam,
                      default=40,
                      label='Minimum read length: ',
                      help='Reads shorter than this value will be discarded. '
                           'Corresponds to fastp option -l / --length_required.')

        form.addParam('qualifiedQualityPhred', IntParam,
                      default=15,
                      label='Qualified quality phred: ',
                      help='Minimum base quality considered qualified. '
                           'Corresponds to fastp option -q / --qualified_quality_phred.')

        form.addParam('unqualifiedPercentLimit', IntParam,
                      default=40,
                      label='Unqualified percent limit: ',
                      help='Maximum percentage of unqualified bases allowed per read. '
                           'Corresponds to fastp option -u / --unqualified_percent_limit.')

        form.addParam('nBaseLimit', IntParam,
                      default=5,
                      label='N base limit: ',
                      help='Reads with more N bases than this value will be discarded. '
                           'Corresponds to fastp option -n / --n_base_limit.')

        form.addParam('averageQual', IntParam,
                      default=0,
                      label='Average quality: ',
                      help='Reads with average quality below this value will be discarded. '
                           'Corresponds to fastp option -e / --average_qual.')

        form.addSection(label='Adapter trimming')
        form.addParam('disableAdapterTrimming', BooleanParam,
                      default=False,
                      label='Disable adapter trimming: ',
                      help='Disable fastp adapter trimming. '
                           'Corresponds to fastp option -A / --disable_adapter_trimming.')

        form.addSection(label='Output')
        form.addParam('compressOutput', BooleanParam, default=False,
                      label='Compress output FASTQ (gzip): ')
        form.addSection(label='Quality control')
        form.addParam('runFastqc', BooleanParam, default=False,
                      label='Run FastQC: ', help='Execute FastQC on the filtered FASTQ files.')
        form.addParallelSection(threads=4, mpi=0)

    def _insertAllSteps(self):
        self._insertFunctionStep(self.filterStep)

    def filterStep(self):
        errors = self._validate()
        if errors:
            raise RuntimeError('Invalid fastp inputs: ' + '; '.join(errors))
        inputFastq = self.inputFastq.get()

        outputFastq = self._runFastp(inputFastq)

        if self.runFastqc.get() and outputFastq.getNumReads() > 0:
            htmlFiles = self._runFastqc(outputFastq)

            if outputFastq.isPaired():
                outputFastq.setFastqcHtmlR1(htmlFiles[0])
                outputFastq.setFastqcHtmlR2(htmlFiles[1])
            else:
                outputFastq.setFastqcHtml(htmlFiles[0])

        if self.runFastqc.get() and outputFastq.getNumReads() == 0:
            self.warning('No reads passed fastp filtering. FastQC was skipped; review the fastp reports.')

        self._defineOutputs(outputFastq=outputFastq)
        self._defineSourceRelation(self.inputFastq, outputFastq)

    def _runFastp(self, inputFastq):
        isPaired = inputFastq.isPaired()
        sampleName = inputFastq.getSampleName() or 'sample'
        fileStem = re.sub(r'[^A-Za-z0-9_.-]+', '_', sampleName).strip('.') or 'sample'
        outDir = self._getExtraPath('fastp')
        os.makedirs(outDir, exist_ok=True)

        compressed = self.compressOutput.get() if hasattr(self, 'compressOutput') else False
        extension = '.fastq.gz' if compressed else '.fastq'
        out1 = os.path.join(outDir, f'{fileStem}_filtered_R1{extension}')
        out2 = os.path.join(outDir, f'{fileStem}_filtered_R2{extension}') if isPaired else None
        reportHtml = os.path.join(outDir, f'{fileStem}_fastp.html')
        reportJson = os.path.join(outDir, f'{fileStem}_fastp.json')

        args = [
            '-i', inputFastq.getFileName(), '-o', out1,
            '-w', self.numberOfThreads.get(), '-l', self.lengthRequired.get(),
            '-q', self.qualifiedQualityPhred.get(), '-u', self.unqualifiedPercentLimit.get(),
            '-n', self.nBaseLimit.get(), '-e', self.averageQual.get(),
            '-h', reportHtml, '-j', reportJson
        ]
        if isPaired:
            args.extend(['-I', inputFastq.getFileName2(), '-O', out2])
        if self.disableAdapterTrimming.get():
            args.append('-A')

        inputFiles = [inputFastq.getFileName()]
        if isPaired:
            inputFiles.append(inputFastq.getFileName2())
        self._prepareFastpOutputFiles(inputFiles, (out1, out2, reportHtml, reportJson))
        arguments = ' '.join(shlex.quote(str(value)) for value in args)
        Plugin.runCondaCommand(self, arguments, RNASEQ_DIC, 'fastp')

        outputFiles = [out1, out2] if isPaired else [out1]
        numReads, readLength = self._readFastpOutputStats(outputFiles, reportHtml, reportJson)

        outputFastq = FastqFile()
        outputFastq.setFileName(out1)
        outputFastq.setIsPaired(isPaired)
        outputFastq.setIsCompressed(compressed)
        outputFastq.setFormat('FASTQ')
        outputFastq.setHasQuality(True)
        outputFastq.setReadLength(readLength)
        outputFastq.setNumReads(numReads)
        outputFastq.setSampleName(sampleName)
        if isPaired:
            outputFastq.setFileName2(out2)
        outputFastq.setFastpHtml(reportHtml)
        outputFastq.setFastpJson(reportJson)
        return outputFastq

    @staticmethod
    def _prepareFastpOutputFiles(inputFiles, outputPaths):
        for path in outputPaths:
            if path and any(os.path.abspath(path) == os.path.abspath(source)
                            or (os.path.exists(path) and os.path.samefile(path, source)) for source in inputFiles):
                raise RuntimeError('fastp output would overwrite an input file: {}'.format(path))
        for path in outputPaths:
            if path and os.path.lexists(path):
                os.remove(path)

    def _readFastpOutputStats(self, outputFiles, reportHtml, reportJson):
        for path in outputFiles:
            if not os.path.isfile(path):
                raise RuntimeError(f'fastp did not generate the expected FASTQ: {path}')
        for path in (reportHtml, reportJson):
            if not os.path.isfile(path) or os.path.getsize(path) == 0:
                raise RuntimeError(f'fastp report is missing or empty: {path}')

        stats = getPairedFastqStats(*outputFiles) if len(outputFiles) == 2 else [getFastqStats(outputFiles[0])]
        numReads, readLength = stats[0]
        if len(stats) == 2:
            _, readLength2 = stats[1]
            readLength = int(round((readLength + readLength2) / 2))

        self._validateFastpReadCount(reportJson, numReads * len(outputFiles))
        return numReads, readLength

    @staticmethod
    def _validateFastpReadCount(reportJson, expectedReads):
        try:
            with open(reportJson) as handle:
                report = json.load(handle)
            reportedReads = report['summary']['after_filtering']['total_reads']
            if type(reportedReads) is not int or reportedReads < 0:
                raise ValueError('Invalid total_reads value')
        except (OSError, ValueError, KeyError, TypeError) as error:
            raise RuntimeError(f'Invalid fastp JSON report: {reportJson}') from error
        if reportedReads != expectedReads:
            raise RuntimeError('Filtered FASTQ read count does not match the fastp report: '
                               f'files={expectedReads}, report={reportedReads}')

    def _runFastqc(self, outputFastq):
        if not outputFastq.supportsFastQC():
            raise RuntimeError(
                'FastQC cannot be executed because the input file does not '
                'contain quality scores.'
            )

        fastqFiles = [outputFastq.getFileName()]

        if outputFastq.isPaired():
            fastqFiles.append(outputFastq.getFileName2())

        return runFastqc(self, fastqFiles)

    def _validate(self):
        inputFastq = self.inputFastq.get()
        if inputFastq is None:
            return ['An input FASTQ object is required.']
        errors = self._validateInputFastq(inputFastq)
        errors.extend(self._validateFilterParams())
        return errors

    @staticmethod
    def _validateInputFastq(inputFastq):
        errors = []
        files = [('Read 1', inputFastq.getFileName())]
        if inputFastq.isPaired():
            files.append(('Read 2', inputFastq.getFileName2()))
        for label, path in files:
            if not path or not os.path.isfile(path):
                errors.append(f'{label} FASTQ file is missing: {path}')
            elif os.path.getsize(path) == 0:
                errors.append(f'{label} FASTQ file is empty: {path}')
        if (len(files) == 2 and all(path and os.path.isfile(path) for _, path in files)
                and os.path.samefile(files[0][1], files[1][1])):
            errors.append('Paired-end reads must use different FASTQ files.')
        if inputFastq.getFormat() != 'FASTQ' or not inputFastq.hasQuality():
            errors.append('Input must be FASTQ with quality scores.')

        return errors

    def _validateFilterParams(self):
        errors = []
        if self.lengthRequired.get() < 0:
            errors.append('Minimum read length must be greater than or equal to 0.')
        for value, label, maximum in (
            (self.qualifiedQualityPhred.get(), 'Qualified quality phred', 93),
            (self.unqualifiedPercentLimit.get(), 'Unqualified percent limit', 100),
            (self.nBaseLimit.get(), 'N base limit', 50),
            (self.averageQual.get(), 'Average quality', 93)
        ):
            if not 0 <= value <= maximum:
                errors.append(f'{label} must be between 0 and {maximum}.')
        if not 1 <= self.numberOfThreads.get() <= 16:
            errors.append('fastp supports between 1 and 16 threads.')
        return errors

    def _summary(self):
        obj = getattr(self, 'outputFastq', None)
        if obj is None:
            return ['Output FASTQ not available yet.', 'FastQC: {}'.format(self._getFastqcStatus())]
        paired = obj.isPaired()
        unit = 'read pairs' if paired else 'reads'
        result = ['Sample name: {}'.format(obj.getSampleName()),
                  'Sequencing type: {}'.format('paired-end' if paired else 'single-end'),
                  'Output compression: {}'.format('gzip' if obj.isCompressed() else 'none')]
        try:
            with open(obj.getFastpJson()) as handle:
                data = json.load(handle)['summary']
            before, after = data['before_filtering'], data['after_filtering']
            n1, n2 = before.get('total_reads'), after.get('total_reads')
            if isinstance(n1, int) and isinstance(n2, int) and (not paired or (n1 % 2 == n2 % 2 == 0)):
                divisor = 2 if paired else 1
                result.extend(['Input {}: {}'.format(unit, n1 // divisor),
                               'Retained {}: {}'.format(unit, n2 // divisor),
                               'Discarded {}: {}'.format(unit, (n1 - n2) // divisor),
                               'Retention: {}'.format('{:.2f}%'.format(100 * n2 / n1) if n1 else 'unavailable')])
            for label, key in [('Q20', 'q20_rate'), ('Q30', 'q30_rate'), ('GC content', 'gc_content')]:
                def fmt(value):
                    return '{:.2f}%'.format(value * 100) if isinstance(value, (int, float)) else 'unavailable'
                result.append('{} before / after: {} / {}'.format(
                    label, fmt(before.get(key)) if n1 else 'unavailable',
                    fmt(after.get(key)) if n2 else 'unavailable'))
            for label, values in [('before', before), ('after', after)]:
                bases, count = values.get('total_bases'), values.get('total_reads')
                length = '{:.2f} bp'.format(bases / count) if isinstance(bases, (int, float)) and count else 'unavailable'
                result.append('Mean read length {}: {}'.format(label, length))
        except (OSError, ValueError, KeyError, TypeError):
            result.append('fastp statistics unavailable')
        result.append('FastQC: {}'.format(self._getFastqcStatus()))
        return result

    def _getFastqcStatus(self):
        if not self.runFastqc.get():
            return 'not requested'
        if not hasattr(self, 'outputFastq'):
            return 'pending'
        if self.outputFastq.getNumReads() == 0:
            return 'skipped (no reads passed filtering)'
        return 'executed'

    def _methods(self):
        if not hasattr(self, 'outputFastq'):
            return []
        methods = []

        methods.append(
            'Reads were filtered using fastp with the following parameters: '
            f'minimum read length {self.lengthRequired.get()} bp, '
            f'{self.numberOfThreads.get()} threads, '
            f'qualified quality phred {self.qualifiedQualityPhred.get()}, '
            f'unqualified percent limit {self.unqualifiedPercentLimit.get()}%, '
            f'N base limit {self.nBaseLimit.get()}, '
            f'minimum average quality {self.averageQual.get()}, '
            f'and adapter trimming '
            f'{"disabled" if self.disableAdapterTrimming.get() else "enabled"}.'
        )

        outputFastq = self.outputFastq
        methods.append(
            f'The filtered FASTQ dataset contains '
            f'{outputFastq.getNumReads()} '
            f'{"read pairs" if outputFastq.isPaired() else "reads"} with an average read '
            f'length of {outputFastq.getReadLength()} bp.'
        )

        if self.runFastqc.get() and self.outputFastq.getNumReads() > 0:
            methods.append(
                'FastQC quality control was performed on the filtered FASTQ files.'
            )

        return methods
