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

import os

from pwem.protocols import EMProtocol
from pyworkflow.protocol.params import BooleanParam, FileParam, StringParam
from pwchem.objects import FastqFile
from pwchem.utils.utilsRNA import checkFastqHead, countFastqRecords, readFastqcStats, runFastqc


class ProtImportFastq(EMProtocol):
    """Import single-end or paired-end FASTQ files as a FastqFile.

    Original files are referenced by absolute path and are not modified. Inputs
    must contain nonempty four-line FASTQ records, plain or gzip compressed.
    Paired files must use the same compression and the same number of reads.
    The format and the mate identifiers (/1, /2 and Illumina CASAVA markers)
    are checked on the first 10,000 records; the whole files are not parsed in
    Python, and the aligner rejects later inconsistencies.

    The stored count is the number of reads for single-end data and read pairs
    for paired-end data, preserving downstream compatibility. With FastQC (the
    default) counts and mean length come from its reports, and R1/R2 are
    analysed in parallel. Without FastQC, reads are counted from line counts
    and the mean length is estimated from the first records. FastQC HTML and
    ZIP results are retained per input; execution requires the configured
    RNA-seq environment.
    """

    _label = 'import fastq'

    def _defineParams(self, form):
        form.addSection(label='Input')

        form.addParam('sampleName', StringParam,
                      label='Sample name: ',
                      allowsNull=True,
                      help='Name used to identify the sample. If empty, '
                           'it will be inferred from the FASTQ file name.')

        form.addParam('isPaired', BooleanParam,
                      default=False,
                      label='Paired-end: ',
                      help='Select Yes if paired-end sequencing.')

        form.addParam('inputFastq1', FileParam,
                      label='FASTQ file (read 1 / single-end): ',
                      allowsNull=False)

        form.addParam('inputFastq2', FileParam,
                      condition='isPaired',
                      label='FASTQ file (read 2): ',
                      allowsNull=False)

        form.addParam('runFastqc', BooleanParam,
                      default=True,
                      label='Run FastQC: ',
                      help='Execute FastQC and generate HTML reports. Read counts and mean length are '
                           'taken from its results; if disabled they are obtained by counting lines.')

    def _insertAllSteps(self):
        self._insertFunctionStep(self.importStep)

    def _getInputFiles(self):
        files = [self.inputFastq1.get()]
        if self.isPaired.get():
            files.append(self.inputFastq2.get())
        return [os.path.abspath(path) if path else '' for path in files]

    def importStep(self):
        errors = self._validate()
        if errors:
            raise RuntimeError('Invalid FASTQ inputs: ' + '; '.join(errors))

        files = self._getInputFiles()
        # Quick check of format and mate synchronization before the long tools.
        checkFastqHead(*files)
        htmlFiles = self._runFastqc() if self.runFastqc.get() else None
        numReads, readLength = self._getReadStatistics(files, htmlFiles)

        sampleName = (self.sampleName.get() or '').strip() or self._getDefaultSampleName(files[0])
        fastq = FastqFile()
        fastq.setFileName(files[0])
        fastq.setSampleName(sampleName)
        fastq.setIsPaired(self.isPaired.get())
        fastq.setIsCompressed(files[0].endswith('.gz'))
        fastq.setFormat('FASTQ')
        fastq.setHasQuality(True)
        fastq.setNumReads(numReads)
        fastq.setReadLength(readLength)
        if len(files) == 2:
            fastq.setFileName2(files[1])

        if htmlFiles:
            if self.isPaired.get():
                fastq.setFastqcHtmlR1(htmlFiles[0])
                fastq.setFastqcHtmlR2(htmlFiles[1])
            else:
                fastq.setFastqcHtml(htmlFiles[0])

        self._defineOutputs(outputFastq=fastq)

    def _runFastqc(self):
        return runFastqc(self, self._getInputFiles())

    @staticmethod
    def _getReadStatistics(files, htmlFiles=None):
        """Return (reads, mean length) from FastQC reports or by counting records."""
        if htmlFiles:
            stats = [readFastqcStats(html) for html in htmlFiles]
        else:
            stats = [countFastqRecords(path) for path in files]
        for path, (numReads, _) in zip(files, stats):
            if numReads == 0:
                raise RuntimeError('FASTQ contains no reads: {}'.format(path))
        numReads, readLength = stats[0]
        if len(stats) == 2:
            numReads2, readLength2 = stats[1]
            if numReads != numReads2:
                raise RuntimeError('Paired FASTQ files have different number of reads: '
                                   'R1={} R2={}'.format(numReads, numReads2))
            readLength = int(round((readLength + readLength2) / 2))
        return numReads, readLength

    @staticmethod
    def _getDefaultSampleName(fn):
        sampleName = os.path.basename(fn)
        for extension in ('.fastq.gz', '.fq.gz', '.fastq', '.fq'):
            if sampleName.endswith(extension):
                sampleName = sampleName[:-len(extension)]
                break
        for suffix in ('_R1', '_R2', '_1', '_2', '.R1', '.R2', '.1', '.2'):
            if sampleName.endswith(suffix):
                sampleName = sampleName[:-len(suffix)]
                break
        return sampleName or 'sample'

    def _validate(self):
        errors = []
        files = self._getInputFiles()
        for number, path in enumerate(files, start=1):
            errors.extend(self._validateReadFile(number, path))

        if len(files) == 2 and all(files):
            if all(os.path.isfile(path) for path in files) and os.path.samefile(*files):
                errors.append('Read 1 and read 2 must be different files.')
            if files[0].endswith('.gz') != files[1].endswith('.gz'):
                errors.append('Paired FASTQ files must use the same compression mode.')
        return errors

    @staticmethod
    def _validateReadFile(number, path):
        errors = []
        validExtensions = ('.fastq', '.fq', '.fastq.gz', '.fq.gz')
        label = 'Read {}'.format(number)
        if not path:
            return ['{} is required{}.'.format(label, ' for paired-end data' if number == 2 else '')]
        if not path.endswith(validExtensions):
            errors.append('{} must be a FASTQ file.'.format(label))
        if not os.path.isfile(path):
            errors.append('{} file does not exist: {}'.format(label, path))
        elif os.path.getsize(path) == 0:
            errors.append('{} file is empty: {}'.format(label, path))
        return errors

    def _summary(self):
        if not hasattr(self, 'outputFastq'):
            return ['Output FASTQ not available yet.']

        fastq = self.outputFastq

        summary = [
            'Format: FASTQ',
            'Quality scores: yes',
            f'Sample name: {fastq.getSampleName()}',
            f'Read 1: {fastq.getFileName()}',
            (f'Number of read pairs: {fastq.getNumReads()}' if fastq.isPaired()
             else f'Number of reads: {fastq.getNumReads()}')
        ]

        if fastq.getReadLength() > 0:
            summary.append(
                f'Mean read length: {fastq.getReadLength()} bp'
            )

        if fastq.isPaired():
            summary.extend([f'Total reads: {2 * fastq.getNumReads()}',
                            f'Read 2: {fastq.getFileName2()}',
                            'Sequencing type: paired-end'])
        else:
            summary.append('Sequencing type: single-end')

        summary.append(
            f'FastQC: {"executed" if self.runFastqc.get() else "not executed"}'
        )

        return summary

    def _methods(self):
        if not hasattr(self, 'outputFastq'):
            return []
        fastq = self.outputFastq
        sequencingType = 'paired-end' if fastq.isPaired() else 'single-end'
        methods = [
            'A {} FASTQ dataset was imported.'.format(sequencingType),
            'Sample name: {}.'.format(fastq.getSampleName())
        ]
        if self.runFastqc.get():
            methods.append('FastQC quality control was performed.')
        return methods
