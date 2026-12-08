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
# * All comments concerning this program package may be sent to the
# * e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************

import json
import gzip
import os
import re
import shlex
import shutil
import tempfile
import zlib

from pyworkflow.protocol import params
from pwem.protocols import EMProtocol

from pwchem import Plugin
from pwchem.constants import RNASEQ_DIC
from pwchem.objects import Genome, SetOfGenomes
from pwchem.utils.utilsRNA import GATKPreparationMixin
from .protocol_download_genomes import ProtDownloadGenomes


class ProtImportGenomes(EMProtocol):
    """Import local FASTA and optional GTF references into a SetOfGenomes.

    Inputs are copied or decompressed into the project, validated, and indexed
    with samtools faidx. Original files are preserved. Contig compatibility
    does not establish biological identity of the assembly. Aligner indexes
    and sequence dictionaries are created by downstream protocols.
    """


    _label = 'import genomes'

    def _defineParams(self, form):
        form.addSection(label='Input')

        form.addParam(
            'genomesData',
            params.StringParam,
            default='[]',
            label='Genomes',
            help='Configure the genomes to import.'
        )

    def _insertAllSteps(self):
        self._insertFunctionStep(self.createOutputStep)

    def _getGenomesData(self):
        try:
            entries = json.loads(self.genomesData.get())
        except (TypeError, ValueError) as error:
            raise ValueError('Invalid genomes configuration: expected a JSON list.') from error
        if not isinstance(entries, list):
            raise ValueError('Genomes configuration must be a JSON list.')
        if not entries:
            raise ValueError('At least one genome must be configured.')

        return [self._normalizeGenomeEntry(entry, index) for index, entry in enumerate(entries, start=1)]

    @classmethod
    def _normalizeGenomeEntry(cls, entry, index):
        if not isinstance(entry, dict):
            raise ValueError('Genome {} must be a JSON object.'.format(index))
        fields = ('scientificName', 'assembly', 'assemblyAccession', 'release', 'annotationRelease', 'fastaFile', 'gtfFile')
        return {field: cls._normalizeGenomeValue(entry.get(field), field, index) for field in fields}

    @staticmethod
    def _normalizeGenomeValue(value, field, index):
        if value is None:
            value = ''
        if field == 'release' and type(value) is int:
            value = str(value)
        if not isinstance(value, str) or '\x00' in value:
            raise ValueError('Genome {}: {} must be text{}.'.format(
                index, field, ' or an integer' if field == 'release' else ''))
        if field.endswith('File'):
            return os.path.abspath(value) if value else ''
        return value.strip()

    @staticmethod
    def _getGenomeStem(genomeData):
        parts = [genomeData['scientificName'], genomeData['assembly']]
        name = '_'.join(part for part in parts if part)
        return re.sub(r'[^\w.-]+', '_', name).strip('._-') or 'genome'

    def _importGenomeFiles(self, genomeData, safeName):
        """Copy, validate and index the genome files; return their paths and validation info."""
        fastaFile = genomeData['fastaFile']
        extension = os.path.splitext(fastaFile[:-3] if fastaFile.lower().endswith('.gz') else fastaFile)[1]
        if extension.lower() not in ('.fa', '.fasta', '.fna'):
            extension = '.fa'
        importedFasta = self._getExtraPath(safeName + '_genome' + extension)
        importedGtf = self._getExtraPath(safeName + '_annotation.gtf') if genomeData['gtfFile'] else None
        with tempfile.TemporaryDirectory(prefix='genome_import_', dir=self._getExtraPath()) as stage:
            stagedFasta = os.path.join(stage, os.path.basename(importedFasta))
            stagedGtf = os.path.join(stage, os.path.basename(importedGtf)) if importedGtf else None
            self._copyInput(fastaFile, stagedFasta)
            if stagedGtf:
                self._copyInput(genomeData['gtfFile'], stagedGtf)
            info = ProtDownloadGenomes._validateGenomeFiles(stagedFasta, stagedGtf)
            self._createFastaIndex(stagedFasta)
            index = GATKPreparationMixin.readFastaIndex(stagedFasta + '.fai')
            if len(index) != info['sequenceCount'] or sum(index.values()) != info['genomeLength']:
                raise RuntimeError('FASTA index does not match the validated sequence count and length.')
            os.replace(stagedFasta, importedFasta)
            os.replace(stagedFasta + '.fai', importedFasta + '.fai')
            if stagedGtf:
                os.replace(stagedGtf, importedGtf)
        return importedFasta, importedGtf, info

    def _createGenome(self, genomeData, safeName):
        genome = Genome()
        for field, setter in (('scientificName', genome.setScientificName),
                              ('assembly', genome.setAssembly), ('release', genome.setRelease)):
            if genomeData[field]:
                setter(genomeData[field])
        genome.setSource('Imported')
        genome.setAssemblyAccession(genomeData.get('assemblyAccession') or None)
        genome.setAnnotationRelease(genomeData.get('annotationRelease') or genomeData.get('release') or None)

        importedFasta, importedGtf, info = self._importGenomeFiles(genomeData, safeName)
        genome.setFastaFile(importedFasta)
        if importedGtf:
            genome.setGtfFile(importedGtf)
        genome.setSequenceCount(info['sequenceCount'])
        genome.setGenomeLength(info['genomeLength'])
        genome.setFastaChecksum(info['fastaChecksum'])
        genome.setGtfChecksum(info.get('gtfChecksum'))
        genome.setAnnotationStatus('validated' if importedGtf else 'not provided')
        genome.setValidationStatus(info['validationStatus'])

        label = genomeData['scientificName'] or 'Genome'
        if genomeData['assembly']:
            label += ' ({})'.format(genomeData['assembly'])
        genome.setObjLabel(label)
        return genome

    @staticmethod
    def _copyInput(source, target):
        with open(source, 'rb') as raw:
            compressed = raw.read(2) == b'\x1f\x8b'
        opener = gzip.open if compressed else open
        try:
            with opener(source, 'rb') as inp, open(target, 'wb') as out:
                shutil.copyfileobj(inp, out, length=1024 * 1024)
        except (OSError, EOFError, zlib.error) as error:
            raise RuntimeError('Unable to copy or decompress {}: {}'.format(source, error)) from error

    def createOutputStep(self):
        try:
            genomesData = self._getGenomesData()
        except ValueError as error:
            raise RuntimeError(str(error)) from error
        errors = self._validateFiles(genomesData)
        if errors:
            raise RuntimeError('Invalid genome inputs: ' + '; '.join(errors))

        os.makedirs(self._getExtraPath(), exist_ok=True)
        referenceGenomes = SetOfGenomes().create(outputPath=self._getPath())
        referenceGenomes.setObjLabel('Reference genomes')
        usedNames = set()
        try:
            for genomeData in genomesData:
                stem = self._getGenomeStem(genomeData)
                safeName, suffix = stem, 2
                while safeName.casefold() in usedNames:
                    safeName = '{}_{}'.format(stem, suffix)
                    suffix += 1
                usedNames.add(safeName.casefold())
                referenceGenomes.append(self._createGenome(genomeData, safeName))
            self._defineOutputs(referenceGenomes=referenceGenomes)
        except Exception:
            referenceGenomes.close()
            raise

    def _createFastaIndex(self, fastaFile):
        """Build an index for the copied FASTA instead of reusing an older one."""
        fastaIndex = fastaFile + '.fai'
        if os.path.lexists(fastaIndex):
            os.remove(fastaIndex)
        Plugin.runCondaCommand(self, 'faidx ' + shlex.quote(fastaFile), RNASEQ_DIC, 'samtools')
        try:
            GATKPreparationMixin.readFastaIndex(fastaIndex)
        except (OSError, ValueError) as error:
            raise RuntimeError('samtools did not create a valid FASTA index: {}'.format(fastaIndex)) from error

    @classmethod
    def _validateFiles(cls, genomesData):
        errors = []
        for index, genomeData in enumerate(genomesData, start=1):
            for field, label in (('fastaFile', 'FASTA'), ('gtfFile', 'GTF')):
                prefix = 'Genome {}: {}'.format(index, label)
                errors.extend(cls._validateGenomeFile(genomeData[field], prefix, field == 'fastaFile'))
        return errors

    @classmethod
    def _validateGenomeFile(cls, path, prefix, isFasta):
        if not path:
            return [prefix + ' file is required.'] if isFasta else []
        try:
            if not os.path.isfile(path):
                return ['{} file does not exist: {}'.format(prefix, path)]
            if os.path.getsize(path) == 0:
                return ['{} file is empty: {}'.format(prefix, path)]
            return cls._validateGenomeHeader(path, prefix, isFasta)
        except OSError as error:
            return ['{} file could not be read: {}'.format(prefix, error)]

    @staticmethod
    def _validateGenomeHeader(path, prefix, isFasta):
        with open(path, 'rb') as handle:
            signature = handle.read(2)
            if signature == b'\x1f\x8b':
                return []  # Full gzip integrity is checked during import.
            if isFasta:
                handle.seek(0)
                header = handle.readline().rstrip(b'\r\n')
                if not header.startswith(b'>') or not header[1:].strip():
                    return ['{} has an invalid FASTA header: {}'.format(prefix, path)]
        return []

    def _validate(self):
        try:
            return self._validateFiles(self._getGenomesData())
        except ValueError as error:
            return [str(error)]

    def _summary(self):
        if not hasattr(self, 'referenceGenomes'):
            return ['No genomes imported.']
        summary = ['Imported genomes: {}'.format(self.referenceGenomes.getSize())]
        for genome in self.referenceGenomes:
            summary.append('{}; assembly: {}; annotation release: {}; sequences: {}; bases: {}; GTF: {}; index: {}; validation: {}'.format(
                genome.getScientificName() or 'unknown', genome.getAssembly() or 'unknown',
                genome.getAnnotationRelease() or 'unknown', genome.getSequenceCount(), genome.getGenomeLength(),
                'available' if genome.hasGtfFile() else 'not provided',
                'available' if os.path.isfile(genome.getFastaFile() + '.fai') else 'missing',
                genome.getValidationStatus() or 'not checked'))
        summary.append('Matching contig names and lengths do not establish biological assembly identity.')
        return summary

    def _methods(self):
        if not hasattr(self, 'referenceGenomes'):
            return []
        return ['Local references and supplied annotations were copied into the project, '
                'validated and indexed with samtools faidx; compressed inputs were decompressed.']
