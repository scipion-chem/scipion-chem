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
import tempfile
import zlib

from pyworkflow.utils.path import copyFile
from pyworkflow.protocol import params
from pwem.protocols import EMProtocol

from pwchem import Plugin
from pwchem.constants import RNASEQ_DIC
from pwchem.objects import VCFFile, SetOfVCFFiles
from pwchem.utils.utilsRNA import GATKPreparationMixin


class ProtImportVCF(EMProtocol):
    """Import local plain or BGZF VCFs as a SetOfVCFFiles.

    Files are copied into the project with an imported or locally generated
    index. Header validation does not establish complete record integrity or
    compatibility with a reference; imported index identity is not proven.
    Resource type is supplied by the user and does not certify suitability.
    """

    VCF_GZ_EXTENSION = '.vcf.gz'

    _label = 'import vcf'

    def _defineParams(self, form):
        form.addSection(label='Input')

        form.addParam(
            'vcfsData',
            params.StringParam,
            default='[]',
            label='VCFs',
            help='Configure the VCF files to import.'
        )

    def _insertAllSteps(self):
        self._insertFunctionStep(self.createOutputStep)

    def _getVCFsData(self):
        try:
            entries = json.loads(self.vcfsData.get())
        except (TypeError, ValueError) as error:
            raise ValueError('Invalid VCF configuration: expected a JSON list.') from error
        if not isinstance(entries, list):
            raise ValueError('VCF configuration must be a JSON list.')
        if not entries:
            raise ValueError('At least one VCF must be configured.')

        return [self._normalizeVCFEntry(entry, index) for index, entry in enumerate(entries, start=1)]

    @classmethod
    def _normalizeVCFEntry(cls, entry, index):
        if not isinstance(entry, dict):
            raise ValueError('VCF {} must be a JSON object.'.format(index))
        fields = ('scientificName', 'assembly', 'database', 'release', 'resourceType', 'vcfFile', 'indexFile')
        return {field: cls._normalizeVCFValue(entry.get(field), field, index) for field in fields}

    @staticmethod
    def _normalizeVCFValue(value, field, index):
        if value is None:
            value = ''
        if not isinstance(value, str) or '\x00' in value:
            raise ValueError('VCF {}: {} must be text.'.format(index, field))
        if field.endswith('File'):
            return os.path.abspath(value) if value else ''
        return value.strip()

    @staticmethod
    def _getVCFStem(vcfData):
        parts = [vcfData['scientificName'] or 'variants', vcfData['assembly']]
        name = '_'.join(part for part in parts if part)
        return re.sub(r'[^\w.-]+', '_', name).strip('._-') or 'variants'

    @staticmethod
    def _readVersionAndSamples(path, compressed):
        opener = gzip.open if compressed else open
        with opener(path, 'rt') as handle:
            version = handle.readline().strip().partition('=')[2]
            for line in handle:
                if line.startswith('#CHROM\t'):
                    return version, line.rstrip('\r\n').split('\t')[9:]
        return version, []

    @staticmethod
    def _replaceImportedVCF(stagedVCF, importedVCF, stagedIndex, importedIndex):
        os.replace(stagedVCF, importedVCF)
        for suffix in ('.tbi', '.csi', '.idx'):
            oldIndex = importedVCF + suffix
            if os.path.lexists(oldIndex):
                os.remove(oldIndex)
        os.replace(stagedIndex, importedIndex)

    def _createVCF(self, vcfData, safeName):
        source = vcfData['vcfFile']
        extension = self.VCF_GZ_EXTENSION if source.endswith(self.VCF_GZ_EXTENSION) else '.vcf'
        importedVCF = self._getExtraPath(safeName + '_variants' + extension)
        with tempfile.TemporaryDirectory(prefix='vcf_import_', dir=self._getExtraPath()) as stage:
            stagedVCF = os.path.join(stage, os.path.basename(importedVCF))
            copyFile(source, stagedVCF)
            stagedIndex = self._ensureVCFIndex(source, stagedVCF, vcfData['indexFile'])
            importedIndex = importedVCF + os.path.splitext(stagedIndex)[1]
            GATKPreparationMixin.readVCFContigs(stagedVCF)
            version, samples = self._readVersionAndSamples(stagedVCF, extension == self.VCF_GZ_EXTENSION)
            imported = self._isUsableIndex(vcfData['indexFile'], source) or self._findAdjacentVCFIndex(source)
            origin = 'imported' if imported else 'generated'
            self._replaceImportedVCF(stagedVCF, importedVCF, stagedIndex, importedIndex)

        vcf = VCFFile(filename=importedVCF)
        if vcfData['scientificName']:
            vcf.setScientificName(vcfData['scientificName'])
        if vcfData['assembly']:
            vcf.setAssembly(vcfData['assembly'])
        vcf.setSource('Imported')
        vcf.setDatabase(vcfData.get('database') or None)
        vcf.setRelease(vcfData.get('release') or None)
        vcf.setResourceType(vcfData.get('resourceType') or 'Unspecified')
        vcf.setVariantType(None)
        vcf.setIndexOrigin(origin)
        vcf.setVcfVersion(version)
        vcf.setSampleNames(json.dumps(samples))
        vcf.setValidationStatus('Header checked; body and reference not fully validated')
        vcf.setIsCompressed(extension == self.VCF_GZ_EXTENSION)
        vcf.setIndexFile(importedIndex)
        label = vcfData['scientificName'] or 'VCF'
        if vcfData['assembly']:
            label += ' ({})'.format(vcfData['assembly'])
        vcf.setObjLabel(label)
        return vcf

    @staticmethod
    def _indexSuffixes(vcfFile):
        return ('.tbi', '.csi') if vcfFile.endswith('.gz') else ('.idx',)

    def _isUsableIndex(self, indexFile, vcfFile):
        suffix = os.path.splitext(indexFile)[1].lower()
        signature = {'.tbi': b'TBI\x01', '.csi': b'CSI\x01', '.idx': b'TIDX'}.get(suffix)
        return (suffix in self._indexSuffixes(vcfFile)
                and GATKPreparationMixin.isCurrentIndex(indexFile, vcfFile)
                and GATKPreparationMixin.hasIndexSignature(indexFile, signature))

    def _findAdjacentVCFIndex(self, vcfFile):
        for suffix in self._indexSuffixes(vcfFile):
            candidate = vcfFile + suffix
            if self._isUsableIndex(candidate, vcfFile):
                return candidate
        return None

    def _ensureVCFIndex(self, sourceVCF, importedVCF, indexFile):
        """Copy a usable source index or generate one for the current local VCF."""
        for suffix in ('.tbi', '.csi', '.idx'):
            path = importedVCF + suffix
            if os.path.lexists(path):
                os.remove(path)
        if indexFile and not self._isUsableIndex(indexFile, sourceVCF):
            self.warning('Ignoring a stale or invalid VCF index: {}'.format(indexFile))
            indexFile = ''
        if not indexFile:
            indexFile = self._findAdjacentVCFIndex(sourceVCF)
        if indexFile:
            importedIndex = importedVCF + os.path.splitext(indexFile)[1].lower()
            copyFile(indexFile, importedIndex)
            return importedIndex

        if importedVCF.endswith(self.VCF_GZ_EXTENSION):
            args = 'index -f -t ' + shlex.quote(importedVCF)
            expectedIndex = importedVCF + '.tbi'
            program = 'bcftools'
        else:
            args = 'IndexFeatureFile -I ' + shlex.quote(importedVCF)
            expectedIndex = importedVCF + '.idx'
            program = 'gatk'
        Plugin.runCondaCommand(self, args, RNASEQ_DIC, program)
        if not self._isUsableIndex(expectedIndex, importedVCF):
            raise RuntimeError('A valid index was not generated for {} (expected {}).'.format(
                importedVCF, expectedIndex))
        return expectedIndex

    def createOutputStep(self):
        try:
            vcfsData = self._getVCFsData()
        except ValueError as error:
            raise RuntimeError(str(error)) from error
        errors = self._validateFiles(vcfsData)
        if errors:
            raise RuntimeError('Invalid VCF inputs: ' + '; '.join(errors))

        os.makedirs(self._getExtraPath(), exist_ok=True)
        outputVCFs = SetOfVCFFiles().create(outputPath=self._getPath())
        outputVCFs.setObjLabel('Imported VCFs')
        usedNames = set()
        try:
            for vcfData in vcfsData:
                stem = self._getVCFStem(vcfData)
                safeName, suffix = stem, 2
                while safeName.casefold() in usedNames:
                    safeName = '{}_{}'.format(stem, suffix)
                    suffix += 1
                usedNames.add(safeName.casefold())
                outputVCFs.append(self._createVCF(vcfData, safeName))
            self._defineOutputs(outputVCFs=outputVCFs)
        except Exception:
            outputVCFs.close()
            raise

    def _validateFiles(self, vcfsData):
        errors = []
        for index, vcfData in enumerate(vcfsData, start=1):
            prefix = 'VCF {}: '.format(index)
            path = vcfData['vcfFile']
            if not path:
                errors.append(prefix + 'VCF file is required.')
                continue
            supported = path.endswith(('.vcf', self.VCF_GZ_EXTENSION))
            if not supported:
                errors.append(prefix + 'VCF must use .vcf or .vcf.gz extension.')
            for field, label in (('vcfFile', 'VCF'), ('indexFile', 'index')):
                errors.extend(self._validateVcfFile(vcfData[field], field, label, path, supported, prefix))
        return errors

    def _validateVcfFile(self, filename, field, label, path, supported, prefix):
        if not filename:
            return []
        errors = []
        try:
            if not os.path.isfile(filename):
                errors.append('{}{} file does not exist: {}'.format(prefix, label, filename))
            elif os.path.getsize(filename) == 0:
                errors.append('{}{} file is empty: {}'.format(prefix, label, filename))
            elif field == 'vcfFile' and supported:
                GATKPreparationMixin.readVCFContigs(filename)
            elif field == 'indexFile':
                if os.path.splitext(filename)[1].lower() not in self._indexSuffixes(path):
                    errors.append(prefix + 'Index extension is incompatible with the VCF format.')
        except (OSError, EOFError, UnicodeError, RuntimeError, zlib.error) as error:
            errors.append(prefix + str(error))
        return errors

    def _validate(self):
        try:
            return self._validateFiles(self._getVCFsData())
        except ValueError as error:
            return [str(error)]

    @staticmethod
    def _formatVCFSummary(obj):
        return ('{}; assembly: {}; database: {}; release: {}; resource: {}; samples: {}; compression: {}; '
                'index: {} ({}); {}').format(
            obj.getScientificName() or 'unknown', obj.getAssembly() or 'unknown', obj.getDatabase() or 'unknown',
            obj.getRelease() or 'unknown', obj.getResourceType() or 'unspecified',
            len(json.loads(obj.getSampleNames() or '[]')), 'BGZF' if obj.isCompressed() else 'none',
            os.path.splitext(obj.getIndexFile() or '')[1] or 'missing', obj.getIndexOrigin() or 'unknown',
            obj.getValidationStatus() or 'not checked')

    def _summary(self):
        if not hasattr(self, 'outputVCFs'):
            return ['No VCFs imported.']
        summary = ['Imported VCFs: {}'.format(self.outputVCFs.getSize())]
        for obj in self.outputVCFs:
            summary.append(self._formatVCFSummary(obj))
            if obj.getIndexOrigin() == 'imported':
                summary.append('WARNING: index signature and timestamp do not prove correspondence to this VCF.')
        return summary

    def _methods(self):
        if not hasattr(self, 'outputVCFs'):
            return []
        return ['Local VCF files were copied into the project with compatible supplied or locally generated indexes. '
                'No biological filtering or normalization was applied.']
