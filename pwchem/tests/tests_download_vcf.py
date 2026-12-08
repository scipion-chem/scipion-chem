# **************************************************************************
# *
# * Authors:     Laura Pérez Liens (laura.perez@cnb.csic.es)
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
# **************************************************************************

import csv
import gzip
import os
import tempfile
import unittest
import urllib.error
from unittest.mock import Mock, patch

from Bio import bgzf

from pyworkflow.tests import BaseTest, setupTestProject

from pwchem.protocols import ProtDownloadVCF
from pwchem.utils import assertHandle
from pwchem.utils.utilsRNA import assertOutputExists


class TestVCFRecordValidation(unittest.TestCase):
    """Small offline fixtures for malformed downloaded/reused records (bcftools, rnaseq env)."""

    HEADER = ('##fileformat=VCFv4.2\n'
              '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')

    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.filename = os.path.join(self.directory.name, 'variants.vcf.gz')

    def writeVCF(self, records):
        with bgzf.BgzfWriter(self.filename, 'wb') as handle:
            handle.write((self.HEADER + records).encode('utf-8'))

    def readRecords(self, filename=None):
        with gzip.open(filename or self.filename, 'rt') as handle:
            return [line for line in handle if not line.startswith('#')]

    def testValidAlleleForms(self):
        records = ''.join('3\t16894810\trs1\tA\t{}\t.\t.\t.\n'.format(alt)
                          for alt in ('T', 'AC', 'T,G', '.', '*', '<DEL>', '<NON_REF>',
                                      'A[2:123[', 'A]2:123]', ']2:123]A', '[2:123[A',
                                      '.A', 'A.'))
        self.writeVCF(records)
        self.assertEqual(ProtDownloadVCF._validateVCFRecords(self.filename), set())

    def testRejectSymbolicReferenceWithLocation(self):
        self.writeVCF('3\t16894810\trs1553632783\t<W>\tTAA\t.\t.\t.\n')
        with self.assertRaisesRegex(RuntimeError,
                                    r'Malformed VCF .*1 record.*3:16894810 \(ID=rs1553632783.*<W>'):
            ProtDownloadVCF._validateVCFRecords(self.filename)

    def testRejectInvalidReferenceBases(self):
        self.writeVCF('3\t1\trs1\tR\tT\t.\t.\t.\n')
        with self.assertRaisesRegex(RuntimeError, 'Malformed VCF'):
            ProtDownloadVCF._validateVCFRecords(self.filename)

    def testRejectUnparsableRecords(self):
        for record in ('3\t1\trs1\tA\tT\t.\t.',
                       '3\tx\trs1\tA\tT\t.\t.\t.'):
            with self.subTest(record=record):
                self.writeVCF(record + '\n')
                with self.assertRaisesRegex(RuntimeError, 'unparsable record'):
                    ProtDownloadVCF._validateVCFRecords(self.filename)

    def testRejectTruncatedGzip(self):
        self.writeVCF('3\t1\trs1\tA\tT\t.\t.\t.\n')
        with open(self.filename, 'r+b') as handle:
            handle.truncate(os.path.getsize(self.filename) - 8)
        with self.assertRaisesRegex(RuntimeError, 'Invalid compressed VCF'):
            ProtDownloadVCF._validateVCFRecords(self.filename)

    def repairProtocol(self):
        protocol = Mock()
        for name in ('_validateVCFRecords', '_validateVCFHeader', '_findMalformedRecords',
                     '_runBcftools', '_hasVCFRecords', 'INVALID_REF_EXPRESSION', 'MALFORMED_REASON'):
            setattr(protocol, name, getattr(ProtDownloadVCF, name))
        protocol._getThreads.return_value = 1
        protocol._repairVCF = lambda path: ProtDownloadVCF._repairVCF(protocol, path)
        protocol._getLocalVCFIndex.return_value = None
        return protocol

    def testRepairPreservesOriginalAndReportsExclusions(self):
        invalid = '3\t16894810\trs1553632783\t<W>\tTAA\t.\t.\t.\n'
        valid = '3\t16894810\trs2\tT\tA\t.\t.\t.\n'
        self.writeVCF(invalid + valid)
        with open(self.filename, 'rb') as handle:
            original = handle.read()
        protocol = self.repairProtocol()
        self.assertTrue(protocol._repairVCF(self.filename))
        with open(self.filename + '.original', 'rb') as handle:
            self.assertEqual(handle.read(), original)
        self.assertEqual(self.readRecords(), [valid])
        self.assertTrue(os.path.exists(self.filename + '.csi'))
        with open(self.filename + '.excluded.tsv') as handle:
            report = list(csv.DictReader(handle, delimiter='\t'))
        self.assertEqual(len(report), 1)
        self.assertIn('invalid REF', report[0]['reason'])
        self.assertEqual(report[0]['original_record'], invalid.rstrip('\n'))
        self.assertFalse(protocol._repairVCF(self.filename))
        self.assertEqual(ProtDownloadVCF._validateVCFRecords(self.filename), set())

    def testAllInvalidRecordsLeaveSourceUnchanged(self):
        self.writeVCF('3\t1\trs1\t<W>\tT\t.\t.\t.\n')
        with open(self.filename, 'rb') as handle:
            original = handle.read()
        protocol = self.repairProtocol()
        with self.assertRaisesRegex(RuntimeError, 'no valid records'):
            protocol._repairVCF(self.filename)
        with open(self.filename, 'rb') as handle:
            self.assertEqual(handle.read(), original)
        self.assertEqual(sorted(os.listdir(self.directory.name)), ['variants.vcf.gz'])

    def testRepairedVCFUsesLocalIndex(self):
        self.writeVCF('3\t1\trs1\t<W>\tT\t.\t.\t.\n'
                      '3\t2\trs2\tA\tT\t.\t.\t.\n')
        protocol = self.repairProtocol()
        ProtDownloadVCF._ensureVCFIndex(protocol, self.filename, 'https://example/vcf.gz')
        protocol._createLocalVCFIndex.assert_called_once_with(self.filename)
        protocol._downloadVCFIndex.assert_not_called()
        protocol._createLocalVCFIndex.reset_mock()
        # A resumed run must not reuse the provider's unfiltered index either.
        ProtDownloadVCF._ensureVCFIndex(protocol, self.filename, 'https://example/vcf.gz')
        protocol._createLocalVCFIndex.assert_called_once_with(self.filename)
        protocol._downloadVCFIndex.assert_not_called()

    def testRepairDoesNotPublishTruncatedSource(self):
        self.writeVCF('3\t1\trs1\t<W>\tT\t.\t.\t.\n'
                      '3\t2\trs2\tA\tT\t.\t.\t.\n')
        with open(self.filename, 'r+b') as handle:
            handle.truncate(os.path.getsize(self.filename) - 8)
        with open(self.filename, 'rb') as handle:
            original = handle.read()
        protocol = self.repairProtocol()
        with self.assertRaisesRegex(RuntimeError, 'Invalid compressed VCF'):
            protocol._repairVCF(self.filename)
        with open(self.filename, 'rb') as handle:
            self.assertEqual(handle.read(), original)
        self.assertEqual(sorted(os.listdir(self.directory.name)), ['variants.vcf.gz'])

    def testFailedReportPublicationRestoresSource(self):
        self.writeVCF('3\t1\trs1\t<W>\tT\t.\t.\t.\n'
                      '3\t2\trs2\tA\tT\t.\t.\t.\n')
        with open(self.filename, 'rb') as handle:
            original = handle.read()
        replace = os.replace

        def failReport(source, destination):
            if destination == self.filename + '.excluded.tsv':
                raise OSError('report publication failed')
            return replace(source, destination)

        protocol = self.repairProtocol()
        with patch('os.replace', side_effect=failReport):
            with self.assertRaisesRegex(OSError, 'report publication failed'):
                protocol._repairVCF(self.filename)
        with open(self.filename, 'rb') as handle:
            self.assertEqual(handle.read(), original)
        self.assertFalse(os.path.exists(self.filename + '.excluded.tsv'))


class TestRemoteRequestRetries(unittest.TestCase):
    """Transient network errors are retried; missing files (404) are not."""

    URL = 'https://ftp.ebi.ac.uk/pub/databases/eva/'

    def testRetriesRefusedConnection(self):
        refused = urllib.error.URLError(ConnectionRefusedError(111, 'Connection refused'))
        with patch('urllib.request.urlopen', side_effect=[refused, refused, 'response']) as urlopen, \
                patch('time.sleep') as sleep:
            self.assertEqual(ProtDownloadVCF._openRemoteRequest(self.URL), 'response')
        self.assertEqual(urlopen.call_count, 3)
        self.assertEqual(sleep.call_count, 2)

    def testMissingFileIsNotRetried(self):
        missing = urllib.error.HTTPError(self.URL, 404, 'Not Found', {}, None)
        with patch('urllib.request.urlopen', side_effect=missing) as urlopen, patch('time.sleep'):
            self.assertFalse(ProtDownloadVCF._remoteFileExists(self.URL))
        self.assertEqual(urlopen.call_count, 1)

    def testPersistentFailureIsReported(self):
        refused = urllib.error.URLError(ConnectionRefusedError(111, 'Connection refused'))
        with patch('urllib.request.urlopen', side_effect=refused) as urlopen, patch('time.sleep'):
            with self.assertRaisesRegex(RuntimeError, 'Cannot access remote directory'):
                ProtDownloadVCF._readRemoteDirectory(self.URL)
        self.assertEqual(urlopen.call_count, ProtDownloadVCF.HTTP_ATTEMPTS)


class TestDownloadVCF(BaseTest):
    """Test known-variant VCF downloads from Ensembl, NCBI and EVA."""

    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)

    def testEnsemblVCF(self):
        """Download a known-variant VCF from Ensembl."""
        print("\nKnown variants VCF: Ensembl")

        prot = self.newProtocol(
            ProtDownloadVCF,
            source=ProtDownloadVCF.SOURCE_ENSEMBL,
            speciesSelection=ProtDownloadVCF.SPECIES_CUSTOM,
            customSpecies='Saccharomyces cerevisiae',
            assemblies='Latest',
            releases='Latest'
        )

        self.launchProtocol(prot)

        output = getattr(
            prot,
            'outputVCFs',
            None
        )

        assertOutputExists(
            self,
            prot,
            output
        )

        assertHandle(
            self.assertEqual,
            output.getSize(),
            1,
            cwd=prot.getWorkingDir()
        )

        vcf = output.getFirstItem()

        self.assertVcfFile(
            prot,
            vcf
        )

    @unittest.skipUnless(os.environ.get('PWCHEM_LARGE_TESTS'),
                         'Human dbSNP is ~28 GB; set PWCHEM_LARGE_TESTS=1 to run it.')
    def testNcbiHumanVCF(self):
        """Download the human dbSNP VCF from NCBI (the only species served by dbSNP)."""
        print("\nKnown variants VCF: NCBI dbSNP")

        prot = self.newProtocol(
            ProtDownloadVCF,
            source=ProtDownloadVCF.SOURCE_NCBI,
            speciesSelection=ProtDownloadVCF.SPECIES_CUSTOM,
            customSpecies='Homo sapiens',
            ncbiAssemblies='Latest'
        )

        self.launchProtocol(prot)

        output = getattr(
            prot,
            'outputVCFs',
            None
        )

        assertOutputExists(
            self,
            prot,
            output
        )

        assertHandle(
            self.assertEqual,
            output.getSize(),
            1,
            cwd=prot.getWorkingDir()
        )

        vcf = output.getFirstItem()

        self.assertVcfFile(
            prot,
            vcf
        )

    def testMultipleEvaFallbackVCFs(self):
        """Check the NCBI -> EVA fallback for several non-human species.

        dbSNP only serves human VCFs, so the protocol delegates other species
        to EVA (this also covers the single-species fallback).
        """
        print("\nKnown variants VCF: multiple NCBI -> EVA fallbacks")

        prot = self.newProtocol(
            ProtDownloadVCF,
            source=ProtDownloadVCF.SOURCE_NCBI,
            speciesSelection=ProtDownloadVCF.SPECIES_CUSTOM,
            customSpecies='Bos taurus;Oryza sativa',
            ncbiAssemblies='Latest'
        )

        self.launchProtocol(prot)

        output = getattr(
            prot,
            'outputVCFs',
            None
        )

        assertOutputExists(
            self,
            prot,
            output
        )

        assertHandle(
            self.assertEqual,
            output.getSize(),
            2,
            cwd=prot.getWorkingDir()
        )

        for vcf in output:
            self.assertVcfFile(
                prot,
                vcf
            )


    def assertVcfFile(self, protocol, vcf):
        """Check that the downloaded VCF file exists and is not empty."""
        fileName = vcf.getFileName()

        assertHandle(
            self.assertTrue,
            bool(fileName),
            cwd=protocol.getWorkingDir()
        )

        assertHandle(
            self.assertTrue,
            os.path.exists(fileName),
            cwd=protocol.getWorkingDir()
        )

        assertHandle(
            self.assertGreater,
            os.path.getsize(fileName),
            0,
            cwd=protocol.getWorkingDir()
        )

        assertHandle(
            self.assertTrue,
            fileName.endswith(('.vcf', '.vcf.gz')),
            cwd=protocol.getWorkingDir()
        )
