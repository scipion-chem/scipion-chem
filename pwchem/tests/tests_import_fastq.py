# ***************************************************************************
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
# ***************************************************************************

import gzip
import os
import tempfile
import unittest
import zipfile
from itertools import islice

from pyworkflow.tests import BaseTest, DataSet, setupTestProject

from pwchem.protocols import ProtImportFastq
from pwchem.utils.utilsRNA import checkFastqHead, countFastqRecords, openFastq, readFastqcStats


N_TEST_READS = 1000


class TestFastqImportHelpers(unittest.TestCase):
    """Fast FASTQ statistics used by import FASTQ (no external tools)."""

    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)

    def writeFastq(self, name, records, compressed=False):
        path = os.path.join(self.directory.name, name)
        text = ''.join('@{}\n{}\n+\n{}\n'.format(header, sequence, 'I' * len(sequence))
                       for header, sequence in records)
        with (gzip.open(path, 'wt') if compressed else open(path, 'w')) as handle:
            handle.write(text)
        return path

    def testCountRecordsPlainAndGzip(self):
        records = [('r{}'.format(i), 'ACGT' * (i % 3 + 1)) for i in range(30)]
        for compressed in (False, True):
            with self.subTest(compressed=compressed):
                path = self.writeFastq('r.fastq' + ('.gz' if compressed else ''), records, compressed)
                self.assertEqual(countFastqRecords(path), (30, 8))

    def testCountRejectsTruncatedFile(self):
        path = self.writeFastq('r.fastq', [('r1', 'ACGT'), ('r2', 'ACGT')])
        with open(path, 'r+') as handle:
            handle.truncate(os.path.getsize(path) - 7)
        with self.assertRaisesRegex(RuntimeError, 'Truncated FASTQ'):
            countFastqRecords(path)

    def testHeadChecksMateIdentifiers(self):
        r1 = self.writeFastq('a_1.fastq', [('r{} 1:N:0'.format(i), 'ACGT') for i in range(5)])
        r2 = self.writeFastq('a_2.fastq', [('r{} 2:N:0'.format(i), 'ACGT') for i in range(5)])
        self.assertEqual(checkFastqHead(r1, r2), 5)
        self.assertEqual(checkFastqHead(r1), 5)
        swapped = self.writeFastq('b_2.fastq', [('r{}/2'.format(4 - i), 'ACGT') for i in range(5)])
        with self.assertRaisesRegex(RuntimeError, 'identifiers differ'):
            checkFastqHead(r1, swapped)
        with self.assertRaisesRegex(RuntimeError, 'Invalid mate identifier'):
            checkFastqHead(r1, r1)
        shorter = self.writeFastq('c_2.fastq', [('r{}/2'.format(i), 'ACGT') for i in range(3)])
        with self.assertRaisesRegex(RuntimeError, 'different number of reads'):
            checkFastqHead(r1, shorter)

    def testReadFastqcStats(self):
        html = os.path.join(self.directory.name, 'sample_1_fastqc.html')
        data = ('##FastQC\t0.12.1\n>>Basic Statistics\tpass\n#Measure\tValue\n'
                'Total Sequences\t1200\nSequence length\t100-151\n>>END_MODULE\n'
                '>>Sequence Length Distribution\twarn\n#Length\tCount\n'
                '100\t300.0\n150-152\t900.0\n>>END_MODULE\n')
        with zipfile.ZipFile(html[:-5] + '.zip', 'w') as handle:
            handle.writestr('sample_1_fastqc/fastqc_data.txt', data)
        self.assertEqual(readFastqcStats(html), (1200, 138))
        os.remove(html[:-5] + '.zip')
        with self.assertRaisesRegex(RuntimeError, 'Could not read FastQC data'):
            readFastqcStats(html)


class TestImportFastq(BaseTest):
    """Import reduced gzip FASTQ files (first reads of the genomics dataset) with FastQC.

    Read counts and lengths are exact: they come from the FastQC reports.
    """

    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)
        cls.dataset = DataSet.getDataSet('genomics')

    def _subset(self, key):
        path = self.getOutputPath(os.path.basename(self.dataset.getFile(key)))
        with openFastq(self.dataset.getFile(key)) as source, gzip.open(path, 'wt') as target:
            target.writelines(islice(source, N_TEST_READS * 4))
        return path

    def _import(self, sampleName, *files):
        protocol = self.newProtocol(ProtImportFastq, sampleName=sampleName, isPaired=len(files) == 2,
                                    inputFastq1=files[0], inputFastq2=files[-1] if len(files) == 2 else None,
                                    runFastqc=True)
        self.launchProtocol(protocol)
        output = getattr(protocol, 'outputFastq', None)
        self.assertIsNotNone(output, 'ProtImportFastq did not produce outputFastq.')
        self.assertEqual(output.getSampleName(), sampleName)
        self.assertEqual(output.getNumReads(), N_TEST_READS)
        self.assertEqual(output.getFormat(), 'FASTQ')
        self.assertTrue(output.hasQuality() and output.isCompressed())
        self.assertEqual(output.isPaired(), len(files) == 2)
        self.assertEqual(output.getFileName(), files[0])
        return output

    def testImportSingleFastqWithFastqc(self):
        output = self._import('mouse_single', self._subset('mouseFastq'))
        self.assertEqual(output.getReadLength(), 100)
        self.assertTrue(output.hasFastqcHtml())

    def testImportPairedFastqWithFastqc(self):
        r1, r2 = self._subset('humanFastqR1'), self._subset('humanFastqR2')
        output = self._import('human_paired', r1, r2)
        self.assertEqual(output.getReadLength(), 36)
        self.assertEqual(output.getFileName2(), r2)
        self.assertTrue(output.hasFastqcHtmlR1() and output.hasFastqcHtmlR2())
