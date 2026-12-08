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

import json
import os
import tempfile
import unittest
from itertools import islice

from pyworkflow.tests import BaseTest, DataSet, setupTestProject

from pwchem.objects import FastqFile
from pwchem.protocols import (
    ProtImportFastq,
    ProtImportGenomes,
    ProtRNASeqAlignment
)
from pwchem.utils.utilsRNA import openFastq


N_TEST_READS = 1000


class TestAlignmentIndexHelpers(unittest.TestCase):
    """Genome index reuse and STAR index sizing, without running aligners."""

    def setUp(self):
        self.work = tempfile.TemporaryDirectory()
        self.addCleanup(self.work.cleanup)
        self.protocol = ProtRNASeqAlignment(workingDir=self.work.name)
        self.fasta = os.path.join(self.work.name, 'genome.fa')
        with open(self.fasta, 'w') as handle:
            handle.write('>chr1\n' + 'A' * 1000 + '\n')
        self._writeFai([('chr1', 1000)])

    def _writeFai(self, contigs):
        with open(self.fasta + '.fai', 'w') as handle:
            for name, length in contigs:
                handle.write('{}\t{}\t6\t1000\t1001\n'.format(name, length))

    def _starIndex(self, contigs):
        index = os.path.join(self.work.name, 'star')
        os.makedirs(index, exist_ok=True)
        for name in ProtRNASeqAlignment.STAR_INDEX_FILES:
            with open(os.path.join(index, name), 'w') as handle:
                handle.write('x\n')
        with open(os.path.join(index, 'chrNameLength.txt'), 'w') as handle:
            handle.writelines('{}\t{}\n'.format(name, length) for name, length in contigs)
        self.protocol.useExistingIndex.set(True)
        self.protocol.existingIndex.set(index)
        self.protocol.aligner.set(ProtRNASeqAlignment.ALIGN_STAR)
        return index

    def testSAindexNbasesFollowsStarManual(self):
        self.assertEqual(self.protocol._getStarSAindexNbases(self.fasta), 3)
        self._writeFai([('chr{}'.format(i), 130000000) for i in range(24)])
        self.assertEqual(self.protocol._getStarSAindexNbases(self.fasta), 14)

    def testExistingStarIndexIsValidatedAndChecked(self):
        index = self._starIndex([('chr1', 1000)])
        errors = []
        self.protocol._validateExistingIndex(errors)
        self.assertEqual(errors, [])
        info = self.protocol._useExistingIndex({'fastaFile': self.fasta})
        self.assertEqual(info['indexPath'], index)
        self.assertTrue(info['external'])
        os.remove(os.path.join(index, 'SA'))
        self.protocol._validateExistingIndex(errors)
        self.assertTrue(any('SA' in error for error in errors))

    def testExistingStarIndexFromAnotherGenomeIsRejected(self):
        self._starIndex([('chr1', 999)])
        with self.assertRaises(RuntimeError):
            self.protocol._useExistingIndex({'fastaFile': self.fasta})

    def testExistingHisat2IndexFromDirectory(self):
        index = os.path.join(self.work.name, 'hisat2')
        os.makedirs(index)
        for part in range(1, 9):
            with open(os.path.join(index, 'genome.{}.ht2'.format(part)), 'w') as handle:
                handle.write('x')
        self.assertEqual(self.protocol._findHisat2Prefix(index), os.path.join(index, 'genome'))
        os.remove(os.path.join(index, 'genome.8.ht2'))
        self.assertIsNone(self.protocol._findHisat2Prefix(index))


class TestRNASeqAlignment(BaseTest):
    """Align a reduced mouse FASTQ (chr1 reference) with STAR and HISAT2.

    One species is enough: both aligners run the same code path for any
    genome, and each extra species would build two more chr1 indexes.
    """

    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)
        cls.dataset = DataSet.getDataSet('genomics')

    def _importInputs(self):
        fastq = self.getOutputPath('mouse_test.fastq')
        with openFastq(self.dataset.getFile('mouseFastq')) as source, open(fastq, 'w') as target:
            target.writelines(islice(source, N_TEST_READS * 4))
        reads = self.newProtocol(ProtImportFastq, objLabel='Import mouse_single', inputFastq1=fastq,
                                 sampleName='mouse_single', isPaired=False, runFastqc=False)
        self.launchProtocol(reads)
        self.assertEqual(reads.outputFastq.getNumReads(), N_TEST_READS)
        genomes = self.newProtocol(ProtImportGenomes, objLabel='Import Mus musculus GRCm39', genomesData=json.dumps([{
            'scientificName': 'Mus musculus', 'assembly': 'GRCm39', 'release': 'test',
            'fastaFile': self.dataset.getFile('mouseGenomeFile'), 'gtfFile': self.dataset.getFile('mouseGtfFile')}]))
        self.launchProtocol(genomes)
        self.assertEqual(genomes.referenceGenomes.getSize(), 1)
        return reads.outputFastq, genomes.referenceGenomes

    def _checkAlignment(self, output, alignerName, genome):
        for path in (output.getFileName(), output.getIndexFile()):
            self.assertTrue(os.path.isfile(path) and os.path.getsize(path) > 0, 'Missing or empty: {}'.format(path))
        self.assertEqual(output.getFormat(), 'BAM')
        self.assertEqual(output.getSampleName(), 'mouse_single')
        self.assertEqual(output.getAligner(), alignerName)
        self.assertTrue(output.isSorted() and output.isIndexed())
        self.assertEqual(os.path.abspath(output.getReferenceFasta()), os.path.abspath(genome.getFastaFile()))
        self.assertEqual(os.path.abspath(output.getReferenceGtf()), os.path.abspath(genome.getGtfFile()))
        self.assertGreater(output.getTotalReads(), 0)
        self.assertIsNotNone(output.getUnmappedReads())
        # STAR reports reads mapped to too many loci apart from mapped and unmapped reads.
        self.assertLessEqual(output.getMappedReads() + output.getUnmappedReads(), output.getTotalReads())
        self.assertTrue(0.0 <= output.getMappingRate() <= 100.0)

    def testRNASeqAlignment(self):
        """Run STAR and HISAT2 on the same imported FASTQ and genome."""
        reads, genomes = self._importInputs()
        for aligner, alignerName in ((ProtRNASeqAlignment.ALIGN_STAR, 'STAR'),
                                     (ProtRNASeqAlignment.ALIGN_HISAT2, 'HISAT2')):
            with self.subTest(aligner=alignerName):
                protocol = self.newProtocol(
                    ProtRNASeqAlignment, objLabel='{} mouse alignment'.format(alignerName), genomeIndex=0,
                    aligner=aligner, rnaStrandness=0, keepIntermediateFiles=False,
                    numberOfThreads=4, numberOfMpi=1)
                protocol.inputFastq.set(reads)
                protocol.inputGenomes.set(genomes)
                self.launchProtocol(protocol)
                self.assertTrue(hasattr(protocol, 'outputAlignment'), '{} produced no output'.format(alignerName))
                self._checkAlignment(protocol.outputAlignment, alignerName, genomes.getFirstItem())


class TestAlignmentStatistics(unittest.TestCase):
    def test_paired_hisat_keeps_discordant_separate(self):
        with tempfile.TemporaryDirectory() as work:
            protocol = ProtRNASeqAlignment(workingDir=work)
            os.makedirs(protocol._getExtraPath(), exist_ok=True)
            fastq = FastqFile()
            fastq.setIsPaired(True)
            protocol.inputFastq.set(fastq)
            with open(protocol._getExtraPath('hisat2_alignment.log'), 'w') as handle:
                handle.write('100 reads; of these:\n  100 (100.00%) were paired; of these:\n'
                             '  40 (40.00%) aligned concordantly exactly 1 time\n'
                             '  10 (10.00%) aligned concordantly >1 times\n'
                             '  5 (10.00%) aligned discordantly 1 time\n'
                             '75.00% overall alignment rate\n')
            stats = protocol._parseHisat2Statistics()
            self.assertEqual(stats['mappedReads'], 50)
            self.assertIsNone(stats['unmappedReads'])
            self.assertEqual(stats['discordantPairs'], 5)
            self.assertEqual(stats['overallAlignmentRate'], 75.0)
            self.assertEqual(stats['unit'], 'pairs')

    def test_missing_values_are_not_zero(self):
        protocol = ProtRNASeqAlignment()
        self.assertIsNone(protocol._toInt('bad'))
        self.assertIsNone(protocol._toPercent(None))
        self.assertIsNone(protocol._percentage(None, 100))
        self.assertEqual(protocol._toInt('0'), 0)
