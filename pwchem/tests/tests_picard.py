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
from types import SimpleNamespace
from unittest.mock import patch

from pyworkflow.tests import BaseTest, DataSet, setupTestProject

from pwchem.protocols import (
    ProtImportFastq,
    ProtImportGenomes,
    ProtRNASeqAlignment,
    ProtPicard
)
from pwchem.utils.utilsRNA import openFastq
from pwchem.viewers.viewer_alignment import AlignmentViewer
from pwchem.viewers.viewer_picard import PicardViewer


N_TEST_READS = 1000


class TestPicardMetrics(unittest.TestCase):
    """Check duplication reports without running external alignment tools."""

    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.path = os.path.join(self.directory.name, 'duplication_metrics.txt')

    def writeMetrics(self, rows):
        with open(self.path, 'w') as handle:
            handle.write('## METRICS CLASS\tpicard.sam.DuplicationMetrics\n')
            handle.write('LIBRARY\tPERCENT_DUPLICATION\n')
            handle.write(rows)
            handle.write('\n## HISTOGRAM\tjava.lang.Double\nBIN\tVALUE\n1\t100\n')

    def testMultipleLibrariesExcludeHistogram(self):
        self.writeMetrics('library1\t0.125\nlibrary2\t0.5\n')
        self.assertEqual(ProtPicard._readDuplicationMetrics(self.path), [
            {'LIBRARY': 'library1', 'PERCENT_DUPLICATION': 0.125},
            {'LIBRARY': 'library2', 'PERCENT_DUPLICATION': 0.5}])
        self.assertEqual(ProtPicard._readDuplicationPercentages(self.path),
                         [('library1', 12.5), ('library2', 50.0)])

    def testRejectInvalidOrMissingFractions(self):
        for row in ('library1\tnan\n', 'library1\t-0.1\n', 'library1\t1.1\n',
                    'library1\tinvalid\n', 'library1\n'):
            with self.subTest(row=row):
                self.writeMetrics(row)
                with self.assertRaises(ValueError):
                    ProtPicard._readDuplicationMetrics(self.path)

    def testRejectMissingOrEmptyTable(self):
        with open(self.path, 'w') as handle:
            handle.write('## command only\n')
        with self.assertRaisesRegex(ValueError, 'No Picard'):
            ProtPicard._readDuplicationMetrics(self.path)
        self.writeMetrics('')
        with self.assertRaisesRegex(ValueError, 'no library rows'):
            ProtPicard._readDuplicationMetrics(self.path)


class TestPicard(BaseTest):
    """Test Picard processing of a small STAR alignment (built once per class)."""

    @classmethod
    def setUpClass(cls):
        setupTestProject(cls)
        cls.dataset = DataSet.getDataSet('genomics')
        cls._inputAlignment = None

    def _getInputAlignment(self):
        """Import a reduced FASTQ and the chr1 genome and align them with STAR once."""
        cls = type(self)
        if cls._inputAlignment is not None:
            return cls._inputAlignment
        fastq = self.getOutputPath('mouse_picard_test.fastq')
        with openFastq(self.dataset.getFile('mouseFastq')) as source, open(fastq, 'w') as target:
            target.writelines(islice(source, N_TEST_READS * 4))
        reads = self.newProtocol(ProtImportFastq, objLabel='Import Picard test FASTQ', inputFastq1=fastq,
                                 sampleName='mouse_picard_test', isPaired=False, runFastqc=False)
        self.launchProtocol(reads)
        genomes = self.newProtocol(ProtImportGenomes, objLabel='Import Picard test genome', genomesData=json.dumps([{
            'scientificName': 'Mus musculus', 'assembly': 'GRCm39', 'release': '116',
            'fastaFile': self.dataset.getFile('mouseGenomeFile'), 'gtfFile': self.dataset.getFile('mouseGtfFile')}]))
        self.launchProtocol(genomes)
        alignment = self.newProtocol(
            ProtRNASeqAlignment, objLabel='Create Picard test alignment', genomeIndex=0,
            aligner=ProtRNASeqAlignment.ALIGN_STAR, rnaStrandness=0, keepIntermediateFiles=False,
            numberOfThreads=4, numberOfMpi=1)
        alignment.inputFastq.set(reads.outputFastq)
        alignment.inputGenomes.set(genomes.referenceGenomes)
        self.launchProtocol(alignment)
        self._assertFile(alignment.outputAlignment.getFileName())
        cls._inputAlignment = alignment.outputAlignment
        return cls._inputAlignment

    def _assertFile(self, path):
        self.assertTrue(path and os.path.isfile(path) and os.path.getsize(path) > 0,
                        'Missing or empty file: {}'.format(path))

    def _runPicard(self, label, **options):
        inputAlignment = self._getInputAlignment()
        protocol = self.newProtocol(ProtPicard, objLabel=label, **options)
        protocol.inputAlignment.set(inputAlignment)
        self.launchProtocol(protocol)
        self.assertTrue(hasattr(protocol, 'outputAlignment'), 'ProtPicard did not produce outputAlignment.')
        output = protocol.outputAlignment
        self._assertFile(output.getFileName())
        self._assertFile(output.getIndexFile())
        self.assertTrue(output.isIndexed() and output.isSorted())
        self.assertEqual(output.getSampleName(), inputAlignment.getSampleName())
        self.assertEqual(os.path.abspath(output.getReferenceFasta()),
                         os.path.abspath(inputAlignment.getReferenceFasta()))
        return protocol

    def testPicardDefaultProcessing(self):
        """AddOrReplaceReadGroups followed by MarkDuplicates."""
        protocol = self._runPicard('Picard default processing',
                                   addReadGroups=True, markDuplicates=True, reorderBam=False)
        self._assertFile(protocol._getMarkDuplicatesMetricsFile())

    def testPicardReorderBam(self):
        """ReorderSam using the alignment reference FASTA."""
        protocol = self._runPicard('Picard ReorderSam', addReadGroups=False, markDuplicates=False, reorderBam=True)
        self.assertTrue(os.path.isfile(protocol._getReorderedBam()), 'Reordered BAM was not created.')


class TestPicardViewer(unittest.TestCase):
    def setUp(self):
        self.viewer = object.__new__(PicardViewer)

    @patch('pwchem.viewers.viewer_picard.TableView')
    def test_sequence_order_matches_by_name(self, table):
        self.viewer._readComparisonHeaders = lambda: (
            ({'chr1': 10, 'chr2': 20}, [], None),
            ({'chr2': 20, 'chr1': 10}, [], None))
        self.viewer._readReferenceDictionary = lambda: {'chr2': 20, 'chr1': 10}
        self.viewer._showSequenceOrder()
        self.assertEqual(table.call_args.kwargs['dataList'],
                         [('chr1', '10 / 10 / 10', 1, 2, 2, 'Yes', 'Yes'),
                          ('chr2', '20 / 20 / 20', 2, 1, 1, 'Yes', 'Yes')])

    def test_missing_duplication_percentage_is_kept_empty(self):
        self.assertIsNone(ProtPicard.parseDuplicationMetricRow({'PERCENT_DUPLICATION': ''})['PERCENT_DUPLICATION'])

    def test_igv_batch_starts_with_local_genome_and_handles_spaces(self):
        viewer = object.__new__(AlignmentViewer)
        viewer._getFirstMappedRegion = lambda *args: 'chr1:1-100'
        with tempfile.TemporaryDirectory() as directory:
            fasta = os.path.join(directory, 'reference with spaces.fa')
            for path in (fasta, fasta + '.fai'):
                with open(path, 'w') as handle:
                    handle.write('data')
            batch = viewer._createIgvBatchFile('/tmp/input file.bam', fasta, None, '/tmp/index file.bai')
            try:
                with open(batch) as handle:
                    lines = handle.read().splitlines()
                self.assertEqual(lines[0], 'genome ' + batch + '.fa')
                self.assertEqual(os.path.realpath(batch + '.fa'), fasta)
                self.assertIn('index="/tmp/index file.bai"', lines[2])
                self.assertIn('goto chr1:1-100', lines)
            finally:
                viewer._removeBatchFiles(batch)
            self.assertFalse(os.path.lexists(batch + '.fa'))

    def test_single_and_paired_end_metrics_with_multiple_libraries(self):
        with tempfile.NamedTemporaryFile(mode='w', delete=False) as handle:
            path = handle.name
            handle.write('## METRICS CLASS\tpicard.sam.DuplicationMetrics\n'
                         'LIBRARY\tUNPAIRED_READS_EXAMINED\tREAD_PAIRS_EXAMINED\t'
                         'UNPAIRED_READ_DUPLICATES\tREAD_PAIR_DUPLICATES\t'
                         'READ_PAIR_OPTICAL_DUPLICATES\tPERCENT_DUPLICATION\n'
                         'single\t100\t0\t20\t0\t0\t0.2\n'
                         'paired\t0\t50\t0\t10\t0\t0.2\n\n')
        try:
            metrics = ProtPicard._readDuplicationMetrics(path)
            self.assertEqual([row['LIBRARY'] for row in metrics], ['single', 'paired'])
            self.assertEqual(ProtPicard._readDuplicationPercentages(path),
                             [('single', 20.0), ('paired', 20.0)])
        finally:
            os.unlink(path)

    def test_flagstat_counts_include_failed_qc(self):
        data = ('100 + 5 in total (QC-passed reads + QC-failed reads)\n'
                '90 + 4 primary\n3 + 0 secondary\n7 + 1 supplementary\n'
                '20 + 2 duplicates\n70 + 3 primary mapped (80.00% : 90.00%)\n80 + 5 mapped (80.00% : 90.00%)\n'
                '60 + 2 properly paired (60.00% : 40.00%)\n')
        result = self.viewer._parseFlagstat(data)
        self.assertEqual(result['total'], 105)
        self.assertEqual(result['mapped'], 85)
        self.assertEqual(result['duplicates'], 22)
        self.assertEqual(self.viewer._flagstatRows(result, result)[5][1], '80.95%')

    @patch('pwchem.viewers.viewer_picard.Plugin.getEnviron', return_value={})
    @patch('pwchem.viewers.viewer_picard.Plugin.getEnvActivationCommand', return_value='true')
    @patch('pwchem.viewers.viewer_picard.subprocess.Popen')
    def test_flagstat_cache_invalidates_when_bam_changes(self, command, activation, environ):
        command.return_value.returncode = 0
        command.return_value.communicate.return_value = (('1 + 0 in total\n1 + 0 primary\n1 + 0 primary mapped\n0 + 0 secondary\n'
                                '0 + 0 supplementary\n0 + 0 duplicates\n1 + 0 mapped\n'
                                '0 + 0 properly paired\n'), '')
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, 'input.bam')
            with open(path, 'w') as handle:
                handle.write('bam')
            self.viewer.protocol = SimpleNamespace(_getExtraPath=lambda: directory)
            self.viewer._getFlagstat(path)
            self.viewer._getFlagstat(path)
            self.assertEqual(command.call_count, 1)
            with open(path, 'a') as handle:
                handle.write('changed')
            self.viewer._getFlagstat(path)
            self.assertEqual(command.call_count, 2)

    def test_actions_follow_operations_and_available_files(self):
        class Flag:
            def __init__(self, value):
                self.value = value
            def get(self):
                return self.value
        for add, mark, reorder in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]:
            with self.subTest(add=add, mark=mark, reorder=reorder):
                self.viewer.protocol = SimpleNamespace(
                    addReadGroups=Flag(add), markDuplicates=Flag(mark), reorderBam=Flag(reorder),
                    _getExtraPath=lambda name: 'header', readSamHeader=lambda path: ({'chr1': 10}, [], None),
                    _readDuplicationMetrics=lambda path: [{'LIBRARY': 'A', 'PERCENT_DUPLICATION': 0.1,
                        'UNPAIRED_READS_EXAMINED': '10', 'READ_PAIR_DUPLICATES': '0',
                        'READ_PAIR_OPTICAL_DUPLICATES': '0'}])
                self.viewer._getOutputAlignment = lambda: SimpleNamespace(hasIndexFile=lambda: False)
                self.viewer._getMetricsPath = lambda: 'metrics'
                self.viewer._readReferenceDictionary = lambda: {'chr1': 10}
                actions = self.viewer._availableActions()
                self.assertEqual('showSequenceOrder' in actions, bool(reorder))
                self.assertEqual('showMetricsFile' in actions, bool(mark))
                self.viewer._readReferenceDictionary = lambda: (_ for _ in ()).throw(OSError('missing'))
                actions = self.viewer._availableActions()
                self.assertNotIn('showSequenceOrder', actions)


if __name__ == '__main__':
    unittest.main()
